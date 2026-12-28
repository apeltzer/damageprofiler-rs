//! Where records go to: SAM, BAM and CRAM files that this tool writes.
//!
//! A program that changes a few things of each read has to leave the rest as
//! it was. So a record is read with all its optional fields
//! ([`RawRecords::whole`](crate::source::RawRecords::whole)), and the header is
//! kept as text, to which only a `@PG` line is added
//! ([`add_program`](crate::program::add_program)).
//!
//! SAM and BAM are written here, CRAM by noodles. What differs from what
//! samtools writes from the same records is listed in
//! `docs/decisions/0033-writing.md`.

use std::any::Any;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::num::NonZero;
use std::panic::{self, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, bgzf, cram, fasta, sam};

use crate::record::{CigarKind, Record};
use crate::reference::ReferenceProvider;
use crate::source::{MOST_OPERATIONS, ReferenceProblem, WholeReference};
use crate::tags::Tags;

/// A record with everything that a file says of it.
///
/// The fields of [`Record`] are written as they are, except `md`,
/// `edit_distance` and `read_group`: these are copies of optional fields,
/// and what is written is [`tags`](Self::tags).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct WholeRecord {
    /// What the engine works on.
    pub record: Record,
    /// All optional fields.
    pub tags: Tags,
}

/// The formats that can be written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// Text.
    Sam,
    /// The compressed binary form.
    Bam,
    /// The form that stores the differences from the reference.
    Cram,
}

impl Format {
    /// The format that the name of a file ends with, whatever the case.
    pub fn of(path: &Path) -> Option<Self> {
        let extension = path.extension()?.to_str()?;
        [("sam", Self::Sam), ("bam", Self::Bam), ("cram", Self::Cram)]
            .into_iter()
            .find_map(|(name, format)| extension.eq_ignore_ascii_case(name).then_some(format))
    }
}

/// Records cannot be written.
#[derive(Debug, thiserror::Error)]
pub enum WriteError {
    /// The file cannot be made.
    #[error("cannot write {}: {source}", path.display())]
    Create {
        /// The file.
        path: PathBuf,
        /// The underlying error.
        source: io::Error,
    },
    /// The output is the input, which would be gone before it is read.
    #[error("{} is the input; the output needs another name", .0.display())]
    IsInput(PathBuf),
    /// The header cannot be written.
    #[error("cannot write the header: {0}")]
    Header(io::Error),
    /// CRAM needs the reference, and it is not given or is another one.
    #[error("cannot write CRAM: {0}")]
    Reference(ReferenceProblem),
    /// A record that the format has no room for.
    #[error("cannot write record {number} ({name}): {why}")]
    Record {
        /// Its number in the output, starting at 1.
        number: u64,
        /// Its name.
        name: String,
        /// What is wrong.
        why: String,
    },
    /// Writing failed, for example because the disk is full.
    #[error("cannot write: {0}")]
    Io(#[from] io::Error),
}

/// What the bytes go to in the end.
pub type Output = Box<dyn Write + Send>;

/// Where blocks of BGZF are packed.
enum Blocks {
    Here(bgzf::io::Writer<Output>),
    Elsewhere(bgzf::io::MultithreadedWriter<Output>),
}

impl Blocks {
    fn write_all(&mut self, bytes: &[u8]) -> io::Result<()> {
        match self {
            Self::Here(writer) => writer.write_all(bytes),
            Self::Elsewhere(writer) => writer.write_all(bytes),
        }
    }

    fn finish(self) -> io::Result<Output> {
        match self {
            Self::Here(writer) => writer.finish(),
            Self::Elsewhere(writer) => writer.finish(),
        }
    }
}

// There is one of these for a file.
#[allow(clippy::large_enum_variant)]
enum Kind {
    Sam(Output),
    Bam(Blocks),
    Cram(cram::io::Writer<Output>, sam::Header),
}

/// A SAM, BAM or CRAM file that is being written.
///
/// The bytes are the same for any number of threads. A file that is not
/// [finished](AlignmentWriter::finish) lacks its end, and a reader can tell.
pub struct AlignmentWriter {
    kind: Kind,
    /// The names of the reference sequences, for SAM.
    references: Vec<Vec<u8>>,
    buffer: Vec<u8>,
    number: u64,
}

impl std::fmt::Debug for AlignmentWriter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let format = match self.kind {
            Kind::Sam(_) => Format::Sam,
            Kind::Bam(_) => Format::Bam,
            Kind::Cram(..) => Format::Cram,
        };
        f.debug_struct("AlignmentWriter")
            .field("format", &format)
            .field("records_written", &self.number)
            .finish_non_exhaustive()
    }
}

fn invalid(error: impl Into<Box<dyn std::error::Error + Send + Sync>>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, error)
}

/// Makes the file for an output, unless it is the input.
pub fn create(path: &Path, input: Option<&Path>) -> Result<Output, WriteError> {
    let real = |path: &Path| path.canonicalize().ok();
    if let Some(input) = input
        && let Some(real_input) = real(input)
        && real(path) == Some(real_input)
        && path.is_file()
    {
        return Err(WriteError::IsInput(path.to_owned()));
    }
    let file = File::create(path).map_err(|source| WriteError::Create {
        path: path.to_owned(),
        source,
    })?;
    Ok(Box::new(BufWriter::with_capacity(1 << 16, file)))
}

impl AlignmentWriter {
    /// Writes the header and is ready for the records.
    ///
    /// `header` is SAM text
    /// ([`header_text`](crate::source::AlignmentFile::header_text)). CRAM
    /// needs `reference`, and no other format does. Blocks of BAM are packed
    /// on `packers` threads of their own, or on this one if that is zero.
    pub fn new(
        mut output: Output,
        format: Format,
        header: &[u8],
        reference: Option<Arc<dyn ReferenceProvider>>,
        packers: usize,
    ) -> Result<Self, WriteError> {
        let parsed = sam::io::Reader::new(header)
            .read_header()
            .map_err(WriteError::Header)?;
        let references: Vec<Vec<u8>> = parsed
            .reference_sequences()
            .keys()
            .map(|name| name.to_vec())
            .collect();
        let kind = match format {
            Format::Sam => {
                output.write_all(header)?;
                Kind::Sam(output)
            }
            Format::Bam => {
                let mut blocks = match NonZero::new(packers) {
                    None => Blocks::Here(bgzf::io::Writer::new(output)),
                    Some(packers) => Blocks::Elsewhere(
                        bgzf::io::MultithreadedWriter::with_worker_count(packers, output),
                    ),
                };
                blocks.write_all(&bam_header(header, &parsed).map_err(WriteError::Header)?)?;
                Kind::Bam(blocks)
            }
            Format::Cram => {
                let reference =
                    reference.ok_or(WriteError::Reference(ReferenceProblem::NotGiven))?;
                let mut writer = cram::io::writer::Builder::default()
                    .set_reference_sequence_repository(fasta::Repository::new(WholeReference::new(
                        reference,
                    )))
                    .build_from_writer(output);
                // This makes up the checksums that are missing from `@SQ`.
                writer
                    .write_header(&parsed)
                    .map_err(|error| cram_error(error, WriteError::Header))?;
                Kind::Cram(writer, parsed)
            }
        };
        Ok(Self {
            kind,
            references,
            buffer: Vec::new(),
            number: 0,
        })
    }

    /// Writes a record.
    pub fn write(&mut self, whole: &WholeRecord) -> Result<(), WriteError> {
        self.number += 1;
        let number = self.number;
        let failed = |why: String| WriteError::Record {
            number,
            name: whole.record.to_string(),
            why,
        };
        self.buffer.clear();
        check(&whole.record, self.references.len()).map_err(|why| failed(why.to_owned()))?;
        match &mut self.kind {
            Kind::Sam(output) => {
                sam_line(whole, &self.references, &mut self.buffer);
                output.write_all(&self.buffer)?;
            }
            Kind::Bam(blocks) => {
                bam_record(whole, &mut self.buffer).map_err(|why| failed(why.to_owned()))?;
                let size = u32::try_from(self.buffer.len())
                    .ok()
                    .filter(|&size| i32::try_from(size).is_ok())
                    .ok_or_else(|| failed("it is too long for BAM".to_owned()))?;
                blocks.write_all(&size.to_le_bytes())?;
                blocks.write_all(&self.buffer)?;
            }
            Kind::Cram(writer, header) => {
                if whole.record.sequence.is_empty() && !whole.record.cigar.is_empty() {
                    return Err(failed(
                        "it is aligned and has no bases, which CRAM is not written with here; \
                         SAM and BAM are"
                            .to_owned(),
                    ));
                }
                bam_record(whole, &mut self.buffer).map_err(|why| failed(why.to_owned()))?;
                let stored = bam::RecordRef::new(&self.buffer).expect("a record was just made");
                let written = panic::catch_unwind(AssertUnwindSafe(|| {
                    let mut record = RecordBuf::try_from_alignment_record(header, &stored)?;
                    if whole.record.qualities.is_empty() {
                        // As BAM stores it; the library cannot do without.
                        *record.quality_scores_mut().as_mut() =
                            vec![0xff; whole.record.sequence.len()];
                    }
                    writer.write_alignment_record(header, &record)
                }))
                .unwrap_or_else(|panic| Err(invalid(panic_message(&*panic))));
                written.map_err(|error| cram_error(error, |error| failed(error.to_string())))?;
            }
        }
        Ok(())
    }

    /// How many records were written.
    pub fn records(&self) -> u64 {
        self.number
    }

    /// Writes what is left, and the end of the file.
    pub fn finish(self) -> Result<(), WriteError> {
        let mut output = match self.kind {
            Kind::Sam(output) => output,
            Kind::Bam(blocks) => blocks.finish()?,
            Kind::Cram(mut writer, header) => {
                panic::catch_unwind(AssertUnwindSafe(|| writer.try_finish(&header)))
                    .unwrap_or_else(|panic| Err(invalid(panic_message(&*panic))))
                    .map_err(|error| cram_error(error, WriteError::Io))?;
                writer.into_inner()
            }
        };
        output.flush()?;
        Ok(())
    }
}

/// What a panic of the library said.
fn panic_message(panic: &(dyn Any + Send)) -> String {
    let said = panic
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| panic.downcast_ref::<String>().map(String::as_str))
        .unwrap_or("no reason given");
    format!("the CRAM library does not provide for it ({said})")
}

/// Tells what is wrong with the reference from other errors.
fn cram_error(error: io::Error, other: impl Fn(io::Error) -> WriteError) -> WriteError {
    match error
        .get_ref()
        .and_then(|inner| inner.downcast_ref::<ReferenceProblem>())
    {
        Some(problem) => WriteError::Reference(problem.clone()),
        None => other(error),
    }
}

/// The largest position that BAM has room for.
const MOST: u64 = i32::MAX as u64;

/// What no format has room for or what contradicts itself.
fn check(record: &Record, references: usize) -> Result<(), &'static str> {
    let known = |id: Option<u32>| id.is_none_or(|id| (id as usize) < references);
    let fits = |position: Option<u64>| position.is_none_or(|position| position < MOST);
    if !known(record.reference_id) || !known(record.mate_reference_id) {
        return Err("its reference sequence is not in the header");
    }
    if !fits(record.position) || !fits(record.mate_position) {
        return Err("its position is too large");
    }
    if i32::try_from(record.template_length).is_err() {
        return Err("its template length is too large");
    }
    if record.name.len() > 254 {
        return Err("its name is longer than 254 characters");
    }
    if !record.qualities.is_empty() && record.qualities.len() != record.sequence.len() {
        return Err("it has another number of qualities than of bases");
    }
    let bases: u64 = record
        .cigar
        .iter()
        .filter(|op| op.kind.consumes_read())
        .map(|op| u64::from(op.len))
        .sum();
    if !record.cigar.is_empty()
        && !record.sequence.is_empty()
        && bases != record.sequence.len() as u64
    {
        return Err("its CIGAR string has another number of bases than the read");
    }
    Ok(())
}

/// The header of a BAM file: the text, and the sequences once more.
fn bam_header(text: &[u8], parsed: &sam::Header) -> io::Result<Vec<u8>> {
    let length = |length: usize| i32::try_from(length).map_err(invalid);
    let mut bytes = b"BAM\x01".to_vec();
    bytes.extend_from_slice(&length(text.len())?.to_le_bytes());
    bytes.extend_from_slice(text);
    let references = parsed.reference_sequences();
    bytes.extend_from_slice(&length(references.len())?.to_le_bytes());
    for (name, map) in references {
        bytes.extend_from_slice(&length(name.len() + 1)?.to_le_bytes());
        bytes.extend_from_slice(name);
        bytes.push(0);
        bytes.extend_from_slice(&length(usize::from(map.length()))?.to_le_bytes());
    }
    Ok(bytes)
}

/// The name as SAM and BAM have it.
fn name_of(record: &Record) -> &[u8] {
    if record.name.is_empty() {
        b"*"
    } else {
        &record.name
    }
}

/// Adds a record as a line of SAM text.
pub(crate) fn sam_line(whole: &WholeRecord, references: &[Vec<u8>], line: &mut Vec<u8>) {
    let record = &whole.record;
    let number = |line: &mut Vec<u8>, number: i64| {
        line.extend_from_slice(number.to_string().as_bytes());
        line.push(b'\t');
    };
    let place = |position: Option<u64>| position.map_or(0, |position| position as i64 + 1);
    let sequence = |id: Option<u32>| id.map_or(&b"*"[..], |id| &references[id as usize]);

    line.extend_from_slice(name_of(record));
    line.push(b'\t');
    number(line, i64::from(record.flags.0));
    line.extend_from_slice(sequence(record.reference_id));
    line.push(b'\t');
    number(line, place(record.position));
    number(line, i64::from(record.mapping_quality.unwrap_or(255)));
    if record.cigar.is_empty() {
        line.push(b'*');
    }
    for op in &record.cigar {
        line.extend_from_slice(op.len.to_string().as_bytes());
        line.push(op.kind.to_char());
    }
    line.push(b'\t');
    if record.mate_reference_id.is_some() && record.mate_reference_id == record.reference_id {
        line.push(b'=');
    } else {
        line.extend_from_slice(sequence(record.mate_reference_id));
    }
    line.push(b'\t');
    number(line, place(record.mate_position));
    number(line, record.template_length);
    if record.sequence.is_empty() {
        line.push(b'*');
    }
    line.extend_from_slice(&record.sequence);
    line.push(b'\t');
    if record.qualities.is_empty() {
        line.push(b'*');
    }
    line.extend(record.qualities.iter().map(|&quality| quality.min(93) + 33));
    whole.tags.write_sam(line);
    line.push(b'\n');
}

/// The number that BAM has for a base.
fn code(base: u8) -> u8 {
    b"=ACMGRSVTWYHKDBN"
        .iter()
        .position(|&letter| letter == base.to_ascii_uppercase())
        .map_or(15, |code| code as u8)
}

/// The number that BAM has for a CIGAR operation.
const fn operation(kind: CigarKind) -> u32 {
    match kind {
        CigarKind::Match => 0,
        CigarKind::Insertion => 1,
        CigarKind::Deletion => 2,
        CigarKind::Skip => 3,
        CigarKind::SoftClip => 4,
        CigarKind::HardClip => 5,
        CigarKind::Pad => 6,
        CigarKind::SequenceMatch => 7,
        CigarKind::SequenceMismatch => 8,
    }
}

/// The smallest bin of the index that holds positions `start..end`, by the
/// function of the SAM specification.
fn bin(start: i64, end: i64) -> u16 {
    let end = end - 1;
    for (shift, first) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if start >> shift == end >> shift {
            // Beyond 2^29, where no bin is, htslib cuts the number too.
            return (first + (start >> shift)) as u16;
        }
    }
    0
}

/// Adds a record as BAM stores it, without the length before it.
fn bam_record(whole: &WholeRecord, bytes: &mut Vec<u8>) -> Result<(), &'static str> {
    let record = &whole.record;
    let id = |id: Option<u32>| id.map_or(-1, |id| id as i32).to_le_bytes();
    let place = |position: Option<u64>| position.map_or(-1, |position| position as i32);
    let name = name_of(record);
    let start = i64::from(place(record.position));
    let span = if record.flags.is_unmapped() {
        1
    } else {
        record.reference_span().max(1)
    };
    let too_long = record.cigar.len() > MOST_OPERATIONS;
    let operations = if too_long { 2 } else { record.cigar.len() };
    if record.cigar.iter().any(|op| op.len >= 1 << 28) {
        return Err("a CIGAR operation is too long for BAM");
    }

    bytes.extend_from_slice(&id(record.reference_id));
    bytes.extend_from_slice(&place(record.position).to_le_bytes());
    bytes.push(name.len() as u8 + 1);
    bytes.push(record.mapping_quality.unwrap_or(255));
    bytes.extend_from_slice(&bin(start, start + span as i64).to_le_bytes());
    bytes.extend_from_slice(&(operations as u16).to_le_bytes());
    bytes.extend_from_slice(&record.flags.0.to_le_bytes());
    bytes.extend_from_slice(&(record.sequence.len() as u32).to_le_bytes());
    bytes.extend_from_slice(&id(record.mate_reference_id));
    bytes.extend_from_slice(&place(record.mate_position).to_le_bytes());
    bytes.extend_from_slice(&(record.template_length as i32).to_le_bytes());
    bytes.extend_from_slice(name);
    bytes.push(0);
    let packed = |len: u32, kind: CigarKind| (len << 4 | operation(kind)).to_le_bytes();
    if too_long {
        // The specification has a clip of all bases and a skip of the span
        // stand for the operations, which go into an optional field.
        let (bases, span) = (record.sequence.len(), record.reference_span());
        if bases >= 1 << 28 || span >= 1 << 28 {
            return Err("its CIGAR string is too long for BAM");
        }
        bytes.extend_from_slice(&packed(bases as u32, CigarKind::SoftClip));
        bytes.extend_from_slice(&packed(span as u32, CigarKind::Skip));
    } else {
        for op in &record.cigar {
            bytes.extend_from_slice(&packed(op.len, op.kind));
        }
    }
    bytes.extend(record.sequence.chunks(2).map(|pair| {
        let second = pair.get(1).map_or(0, |&base| code(base));
        code(pair[0]) << 4 | second
    }));
    if record.qualities.is_empty() {
        bytes.resize(bytes.len() + record.sequence.len(), 0xff);
    } else {
        bytes.extend_from_slice(&record.qualities);
    }
    bytes.extend_from_slice(whole.tags.as_bytes());
    if too_long {
        bytes.extend_from_slice(b"CGBI");
        bytes.extend_from_slice(&(record.cigar.len() as u32).to_le_bytes());
        for op in &record.cigar {
            bytes.extend_from_slice(&packed(op.len, op.kind));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::CigarOp;

    /// A read without a base on the reference is where its position is, not
    /// in the bin before; the number is that of samtools 1.25.
    #[test]
    fn a_read_of_insertions_is_in_the_bin_of_its_position() {
        let mut whole = WholeRecord::default();
        whole.record.reference_id = Some(0);
        whole.record.position = Some(16_384);
        whole.record.cigar = vec![CigarOp::new(CigarKind::Insertion, 4)];
        whole.record.sequence = b"TTTC".to_vec();
        let mut bytes = Vec::new();
        bam_record(&whole, &mut bytes).unwrap();
        assert_eq!(bytes[10..12], 4682_u16.to_le_bytes());
    }

    /// SAM has no letter for a quality above 93.
    #[test]
    fn qualities_stay_printable() {
        let mut whole = WholeRecord::default();
        whole.record.sequence = b"ACG".to_vec();
        whole.record.qualities = vec![0, 93, 200];
        let mut line = Vec::new();
        sam_line(&whole, &[], &mut line);
        assert!(line.ends_with(b"\tACG\t!~~\n"));
    }
}
