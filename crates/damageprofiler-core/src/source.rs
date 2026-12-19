//! Where records come from.
//!
//! [`RecordSource`] is the engine's only view of an input file. [`AlignmentFile`]
//! implements it for SAM, BAM and CRAM on top of noodles; nothing of that
//! library shows in the interface, so the choice stays reversible
//! (`docs/decisions/0001-hts-library.md`).
//!
//! A source hands out records in two ways: decoded one at a time
//! ([`RecordSource::read_record`]), or as a batch of records as the input
//! stores them ([`RecordSource::read_raw`]). Reading a batch costs little, so
//! one thread can read for many that decode and count
//! ([`pool`](crate::pool)).
//!
//! # CRAM
//!
//! A CRAM file packs its records in containers, some thousands in each, and
//! most of them as differences from the reference, so a record cannot be had
//! without unpacking its whole container and, as a rule, without the
//! reference ([`AlignmentFile::set_reference`]). A batch of a CRAM file is
//! therefore one container, which the thread that takes the batch unpacks
//! ([`RawRecords::unpack`]). Versions 3.0 and 3.1 are read
//! (`docs/decisions/0005-cram.md`).

mod cram;

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use noodles::sam::header::record::value::map::read_group;
use noodles::{bam, bgzf, sam};

use crate::record::{CigarKind, CigarOp, Flags, Record};
use crate::reference::ReferenceProvider;

pub use self::cram::ReferenceProblem;

/// One reference sequence of the input's header.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReferenceInfo {
    /// Name, as in `@SQ SN`.
    pub name: Vec<u8>,
    /// Length in bases, as in `@SQ LN`.
    pub length: u64,
}

/// One read group of the input's header.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReadGroupInfo {
    /// Identifier, as in `@RG ID`; what the `RG` tag of a read holds.
    pub id: Vec<u8>,
    /// Sample, as in `@RG SM`.
    pub sample: Option<Vec<u8>>,
    /// Library, as in `@RG LB`.
    pub library: Option<Vec<u8>>,
}

/// What the engine needs from the header of an alignment file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Header {
    /// The reference sequences in header order; [`Record::reference_id`] indexes this.
    pub references: Vec<ReferenceInfo>,
    /// The read groups in header order.
    pub read_groups: Vec<ReadGroupInfo>,
}

impl Header {
    /// The reference a record is aligned to, if it has one that the header knows.
    pub fn reference(&self, id: Option<u32>) -> Option<&ReferenceInfo> {
        self.references.get(id? as usize)
    }
}

/// Why records could not be read.
#[derive(Debug, thiserror::Error)]
pub enum ReadError {
    /// The file could not be opened.
    #[error("cannot open {}: {source}", path.display())]
    Open {
        /// The input file.
        path: PathBuf,
        /// The underlying error.
        source: io::Error,
    },
    /// The input has no bytes at all. A SAM file without header and without
    /// reads would look like this, but so does the output of a step that
    /// failed, and samtools refuses it as well.
    #[error("the input is empty: it has neither a header nor reads")]
    Empty,
    /// The input is compressed with gzip but is not BGZF, the block format of
    /// BAM and of files written by `bgzip`.
    #[error(
        "the input is gzip-compressed but not a BAM file. If it is compressed SAM, \
         decompress it or write it as BAM with `samtools view -b`"
    )]
    Gzip,
    /// The input is neither SAM nor BAM nor CRAM.
    #[error("the input is neither SAM nor BAM nor CRAM{hint}")]
    NotAlignments {
        /// What it looks like instead, if anything; starts with a separator.
        hint: &'static str,
    },
    /// The header is missing or malformed.
    #[error("cannot read the header: {0}")]
    Header(#[source] io::Error),
    /// The input ends inside its header or inside a record.
    #[error("the input is truncated: it ends in the middle of {what}")]
    Truncated {
        /// Where the input ends: `the header` or `record 5`.
        what: String,
    },
    /// The input is a CRAM file of a version that cannot be read: one before
    /// 3.0, or one that did not exist when this was written.
    #[error(
        "CRAM version {major}.{minor} is not supported, only 3.0 and 3.1. \
         `samtools view -C -o new.cram --output-fmt-option version=3.1` writes such a file"
    )]
    CramVersion {
        /// The major version in the first bytes of the file.
        major: u8,
        /// The minor version.
        minor: u8,
    },
    /// A record of a CRAM file needs bases of the reference, and they could
    /// not be had or are not those the file was written with.
    #[error("cannot read record {number}: {problem}")]
    Reference {
        /// Number of the first record that needs these bases, starting at 1.
        number: u64,
        /// What is wrong.
        problem: ReferenceProblem,
    },
    /// A record is malformed, or the file ends inside one.
    #[error("cannot read record {number}: {source}")]
    Record {
        /// Number of the record in the file, starting at 1.
        number: u64,
        /// The underlying error.
        source: io::Error,
    },
}

/// Records as the input stores them, before they are decoded.
///
/// A batch belongs to no source once it is read, so it can be decoded on
/// another thread.
pub trait RawRecords: Default + Send {
    /// Number of records.
    fn len(&self) -> usize;

    /// Whether there is no record.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The name of the record at `index`, as [`decode`](RawRecords::decode)
    /// gives it, without decoding the record.
    ///
    /// # Panics
    ///
    /// If `index` is not below [`len`](RawRecords::len).
    fn name(&self, index: usize) -> &[u8];

    /// Makes sure that the record at `index` can be named and decoded, and
    /// says why if it cannot. To be called before the record is
    /// [named](RawRecords::name), whether the record is wanted or not: a
    /// record that cannot be had has no name to tell.
    ///
    /// The records of a SAM or BAM file are always there. Those of a CRAM file
    /// are packed together, and the first call unpacks them all, on the
    /// thread that calls.
    ///
    /// # Panics
    ///
    /// If `index` is not below [`len`](RawRecords::len).
    fn unpack(&self, index: usize) -> Result<(), ReadError> {
        let _ = index;
        Ok(())
    }

    /// Lets go of the records, which are not needed any more, and keeps the
    /// buffers that the next batch can use. The length stays what it was.
    fn release(&mut self) {}

    /// Decodes the record at `index` into `record`, replacing its content and
    /// reusing its buffers.
    ///
    /// # Panics
    ///
    /// If `index` is not below [`len`](RawRecords::len).
    fn decode(&self, index: usize, record: &mut Record) -> Result<(), ReadError>;
}

/// How much goes into one batch of [`RecordSource::read_raw`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BatchSize {
    /// The most records.
    pub records: usize,
    /// The batch is closed once it holds this many bytes of records. A record
    /// is never split, so the last one may reach beyond.
    pub bytes: usize,
    /// Never more records than this. The two sizes above are what a batch
    /// should have, and an input whose records come in larger units, as the
    /// containers of a CRAM file, hands out a unit whole; this number it keeps
    /// to. [`usize::MAX`] where there is no such limit.
    pub most: usize,
}

impl BatchSize {
    /// 512 records, or fewer if they are long: a quarter of a megabyte.
    ///
    /// Between 256 and 8192 records the time of a run did not change when this
    /// was measured, on one thread or on sixteen; memory grows with the batch
    /// (`docs/decisions/0002-threads.md`).
    pub const DEFAULT: Self = Self {
        records: 512,
        bytes: 1 << 18,
        most: usize::MAX,
    };

    /// At most `records` records, whatever their size. At least one.
    pub const fn of_records(records: usize) -> Self {
        Self {
            records: if records == 0 { 1 } else { records },
            bytes: usize::MAX,
            most: usize::MAX,
        }
    }

    /// The same sizes with at most `most` records, whatever the units of the
    /// input.
    #[must_use]
    pub const fn at_most(self, most: usize) -> Self {
        Self {
            records: if most < self.records {
                most
            } else {
                self.records
            },
            most: if most < self.most { most } else { self.most },
            ..self
        }
    }
}

/// A stream of alignment records with a header.
pub trait RecordSource {
    /// A batch of records that are not decoded yet.
    type Raw: RawRecords;

    /// The header of the input.
    fn header(&self) -> &Header;

    /// Reads the next record into `record`, replacing its content and reusing its
    /// buffers. Returns `false` at the end of the input, leaving `record` cleared.
    fn read_record(&mut self, record: &mut Record) -> Result<bool, ReadError>;

    /// Reads up to `max` records into `batch`, reusing the records already in it.
    ///
    /// `batch` is truncated to the number of records read. Returns `false` when
    /// the input is exhausted and no record was read.
    fn next_batch(&mut self, batch: &mut Vec<Record>, max: usize) -> Result<bool, ReadError> {
        let mut filled = 0;
        while filled < max {
            if filled == batch.len() {
                batch.push(Record::default());
            }
            if !self.read_record(&mut batch[filled])? {
                break;
            }
            filled += 1;
        }
        batch.truncate(filled);
        Ok(filled > 0)
    }

    /// Reads the next records into `raw` without decoding them, replacing its
    /// content and reusing its buffers.
    ///
    /// Returns `false` when the input is exhausted and no record was read. On
    /// an error, `raw` holds the records that were read before it.
    fn read_raw(&mut self, raw: &mut Self::Raw, size: BatchSize) -> Result<bool, ReadError>;
}

/// A BGZF stream, unpacked on this thread or on others.
enum Blocks {
    Here(bgzf::io::Reader<Input>),
    Elsewhere(bgzf::io::MultithreadedReader<Input>),
}

impl Read for Blocks {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Here(reader) => reader.read(buffer),
            Self::Elsewhere(reader) => reader.read(buffer),
        }
    }

    fn read_exact(&mut self, buffer: &mut [u8]) -> io::Result<()> {
        match self {
            Self::Here(reader) => reader.read_exact(buffer),
            Self::Elsewhere(reader) => reader.read_exact(buffer),
        }
    }
}

impl BufRead for Blocks {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::Here(reader) => reader.fill_buf(),
            Self::Elsewhere(reader) => reader.fill_buf(),
        }
    }

    fn consume(&mut self, amount: usize) {
        match self {
            Self::Here(reader) => reader.consume(amount),
            Self::Elsewhere(reader) => reader.consume(amount),
        }
    }
}

type Input = Box<dyn BufRead + Send>;

/// The 28 bytes every BGZF file ends with: an empty block. A BAM file that
/// lacks them was cut off, at the end of a block if nothing else is wrong.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// How many of the last bytes of the input are remembered: as many as the
/// longer of the two ends that are looked for.
const TAIL: usize = cram::EOF.len();

/// The last bytes that came out of the raw input, and whether it has ended.
#[derive(Debug, Default)]
struct Tail {
    last: Vec<u8>,
    ended: bool,
}

/// Passes the raw input through and remembers its last bytes.
struct Tracked<R> {
    inner: R,
    tail: Arc<Mutex<Tail>>,
}

impl<R: Read> Read for Tracked<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buffer)?;
        // Reads are tens of kilobytes each, so this costs nothing per record.
        let mut tail = self.tail.lock().expect("no thread panics holding the lock");
        if n == 0 {
            tail.ended = !buffer.is_empty() || tail.ended;
        } else if n >= TAIL {
            tail.last.clear();
            tail.last.extend_from_slice(&buffer[n - TAIL..n]);
        } else {
            tail.last.extend_from_slice(&buffer[..n]);
            let excess = tail.last.len().saturating_sub(TAIL);
            tail.last.drain(..excess);
        }
        Ok(n)
    }
}

/// Whether a gzip stream is BGZF: its first member carries the `BC` field.
fn is_bgzf(start: &[u8]) -> bool {
    // ID1 ID2 CM FLG MTIME(4) XFL OS XLEN(2), then XLEN bytes of subfields.
    if start.len() < 12 || start[3] & 0x04 == 0 {
        return false;
    }
    let extra_len = usize::from(u16::from_le_bytes([start[10], start[11]]));
    let extra = &start[12..start.len().min(12 + extra_len)];
    let mut at = 0;
    while at + 4 <= extra.len() {
        if &extra[at..at + 2] == b"BC" {
            return true;
        }
        at += 4 + usize::from(u16::from_le_bytes([extra[at + 2], extra[at + 3]]));
    }
    false
}

/// Checks that text begins as a SAM file does: with a header line, or with a
/// line of at least eleven tab-separated fields.
fn check_sam_text(start: &[u8]) -> Result<(), ReadError> {
    let (line, complete) = match start.iter().position(|&byte| byte == b'\n') {
        Some(end) => (&start[..end], true),
        None => (start, false),
    };
    let is_header = line.len() >= 3
        && line[0] == b'@'
        && line[1].is_ascii_uppercase()
        && line[2].is_ascii_uppercase()
        && line
            .get(3)
            .is_none_or(|&byte| byte == b'\t' || byte == b'\r');
    let is_text = !line.is_empty()
        && line
            .iter()
            .all(|&byte| byte == b'\t' || !byte.is_ascii_control());
    let fields = line.split(|&byte| byte == b'\t').count();
    // A line that does not fit into the buffer is left to the parser.
    if is_header || (is_text && (fields >= 11 || !complete)) {
        return Ok(());
    }
    let hint = match line.first() {
        Some(b'>') => "; it looks like a FASTA file",
        Some(b'@') => "; it looks like a FASTQ file",
        _ => "",
    };
    Err(ReadError::NotAlignments { hint })
}

/// A read error of the header, with the end of the input told apart.
fn header_error(source: io::Error) -> ReadError {
    if source.kind() == io::ErrorKind::UnexpectedEof {
        ReadError::Truncated {
            what: "the header".into(),
        }
    } else {
        ReadError::Header(source)
    }
}

enum Format {
    Sam(sam::io::Reader<Input>, sam::Record),
    Bam(bam::io::Reader<Blocks>, bam::Record),
    Cram(cram::Containers),
}

/// How a complete input ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum End {
    /// Text: with a line feed.
    LineFeed,
    /// BGZF: with an empty block.
    Bgzf,
    /// CRAM: with an empty container.
    Cram,
}

/// The records of a [`RawBatch`], in the format of the input.
#[derive(Default)]
enum Stored {
    #[default]
    Nothing,
    /// Lines, and the header that names their reference sequences.
    Sam(Vec<sam::Record>, Arc<sam::Header>),
    Bam(Vec<bam::Record>),
    /// A container, shared with the batches that hold its other records, and
    /// the place of the first record of this batch in it.
    Cram(Arc<cram::Packed>, usize),
}

/// Records of an [`AlignmentFile`] as they came out of it: lines of SAM text,
/// the bytes of BAM records, or a container of a CRAM file.
#[derive(Default)]
pub struct RawBatch {
    stored: Stored,
    /// How many of the stored records belong to the batch; the others are
    /// buffers kept for the next one.
    len: usize,
    /// Number of the first record in the file, starting at 1.
    first: u64,
}

impl std::fmt::Debug for RawBatch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RawBatch")
            .field("records", &self.len)
            .field("first", &self.first)
            .finish_non_exhaustive()
    }
}

impl RawRecords for RawBatch {
    fn len(&self) -> usize {
        self.len
    }

    fn name(&self, index: usize) -> &[u8] {
        assert!(index < self.len, "record {index} of {}", self.len);
        let name = match &self.stored {
            Stored::Nothing => unreachable!("an empty batch has no record to name"),
            Stored::Sam(lines, _) => lines[index].name().map(|name| name.as_ref()),
            Stored::Bam(records) => records[index].name().map(|name| name.as_ref()),
            Stored::Cram(packed, start) => packed.name(start + index),
        };
        name.unwrap_or(NO_NAME)
    }

    fn unpack(&self, index: usize) -> Result<(), ReadError> {
        assert!(index < self.len, "record {index} of {}", self.len);
        match &self.stored {
            Stored::Cram(packed, start) => packed.unpack(start + index),
            _ => Ok(()),
        }
    }

    fn release(&mut self) {
        if matches!(self.stored, Stored::Cram(..)) {
            self.stored = Stored::Nothing;
        }
    }

    fn decode(&self, index: usize, record: &mut Record) -> Result<(), ReadError> {
        assert!(index < self.len, "record {index} of {}", self.len);
        record.clear();
        let decoded = match &self.stored {
            Stored::Nothing => unreachable!("an empty batch has no record to decode"),
            Stored::Sam(lines, header) => from_sam(&lines[index], header, record),
            Stored::Bam(records) => from_bam(&records[index], record),
            Stored::Cram(packed, start) => return packed.decode(start + index, record),
        };
        decoded.map_err(|source| {
            record.clear();
            record_error(self.first + index as u64, source)
        })
    }
}

/// A read error of a record, with the end of the input told apart.
fn record_error(number: u64, source: io::Error) -> ReadError {
    if source.kind() == io::ErrorKind::UnexpectedEof {
        ReadError::Truncated {
            what: format!("record {number}"),
        }
    } else {
        ReadError::Record { number, source }
    }
}

/// A SAM, BAM or CRAM file.
///
/// The format is recognised from the first bytes, not from the file name.
///
/// Records are delivered as they are stored, with these exceptions:
///
/// * Bases of a SAM file are folded to uppercase and `.` is read as `N`. A BAM
///   file written from the same text holds exactly that, so both formats give
///   the same records. htsjdk folds the case as well, and the numbers of
///   DamageProfiler 1.1 depend on it. The bases of a CRAM file are folded to
///   uppercase too; those that it takes from the reference would be in the
///   case of the reference otherwise.
/// * A missing mapping quality (255) is `None`. A CRAM file stores none for
///   an unmapped read, which is `None` as well, where samtools prints 0.
/// * A CRAM file gives a record the tags that were stored with it. Most
///   writers leave out `MD` and `NM`, which samtools makes up again when it
///   reads the file and this does not: the bases of the reference say the
///   same.
/// * A record of a CRAM file that was written without read names is named
///   `*`.
pub struct AlignmentFile {
    format: Format,
    header: Header,
    hts_header: Arc<sam::Header>,
    number: u64,
    /// The end of the raw input, for [`AlignmentFile::sign_of_a_cut`].
    tail: Arc<Mutex<Tail>>,
    /// The file the input is read from, if it is one.
    path: Option<PathBuf>,
    end: End,
}

impl std::fmt::Debug for AlignmentFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let format = match self.format {
            Format::Sam(..) => "SAM",
            Format::Bam(..) => "BAM",
            Format::Cram(..) => "CRAM",
        };
        f.debug_struct("AlignmentFile")
            .field("format", &format)
            .field("references", &self.header.references.len())
            .field("records_read", &self.number)
            .finish()
    }
}

const fn cigar_kind(kind: Kind) -> CigarKind {
    match kind {
        Kind::Match => CigarKind::Match,
        Kind::Insertion => CigarKind::Insertion,
        Kind::Deletion => CigarKind::Deletion,
        Kind::Skip => CigarKind::Skip,
        Kind::SoftClip => CigarKind::SoftClip,
        Kind::HardClip => CigarKind::HardClip,
        Kind::Pad => CigarKind::Pad,
        Kind::SequenceMatch => CigarKind::SequenceMatch,
        Kind::SequenceMismatch => CigarKind::SequenceMismatch,
    }
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn id(id: Option<io::Result<usize>>) -> io::Result<Option<u32>> {
    match id.transpose()? {
        Some(id) => u32::try_from(id)
            .map(Some)
            .map_err(|_| invalid("reference index too large")),
        None => Ok(None),
    }
}

fn position(position: Option<io::Result<noodles::core::Position>>) -> io::Result<Option<u64>> {
    // noodles positions are 1-based.
    Ok(position.transpose()?.map(|p| usize::from(p) as u64 - 1))
}

fn cigar_op<E>(op: Result<sam::alignment::record::cigar::Op, E>) -> io::Result<CigarOp>
where
    E: std::error::Error + Send + Sync + 'static,
{
    let op = op.map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let len = u32::try_from(op.len()).map_err(|_| invalid("CIGAR operation too long"))?;
    Ok(CigarOp::new(cigar_kind(op.kind()), len))
}

/// Keeps the three tags the engine reads; everything else is skipped.
fn tag(record: &mut Record, field: io::Result<(Tag, Value<'_>)>) -> io::Result<()> {
    let (tag, value) = field?;
    match (tag, value) {
        (Tag::MISMATCHED_POSITIONS, Value::String(md)) => record.md = Some(md.to_vec()),
        (Tag::READ_GROUP, Value::String(group)) => record.read_group = Some(group.to_vec()),
        (Tag::EDIT_DISTANCE, value) => {
            record.edit_distance = value.as_int().and_then(|n| u32::try_from(n).ok());
        }
        _ => {}
    }
    Ok(())
}

/// What a record without a name is called, in SAM and here.
const NO_NAME: &[u8] = b"*";

fn name(name: Option<&[u8]>, out: &mut Vec<u8>) {
    out.extend_from_slice(name.unwrap_or(NO_NAME));
}

fn from_bam(source: &bam::Record, record: &mut Record) -> io::Result<()> {
    name(source.name().map(|n| n.as_ref()), &mut record.name);
    record.flags = Flags(source.flags().bits());
    record.reference_id = id(source.reference_sequence_id())?;
    record.position = position(source.alignment_start())?;
    record.mapping_quality = source.mapping_quality().map(u8::from);
    for op in source.cigar().iter() {
        record.cigar.push(cigar_op(op)?);
    }
    record.sequence.extend(source.sequence().iter());
    let qualities = source.quality_scores();
    // A read without qualities stores 0xff for every base.
    if qualities.as_bytes().first() != Some(&0xff) {
        record.qualities.extend_from_slice(qualities.as_bytes());
    }
    record.mate_reference_id = id(source.mate_reference_sequence_id())?;
    record.mate_position = position(source.mate_alignment_start())?;
    record.template_length = i64::from(source.template_length());
    for field in source.data().iter() {
        tag(record, field)?;
    }
    Ok(())
}

fn from_sam(source: &sam::Record, header: &sam::Header, record: &mut Record) -> io::Result<()> {
    name(source.name().map(|n| n.as_ref()), &mut record.name);
    record.flags = Flags(source.flags()?.bits());
    record.reference_id = id(source.reference_sequence_id(header)).map_err(|error| match source
        .reference_sequence_name()
    {
        Some(name) => invalid(format!(
            "its reference sequence `{}` is not in the header (no @SQ line with this name)",
            String::from_utf8_lossy(name.as_ref())
        )),
        None => error,
    })?;
    record.position = position(source.alignment_start())?;
    record.mapping_quality = source.mapping_quality().transpose()?.map(u8::from);
    for op in source.cigar().iter() {
        record.cigar.push(cigar_op(op)?);
    }
    // What a BAM file of these reads would hold.
    record
        .sequence
        .extend(source.sequence().as_ref().iter().map(|&base| match base {
            b'.' => b'N',
            base => base.to_ascii_uppercase(),
        }));
    for quality in sam::alignment::record::QualityScores::iter(&source.quality_scores()) {
        record.qualities.push(quality?);
    }
    record.mate_reference_id = id(source.mate_reference_sequence_id(header))?;
    record.mate_position = position(source.mate_alignment_start())?;
    record.template_length = i64::from(source.template_length()?);
    for field in source.data().iter() {
        tag(record, field)?;
    }
    Ok(())
}

impl AlignmentFile {
    /// Opens a SAM, BAM or CRAM file and reads its header.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, ReadError> {
        Self::open_with(path, 0)
    }

    /// Opens a SAM, BAM or CRAM file and reads its header. The blocks of a
    /// BAM file or of compressed SAM text are unpacked on `unpackers` threads
    /// of their own, or on the reading thread if that is zero.
    pub fn open_with(path: impl AsRef<Path>, unpackers: usize) -> Result<Self, ReadError> {
        let path = path.as_ref();
        let open_error = |source| ReadError::Open {
            path: path.to_owned(),
            source,
        };
        if path.is_dir() {
            return Err(open_error(io::Error::other("it is a directory")));
        }
        let mut file = Self::from_reader_with(File::open(path).map_err(open_error)?, unpackers)?;
        file.path = Some(path.to_owned());
        Ok(file)
    }

    /// Reads SAM, BAM or CRAM from any stream and reads its header.
    ///
    /// SAM text may be compressed with `bgzip`. Anything else is refused with
    /// an error that says what the input looks like.
    pub fn from_reader(reader: impl Read + Send + 'static) -> Result<Self, ReadError> {
        Self::from_reader_with(reader, 0)
    }

    /// Reads SAM, BAM or CRAM from any stream and reads its header, unpacking
    /// the blocks of BAM or of compressed SAM text on `unpackers` threads of
    /// their own, or on the reading thread if that is zero.
    pub fn from_reader_with(
        reader: impl Read + Send + 'static,
        unpackers: usize,
    ) -> Result<Self, ReadError> {
        let tail = Arc::new(Mutex::new(Tail::default()));
        let tracked = Tracked {
            inner: reader,
            tail: Arc::clone(&tail),
        };
        let mut input: Input = Box::new(BufReader::with_capacity(1 << 16, tracked));
        let start = input.fill_buf().map_err(ReadError::Header)?;
        let compressed = start.starts_with(&[0x1f, 0x8b]);
        let mut end = if compressed { End::Bgzf } else { End::LineFeed };
        let (format, hts_header) = if start.is_empty() {
            return Err(ReadError::Empty);
        } else if start.starts_with(cram::MAGIC) {
            match start[cram::MAGIC.len()..] {
                [3, 0 | 1, ..] => {}
                [major, minor, ..] => return Err(ReadError::CramVersion { major, minor }),
                _ => return Err(header_error(io::ErrorKind::UnexpectedEof.into())),
            }
            end = End::Cram;
            let mut reader = noodles::cram::io::Reader::new(cram::Copied::new(input));
            let header = reader.read_header();
            // The library takes a header that stops early for a shorter
            // header. The input has more to give after a whole one, if only
            // the container that closes it, so its end was not seen yet.
            if tail
                .lock()
                .expect("no thread panics holding the lock")
                .ended
            {
                return Err(header_error(io::ErrorKind::UnexpectedEof.into()));
            }
            let header = header.map_err(header_error)?;
            (Format::Cram(cram::Containers::new(reader)), header)
        } else if compressed {
            if !is_bgzf(start) {
                return Err(ReadError::Gzip);
            }
            // The whole input, if it is that short: only the closing block.
            let only_the_end = start == BGZF_EOF;
            let mut blocks = match NonZero::new(unpackers) {
                None => Blocks::Here(bgzf::io::Reader::new(input)),
                Some(unpackers) => Blocks::Elsewhere(
                    bgzf::io::MultithreadedReader::with_worker_count(unpackers, input),
                ),
            };
            let unpacked = blocks.fill_buf().map_err(header_error)?;
            if unpacked.is_empty() {
                // No data in the first block. The reader takes the end of the
                // input inside a block header for the end of the file.
                return Err(if only_the_end {
                    ReadError::Empty
                } else {
                    ReadError::Truncated {
                        what: "its first block".into(),
                    }
                });
            }
            let is_bam = unpacked.starts_with(b"BAM\x01");
            if is_bam {
                let mut reader = bam::io::Reader::from(blocks);
                let header = reader.read_header().map_err(header_error)?;
                (Format::Bam(reader, bam::Record::default()), header)
            } else {
                check_sam_text(blocks.fill_buf().map_err(header_error)?)?;
                let text: Input = Box::new(blocks);
                let mut reader = sam::io::Reader::new(text);
                let header = reader.read_header().map_err(header_error)?;
                (Format::Sam(reader, sam::Record::default()), header)
            }
        } else {
            check_sam_text(start)?;
            let mut reader = sam::io::Reader::new(input);
            let header = reader.read_header().map_err(header_error)?;
            (Format::Sam(reader, sam::Record::default()), header)
        };
        let references = hts_header
            .reference_sequences()
            .iter()
            .map(|(name, map)| ReferenceInfo {
                name: name.to_vec(),
                length: usize::from(map.length()) as u64,
            })
            .collect();
        let read_groups = hts_header
            .read_groups()
            .iter()
            .map(|(id, map)| {
                let field = |tag| map.other_fields().get(&tag).map(|value| value.to_vec());
                ReadGroupInfo {
                    id: id.to_vec(),
                    sample: field(read_group::tag::SAMPLE),
                    library: field(read_group::tag::LIBRARY),
                }
            })
            .collect();
        Ok(Self {
            format,
            header: Header {
                references,
                read_groups,
            },
            hts_header: Arc::new(hts_header),
            number: 0,
            tail,
            path: None,
            end,
        })
    }

    /// Gives the file the reference that its reads were mapped to, before the
    /// first record is read.
    ///
    /// A CRAM file needs it to give its records, unless it was written with
    /// the reference in it or without one; the bases are compared with the
    /// checksums in the file wherever the file has them. For SAM and BAM this
    /// does nothing.
    pub fn set_reference(&mut self, reference: Arc<dyn ReferenceProvider>) {
        if let Format::Cram(containers) = &mut self.format {
            containers.set_reference(reference);
        }
    }

    /// Whether the input is unpacked by threads of its own, as a BAM file
    /// that was opened with some is. If not, the threads that count are the
    /// only ones at work.
    pub fn has_unpackers(&self) -> bool {
        match &self.format {
            Format::Bam(reader, _) => matches!(reader.get_ref(), Blocks::Elsewhere(_)),
            Format::Sam(..) | Format::Cram(_) => false,
        }
    }

    /// For an input that has been read to its end: what is wrong with the end,
    /// if something is. The text completes "the input ...".
    ///
    /// * A BAM file or compressed SAM file ends with the empty block that closes
    ///   a BGZF file. Without it the file was most likely cut off at the end of
    ///   a block, and reads are missing without any record being damaged.
    /// * A SAM file ends with a line feed. Without it the last line may have
    ///   lost its end, and with it tags such as `MD`, and still be a valid
    ///   record.
    /// * A CRAM file ends with an empty container. Without it the file was
    ///   most likely cut off between two containers.
    ///
    /// samtools warns in the first and the last case and reads on; so does
    /// this.
    ///
    /// Of an input that was not read to its end, which happens when a run
    /// stops at a record it cannot use or because it has counted as many
    /// reads as it was to count, the end is looked up in the file. For a
    /// stream that is not possible, and the answer is `None`. With threads
    /// that unpack, how far a stream has been read when the run stops depends
    /// on their timing, so for a stream that ends badly the answer after
    /// such a run can be either.
    pub fn sign_of_a_cut(&self) -> Option<&'static str> {
        let last = {
            let tail = self.tail.lock().expect("no thread panics holding the lock");
            tail.ended.then(|| tail.last.clone())
        };
        let last = match (last, &self.path) {
            (Some(last), _) => last,
            (None, Some(path)) => end_of(path).ok()?,
            (None, None) => return None,
        };
        match self.end {
            End::Bgzf => (!last.ends_with(&BGZF_EOF))
                .then_some("does not end with the end-of-file block of a BAM file"),
            End::LineFeed => {
                (last.last() != Some(&b'\n')).then_some("does not end with a line feed")
            }
            End::Cram => (!last.ends_with(&cram::EOF))
                .then_some("does not end with the end-of-file container of a CRAM file"),
        }
    }
}

/// The last bytes of a file, as many as are remembered of a stream.
fn end_of(path: &Path) -> io::Result<Vec<u8>> {
    let mut file = File::open(path)?;
    let length = file.metadata()?.len();
    file.seek(SeekFrom::Start(length.saturating_sub(TAIL as u64)))?;
    let mut last = Vec::with_capacity(TAIL);
    file.read_to_end(&mut last)?;
    Ok(last)
}

impl RecordSource for AlignmentFile {
    type Raw = RawBatch;

    fn header(&self) -> &Header {
        &self.header
    }

    fn read_record(&mut self, record: &mut Record) -> Result<bool, ReadError> {
        record.clear();
        let number = self.number + 1;
        let read = match &mut self.format {
            Format::Sam(reader, buffer) => reader.read_record(buffer).and_then(|n| {
                if n > 0 {
                    from_sam(buffer, &self.hts_header, record)?;
                }
                Ok(n > 0)
            }),
            Format::Bam(reader, buffer) => reader.read_record(buffer).and_then(|n| {
                if n > 0 {
                    from_bam(buffer, record)?;
                }
                Ok(n > 0)
            }),
            Format::Cram(containers) => {
                let read = containers.read_record(&self.hts_header, self.number, record);
                self.number += u64::from(matches!(read, Ok(true)));
                return read;
            }
        };
        match read {
            Ok(true) => {
                self.number = number;
                Ok(true)
            }
            Ok(false) => Ok(false),
            Err(source) => {
                record.clear();
                Err(record_error(number, source))
            }
        }
    }

    fn read_raw(&mut self, raw: &mut RawBatch, size: BatchSize) -> Result<bool, ReadError> {
        raw.len = 0;
        raw.first = self.number + 1;
        // The buffers of an earlier batch are used again if they are of this format.
        match (&mut self.format, &mut raw.stored) {
            (Format::Sam(..), Stored::Sam(_, header)) if Arc::ptr_eq(header, &self.hts_header) => {}
            (Format::Bam(..), Stored::Bam(_)) => {}
            (Format::Sam(..), stored) => {
                *stored = Stored::Sam(Vec::new(), Arc::clone(&self.hts_header));
            }
            (Format::Bam(..), stored) => *stored = Stored::Bam(Vec::new()),
            (Format::Cram(containers), stored) => {
                // One container or what is left of one, however many records
                // that is, unless fewer are asked for.
                *stored = Stored::Nothing;
                let Some((packed, start, len)) =
                    containers.next(&self.hts_header, self.number, size.most)?
                else {
                    return Ok(false);
                };
                *stored = Stored::Cram(packed, start);
                raw.len = len;
                self.number += len as u64;
                return Ok(true);
            }
        }
        let mut bytes = 0usize;
        while raw.len < size.records && bytes < size.bytes {
            let read = match (&mut self.format, &mut raw.stored) {
                (Format::Sam(reader, _), Stored::Sam(lines, _)) => {
                    if raw.len == lines.len() {
                        lines.push(sam::Record::default());
                    }
                    reader.read_record(&mut lines[raw.len])
                }
                (Format::Bam(reader, _), Stored::Bam(records)) => {
                    if raw.len == records.len() {
                        records.push(bam::Record::default());
                    }
                    reader.read_record(&mut records[raw.len])
                }
                _ => unreachable!("the batch was given the format of the input above"),
            };
            match read {
                Ok(0) => break,
                Ok(n) => {
                    bytes = bytes.saturating_add(n);
                    raw.len += 1;
                    self.number += 1;
                }
                Err(source) => return Err(record_error(self.number + 1, source)),
            }
        }
        Ok(raw.len > 0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bgzf_is_told_from_other_gzip() {
        assert!(is_bgzf(&BGZF_EOF));
        // gzip without extra field.
        assert!(!is_bgzf(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 3, 3, 0, 0, 0]));
        // An extra field that is not BC, then one that is.
        let mut other = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 4, 0];
        other.extend_from_slice(b"XY\0\0");
        assert!(!is_bgzf(&other));
        other[10] = 10;
        other.extend_from_slice(b"BC\x02\0\x1b\0");
        assert!(is_bgzf(&other));
        // Too short to tell.
        assert!(!is_bgzf(&BGZF_EOF[..11]));
    }

    #[test]
    fn sam_text_starts_with_a_header_or_eleven_fields() {
        let ok = |text: &[u8]| check_sam_text(text).is_ok();
        assert!(ok(b"@HD\tVN:1.6\n"));
        assert!(ok(b"@SQ\tSN:chr1\tLN:5\n"));
        assert!(ok(b"@CO\n"));
        assert!(ok(b"@HD\r\n"));
        assert!(ok(b"r\t0\tchr1\t1\t37\t4M\t*\t0\t0\tACGT\tIIII\n"));
        assert!(ok(b"r\t0\tchr1\t1\t37\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"));
        // A first line that does not end within the buffer is the parser's business.
        assert!(ok(b"r\t0\tchr1\t1\t37\t40000M\t*\t0\t0\tACGTACGT"));

        let hint = |text: &[u8]| match check_sam_text(text) {
            Err(ReadError::NotAlignments { hint }) => hint,
            other => panic!("{other:?}"),
        };
        assert_eq!(hint(b">chr1\nACGT\n"), "; it looks like a FASTA file");
        assert_eq!(
            hint(b"@read1\nACGT\n+\nIIII\n"),
            "; it looks like a FASTQ file"
        );
        assert_eq!(hint(b"@hd\tVN:1.6\n"), "; it looks like a FASTQ file");
        assert_eq!(hint(b"r\t0\tchr1\t1\t37\t4M\t*\t0\t0\tACGT\n"), "");
        assert_eq!(hint(b"\x00\x01\x02binary"), "");
        assert_eq!(hint(b""), "");
        assert_eq!(hint(b"\n"), "");
    }

    #[test]
    fn the_end_of_the_input_is_remembered() {
        let tail = Arc::new(Mutex::new(Tail::default()));
        let data: Vec<u8> = (0..100u8).collect();
        let mut reader = Tracked {
            inner: &data[..],
            tail: Arc::clone(&tail),
        };
        // In pieces smaller and larger than the 38 bytes that are kept.
        let mut buffer = [0u8; 40];
        for size in [5, 7, 40, 3, 40, 40] {
            let _ = reader.read(&mut buffer[..size]).unwrap();
        }
        // All 100 bytes are out, but the end has not been seen yet.
        assert!(!tail.lock().unwrap().ended);
        assert_eq!(reader.read(&mut buffer).unwrap(), 0);
        assert!(tail.lock().unwrap().ended);
        assert_eq!(tail.lock().unwrap().last, &data[62..]);
    }
}
