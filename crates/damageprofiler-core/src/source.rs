//! Where records come from.
//!
//! [`RecordSource`] is the engine's only view of an input file. [`AlignmentFile`]
//! implements it for SAM and BAM on top of noodles; nothing of that library
//! shows in the interface, so the choice stays reversible
//! (`docs/decisions/0001-hts-library.md`). CRAM follows with issue M2-05.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use noodles::{bam, bgzf, sam};

use crate::record::{CigarKind, CigarOp, Flags, Record};

/// One reference sequence of the input's header.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReferenceInfo {
    /// Name, as in `@SQ SN`.
    pub name: Vec<u8>,
    /// Length in bases, as in `@SQ LN`.
    pub length: u64,
}

/// What the engine needs from the header of an alignment file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Header {
    /// The reference sequences in header order; [`Record::reference_id`] indexes this.
    pub references: Vec<ReferenceInfo>,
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
    /// The header is missing or malformed.
    #[error("cannot read the header: {0}")]
    Header(#[source] io::Error),
    /// The input is a CRAM file, which this version cannot read yet.
    #[error("CRAM input is not supported yet")]
    Cram,
    /// A record is malformed, or the file ends inside one.
    #[error("cannot read record {number}: {source}")]
    Record {
        /// Number of the record in the file, starting at 1.
        number: u64,
        /// The underlying error.
        source: io::Error,
    },
}

/// A stream of alignment records with a header.
pub trait RecordSource {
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
}

type Input = Box<dyn BufRead + Send>;

enum Format {
    Sam(sam::io::Reader<Input>, sam::Record),
    Bam(bam::io::Reader<bgzf::io::Reader<Input>>, bam::Record),
}

/// A SAM or BAM file.
///
/// The format is recognised from the first bytes, not from the file name.
///
/// Records are delivered as they are stored, with two exceptions:
///
/// * Bases of a SAM file are folded to uppercase and `.` is read as `N`. A BAM
///   file written from the same text holds exactly that, so both formats give
///   the same records. htsjdk folds the case as well, and the numbers of
///   DamageProfiler 1.1 depend on it.
/// * A missing mapping quality (255) is `None`.
pub struct AlignmentFile {
    format: Format,
    header: Header,
    hts_header: sam::Header,
    number: u64,
}

impl std::fmt::Debug for AlignmentFile {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let format = match self.format {
            Format::Sam(..) => "SAM",
            Format::Bam(..) => "BAM",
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

fn name(name: Option<&[u8]>, out: &mut Vec<u8>) {
    out.extend_from_slice(name.unwrap_or(b"*"));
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
    record.reference_id = id(source.reference_sequence_id(header))?;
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
    /// Opens a SAM or BAM file and reads its header.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, ReadError> {
        let path = path.as_ref();
        let file = File::open(path).map_err(|source| ReadError::Open {
            path: path.to_owned(),
            source,
        })?;
        Self::from_reader(file)
    }

    /// Reads SAM or BAM from any stream and reads its header.
    pub fn from_reader(reader: impl Read + Send + 'static) -> Result<Self, ReadError> {
        let mut input: Input = Box::new(BufReader::with_capacity(1 << 16, reader));
        let start = input.fill_buf().map_err(ReadError::Header)?;
        let (format, hts_header) = if start.is_empty() {
            return Err(ReadError::Empty);
        } else if start.starts_with(b"CRAM") {
            return Err(ReadError::Cram);
        } else if start.starts_with(&[0x1f, 0x8b]) {
            let mut reader = bam::io::Reader::new(input);
            let header = reader.read_header().map_err(ReadError::Header)?;
            (Format::Bam(reader, bam::Record::default()), header)
        } else {
            let mut reader = sam::io::Reader::new(input);
            let header = reader.read_header().map_err(ReadError::Header)?;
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
        Ok(Self {
            format,
            header: Header { references },
            hts_header,
            number: 0,
        })
    }
}

impl RecordSource for AlignmentFile {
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
        };
        match read {
            Ok(true) => {
                self.number = number;
                Ok(true)
            }
            Ok(false) => Ok(false),
            Err(source) => {
                record.clear();
                Err(ReadError::Record { number, source })
            }
        }
    }
}
