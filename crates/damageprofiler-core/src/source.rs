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
//!
//! # Reads of some places
//!
//! When only the reads of some places are counted
//! ([`Selection`]), a BAM or CRAM file with an index
//! next to it need not be read whole: [`AlignmentFile::read_only`] leaves
//! out the parts that hold no such read. What is read then still holds other
//! reads, so the selection is asked about every record all the same, and the
//! counts are those of the whole file.

mod cram;
mod fields;
mod index;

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
use crate::selection::{Place, Selection};
use crate::sink::WholeRecord;

pub use self::cram::ReferenceProblem;
pub(crate) use self::cram::WholeReference;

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

    /// Where the record at `index` is aligned, as the record that
    /// [`decode`](RawRecords::decode) gives says it
    /// ([`Place::of`]), without decoding the record. `None` if that cannot be
    /// told without decoding it.
    ///
    /// # Panics
    ///
    /// If `index` is not below [`len`](RawRecords::len).
    fn place(&self, index: usize) -> Option<Place> {
        let _ = index;
        None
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

    /// Decodes the record at `index` with all its optional fields, to be
    /// written again.
    ///
    /// A record of a CRAM file gets `MD` and `NM`, if it is stored without
    /// them and the reference was given, and an unmapped read the mapping
    /// quality 0, as samtools has it.
    ///
    /// # Panics
    ///
    /// If `index` is not below [`len`](RawRecords::len), or if the batch is of
    /// a CRAM file and [`AlignmentFile::keep_tags`] was not called.
    fn whole(&self, index: usize, whole: &mut WholeRecord) -> Result<(), ReadError>;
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

/// A BGZF stream, unpacked on this thread or on others. That of a file can
/// be read from another place on.
enum Blocks {
    Here(bgzf::io::Reader<Input>),
    Elsewhere(bgzf::io::MultithreadedReader<Input>),
    FileHere(bgzf::io::Reader<BufReader<File>>),
    FileElsewhere(bgzf::io::MultithreadedReader<File>),
}

/// The same for the reader of each kind.
macro_rules! blocks {
    ($blocks:expr, $reader:ident => $what:expr) => {
        match $blocks {
            Blocks::Here($reader) => $what,
            Blocks::Elsewhere($reader) => $what,
            Blocks::FileHere($reader) => $what,
            Blocks::FileElsewhere($reader) => $what,
        }
    };
}

impl Blocks {
    /// Where the next byte comes from: the block and the place in it.
    fn at(&self) -> bgzf::VirtualPosition {
        blocks!(self, reader => reader.virtual_position())
    }

    /// Reads on from another place of the file.
    fn go_to(&mut self, place: bgzf::VirtualPosition) -> io::Result<()> {
        use bgzf::io::Seek as _;
        match self {
            Self::FileHere(reader) => reader.seek_to_virtual_position(place).map(drop),
            Self::FileElsewhere(reader) => reader.seek_to_virtual_position(place).map(drop),
            Self::Here(_) | Self::Elsewhere(_) => {
                unreachable!("only a file is read in parts")
            }
        }
    }
}

impl Read for Blocks {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        blocks!(self, reader => reader.read(buffer))
    }

    fn read_exact(&mut self, buffer: &mut [u8]) -> io::Result<()> {
        blocks!(self, reader => reader.read_exact(buffer))
    }
}

impl BufRead for Blocks {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        blocks!(self, reader => reader.fill_buf())
    }

    fn consume(&mut self, amount: usize) {
        blocks!(self, reader => reader.consume(amount));
    }
}

/// The stretches of a BAM file that are read, when not all of it is.
struct Parts {
    chunks: std::vec::IntoIter<index::Chunk>,
    /// Where the stretch that is being read ends.
    end: Option<bgzf::VirtualPosition>,
}

impl Parts {
    /// Puts the reader where the next record is to be read from. `false`
    /// when there is none.
    ///
    /// The reader only ever goes forward, so no record is read twice and
    /// all come in the order of the file, whatever the index says. A record
    /// that begins before the end of a stretch is read; if the place after
    /// the last byte of a block is written as the place before the first of
    /// the next, that is one record more than the stretch has, and the next
    /// stretch may begin with it.
    fn next(&mut self, blocks: &mut Blocks) -> io::Result<bool> {
        loop {
            let at = blocks.at();
            if let Some(end) = self.end
                && at < end
            {
                return Ok(true);
            }
            let Some((start, end)) = self.chunks.next() else {
                self.end = None;
                return Ok(false);
            };
            if start > at {
                blocks.go_to(start)?;
            }
            self.end = Some(end);
        }
    }
}

/// Two stretches of a BAM file that are closer than this many bytes are read
/// as one, with what lies between them: a block at most, which is unpacked
/// sooner than another place is gone to. With two blocks, 2,000 regions
/// spread over a chromosome took 0.79 s in place of 0.49 s
/// (`docs/decisions/0006-places.md`).
const GAP: u64 = 1 << 16;

/// The same when threads of their own unpack. Going elsewhere stops their
/// reader and starts it again, which costs far more than on one thread. The
/// 2,000 regions took 0.22 s on sixteen threads with this gap, as long as
/// the whole file; 0.27 s with a quarter of it and 1.65 s with a sixteenth.
const GAP_WITH_UNPACKERS: u64 = 1 << 20;

/// Reads the next record of a BAM file, of the parts that are read if not
/// all of it is. Gives the number of bytes, 0 at the end.
fn read_bam(
    reader: &mut bam::io::Reader<Blocks>,
    parts: Option<&mut Parts>,
    record: &mut bam::Record,
) -> io::Result<usize> {
    if let Some(parts) = parts
        && !parts.next(reader.get_mut())?
    {
        return Ok(0);
    }
    reader.read_record(record)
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

// One of these is kept for an open file, so the room that the largest of
// them takes is taken once.
#[allow(clippy::large_enum_variant)]
enum Format {
    Sam(sam::io::Reader<Input>, sam::Record),
    Bam(bam::io::Reader<Blocks>, bam::Record, Option<Parts>),
    Cram(cram::Containers),
}

/// What became of the index of a file when only the reads of some places
/// were asked for ([`AlignmentFile::read_only`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IndexUse {
    /// There is none to use: the input is a stream or SAM text, or no index
    /// lies next to it. The whole input is read.
    NoIndex,
    /// Only the parts of the file that the index names are read.
    Used {
        /// The index.
        index: PathBuf,
        /// Whether the index was written before the file was last changed.
        /// If the file is another since, the index leads to the wrong places
        /// and reads are missed.
        older: bool,
    },
    /// There is an index and it cannot be used. The whole file is read.
    NotUsed {
        /// The index.
        index: PathBuf,
        /// Why not; completes "the index ...".
        why: String,
    },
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

/// How large the records at the start of a BAM file are, which says how the
/// work on the file divides between unpacking it and counting its reads.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RecordSizes {
    /// Mean number of bytes a record takes in the file, packed as it is.
    pub packed: f64,
    /// Mean number of bases of a record.
    pub bases: f64,
}

impl RecordSizes {
    /// As much of the unpacked file is looked at: some sixteen blocks, so
    /// that it matters little that only whole blocks can be measured.
    const ENOUGH: usize = 1 << 20;

    /// The sizes of the first records of a BAM file, a megabyte of them.
    /// `None` for any other input, for one of less than a block, and for
    /// one that cannot be read, which is told when it is opened to be
    /// counted.
    ///
    /// `None` also for a path that is not a file on disk, such as a named
    /// pipe or `/dev/stdin`: what is read from a stream is gone from it.
    pub fn at_the_start_of(path: impl AsRef<Path>) -> Option<Self> {
        Self::of(&File::open(path).ok()?)
    }

    /// The sizes of the first records of an open BAM file, from where it
    /// stands. It stands there afterwards too.
    fn of(file: &File) -> Option<Self> {
        let mut file = AlignmentFile::from_reader(Aside::of(file)?).ok()?;
        let at = |file: &AlignmentFile| match &file.format {
            Format::Bam(reader, ..) => Some(reader.get_ref().at()),
            Format::Sam(..) | Format::Cram(_) => None,
        };
        let start = at(&file)?;
        let (mut records, mut bytes, mut bases) = (0usize, 0usize, 0usize);
        let mut raw = RawBatch::default();
        while bytes < Self::ENOUGH {
            // An error after the first records is none here.
            let more = file.read_raw(&mut raw, BatchSize::DEFAULT).unwrap_or(false);
            let Stored::Bam(batch) = &raw.stored else {
                break;
            };
            // What the format stores for a record (SAM specification,
            // section 4.2): 36 bytes of fixed fields, the name and the zero
            // that ends it, four bytes for an operation of the CIGAR, half a
            // byte for a base, a byte for its quality, and the tags.
            for record in &batch[..raw.len] {
                records += 1;
                bases += record.sequence().len();
                bytes += 36
                    + record.name().map_or(1, |name| name.len() + 1)
                    + 4 * record.cigar().len()
                    + record.sequence().as_bytes().len()
                    + record.quality_scores().as_bytes().len()
                    + record.data().as_bytes().len();
            }
            if !more {
                break;
            }
        }
        // The blocks that were read whole, packed and unpacked: the reader
        // tells the block it is in and how far into it.
        let end = at(&file)?;
        let packed = end.compressed().checked_sub(start.compressed())?;
        let unpacked = (bytes + usize::from(start.uncompressed()))
            .checked_sub(usize::from(end.uncompressed()))?;
        if records == 0 || packed == 0 || unpacked == 0 {
            return None;
        }
        let bytes_of_a_record = bytes as f64 / records as f64;
        Some(Self {
            packed: bytes_of_a_record * packed as f64 / unpacked as f64,
            bases: bases as f64 / records as f64,
        })
    }

    /// The share of the work on a file of such records that unpacking it is,
    /// for [`Threads::unpacking`](crate::pool::Threads::unpacking).
    ///
    /// Unpacking costs by the packed byte. Decoding and counting a read
    /// costs a fixed amount and a little for every base. So a file of short
    /// reads is mostly counting, and one of long reads, or of reads with
    /// much that does not pack well, mostly unpacking. The three numbers are
    /// nanoseconds on the one machine they were measured on
    /// (`docs/decisions/0007-speed.md`); only what they are to each other
    /// matters here.
    pub fn share_of_unpacking(self) -> f64 {
        const PER_PACKED_BYTE: f64 = 2.4;
        const PER_READ: f64 = 215.0;
        const PER_BASE: f64 = 1.35;
        let unpacking = PER_PACKED_BYTE * self.packed;
        unpacking / (unpacking + PER_READ + PER_BASE * self.bases)
    }
}

/// A file on disk that is read from where it stands without being moved from
/// there.
///
/// A second handle of a file does not always have a place of its own:
/// `/dev/stdin` and `/dev/fd/N` give, on some systems, the handle that the
/// program already has, and reading from it would take the bytes away from
/// whoever reads next. So every read here names its place.
struct Aside {
    file: File,
    at: u64,
}

impl Aside {
    /// `None` for what is not a file on disk, and where the system has no
    /// reading at a named place.
    fn of(file: &File) -> Option<Self> {
        if !cfg!(unix) || !file.metadata().ok()?.is_file() {
            return None;
        }
        let mut file = file.try_clone().ok()?;
        // Asking where the file stands does not move it.
        let at = file.stream_position().ok()?;
        Some(Self { file, at })
    }
}

impl Read for Aside {
    #[cfg(unix)]
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let read = std::os::unix::fs::FileExt::read_at(&self.file, buffer, self.at)?;
        self.at += read as u64;
        Ok(read)
    }

    #[cfg(not(unix))]
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        let _ = (&self.file, self.at);
        Err(io::ErrorKind::Unsupported.into())
    }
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

    fn place(&self, index: usize) -> Option<Place> {
        assert!(index < self.len, "record {index} of {}", self.len);
        match &self.stored {
            Stored::Nothing => unreachable!("an empty batch has no record to place"),
            Stored::Sam(lines, header) => {
                let line = &lines[index];
                place(
                    line.flags().map(|flags| Flags(flags.bits())),
                    id(line.reference_sequence_id(header)),
                    position(line.alignment_start()),
                    line.cigar().iter().map(cigar_op),
                )
            }
            Stored::Bam(records) => {
                let record = &records[index];
                place(
                    Ok(Flags(record.flags().bits())),
                    id(record.reference_sequence_id()),
                    position(record.alignment_start()),
                    record.cigar().iter().map(cigar_op),
                )
            }
            Stored::Cram(packed, start) => packed.place(start + index),
        }
    }

    fn release(&mut self) {
        if matches!(self.stored, Stored::Cram(..)) {
            self.stored = Stored::Nothing;
        }
    }

    fn decode(&self, index: usize, record: &mut Record) -> Result<(), ReadError> {
        assert!(index < self.len, "record {index} of {}", self.len);
        let mut spare = Spare::of(record);
        let decoded = match &self.stored {
            Stored::Nothing => unreachable!("an empty batch has no record to decode"),
            Stored::Sam(lines, header) => from_sam(&lines[index], header, record, &mut spare),
            Stored::Bam(records) => from_bam(&records[index], record, &mut spare),
            Stored::Cram(packed, start) => {
                return packed.decode(start + index, record, &mut spare);
            }
        };
        decoded.map_err(|source| {
            record.clear();
            record_error(self.first + index as u64, source)
        })
    }

    fn whole(&self, index: usize, whole: &mut WholeRecord) -> Result<(), ReadError> {
        self.decode(index, &mut whole.record)?;
        let tags = &mut whole.tags;
        tags.clear();
        let kept = match &self.stored {
            Stored::Nothing => unreachable!("an empty batch has no record to decode"),
            Stored::Sam(lines, _) => lines[index].data().iter().try_for_each(|field| {
                let (tag, value) = field?;
                tags.push(*tag.as_ref(), &value)
            }),
            Stored::Bam(records) => tags.copy_from(records[index].data().as_bytes()).map(|()| {
                // The operations of a CIGAR string that is too long for
                // its place are kept in this field, and were read from it.
                if whole.record.cigar.len() > MOST_OPERATIONS {
                    tags.remove(*b"CG");
                }
            }),
            Stored::Cram(packed, start) => {
                if whole.record.flags.is_unmapped() {
                    whole.record.mapping_quality.get_or_insert(0);
                }
                tags.copy_from(packed.tags(start + index))
            }
        };
        kept.map_err(|source| record_error(self.first + index as u64, source))
    }
}

/// The most CIGAR operations that a BAM record has room for.
pub(crate) const MOST_OPERATIONS: usize = 65_535;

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
    /// The header as it is written in the file.
    header_text: Vec<u8>,
    hts_header: Arc<sam::Header>,
    number: u64,
    /// The end of the raw input, for [`AlignmentFile::sign_of_a_cut`].
    tail: Arc<Mutex<Tail>>,
    /// The file the input is read from, if it is one.
    path: Option<PathBuf>,
    end: End,
    /// How many threads of their own unpack the blocks of BGZF.
    unpackers: usize,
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

/// The place of a record from its fields as they are decoded, or `None` if
/// one of them cannot be.
fn place(
    flags: io::Result<Flags>,
    reference_id: io::Result<Option<u32>>,
    position: io::Result<Option<u64>>,
    cigar: impl Iterator<Item = io::Result<CigarOp>>,
) -> Option<Place> {
    let (flags, reference_id, position) = (flags.ok()?, reference_id.ok()?, position.ok()?);
    let mut span = 0;
    for op in cigar {
        let op = op.ok()?;
        if op.kind.consumes_reference() {
            span += u64::from(op.len);
        }
    }
    Some(Place::new(flags, reference_id, position, span))
}

/// The room that the `MD` and `RG` tags of one record took, for those of the
/// next record.
///
/// Without it every record asked for two small pieces of memory and gave
/// them back. With two threads counting, that made a run half again as
/// slow; why two threads suffered so much more than three was not found out
/// (`docs/decisions/0007-speed.md`).
#[derive(Debug, Default)]
struct Spare {
    md: Vec<u8>,
    read_group: Vec<u8>,
}

impl Spare {
    /// Empties `record` and keeps the room of its two tags.
    fn of(record: &mut Record) -> Self {
        let spare = Self {
            md: record.md.take().unwrap_or_default(),
            read_group: record.read_group.take().unwrap_or_default(),
        };
        record.clear();
        spare
    }

    /// An `MD` tag of these bytes.
    fn md(&mut self, bytes: &[u8]) -> Option<Vec<u8>> {
        Some(Self::filled(&mut self.md, bytes))
    }

    /// An `RG` tag of these bytes.
    fn read_group(&mut self, bytes: &[u8]) -> Option<Vec<u8>> {
        Some(Self::filled(&mut self.read_group, bytes))
    }

    fn filled(room: &mut Vec<u8>, bytes: &[u8]) -> Vec<u8> {
        let mut value = std::mem::take(room);
        value.clear();
        value.extend_from_slice(bytes);
        value
    }
}

/// Keeps the three tags the engine reads; everything else is skipped.
fn tag(
    record: &mut Record,
    spare: &mut Spare,
    field: io::Result<(Tag, Value<'_>)>,
) -> io::Result<()> {
    let (tag, value) = field?;
    match (tag, value) {
        (Tag::MISMATCHED_POSITIONS, Value::String(md)) => {
            // A tag that comes twice: the room goes back first.
            if let Some(old) = record.md.take() {
                spare.md = old;
            }
            record.md = spare.md(md);
        }
        (Tag::READ_GROUP, Value::String(group)) => {
            if let Some(old) = record.read_group.take() {
                spare.read_group = old;
            }
            record.read_group = spare.read_group(group);
        }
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

fn from_bam(source: &bam::Record, record: &mut Record, spare: &mut Spare) -> io::Result<()> {
    name(source.name().map(|n| n.as_ref()), &mut record.name);
    record.flags = Flags(source.flags().bits());
    record.reference_id = id(source.reference_sequence_id())?;
    record.position = position(source.alignment_start())?;
    record.mapping_quality = source.mapping_quality().map(u8::from);
    for op in source.cigar().iter() {
        record.cigar.push(cigar_op(op)?);
    }
    let sequence = source.sequence();
    if !fields::bases(sequence.as_bytes(), sequence.len(), &mut record.sequence) {
        record.sequence.extend(sequence.iter());
    }
    let qualities = source.quality_scores();
    // A read without qualities stores 0xff for every base.
    if qualities.as_bytes().first() != Some(&0xff) {
        record.qualities.extend_from_slice(qualities.as_bytes());
    }
    record.mate_reference_id = id(source.mate_reference_sequence_id())?;
    record.mate_position = position(source.mate_alignment_start())?;
    record.template_length = i64::from(source.template_length());
    let data = source.data();
    if !fields::tags(data.as_bytes(), record, spare) {
        for field in data.iter() {
            tag(record, spare, field)?;
        }
    }
    Ok(())
}

fn from_sam(
    source: &sam::Record,
    header: &sam::Header,
    record: &mut Record,
    spare: &mut Spare,
) -> io::Result<()> {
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
        tag(record, spare, field)?;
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
        let header_text;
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
            reader.get_mut().copy();
            let header = reader.read_header();
            let copy = reader.get_mut().copied();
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
            header_text = cram::header_text(&copy).map_err(header_error)?;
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
                let copy = bam_header(&mut blocks).map_err(ReadError::Header)?;
                let header = bam::io::Reader::from(copy.as_slice())
                    .read_header()
                    .map_err(header_error)?;
                header_text = bam_header_text(&copy).to_vec();
                let reader = bam::io::Reader::from(blocks);
                (Format::Bam(reader, bam::Record::default(), None), header)
            } else {
                check_sam_text(blocks.fill_buf().map_err(header_error)?)?;
                let mut text: Input = Box::new(blocks);
                header_text = sam_header_text(&mut text).map_err(header_error)?;
                let reader = sam::io::Reader::new(text);
                let header = sam::io::Reader::new(header_text.as_slice())
                    .read_header()
                    .map_err(header_error)?;
                (Format::Sam(reader, sam::Record::default()), header)
            }
        } else {
            check_sam_text(start)?;
            header_text = sam_header_text(&mut input).map_err(header_error)?;
            let reader = sam::io::Reader::new(input);
            let header = sam::io::Reader::new(header_text.as_slice())
                .read_header()
                .map_err(header_error)?;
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
            header_text,
            hts_header: Arc::new(hts_header),
            number: 0,
            tail,
            path: None,
            end,
            unpackers,
        })
    }

    /// Leaves out the parts of the file that hold no read of `selection`,
    /// if an index next to the file says which they are. To be called before
    /// the first record is read.
    ///
    /// The records that are read then are still not only those of the
    /// selection, and whoever reads them has to ask it about each. They come
    /// in the order of the file, each once. Their numbers in a
    /// [`ReadError`] count from the first record that is read, not from the
    /// first of the file, and a record that cannot be read in a part that is
    /// left out is not found.
    ///
    /// The index of `reads.bam` is the first of `reads.bam.csi`,
    /// `reads.csi`, `reads.bam.bai` and `reads.bai` that there is; that of
    /// `reads.cram` is `reads.cram.crai` or `reads.crai`. An index is taken
    /// at its word: one that is not that of this file leads to other places
    /// than those of the reads. Whether it was written before the file was
    /// last changed is told ([`IndexUse::Used`]).
    ///
    /// # Panics
    ///
    /// If records were read already.
    pub fn read_only(&mut self, selection: &Selection) -> IndexUse {
        assert_eq!(self.number, 0, "records were read already");
        let Some(path) = self.path.clone() else {
            return IndexUse::NoIndex;
        };
        let cram = match &self.format {
            Format::Sam(..) => return IndexUse::NoIndex,
            Format::Bam(..) => false,
            Format::Cram(_) => true,
        };
        let Some((index, kind)) = index::find(&path, cram) else {
            return IndexUse::NoIndex;
        };
        let older = index::is_older(&index, &path);
        match self.read_parts(&path, &index, kind, selection, None) {
            Ok(()) => IndexUse::Used { index, older },
            Err(why) => IndexUse::NotUsed { index, why },
        }
    }

    /// Reads the parts of the file that `index` names for `selection` in
    /// place of the whole of it. An error says why the index cannot be used,
    /// and nothing is changed then. `gap` is how far apart two stretches of
    /// a BAM file are read as two, if not as far as is quickest.
    fn read_parts(
        &mut self,
        path: &Path,
        index: &Path,
        kind: index::Kind,
        selection: &Selection,
        gap: Option<u64>,
    ) -> Result<(), String> {
        let open = || File::open(path).map_err(|error| format!("is of no use: {error}"));
        match &mut self.format {
            Format::Sam(..) => unreachable!("SAM text has no index"),
            Format::Bam(reader, _, parts) => {
                let gap = gap.unwrap_or(if self.unpackers == 0 {
                    GAP
                } else {
                    GAP_WITH_UNPACKERS
                });
                let chunks = index::chunks(index, kind, &self.header, selection, gap)?;
                let file = open()?;
                let blocks = match NonZero::new(self.unpackers) {
                    None => Blocks::FileHere(bgzf::io::Reader::new(BufReader::with_capacity(
                        1 << 16,
                        file,
                    ))),
                    Some(unpackers) => Blocks::FileElsewhere(
                        bgzf::io::MultithreadedReader::with_worker_count(unpackers, file),
                    ),
                };
                *reader = bam::io::Reader::from(blocks);
                *parts = Some(Parts {
                    chunks: chunks.into_iter(),
                    end: None,
                });
            }
            Format::Cram(containers) => {
                let length = std::fs::metadata(path)
                    .map_err(|error| format!("is of no use: {error}"))?
                    .len();
                let ranges = index::ranges(index, length, &self.header, selection)?;
                containers.read_from(Box::new(index::Ranges::new(open()?, ranges)));
            }
        }
        Ok(())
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

    /// The header as SAM text: every line as it is in the file, ends of lines
    /// included. A BAM file whose text names no reference sequences gets the
    /// `@SQ` lines from its list of them.
    pub fn header_text(&self) -> Vec<u8> {
        let mut text: Vec<u8> = self.header_text.clone();
        // Some BAM and CRAM files have zero bytes after the text.
        text.truncate(
            text.iter()
                .rposition(|&byte| byte != 0)
                .map_or(0, |at| at + 1),
        );
        if !text.is_empty() && !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        let named = text
            .split(|&byte| byte == b'\n')
            .any(|line| line.starts_with(b"@SQ\t"));
        if !named {
            for reference in &self.header.references {
                text.extend_from_slice(b"@SQ\tSN:");
                text.extend_from_slice(&reference.name);
                text.extend_from_slice(format!("\tLN:{}\n", reference.length).as_bytes());
            }
        }
        text
    }

    /// Has the records of a CRAM file keep all their optional fields, for
    /// [`RawRecords::whole`]. To be called before the first record is read. For
    /// SAM and BAM this does nothing.
    pub fn keep_tags(&mut self) {
        if let Format::Cram(containers) = &mut self.format {
            containers.keep_tags();
        }
    }

    /// Whether the input is unpacked by threads of its own, as a BAM file
    /// that was opened with some is. If not, the threads that count are the
    /// only ones at work.
    pub fn has_unpackers(&self) -> bool {
        match &self.format {
            Format::Bam(reader, ..) => matches!(
                reader.get_ref(),
                Blocks::Elsewhere(_) | Blocks::FileElsewhere(_)
            ),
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

/// The header lines that SAM text begins with.
fn sam_header_text(input: &mut Input) -> io::Result<Vec<u8>> {
    let mut text = Vec::new();
    while input.fill_buf()?.first() == Some(&b'@') {
        input.read_until(b'\n', &mut text)?;
    }
    Ok(text)
}

/// The bytes of a BAM file before its first record: the magic number, the
/// text of the header and the list of the reference sequences. If they end
/// early or make no sense, those that are there; what is wrong with them the
/// library says that parses them.
fn bam_header(input: &mut impl BufRead) -> io::Result<Vec<u8>> {
    /// Reads that many bytes, and says whether there were.
    fn take(input: &mut impl BufRead, len: u64, copy: &mut Vec<u8>) -> io::Result<bool> {
        match input.by_ref().take(len).read_to_end(copy) {
            Ok(read) => Ok(read as u64 == len),
            Err(error) if error.kind() == io::ErrorKind::UnexpectedEof => Ok(false),
            Err(error) => Err(error),
        }
    }
    /// Reads a length that is stored in 32 bits.
    fn length(input: &mut impl BufRead, copy: &mut Vec<u8>) -> io::Result<Option<u64>> {
        if !take(input, 4, copy)? {
            return Ok(None);
        }
        let bytes = copy.last_chunk().expect("four bytes were read");
        Ok(u64::try_from(i32::from_le_bytes(*bytes)).ok())
    }
    let mut copy = Vec::new();
    if !take(input, 4, &mut copy)? {
        return Ok(copy);
    }
    let Some(text) = length(input, &mut copy)? else {
        return Ok(copy);
    };
    if !take(input, text, &mut copy)? {
        return Ok(copy);
    }
    let Some(references) = length(input, &mut copy)? else {
        return Ok(copy);
    };
    for _ in 0..references {
        let Some(name) = length(input, &mut copy)? else {
            break;
        };
        if !take(input, name + 4, &mut copy)? {
            break;
        }
    }
    Ok(copy)
}

/// The text in the bytes that [`bam_header`] gives, if they are whole.
fn bam_header_text(copy: &[u8]) -> &[u8] {
    let length = |bytes: &[u8]| {
        let bytes = bytes.first_chunk()?;
        usize::try_from(i32::from_le_bytes(*bytes)).ok()
    };
    copy.get(4..)
        .and_then(length)
        .and_then(|len| copy.get(8..8 + len))
        .unwrap_or_default()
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
        let mut spare = Spare::of(record);
        let number = self.number + 1;
        let read = match &mut self.format {
            Format::Sam(reader, buffer) => reader.read_record(buffer).and_then(|n| {
                if n > 0 {
                    from_sam(buffer, &self.hts_header, record, &mut spare)?;
                }
                Ok(n > 0)
            }),
            Format::Bam(reader, buffer, parts) => read_bam(reader, parts.as_mut(), buffer)
                .and_then(|n| {
                    if n > 0 {
                        from_bam(buffer, record, &mut spare)?;
                    }
                    Ok(n > 0)
                }),
            Format::Cram(containers) => {
                let read =
                    containers.read_record(&self.hts_header, self.number, record, &mut spare);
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
                (Format::Bam(reader, _, parts), Stored::Bam(records)) => {
                    if raw.len == records.len() {
                        records.push(bam::Record::default());
                    }
                    read_bam(reader, parts.as_mut(), &mut records[raw.len])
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
    use crate::selection::Region;

    /// A file of the fixtures for the reads of some places.
    fn of_regions(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/regions")
            .join(name)
    }

    /// The records of a BAM file and their bases, counted with the library.
    fn records_and_bases(path: &Path) -> (usize, usize) {
        let mut reader = bam::io::Reader::new(File::open(path).expect("the file"));
        reader.read_header().expect("a header");
        let (mut records, mut bases) = (0, 0);
        for record in reader.records() {
            records += 1;
            bases += record.expect("a record").sequence().len();
        }
        (records, bases)
    }

    #[test]
    #[cfg(unix)]
    fn the_first_records_are_measured() {
        let path = of_regions("reads.bam");
        let sizes = RecordSizes::at_the_start_of(&path).expect("a BAM file of some blocks");
        // The file is less than what is looked at, so these are all its
        // records.
        let (records, bases) = records_and_bases(&path);
        assert!(records > 1_000, "{records} records");
        assert_eq!(sizes.bases, bases as f64 / records as f64);
        // All of the file but the block that ends it, shared among them. The
        // header is in the blocks too, and is counted as records are.
        let packed = (fs_len(&path) - 28) as f64 / records as f64;
        assert!(
            (sizes.packed / packed - 1.0).abs() < 0.02,
            "{} bytes a record, the file has {packed}",
            sizes.packed
        );
    }

    fn fs_len(path: &Path) -> u64 {
        std::fs::metadata(path).expect("the file").len()
    }

    #[test]
    fn other_input_than_a_bam_file_is_not_measured() {
        assert_eq!(
            RecordSizes::at_the_start_of(of_regions("at_the_edge.sam")),
            None
        );
        assert_eq!(RecordSizes::at_the_start_of(of_regions("edges.bed")), None);
        assert_eq!(RecordSizes::at_the_start_of(of_regions("none.bam")), None);
        assert_eq!(RecordSizes::at_the_start_of(of_regions("")), None);
        let cram = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/cram");
        let mut seen = 0;
        for entry in std::fs::read_dir(cram).expect("the CRAM fixtures") {
            let path = entry.expect("an entry").path();
            if path
                .extension()
                .is_some_and(|extension| extension == "cram")
            {
                assert_eq!(RecordSizes::at_the_start_of(&path), None, "{path:?}");
                seen += 1;
            }
        }
        assert!(seen > 0);
    }

    #[test]
    #[cfg(unix)]
    fn measuring_leaves_the_file_where_it_stands() {
        // A handle and its copy stand at the same place, as the handles of
        // `/dev/stdin` do on some systems.
        let mut file = File::open(of_regions("reads.bam")).expect("the file");
        let shared = file.try_clone().expect("a second handle");
        assert!(RecordSizes::of(&shared).is_some());
        assert_eq!(file.stream_position().expect("a place"), 0);
        // From the middle of a block there is nothing to measure, and the
        // file stays there too.
        file.seek(SeekFrom::Start(1_000)).expect("a place");
        assert_eq!(RecordSizes::of(&shared), None);
        assert_eq!(file.stream_position().expect("a place"), 1_000);
    }

    #[test]
    #[cfg(unix)]
    fn nothing_is_taken_out_of_a_pipe() {
        use std::io::Write;
        let content = std::fs::read(of_regions("reads.bam")).expect("the file");
        let (reader, mut writer) = io::pipe().expect("a pipe");
        let written = content.clone();
        let writing = std::thread::spawn(move || writer.write_all(&written));
        let mut pipe = File::from(std::os::fd::OwnedFd::from(reader));
        assert_eq!(RecordSizes::of(&pipe), None);
        let mut read = Vec::new();
        pipe.read_to_end(&mut read).expect("the bytes");
        writing.join().expect("a thread").expect("all written");
        assert!(read == content, "{} of {} bytes", read.len(), content.len());
    }

    #[test]
    fn unpacking_is_more_of_the_work_the_more_bytes_a_base_takes() {
        let share = |packed: f64, bases: f64| RecordSizes { packed, bases }.share_of_unpacking();
        // 2.4 ns for a packed byte against 215 ns and 1.35 ns for a base.
        assert!((share(100.0, 100.0) - 240.0 / 590.0).abs() < 1e-12);
        assert!(share(60.0, 50.0) < share(100.0, 50.0));
        assert!(share(100.0, 50.0) > share(100.0, 100.0));
        // Short reads that pack well are mostly counting, long ones mostly
        // unpacking.
        assert!(share(30.0, 50.0) < 0.25);
        assert!(share(5_000.0, 10_000.0) > 0.45);
        for (packed, bases) in [(1.0, 0.0), (1e9, 1.0), (1.0, 1e9)] {
            assert!((0.0..1.0).contains(&share(packed, bases)));
        }
    }

    /// Numbers from a fixed sequence.
    struct Numbers(u64);

    impl Numbers {
        /// A number below `n`.
        fn below(&mut self, n: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) % n
        }
    }

    /// Every record of a file as text, with its place.
    fn records(file: &mut AlignmentFile) -> Vec<(Place, String)> {
        let mut record = Record::default();
        let mut all = Vec::new();
        while file.read_record(&mut record).expect("a record") {
            all.push((Place::of(&record), record.to_string()));
        }
        all
    }

    /// Some places of a file that has reads at `places`: regions around
    /// reads and anywhere, with and without a list of sequences.
    fn some_places(numbers: &mut Numbers, header: &Header, places: &[Place]) -> Selection {
        let mut regions = Vec::new();
        for _ in 0..numbers.below(7) {
            let length = [0, 1, 1, 10, 300, 20_000, 400_000][numbers.below(7) as usize];
            let (id, start) = match places[numbers.below(places.len() as u64) as usize] {
                Place::On {
                    reference_id,
                    start,
                    end,
                } if numbers.below(10) < 6 => {
                    // At a read: before it, in it or after it.
                    let from = [start, end][numbers.below(2) as usize];
                    (reference_id, (from + numbers.below(40)).saturating_sub(20))
                }
                _ => {
                    let id = numbers.below(header.references.len() as u64) as u32;
                    (id, numbers.below(header.references[id as usize].length))
                }
            };
            regions.push(Region {
                name: header.references[id as usize].name.clone(),
                start,
                end: start + length,
            });
        }
        let names: Vec<Vec<u8>> = header
            .references
            .iter()
            .filter(|_| numbers.below(3) == 0)
            .map(|reference| reference.name.clone())
            .collect();
        let references = (!names.is_empty() && (regions.is_empty() || numbers.below(4) == 0))
            .then_some(&names[..]);
        let regions = (!regions.is_empty()).then_some(&regions[..]);
        match (references, regions) {
            (None, None) => {
                Selection::new(header, Some(&[header.references[2].name.clone()]), None)
            }
            _ => Selection::new(header, references, regions),
        }
        .expect("a selection")
    }

    /// For many selections and each kind of index: the parts of the file
    /// that the index names hold every read of the selection, once and in
    /// the order of the file. However close two stretches have to be to be
    /// read as one, and whoever unpacks.
    #[test]
    fn the_parts_that_an_index_names_hold_the_reads_of_a_selection() {
        let mut numbers = Numbers(20_261_219);
        let (mut read, mut there) = (0, 0);
        for (name, index, kind) in [
            ("reads.blocks.bam", "reads.blocks.bam.bai", index::Kind::Bai),
            ("reads.blocks.bam", "reads.blocks.bam.csi", index::Kind::Csi),
            ("reads.bam", "reads.bam.bai", index::Kind::Bai),
            ("reads.cram", "reads.cram.crai", index::Kind::Crai),
            (
                "reads.slices.cram",
                "reads.slices.cram.crai",
                index::Kind::Crai,
            ),
        ] {
            let (path, index) = (of_regions(name), of_regions(index));
            let mut whole = AlignmentFile::open(&path).expect("the fixture");
            let header = whole.header().clone();
            let all = records(&mut whole);
            assert!(all.len() > 1000, "{name}");
            let places: Vec<Place> = all.iter().map(|(place, _)| *place).collect();
            for round in 0..250 {
                let selection = some_places(&mut numbers, &header, &places);
                let expected: Vec<&String> = all
                    .iter()
                    .filter(|(place, _)| selection.holds(*place))
                    .map(|(_, record)| record)
                    .collect();
                let gap = [Some(0), Some(1), Some(600), Some(4000), None][round % 5];
                let unpackers = if round % 10 < 7 { 0 } else { 2 };
                let mut file = AlignmentFile::open_with(&path, unpackers).expect("the fixture");
                file.read_parts(&path, &index, kind, &selection, gap)
                    .expect("the index is used");
                let parts = records(&mut file);
                // No record twice, and in the order of the file.
                let mut left = all.iter();
                for record in &parts {
                    assert!(
                        left.any(|of_all| of_all == record),
                        "{name}, {index:?}, round {round}: {} is read twice or out of order",
                        record.1
                    );
                }
                let held: Vec<&String> = parts
                    .iter()
                    .filter(|(place, _)| selection.holds(*place))
                    .map(|(_, record)| record)
                    .collect();
                assert_eq!(held, expected, "{name}, {index:?}, round {round}");
                read += parts.len();
                there += all.len();
            }
        }
        // And an index is of use: most of the records were not read.
        assert!(read * 2 < there, "{read} of {there} records read");
    }

    /// A read is found by its first position and by its last: by a region
    /// of that one position, and by a region that begins or ends with it.
    /// That is where one position more or less in what is looked up in an
    /// index loses a read: at the border of two bins of a BAM index, which
    /// is every 16,384 positions, and at the ends of a slice of a CRAM file.
    #[test]
    fn a_read_is_found_by_its_first_and_by_its_last_position() {
        for (name, index, kind) in [
            ("reads.blocks.bam", "reads.blocks.bam.bai", index::Kind::Bai),
            ("reads.blocks.bam", "reads.blocks.bam.csi", index::Kind::Csi),
            ("reads.cram", "reads.cram.crai", index::Kind::Crai),
            (
                "reads.slices.cram",
                "reads.slices.cram.crai",
                index::Kind::Crai,
            ),
        ] {
            let (path, index) = (of_regions(name), of_regions(index));
            let mut whole = AlignmentFile::open(&path).expect("the fixture");
            let header = whole.header().clone();
            let all = records(&mut whole);
            let (mut at_a_border, mut looked_up) = (0, 0);
            for (number, (place, record)) in all.iter().enumerate() {
                let Place::On {
                    reference_id,
                    start,
                    end,
                } = *place
                else {
                    continue;
                };
                let near = (start + 2) % 16_384 <= 4 || (end + 2) % 16_384 <= 4;
                at_a_border += u32::from(near);
                // In a CRAM file the reads at the ends of a slice are not
                // known from outside, so every third read is looked up.
                if !(near || (kind == index::Kind::Crai && number % 3 == 0)) {
                    continue;
                }
                for (from, to) in [
                    (start, start + 1),
                    (end - 1, end),
                    (start.saturating_sub(50), start + 1),
                    (end - 1, end + 50),
                ] {
                    let region = Region {
                        name: header.references[reference_id as usize].name.clone(),
                        start: from,
                        end: to,
                    };
                    let selection =
                        Selection::new(&header, None, Some(&[region])).expect("a selection");
                    let mut file = AlignmentFile::open(&path).expect("the fixture");
                    file.read_parts(&path, &index, kind, &selection, Some(0))
                        .expect("the index is used");
                    assert!(
                        records(&mut file).iter().any(|(_, read)| read == record),
                        "{name}, {index:?}: the positions {from} to {to} do not lead to {record}"
                    );
                    looked_up += 1;
                }
            }
            assert!(at_a_border > 60, "{name}: {at_a_border} reads at a border");
            assert!(looked_up > 100, "{name}: {looked_up} looked up");
        }
    }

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
