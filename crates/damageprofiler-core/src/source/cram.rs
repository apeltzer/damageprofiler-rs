//! CRAM: records that come packed by the thousand.
//!
//! The reading thread takes whole containers out of the file, which costs
//! little: a container is a header and a run of bytes. Unpacking one is the
//! work, and the thread that counts its records does it ([`Packed`]). A
//! container is unpacked once and as a whole, also when its records are
//! handed out in several batches, and into three vectors for all its records
//! and not into one record after the other, which would be half a dozen
//! allocations for every read.
//!
//! The library gets the bases of the reference through [`Reference`], which
//! stands between it and a [`ReferenceProvider`]. Two things that it does
//! not provide for are made up for there: reads that reach beyond the end of
//! their sequence ([`PAST_THE_END`]), and slices of old versions of htsjdk
//! whose positions count from one before the usual place ([`raw`]).

mod raw;

use std::any::Any;
use std::collections::HashMap;
use std::io::{self, BufRead, Read};
use std::panic::{self, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use noodles::core::region::Interval;
use noodles::cram::io::reader::Container;
use noodles::fasta::repository::{Adapter, Sequence};
use noodles::sam::alignment::Record as _;
use noodles::{cram, fasta, sam};

pub(super) use self::raw::Copied;
use self::raw::Start;
use super::{Input, NO_NAME, ReadError, Spare, cigar_op, id, position, tag};
use crate::md;
use crate::record::{CigarOp, Flags, Record};
use crate::reference::{ReferenceError, ReferenceProvider};
use crate::selection::Place;
use crate::tags::Tags;

/// What every CRAM file begins with; the two bytes of the version follow.
pub(super) const MAGIC: &[u8] = b"CRAM";

/// What a CRAM file of version 3 ends with: a container without records,
/// whose header has 23 bytes and whose one block has 15.
pub(super) const EOF: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// The bytes of the header of that container. The library reads the header
/// and leaves the block.
const EOF_HEADER: usize = 23;

/// What is wrong with the reference of a CRAM file.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum ReferenceProblem {
    /// The records need a reference and none was given.
    #[error(
        "the CRAM file stores its reads as differences from the reference, \
         and no reference was given"
    )]
    NotGiven,
    /// The reference has no sequence of the name that the file uses.
    #[error(
        "the CRAM file stores its reads as differences from the reference sequence {0}, \
         which the reference that was given does not have"
    )]
    NoSuchSequence(String),
    /// The reference has other bases than the one the file was written with.
    #[error(
        "the reference that was given is not the one the CRAM file was written with: \
         the bases of {name} from position {start} to {end} do not have the checksum in the file"
    )]
    Differs {
        /// Name of the reference sequence.
        name: String,
        /// The first position of the stretch that was compared, starting at 1.
        start: u64,
        /// Its last position.
        end: u64,
    },
    /// The reference could not be read.
    #[error("{0}")]
    Unreadable(String),
}

impl From<ReferenceProblem> for io::Error {
    fn from(problem: ReferenceProblem) -> Self {
        Self::new(io::ErrorKind::NotFound, problem)
    }
}

/// What stands for a base past the end of a reference sequence.
///
/// A read may reach beyond the end of its sequence. htslib stores the bases of
/// such a read that lie there, and htsjdk stores how they differ from `N`, as
/// if the sequence went on with `N`. The library looks the bases up without
/// asking where the sequence ends, so it is handed a sequence that goes on.
/// Not with `N`, though, which would change the checksum of a slice that
/// reaches the end: with a byte that is no base. The checksum leaves such
/// bytes out, as the SAM specification has it for `M5`, a difference from one
/// is read as a difference from `N`, and where one comes out as the base of a
/// read, it is made `N` ([`from_cram`]).
const PAST_THE_END: u8 = 0;

/// How far past the end of a sequence a read may reach: farther than any read
/// of a sequencer that is mapped to the end of a sequence.
const MOST_PAST_THE_END: usize = 1 << 16;

/// A sequence as the provider has it, under its name.
type Stored = (Vec<u8>, Arc<[u8]>);

/// The reference as the library asks for it: by name, whole or in part, in
/// uppercase, and going on past its end ([`PAST_THE_END`]).
///
/// htslib folds the reference to uppercase when it loads it, and files are
/// written against that; the library takes the bases as they come.
struct Reference {
    provider: Option<Arc<dyn ReferenceProvider>>,
    /// The two sequences asked for last, as the provider gave them. A provider
    /// may keep only one, and where the reads pass from one sequence to the
    /// next, containers of both are being unpacked at the same time.
    recent: Mutex<Vec<Stored>>,
    /// The whole sequence in uppercase that was asked for last, and whether
    /// it was asked for with a byte before its first base.
    whole: Mutex<Option<(Vec<u8>, bool, Sequence)>>,
}

impl Reference {
    fn new(provider: Option<Arc<dyn ReferenceProvider>>) -> Self {
        Self {
            provider,
            recent: Mutex::new(Vec::new()),
            whole: Mutex::new(None),
        }
    }

    /// The sequence called `name` as the provider has it.
    fn stored(&self, name: &[u8]) -> io::Result<Arc<[u8]>> {
        let provider = self.provider.as_ref().ok_or(ReferenceProblem::NotGiven)?;
        // Nothing is left half done under these locks, so a thread that
        // panicked with one of them leaves them usable.
        let recent = |list: &Vec<Stored>| {
            list.iter()
                .find(|(known, _)| known == name)
                .map(|(_, sequence)| Arc::clone(sequence))
        };
        if let Some(sequence) = recent(&self.recent.lock().unwrap_or_else(PoisonError::into_inner))
        {
            return Ok(sequence);
        }
        // Read without the lock: it can take a while, and the other sequence
        // stays available meanwhile.
        let sequence = provider.sequence(name).map_err(|error| match error {
            ReferenceError::UnknownSequence(name) => ReferenceProblem::NoSuchSequence(name),
            error => ReferenceProblem::Unreadable(error.to_string()),
        })?;
        let mut list = self.recent.lock().unwrap_or_else(PoisonError::into_inner);
        if recent(&list).is_none() {
            if list.len() == 2 {
                list.remove(0);
            }
            list.push((name.to_vec(), Arc::clone(&sequence)));
        }
        Ok(sequence)
    }
}

impl Reference {
    /// A whole sequence. The library asks for this where a slice holds reads
    /// of several sequences.
    ///
    /// With `one_before`, the sequence begins one byte early. The library
    /// has the reads of a slice of old htsjdk one position to the right of
    /// where they are ([`Start::OneBefore`]), and it looks for their bases
    /// there. In a sequence that is moved by one as well it finds the right
    /// ones.
    fn get(&self, name: &[u8], one_before: bool) -> io::Result<Option<Sequence>> {
        let mut whole = self.whole.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((known, moved, sequence)) = &*whole
            && known == name
            && *moved == one_before
        {
            return Ok(Some(sequence.clone()));
        }
        // The one before is let go first, so that two are not held for this.
        *whole = None;
        let stored = self.stored(name)?;
        let lead = usize::from(one_before);
        let mut bases = Vec::with_capacity(lead + stored.len() + MOST_PAST_THE_END);
        bases.resize(lead, PAST_THE_END);
        bases.extend_from_slice(&stored);
        bases.make_ascii_uppercase();
        bases.resize(bases.len() + MOST_PAST_THE_END, PAST_THE_END);
        let sequence = Sequence::from(bases);
        *whole = Some((name.to_vec(), one_before, sequence.clone()));
        Ok(Some(sequence))
    }

    /// A part of a sequence: what a slice with reads of one sequence spans.
    /// Only that part is copied.
    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        let stored = self.stored(name)?;
        let length = stored.len();
        let start = interval.start().map_or(0, |start| usize::from(start) - 1);
        let end = interval.end().map_or(length, usize::from);
        let mut bases =
            stored[start.min(length)..end.clamp(start.min(length), length)].to_ascii_uppercase();
        if end >= length {
            // The slice reaches the end, so its reads may reach beyond it,
            // whether the slice says so or not.
            let past = (length + MOST_PAST_THE_END).saturating_sub(start.max(length));
            bases.resize(bases.len() + past, PAST_THE_END);
        }
        Ok(Some(Sequence::from(bases)))
    }
}

/// The reference for one container, which remembers the last part that was
/// asked for: the library compares those bases with a checksum and names
/// neither the sequence nor the place when they do not fit.
struct Asked {
    reference: Arc<Reference>,
    last: Mutex<Option<(Vec<u8>, Interval)>>,
    /// Whether the slice that is being unpacked has its positions count from
    /// one before the usual place.
    one_before: AtomicBool,
}

/// What the library is given: it wants to own its reference.
struct Shared(Arc<Asked>);

impl Adapter for Shared {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        let one_before = self.0.one_before.load(Ordering::Relaxed);
        self.0.reference.get(name, one_before)
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        *self.0.last.lock().unwrap_or_else(PoisonError::into_inner) =
            Some((name.to_vec(), interval));
        self.0.reference.get_interval(name, interval)
    }
}

/// The reference for the writer of the library, which asks for whole
/// sequences and, like the reader, does not ask where they end.
pub(crate) struct WholeReference(Reference);

impl WholeReference {
    pub(crate) fn new(provider: Arc<dyn ReferenceProvider>) -> Self {
        Self(Reference::new(Some(provider)))
    }
}

impl Adapter for WholeReference {
    fn get(&self, name: &[u8]) -> io::Result<Option<Sequence>> {
        self.0.get(name, false)
    }

    fn get_interval(&self, name: &[u8], interval: Interval) -> io::Result<Option<Sequence>> {
        self.0.get_interval(name, interval)
    }
}

/// One record of an unpacked container: its numbers, and where its bytes and
/// its CIGAR operations are.
struct Entry {
    flags: Flags,
    reference_id: Option<u32>,
    position: Option<u64>,
    mapping_quality: Option<u8>,
    mate_reference_id: Option<u32>,
    mate_position: Option<u64>,
    template_length: i64,
    edit_distance: Option<u32>,
    /// Where its bytes begin: name, bases, qualities, `MD`, read group, one
    /// after the other.
    bytes: usize,
    name: usize,
    sequence: usize,
    qualities: usize,
    md: Option<usize>,
    read_group: Option<usize>,
    /// Where its CIGAR operations begin, and how many there are.
    cigar: usize,
    operations: usize,
    /// Where its optional fields end; they begin where those of the record
    /// before end.
    tags: usize,
}

/// Why records of a container cannot be had.
enum Failure {
    Reference(ReferenceProblem),
    Other(String),
}

/// The records of a container.
#[derive(Default)]
struct Unpacked {
    entries: Vec<Entry>,
    bytes: Vec<u8>,
    cigars: Vec<CigarOp>,
    /// The optional fields, if they are kept.
    tags: Vec<u8>,
    /// The first record that cannot be had, and why. Those before it can.
    failure: Option<(usize, Failure)>,
}

impl Unpacked {
    fn push(&mut self, record: &Record, tags: &Tags) {
        let bytes = self.bytes.len();
        for part in [
            Some(&record.name),
            Some(&record.sequence),
            Some(&record.qualities),
            record.md.as_ref(),
            record.read_group.as_ref(),
        ] {
            self.bytes
                .extend_from_slice(part.map_or(&[], Vec::as_slice));
        }
        let cigar = self.cigars.len();
        self.cigars.extend_from_slice(&record.cigar);
        self.entries.push(Entry {
            flags: record.flags,
            reference_id: record.reference_id,
            position: record.position,
            mapping_quality: record.mapping_quality,
            mate_reference_id: record.mate_reference_id,
            mate_position: record.mate_position,
            template_length: record.template_length,
            edit_distance: record.edit_distance,
            bytes,
            name: record.name.len(),
            sequence: record.sequence.len(),
            qualities: record.qualities.len(),
            md: record.md.as_ref().map(Vec::len),
            read_group: record.read_group.as_ref().map(Vec::len),
            cigar,
            operations: record.cigar.len(),
            tags: {
                self.tags.extend_from_slice(tags.as_bytes());
                self.tags.len()
            },
        });
    }

    fn name(&self, index: usize) -> &[u8] {
        let entry = &self.entries[index];
        &self.bytes[entry.bytes..entry.bytes + entry.name]
    }

    /// Moves the records from the one at `from` on one position to the left:
    /// the records of a slice that the library has one position to the right
    /// of where they are ([`Start::OneBefore`]).
    ///
    /// The position of the mate is stored for some reads, and those are
    /// right. For the others the library takes it from the mate, where it is
    /// off by one as well. Which was done is not told, so a position of a
    /// mate is moved if it is that of another read of the same name in the
    /// slice.
    fn one_to_the_left(&mut self, from: usize) {
        let left = |position: Option<u64>| position.and_then(|position| position.checked_sub(1));
        let mut by_name: HashMap<&[u8], Vec<usize>> = HashMap::new();
        if self.entries[from..]
            .iter()
            .any(|entry| entry.mate_position.is_some())
        {
            for index in from..self.entries.len() {
                by_name.entry(self.name(index)).or_default().push(index);
            }
        }
        let taken_from_the_mate: Vec<usize> = (from..self.entries.len())
            .filter(|&index| {
                let entry = &self.entries[index];
                entry.mate_position.is_some()
                    && by_name[self.name(index)].iter().any(|&other| {
                        other != index
                            && self.entries[other].reference_id == entry.mate_reference_id
                            && self.entries[other].position == entry.mate_position
                    })
            })
            .collect();
        for index in taken_from_the_mate {
            let entry = &mut self.entries[index];
            entry.mate_position = left(entry.mate_position);
        }
        for entry in &mut self.entries[from..] {
            entry.position = left(entry.position);
        }
    }

    /// Copies the record at `index` into `record`, which is empty.
    fn copy(&self, index: usize, record: &mut Record, spare: &mut Spare) {
        let entry = &self.entries[index];
        let mut at = entry.bytes;
        let mut next = |len: usize| {
            let part = &self.bytes[at..at + len];
            at += len;
            part
        };
        record.name.extend_from_slice(next(entry.name));
        record.sequence.extend_from_slice(next(entry.sequence));
        record.qualities.extend_from_slice(next(entry.qualities));
        record.md = entry.md.and_then(|len| spare.md(next(len)));
        record.read_group = entry.read_group.and_then(|len| spare.read_group(next(len)));
        record
            .cigar
            .extend_from_slice(&self.cigars[entry.cigar..entry.cigar + entry.operations]);
        record.flags = entry.flags;
        record.reference_id = entry.reference_id;
        record.position = entry.position;
        record.mapping_quality = entry.mapping_quality;
        record.mate_reference_id = entry.mate_reference_id;
        record.mate_position = entry.mate_position;
        record.template_length = entry.template_length;
        record.edit_distance = entry.edit_distance;
    }
}

/// A container as it came out of the file, and its records once a thread has
/// asked for one of them.
pub(super) struct Packed {
    container: Container,
    /// Where the positions of each of its slices count from.
    starts: Vec<Start>,
    header: Arc<sam::Header>,
    reference: Arc<Reference>,
    /// Number of its first record in the file, starting at 1.
    first: u64,
    unpacked: OnceLock<Unpacked>,
    /// Whether the optional fields are kept.
    keep_tags: bool,
}

impl Packed {
    /// The number of records, as the header of the container gives it.
    fn len(&self) -> usize {
        self.container.header().record_count()
    }

    /// The records. The first call unpacks them; a thread that calls
    /// meanwhile waits for it.
    fn unpacked(&self) -> &Unpacked {
        self.unpacked.get_or_init(|| self.unpack_all())
    }

    /// Says why the record at `index` cannot be had, if it cannot.
    pub(super) fn unpack(&self, index: usize) -> Result<(), ReadError> {
        let unpacked = self.unpacked();
        match &unpacked.failure {
            Some((from, failure)) if index >= *from => {
                let number = self.first + *from as u64;
                Err(match failure {
                    Failure::Reference(problem) => ReadError::Reference {
                        number,
                        problem: problem.clone(),
                    },
                    Failure::Other(message) => ReadError::Record {
                        number,
                        source: io::Error::new(io::ErrorKind::InvalidData, message.clone()),
                    },
                })
            }
            _ => Ok(()),
        }
    }

    /// The optional fields of the record at `index`, which can be had, as BAM
    /// stores them.
    pub(super) fn tags(&self, index: usize) -> &[u8] {
        assert!(self.keep_tags, "the optional fields were not kept");
        let unpacked = self.unpacked();
        let start = index
            .checked_sub(1)
            .map_or(0, |before| unpacked.entries[before].tags);
        &unpacked.tags[start..unpacked.entries[index].tags]
    }

    /// The name of the record at `index`, if the record can be had.
    pub(super) fn name(&self, index: usize) -> Option<&[u8]> {
        let unpacked = self.unpacked();
        (index < unpacked.entries.len()).then(|| unpacked.name(index))
    }

    /// Where the record at `index` is aligned, if the record can be had.
    pub(super) fn place(&self, index: usize) -> Option<Place> {
        let unpacked = self.unpacked();
        let entry = unpacked.entries.get(index)?;
        let span = unpacked.cigars[entry.cigar..entry.cigar + entry.operations]
            .iter()
            .filter(|op| op.kind.consumes_reference())
            .map(|op| u64::from(op.len))
            .sum();
        Some(Place::new(
            entry.flags,
            entry.reference_id,
            entry.position,
            span,
        ))
    }

    /// Copies the record at `index` into `record`, which is empty.
    pub(super) fn decode(
        &self,
        index: usize,
        record: &mut Record,
        spare: &mut Spare,
    ) -> Result<(), ReadError> {
        self.unpack(index)?;
        self.unpacked().copy(index, record, spare);
        Ok(())
    }

    fn unpack_all(&self) -> Unpacked {
        // Room for all of it at once. The numbers are those of the header of
        // the container, which the checks below do not trust either, so they
        // are held to what the container could hold at the very most.
        let header = self.container.header();
        let records = header.record_count().min(MOST_RECORDS);
        let bases = usize::try_from(header.base_count()).map_or(0, |bases| bases.min(MOST_BASES));
        let mut unpacked = Unpacked {
            entries: Vec::with_capacity(records),
            // Bases and qualities, and a name of some length.
            bytes: Vec::with_capacity(2 * bases + 32 * records),
            cigars: Vec::with_capacity(2 * records),
            tags: Vec::new(),
            failure: None,
        };
        // The library gives up on some damaged files by panicking: a record
        // that reaches beyond its slice of the reference is one case. Such a
        // file is an input that cannot be read, and the run is to end as for
        // any other, so the panic is stopped here. The vectors hold whole
        // records at any moment, whatever happens.
        let outcome = panic::catch_unwind(AssertUnwindSafe(|| self.unpack_into(&mut unpacked)));
        let failure = match outcome {
            Ok(Ok(())) => None,
            Ok(Err(failure)) => Some(failure),
            Err(panic) => Some(Failure::Other(format!(
                "its container is damaged, or made in a way that is not provided for ({})",
                panic_message(&*panic)
            ))),
        };
        let (found, expected) = (unpacked.entries.len(), self.len());
        unpacked.failure = match failure {
            Some(failure) => Some((found.min(expected), failure)),
            None if found < expected => Some((
                found,
                Failure::Other(format!(
                    "its container holds {found} records, and the header of the container \
                     says {expected}"
                )),
            )),
            // None of them is trusted then.
            None if found > expected => Some((
                0,
                Failure::Other(format!(
                    "its container holds {found} records, and the header of the container \
                     says {expected}"
                )),
            )),
            None => None,
        };
        unpacked
    }

    fn unpack_into(&self, unpacked: &mut Unpacked) -> Result<(), Failure> {
        let asked = Arc::new(Asked {
            reference: Arc::clone(&self.reference),
            last: Mutex::new(None),
            one_before: AtomicBool::new(false),
        });
        let repository = fasta::Repository::new(Shared(Arc::clone(&asked)));
        let mut read = || -> io::Result<()> {
            let compression_header = self.container.compression_header()?;
            let mut record = Record::default();
            let mut buffer = Vec::new();
            let mut tags = Tags::default();
            for (index, slice) in self.container.slices().enumerate() {
                let slice = slice?;
                let start = self.starts.get(index).copied().unwrap_or(Start::Usual);
                if let Start::Other(position) = start {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "its slice holds reads of several sequences and has their \
                             positions count from {position}, which is not provided for"
                        ),
                    ));
                }
                asked
                    .one_before
                    .store(start == Start::OneBefore, Ordering::Relaxed);
                let first = unpacked.entries.len();
                let (core, external) = slice.decode_blocks()?;
                let records = slice.records(
                    &repository,
                    &self.header,
                    &compression_header,
                    &core,
                    &external,
                )?;
                for source in &records {
                    let mut spare = Spare::of(&mut record);
                    from_cram(&source, &self.header, &mut record, &mut spare, &mut buffer)?;
                    if self.keep_tags {
                        tags.clear();
                        for field in source.data().iter() {
                            let (tag, value) = field?;
                            tags.push(*tag.as_ref(), &value)?;
                        }
                        self.add_differences(&record, start == Start::OneBefore, &mut tags)?;
                    }
                    unpacked.push(&record, &tags);
                }
                if start == Start::OneBefore {
                    unpacked.one_to_the_left(first);
                }
            }
            Ok(())
        };
        read().map_err(|error| {
            if let Some(problem) = error
                .get_ref()
                .and_then(|inner| inner.downcast_ref::<ReferenceProblem>())
            {
                return Failure::Reference(problem.clone());
            }
            let message = error.to_string();
            let last = asked.last.lock().unwrap_or_else(PoisonError::into_inner);
            match &*last {
                // The bases compared were those asked for last.
                Some((name, interval)) if message.starts_with(CHECKSUM_MISMATCH) => {
                    let place = |position: Option<noodles::core::Position>| {
                        position.map_or(0, |position| usize::from(position) as u64)
                    };
                    Failure::Reference(ReferenceProblem::Differs {
                        name: String::from_utf8_lossy(name).into_owned(),
                        start: place(interval.start()),
                        end: place(interval.end()),
                    })
                }
                _ => Failure::Other(message),
            }
        })
    }
}

impl Packed {
    /// Adds `MD` and `NM` to the optional fields of a record that is stored
    /// without them, if the reference was given.
    fn add_differences(
        &self,
        record: &Record,
        one_before: bool,
        tags: &mut Tags,
    ) -> io::Result<()> {
        let (md, nm) = (tags.has(*b"MD"), tags.has(*b"NM"));
        let (Some(id), Some(position)) = (record.reference_id, record.position) else {
            return Ok(());
        };
        if (md && nm)
            || self.reference.provider.is_none()
            || record.flags.is_unmapped()
            || record.sequence.is_empty()
        {
            return Ok(());
        }
        let Some((name, _)) = self.header.reference_sequences().get_index(id as usize) else {
            return Ok(());
        };
        let reference = self.reference.stored(name.as_ref())?;
        // Not yet moved to where the reads of such a slice are.
        let position = position.saturating_sub(u64::from(one_before));
        let (text, distance) = md::differences(record, position, &reference);
        if !md {
            tags.set_text(*b"MD", &text);
        }
        if !nm {
            tags.set_integer(*b"NM", i64::from(distance));
        }
        Ok(())
    }
}

/// The text of the header in the bytes that a CRAM file begins with.
pub(super) fn header_text(copy: &[u8]) -> io::Result<Vec<u8>> {
    let mut reader = cram::io::Reader::new(copy);
    let mut header = reader.header_reader();
    header.read_magic_number()?;
    header.read_format_version()?;
    header.read_file_id()?;
    let mut container = header.container_reader()?;
    let mut text = Vec::new();
    container.raw_sam_header_reader()?.read_to_end(&mut text)?;
    Ok(text)
}

/// More records or bases than these are not made room for ahead of the
/// unpacking, whatever the header of a container says: ten times what the
/// largest containers of samtools hold.
const MOST_RECORDS: usize = 1_000_000;
const MOST_BASES: usize = 1 << 30;

/// How the library's message for bases that do not fit a slice begins.
const CHECKSUM_MISMATCH: &str = "reference sequence checksum mismatch";

/// What a panic said.
fn panic_message(panic: &(dyn Any + Send)) -> &str {
    panic
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| panic.downcast_ref::<String>().map(String::as_str))
        .unwrap_or("no reason given")
}

/// Fills `record`, which is empty, from a record of a slice. `buffer` is room
/// for the bases and qualities on their way.
fn from_cram(
    source: &cram::Record<'_>,
    header: &sam::Header,
    record: &mut Record,
    spare: &mut Spare,
    buffer: &mut Vec<u8>,
) -> io::Result<()> {
    record
        .name
        .extend_from_slice(source.name().map_or(NO_NAME, |name| name.as_ref()));
    record.flags = Flags(source.flags()?.bits());
    record.reference_id = id(source.reference_sequence_id(header))?;
    // A read on no sequence is at no position. A number is stored for it all
    // the same, and it is not 0 in every file: in those of Picard 2.18.9 and
    // cramtools it comes out as 1. samtools and cramtools print no position
    // for such a read.
    record.position = match record.reference_id {
        Some(_) => position(source.alignment_start())?,
        None => None,
    };
    record.mapping_quality = source.mapping_quality().transpose()?.map(u8::from);
    for op in source.cigar().iter() {
        record.cigar.push(cigar_op(op)?);
    }
    // A BAM file holds bases in uppercase, and a base in lowercase would be
    // counted as none of the four. No file of the fixtures needs this: the
    // reference is handed over in uppercase, and samtools and scramble put it
    // into a file in uppercase.
    source.sequence().clone_into_vec(buffer);
    buffer.make_ascii_uppercase();
    if buffer.contains(&PAST_THE_END) {
        // A base past the end of the reference that the file does not store:
        // it is as the reference there, which is taken to be `N`.
        for base in buffer.iter_mut().filter(|base| **base == PAST_THE_END) {
            *base = b'N';
        }
    }
    record.sequence.extend_from_slice(buffer);
    source.quality_scores().try_clone_into_vec(buffer)?;
    // A read without qualities may have 0xff stored for every base, as in
    // BAM. No file of the fixtures has: their reads without qualities come
    // with none.
    if buffer.first() != Some(&0xff) {
        record.qualities.extend_from_slice(buffer);
    }
    record.mate_reference_id = id(source.mate_reference_sequence_id(header))?;
    record.mate_position = match record.mate_reference_id {
        Some(_) => position(source.mate_alignment_start())?,
        None => None,
    };
    record.template_length = i64::from(source.template_length()?);
    for field in source.data().iter() {
        tag(record, spare, field)?;
    }
    Ok(())
}

/// The containers of a CRAM file, one after the other.
pub(super) struct Containers {
    reader: cram::io::Reader<Copied<Input>>,
    reference: Arc<Reference>,
    /// The container whose records are being handed out, and how many of them
    /// have been.
    current: Option<(Arc<Packed>, usize)>,
    keep_tags: bool,
}

impl Containers {
    /// For a reader that has read the header of the file.
    pub(super) fn new(reader: cram::io::Reader<Copied<Input>>) -> Self {
        Self {
            reader,
            reference: Arc::new(Reference::new(None)),
            current: None,
            keep_tags: false,
        }
    }

    /// Has the records keep all their optional fields.
    pub(super) fn keep_tags(&mut self) {
        self.keep_tags = true;
    }

    pub(super) fn set_reference(&mut self, reference: Arc<dyn ReferenceProvider>) {
        self.reference = Arc::new(Reference::new(Some(reference)));
    }

    /// Reads the containers of `input` from here on, which begins with a
    /// container and holds nothing but containers, in place of what is left
    /// of the file.
    pub(super) fn read_from(&mut self, input: Input) {
        self.reader = cram::io::Reader::new(Copied::new(input));
        self.current = None;
    }

    /// Makes sure that there is a container with records left to hand out, if
    /// the file has one. `number` is how many records were handed out so far.
    fn fill(&mut self, header: &Arc<sam::Header>, number: u64) -> Result<bool, ReadError> {
        let failed = |source: io::Error| {
            if source.kind() == io::ErrorKind::UnexpectedEof {
                ReadError::Truncated {
                    what: format!("the container that begins with record {}", number + 1),
                }
            } else {
                ReadError::Record {
                    number: number + 1,
                    source,
                }
            }
        };
        loop {
            if let Some((packed, given)) = &self.current
                && *given < packed.len()
            {
                return Ok(true);
            }
            self.current = None;
            // The end of the input between two containers is the end of the
            // records, with or without the container that closes a file.
            let input = self.reader.get_mut();
            if input.input().fill_buf().map_err(failed)?.is_empty() {
                return Ok(false);
            }
            let mut container = Container::default();
            input.copy();
            let read = self.reader.read_container(&mut container);
            let copy = self.reader.get_mut().copied();
            let blocks = read.map_err(failed)?;
            if blocks == 0 {
                // The closing container. Its block is still to be read, and
                // nothing should follow. Something does in a file that went
                // through `samtools reheader`, which adds a closing container
                // to the one that is there; so what follows is read as
                // containers.
                let mut block = [0; EOF.len() - EOF_HEADER];
                self.reader
                    .get_mut()
                    .read_exact(&mut block)
                    .map_err(failed)?;
                if block != EOF[EOF_HEADER..] {
                    return Err(failed(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "the container that closes the file is damaged",
                    )));
                }
                continue;
            }
            // The copy is the header of the container and its blocks.
            let starts = raw::starts(
                &copy[copy.len().saturating_sub(blocks)..],
                container.header().landmarks(),
            );
            let packed = Packed {
                container,
                starts,
                header: Arc::clone(header),
                reference: Arc::clone(&self.reference),
                first: number + 1,
                unpacked: OnceLock::new(),
                keep_tags: self.keep_tags,
            };
            self.current = Some((Arc::new(packed), 0));
        }
    }

    /// The next records, at most `most` of them and all of one container:
    /// the container, the place of the first of them in it, and their number.
    /// `None` at the end of the file, or if `most` is zero.
    pub(super) fn next(
        &mut self,
        header: &Arc<sam::Header>,
        number: u64,
        most: usize,
    ) -> Result<Option<(Arc<Packed>, usize, usize)>, ReadError> {
        if most == 0 || !self.fill(header, number)? {
            return Ok(None);
        }
        let (packed, given) = self.current.as_mut().expect("a container was just read");
        let start = *given;
        let len = (packed.len() - start).min(most);
        *given += len;
        Ok(Some((Arc::clone(packed), start, len)))
    }

    /// Reads the next record into `record`, which is empty. `false` at the
    /// end of the file.
    pub(super) fn read_record(
        &mut self,
        header: &Arc<sam::Header>,
        number: u64,
        record: &mut Record,
        spare: &mut Spare,
    ) -> Result<bool, ReadError> {
        if !self.fill(header, number)? {
            return Ok(false);
        }
        let (packed, given) = self.current.as_mut().expect("a container was just read");
        packed.decode(*given, record, spare)?;
        *given += 1;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference::MemoryReference;
    use noodles::core::Position;

    fn reference() -> Reference {
        let mut sequences = MemoryReference::new();
        sequences.insert(b"one", b"acgtACGTnn");
        sequences.insert(b"two", b"TTTT");
        Reference::new(Some(Arc::new(sequences)))
    }

    fn part(reference: &Reference, name: &[u8], start: usize, end: usize) -> Vec<u8> {
        let start = Position::new(start).expect("a position");
        let end = Position::new(end).expect("a position");
        let sequence = reference
            .get_interval(name, (start..=end).into())
            .expect("no error")
            .expect("a sequence");
        sequence.as_ref().to_vec()
    }

    /// A part of a sequence is in uppercase and begins where it was asked
    /// for. One that reaches the end of the sequence goes on past it, by as
    /// much as a read may, with bytes that are no bases.
    #[test]
    fn a_part_of_a_sequence() {
        let reference = reference();
        assert_eq!(part(&reference, b"one", 1, 4), b"ACGT");
        assert_eq!(part(&reference, b"one", 3, 9), b"GTACGTN");
        for (start, end, bases) in [
            (3, 10, &b"GTACGTNN"[..]),
            (9, 14, b"NN"),
            (10, 10, b"N"),
            // Nothing of the sequence itself.
            (11, 20, b""),
            (15, 20, b""),
        ] {
            let found = part(&reference, b"one", start, end);
            assert_eq!(&found[..bases.len()], bases, "{start} to {end}");
            let past = &found[bases.len()..];
            assert!(
                past.iter().all(|&byte| byte == PAST_THE_END),
                "{start} to {end}"
            );
            // The byte at an index is the base at the position `start` plus
            // that index, up to the same position past the end for all.
            assert_eq!(
                start - 1 + found.len(),
                10 + MOST_PAST_THE_END,
                "{start} to {end}"
            );
        }
        assert!(matches!(
            reference.get_interval(b"three", (..).into()),
            Err(error) if error.get_ref().is_some_and(|inner| inner.is::<ReferenceProblem>())
        ));
    }

    /// A whole sequence is in uppercase and goes on past its end. Asked for
    /// with a byte before its first base, it has one, and the one without it
    /// is not given in its place, nor the other way round.
    #[test]
    fn a_whole_sequence() {
        let reference = reference();
        let whole = |name: &[u8], one_before: bool| {
            let sequence = reference.get(name, one_before).expect("no error");
            sequence.expect("a sequence").as_ref().to_vec()
        };
        for _ in 0..2 {
            let usual = whole(b"one", false);
            assert_eq!(&usual[..10], b"ACGTACGTNN");
            assert_eq!(usual.len(), 10 + MOST_PAST_THE_END);
            assert!(usual[10..].iter().all(|&byte| byte == PAST_THE_END));
            let moved = whole(b"one", true);
            assert_eq!(moved[0], PAST_THE_END);
            assert_eq!(moved[1..], usual[..]);
            assert_eq!(
                &whole(b"two", true)[..5],
                [&[PAST_THE_END][..], b"TTTT"].concat()
            );
        }
    }

    /// The reads of a slice that the library has one position to the right
    /// are moved back, and the positions of their mates where they were
    /// taken from the mate.
    #[test]
    fn records_are_moved_one_to_the_left() {
        let mut unpacked = Unpacked::default();
        let mut push =
            |name: &[u8], id: Option<u32>, position, mate: Option<u32>, mate_position| {
                unpacked.push(
                    &Record {
                        name: name.to_vec(),
                        reference_id: id,
                        position,
                        mate_reference_id: mate,
                        mate_position,
                        ..Record::default()
                    },
                    &Tags::default(),
                );
            };
        // Not part of the slice: stays.
        push(b"before", Some(0), Some(7), Some(0), Some(8));
        // A pair in the slice: both positions of each read move.
        push(b"pair", Some(0), Some(10), Some(0), Some(50));
        push(b"pair", Some(0), Some(50), Some(0), Some(10));
        // The mate is not in the slice: its position was stored, and stays.
        push(b"alone", Some(0), Some(20), Some(0), Some(90));
        // The stored position of the mate is where the read itself seems to
        // be: that is not its mate.
        push(b"self", Some(0), Some(30), Some(0), Some(30));
        // A read of the same name on another sequence at that position is
        // not the mate either.
        push(b"other", Some(0), Some(40), Some(1), Some(60));
        push(b"other", Some(0), Some(60), Some(0), Some(41));
        // On no sequence, and at the first position.
        push(b"nowhere", None, None, None, None);
        push(b"first", Some(1), Some(1), None, None);
        push(b"before_first", Some(1), Some(0), None, None);
        unpacked.one_to_the_left(1);
        let found: Vec<_> = unpacked
            .entries
            .iter()
            .map(|entry| (entry.position, entry.mate_position))
            .collect();
        assert_eq!(
            found,
            [
                (Some(7), Some(8)),
                (Some(9), Some(49)),
                (Some(49), Some(9)),
                (Some(19), Some(90)),
                (Some(29), Some(30)),
                (Some(39), Some(60)),
                (Some(59), Some(41)),
                (None, None),
                (Some(0), None),
                (None, None),
            ]
        );
    }
}
