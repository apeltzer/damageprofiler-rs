//! Mask or clip the ends of reads, where the damage is, as `trimBam` of
//! bamUtil does.
//!
//! How far from each end is said in bases, taken from the kind of library
//! ([`preset`]), or read off the damage that `profile` counted ([`depth`]).
//! Masking can be limited to the bases that damage can have changed, as
//! pmd-mask does. See `docs/decisions/0036-trim.md`.

use std::io::Write as _;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::counts::{Counts, End, Symbol};
use crate::library::{Library, Treatment};
use crate::pairs::{Mate, Pairs, fragment_length};
use crate::pass::{self, Batch, PassError, Skipped};
use crate::pool::{Counter, Stop, Threads};
use crate::record::{CigarKind, CigarOp, Flags, Record};
use crate::reference::ReferenceProvider;
use crate::rescale::clips;
use crate::resolve::{Origin, ReferenceResolver};
use crate::sink::{AlignmentWriter, WholeRecord};
use crate::source::{Header, RawRecords, RecordSource};
use crate::view::{
    AlignedReference, AlignmentView, Column, ColumnKind, Context, EventSink, NativeView,
    ReadSummary, WalkError, complement,
};

/// Bases at each end of a molecule.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Lengths {
    /// At the 5' end.
    pub five: u32,
    /// At the 3' end.
    pub three: u32,
}

/// How many bases to trim at each end after a treatment, or `None` where the
/// ends do not differ from the rest: after full UDG, damage is left at
/// methylated bases only, wherever they are.
pub const fn preset(treatment: Treatment) -> Option<u32> {
    match treatment {
        Treatment::None => Some(10),
        Treatment::Half => Some(2),
        Treatment::Full => None,
    }
}

/// Damage does not fall to the limit within the positions that were counted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TooDeep {
    /// The end of the molecules.
    pub end: End,
    /// How many positions were counted.
    pub positions: u32,
    /// The lowest frequency among them, if there was any base to see it at.
    pub lowest: Option<f64>,
}

/// How many positions from `end` have damage above `limit`: those before the
/// first where its frequency is `limit` or less. A position without a base to
/// see it at counts as damaged.
pub fn depth(counts: &Counts, library: Library, end: End, limit: f64) -> Result<u32, TooDeep> {
    let mut lowest: Option<f64> = None;
    for position in 0..counts.window() {
        if let Some(frequency) = library.frequency(counts, end, position) {
            if frequency <= limit {
                return Ok(position);
            }
            lowest = Some(lowest.map_or(frequency, |lowest| lowest.min(frequency)));
        }
    }
    Err(TooDeep {
        end,
        positions: counts.window(),
        lowest,
    })
}

/// What happens to the bases at the ends.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Action {
    /// They become `N` with quality 0.
    #[default]
    Mask,
    /// Those become `N` with quality 0 that damage can have changed: aligned
    /// to a reference base that is damaged at this end and place in this kind
    /// of library, whatever base the read has.
    MaskDamage(Library),
    /// They are soft-clipped.
    Clip,
}

/// Which rules say where the ends are, and what else changes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Rules {
    /// Bases count from the ends of the molecule, those clipped before
    /// included; a read of a pair is one end of its fragment, and the other
    /// one too if it reaches that far; the `MD` and `NM` tags are kept right.
    #[default]
    Native,
    /// Those of `trimBam` of bamUtil 1.0.15: the ends of what is stored, for
    /// every read, and no tag changes. [`Action::MaskDamage`] is not part of
    /// it and masks as [`Action::Mask`] does.
    BamUtil,
}

/// What a run did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Totals {
    /// Records read, all of which are written.
    pub records: u64,
    /// Reads that are not as they were.
    pub trimmed: u64,
    /// Bases masked or clipped that were not before.
    pub bases: u64,
    /// Reads without an aligned base left after clipping, unmapped now.
    pub unmapped: u64,
    /// Reads that were not looked at, by reason, in the order of
    /// [`Skipped::ALL`].
    pub skipped: [u64; Skipped::ALL.len()],
    /// Reads whose `MD` tag gives other bases than the reference.
    pub md_differs: u64,
    /// Reads whose `MD` or `NM` tag went away, because the reference bases
    /// to work out the new one are not known.
    pub untagged: u64,
}

impl Totals {
    fn add(&mut self, other: &Self) {
        self.records += other.records;
        self.trimmed += other.trimmed;
        self.bases += other.bases;
        self.unmapped += other.unmapped;
        for (mine, theirs) in self.skipped.iter_mut().zip(other.skipped) {
            *mine += theirs;
        }
        self.md_differs += other.md_differs;
        self.untagged += other.untagged;
    }
}

/// One end of a read as sequenced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ReadEnd {
    /// Stored bases to trim.
    trim: u32,
    /// Distance of the outermost stored base from the end of the molecule.
    /// Below 0 if the read goes past it.
    outside: i64,
    /// Which end of the molecule it is.
    end: End,
}

/// The ends of a read as sequenced, the 5' end first, by the native rules.
fn ends_of(record: &Record, lengths: Lengths) -> [ReadEnd; 2] {
    let end_at = |end, outside: i64| {
        let length = match end {
            End::Five => lengths.five,
            End::Three => lengths.three,
        };
        let trim = (i64::from(length) - outside).clamp(0, record.sequence.len() as i64);
        ReadEnd {
            trim: trim as u32,
            outside,
            end,
        }
    };
    let reverse = record.flags.is_reverse();
    let [left, right] = clips(record);
    let (first, last) = if reverse {
        (right, left)
    } else {
        (left, right)
    };
    let mate = Pairs::Fragments.mate(record);
    let (near, far) = match mate {
        Mate::Single | Mate::First => (End::Five, End::Three),
        Mate::Last => (End::Three, End::Five),
    };
    let outside = if mate == Mate::Single {
        i64::from(last.1)
    } else {
        // The template length tells how much of the fragment follows after
        // the alignment, if the mate lies in the direction of the read.
        let ahead = (record.template_length < 0) == reverse;
        match fragment_length(record) {
            Some(length) if ahead => {
                let span: i64 = record
                    .cigar
                    .iter()
                    .filter(|op| op.kind.consumes_reference())
                    .map(|op| i64::from(op.len))
                    .sum();
                i64::from(length) - span - i64::from(last.0 - last.1)
            }
            _ => i64::from(u32::MAX),
        }
    };
    [end_at(near, i64::from(first.1)), end_at(far, outside)]
}

/// Masks a base. Gives whether it was not masked yet.
fn mask_base(record: &mut Record, place: usize) -> bool {
    let mut new = record.sequence[place] != b'N';
    record.sequence[place] = b'N';
    if let Some(quality) = record.qualities.get_mut(place) {
        new |= *quality != 0;
        *quality = 0;
    }
    new
}

/// Masks so many bases at the left and at the right end as stored. Gives how
/// many were not masked yet.
fn mask(record: &mut Record, left: u32, right: u32) -> u64 {
    let bases = record.sequence.len();
    let left = bases.min(left as usize);
    let right = bases.saturating_sub(right as usize);
    (0..left)
        .chain(right..bases)
        .map(|place| u64::from(mask_base(record, place)))
        .sum()
}

/// Finds the bases of a read that damage can have changed, by their place in
/// the read as sequenced.
struct Finder<'a> {
    library: Library,
    ends: [ReadEnd; 2],
    /// Hard-clipped bases at each end, which the columns count.
    hard: [u32; 2],
    /// Whether the read is the other strand of its fragment.
    other_strand: bool,
    found: &'a mut Vec<u32>,
}

impl Finder<'_> {
    /// Whether the base this far from an end of the stored bases is one.
    fn damaged(&self, end: ReadEnd, place: u32, column: &Column) -> bool {
        if place >= end.trim {
            return false;
        }
        let (symbol, _) = self.library.substitution(end.end);
        let base = if symbol == Symbol::C { b'C' } else { b'G' };
        let base = if self.other_strand {
            complement(base)
        } else {
            base
        };
        let distance = u32::try_from(end.outside + i64::from(place)).unwrap_or(0);
        column.reference == base
            && (self.library.every_context(distance) || column.context != Context::NonCpG)
    }
}

impl EventSink for Finder<'_> {
    fn column(&mut self, column: &Column) {
        if column.kind != ColumnKind::Aligned {
            return;
        }
        let places = [column.pos5 - self.hard[0], column.pos3 - self.hard[1]];
        if (self.ends.into_iter().zip(places)).any(|(end, place)| self.damaged(end, place, column))
        {
            self.found.push(places[0]);
        }
    }

    fn read(&mut self, _: &ReadSummary) {}

    fn window(&self) -> Option<u32> {
        let [first, last] = self.ends;
        Some((first.trim + self.hard[0]).max(last.trim + self.hard[1]))
    }
}

/// Clips so many stored bases at the start of `ops`, those that are clipped
/// included, and with them what is left without an aligned base outside of
/// it. Gives how many reference positions the alignment lost, and how many of
/// them are in an [`AlignedReference`].
fn clip_start(ops: &mut Vec<CigarOp>, bases: u32) -> (u64, usize) {
    let clipped: u32 = ops
        .iter()
        .take_while(|op| !op.kind.is_aligned())
        .filter(|op| op.kind == CigarKind::SoftClip)
        .map(|op| op.len)
        .sum();
    if bases <= clipped {
        return (0, 0);
    }
    let hard = ops
        .iter()
        .take_while(|op| op.kind == CigarKind::HardClip)
        .count();
    let (mut soft, mut positions, mut aligned) = (0, 0, 0);
    let mut kept = ops[..hard].to_vec();
    let mut rest = ops[hard..].iter().copied();
    let mut inside = None;
    for op in rest.by_ref() {
        let mut taken = op.len;
        if op.kind.is_aligned() {
            taken = taken.min(bases.saturating_sub(soft));
        }
        if op.kind.consumes_read() {
            soft += taken;
        }
        if op.kind.consumes_reference() {
            positions += u64::from(taken);
        }
        if op.kind.is_aligned() || op.kind == CigarKind::Deletion {
            aligned += taken as usize;
        }
        if taken < op.len {
            inside = Some(CigarOp::new(op.kind, op.len - taken));
            break;
        }
    }
    kept.push(CigarOp::new(CigarKind::SoftClip, soft));
    kept.extend(inside);
    kept.extend(rest);
    *ops = kept;
    (positions, aligned)
}

/// Clips so many stored bases at the left and at the right end. Gives the
/// part of the reference bases that is still under the alignment, or `None`
/// if none is; the read is as it was then.
fn clip(record: &mut Record, left: u32, right: u32) -> Option<std::ops::Range<usize>> {
    let mut ops = record.cigar.clone();
    let (positions, start) = clip_start(&mut ops, left);
    ops.reverse();
    let (_, lost) = clip_start(&mut ops, right);
    ops.reverse();
    if !ops.iter().any(|op| op.kind.is_aligned()) {
        return None;
    }
    let under = |op: &&CigarOp| op.kind.is_aligned() || op.kind == CigarKind::Deletion;
    let all: usize = (record.cigar.iter().filter(under))
        .map(|op| op.len as usize)
        .sum();
    record.cigar = ops;
    record.position = record.position.map(|position| position + positions);
    Some(start..all - lost)
}

/// Clips as `SamFilter::softClip` of bamUtil does. False if nothing is left
/// but clips; the read is as it was then.
fn clip_as_bamutil(record: &mut Record, left: u32, right: u32) -> bool {
    if left == 0 && right == 0 {
        return true;
    }
    let bases: u64 = (record.cigar.iter())
        .filter(|op| op.kind.consumes_read())
        .map(|op| u64::from(op.len))
        .sum();
    if u64::from(left) + u64::from(right) >= bases {
        return false;
    }
    let (left, end) = (u64::from(left), bases - u64::from(right));
    let mut ops: Vec<CigarOp> = Vec::new();
    let mut add = |kind: CigarKind, len: u64| match ops.last_mut() {
        _ if len == 0 => {}
        Some(last) if last.kind == kind => last.len += len as u32,
        _ => ops.push(CigarOp::new(kind, len as u32)),
    };
    let mut rest = record.cigar.iter();
    let (mut seen, mut positions) = (0, 0);
    // Where the last clipped base is on the reference, if it is aligned.
    let mut last_position = None;
    let mut partly = None;
    while seen < left {
        let op = rest.next().expect("there are more bases than are clipped");
        let len = u64::from(op.len);
        if op.kind == CigarKind::HardClip {
            add(op.kind, len);
        }
        if op.kind.consumes_read() {
            last_position = (op.kind.is_aligned()).then(|| positions + left.min(seen + len) - seen);
            seen += len;
            partly = Some(op.kind);
        }
        if op.kind.consumes_reference() {
            positions += len;
        }
    }
    add(CigarKind::SoftClip, left);
    if let Some(kind) = partly {
        add(kind, seen.min(end) - left);
    }
    while seen <= end {
        let Some(op) = rest.next() else { break };
        let len = u64::from(op.len);
        if op.kind.consumes_read() {
            add(op.kind, len.min(end - seen));
            seen += len;
        } else {
            add(op.kind, len);
        }
    }
    add(CigarKind::SoftClip, u64::from(right));
    for op in rest.filter(|op| op.kind == CigarKind::HardClip) {
        add(op.kind, u64::from(op.len));
    }
    if ops
        .iter()
        .all(|op| matches!(op.kind, CigarKind::SoftClip | CigarKind::HardClip))
    {
        return false;
    }
    record.cigar = ops;
    if let Some(moved) = last_position {
        record.position = record.position.map(|position| position + moved);
    }
    true
}

/// Soft-clipped bases of a read.
fn soft_clipped(record: &Record) -> u64 {
    (record.cigar.iter())
        .filter(|op| op.kind == CigarKind::SoftClip)
        .map(|op| u64::from(op.len))
        .sum()
}

/// The `MD` tag and the edit distance of an alignment, as `samtools calmd`
/// has them: an `N` in the read is a mismatch.
fn md_and_distance(record: &Record, bases: &[u8]) -> (Vec<u8>, u32) {
    let mut md = Vec::new();
    let (mut run, mut distance) = (0_u32, 0);
    let mut read = record.sequence.iter();
    let mut reference = bases.iter();
    let number = |md: &mut Vec<u8>, run: &mut u32| {
        write!(md, "{run}").expect("writing to memory");
        *run = 0;
    };
    for op in &record.cigar {
        let len = op.len as usize;
        match op.kind {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                for (&read, &reference) in read.by_ref().zip(reference.by_ref()).take(len) {
                    if read == b'=' || read.eq_ignore_ascii_case(&reference) && reference != b'N' {
                        run += 1;
                    } else {
                        number(&mut md, &mut run);
                        md.push(reference);
                        distance += 1;
                    }
                }
            }
            CigarKind::Deletion => {
                number(&mut md, &mut run);
                md.push(b'^');
                md.extend(reference.by_ref().take(len));
                distance += op.len;
            }
            CigarKind::Insertion => {
                distance += op.len;
                read.by_ref().take(len).for_each(drop);
            }
            CigarKind::SoftClip => read.by_ref().take(len).for_each(drop),
            CigarKind::Skip | CigarKind::HardClip | CigarKind::Pad => {}
        }
    }
    number(&mut md, &mut run);
    (md, distance)
}

/// Whether the parts of a record fit each other.
fn check(record: &Record) -> Result<(), WalkError> {
    let sequence = record.sequence.len();
    let cigar = (record.cigar.iter())
        .filter(|op| op.kind.consumes_read())
        .map(|op| op.len as usize)
        .sum();
    if cigar != sequence {
        return Err(WalkError::SequenceLength { cigar, sequence });
    }
    let qualities = record.qualities.len();
    if qualities != 0 && qualities != sequence {
        return Err(WalkError::QualityLength {
            qualities,
            sequence,
        });
    }
    Ok(())
}

struct TrimCounter<'a> {
    lengths: Lengths,
    action: Action,
    rules: Rules,
    has_reference: bool,
    resolver: ReferenceResolver<'a>,
    /// Set when nothing more can be written.
    stop: &'a AtomicBool,
    totals: Totals,
    found: Vec<u32>,
}

impl TrimCounter<'_> {
    fn as_bamutil(&mut self, record: &mut Record) -> Result<(), Skipped> {
        if record.sequence.is_empty() {
            return Err(Skipped::NoAlignment);
        }
        let Lengths { five, three } = self.lengths;
        let (left, right) = if record.flags.is_reverse() {
            (three, five)
        } else {
            (five, three)
        };
        if self.action != Action::Clip {
            let masked = mask(record, left, right);
            self.totals.bases += masked;
            self.totals.trimmed += u64::from(masked > 0);
            return Ok(());
        }
        let before = soft_clipped(record);
        if clip_as_bamutil(record, left, right) {
            let clipped = soft_clipped(record) - before;
            self.totals.bases += clipped;
            self.totals.trimmed += u64::from(clipped > 0);
        } else {
            let mapped = !record.flags.is_unmapped();
            self.totals.trimmed += u64::from(mapped);
            self.totals.unmapped += u64::from(mapped);
            record.flags = Flags(
                (record.flags.0 | Flags::UNMAPPED)
                    & !(Flags::PROPER_PAIR | Flags::SECONDARY | Flags::SUPPLEMENTARY),
            );
            record.cigar.clear();
            record.mapping_quality = Some(0);
        }
        Ok(())
    }

    fn trim(&mut self, whole: &mut WholeRecord) -> Result<Result<(), Skipped>, PassError> {
        let record = &mut whole.record;
        if self.rules == Rules::BamUtil {
            return Ok(self.as_bamutil(record));
        }
        if let Some(reason) = pass::no_alignment(record) {
            return Ok(Err(reason));
        }
        let broken = |record: &Record, source| PassError::Record {
            read: record.to_string(),
            source,
        };
        check(record).map_err(|source| broken(record, source))?;

        let ends = ends_of(record, self.lengths);
        if ends.iter().all(|end| end.trim == 0) {
            return Ok(Ok(()));
        }
        // The reference bases say which bases are damaged, and what the tags
        // are afterwards.
        let tagged = whole.tags.has(*b"MD") || whole.tags.has(*b"NM");
        let only_damage = matches!(self.action, Action::MaskDamage(_));
        let known = record.md.is_some() || self.has_reference;
        let reference = if only_damage || tagged && known {
            match pass::aligned_bases(&mut self.resolver, record)? {
                Ok((reference, origin)) => {
                    if origin == (Origin::ReferenceOverMd { differs: true }) {
                        self.totals.md_differs += 1;
                    }
                    Some(reference)
                }
                Err(reason) if only_damage => return Ok(Err(reason)),
                Err(_) => None,
            }
        } else {
            None
        };

        let [near, far] = ends.map(|end| end.trim);
        let reverse = record.flags.is_reverse();
        let (left, right) = if reverse { (far, near) } else { (near, far) };
        let mut under = reference.map(|reference: AlignedReference<'_>| reference.bases);
        let changed = match (self.action, &reference) {
            (Action::MaskDamage(library), Some(reference)) => {
                let [left, right] = clips(record).map(|(_, hard)| hard);
                let mut finder = Finder {
                    library,
                    ends,
                    hard: if reverse {
                        [right, left]
                    } else {
                        [left, right]
                    },
                    other_strand: Pairs::Fragments.mate(record) == Mate::Last,
                    found: &mut self.found,
                };
                finder.found.clear();
                NativeView
                    .walk(record, reference, &mut finder)
                    .map_err(|source| broken(record, source))?;
                let last = record.sequence.len() - 1;
                (self.found.iter())
                    .map(|&place| place as usize)
                    .map(|place| if reverse { last - place } else { place })
                    .map(|place| u64::from(mask_base(record, place)))
                    .sum()
            }
            (Action::Clip, _) => {
                let before = soft_clipped(record);
                if let Some(kept) = clip(record, left, right) {
                    under = under.map(|bases| &bases[kept]);
                    soft_clipped(record) - before
                } else {
                    self.totals.unmapped += 1;
                    self.totals.trimmed += 1;
                    // Still secondary or supplementary if it was: another
                    // record holds the read.
                    record.flags = Flags((record.flags.0 | Flags::UNMAPPED) & !Flags::PROPER_PAIR);
                    record.cigar.clear();
                    record.mapping_quality = Some(0);
                    whole.tags.remove(*b"MD");
                    whole.tags.remove(*b"NM");
                    return Ok(Ok(()));
                }
            }
            _ => mask(record, left, right),
        };
        if changed == 0 {
            return Ok(Ok(()));
        }
        self.totals.bases += changed;
        self.totals.trimmed += 1;
        if !tagged {
            return Ok(Ok(()));
        }
        let new = under.map(|bases| md_and_distance(record, bases));
        self.totals.untagged += u64::from(new.is_none());
        for name in [*b"NM", *b"MD"] {
            if whole.tags.has(name) {
                match &new {
                    None => whole.tags.remove(name),
                    Some((md, _)) if name == *b"MD" => whole.tags.set_text(name, md),
                    Some((_, distance)) => whole.tags.set_integer(name, i64::from(*distance)),
                }
            }
        }
        Ok(Ok(()))
    }
}

impl Counter for TrimCounter<'_> {
    type Ordered = Batch;
    type Error = PassError;

    fn count(&mut self, _: &Record, _: &mut Batch) -> Result<(), PassError> {
        unreachable!("every record is taken whole")
    }

    fn take<R: RawRecords>(
        &mut self,
        raw: &R,
        index: usize,
        _: &mut Record,
        batch: &mut Batch,
    ) -> Result<(), Stop<PassError>> {
        if self.stop.load(Ordering::Relaxed) {
            return Err(Stop::Count(PassError::Stopped));
        }
        let mut whole = WholeRecord::default();
        raw.whole(index, &mut whole).map_err(Stop::Read)?;
        self.totals.records += 1;
        if let Err(reason) = self.trim(&mut whole).map_err(Stop::Count)? {
            self.totals.skipped[reason as usize] += 1;
        }
        batch.reads.push(whole);
        Ok(())
    }
}

/// Writes the reads of `source` to `reads`, with so many bases at the ends of
/// their molecules masked or clipped, and finishes it.
///
/// The optional fields of the reads have to be kept
/// ([`AlignmentFile::keep_tags`](crate::source::AlignmentFile::keep_tags)).
pub fn trim<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    lengths: Lengths,
    action: Action,
    rules: Rules,
    threads: Threads,
    reads: AlignmentWriter,
) -> Result<Totals, PassError> {
    let header: Header = source.header().clone();
    let stop = AtomicBool::new(false);
    let counters = pass::run(source, threads, Some(reads), None, &stop, || TrimCounter {
        lengths,
        action,
        rules,
        has_reference: reference.is_some(),
        resolver: ReferenceResolver::new(&header, reference),
        stop: &stop,
        totals: Totals::default(),
        found: Vec::new(),
    })?;
    let mut totals = Totals::default();
    for counter in &counters {
        totals.add(&counter.totals);
    }
    Ok(totals)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::{Strand, parse_cigar};

    fn text(ops: &[CigarOp]) -> String {
        ops.iter()
            .map(|op| format!("{}{}", op.len, char::from(op.kind.to_char())))
            .collect()
    }

    fn record(cigar: &str) -> Record {
        let cigar = parse_cigar(cigar.as_bytes()).expect("a CIGAR string");
        let bases = (cigar.iter())
            .filter(|op| op.kind.consumes_read())
            .map(|op| op.len as usize)
            .sum();
        Record {
            position: Some(100),
            cigar,
            sequence: vec![b'A'; bases],
            qualities: vec![30; bases],
            ..Record::default()
        }
    }

    #[test]
    fn a_clip_ends_at_an_aligned_base() {
        for (before, left, right, after, position, under) in [
            ("10M", 2, 3, "2S5M3S", 102, 2..7),
            ("10M", 0, 0, "10M", 100, 0..10),
            // What is clipped counts, and nothing is given back.
            ("3S10M4S", 2, 4, "3S10M4S", 100, 0..10),
            ("3S10M4S", 5, 5, "5S7M5S", 102, 2..9),
            ("2H3S10M1H", 4, 1, "2H4S8M1S1H", 101, 1..9),
            // An insertion that would be outermost is clipped with the rest,
            // and a deletion or a skipped region goes away.
            ("2M3I10M", 2, 0, "5S10M", 102, 2..12),
            ("2M3I10M", 3, 0, "5S10M", 102, 2..12),
            ("2M3D10M", 2, 0, "2S10M", 105, 5..15),
            ("2M50N10M", 2, 0, "2S10M", 152, 2..12),
            ("2M1P3I10M", 2, 0, "5S10M", 102, 2..12),
            ("10M3I2M", 0, 2, "10M5S", 100, 0..10),
            ("10M3D2M", 0, 3, "9M3S", 100, 0..9),
            ("2M3D10M", 1, 0, "1S1M3D10M", 101, 1..15),
            // An end that is not clipped keeps what it has.
            ("3I10M", 0, 1, "3I9M1S", 100, 0..9),
            ("3=1X6=", 3, 2, "3S1X4=2S", 103, 3..8),
        ] {
            let mut record = record(before);
            let kept = clip(&mut record, left, right);
            assert_eq!(text(&record.cigar), after, "{before} {left} {right}");
            assert_eq!(record.position, Some(position), "{before} {left} {right}");
            assert_eq!(kept, Some(under), "{before} {left} {right}");
        }
    }

    #[test]
    fn a_read_without_an_aligned_base_is_told() {
        for (cigar, left, right) in [
            ("5M", 5, 0),
            ("5M", 0, 9),
            ("5M", 3, 2),
            ("2M3I2M", 2, 2),
            ("4S2M1H", 5, 1),
        ] {
            let mut read = record(cigar);
            assert_eq!(clip(&mut read, left, right), None, "{cigar}");
            assert_eq!(read, record(cigar));
        }
    }

    /// From the source of bamUtil, where the golden cases do not go: as many
    /// bases as the read has are all of it, whatever lies between them, and
    /// nothing to clip leaves everything.
    #[test]
    fn bamutil_clips_whole_reads() {
        let clipped = |cigar: &str, left, right| {
            let mut read = record(cigar);
            let some_left = clip_as_bamutil(&mut read, left, right);
            (some_left, text(&read.cigar))
        };
        assert_eq!(clipped("2M1D2M", 2, 2), (false, "2M1D2M".to_owned()));
        assert_eq!(clipped("2M1D2M", 2, 1), (true, "2S1D1M1S".to_owned()));
        assert_eq!(clipped("2M3M", 0, 0), (true, "2M3M".to_owned()));
        assert_eq!(clipped("*", 0, 0), (true, String::new()));
    }

    #[test]
    fn masks_meet_in_the_middle() {
        for (left, right, masked, sequence) in [
            (0, 0, 0, "AAAAA"),
            (2, 1, 3, "NNAAN"),
            (3, 2, 5, "NNNNN"),
            (4, 4, 5, "NNNNN"),
            (9, 0, 5, "NNNNN"),
            (0, u32::MAX, 5, "NNNNN"),
        ] {
            let mut read = record("5M");
            assert_eq!(mask(&mut read, left, right), masked);
            assert_eq!(read.sequence, sequence.as_bytes());
            let kept = |place: usize| read.sequence[place] == b'A';
            assert!((0..5).all(|place| (read.qualities[place] == 30) == kept(place)));
            assert_eq!(mask(&mut read, left, right), 0, "they are masked already");
        }
        let mut half = record("5M");
        half.sequence[0] = b'N';
        half.qualities[4] = 0;
        assert_eq!(mask(&mut half, 1, 1), 2, "a base or a quality is new");
        let mut unscored = record("5M");
        unscored.qualities.clear();
        assert_eq!(mask(&mut unscored, 1, 1), 2);
        assert!(unscored.qualities.is_empty());
    }

    #[test]
    fn the_ends_of_a_read_are_those_of_its_molecule() {
        let lengths = Lengths { five: 7, three: 3 };
        let (first, last) = (Flags::FIRST, Flags::LAST);
        let pair = Flags::PAIRED | Flags::PROPER_PAIR;
        let back = Flags::REVERSE;
        for (cigar, flags, template, trims) in [
            ("40M", 0, 0, [7, 3]),
            ("2H40M4H", 0, 0, [5, 0]),
            ("2H40M4H", back, 0, [3, 1]),
            ("2S40M", 0, 0, [7, 3]),
            // One end of the fragment; the other is out of reach.
            ("40M", pair | first, 200, [7, 0]),
            ("40M", pair | last | back, -200, [3, 0]),
            ("40M", pair | first | back, -200, [7, 0]),
            // It is within reach: one base short of it, at it, past it.
            ("40M", pair | first, 41, [7, 2]),
            ("40M", pair | last | back, -41, [3, 6]),
            ("40M", pair | first, 40, [7, 3]),
            ("40M2S", pair | first, 40, [7, 5]),
            ("40M1S2H", pair | first, 40, [7, 4]),
            ("30M5D10M", pair | first, 45, [7, 3]),
            ("30M5N10M", pair | first, 47, [7, 1]),
            // It lies the other way, or is not known.
            ("40M", pair | first, -40, [7, 0]),
            ("40M", pair | first | back, 40, [7, 0]),
            ("40M", Flags::PAIRED | first, 40, [7, 0]),
            ("40M", pair | first, 0, [7, 0]),
            // Neither first nor last.
            ("40M", pair, 200, [7, 3]),
        ] {
            let mut read = record(cigar);
            read.flags = Flags(flags);
            read.template_length = template;
            let ends = ends_of(&read, lengths);
            assert_eq!(
                ends.map(|end| end.trim),
                trims,
                "{cigar} {flags} {template}"
            );
        }
    }

    #[test]
    fn the_tags_are_those_of_calmd() {
        let mut read = record("1S3M1I2D2M1P5N2=");
        read.sequence = b"GACNTTG=A".to_vec();
        // Under the alignment: ACG, the deleted CC, TG, NA.
        let (md, distance) = md_and_distance(&read, b"ACGCCTGNA");
        assert_eq!(String::from_utf8(md).as_deref(), Ok("2G0^CC4"));
        assert_eq!(distance, 4);
        read.sequence = b"GACGTTGNA".to_vec();
        let (md, distance) = md_and_distance(&read, b"ACGCCTGNA");
        assert_eq!(String::from_utf8(md).as_deref(), Ok("3^CC2N1"));
        assert_eq!(distance, 4);
    }

    #[test]
    fn damage_is_as_deep_as_it_is_above_the_limit() {
        let mut counts = Counts::new(4);
        let mut add = |end, position, reference, read, n: u32| {
            for _ in 0..n {
                counts.add(
                    end,
                    Strand::Forward,
                    position,
                    reference,
                    read,
                    Context::NonCpG,
                );
            }
        };
        use Symbol::{A, C, G, T};
        // 5': 50 %, nothing seen, 25 %, 10 %. 3': 0 from the start on.
        add(End::Five, 0, C, T, 1);
        add(End::Five, 0, C, C, 1);
        add(End::Five, 2, C, T, 1);
        add(End::Five, 2, C, C, 3);
        add(End::Five, 3, C, T, 1);
        add(End::Five, 3, C, C, 9);
        add(End::Three, 0, G, G, 5);
        add(End::Three, 0, C, A, 5);
        let library = Library::default();
        let five = |limit| depth(&counts, library, End::Five, limit);
        assert_eq!(five(0.5), Ok(0));
        assert_eq!(five(0.3), Ok(2));
        assert_eq!(five(0.25), Ok(2));
        assert_eq!(five(0.1), Ok(3));
        let error = TooDeep {
            end: End::Five,
            positions: 4,
            lowest: Some(0.1),
        };
        assert_eq!(five(0.09), Err(error));
        assert_eq!(depth(&counts, library, End::Three, 0.0), Ok(0));
        let empty = depth(&Counts::new(2), library, End::Three, 1.0);
        assert_eq!(empty.expect_err("nothing seen").lowest, None);
    }
}
