//! Alignment views: one record in, a stream of columns out.
//!
//! A view walks the CIGAR of a record and reports every position of the read
//! as a [`Column`]: the read base, the reference base under it, and how far the
//! position is from each end of the molecule. Columns are in molecule
//! orientation, so for a reverse-strand read both bases are complemented and
//! the 5' end is the last base of the stored sequence.
//!
//! The original tools disagree on what a position is, so each convention is its
//! own view:
//!
//! * [`Dp11View`] sees an alignment as DamageProfiler 1.1 does.
//! * [`NativeView`] is the convention of the `profile` command.
//! * [`MapDamageView`] is that of mapDamage 2.2.3.
//!
//! The view for PMDtools follows in milestone M6.
//!
//! A view does no counting and applies no filter. It hands columns to an
//! [`EventSink`]; which positions and which reads are counted is the sink's
//! and the caller's business.

use crate::record::{CigarKind, Record, Strand};

mod dp11;
mod mapdamage;
mod native;
#[cfg(test)]
mod plain;

pub use dp11::Dp11View;
pub use mapdamage::MapDamageView;
pub(crate) use native::complement;
pub use native::{NativeView, flanks};

/// Stands for "no base on this side" in a [`Column`]: the reference byte of an
/// inserted base, the read byte of a deleted one.
pub const GAP: u8 = b'-';

/// The reference byte of a soft-clipped base. htsjdk writes `0` there, and
/// DamageProfiler's edit distance depends on it.
pub const CLIP: u8 = b'0';

/// What a column is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ColumnKind {
    /// A read base aligned to a reference base (`M`, `=`, `X`).
    Aligned,
    /// A read base with no reference base (`I`). `reference` is [`GAP`].
    Insertion,
    /// A reference base with no read base (`D`). `read` is [`GAP`].
    Deletion,
    /// A soft-clipped read base (`S`). `reference` is [`CLIP`].
    SoftClip,
}

/// Whether a reference C or G is part of a CpG dinucleotide.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Context {
    /// The reference base is neither C nor G, or the view does not report context.
    None,
    /// C followed by G, or G preceded by C, on the reference.
    CpG,
    /// C or G whose neighbour is known and does not make a CpG.
    NonCpG,
    /// C or G whose neighbour is not known: the alignment ends there, or a
    /// skipped region lies in between.
    Unknown,
}

/// One position of an alignment, in molecule orientation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Column {
    /// Strand of the read the column belongs to.
    pub strand: Strand,
    /// What the column is.
    pub kind: ColumnKind,
    /// Distance from the 5' end of the molecule; the terminal base has 0.
    pub pos5: u32,
    /// Distance from the 3' end of the molecule; the terminal base has 0.
    pub pos3: u32,
    /// Reference base, [`GAP`] or [`CLIP`].
    pub reference: u8,
    /// Read base or [`GAP`].
    pub read: u8,
    /// Phred quality of the read base, if the record has qualities.
    pub quality: Option<u8>,
    /// CpG context of the reference base.
    pub context: Context,
}

/// What a view reports once per record, after its columns.
///
/// `length` and `edit_distance` follow the view's convention. The other fields
/// are plain facts about the CIGAR and are the same in every view.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadSummary {
    /// Strand of the read.
    pub strand: Strand,
    /// Length of the read or molecule as the view defines it; `None` where
    /// it is not known, for a read of a pair whose fragment has no length.
    pub length: Option<u32>,
    /// Edit distance to the reference as the view defines it.
    pub edit_distance: u32,
    /// Read bases aligned to a reference base (`M`, `=`, `X`).
    pub aligned: u32,
    /// Inserted read bases.
    pub inserted: u32,
    /// Deleted reference bases.
    pub deleted: u32,
    /// Soft-clipped read bases.
    pub soft_clipped: u32,
    /// Hard-clipped bases.
    pub hard_clipped: u32,
    /// Reference positions covered, skipped regions included.
    pub reference_span: u64,
}

/// Receives what a view finds.
pub trait EventSink {
    /// One column of the current record.
    fn column(&mut self, column: &Column);
    /// The record is complete. Called once, after its last column.
    fn read(&mut self, summary: &ReadSummary);
    /// How far from an end of the molecule the sink looks: a column whose
    /// `pos5` and `pos3` are both this number or more is of no use to it, and
    /// a view may leave such columns out. `None`, which is what a sink says
    /// unless it knows better, asks for every column.
    ///
    /// What a view reports once per record does not depend on this.
    #[inline]
    fn window(&self) -> Option<u32> {
        None
    }
}

/// A borrowed sink is a sink.
impl<S: EventSink + ?Sized> EventSink for &mut S {
    #[inline(always)]
    fn column(&mut self, column: &Column) {
        (**self).column(column);
    }

    fn read(&mut self, summary: &ReadSummary) {
        (**self).read(summary);
    }

    #[inline]
    fn window(&self) -> Option<u32> {
        (**self).window()
    }
}

/// Two sinks that take the same events, the first one first.
impl<A: EventSink, B: EventSink> EventSink for (A, B) {
    #[inline(always)]
    fn column(&mut self, column: &Column) {
        self.0.column(column);
        self.1.column(column);
    }

    fn read(&mut self, summary: &ReadSummary) {
        self.0.read(summary);
        self.1.read(summary);
    }

    /// The wider of the two.
    #[inline]
    fn window(&self) -> Option<u32> {
        Some(self.0.window()?.max(self.1.window()?))
    }
}

/// Which columns of a molecule a sink looks at ([`EventSink::window`]).
///
/// Positions are counted in the stored orientation: `before` is the number
/// of bases of the molecule left of a column.
#[derive(Clone, Copy, Debug)]
struct Reach {
    window: Option<u32>,
    /// Columns with fewer bases before them are within reach of the left end.
    left: u32,
    /// Columns with this many bases before them, or more, are within reach of
    /// the right end.
    right: u32,
}

impl Reach {
    fn new(window: Option<u32>, molecule: u32) -> Self {
        let width = window.unwrap_or(u32::MAX);
        Self {
            window,
            left: width.min(molecule),
            right: molecule.saturating_sub(width),
        }
    }

    /// For a run of `len` columns with one base each, the first of which has
    /// `before` bases before it: the columns `..head` and `tail..` of the run
    /// are within reach of an end, those between are not.
    #[inline]
    fn of(&self, before: u32, len: u32) -> (usize, usize) {
        let head = self.left.saturating_sub(before).min(len);
        let tail = self.right.saturating_sub(before).clamp(head, len);
        (head as usize, tail as usize)
    }

    /// Whether a column at these distances from the two ends is within reach.
    #[inline]
    fn holds(&self, pos5: u32, pos3: u32) -> bool {
        self.window
            .is_none_or(|window| pos5 < window || pos3 < window)
    }
}

/// The reference under one alignment.
///
/// `bases` holds one base for every `M`, `=`, `X` and `D` position of the
/// CIGAR, in reference order, and nothing for skipped regions (`N`). It can be
/// rebuilt from the `MD` tag or cut from a FASTA file; a view does not care
/// which.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AlignedReference<'a> {
    /// Reference bases under the alignment.
    pub bases: &'a [u8],
    /// The reference base just left of the alignment, if known. Not available
    /// from an `MD` tag.
    pub before: Option<u8>,
    /// The reference base just right of the alignment, if known.
    pub after: Option<u8>,
    /// Up to the number of flanking bases that were asked for from the
    /// reference sequence left of the alignment, in reference order, so that
    /// the last is next to it; as stored. Fewer where the sequence begins,
    /// none without a reference sequence.
    ///
    /// These come from the reference sequence even when `bases` and `before`
    /// come from an `MD` tag.
    pub left: &'a [u8],
    /// The same right of the alignment, the first next to it.
    pub right: &'a [u8],
}

impl<'a> AlignedReference<'a> {
    /// A reference without flanking bases, as rebuilt from an `MD` tag.
    pub const fn new(bases: &'a [u8]) -> Self {
        Self {
            bases,
            before: None,
            after: None,
            left: &[],
            right: &[],
        }
    }
}

/// A record cannot be walked. Nothing has been sent to the sink.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum WalkError {
    /// The record has no CIGAR.
    #[error("record has no CIGAR")]
    NoCigar,
    /// CIGAR and sequence disagree on the read length.
    #[error("CIGAR describes {cigar} read bases, the sequence has {sequence}")]
    SequenceLength {
        /// Read bases according to the CIGAR.
        cigar: usize,
        /// Bases in the sequence.
        sequence: usize,
    },
    /// The record has qualities, but not one per base.
    #[error("{qualities} base qualities for {sequence} bases")]
    QualityLength {
        /// Number of qualities.
        qualities: usize,
        /// Bases in the sequence.
        sequence: usize,
    },
    /// CIGAR and reference disagree on the number of reference bases.
    #[error("CIGAR covers {cigar} reference bases, {reference} were supplied")]
    ReferenceLength {
        /// Reference bases according to the CIGAR, skips excluded.
        cigar: usize,
        /// Reference bases supplied.
        reference: usize,
    },
    /// The read is too long for 32-bit positions.
    #[error("read of {0} bases is too long")]
    TooLong(u64),
}

/// A position convention.
pub trait AlignmentView {
    /// Reports every column of `record` to `sink`, then its summary.
    ///
    /// The record is checked first. On an error the sink has seen nothing of
    /// it, so a caller may skip the record and carry on.
    fn walk<S: EventSink>(
        &self,
        record: &Record,
        reference: &AlignedReference<'_>,
        sink: &mut S,
    ) -> Result<(), WalkError>;
}

/// Lengths derived from a CIGAR.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Shape {
    aligned: u64,
    inserted: u64,
    deleted: u64,
    soft_clipped: u64,
    /// Hard-clipped bases before the first base of the stored sequence.
    hard_clipped_left: u64,
    /// Hard-clipped bases after the last base of the stored sequence.
    hard_clipped_right: u64,
    reference_span: u64,
}

impl Shape {
    fn of(record: &Record) -> Self {
        let mut shape = Self::default();
        let mut seen_read_base = false;
        for op in &record.cigar {
            let len = u64::from(op.len);
            match op.kind {
                CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                    shape.aligned += len;
                }
                CigarKind::Insertion => shape.inserted += len,
                CigarKind::Deletion => shape.deleted += len,
                CigarKind::SoftClip => shape.soft_clipped += len,
                CigarKind::HardClip if seen_read_base => shape.hard_clipped_right += len,
                CigarKind::HardClip => shape.hard_clipped_left += len,
                CigarKind::Skip | CigarKind::Pad => {}
            }
            seen_read_base |= op.kind.consumes_read();
            if op.kind.consumes_reference() {
                shape.reference_span += len;
            }
        }
        shape
    }

    /// Bases the CIGAR expects in the stored sequence.
    fn read_bases(&self) -> u64 {
        self.aligned + self.inserted + self.soft_clipped
    }

    /// Bases the CIGAR expects in an [`AlignedReference`].
    fn reference_bases(&self) -> u64 {
        self.aligned + self.deleted
    }

    /// Checks record and reference against the CIGAR. After this, a walk
    /// cannot run out of bases.
    fn check(record: &Record, reference: &AlignedReference<'_>) -> Result<Self, WalkError> {
        if record.cigar.is_empty() {
            return Err(WalkError::NoCigar);
        }
        let shape = Self::of(record);
        let molecule = shape.read_bases() + shape.hard_clipped_left + shape.hard_clipped_right;
        if molecule > u64::from(u32::MAX) || shape.reference_bases() > u64::from(u32::MAX) {
            return Err(WalkError::TooLong(molecule.max(shape.reference_bases())));
        }
        if shape.read_bases() != record.sequence.len() as u64 {
            return Err(WalkError::SequenceLength {
                cigar: shape.read_bases() as usize,
                sequence: record.sequence.len(),
            });
        }
        if !record.qualities.is_empty() && record.qualities.len() != record.sequence.len() {
            return Err(WalkError::QualityLength {
                qualities: record.qualities.len(),
                sequence: record.sequence.len(),
            });
        }
        if shape.reference_bases() != reference.bases.len() as u64 {
            return Err(WalkError::ReferenceLength {
                cigar: shape.reference_bases() as usize,
                reference: reference.bases.len(),
            });
        }
        Ok(shape)
    }

    fn summary(&self, strand: Strand, length: u32, edit_distance: u32) -> ReadSummary {
        ReadSummary {
            strand,
            length: Some(length),
            edit_distance,
            aligned: self.aligned as u32,
            inserted: self.inserted as u32,
            deleted: self.deleted as u32,
            soft_clipped: self.soft_clipped as u32,
            hard_clipped: (self.hard_clipped_left + self.hard_clipped_right) as u32,
            reference_span: self.reference_span,
        }
    }
}

#[cfg(test)]
pub(crate) mod testing {
    //! Helpers shared by the tests of the views.

    use super::*;
    use crate::record::{Flags, parse_cigar};

    /// A sink that keeps everything it is given.
    #[derive(Default)]
    pub struct Collect {
        pub columns: Vec<Column>,
        pub reads: Vec<ReadSummary>,
        /// How far from the ends it says it looks; `None` for every column.
        pub window: Option<u32>,
    }

    impl EventSink for Collect {
        fn column(&mut self, column: &Column) {
            self.columns.push(*column);
        }

        fn read(&mut self, summary: &ReadSummary) {
            self.reads.push(*summary);
        }

        fn window(&self) -> Option<u32> {
            self.window
        }
    }

    pub fn record(cigar: &str, sequence: &str, reverse: bool) -> Record {
        Record {
            flags: Flags(if reverse { Flags::REVERSE } else { 0 }),
            cigar: parse_cigar(cigar.as_bytes()).unwrap(),
            sequence: sequence.as_bytes().to_vec(),
            ..Record::default()
        }
    }

    pub fn walk<V: AlignmentView>(view: &V, record: &Record, reference: &str) -> Collect {
        let mut sink = Collect::default();
        view.walk(
            record,
            &AlignedReference::new(reference.as_bytes()),
            &mut sink,
        )
        .unwrap();
        sink
    }

    /// The columns as `pos5:reference>read`, ordered from the 5' end.
    pub fn from_five_prime(sink: &Collect) -> Vec<String> {
        let mut columns = sink.columns.clone();
        columns.sort_by_key(|c| c.pos5);
        columns
            .iter()
            .map(|c| format!("{}:{}>{}", c.pos5, c.reference as char, c.read as char))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::testing::record;
    use super::*;

    #[test]
    fn shape_separates_leading_and_trailing_hard_clips() {
        let shape = Shape::of(&record("3H2S4M1I2D5N4M1S7H", "ACGTACGTACGT", false));
        assert_eq!(
            shape,
            Shape {
                aligned: 8,
                inserted: 1,
                deleted: 2,
                soft_clipped: 3,
                hard_clipped_left: 3,
                hard_clipped_right: 7,
                reference_span: 15,
            }
        );
        assert_eq!(shape.read_bases(), 12);
        assert_eq!(shape.reference_bases(), 10);
    }

    #[test]
    fn check_rejects_inconsistent_records() {
        let reference = AlignedReference::new(b"ACGT");
        let mut r = record("4M", "ACGT", false);
        assert!(Shape::check(&r, &reference).is_ok());

        r.qualities = vec![30; 3];
        assert_eq!(
            Shape::check(&r, &reference),
            Err(WalkError::QualityLength {
                qualities: 3,
                sequence: 4
            })
        );
        r.qualities.clear();

        r.sequence.pop();
        assert_eq!(
            Shape::check(&r, &reference),
            Err(WalkError::SequenceLength {
                cigar: 4,
                sequence: 3
            })
        );

        let r = record("4M2D", "ACGT", false);
        assert_eq!(
            Shape::check(&r, &reference),
            Err(WalkError::ReferenceLength {
                cigar: 6,
                reference: 4
            })
        );

        let r = record("*", "ACGT", false);
        assert_eq!(Shape::check(&r, &reference), Err(WalkError::NoCigar));
    }
}

#[cfg(test)]
mod against_plain {
    //! The views in use against the plain ones of [`plain`], on made-up
    //! alignments.

    use super::testing::Collect;
    use super::*;
    use crate::record::{CigarOp, Flags};
    use crate::tally::Tally;

    /// A small generator of numbers, the same on every run.
    struct Numbers(u64);

    impl Numbers {
        fn below(&mut self, n: u64) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0 % n
        }

        fn of<T: Copy>(&mut self, choices: &[T]) -> T {
            choices[self.below(choices.len() as u64) as usize]
        }

        fn bases(&mut self, len: usize, letters: &[u8]) -> Vec<u8> {
            (0..len).map(|_| self.of(letters)).collect()
        }
    }

    /// An alignment with its reference, as a view takes them: any operations
    /// in any order, some of them of no length, any byte for a base.
    fn made_up(numbers: &mut Numbers) -> (Record, Vec<u8>, Option<u8>, Option<u8>) {
        // Mostly the four bases, so that matches, mismatches and CpGs are
        // common; sometimes anything that a file may hold.
        let letters: &[u8] = match numbers.below(4) {
            0 => b"ACGT",
            1 => b"CG",
            2 => b"ACGTacgtNn",
            _ => b"ACGTUacgtuNnRYKMBVDHSW-0.=*",
        };
        let kinds = [
            CigarKind::Match,
            CigarKind::Match,
            CigarKind::Match,
            CigarKind::SequenceMatch,
            CigarKind::SequenceMismatch,
            CigarKind::Insertion,
            CigarKind::Deletion,
            CigarKind::Skip,
            CigarKind::SoftClip,
            CigarKind::HardClip,
            CigarKind::Pad,
        ];
        let longest = numbers.of(&[1, 4, 4, 30, 30, 400]);
        let cigar: Vec<CigarOp> = (0..1 + numbers.below(7))
            .map(|_| CigarOp {
                kind: numbers.of(&kinds),
                len: numbers.below(longest + 1) as u32,
            })
            .collect();
        let of = |wanted: fn(CigarKind) -> bool| -> usize {
            cigar
                .iter()
                .filter(|op| wanted(op.kind))
                .map(|op| op.len as usize)
                .sum()
        };
        let read = of(|kind| kind.consumes_read());
        let under = of(|kind| kind.is_aligned() || kind == CigarKind::Deletion);
        let mut sequence = numbers.bases(read, letters);
        let mut reference = numbers.bases(under, letters);
        // A read that mostly agrees with its reference.
        if numbers.below(2) == 0 {
            for (base, other) in sequence.iter_mut().zip(&reference) {
                if numbers.below(8) > 0 {
                    *base = *other;
                }
            }
        }
        if numbers.below(8) == 0 {
            reference.make_ascii_lowercase();
        }
        let qualities = if numbers.below(2) == 0 {
            Vec::new()
        } else {
            (0..read).map(|_| numbers.below(42) as u8).collect()
        };
        let record = Record {
            flags: Flags(numbers.of(&[0, Flags::REVERSE])),
            cigar,
            sequence,
            qualities,
            ..Record::default()
        };
        let flank = |numbers: &mut Numbers| (numbers.below(3) > 0).then(|| numbers.of(letters));
        let (before, after) = (flank(numbers), flank(numbers));
        (record, reference, before, after)
    }

    fn within(column: &Column, window: u32) -> bool {
        column.pos5 < window || column.pos3 < window
    }

    #[test]
    fn the_views_report_what_the_plain_ones_report() {
        let mut numbers = Numbers(0x853c_49e6_748f_ea9b);
        let (mut columns, mut left_out, mut refused) = (0, 0, 0);
        for round in 0..60_000 {
            let (record, bases, before, after) = made_up(&mut numbers);
            let reference = AlignedReference {
                bases: &bases,
                before,
                after,
                left: &[],
                right: &[],
            };
            let window = numbers.of(&[0, 1, 2, 3, 5, 10, 25, 100, 1000]);
            for native in [true, false] {
                let what = format!("round {round}, native {native}, {record:?}, {reference:?}");
                let mut plain = Collect::default();
                let mut every = Collect::default();
                let mut some = Collect {
                    window: Some(window),
                    ..Collect::default()
                };
                let (mut tally, mut plain_tally) = if native {
                    (Tally::native(window), Tally::native(window))
                } else {
                    (Tally::dp11(), Tally::dp11())
                };
                let results = if native {
                    [
                        plain::native(&record, &reference, &mut plain),
                        NativeView.walk(&record, &reference, &mut every),
                        NativeView.walk(&record, &reference, &mut some),
                        plain::native(&record, &reference, &mut plain_tally),
                        NativeView.walk(&record, &reference, &mut tally),
                    ]
                } else {
                    [
                        plain::dp11(&record, &reference, &mut plain),
                        Dp11View.walk(&record, &reference, &mut every),
                        Dp11View.walk(&record, &reference, &mut some),
                        plain::dp11(&record, &reference, &mut plain_tally),
                        Dp11View.walk(&record, &reference, &mut tally),
                    ]
                };
                assert!(results.iter().all(|result| *result == results[0]), "{what}");
                refused += usize::from(results[0].is_err());

                // Asked for every column: the same columns in the same order.
                assert_eq!(every.columns, plain.columns, "{what}");
                assert_eq!(every.reads, plain.reads, "{what}");
                // Asked for those near the ends: these, all of them, no
                // others, and the same said of the read.
                let near: Vec<Column> = plain
                    .columns
                    .iter()
                    .filter(|column| within(column, window))
                    .copied()
                    .collect();
                assert_eq!(some.columns, near, "window {window}, {what}");
                assert_eq!(some.reads, plain.reads, "window {window}, {what}");
                // And the counts are the same.
                assert_eq!(tally, plain_tally, "{what}");
                columns += plain.columns.len();
                left_out += plain.columns.len() - some.columns.len();
            }
        }
        // The test has seen what it is for.
        assert!(columns > 3_000_000, "{columns} columns");
        assert!(left_out > 1_000_000, "{left_out} columns left out");
        assert!(refused < 1_000, "{refused} alignments refused");
    }

    #[test]
    fn two_sinks_are_given_what_the_one_that_looks_further_asks_for() {
        let window = |a, b| {
            let (a, b) = (
                Collect {
                    window: a,
                    ..Collect::default()
                },
                Collect {
                    window: b,
                    ..Collect::default()
                },
            );
            (a, b).window()
        };
        assert_eq!(window(Some(3), Some(7)), Some(7));
        assert_eq!(window(Some(7), Some(0)), Some(7));
        assert_eq!(window(None, Some(7)), None);
        assert_eq!(window(Some(7), None), None);
        let mut tally = Tally::native(25);
        assert_eq!(tally.window(), Some(25));
        let borrowed = &mut tally;
        assert_eq!(EventSink::window(&borrowed), Some(25));
        assert_eq!(crate::statistics::FirstSeen::new().window(), Some(0));
    }
}
