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
//!
//! The views for mapDamage and PMDtools follow in milestones M4 and M6.
//!
//! A view does no counting and applies no filter. It hands columns to an
//! [`EventSink`]; which positions and which reads are counted is the sink's
//! and the caller's business.

use crate::record::{CigarKind, Record, Strand};

mod dp11;
mod native;

pub use dp11::Dp11View;
pub use native::NativeView;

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
    /// Length of the read or molecule as the view defines it.
    pub length: u32,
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
}

/// A borrowed sink is a sink.
impl<S: EventSink + ?Sized> EventSink for &mut S {
    #[inline]
    fn column(&mut self, column: &Column) {
        (**self).column(column);
    }

    fn read(&mut self, summary: &ReadSummary) {
        (**self).read(summary);
    }
}

/// Two sinks that take the same events, the first one first.
impl<A: EventSink, B: EventSink> EventSink for (A, B) {
    #[inline]
    fn column(&mut self, column: &Column) {
        self.0.column(column);
        self.1.column(column);
    }

    fn read(&mut self, summary: &ReadSummary) {
        self.0.read(summary);
        self.1.read(summary);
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
}

impl<'a> AlignedReference<'a> {
    /// A reference without flanking bases, as rebuilt from an `MD` tag.
    pub const fn new(bases: &'a [u8]) -> Self {
        Self {
            bases,
            before: None,
            after: None,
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
            length,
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
    }

    impl EventSink for Collect {
        fn column(&mut self, column: &Column) {
            self.columns.push(*column);
        }

        fn read(&mut self, summary: &ReadSummary) {
            self.reads.push(*summary);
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
