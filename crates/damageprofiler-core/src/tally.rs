//! Everything that is counted for one group of reads.
//!
//! A [`Tally`] is the sink an [`AlignmentView`](crate::view::AlignmentView)
//! reports into: the count tensor plus the histograms. It holds integers only,
//! so tallies filled by different threads merge by addition into the same
//! result, whatever the number of threads and the order of the reads.

use crate::counts::{Cells, Counts, Counts16, End, SparseCounts, Symbol};
use crate::histogram::Histogram;
use crate::record::Strand;
use crate::view::{Column, ColumnKind, EventSink, ReadSummary};

/// Counters that can be filled on several threads and combined afterwards.
///
/// `merge` must be commutative and associative, and merging with a fresh
/// accumulator must change nothing; integer addition has these properties.
pub trait Accumulator: Send {
    /// Adds what `other` has counted.
    fn merge(&mut self, other: &Self);
}

/// What happens to soft-clipped bases.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SoftClips {
    /// They are counted like any other column. With the `dp-1.1` view they show
    /// in read composition, as in DamageProfiler 1.1.
    Counted,
    /// They stay out of the count tensor. How many bases were clipped per read
    /// is still recorded.
    Excluded,
}

/// The counters of one group of reads.
///
/// The counts of the columns are a [`Counts`] unless the tally is one of very
/// many, in which case they start as a [`SparseCounts`] (see [`Tally::small`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tally<C = Counts> {
    soft_clips: SoftClips,
    /// Reference symbol against read symbol by end, strand and position.
    pub counts: C,
    /// Read lengths, forward strand then reverse strand.
    pub lengths: [Histogram; 2],
    /// Edit distances.
    pub edit_distances: Histogram,
    /// Soft-clipped bases per read.
    pub soft_clipped: Histogram,
    /// Number of reads.
    pub reads: u64,
}

/// The positions DamageProfiler 1.1 counts from each end (D-04).
const DP11_WINDOW: u32 = 100;

impl Tally {
    /// An empty tally for the first `window` positions from each end.
    pub fn new(window: u32, soft_clips: SoftClips) -> Self {
        Self {
            soft_clips,
            counts: Counts::new(window),
            lengths: [Histogram::new(), Histogram::new()],
            edit_distances: Histogram::new(),
            soft_clipped: Histogram::new(),
            reads: 0,
        }
    }

    /// A tally for the `dp-1.1` view: 100 positions, soft clips counted.
    ///
    /// DamageProfiler 1.1 counts 100 positions whatever `-l` says, because it
    /// resets the value after the first read (deviation D-04).
    pub fn dp11() -> Self {
        Self::new(DP11_WINDOW, SoftClips::Counted)
    }

    /// A tally for the native view: soft clips stay out of the counts.
    pub fn native(window: u32) -> Self {
        Self::new(window, SoftClips::Excluded)
    }

    /// A tally with the same settings and nothing counted, for another thread.
    pub fn fresh(&self) -> Self {
        Self::new(self.counts.window(), self.soft_clips)
    }

    /// A tally with the same settings and nothing counted that takes little
    /// room while few reads have gone into it.
    ///
    /// # Panics
    ///
    /// If the window does not [fit](SparseCounts::fits) a list of cells.
    pub fn fresh_small(&self) -> Tally<SparseCounts> {
        Tally::small(self.counts.window(), self.soft_clips)
    }

    /// Roughly the bytes the tally takes.
    pub fn bytes(&self) -> usize {
        size_of::<Self>() + self.counts.bytes() + self.bytes_of_histograms()
    }
}

impl<C> Tally<C> {
    /// The length histogram of one strand.
    pub fn lengths(&self, strand: Strand) -> &Histogram {
        &self.lengths[strand as usize]
    }

    fn bytes_of_histograms(&self) -> usize {
        self.lengths.iter().map(Histogram::bytes).sum::<usize>()
            + self.edit_distances.bytes()
            + self.soft_clipped.bytes()
    }

    /// Adds everything of `other` but its counts of columns.
    fn merge_histograms<D>(&mut self, other: &Tally<D>) {
        assert_eq!(
            self.soft_clips, other.soft_clips,
            "tallies with different settings"
        );
        for (mine, theirs) in self.lengths.iter_mut().zip(&other.lengths) {
            mine.merge(theirs);
        }
        self.edit_distances.merge(&other.edit_distances);
        self.soft_clipped.merge(&other.soft_clipped);
        self.reads += other.reads;
    }
}

impl Tally<SparseCounts> {
    /// An empty tally whose counts are a list of the cells in use.
    ///
    /// For one of very many groups of reads, most of which few reads go into.
    /// After each read, ask [`Tally::is_crowded`]; when the answer is yes, the
    /// tally belongs into [`Tally::to_full`].
    pub fn small(window: u32, soft_clips: SoftClips) -> Self {
        Self {
            soft_clips,
            counts: SparseCounts::new(window),
            lengths: [Histogram::new(), Histogram::new()],
            edit_distances: Histogram::new(),
            soft_clipped: Histogram::new(),
            reads: 0,
        }
    }

    /// A small tally for the `dp-1.1` view, with the settings of [`Tally::dp11`].
    pub fn dp11_small() -> Self {
        Self::small(DP11_WINDOW, SoftClips::Counted)
    }

    /// Whether the list of cells has outgrown its use.
    pub const fn is_crowded(&self) -> bool {
        self.counts.is_crowded()
    }

    /// The same tally with a number for every cell.
    pub fn to_full(&self) -> Tally {
        let mut full = Tally::new(self.counts.window(), self.soft_clips);
        self.add_to(&mut full);
        full
    }

    /// Adds this tally to one with a number for every cell.
    ///
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    pub fn add_to(&self, full: &mut Tally) {
        self.counts.add_to(&mut full.counts);
        full.merge_histograms(self);
    }

    /// Adds `other`. The sum may be [crowded](Self::is_crowded).
    ///
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    pub fn merge_small(&mut self, other: &Self) {
        assert_eq!(
            self.soft_clips, other.soft_clips,
            "tallies with different settings"
        );
        self.counts.merge(&other.counts);
        self.merge_histograms(other);
    }

    /// Roughly the bytes the tally takes.
    pub fn bytes(&self) -> usize {
        size_of::<Self>() + self.counts.bytes() + self.bytes_of_histograms()
    }
}

impl Tally<SparseCounts> {
    /// The same tally with a 16-bit number for every cell, if the counts fit.
    pub fn to_mid(&self) -> Option<Tally<Counts16>> {
        let counts = self.counts.to_mid()?;
        let mut mid = Tally {
            soft_clips: self.soft_clips,
            counts,
            lengths: [Histogram::new(), Histogram::new()],
            edit_distances: Histogram::new(),
            soft_clipped: Histogram::new(),
            reads: 0,
        };
        mid.merge_histograms(self);
        Some(mid)
    }
}

impl Tally<Counts16> {
    /// Whether a count has outgrown its 16 bits, so that the tally belongs
    /// into [`Tally::to_full`].
    pub const fn is_crowded(&self) -> bool {
        self.counts.is_crowded()
    }

    /// The same tally with a 64-bit number for every cell.
    pub fn to_full(&self) -> Tally {
        let mut full = Tally::new(self.counts.window(), self.soft_clips);
        self.add_to(&mut full);
        full
    }

    /// Adds this tally to one with a 64-bit number for every cell.
    ///
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    pub fn add_to(&self, full: &mut Tally) {
        self.counts.add_to(&mut full.counts);
        full.merge_histograms(self);
    }

    /// Adds `other`, if every count of the sum fits 16 bits. Otherwise
    /// nothing changes and the answer is `false`.
    ///
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    pub fn merge_mid(&mut self, other: &Self) -> bool {
        assert_eq!(
            self.soft_clips, other.soft_clips,
            "tallies with different settings"
        );
        let fits = self.counts.merge(&other.counts);
        if fits {
            self.merge_histograms(other);
        }
        fits
    }

    /// Adds a small tally, if every count of the sum fits 16 bits. Otherwise
    /// nothing changes and the answer is `false`.
    ///
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    pub fn take_small(&mut self, small: &Tally<SparseCounts>) -> bool {
        assert_eq!(
            self.soft_clips, small.soft_clips,
            "tallies with different settings"
        );
        let fits = self.counts.take(&small.counts);
        if fits {
            self.merge_histograms(small);
        }
        fits
    }

    /// Roughly the bytes the tally takes.
    pub fn bytes(&self) -> usize {
        size_of::<Self>() + self.counts.bytes() + self.bytes_of_histograms()
    }
}

impl<C: Cells> EventSink for Tally<C> {
    // Always in line: left to the compiler, the 16-bit counters were called
    // for every column, with the column handed over in memory, and that cost
    // more than the counting.
    #[inline(always)]
    fn column(&mut self, column: &Column) {
        if column.kind == ColumnKind::SoftClip && self.soft_clips == SoftClips::Excluded {
            return;
        }
        let reference = Symbol::of(column.reference);
        let read = Symbol::of(column.read);
        for (end, position) in [(End::Five, column.pos5), (End::Three, column.pos3)] {
            self.counts.add(
                end,
                column.strand,
                position,
                reference,
                read,
                column.context,
            );
        }
    }

    fn read(&mut self, summary: &ReadSummary) {
        self.lengths[summary.strand as usize].add(summary.length);
        self.edit_distances.add(summary.edit_distance);
        self.soft_clipped.add(summary.soft_clipped);
        self.reads += 1;
    }

    #[inline]
    fn window(&self) -> Option<u32> {
        Some(self.counts.window())
    }
}

impl Accumulator for Tally {
    /// # Panics
    ///
    /// If the two tallies were made with different settings.
    fn merge(&mut self, other: &Self) {
        self.merge_histograms(other);
        self.counts.merge(&other.counts);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Record;
    use crate::view::testing::record;
    use crate::view::{AlignedReference, AlignmentView, Context, Dp11View, NativeView};

    fn walk<V: AlignmentView>(view: &V, tally: &mut Tally, read: &Record, reference: &str) {
        view.walk(read, &AlignedReference::new(reference.as_bytes()), tally)
            .unwrap();
    }

    #[test]
    fn a_read_is_counted_from_both_ends() {
        let mut tally = Tally::native(10);
        // Reference ACGT, read ATGT: a C>T at the second base.
        walk(
            &NativeView,
            &mut tally,
            &record("4M", "ATGT", false),
            "ACGT",
        );
        let at = |end, position| {
            tally
                .counts
                .get(end, Strand::Forward, position, Symbol::C, Symbol::T)
        };
        assert_eq!(at(End::Five, 1), 1);
        assert_eq!(at(End::Three, 2), 1);
        assert_eq!(at(End::Five, 2) + at(End::Three, 1), 0);
        assert_eq!(tally.reads, 1);
        assert_eq!(tally.lengths(Strand::Forward).count(4), 1);
        assert!(tally.lengths(Strand::Reverse).is_empty());
        assert_eq!(tally.edit_distances.count(1), 1);
        assert_eq!(tally.soft_clipped.count(0), 1);
    }

    #[test]
    fn reverse_reads_go_to_their_own_strand_in_molecule_orientation() {
        let mut tally = Tally::native(10);
        // Stored read ATGT on the reverse strand is the molecule ACAT; the stored C>T
        // is a G>A at molecule position 2 from the 5' end.
        walk(&NativeView, &mut tally, &record("4M", "ATGT", true), "ACGT");
        assert_eq!(
            tally
                .counts
                .get(End::Five, Strand::Reverse, 2, Symbol::G, Symbol::A),
            1
        );
        assert_eq!(
            tally
                .counts
                .get(End::Three, Strand::Reverse, 1, Symbol::G, Symbol::A),
            1
        );
        assert_eq!(
            tally
                .counts
                .get(End::Five, Strand::Forward, 2, Symbol::G, Symbol::A),
            0
        );
        assert_eq!(tally.lengths(Strand::Reverse).count(4), 1);
    }

    #[test]
    fn soft_clips_are_counted_or_left_out() {
        let read = record("2S3M", "TTACG", false);
        let composition = |tally: &Tally, position| {
            tally
                .counts
                .read_total(End::Five, Strand::Forward, position, Symbol::T)
        };

        let mut java = Tally::dp11();
        walk(&Dp11View, &mut java, &read, "ACG");
        assert_eq!((composition(&java, 0), composition(&java, 1)), (1, 1));
        assert_eq!(
            java.counts
                .get(End::Five, Strand::Forward, 0, Symbol::Other, Symbol::T),
            1
        );
        assert_eq!(java.lengths(Strand::Forward).count(5), 1);

        let mut native = Tally::native(100);
        walk(&NativeView, &mut native, &read, "ACG");
        assert_eq!((composition(&native, 0), composition(&native, 1)), (0, 0));
        // The clipped bases still shift the positions of the aligned ones.
        assert_eq!(
            native
                .counts
                .get(End::Five, Strand::Forward, 2, Symbol::A, Symbol::A),
            1
        );
        assert_eq!(native.soft_clipped.count(2), 1);
        assert_eq!(native.lengths(Strand::Forward).count(5), 1);
    }

    #[test]
    fn insertions_and_deletions_face_a_gap() {
        let mut tally = Tally::native(10);
        // 2M 1I 1M 1D 1M: read AC T G . T, reference AC . G A T.
        walk(
            &NativeView,
            &mut tally,
            &record("2M1I1M1D1M", "ACTGT", false),
            "ACGAT",
        );
        let get = |position, reference, read| {
            tally
                .counts
                .get(End::Five, Strand::Forward, position, reference, read)
        };
        assert_eq!(get(2, Symbol::Gap, Symbol::T), 1);
        assert_eq!(get(4, Symbol::A, Symbol::Gap), 1);
        assert_eq!(tally.edit_distances.count(2), 1);
    }

    #[test]
    fn context_reaches_the_counts() {
        let mut tally = Tally::native(10);
        // Reference ACGT: the C is followed by G.
        walk(
            &NativeView,
            &mut tally,
            &record("4M", "ATGT", false),
            "ACGT",
        );
        let get = |context| {
            tally.counts.get_in_context(
                End::Five,
                Strand::Forward,
                1,
                Symbol::C,
                Symbol::T,
                context,
            )
        };
        assert_eq!(
            (
                get(Context::CpG),
                get(Context::NonCpG),
                get(Context::Unknown)
            ),
            (1, 0, 0)
        );
    }

    #[test]
    fn a_rejected_record_leaves_the_tally_untouched() {
        let mut tally = Tally::native(10);
        let broken = record("5M", "ACGT", false);
        assert!(
            NativeView
                .walk(&broken, &AlignedReference::new(b"ACGTA"), &mut tally)
                .is_err()
        );
        assert_eq!(tally, Tally::native(10));
    }

    /// Reads with clips, indels and mismatches on both strands.
    fn reads() -> Vec<(Record, &'static str)> {
        vec![
            (record("4M", "ATGT", false), "ACGT"),
            (record("4M", "ATGT", true), "ACGT"),
            (record("2S3M", "TTACG", false), "ACG"),
            (record("2M1I1M1D1M", "ACTGT", true), "ACGAT"),
            (record("6M", "CCGGAA", false), "CCGGAT"),
            (record("3M2S", "ACGTT", true), "ACG"),
            (record("5M", "ACGTN", false), "ACGTA"),
        ]
    }

    #[test]
    fn any_split_between_tallies_merges_to_the_same_result() {
        let reads = reads();
        for make in [Tally::dp11 as fn() -> Tally, || Tally::native(3)] {
            let fill = |tally: &mut Tally, (read, reference): &(Record, &str)| {
                if tally.soft_clips == SoftClips::Counted {
                    // The dp-1.1 view wants its reference without deleted bases.
                    let _ =
                        Dp11View.walk(read, &AlignedReference::new(reference.as_bytes()), tally);
                } else {
                    walk(&NativeView, tally, read, reference);
                }
            };
            let mut all = make();
            reads.iter().for_each(|read| fill(&mut all, read));
            assert!(all.reads >= 6);

            // Every way of dealing the reads to three tallies.
            for assignment in 0..3usize.pow(reads.len() as u32) {
                let mut parts = [make(), make(), make()];
                let mut rest = assignment;
                for read in &reads {
                    fill(&mut parts[rest % 3], read);
                    rest /= 3;
                }
                let mut merged = all.fresh();
                for order in [[0, 1, 2], [2, 0, 1], [1, 2, 0]] {
                    let mut this = all.fresh();
                    order.iter().for_each(|&i| this.merge(&parts[i]));
                    if order == [0, 1, 2] {
                        merged = this;
                    } else {
                        assert_eq!(this, merged);
                    }
                }
                assert_eq!(merged, all, "assignment {assignment}");
            }
        }
    }

    #[test]
    #[should_panic(expected = "different settings")]
    fn merging_tallies_of_different_settings_is_refused() {
        Tally::new(100, SoftClips::Counted).merge(&Tally::new(100, SoftClips::Excluded));
    }
}
