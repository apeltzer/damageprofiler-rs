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

/// The symbols a flanking base is counted as: `A`, `C`, `G`, `T` and the rest.
const FLANK_SYMBOLS: u32 = 5;

/// The reference bases next to the ends of the molecules: by end, strand,
/// distance from the end and base.
///
/// A group of reads with few flanking bases keeps a list of the counts that
/// are not zero; the list becomes an array once the array is smaller. Which
/// of the two holds the counts follows from what they are, so two `Flanks`
/// that count the same are equal field by field.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Flanks {
    /// Bases counted on each side.
    around: u32,
    /// The counts by key in ascending order, while there are few.
    few: Vec<(u32, u64)>,
    /// A count for every key once there are many; empty before.
    all: Vec<u64>,
}

impl Flanks {
    /// Nothing counted, for up to `around` bases on each side.
    pub const fn new(around: u32) -> Self {
        Self {
            around,
            few: Vec::new(),
            all: Vec::new(),
        }
    }

    /// Bases counted on each side.
    pub const fn around(&self) -> u32 {
        self.around
    }

    /// Number of keys.
    const fn cells(&self) -> usize {
        self.around as usize * 4 * FLANK_SYMBOLS as usize
    }

    const fn key(end: End, strand: Strand, distance: u32, symbol: Symbol) -> u32 {
        ((distance * 2 + end as u32) * 2 + strand as u32) * FLANK_SYMBOLS + symbol as u32
    }

    /// Counts the flanking bases of one end of a molecule, the one next to the
    /// end first, already complemented for the reverse strand. Bases beyond
    /// [`around`](Self::around) are left out.
    ///
    /// # Panics
    ///
    /// If a symbol is a gap.
    #[inline]
    pub fn add(&mut self, end: End, strand: Strand, bases: impl IntoIterator<Item = Symbol>) {
        let bases = (0..self.around).zip(bases);
        if self.all.is_empty() {
            for (distance, symbol) in bases {
                assert!(symbol != Symbol::Gap, "a gap as a flanking base");
                self.add_key(Self::key(end, strand, distance, symbol), 1);
            }
        } else {
            // Once there is a count for every key, a base is one addition.
            for (distance, symbol) in bases {
                assert!(symbol != Symbol::Gap, "a gap as a flanking base");
                self.all[Self::key(end, strand, distance, symbol) as usize] += 1;
            }
        }
    }

    fn add_key(&mut self, key: u32, n: u64) {
        if n == 0 {
            return;
        }
        if self.all.is_empty() {
            match self.few.binary_search_by_key(&key, |&(known, _)| known) {
                Ok(at) => self.few[at].1 += n,
                Err(at) => {
                    self.few.insert(at, (key, n));
                    // An entry of the list takes twice the room of a count.
                    if self.few.len() * 2 > self.cells() {
                        self.all = vec![0; self.cells()];
                        for (key, n) in std::mem::take(&mut self.few) {
                            self.all[key as usize] += n;
                        }
                    }
                }
            }
        } else {
            self.all[key as usize] += n;
        }
    }

    /// The number of `symbol` at `distance` (0 for the base next to the end)
    /// from `end` on `strand`.
    pub fn get(&self, end: End, strand: Strand, distance: u32, symbol: Symbol) -> u64 {
        if distance >= self.around || symbol == Symbol::Gap {
            return 0;
        }
        let key = Self::key(end, strand, distance, symbol);
        if self.all.is_empty() {
            self.few
                .binary_search_by_key(&key, |&(known, _)| known)
                .map_or(0, |at| self.few[at].1)
        } else {
            self.all[key as usize]
        }
    }

    /// Whether nothing was counted.
    pub fn is_empty(&self) -> bool {
        self.few.is_empty() && self.all.is_empty()
    }

    /// Adds what `other` counted.
    ///
    /// # Panics
    ///
    /// If the two count different numbers of bases.
    pub fn merge(&mut self, other: &Self) {
        assert_eq!(self.around, other.around, "flanks of different widths");
        if other.all.is_empty() {
            for &(key, n) in &other.few {
                self.add_key(key, n);
            }
        } else {
            for (key, &n) in (0..).zip(&other.all) {
                self.add_key(key, n);
            }
        }
    }

    /// Roughly the bytes the counts take.
    pub fn bytes(&self) -> usize {
        self.few.capacity() * size_of::<(u32, u64)>() + self.all.capacity() * size_of::<u64>()
    }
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
    /// Divergences in tenths of a percent, as [`divergence`] gives them.
    pub divergences: Histogram,
    /// Soft-clipped bases per read.
    pub soft_clipped: Histogram,
    /// The reference bases next to the ends of the molecules.
    pub flanks: Flanks,
    /// Number of reads.
    pub reads: u64,
    /// Number of reads on the forward and on the reverse strand. A read of a
    /// pair is counted on the strand of its fragment, and a read without a
    /// length is not in `lengths`, so these are the reads, where the
    /// histograms of the lengths are the molecules whose length is known.
    pub strands: [u64; 2],
}

/// Tenths of a percent in the whole.
pub const TENTHS_OF_ALL: u32 = 1000;

/// The divergence of a read in tenths of a percent, rounded up: the share of
/// its alignment columns, the aligned, inserted and deleted bases, that are
/// part of its edit distance. Clipped bases are not columns. `None` for a
/// read without columns.
///
/// Its identity is the rest, [`TENTHS_OF_ALL`] minus the divergence,
/// rounded down. For the native view, whose edit distance counts
/// mismatches, inserted and deleted bases, that is the share of the columns
/// where the read matches the reference, as BLAST gives identity, and 100 %
/// only for a read without any difference. The divergence is kept rather
/// than the identity because the reads that match well, most of them, then
/// have small values, which a histogram holds in little memory.
pub fn divergence(summary: &ReadSummary) -> Option<u32> {
    let columns =
        u64::from(summary.aligned) + u64::from(summary.inserted) + u64::from(summary.deleted);
    let matches = columns.checked_sub(u64::from(summary.edit_distance))?;
    // The identity is at most 1000, as matches do not exceed columns.
    (columns > 0).then(|| TENTHS_OF_ALL - (matches * u64::from(TENTHS_OF_ALL) / columns) as u32)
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
            divergences: Histogram::new(),
            soft_clipped: Histogram::new(),
            flanks: Flanks::new(0),
            reads: 0,
            strands: [0, 0],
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

    /// The same tally, counting up to `around` reference bases next to each
    /// end of a molecule.
    #[must_use]
    pub fn with_flanks(mut self, around: u32) -> Self {
        self.flanks = Flanks::new(around);
        self
    }

    /// A tally with the same settings and nothing counted, for another thread.
    pub fn fresh(&self) -> Self {
        Self::new(self.counts.window(), self.soft_clips).with_flanks(self.flanks.around())
    }

    /// A tally with the same settings and nothing counted that takes little
    /// room while few reads have gone into it.
    ///
    /// # Panics
    ///
    /// If the window does not [fit](SparseCounts::fits) a list of cells.
    pub fn fresh_small(&self) -> Tally<SparseCounts> {
        let mut small = Tally::small(self.counts.window(), self.soft_clips);
        small.flanks = Flanks::new(self.flanks.around());
        small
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
            + self.divergences.bytes()
            + self.soft_clipped.bytes()
            + self.flanks.bytes()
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
        self.divergences.merge(&other.divergences);
        self.soft_clipped.merge(&other.soft_clipped);
        self.flanks.merge(&other.flanks);
        self.reads += other.reads;
        for (mine, theirs) in self.strands.iter_mut().zip(other.strands) {
            *mine += theirs;
        }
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
            divergences: Histogram::new(),
            soft_clipped: Histogram::new(),
            flanks: Flanks::new(0),
            reads: 0,
            strands: [0, 0],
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
        let mut full =
            Tally::new(self.counts.window(), self.soft_clips).with_flanks(self.flanks.around());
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
            divergences: Histogram::new(),
            soft_clipped: Histogram::new(),
            flanks: Flanks::new(self.flanks.around()),
            reads: 0,
            strands: [0, 0],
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
        let mut full =
            Tally::new(self.counts.window(), self.soft_clips).with_flanks(self.flanks.around());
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
        if let Some(length) = summary.length {
            self.lengths[summary.strand as usize].add(length);
        }
        self.strands[summary.strand as usize] += 1;
        self.edit_distances.add(summary.edit_distance);
        if let Some(divergence) = divergence(summary) {
            self.divergences.add(divergence);
        }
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
    fn flanks_are_counted_by_end_strand_distance_and_base() {
        use Symbol::{A, C, G, Other, T};
        let mut flanks = Flanks::new(3);
        // Bases beyond the width are left out.
        flanks.add(End::Five, Strand::Forward, [A, C, G, T]);
        flanks.add(End::Three, Strand::Reverse, [Other, Other]);
        assert_eq!(flanks.get(End::Five, Strand::Forward, 0, A), 1);
        assert_eq!(flanks.get(End::Five, Strand::Forward, 2, G), 1);
        assert_eq!(flanks.get(End::Five, Strand::Forward, 3, T), 0);
        assert_eq!(flanks.get(End::Five, Strand::Reverse, 0, A), 0);
        assert_eq!(flanks.get(End::Three, Strand::Reverse, 1, Other), 1);
        assert_eq!(flanks.get(End::Three, Strand::Reverse, 1, Symbol::Gap), 0);
        assert!(!flanks.is_empty() && Flanks::new(3).is_empty());
    }

    #[test]
    fn flanks_hold_the_same_however_they_were_added_up() {
        // 60 keys: a list while at most 30 are used, an array after that.
        let mut one = Flanks::new(3);
        let mut halves = [Flanks::new(3), Flanks::new(3)];
        let mut reads = 0;
        for end in End::BOTH {
            for strand in [Strand::Forward, Strand::Reverse] {
                for base in [Symbol::A, Symbol::C, Symbol::G, Symbol::T, Symbol::Other] {
                    let bases = [base, base, Symbol::A];
                    one.add(end, strand, bases);
                    halves[reads % 2].add(end, strand, bases);
                    reads += 1;
                }
            }
        }
        assert!(!one.all.is_empty(), "an array by now");
        assert!(halves.iter().all(|half| half.all.is_empty()), "lists");
        let mut merged = halves[1].clone();
        merged.merge(&halves[0]);
        assert_eq!(merged, one);
        let mut other_way = halves[0].clone();
        other_way.merge(&halves[1]);
        assert_eq!(other_way, one);
        assert_eq!(one.get(End::Three, Strand::Reverse, 2, Symbol::A), 5);
        // A tally keeps its width through every form.
        let tally = Tally::native(5).with_flanks(3);
        let mut small = tally.fresh_small();
        small.flanks.add(End::Five, Strand::Forward, [Symbol::C]);
        assert_eq!(small.to_full().flanks.around(), 3);
        assert_eq!(
            small.to_mid().map(|mid| mid.to_full().flanks),
            Some(small.flanks.clone())
        );
        assert_eq!(tally.fresh().flanks, Flanks::new(3));
    }

    #[test]
    #[should_panic(expected = "flanks of different widths")]
    fn flanks_of_different_widths_do_not_merge() {
        Flanks::new(3).merge(&Flanks::new(4));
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

    #[test]
    fn the_identity_is_rounded_down_and_kept_as_the_divergence() {
        let summary = |aligned: u32, inserted: u32, deleted: u32, edit_distance: u32| ReadSummary {
            strand: Strand::Forward,
            length: Some(aligned + inserted),
            edit_distance,
            aligned,
            inserted,
            deleted,
            soft_clipped: 5,
            hard_clipped: 0,
            reference_span: u64::from(aligned + deleted),
        };
        // 39 of 40 columns match: 97.5 % exactly, 2.5 % divergence.
        assert_eq!(divergence(&summary(40, 0, 0, 1)), Some(25));
        // 44 of 45: 97.77 %, 97.7 % rounded down, 2.3 % divergence.
        assert_eq!(divergence(&summary(45, 0, 0, 1)), Some(23));
        // Inserted and deleted bases are columns, clipped bases are not: 30
        // aligned with one mismatch, 2 inserted and 1 deleted are 33 columns
        // of which 29 match, 87.87 %, so 87.8 %.
        assert_eq!(divergence(&summary(30, 2, 1, 4)), Some(122));
        assert_eq!(divergence(&summary(30, 0, 0, 0)), Some(0));
        // Without columns there is no identity, nor with more differences
        // than columns, which no view reports.
        assert_eq!(divergence(&summary(0, 0, 0, 0)), None);
        assert_eq!(divergence(&summary(3, 0, 0, 4)), None);

        let mut tally = Tally::native(5);
        tally.read(&summary(40, 0, 0, 1));
        tally.read(&summary(0, 0, 0, 0));
        assert_eq!((tally.reads, tally.divergences.total()), (2, 1));
        assert_eq!(tally.divergences.count(25), 1);
    }
}
