//! Mean, median and standard deviation of read lengths.
//!
//! Two variants, because the numbers of DamageProfiler 1.1 are not those of the
//! data:
//!
//! * [`Summary::of`] computes the statistics from the histograms with integer
//!   sums. The result does not depend on the order of the reads or on the
//!   number of threads.
//! * [`dp11_summary`] gives what DamageProfiler 1.1 writes to `dmgprof.json`
//!   and MultiQC shows. The Java tool counts every length that occurs once too
//!   often on each strand (deviation D-03), and it sums floating-point numbers
//!   in the iteration order of its hash maps, which depends on the order in
//!   which lengths are first seen in the input. [`FirstSeen`] records that
//!   order.

use crate::histogram::Histogram;
use crate::java_hash::integer_key_order;
use crate::record::Strand;
use crate::view::{Column, EventSink, ReadSummary};

/// Statistics of a set of read lengths.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Summary {
    /// Number of reads.
    pub reads: u64,
    /// Arithmetic mean.
    pub mean: f64,
    /// Median: the middle value, or the mean of the two middle values.
    pub median: f64,
    /// Sample standard deviation, with `reads - 1` in the denominator. Zero for
    /// a single read.
    pub std_dev: f64,
}

impl Summary {
    /// The statistics of all values in the given histograms together, or `None`
    /// if they are empty.
    pub fn of<'a>(histograms: impl IntoIterator<Item = &'a Histogram>) -> Option<Self> {
        let mut all = Histogram::new();
        for histogram in histograms {
            all.merge(histogram);
        }
        let reads = all.total();
        if reads == 0 {
            return None;
        }
        let sum = all.sum();
        let mean = sum as f64 / reads as f64;
        Some(Self {
            reads,
            mean,
            median: median(&all, reads),
            std_dev: std_dev(&all, reads, sum, mean),
        })
    }
}

/// The value at 1-based `rank` in ascending order.
fn at_rank(histogram: &Histogram, rank: u64) -> u32 {
    let mut seen = 0u64;
    for (value, count) in histogram.iter() {
        seen += count;
        if seen >= rank {
            return value;
        }
    }
    unreachable!("rank {rank} beyond the {seen} values")
}

fn median(histogram: &Histogram, reads: u64) -> f64 {
    let lower = at_rank(histogram, reads.div_ceil(2));
    let upper = at_rank(histogram, reads / 2 + 1);
    (f64::from(lower) + f64::from(upper)) / 2.0
}

fn std_dev(histogram: &Histogram, reads: u64, sum: u128, mean: f64) -> f64 {
    if reads < 2 {
        return 0.0;
    }
    // (n Σx² - (Σx)²) / (n (n - 1)) in integers, as long as they fit.
    let n = u128::from(reads);
    let exact = histogram
        .iter()
        .try_fold(0u128, |squares, (value, count)| {
            let value = u128::from(value);
            squares.checked_add((value * value).checked_mul(u128::from(count))?)
        })
        .and_then(|squares| n.checked_mul(squares))
        .and_then(|left| Some((left.checked_sub(sum.checked_mul(sum)?)?, n * (n - 1))));
    let variance = match exact {
        Some((numerator, denominator)) => numerator as f64 / denominator as f64,
        // Too large for 128 bits: more than 10^12 reads of megabase length.
        None => {
            let squares: f64 = histogram
                .iter()
                .map(|(value, count)| {
                    let distance = f64::from(value) - mean;
                    distance * distance * count as f64
                })
                .sum();
            squares / (reads - 1) as f64
        }
    };
    variance.sqrt()
}

/// The order in which read lengths are first seen on each strand.
///
/// Needed for [`dp11_summary`] only. It is a sink like
/// [`Tally`](crate::tally::Tally) and takes the same reads; `(tally, first_seen)`
/// is a sink that feeds both.
///
/// Unlike a tally it depends on the order of the reads. Parts filled from
/// consecutive stretches of the input are joined with
/// [`append`](Self::append), in input order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FirstSeen {
    order: [Vec<u32>; 2],
    known: [Histogram; 2],
}

impl FirstSeen {
    /// Nothing seen yet.
    pub fn new() -> Self {
        Self::default()
    }

    /// Notes a read of this length.
    pub fn add(&mut self, strand: Strand, length: u32) {
        let strand = strand as usize;
        if self.known[strand].count(length) == 0 {
            self.known[strand].add(length);
            self.order[strand].push(length);
        }
    }

    /// The lengths of one strand in the order of their first appearance.
    pub fn lengths(&self, strand: Strand) -> &[u32] {
        &self.order[strand as usize]
    }

    /// Adds what was seen in the stretch of input that follows this one.
    pub fn append(&mut self, later: &Self) {
        for strand in [Strand::Forward, Strand::Reverse] {
            for &length in later.lengths(strand) {
                self.add(strand, length);
            }
        }
    }
}

impl EventSink for FirstSeen {
    #[inline]
    fn column(&mut self, _column: &Column) {}

    fn read(&mut self, summary: &ReadSummary) {
        if let Some(length) = summary.length {
            self.add(summary.strand, length);
        }
    }

    /// No column is looked at.
    #[inline]
    fn window(&self) -> Option<u32> {
        Some(0)
    }
}

/// The summary statistics of DamageProfiler 1.1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dp11Summary {
    /// `summary_stats.mean_readlength`.
    pub mean: f64,
    /// `summary_stats.std`.
    pub std_dev: f64,
    /// `summary_stats.median`.
    pub median: f64,
    /// Whether the order of the Java tool's sums is certain; see
    /// [`JavaHashMap::order_is_known`](crate::java_hash::JavaHashMap::order_is_known).
    /// If not, the last digits of mean and standard deviation may differ from
    /// the Java tool's. The median does not depend on the order.
    pub order_is_known: bool,
}

/// What DamageProfiler 1.1 reports for these read lengths.
///
/// `lengths` are the histograms of forward and reverse strand, `first_seen`
/// the order in which their lengths appeared. A length that is missing from
/// `first_seen` is taken as seen after all others, in ascending order.
///
/// The time grows with the number of reads, not of lengths: the running sums
/// are repeated addition for addition, because that is the only way to get
/// their rounding errors right.
pub fn dp11_summary(lengths: &[Histogram; 2], first_seen: &FirstSeen) -> Dp11Summary {
    let mut runs = Vec::new();
    let mut order_is_known = true;
    for strand in [Strand::Forward, Strand::Reverse] {
        let histogram = &lengths[strand as usize];
        let seen = first_seen.lengths(strand);
        let inserted = seen
            .iter()
            .copied()
            .filter(|&length| histogram.count(length) > 0)
            .chain(
                histogram
                    .iter()
                    .map(|(length, _)| length)
                    .filter(|length| !seen.contains(length)),
            );
        let (order, known) = integer_key_order(inserted);
        order_is_known &= known;
        runs.extend(
            order
                .into_iter()
                .map(|length| (length, histogram.count(length))),
        );
    }
    let (mean, std_dev, median) = dp11_statistics(&runs);
    Dp11Summary {
        mean,
        std_dev,
        median,
        order_is_known,
    }
}

/// Mean, standard deviation and median as the Java tool gets them from
/// commons-math3 3.5, for lengths with their counts in the order of the Java
/// tool's loops: the forward map, then the reverse map.
///
/// Every length is taken once more than it occurred (deviation D-03).
///
/// The formulas are those of commons-math's `Mean`, `Variance` and
/// `Percentile` (Apache License 2.0): a mean corrected in a second pass, a
/// variance corrected by the sum of deviations, and a percentile at position
/// `p (n + 1) / 100` with linear interpolation.
pub fn dp11_statistics(runs: &[(u32, u64)]) -> (f64, f64, f64) {
    let runs: Vec<(f64, u64)> = runs
        .iter()
        .map(|&(length, count)| (f64::from(length), count + 1))
        .collect();
    let n: u64 = runs.iter().map(|&(_, times)| times).sum();
    if n == 0 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let size = n as f64;
    let mean = {
        let estimate = repeated_sum(&runs, |value| value) / size;
        estimate + repeated_sum(&runs, |value| value - estimate) / size
    };
    let std_dev = if n == 1 {
        0.0
    } else {
        let squares = repeated_sum(&runs, |value| (value - mean) * (value - mean));
        let deviations = repeated_sum(&runs, |value| value - mean);
        // The second term is commons-math's correction for an inexact mean. With the
        // mean above it is too small to change a digit in any recorded case.
        ((squares - deviations * deviations / size) / (size - 1.0)).sqrt()
    };

    let mut sorted: Vec<(f64, u64)> = runs;
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let at = |rank: u64| -> f64 {
        let mut seen = 0u64;
        for &(value, times) in &sorted {
            seen += times;
            if seen >= rank {
                return value;
            }
        }
        unreachable!("rank {rank} beyond the {seen} values")
    };
    let position = 50.0 * (n + 1) as f64 / 100.0;
    let median = if n == 1 || position < 1.0 {
        at(1)
    } else if position >= size {
        at(n)
    } else {
        let below = position.floor();
        let (lower, upper) = (at(below as u64), at(below as u64 + 1));
        lower + (position - below) * (upper - lower)
    };
    (mean, std_dev, median)
}

/// Adds `term(value)` once for every occurrence, one after the other, as a
/// loop over the single values does.
fn repeated_sum(runs: &[(f64, u64)], term: impl Fn(f64) -> f64) -> f64 {
    let mut sum = 0.0f64;
    for &(value, times) in runs {
        sum = add_repeatedly(sum, term(value), times);
    }
    sum
}

/// `sum` after `term` was added to it `times` times, one addition after the
/// other and each of them rounded: to the bit what the loop
/// `for _ in 0..times { sum += term }` gives, without going through it.
///
/// The Java tool adds the length of every read to a sum, four times over, so
/// the last digits of its mean and standard deviation are those of that many
/// rounded additions. Going through them took a hundredth of a second for
/// every million reads.
///
/// While a sum stays between two powers of two, the numbers it can be lie
/// evenly spaced, and adding the same term moves it by the same whole number
/// of spaces every time ([`stride`]). So all the additions up to the next
/// power of two are one multiplication, and what is left to go through one
/// by one are the few additions at each power of two that the sum passes.
fn add_repeatedly(mut sum: f64, term: f64, mut times: u64) -> f64 {
    while times > 0 {
        if term == 0.0 || !term.is_finite() || !sum.is_finite() {
            // The sum is where it stays after one such addition: adding
            // nothing changes at most the sign of a zero, and what is not a
            // number, or is without end, stays so.
            return sum + term;
        }
        match stride(sum, term) {
            Some(stride) => {
                let steps = stride.most.min(times);
                sum = stride.after(sum, steps);
                times -= steps;
            }
            None => {
                let next = sum + term;
                // An addition that leaves the sum as it was leaves it so every
                // time: at a power of two, a term too small to move the sum
                // down has no row of additions, and there is no need of one.
                if next.to_bits() == sum.to_bits() {
                    break;
                }
                sum = next;
                times -= 1;
            }
        }
    }
    sum
}

/// The bit of a double that every normal number has and does not store.
const HIDDEN_BIT: u64 = 1 << 52;

/// How a sum moves when one term is added to it again and again.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Stride {
    /// By how many of its last places the sum moves with one addition.
    by: u64,
    /// Whether it moves away from zero.
    away: bool,
    /// For how many additions this holds. At least one.
    most: u64,
}

impl Stride {
    /// `sum` after `steps` additions, which are no more than `most`.
    fn after(self, sum: f64, steps: u64) -> f64 {
        let bits = sum.to_bits();
        let moved = steps * self.by;
        // The fraction alone changes: the sum stays between the same two
        // powers of two.
        f64::from_bits(if self.away {
            bits + moved
        } else {
            bits - moved
        })
    }
}

/// Sign, exponent as it is stored, and the 53 binary digits of a normal
/// double. `None` for zero, for the numbers smaller than the normal ones,
/// and for what is no finite number.
fn digits(number: f64) -> Option<(bool, u64, u64)> {
    let bits = number.to_bits();
    let exponent = (bits >> 52) & 0x7ff;
    (exponent != 0 && exponent != 0x7ff).then_some((
        bits >> 63 == 1,
        exponent,
        bits & (HIDDEN_BIT - 1) | HIDDEN_BIT,
    ))
}

/// How `sum` moves when `term` is added to it, if the next addition is one
/// of a row of additions that all move it alike.
///
/// Counted in the last place of `sum`, the term is a whole number and a
/// fraction. Rounding to the nearest, the sum moves by the whole number, or
/// by one more if the fraction is above a half. At exactly a half the result
/// is the even one of the two, which is the same one every time once the sum
/// is even; from an odd sum there is no row yet. All of this holds while the
/// exact result stays between the two powers of two that the sum lies
/// between, where its last place is worth the same.
fn stride(sum: f64, term: f64) -> Option<Stride> {
    let (sum_negative, sum_exponent, sum_digits) = digits(sum)?;
    let (term_negative, term_exponent, term_digits) = digits(term)?;
    // A term with a higher exponent takes the sum to where the term is.
    let shift = sum_exponent.checked_sub(term_exponent)?;
    let (whole, half, rest) = match shift {
        0 => (term_digits, false, false),
        1..=63 => (
            term_digits >> shift,
            term_digits >> (shift - 1) & 1 == 1,
            term_digits & ((1 << (shift - 1)) - 1) != 0,
        ),
        // Less than half of the last place.
        _ => (0, false, true),
    };
    let by = match (half, rest) {
        (false, _) => whole,
        (true, true) => whole + 1,
        (true, false) if sum_digits % 2 == 1 => return None,
        (true, false) => whole + whole % 2,
    };
    let away = sum_negative == term_negative;
    // The room up to the next power of two, or down to the last one. Half a
    // place is kept free at either end: the exact result may lie that far
    // from the rounded one, and below a power of two the places are finer.
    let room = if away {
        2 * HIDDEN_BIT - 1 - sum_digits
    } else {
        sum_digits.checked_sub(HIDDEN_BIT + 1)?
    };
    let most = room.checked_div(by).unwrap_or(u64::MAX);
    (most > 0).then_some(Stride { by, away, most })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A small generator of numbers, the same on every run.
    struct Numbers(u64);

    impl Numbers {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }

        /// A double with this exponent: any digits, or few, so that sums
        /// come to lie exactly between two numbers.
        fn double(&mut self, exponent: i64) -> f64 {
            let digits = match self.below(4) {
                0 => 0,
                1 => self.below(8) << 49,
                2 => (self.below(1 << 20) << 32) | (1 << 31),
                _ => self.next() & (HIDDEN_BIT - 1),
            };
            let sign = self.below(2) << 63;
            f64::from_bits(sign | ((1023 + exponent) as u64) << 52 | digits)
        }
    }

    fn one_by_one(mut sum: f64, term: f64, times: u64) -> f64 {
        for _ in 0..times {
            sum += term;
        }
        sum
    }

    #[test]
    fn many_additions_at_once_are_the_additions_one_by_one() {
        let mut numbers = Numbers(0x1234_5678_9abc_def1);
        let mut strides = 0u64;
        for round in 0..200_000 {
            let exponent = numbers.below(40) as i64 - 20;
            let sum = match numbers.below(12) {
                0 => 0.0,
                1 => -0.0,
                _ => numbers.double(exponent),
            };
            // A term from far smaller than the last place of the sum, more
            // than 64 places below it, to far larger than the sum.
            let term = match numbers.below(40) {
                0 => 0.0,
                1 => -0.0,
                _ => {
                    let apart = numbers.below(144) as i64 - 82;
                    numbers.double(exponent + apart)
                }
            };
            let times = match numbers.below(4) {
                0 => numbers.below(4),
                1 => numbers.below(40),
                _ => numbers.below(3000),
            };
            strides += u64::from(stride(sum, term).is_some());
            let (at_once, single) = (
                add_repeatedly(sum, term, times),
                one_by_one(sum, term, times),
            );
            assert_eq!(
                at_once.to_bits(),
                single.to_bits(),
                "round {round}: {sum:e} ({:#x}) + {times} times {term:e} ({:#x}): {at_once:e} and {single:e}",
                sum.to_bits(),
                term.to_bits()
            );
        }
        // A third of the cases start with a row; the others get to one.
        assert!(strides > 50_000, "{strides} rows of additions");
    }

    #[test]
    fn additions_of_lengths_at_once_are_the_additions_one_by_one() {
        // As the statistics add: lengths and their squares, a few million
        // times, and their distances from a mean, of either sign.
        let mut numbers = Numbers(0x0f1e_2d3c_4b5a_6978);
        for _ in 0..40 {
            let mean = 20.0 + numbers.below(1 << 30) as f64 / f64::from(1 << 24);
            let mut sums = [0.0f64; 3];
            let mut singles = [0.0f64; 3];
            for _ in 0..6 {
                let length = 15.0 + numbers.below(120) as f64;
                let times = numbers.below(700_000);
                let terms = [length, length - mean, (length - mean) * (length - mean)];
                for ((sum, single), term) in sums.iter_mut().zip(&mut singles).zip(terms) {
                    *sum = add_repeatedly(*sum, term, times);
                    *single = one_by_one(*single, term, times);
                }
            }
            assert_eq!(sums.map(f64::to_bits), singles.map(f64::to_bits), "{mean}");
        }
    }

    #[test]
    fn additions_without_number_take_no_time() {
        // More additions than could be gone through.
        let many = u64::MAX;
        // A whole number can be counted up to 2^53; from there on adding 1
        // changes nothing.
        assert_eq!(add_repeatedly(0.0, 1.0, 1 << 40), (1u64 << 40) as f64);
        assert_eq!(add_repeatedly(0.0, 1.0, many), (1u64 << 53) as f64);
        assert_eq!(add_repeatedly(-3.0, -1.0, many), -((1u64 << 53) as f64));
        // 0.1 is not a binary fraction: every addition is rounded, and the
        // sum is the one of the loop.
        assert_eq!(
            add_repeatedly(0.0, 0.1, 10_000_000).to_bits(),
            one_by_one(0.0, 0.1, 10_000_000).to_bits()
        );
        assert_ne!(add_repeatedly(0.0, 0.1, 10_000_000), 1_000_000.0);
        // Down to zero and on, on the other side of it.
        assert_eq!(add_repeatedly(1e6, -1.0, 2_000_000), -1e6);
        // What does not move, and what is no number.
        assert_eq!(add_repeatedly(5.0, 0.0, many), 5.0);
        assert_eq!(add_repeatedly(1.0, 1e-30, many), 1.0);
        assert_eq!(add_repeatedly(-1.0, 1e-30, many), -1.0);
        assert_eq!(add_repeatedly(64.0, -1e-15, many), 64.0);
        // At a power of two, a term that moves the sum down by less than a
        // place above it and by more than half a place below it.
        let below = -0.75 * f64::EPSILON;
        assert_eq!(
            add_repeatedly(1.0, below, 1_000_000).to_bits(),
            one_by_one(1.0, below, 1_000_000).to_bits()
        );
        assert!(add_repeatedly(1.0, below, 1_000_000) < 1.0);
        assert_eq!(add_repeatedly(-0.0, 0.0, many).to_bits(), 0.0f64.to_bits());
        assert_eq!(
            add_repeatedly(-0.0, -0.0, many).to_bits(),
            (-0.0f64).to_bits()
        );
        assert_eq!(add_repeatedly(1.0, f64::INFINITY, many), f64::INFINITY);
        assert!(add_repeatedly(f64::INFINITY, f64::NEG_INFINITY, many).is_nan());
        assert!(add_repeatedly(1.0, f64::NAN, many).is_nan());
        assert!(add_repeatedly(f64::NAN, 1.0, many).is_nan());
        assert_eq!(add_repeatedly(7.5, 3.0, 0), 7.5);
    }

    fn histogram(values: &[u32]) -> Histogram {
        values.iter().copied().collect()
    }

    /// The statistics from the values themselves, in floating point.
    fn plain(values: &[u32]) -> (f64, f64, f64) {
        let n = values.len() as f64;
        let mean = values.iter().map(|&v| f64::from(v)).sum::<f64>() / n;
        let squares: f64 = values
            .iter()
            .map(|&v| (f64::from(v) - mean) * (f64::from(v) - mean))
            .sum();
        let mut sorted = values.to_vec();
        sorted.sort_unstable();
        let middle = sorted.len() / 2;
        let median = if sorted.len() % 2 == 1 {
            f64::from(sorted[middle])
        } else {
            f64::from(sorted[middle - 1] + sorted[middle]) / 2.0
        };
        (
            mean,
            median,
            if values.len() > 1 {
                (squares / (n - 1.0)).sqrt()
            } else {
                0.0
            },
        )
    }

    #[test]
    fn no_reads_no_summary() {
        assert_eq!(Summary::of([&Histogram::new()]), None);
        assert_eq!(Summary::of(std::iter::empty()), None);
    }

    #[test]
    fn small_sets_by_hand() {
        // 1, 2, 3, 4: mean 2.5, median 2.5, variance 5/3.
        let summary = Summary::of([&histogram(&[4, 1, 3, 2])]).unwrap();
        assert_eq!((summary.reads, summary.mean, summary.median), (4, 2.5, 2.5));
        assert_eq!(summary.std_dev, (5.0f64 / 3.0).sqrt());
        // One read.
        let summary = Summary::of([&histogram(&[45])]).unwrap();
        assert_eq!(
            summary,
            Summary {
                reads: 1,
                mean: 45.0,
                median: 45.0,
                std_dev: 0.0
            }
        );
        // An odd number: the middle one.
        let summary = Summary::of([&histogram(&[30, 30, 31, 90, 90])]).unwrap();
        assert_eq!(summary.median, 31.0);
        // Two strands count as one set.
        let summary = Summary::of([&histogram(&[1, 2]), &histogram(&[3, 4])]).unwrap();
        assert_eq!((summary.reads, summary.mean, summary.median), (4, 2.5, 2.5));
    }

    #[test]
    fn agrees_with_the_statistics_of_the_values() {
        let mut state = 12345u32;
        let mut next = move |below: u32| {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (state >> 8) % below
        };
        for size in [1usize, 2, 3, 10, 101, 1000, 5000] {
            let values: Vec<u32> = (0..size).map(|_| 20 + next(150) + next(4) * 5000).collect();
            let summary = Summary::of([&histogram(&values)]).unwrap();
            let (mean, median, std_dev) = plain(&values);
            assert_eq!(summary.reads, size as u64);
            assert!(
                (summary.mean - mean).abs() <= mean * 1e-12,
                "{size}: {} {mean}",
                summary.mean
            );
            assert_eq!(summary.median, median, "{size}");
            assert!(
                (summary.std_dev - std_dev).abs() <= std_dev * 1e-10,
                "{size}: {} {std_dev}",
                summary.std_dev
            );
        }
    }

    #[test]
    fn sums_beyond_128_bits_fall_back_to_floating_point() {
        let mut huge = Histogram::new();
        huge.add_n(1_000_000_000, 1 << 62);
        huge.add_n(3_000_000_000, 1 << 62);
        let summary = Summary::of([&huge]).unwrap();
        assert_eq!(summary.mean, 2e9);
        assert_eq!(summary.median, 2e9);
        // Half the values lie 10^9 below the mean and half 10^9 above it.
        assert!((summary.std_dev - 1e9).abs() < 1.0, "{}", summary.std_dev);
    }

    #[test]
    fn first_appearance_is_kept_per_strand() {
        let mut seen = FirstSeen::new();
        for (strand, length) in [
            (Strand::Forward, 50),
            (Strand::Reverse, 34),
            (Strand::Forward, 34),
            (Strand::Forward, 50),
            (Strand::Reverse, 5000),
            (Strand::Reverse, 34),
        ] {
            seen.add(strand, length);
        }
        assert_eq!(seen.lengths(Strand::Forward), [50, 34]);
        assert_eq!(seen.lengths(Strand::Reverse), [34, 5000]);

        let mut later = FirstSeen::new();
        later.add(Strand::Forward, 34);
        later.add(Strand::Forward, 20);
        seen.append(&later);
        assert_eq!(seen.lengths(Strand::Forward), [50, 34, 20]);
    }

    #[test]
    fn the_java_variant_counts_each_length_once_more() {
        // One read of 30 and one of 31 become 30, 30, 31, 31.
        let lengths = [histogram(&[30, 31]), Histogram::new()];
        let mut seen = FirstSeen::new();
        seen.add(Strand::Forward, 30);
        seen.add(Strand::Forward, 31);
        let java = dp11_summary(&lengths, &seen);
        let (mean, median, std_dev) = plain(&[30, 30, 31, 31]);
        assert_eq!((java.mean, java.median), (mean, median));
        assert!((java.std_dev - std_dev).abs() < 1e-15);
        assert!(java.order_is_known);
    }

    #[test]
    fn lengths_missing_from_the_order_are_still_counted() {
        let lengths = [histogram(&[30, 31, 40]), histogram(&[25])];
        let with = {
            let mut seen = FirstSeen::new();
            for length in [30, 31, 40] {
                seen.add(Strand::Forward, length);
            }
            seen.add(Strand::Reverse, 25);
            dp11_summary(&lengths, &seen)
        };
        assert_eq!(dp11_summary(&lengths, &FirstSeen::new()), with);
    }
}
