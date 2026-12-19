//! Histograms of small non-negative integers.
//!
//! Read lengths, edit distances and the like are kept as counts per value, never
//! as a list of values, so memory does not grow with the number of reads and
//! statistics can be computed from the histogram exactly.

use std::collections::BTreeMap;

/// Values below this are counted in an array, larger ones in a map. Read
/// lengths of short-read data stay far below it; a rare very long read then
/// costs one map entry instead of an array up to its length.
const DENSE: u32 = 1 << 12;

/// Up to this many distinct values are kept as a list of the values. One of
/// very many groups of reads has a handful of lengths, and an array up to the
/// longest of them would be most of what the group takes.
const FEW: usize = 8;

/// How often each value occurred.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Histogram {
    /// The values with their counts in ascending order, while there are at
    /// most [`FEW`] of them. Empty once there are more: which of the forms a
    /// histogram has follows from what it holds, so two that hold the same
    /// are equal field by field.
    few: Vec<(u32, u64)>,
    /// Counts of the values below [`DENSE`], without trailing zeros.
    dense: Vec<u64>,
    /// Counts of the other values; no entry is zero.
    sparse: BTreeMap<u32, u64>,
}

impl Histogram {
    /// An empty histogram.
    pub fn new() -> Self {
        Self::default()
    }

    /// Counts one occurrence of `value`.
    #[inline]
    pub fn add(&mut self, value: u32) {
        self.add_n(value, 1);
    }

    /// Whether the values are in the list of a few.
    #[inline]
    fn is_few(&self) -> bool {
        self.dense.is_empty() && self.sparse.is_empty()
    }

    /// Counts `n` occurrences of `value`.
    #[inline]
    pub fn add_n(&mut self, value: u32, n: u64) {
        if n == 0 {
            return;
        }
        if self.is_few() {
            match self.few.binary_search_by_key(&value, |&(known, _)| known) {
                Ok(at) => {
                    self.few[at].1 += n;
                    return;
                }
                Err(at) if self.few.len() < FEW => {
                    self.few.insert(at, (value, n));
                    return;
                }
                Err(_) => self.spread(),
            }
        }
        self.add_to_many(value, n);
    }

    /// Moves the few values to where many are kept.
    #[cold]
    fn spread(&mut self) {
        for (value, n) in std::mem::take(&mut self.few) {
            self.add_to_many(value, n);
        }
    }

    #[inline]
    fn add_to_many(&mut self, value: u32, n: u64) {
        if value < DENSE {
            let index = value as usize;
            if index >= self.dense.len() {
                self.dense.resize(index + 1, 0);
            }
            self.dense[index] += n;
        } else {
            *self.sparse.entry(value).or_default() += n;
        }
    }

    /// How often `value` occurred.
    pub fn count(&self, value: u32) -> u64 {
        if self.is_few() {
            self.few
                .iter()
                .find(|&&(known, _)| known == value)
                .map_or(0, |&(_, count)| count)
        } else if value < DENSE {
            self.dense.get(value as usize).copied().unwrap_or(0)
        } else {
            self.sparse.get(&value).copied().unwrap_or(0)
        }
    }

    /// The values that occurred with their counts, in ascending order.
    pub fn iter(&self) -> impl Iterator<Item = (u32, u64)> + '_ {
        let dense = self
            .dense
            .iter()
            .enumerate()
            .map(|(value, &count)| (value as u32, count));
        let sparse = self.sparse.iter().map(|(&value, &count)| (value, count));
        // Either the few or the others; never both.
        self.few
            .iter()
            .copied()
            .chain(dense)
            .chain(sparse)
            .filter(|&(_, count)| count > 0)
    }

    /// Number of occurrences counted.
    pub fn total(&self) -> u64 {
        self.iter().map(|(_, count)| count).sum()
    }

    /// Sum of all values counted.
    pub fn sum(&self) -> u128 {
        self.iter()
            .map(|(value, count)| u128::from(value) * u128::from(count))
            .sum()
    }

    /// The smallest value that occurred.
    pub fn min(&self) -> Option<u32> {
        self.iter().next().map(|(value, _)| value)
    }

    /// The largest value that occurred.
    pub fn max(&self) -> Option<u32> {
        if let Some(&(value, _)) = self.few.last() {
            return Some(value);
        }
        match self.sparse.last_key_value() {
            Some((&value, _)) => Some(value),
            None => self.dense.len().checked_sub(1).map(|value| value as u32),
        }
    }

    /// Whether nothing was counted.
    pub fn is_empty(&self) -> bool {
        self.few.is_empty() && self.is_few()
    }

    /// Roughly the bytes the counts take.
    pub fn bytes(&self) -> usize {
        // A map entry with its share of a node of the tree.
        const PER_ENTRY: usize = 32;
        self.few.capacity() * size_of::<(u32, u64)>()
            + self.dense.capacity() * size_of::<u64>()
            + self.sparse.len() * PER_ENTRY
    }

    /// Adds the counts of `other`.
    pub fn merge(&mut self, other: &Self) {
        if other.is_few() {
            for &(value, count) in &other.few {
                self.add_n(value, count);
            }
            return;
        }
        // `other` holds more than a few values, and so does the sum.
        self.spread();
        if other.dense.len() > self.dense.len() {
            self.dense.resize(other.dense.len(), 0);
        }
        for (mine, theirs) in self.dense.iter_mut().zip(&other.dense) {
            *mine += theirs;
        }
        for (&value, &count) in &other.sparse {
            *self.sparse.entry(value).or_default() += count;
        }
    }
}

impl FromIterator<u32> for Histogram {
    fn from_iter<I: IntoIterator<Item = u32>>(values: I) -> Self {
        let mut histogram = Self::new();
        for value in values {
            histogram.add(value);
        }
        histogram
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_counted_and_listed_in_order() {
        let histogram: Histogram = [30, 5, 30, 0, 5, 30].into_iter().collect();
        assert_eq!(
            histogram.iter().collect::<Vec<_>>(),
            [(0, 1), (5, 2), (30, 3)]
        );
        assert_eq!(histogram.count(30), 3);
        assert_eq!(histogram.count(6), 0);
        assert_eq!(histogram.count(31), 0);
        assert_eq!(histogram.total(), 6);
        assert_eq!(histogram.sum(), 100);
        assert_eq!((histogram.min(), histogram.max()), (Some(0), Some(30)));
        assert!(!histogram.is_empty());
    }

    #[test]
    fn an_empty_histogram_has_nothing() {
        let histogram = Histogram::new();
        assert!(histogram.is_empty());
        assert_eq!(histogram.iter().count(), 0);
        assert_eq!((histogram.total(), histogram.sum()), (0, 0));
        assert_eq!((histogram.min(), histogram.max()), (None, None));
        let mut unchanged = Histogram::new();
        unchanged.add_n(7, 0);
        assert_eq!(unchanged, histogram);
    }

    #[test]
    fn large_values_cost_one_entry_each() {
        let mut histogram = Histogram::new();
        histogram.add(u32::MAX);
        histogram.add(DENSE);
        histogram.add(DENSE - 1);
        histogram.add_n(u32::MAX, 2);
        // A few values take a few entries wherever they are.
        assert_eq!(histogram.few.len(), 3);
        assert!(histogram.bytes() <= 4 * 16);
        assert_eq!(
            histogram.iter().collect::<Vec<_>>(),
            [(DENSE - 1, 1), (DENSE, 1), (u32::MAX, 3)]
        );
        assert_eq!(
            (histogram.min(), histogram.max()),
            (Some(DENSE - 1), Some(u32::MAX))
        );
        let sum = u128::from(DENSE - 1) + u128::from(DENSE) + 3 * u128::from(u32::MAX);
        assert_eq!(histogram.sum(), sum);

        // More than a few: an array for the small ones, entries for the rest.
        for value in 1..=FEW as u32 {
            histogram.add(DENSE + value);
        }
        assert!(histogram.few.is_empty());
        assert_eq!(histogram.dense.len(), DENSE as usize);
        assert_eq!(histogram.sparse.len(), 2 + FEW);
        assert_eq!(histogram.count(DENSE + 1), 1);
        assert_eq!(histogram.count(u32::MAX), 3);
        assert_eq!(
            (histogram.min(), histogram.max()),
            (Some(DENSE - 1), Some(u32::MAX))
        );
        let more: u128 = (1..=FEW as u128)
            .map(|value| u128::from(DENSE) + value)
            .sum();
        assert_eq!(histogram.sum(), sum + more);
    }

    /// Values as they come from a fixed sequence of numbers.
    fn values(seed: u64, n: usize, distinct: u32) -> Vec<u32> {
        let mut state = seed;
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let value = (state % u64::from(distinct)) as u32;
                // Small ones, and some beyond the array.
                if value % 5 == 4 {
                    DENSE + value
                } else {
                    value * 3
                }
            })
            .collect()
    }

    #[test]
    fn a_few_values_and_many_are_counted_alike() {
        for distinct in [1, 2, FEW as u32 - 1, FEW as u32, FEW as u32 + 1, 40] {
            let values = values(0x2545_F491_4F6C_DD1D, 500, distinct);
            let histogram: Histogram = values.iter().copied().collect();
            let mut expected: BTreeMap<u32, u64> = BTreeMap::new();
            for &value in &values {
                *expected.entry(value).or_default() += 1;
            }
            let what = format!("{} distinct values", expected.len());
            assert_eq!(histogram.is_few(), expected.len() <= FEW, "{what}");
            assert_eq!(
                histogram.iter().collect::<Vec<_>>(),
                expected.iter().map(|(&v, &n)| (v, n)).collect::<Vec<_>>(),
                "{what}"
            );
            for value in 0..200 {
                let count = expected.get(&value).copied().unwrap_or(0);
                assert_eq!(histogram.count(value), count, "{what}: {value}");
            }
            assert_eq!(histogram.total(), 500, "{what}");
            assert_eq!(histogram.min(), expected.keys().next().copied(), "{what}");
            assert_eq!(histogram.max(), expected.keys().last().copied(), "{what}");

            // In parts, added up in any way, it is the same histogram, field
            // by field.
            for cut in [0, 1, 3, 250, 499, 500] {
                let (head, tail) = values.split_at(cut);
                let (head, tail): (Histogram, Histogram) = (
                    head.iter().copied().collect(),
                    tail.iter().copied().collect(),
                );
                let mut one_way = head.clone();
                one_way.merge(&tail);
                let mut other_way = tail.clone();
                other_way.merge(&head);
                assert_eq!(one_way, histogram, "{what}, cut at {cut}");
                assert_eq!(other_way, histogram, "{what}, cut at {cut}");
            }
        }
    }

    #[test]
    fn counts_above_32_bits_are_kept() {
        let mut histogram = Histogram::new();
        histogram.add_n(100, 1 << 40);
        histogram.add_n(100, 1 << 40);
        assert_eq!(histogram.count(100), 1 << 41);
        assert_eq!(histogram.sum(), 100u128 << 41);
    }

    #[test]
    fn merging_adds_and_does_not_depend_on_order() {
        let first: Histogram = [1, 2, 2, 9000].into_iter().collect();
        let second: Histogram = [2, 50, 9000, 70000].into_iter().collect();
        let mut one_way = first.clone();
        one_way.merge(&second);
        let mut other_way = second.clone();
        other_way.merge(&first);
        assert_eq!(one_way, other_way);
        let together: Histogram = [1, 2, 2, 9000, 2, 50, 9000, 70000].into_iter().collect();
        assert_eq!(one_way, together);

        let mut with_empty = first.clone();
        with_empty.merge(&Histogram::new());
        assert_eq!(with_empty, first);
    }
}
