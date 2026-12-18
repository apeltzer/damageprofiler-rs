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

/// How often each value occurred.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Histogram {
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

    /// Counts `n` occurrences of `value`.
    pub fn add_n(&mut self, value: u32, n: u64) {
        if n == 0 {
            return;
        }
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
        if value < DENSE {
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
        dense.chain(sparse).filter(|&(_, count)| count > 0)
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
        match self.sparse.last_key_value() {
            Some((&value, _)) => Some(value),
            None => self.dense.len().checked_sub(1).map(|value| value as u32),
        }
    }

    /// Whether nothing was counted.
    pub fn is_empty(&self) -> bool {
        self.dense.is_empty() && self.sparse.is_empty()
    }

    /// Adds the counts of `other`.
    pub fn merge(&mut self, other: &Self) {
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
        assert_eq!(histogram.dense.len(), DENSE as usize);
        assert_eq!(histogram.sparse.len(), 2);
        assert_eq!(
            histogram.iter().collect::<Vec<_>>(),
            [(DENSE - 1, 1), (DENSE, 1), (u32::MAX, 3)]
        );
        assert_eq!(
            (histogram.min(), histogram.max()),
            (Some(DENSE - 1), Some(u32::MAX))
        );
        assert_eq!(
            histogram.sum(),
            u128::from(DENSE - 1) + u128::from(DENSE) + 3 * u128::from(u32::MAX)
        );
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
