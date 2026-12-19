//! The order in which a `java.util.HashMap` hands out its keys.
//!
//! DamageProfiler 1.1 keeps read lengths and edit distances in hash maps and
//! writes or sums them in the maps' iteration order. That order shows in its
//! output: in the rows of `editDistance.txt`, in the keys of `dmgprof.json`, and
//! in the last digits of the summary statistics, because floating-point sums
//! depend on the order of their terms. The legacy output therefore needs the
//! same order.
//!
//! The order follows from how the map is laid out, which its documentation and
//! behaviour show:
//!
//! * The table has a power-of-two number of slots, 16 at first unless a
//!   capacity was asked for. A key goes to
//!   the slot given by the low bits of `h ^ (h >>> 16)`, `h` being its
//!   `hashCode()`.
//! * Keys that share a slot are kept in the order in which they were inserted.
//! * The table doubles when it holds more keys than three quarters of its
//!   slots. Keys of one slot are split between two slots and keep their order.
//! * A ninth key in one slot doubles a table of fewer than 64 slots at once.
//!   In a larger table the slot becomes a tree, and from then on the order
//!   within it follows the tree's bookkeeping. That is not reproduced here;
//!   [`JavaHashMap::order_is_known`] reports it.
//! * Iteration goes through the slots from first to last.
//!
//! `tests/length_statistics_against_java.rs` compares the order with what the
//! Java runtime of the DamageProfiler container gives for about a thousand sets
//! of keys.

use std::collections::BTreeMap;

/// Slots of a new table.
const INITIAL_SLOTS: usize = 16;
/// The most slots a table gets.
const MOST_SLOTS: usize = 1 << 30;
/// Keys in one slot before a ninth one changes the table.
const SLOT_LIMIT: usize = 8;
/// A table smaller than this is doubled when a slot is full; a larger one turns
/// the slot into a tree.
const TREE_SLOTS: usize = 64;

/// `Integer.hashCode()`: the value itself.
pub fn integer_hash_code(value: i32) -> i32 {
    value
}

/// `Double.hashCode()`: the two halves of the bit pattern, combined by exclusive or.
pub fn double_hash_code(value: f64) -> i32 {
    // Java takes the bits of one canonical NaN for every NaN.
    let bits = if value.is_nan() {
        0x7ff8_0000_0000_0000
    } else {
        value.to_bits()
    };
    (bits ^ (bits >> 32)) as u32 as i32
}

/// `String.hashCode()`: `s[0]·31^(n-1) + … + s[n-1]` over the UTF-16 code units.
pub fn string_hash_code(value: &str) -> i32 {
    value.encode_utf16().fold(0i32, |hash, unit| {
        hash.wrapping_mul(31).wrapping_add(i32::from(unit))
    })
}

/// The keys of a `java.util.HashMap`, laid out as Java lays them out.
///
/// Only the keys are kept: values do not influence the order.
#[derive(Clone, Debug)]
pub struct JavaHashMap<K> {
    /// The slots that hold keys, by their index in the table, each with its
    /// keys and their spread hashes in insertion order. Empty slots are not
    /// stored: a table can have a thousand million of them.
    slots: BTreeMap<usize, Vec<(u32, K)>>,
    /// Slots of the table, a power of two.
    capacity: usize,
    len: usize,
    tree: bool,
}

impl<K> Default for JavaHashMap<K> {
    fn default() -> Self {
        Self {
            slots: BTreeMap::new(),
            capacity: INITIAL_SLOTS,
            len: 0,
            tree: false,
        }
    }
}

impl<K: PartialEq> JavaHashMap<K> {
    /// An empty map, as `new HashMap<>()` makes it.
    pub fn new() -> Self {
        Self::default()
    }

    /// An empty map, as `new HashMap<>(initial_capacity)` makes it: the table
    /// starts with the next power of two of slots.
    ///
    /// A table has at most 2^30 slots, whatever is asked for.
    pub fn with_capacity(initial_capacity: usize) -> Self {
        Self {
            capacity: initial_capacity.clamp(1, MOST_SLOTS).next_power_of_two(),
            ..Self::default()
        }
    }

    /// An empty set, as `new HashSet<>(collection)` makes it before it adds
    /// the `size` elements of the collection: with room for all of them, also
    /// when many are equal.
    ///
    /// Java computes the room as `(int) (size / .75f) + 1` in single precision
    /// and takes 16 if that is less. From three quarters of 2^31 elements on,
    /// about 1,610 million, the sum passes the largest `int` and becomes
    /// negative, and the set starts with 16 slots like an empty one. A Java collection has at most 2,147,483,647
    /// elements; a larger `size` is treated as that number.
    ///
    /// `tests/golden/java11/edit-distance-order-large` holds what the Java
    /// runtime does for sizes up to that limit.
    pub fn for_set_of(size: u64) -> Self {
        let size = i32::try_from(size).unwrap_or(i32::MAX);
        // `as i32` stops at the largest value, as Java's cast does.
        let room = ((size as f32 / 0.75f32) as i32).wrapping_add(1);
        Self::with_capacity(
            usize::try_from(room).map_or(INITIAL_SLOTS, |room| room.max(INITIAL_SLOTS)),
        )
    }

    /// Number of keys.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the map has no keys.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Inserts a key with its Java `hashCode()`. Returns `false`, and changes
    /// nothing, if the key is already there: putting a new value under an
    /// existing key does not move it.
    pub fn insert(&mut self, hash_code: i32, key: K) -> bool {
        let hash_code = hash_code as u32;
        let hash = hash_code ^ (hash_code >> 16);
        let index = hash as usize & (self.capacity - 1);
        let slot = self.slots.entry(index).or_default();
        if slot.iter().any(|(_, present)| *present == key) {
            return false;
        }
        let full = slot.len() >= SLOT_LIMIT;
        slot.push((hash, key));
        if full {
            if self.capacity < TREE_SLOTS {
                self.double();
            } else {
                self.tree = true;
            }
        }
        self.len += 1;
        if self.len as u64 > self.capacity as u64 * 3 / 4 {
            self.double();
        }
        true
    }

    /// Doubles the table. The keys of slot `i` go to slot `i` or to slot
    /// `i + old size`, by the next bit of their hash, in unchanged order.
    fn double(&mut self) {
        let old = self.capacity;
        if old >= MOST_SLOTS {
            return;
        }
        self.capacity = old * 2;
        for (index, keys) in std::mem::take(&mut self.slots) {
            let (stay, go): (Vec<_>, Vec<_>) = keys
                .into_iter()
                .partition(|(hash, _)| *hash as usize & old == 0);
            if !stay.is_empty() {
                self.slots.insert(index, stay);
            }
            if !go.is_empty() {
                self.slots.insert(index + old, go);
            }
        }
    }

    /// The keys in the order of `keySet()`, `values()` and `entrySet()`.
    pub fn keys(&self) -> impl Iterator<Item = &K> + '_ {
        self.slots.values().flatten().map(|(_, key)| key)
    }

    /// Whether [`keys`](Self::keys) is certain to be Java's order. It is not
    /// once nine keys have shared a slot of a table with 64 or more slots; the
    /// keys are then given in the order they would have without the tree.
    pub fn order_is_known(&self) -> bool {
        !self.tree
    }
}

impl<K: PartialEq> Extend<(i32, K)> for JavaHashMap<K> {
    fn extend<I: IntoIterator<Item = (i32, K)>>(&mut self, keys: I) {
        for (hash_code, key) in keys {
            self.insert(hash_code, key);
        }
    }
}

/// The iteration order of a `HashMap<Integer, _>` whose keys were inserted in
/// the given order, and whether that order is certain.
pub fn integer_key_order(inserted: impl IntoIterator<Item = u32>) -> (Vec<u32>, bool) {
    let mut map = JavaHashMap::new();
    map.extend(
        inserted
            .into_iter()
            .map(|key| (integer_hash_code(key as i32), key)),
    );
    (map.keys().copied().collect(), map.order_is_known())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_existing_key_stays_where_it_is() {
        let mut map = JavaHashMap::new();
        assert!(map.is_empty());
        assert!(map.insert(integer_hash_code(50), 50));
        assert!(map.insert(integer_hash_code(34), 34));
        assert!(!map.insert(integer_hash_code(50), 50));
        assert_eq!(map.len(), 2);
        assert!(map.order_is_known());
    }

    #[test]
    fn every_key_is_handed_out_once() {
        let inserted: Vec<u32> = (0..5000u32)
            .map(|i| i.wrapping_mul(2_654_435_761) >> 12)
            .collect();
        let (order, _) = integer_key_order(inserted.iter().copied());
        let mut expected = inserted.clone();
        expected.sort_unstable();
        expected.dedup();
        let mut sorted = order.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, expected);
    }

    #[test]
    fn the_table_grows_with_the_number_of_keys() {
        let mut map = JavaHashMap::new();
        for key in 0..12 {
            map.insert(key, key);
        }
        assert_eq!(map.capacity, 16);
        map.insert(12, 12);
        assert_eq!(map.capacity, 32);
        for key in 13..=24 {
            map.insert(key, key);
        }
        assert_eq!(map.capacity, 64);
        // Only the slots with keys are kept.
        assert_eq!(map.slots.len(), 25);
    }

    #[test]
    fn a_table_for_very_many_elements_costs_nothing_until_keys_arrive() {
        // Room for every read of a file with 2,000 million reads: 2^30 slots
        // in Java, a few entries here.
        for size in [3_000_000u64, 1_200_000_000, 2_000_000_000, u64::MAX] {
            let mut set = JavaHashMap::for_set_of(size);
            assert!(set.capacity.is_power_of_two() && set.capacity <= MOST_SLOTS);
            set.extend((0..40).map(|key| (integer_hash_code(key), key)));
            assert_eq!(set.len(), 40);
            assert!(set.slots.len() <= 40);
            assert_eq!(set.keys().count(), 40);
        }
        // A table never has more slots than Java's largest, and stops growing there.
        let mut largest = JavaHashMap::<u32>::with_capacity(usize::MAX);
        assert_eq!(largest.capacity, MOST_SLOTS);
        largest.double();
        assert_eq!(largest.capacity, MOST_SLOTS);
    }
}
