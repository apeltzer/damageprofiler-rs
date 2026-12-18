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
//! * The table has a power-of-two number of slots, 16 at first. A key goes to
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

/// Slots of a new table.
const INITIAL_SLOTS: usize = 16;
/// Keys in one slot before a ninth one changes the table.
const SLOT_LIMIT: usize = 8;
/// A table smaller than this is doubled when a slot is full; a larger one turns
/// the slot into a tree.
const TREE_SLOTS: usize = 64;

/// `Integer.hashCode()`: the value itself.
pub fn integer_hash_code(value: i32) -> i32 {
    value
}

/// The keys of a `java.util.HashMap`, laid out as Java lays them out.
///
/// Only the keys are kept: values do not influence the order.
#[derive(Clone, Debug)]
pub struct JavaHashMap<K> {
    /// The slots, each with its keys and their spread hashes in insertion order.
    /// Empty until the first key arrives.
    slots: Vec<Vec<(u32, K)>>,
    len: usize,
    tree: bool,
}

impl<K> Default for JavaHashMap<K> {
    fn default() -> Self {
        Self {
            slots: Vec::new(),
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
        if self.slots.is_empty() {
            self.slots.resize_with(INITIAL_SLOTS, Vec::new);
        }
        let index = hash as usize & (self.slots.len() - 1);
        let slot = &mut self.slots[index];
        if slot.iter().any(|(_, present)| *present == key) {
            return false;
        }
        let full = slot.len() >= SLOT_LIMIT;
        slot.push((hash, key));
        if full {
            if self.slots.len() < TREE_SLOTS {
                self.double();
            } else {
                self.tree = true;
            }
        }
        self.len += 1;
        if self.len > self.slots.len() / 4 * 3 {
            self.double();
        }
        true
    }

    /// Doubles the table. The keys of slot `i` go to slot `i` or to slot
    /// `i + old size`, by the next bit of their hash, in unchanged order.
    fn double(&mut self) {
        let old = self.slots.len();
        self.slots.resize_with(old * 2, Vec::new);
        for index in 0..old {
            let (stay, go): (Vec<_>, Vec<_>) = std::mem::take(&mut self.slots[index])
                .into_iter()
                .partition(|(hash, _)| *hash as usize & old == 0);
            self.slots[index] = stay;
            self.slots[index + old] = go;
        }
    }

    /// The keys in the order of `keySet()`, `values()` and `entrySet()`.
    pub fn keys(&self) -> impl Iterator<Item = &K> + '_ {
        self.slots.iter().flatten().map(|(_, key)| key)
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
        assert_eq!(map.slots.len(), 16);
        map.insert(12, 12);
        assert_eq!(map.slots.len(), 32);
        for key in 13..=24 {
            map.insert(key, key);
        }
        assert_eq!(map.slots.len(), 64);
    }
}
