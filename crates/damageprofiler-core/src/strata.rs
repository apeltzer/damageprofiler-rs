//! Counters for many groups of reads at once.
//!
//! When reads are counted per reference sequence, per library or per name of a
//! list, there is one [`Tally`] per group, and a reference can have a million
//! sequences. Two things keep that affordable.
//!
//! * A [`Stratum`] takes the form that fits the reads that have gone into it.
//!   It starts as a list of the cells in use, which is a few hundred bytes for
//!   a handful of reads. When more than an eighth of the cells are in use, it
//!   becomes a tensor of 16-bit numbers, a quarter of the full size. Only a
//!   group in which a cell is counted more than 65,535 times gets the tensor
//!   of 64-bit numbers that a run without groups counts into.
//! * Every thread counts into a [`Local`] map of its own, as the pipeline
//!   requires ([`crate::pool`]), but a map that outgrows its share of a budget
//!   hands its groups over to the one [`Shared`] store. Memory is therefore
//!   that of every group once, plus the budget, and not that of every group on
//!   every thread.
//!
//! All of it is integer addition, so the sums do not depend on which thread
//! counted a read, on when a map was handed over or on the form a group was
//! in at the time. `docs/decisions/0003-strata.md` has the measurements behind
//! the forms and their limits.

use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::{Mutex, PoisonError};

use crate::counts::{Counts16, SparseCounts};
use crate::histogram::Histogram;
use crate::pool::Threads;
use crate::record::Strand;
use crate::tally::{Accumulator, Tally};

/// What the reads of one group add up to.
pub trait Sum: Send {
    /// Adds what was counted elsewhere for the same group.
    fn absorb(&mut self, other: Self);

    /// Roughly the bytes it takes.
    fn bytes(&self) -> usize;
}

/// The tally of one of many groups of reads, in a form that fits the number
/// of reads that have gone into it.
#[derive(Clone, Debug)]
pub enum Stratum {
    /// A list of the cells in use: a few hundred bytes for a handful of
    /// reads.
    Small(Box<Tally<SparseCounts>>),
    /// A 16-bit number for every cell.
    Mid(Box<Tally<Counts16>>),
    /// A 64-bit number for every cell.
    Full(Box<Tally>),
}

impl Stratum {
    /// An empty stratum with the settings of `tally`. It starts small unless
    /// the window is too large for a list of cells.
    pub fn like(tally: &Tally) -> Self {
        if SparseCounts::fits(tally.counts.window()) {
            Self::Small(Box::new(tally.fresh_small()))
        } else {
            Self::Full(Box::new(tally.fresh()))
        }
    }

    /// Number of reads counted.
    pub fn reads(&self) -> u64 {
        match self {
            Self::Small(tally) => tally.reads,
            Self::Mid(tally) => tally.reads,
            Self::Full(tally) => tally.reads,
        }
    }

    /// Number of reads counted on one strand.
    pub fn reads_on(&self, strand: Strand) -> u64 {
        match self {
            Self::Small(tally) => tally.strands[strand as usize],
            Self::Mid(tally) => tally.strands[strand as usize],
            Self::Full(tally) => tally.strands[strand as usize],
        }
    }

    /// The edit distances of its reads.
    pub fn edit_distances(&self) -> &Histogram {
        match self {
            Self::Small(tally) => &tally.edit_distances,
            Self::Mid(tally) => &tally.edit_distances,
            Self::Full(tally) => &tally.edit_distances,
        }
    }

    /// The divergences of its reads, in tenths of a percent.
    pub fn divergences(&self) -> &Histogram {
        match self {
            Self::Small(tally) => &tally.divergences,
            Self::Mid(tally) => &tally.divergences,
            Self::Full(tally) => &tally.divergences,
        }
    }

    /// To be called after each read that was counted: moves on to the next
    /// form once the counts have outgrown the one they are in.
    #[inline]
    pub fn settle(&mut self) {
        match self {
            Self::Small(tally) if tally.is_crowded() => self.grow(),
            Self::Mid(tally) if tally.is_crowded() => self.grow(),
            _ => {}
        }
    }

    #[cold]
    fn grow(&mut self) {
        *self = match self {
            Self::Small(tally) => match tally.to_mid() {
                Some(mid) => Self::Mid(Box::new(mid)),
                None => Self::Full(Box::new(tally.to_full())),
            },
            Self::Mid(tally) => Self::Full(Box::new(tally.to_full())),
            Self::Full(_) => return,
        };
    }

    /// Adds this stratum to a tally.
    pub fn add_to(&self, full: &mut Tally) {
        match self {
            Self::Small(tally) => tally.add_to(full),
            Self::Mid(tally) => tally.add_to(full),
            Self::Full(tally) => full.merge(tally),
        }
    }

    /// The counters with a 64-bit number for every cell.
    pub fn into_full(self) -> Tally {
        match self {
            Self::Small(tally) => tally.to_full(),
            Self::Mid(tally) => tally.to_full(),
            Self::Full(tally) => *tally,
        }
    }

    /// Becomes a full tally that also holds `other`.
    fn fill_up(&mut self, other: &Self) {
        let mut full = self.clone_into_full();
        other.add_to(&mut full);
        *self = Self::Full(Box::new(full));
    }

    fn clone_into_full(&self) -> Tally {
        match self {
            Self::Small(tally) => tally.to_full(),
            Self::Mid(tally) => tally.to_full(),
            Self::Full(tally) => (**tally).clone(),
        }
    }
}

impl Sum for Stratum {
    fn absorb(&mut self, other: Self) {
        let fits = match (&mut *self, &other) {
            (Self::Full(mine), other) => {
                other.add_to(mine);
                return;
            }
            (_, Self::Full(_)) => false,
            (Self::Small(mine), Self::Small(theirs)) => {
                mine.merge_small(theirs);
                self.settle();
                return;
            }
            (Self::Mid(mine), Self::Mid(theirs)) => mine.merge_mid(theirs),
            (Self::Mid(mine), Self::Small(theirs)) => mine.take_small(theirs),
            (Self::Small(_), Self::Mid(_)) => false,
        };
        if fits {
            return;
        }
        // The larger form takes the smaller one in.
        let mut other = other;
        let taken = match (&*self, &mut other) {
            (mine, Self::Full(theirs)) => {
                mine.add_to(theirs);
                true
            }
            (Self::Small(mine), Self::Mid(theirs)) => theirs.take_small(mine),
            _ => false,
        };
        if taken {
            *self = other;
        } else {
            self.fill_up(&other);
        }
    }

    fn bytes(&self) -> usize {
        match self {
            Self::Small(tally) => tally.bytes(),
            Self::Mid(tally) => tally.bytes(),
            Self::Full(tally) => tally.bytes(),
        }
    }
}

/// Two strata are equal when they hold the same counts, in whichever form.
impl PartialEq for Stratum {
    fn eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Full(mine), Self::Full(theirs)) => mine == theirs,
            _ => self.clone_into_full() == other.clone_into_full(),
        }
    }
}

impl Eq for Stratum {}

/// Hashes the number of a group. The numbers are small and close together,
/// which is all the mixing has to undo; nothing here comes from outside in a
/// form that could be chosen to collide.
#[derive(Default)]
pub struct KeyHasher(u64);

impl Hasher for KeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &byte in bytes {
            self.write_u64(u64::from(byte));
        }
    }

    #[inline]
    fn write_u64(&mut self, key: u64) {
        // The finishing steps of MurmurHash3.
        let mut hash = self.0 ^ key;
        hash ^= hash >> 33;
        hash = hash.wrapping_mul(0xff51_afd7_ed55_8ccd);
        hash ^= hash >> 33;
        hash = hash.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        hash ^= hash >> 33;
        self.0 = hash;
    }
}

/// Groups by their number.
pub type Groups<V> = HashMap<u64, V, BuildHasherDefault<KeyHasher>>;

/// What all local maps together may hold before they hand over.
const BUDGET: usize = 256 << 20;

/// The least a single map may hold, so that handing over stays rare with many
/// threads.
const LEAST_BUDGET: usize = 8 << 20;

/// What an entry of a map takes besides what [`Sum::bytes`] says.
const PER_ENTRY: usize = 48;

/// Parts of the shared store, each with a lock of its own, so that threads
/// that hand over at the same time rarely wait for each other.
const SHARDS: usize = 64;

/// The store that the maps of all threads hand over to.
pub struct Shared<V> {
    shards: Vec<Mutex<Groups<V>>>,
    /// The bytes a local map may hold.
    budget: usize,
}

impl<V: Sum> Shared<V> {
    /// A store for a run with this many threads.
    pub fn new(threads: Threads) -> Self {
        let budget = match (threads.room_for_groups(), threads.workers()) {
            (Some(bytes), _) => bytes,
            // One thread: its map is the only place there is.
            (None, 0) => usize::MAX,
            (None, workers) => (BUDGET / workers).max(LEAST_BUDGET),
        };
        Self::with_budget(budget)
    }

    /// A store whose local maps hand over when they hold more than `budget`
    /// bytes.
    pub fn with_budget(budget: usize) -> Self {
        Self {
            shards: (0..SHARDS).map(|_| Mutex::new(Groups::default())).collect(),
            budget,
        }
    }

    /// A map for one thread.
    pub fn local(&self) -> Local<'_, V> {
        Local {
            shared: self,
            groups: Groups::default(),
            bytes: 0,
        }
    }

    fn shard(&self, key: u64) -> &Mutex<Groups<V>> {
        let mut hasher = KeyHasher::default();
        hasher.write_u64(key);
        // Not the bits a map uses to place the key.
        &self.shards[(hasher.finish() >> 32) as usize % SHARDS]
    }

    fn take_in(&self, groups: Groups<V>) {
        for (key, value) in groups {
            let mut shard = self
                .shard(key)
                .lock()
                .unwrap_or_else(PoisonError::into_inner);
            match shard.entry(key) {
                Entry::Occupied(mut entry) => entry.get_mut().absorb(value),
                Entry::Vacant(entry) => {
                    entry.insert(value);
                }
            }
        }
    }

    /// Everything that was counted: what was handed over, and what the given
    /// maps still hold.
    pub fn collect<'a>(&'a self, locals: impl IntoIterator<Item = Local<'a, V>>) -> Groups<V> {
        for local in locals {
            self.take_in(local.groups);
        }
        let mut all = Groups::default();
        for shard in &self.shards {
            let shard = std::mem::take(&mut *shard.lock().unwrap_or_else(PoisonError::into_inner));
            all.reserve(shard.len());
            all.extend(shard);
        }
        all
    }
}

/// The groups one thread is counting into.
pub struct Local<'a, V> {
    shared: &'a Shared<V>,
    groups: Groups<V>,
    /// Roughly the bytes the groups take.
    bytes: usize,
}

impl<V: Sum> Local<'_, V> {
    /// Lets `count` add a read to the group `key`, which is made by `new` if
    /// this map does not hold it. Afterwards the map hands its groups over if
    /// it has grown past its budget.
    #[inline]
    pub fn count<R>(
        &mut self,
        key: u64,
        new: impl FnOnce() -> V,
        count: impl FnOnce(&mut V) -> R,
    ) -> R {
        let (value, before) = match self.groups.entry(key) {
            Entry::Occupied(entry) => {
                let value = entry.into_mut();
                let before = value.bytes();
                (value, before)
            }
            Entry::Vacant(entry) => {
                self.bytes += PER_ENTRY;
                (entry.insert(new()), 0)
            }
        };
        let result = count(value);
        self.bytes = (self.bytes + value.bytes()).saturating_sub(before);
        if self.bytes > self.shared.budget {
            self.hand_over();
        }
        result
    }

    /// Number of groups in the map at the moment.
    pub fn len(&self) -> usize {
        self.groups.len()
    }

    /// Whether the map holds no group at the moment.
    pub fn is_empty(&self) -> bool {
        self.groups.is_empty()
    }

    #[cold]
    fn hand_over(&mut self) {
        // The map itself is given up as well: its table is part of the room.
        self.shared.take_in(std::mem::take(&mut self.groups));
        self.bytes = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::record::Strand;
    use crate::view::{Column, ColumnKind, Context, EventSink, ReadSummary};

    /// A made-up read: `length` columns on one strand, then its summary.
    fn read<S: EventSink>(sink: &mut S, seed: u64, length: u32) {
        let mut state = seed | 1;
        let mut below = move |limit: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % limit
        };
        let strand = [Strand::Forward, Strand::Reverse][below(2) as usize];
        for position in 0..length {
            let reference = b"ACGT"[below(4) as usize];
            let read = if below(20) == 0 {
                b"ACGTN"[below(5) as usize]
            } else {
                reference
            };
            sink.column(&Column {
                strand,
                kind: ColumnKind::Aligned,
                pos5: position,
                pos3: length - 1 - position,
                reference,
                read,
                quality: None,
                context: [Context::None, Context::CpG, Context::NonCpG][below(3) as usize],
            });
        }
        sink.read(&ReadSummary {
            strand,
            length: Some(length),
            edit_distance: below(4) as u32,
            aligned: length,
            inserted: 0,
            deleted: 0,
            soft_clipped: 0,
            hard_clipped: 0,
            reference_span: u64::from(length),
        });
    }

    fn settings() -> Tally {
        Tally::native(25)
    }

    /// The stratum and the plain tally of the same reads.
    fn counted(seeds: std::ops::Range<u64>) -> (Stratum, Tally) {
        let mut stratum = Stratum::like(&settings());
        let mut tally = settings();
        for seed in seeds {
            let length = 30 + (seed % 40) as u32;
            match &mut stratum {
                Stratum::Small(small) => read(&mut **small, seed, length),
                Stratum::Mid(mid) => read(&mut **mid, seed, length),
                Stratum::Full(full) => read(&mut **full, seed, length),
            }
            stratum.settle();
            read(&mut tally, seed, length);
        }
        (stratum, tally)
    }

    fn form(stratum: &Stratum) -> &'static str {
        match stratum {
            Stratum::Small(_) => "small",
            Stratum::Mid(_) => "mid",
            Stratum::Full(_) => "full",
        }
    }

    /// Counts the read of one seed `times` times into both.
    fn repeat(stratum: &mut Stratum, tally: &mut Tally, seed: u64, times: u64) {
        for _ in 0..times {
            match stratum {
                Stratum::Small(small) => read(&mut **small, seed, 30),
                Stratum::Mid(mid) => read(&mut **mid, seed, 30),
                Stratum::Full(full) => read(&mut **full, seed, 30),
            }
            stratum.settle();
            read(tally, seed, 30);
        }
    }

    #[test]
    fn a_stratum_counts_what_a_tally_counts_and_grows_when_it_has_to() {
        let mut sizes = Vec::new();
        for (reads, expected) in [
            (0, "small"),
            (1, "small"),
            (3, "small"),
            (10, "small"),
            (2_000, "mid"),
        ] {
            let (stratum, tally) = counted(0..reads);
            assert_eq!(stratum.reads(), reads);
            assert_eq!(
                stratum.reads_on(Strand::Forward) + stratum.reads_on(Strand::Reverse),
                reads
            );
            assert_eq!(stratum.clone().into_full(), tally, "{reads} reads");
            let mut sum = settings();
            stratum.add_to(&mut sum);
            assert_eq!(sum, tally);
            assert_eq!(form(&stratum), expected, "{reads} reads");
            sizes.push(stratum.bytes());
        }
        // A few reads take a small part of what a full tensor takes, and many
        // a quarter of it.
        let full = settings().bytes();
        assert!(full >= 48_000, "{full} bytes");
        assert!(sizes[1] < full / 40, "{} bytes for one read", sizes[1]);
        assert!(sizes[2] < full / 20, "{} bytes for three reads", sizes[2]);
        assert!(sizes[3] < full / 10, "{} bytes for ten reads", sizes[3]);
        assert!(sizes[4] < full / 3, "{} bytes for 2,000 reads", sizes[4]);

        // A cell counted past 16 bits: 64 bits for every cell.
        let (mut stratum, mut tally) = counted(0..2_000);
        repeat(&mut stratum, &mut tally, 7, 60_000);
        assert_eq!(form(&stratum), "mid");
        repeat(&mut stratum, &mut tally, 7, 10_000);
        assert_eq!(form(&stratum), "full");
        assert_eq!(stratum.reads(), 72_000);
        assert_eq!(stratum.into_full(), tally);

        // The same read over and over fills few cells, so the list is kept
        // until a count outgrows its entry, which with this window is past
        // 16 bits as well.
        let wide = Tally::native(100);
        let (mut stratum, mut tally) = (Stratum::like(&wide), wide.fresh());
        repeat(&mut stratum, &mut tally, 7, 131_071);
        assert_eq!(form(&stratum), "small");
        repeat(&mut stratum, &mut tally, 7, 2);
        assert_eq!(form(&stratum), "full");
        assert_eq!(stratum.into_full(), tally);

        // A window that is too large for a list starts at full size.
        assert_eq!(form(&Stratum::like(&Tally::native(70_000))), "full");
    }

    #[test]
    fn strata_add_up_in_every_combination_of_forms() {
        // Three reads are a list, two thousand a tensor of 16 bits; and any
        // tally can be made a tensor of 64 bits.
        let full = |reads: std::ops::Range<u64>| {
            let (_, tally) = counted(reads);
            (Stratum::Full(Box::new(tally.clone())), tally)
        };
        type Make = Box<dyn Fn(u64) -> (Stratum, Tally)>;
        let parts: [(&str, Make); 3] = [
            ("small", Box::new(|from| counted(from..from + 3))),
            ("mid", Box::new(|from| counted(from..from + 2_000))),
            ("full", Box::new(move |from| full(from..from + 50))),
        ];
        for (one, make_one) in &parts {
            for (other, make_other) in &parts {
                let (mut sum, mut expected) = make_one(0);
                let (stratum, tally) = make_other(10_000);
                assert_eq!((form(&sum), form(&stratum)), (*one, *other));
                sum.absorb(stratum);
                expected.merge(&tally);
                assert_eq!(sum.reads(), expected.reads);
                // The sum has the larger of the two forms.
                let larger = if *one == "full" || *other == "full" {
                    "full"
                } else if *one == "mid" || *other == "mid" {
                    "mid"
                } else {
                    "small"
                };
                assert_eq!(form(&sum), larger, "{one} and {other}");
                assert_eq!(sum.into_full(), expected, "{one} and {other}");
            }
        }

        // Two lists whose sum is too long for a list become a tensor.
        let outgrown = (50..2_000).step_by(50).any(|reads| {
            let (mut sum, mut expected) = counted(0..reads);
            let (other, tally) = counted(5_000..5_000 + reads);
            let lists = form(&sum) == "small" && form(&other) == "small";
            sum.absorb(other);
            expected.merge(&tally);
            let grown = lists && form(&sum) == "mid";
            assert_eq!(sum.into_full(), expected, "twice {reads} reads");
            grown
        });
        assert!(outgrown, "no two lists whose sum is a tensor");

        // Sums that 16 bits do not hold: 40,000 and 30,000 times the same
        // read, in a tensor and in a list, either way round.
        let many = |times: u64, varied: u64| {
            let (mut stratum, mut tally) = counted(0..varied);
            repeat(&mut stratum, &mut tally, 7, times);
            (stratum, tally)
        };
        for ((one, varied_one), (other, varied_other)) in [
            (("mid", 2_000), ("mid", 2_000)),
            (("mid", 2_000), ("small", 0)),
            (("small", 0), ("mid", 2_000)),
            (("small", 0), ("small", 0)),
        ] {
            let (mut sum, mut expected) = many(40_000, varied_one);
            let (stratum, tally) = many(30_000, varied_other);
            assert_eq!((form(&sum), form(&stratum)), (one, other));
            sum.absorb(stratum);
            expected.merge(&tally);
            assert_eq!(sum.reads(), expected.reads);
            // Two lists stay one: an entry of a list holds more than 16 bits
            // with this window.
            let after = if (one, other) == ("small", "small") {
                "small"
            } else {
                "full"
            };
            assert_eq!(form(&sum), after, "{one} and {other}");
            assert_eq!(sum.into_full(), expected, "{one} and {other}");
        }

        // The form is not part of what a stratum is.
        let (small, tally) = counted(0..3);
        let full = Stratum::Full(Box::new(tally));
        assert_eq!(small, full);
        assert_eq!(full, small);
        assert_ne!(small, counted(0..4).0);
        let (mid, tally) = counted(0..2_000);
        assert_eq!(mid, Stratum::Full(Box::new(tally)));
        assert_ne!(mid, counted(0..2_001).0);
    }

    /// Counts `reads` reads into `local`, read `n` into group `group(n)`.
    fn fill(
        local: &mut Local<'_, Stratum>,
        reads: std::ops::Range<u64>,
        group: impl Fn(u64) -> u64,
    ) {
        for seed in reads {
            local.count(
                group(seed),
                || Stratum::like(&settings()),
                |stratum| {
                    let length = 30 + (seed % 40) as u32;
                    match stratum {
                        Stratum::Small(small) => read(&mut **small, seed, length),
                        Stratum::Mid(mid) => read(&mut **mid, seed, length),
                        Stratum::Full(full) => read(&mut **full, seed, length),
                    }
                    stratum.settle();
                },
            );
        }
    }

    /// What the reads add up to per group, counted in the plainest way.
    fn expected(reads: std::ops::Range<u64>, group: impl Fn(u64) -> u64) -> HashMap<u64, Tally> {
        let mut groups: HashMap<u64, Tally> = HashMap::new();
        for seed in reads {
            let tally = groups.entry(group(seed)).or_insert_with(settings);
            read(tally, seed, 30 + (seed % 40) as u32);
        }
        groups
    }

    fn assert_same(found: Groups<Stratum>, expected: &HashMap<u64, Tally>) {
        assert_eq!(found.len(), expected.len());
        for (key, stratum) in found {
            assert_eq!(stratum.into_full(), expected[&key], "group {key}");
        }
    }

    #[test]
    fn maps_that_hand_over_give_the_sums_of_maps_that_do_not() {
        // Few large groups, many small ones, and both.
        let groupings: [fn(u64) -> u64; 3] = [
            |read| read % 3,
            |read| read / 2,
            |read| {
                if read % 2 == 0 {
                    read % 5
                } else {
                    1_000 + read
                }
            },
        ];
        for group in groupings {
            let expected = expected(0..3_000, group);
            // A budget nothing reaches, one that is reached now and then, and
            // one that every read is over.
            for budget in [usize::MAX, 200_000, 0] {
                let shared = Shared::with_budget(budget);
                // Three "threads", each with every third part of the reads.
                let mut locals = [shared.local(), shared.local(), shared.local()];
                for start in (0..3_000).step_by(100) {
                    fill(
                        &mut locals[(start / 100 % 3) as usize],
                        start..start + 100,
                        group,
                    );
                }
                if budget == 0 {
                    assert!(locals.iter().all(Local::is_empty));
                }
                if budget == usize::MAX {
                    assert!(locals.iter().all(|local| local.len() > 1));
                }
                assert_same(shared.collect(locals), &expected);
            }
        }
    }

    #[test]
    fn a_map_stays_within_its_budget() {
        let budget = 100_000;
        let shared = Shared::with_budget(budget);
        let mut local = shared.local();
        // Every read its own group: a few hundred bytes each.
        for start in (0..5_000).step_by(50) {
            fill(&mut local, start..start + 50, |read| read);
            let held: usize = local.groups.values().map(Sum::bytes).sum();
            assert!(held <= budget, "{held} bytes");
            assert!(local.bytes <= budget);
        }
        assert!(local.len() < 5_000);
        assert_eq!(shared.collect([local]).len(), 5_000);
    }

    #[test]
    fn the_budget_is_shared_out_among_the_threads() {
        let budget = |threads| Shared::<Stratum>::new(Threads::new(threads)).budget;
        assert_eq!(budget(1), usize::MAX);
        assert_eq!(budget(2), BUDGET);
        // Among those that count: three of five threads, eleven of sixteen.
        assert_eq!(budget(5), BUDGET / 3);
        assert_eq!(budget(16), BUDGET / 11);
        let more_counting = Shared::<Stratum>::new(Threads::new(16).unpacking(0.25));
        assert_eq!(more_counting.budget, BUDGET / 12);
        assert_eq!(budget(256), LEAST_BUDGET);
    }

    #[test]
    fn numbers_of_groups_spread_over_the_shards() {
        let shared = Shared::<Stratum>::with_budget(0);
        let mut used = std::collections::HashSet::new();
        // Reference sequences 0 to 999 and nothing else in the key.
        for key in 0..1_000u64 {
            used.insert(std::ptr::from_ref(shared.shard(key << 32)) as usize);
        }
        assert_eq!(used.len(), SHARDS);
    }
}
