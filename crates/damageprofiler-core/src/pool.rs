//! One pass over the input on one thread or on many, with the same result.
//!
//! [`run`] reads batches of raw records and has them decoded and counted, on
//! the calling thread or by a pool of workers. What a run counts falls into
//! two parts, and a [`Counter`] keeps them apart:
//!
//! * Sums. Every worker keeps its own and they are added up at the end.
//!   Addition of integers gives the same total in any order, so the total does
//!   not depend on which worker counted which batch.
//! * What depends on the order of the input: which read came first. A worker
//!   notes this per batch, and the notes are handed over in the order of the
//!   batches in the input, whichever was finished first.
//!
//! An error is treated the same way. The run fails with the error that comes
//! first in the input, not with the one that was found first, so the message
//! is the same for any number of workers. The division of the input into
//! batches has no influence on any of this either.
//!
//! The number of records in flight is bounded: the reading thread waits when
//! the workers do not keep up, so memory does not grow with the input.

use std::collections::BTreeMap;
use std::num::NonZero;
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;

use crossbeam_channel::{Receiver, Sender};

use crate::record::Record;
use crate::source::{BatchSize, RawRecords, ReadError, RecordSource};

/// Counts records on one thread.
pub trait Counter: Send {
    /// What has to be put together in the order of the input, for one batch.
    type Ordered: Default + Send;
    /// Why a record stops the run.
    type Error: Send;

    /// Counts one record. Sums stay in the counter; what depends on the order
    /// of the input goes into `ordered`.
    fn count(&mut self, record: &Record, ordered: &mut Self::Ordered) -> Result<(), Self::Error>;
}

/// Why a run stopped.
#[derive(Debug)]
pub enum Stop<E> {
    /// The input could not be read.
    Read(ReadError),
    /// A record could not be counted.
    Count(E),
}

/// How the threads of a run are used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Threads {
    total: NonZero<usize>,
    batch: BatchSize,
    /// See [`Threads::with_room_for_groups`].
    room_for_groups: Option<usize>,
}

impl Default for Threads {
    fn default() -> Self {
        Self::ONE
    }
}

impl Threads {
    /// Everything on the calling thread.
    pub const ONE: Self = Self {
        total: NonZero::<usize>::MIN,
        batch: BatchSize::DEFAULT,
        room_for_groups: None,
    };

    /// `total` threads at work; zero is taken as one.
    ///
    /// With one, the calling thread does everything. With more, they are
    /// divided between unpacking and counting, and the calling thread only
    /// passes records from the one to the other, which is little work.
    pub fn new(total: usize) -> Self {
        Self {
            total: NonZero::new(total).unwrap_or(NonZero::<usize>::MIN),
            ..Self::ONE
        }
    }

    /// The same threads with another batch size. The result of a run does not
    /// depend on it.
    #[must_use]
    pub const fn with_batch(self, batch: BatchSize) -> Self {
        Self { batch, ..self }
    }

    /// The same threads, each of which keeps at most `bytes` of counters for
    /// groups of reads to itself before it hands them over to the store they
    /// share ([`crate::strata`]). The result of a run does not depend on it.
    #[must_use]
    pub const fn with_room_for_groups(self, bytes: usize) -> Self {
        Self {
            room_for_groups: Some(bytes),
            ..self
        }
    }

    /// The bytes asked for with [`Threads::with_room_for_groups`], if any.
    pub const fn room_for_groups(self) -> Option<usize> {
        self.room_for_groups
    }

    /// The number of threads at work.
    pub const fn total(self) -> usize {
        self.total.get()
    }

    /// Threads that unpack compressed input; zero if the calling thread does it.
    ///
    /// A quarter of the threads, because unpacking a BAM file took about a
    /// quarter of the time of counting it when this was measured
    /// (`docs/decisions/0002-threads.md`).
    pub const fn unpackers(self) -> usize {
        match self.total.get() {
            1 => 0,
            total if total < 8 => 1,
            total => total / 4,
        }
    }

    /// Threads that decode and count; zero if the calling thread does it.
    pub const fn workers(self) -> usize {
        match self.total.get() {
            1 => 0,
            total => total - self.unpackers(),
        }
    }

    /// Records per batch.
    pub const fn batch(self) -> BatchSize {
        self.batch
    }
}

/// Decodes and counts the records of one batch.
fn count_batch<R: RawRecords, C: Counter>(
    raw: &R,
    counter: &mut C,
    record: &mut Record,
) -> Result<C::Ordered, Stop<C::Error>> {
    let mut ordered = C::Ordered::default();
    for index in 0..raw.len() {
        raw.decode(index, record).map_err(Stop::Read)?;
        counter.count(record, &mut ordered).map_err(Stop::Count)?;
    }
    Ok(ordered)
}

/// Sends every record of `source` through a counter.
///
/// `counter` makes the counter of one thread. `in_order` is called once per
/// batch, in the order of the input, with what the counter put aside for it.
/// The counters come back for their sums to be added up; there is at least
/// one, also for an empty input.
///
/// On an error the run stops with the one that comes first in the input.
///
/// # Panics
///
/// If a counter panics.
pub fn run<S, C>(
    source: &mut S,
    threads: Threads,
    counter: impl Fn() -> C + Sync,
    mut in_order: impl FnMut(C::Ordered),
) -> Result<Vec<C>, Stop<C::Error>>
where
    S: RecordSource + ?Sized,
    C: Counter,
{
    let workers = threads.workers();
    if workers == 0 {
        let mut only = counter();
        let mut record = Record::default();
        let mut raw = S::Raw::default();
        loop {
            // What was read before an error is counted first: an error in it
            // comes earlier in the input.
            let read = source.read_raw(&mut raw, threads.batch);
            if !raw.is_empty() {
                in_order(count_batch(&raw, &mut only, &mut record)?);
            }
            if !read.map_err(Stop::Read)? {
                return Ok(vec![only]);
            }
        }
    }

    // The earliest batch with an error. Later batches are not counted.
    let failed = AtomicU64::new(u64::MAX);
    thread::scope(|scope| {
        // A bounded queue: the reading thread waits when the workers are behind.
        let (to_workers, jobs) = crossbeam_channel::bounded::<(u64, S::Raw)>(2 * workers);
        let (to_reader, done) = crossbeam_channel::unbounded();
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                let (jobs, to_reader) = (jobs.clone(), to_reader.clone());
                let (counter, failed) = (&counter, &failed);
                scope.spawn(move || work(&jobs, &to_reader, counter(), failed))
            })
            .collect();
        drop((jobs, to_reader));

        let mut collected: Collected<'_, S::Raw, C, _> = Collected::new(&mut in_order);
        let mut sent = 0u64;
        let mut read_error = None;
        loop {
            for result in done.try_iter() {
                collected.take(result);
            }
            if collected.error.is_some() {
                break;
            }
            let mut raw = collected.spare.pop().unwrap_or_default();
            let more = source
                .read_raw(&mut raw, threads.batch)
                .unwrap_or_else(|error| {
                    read_error = Some(error);
                    false
                });
            if !raw.is_empty() {
                // Fails only if no worker is left, which a panic of theirs explains.
                if to_workers.send((sent, raw)).is_err() {
                    break;
                }
                sent += 1;
            }
            if !more {
                break;
            }
        }
        drop(to_workers);
        for result in done.iter() {
            collected.take(result);
        }
        let error = collected.error.take().map(|(_, error)| error);

        let counters: Vec<C> = handles
            .into_iter()
            .map(|handle| {
                handle
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
            })
            .collect();
        // An error in a batch comes before the one that ended the reading.
        match error.or(read_error.map(Stop::Read)) {
            Some(error) => Err(error),
            None => Ok(counters),
        }
    })
}

/// A batch that a worker is done with: its place in the input, what it gave,
/// and its buffers.
type Done<R, C> = (
    u64,
    Result<<C as Counter>::Ordered, Stop<<C as Counter>::Error>>,
    R,
);

/// The loop of one worker.
fn work<R: RawRecords, C: Counter>(
    jobs: &Receiver<(u64, R)>,
    to_reader: &Sender<Done<R, C>>,
    mut counter: C,
    failed: &AtomicU64,
) -> C {
    let mut record = Record::default();
    for (index, raw) in jobs {
        // Batches are taken in the order of the input, so everything before a
        // failed batch is already being counted; what comes after it is not
        // needed any more.
        let result = if index > failed.load(Ordering::Relaxed) {
            Ok(C::Ordered::default())
        } else {
            count_batch(&raw, &mut counter, &mut record)
        };
        if result.is_err() {
            failed.fetch_min(index, Ordering::Relaxed);
        }
        if to_reader.send((index, result, raw)).is_err() {
            break;
        }
    }
    counter
}

/// What has come back from the workers.
struct Collected<'a, R, C: Counter, F> {
    in_order: &'a mut F,
    /// Finished batches that wait for an earlier one.
    waiting: BTreeMap<u64, C::Ordered>,
    /// The batch whose turn it is.
    next: u64,
    /// The earliest error so far, with its batch.
    error: Option<(u64, Stop<C::Error>)>,
    /// Buffers for the batches to come.
    spare: Vec<R>,
}

impl<'a, R, C: Counter, F: FnMut(C::Ordered)> Collected<'a, R, C, F> {
    fn new(in_order: &'a mut F) -> Self {
        Self {
            in_order,
            waiting: BTreeMap::new(),
            next: 0,
            error: None,
            spare: Vec::new(),
        }
    }

    fn take(&mut self, (index, result, raw): Done<R, C>) {
        self.spare.push(raw);
        match result {
            Ok(ordered) => {
                self.waiting.insert(index, ordered);
            }
            Err(error) => {
                if self
                    .error
                    .as_ref()
                    .is_none_or(|(earliest, _)| index < *earliest)
                {
                    self.error = Some((index, error));
                }
            }
        }
        // After an error nothing is handed on: the run has no result.
        while self.error.is_none()
            && let Some(ordered) = self.waiting.remove(&self.next)
        {
            (self.in_order)(ordered);
            self.next += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::source::Header;
    use std::time::Duration;

    /// Records from a list. Reading can be made to fail before a given record.
    struct List {
        header: Header,
        records: Vec<Record>,
        at: usize,
        fails_before: Option<usize>,
    }

    impl List {
        /// Records named `0`, `1`, ... with their number as position.
        fn of(count: usize) -> Self {
            let records = (0..count)
                .map(|number| Record {
                    name: number.to_string().into_bytes(),
                    position: Some(number as u64),
                    ..Record::default()
                })
                .collect();
            Self {
                header: Header::default(),
                records,
                at: 0,
                fails_before: None,
            }
        }
    }

    impl RawRecords for Vec<Record> {
        fn len(&self) -> usize {
            self.len()
        }

        fn decode(&self, index: usize, record: &mut Record) -> Result<(), ReadError> {
            record.clone_from(&self[index]);
            Ok(())
        }
    }

    impl RecordSource for List {
        type Raw = Vec<Record>;

        fn header(&self) -> &Header {
            &self.header
        }

        fn read_record(&mut self, _record: &mut Record) -> Result<bool, ReadError> {
            unimplemented!("the pool reads batches")
        }

        fn read_raw(&mut self, raw: &mut Vec<Record>, size: BatchSize) -> Result<bool, ReadError> {
            raw.clear();
            while raw.len() < size.records && self.at < self.records.len() {
                if self.fails_before == Some(self.at) {
                    return Err(ReadError::Truncated {
                        what: format!("record {}", self.at),
                    });
                }
                raw.push(self.records[self.at].clone());
                self.at += 1;
            }
            Ok(!raw.is_empty())
        }
    }

    /// Adds up positions, notes names, and fails at the records it is told to,
    /// after a wait if one is given.
    struct Adder<'a> {
        sum: u64,
        records: u64,
        fails_at: &'a [(u64, Duration)],
    }

    impl Counter for Adder<'_> {
        type Ordered = Vec<String>;
        type Error = u64;

        fn count(&mut self, record: &Record, names: &mut Vec<String>) -> Result<(), u64> {
            let position = record.position.expect("the list gives every record one");
            if let Some((_, wait)) = self.fails_at.iter().find(|(at, _)| *at == position) {
                thread::sleep(*wait);
                return Err(position);
            }
            self.sum += position;
            self.records += 1;
            names.push(String::from_utf8(record.name.clone()).expect("a number"));
            Ok(())
        }
    }

    type Outcome = Result<(u64, u64, Vec<String>, usize), Stop<u64>>;

    /// What a worker makes of one batch.
    type Batch = Result<Vec<String>, Stop<u64>>;

    /// One run: sum, number of records, the names in the order they were
    /// handed over, and the number of counters.
    fn outcome(mut list: List, threads: Threads, fails_at: &[(u64, Duration)]) -> Outcome {
        let mut names = Vec::new();
        let counters = run(
            &mut list,
            threads,
            || Adder {
                sum: 0,
                records: 0,
                fails_at,
            },
            |batch: Vec<String>| names.extend(batch),
        )?;
        Ok((
            counters.iter().map(|counter| counter.sum).sum(),
            counters.iter().map(|counter| counter.records).sum(),
            names,
            counters.len(),
        ))
    }

    /// Thread counts and batch sizes that give one batch, a few, and one per record.
    fn ways() -> Vec<Threads> {
        let mut ways = Vec::new();
        for total in [1, 2, 3, 5, 16] {
            for records in [1, 7, 64, 100_000] {
                ways.push(Threads::new(total).with_batch(BatchSize::of_records(records)));
            }
        }
        ways
    }

    #[test]
    fn threads_are_divided_between_unpacking_and_counting() {
        let split = |total| {
            let threads = Threads::new(total);
            (threads.unpackers(), threads.workers())
        };
        // One thread does everything itself.
        assert_eq!(split(1), (0, 0));
        assert_eq!(split(0), (0, 0));
        assert_eq!(split(2), (1, 1));
        assert_eq!(split(4), (1, 3));
        assert_eq!(split(7), (1, 6));
        assert_eq!(split(8), (2, 6));
        assert_eq!(split(16), (4, 12));
        for total in 2..=64 {
            let threads = Threads::new(total);
            assert_eq!(threads.unpackers() + threads.workers(), total);
            assert!(threads.unpackers() >= 1 && threads.workers() >= 1);
        }
    }

    #[test]
    fn sums_and_order_are_the_same_however_the_work_is_divided() {
        let count = 1000u64;
        let expected_names: Vec<String> = (0..count).map(|n| n.to_string()).collect();
        for threads in ways() {
            let (sum, records, names, counters) =
                outcome(List::of(count as usize), threads, &[]).expect("no error");
            assert_eq!(sum, count * (count - 1) / 2, "{threads:?}");
            assert_eq!(records, count, "{threads:?}");
            assert_eq!(names, expected_names, "{threads:?}");
            assert_eq!(counters, threads.workers().max(1), "{threads:?}");
        }
    }

    #[test]
    fn an_empty_input_gives_counters_with_nothing_in_them() {
        for threads in ways() {
            let (sum, records, names, counters) =
                outcome(List::of(0), threads, &[]).expect("no error");
            assert_eq!((sum, records), (0, 0), "{threads:?}");
            assert!(names.is_empty(), "{threads:?}");
            assert!(counters >= 1, "{threads:?}");
        }
    }

    /// The earlier error is found later, because its record takes its time.
    #[test]
    fn the_error_that_comes_first_in_the_input_is_reported() {
        let fails_at = [
            (300, Duration::from_millis(30)),
            (301, Duration::ZERO),
            (650, Duration::ZERO),
            (999, Duration::ZERO),
        ];
        for threads in ways() {
            match outcome(List::of(1000), threads, &fails_at) {
                Err(Stop::Count(300)) => {}
                other => panic!("{threads:?}: {other:?}"),
            }
        }
    }

    #[test]
    fn an_error_in_a_record_comes_before_a_later_error_of_the_input() {
        for threads in ways() {
            let mut list = List::of(1000);
            list.fails_before = Some(500);
            match outcome(list, threads, &[]) {
                Err(Stop::Read(ReadError::Truncated { what })) => assert_eq!(what, "record 500"),
                other => panic!("{threads:?}: {other:?}"),
            }
            // The records before the place where reading failed are still
            // counted, so an error in one of them is found.
            let mut list = List::of(1000);
            list.fails_before = Some(500);
            match outcome(list, threads, &[(499, Duration::from_millis(30))]) {
                Err(Stop::Count(499)) => {}
                other => panic!("{threads:?}: {other:?}"),
            }
            let mut list = List::of(1000);
            list.fails_before = Some(500);
            match outcome(list, threads, &[(501, Duration::ZERO)]) {
                Err(Stop::Read(_)) => {}
                other => panic!("{threads:?}: {other:?}"),
            }
        }
    }

    #[test]
    fn nothing_is_handed_over_after_an_error() {
        for threads in ways() {
            let mut list = List::of(1000);
            let mut names: Vec<String> = Vec::new();
            let result = run(
                &mut list,
                threads,
                || Adder {
                    sum: 0,
                    records: 0,
                    fails_at: &[(400, Duration::ZERO)],
                },
                |batch: Vec<String>| names.extend(batch),
            );
            assert!(result.is_err(), "{threads:?}");
            // What was handed over is the beginning of the input, without gaps.
            assert!(names.len() <= 400, "{threads:?}: {}", names.len());
            for (index, name) in names.iter().enumerate() {
                assert_eq!(*name, index.to_string(), "{threads:?}");
            }
        }
    }

    /// Which batches a worker still counts once one has failed does not
    /// depend on timing: all before the failed one, none after it.
    #[test]
    fn a_worker_counts_what_comes_before_a_failed_batch_and_not_what_follows() {
        let batch = |positions: std::ops::Range<u64>| -> Vec<Record> {
            positions
                .map(|position| Record {
                    position: Some(position),
                    ..Record::default()
                })
                .collect()
        };
        let (to_worker, jobs) = crossbeam_channel::unbounded();
        let (to_reader, done) = crossbeam_channel::unbounded();
        to_worker.send((3, batch(30..40))).expect("a queue");
        to_worker.send((5, batch(50..60))).expect("a queue");
        to_worker.send((7, batch(70..80))).expect("a queue");
        drop(to_worker);
        // Another worker has found an error in batch 5 already.
        let failed = AtomicU64::new(5);
        let fails_at = [(35, Duration::ZERO), (75, Duration::ZERO)];
        let counter = work(
            &jobs,
            &to_reader,
            Adder {
                sum: 0,
                records: 0,
                fails_at: &fails_at,
            },
            &failed,
        );
        drop(to_reader);
        let results: Vec<(u64, Batch)> = done
            .iter()
            .map(|(index, result, _)| (index, result))
            .collect();
        // Batch 3 is counted and its error found, which is now the earliest.
        assert!(
            matches!(results[0], (3, Err(Stop::Count(35)))),
            "{results:?}"
        );
        assert_eq!(failed.load(Ordering::Relaxed), 3);
        // Batches 5 and 7 come after it and are passed over.
        assert!(
            matches!(&results[1], (5, Ok(names)) if names.is_empty()),
            "{results:?}"
        );
        assert!(
            matches!(&results[2], (7, Ok(names)) if names.is_empty()),
            "{results:?}"
        );
        assert_eq!(counter.records, 5);
    }

    struct Panics;

    impl Counter for Panics {
        type Ordered = ();
        type Error = ();

        fn count(&mut self, record: &Record, _ordered: &mut ()) -> Result<(), ()> {
            assert_ne!(record.position, Some(700), "record 700 is not to my liking");
            Ok(())
        }
    }

    #[test]
    #[should_panic(expected = "record 700 is not to my liking")]
    fn a_panic_of_a_worker_is_passed_on_and_does_not_hang() {
        let mut list = List::of(100_000);
        let threads = Threads::new(4).with_batch(BatchSize::of_records(16));
        let _ = run(&mut list, threads, || Panics, |()| {});
    }
}
