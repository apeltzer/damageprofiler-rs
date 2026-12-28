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
//!
//! # A limit on the records that are counted
//!
//! [`run_up_to`] stops once a given number of records has been counted. Not
//! every record is counted by a counter, and only the worker that has decoded
//! a record knows whether it was. So the reading thread hands out no more
//! records than could all be counted without passing the limit: the limit,
//! less what was counted in the batches that have come back, less the records
//! of the batches that are still out. When that is nothing it waits for a
//! batch to come back. The run ends when the limit is reached and no batch is
//! out.
//!
//! Every record that was handed out is counted or looked at, and what was
//! handed out is a beginning of the input. It ends exactly with the record
//! that reached the limit: when the last batch was handed out, the limit was
//! only reached in the end if every record that was out at that moment was
//! counted, the last one too. So the result is that of an input that ends
//! there, for any number of workers and any batch size. Towards the end fewer
//! batches are out at a time, the fewer the more records of the input are
//! passed over by the counter.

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

    /// Whether the record at `index` of `raw` is to be decoded and counted.
    /// This is asked before the record is decoded, so a record that is not
    /// wanted costs little. Every record is wanted unless a counter says
    /// otherwise.
    fn wants<R: RawRecords>(&mut self, raw: &R, index: usize) -> bool {
        let _ = (raw, index);
        true
    }

    /// Counts one record. Sums stay in the counter; what depends on the order
    /// of the input goes into `ordered`.
    fn count(&mut self, record: &Record, ordered: &mut Self::Ordered) -> Result<(), Self::Error>;

    /// Decodes the record at `index` of `raw` into `record` and counts it. A
    /// counter that needs more of a record than [`Record`] has gets it here.
    fn take<R: RawRecords>(
        &mut self,
        raw: &R,
        index: usize,
        record: &mut Record,
        ordered: &mut Self::Ordered,
    ) -> Result<(), Stop<Self::Error>> {
        raw.decode(index, record).map_err(Stop::Read)?;
        self.count(record, ordered).map_err(Stop::Count)
    }

    /// How many records this counter has counted towards the limit of
    /// [`run_up_to`]. The number never goes down, and one record adds at most
    /// one to it. A counter that leaves it at zero is never stopped by a
    /// limit.
    fn counted(&self) -> u64 {
        0
    }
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
    /// See [`Threads::all_counting`].
    all_count: bool,
    /// See [`Threads::unpacking`]. In thousandths.
    unpacking: u16,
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
        all_count: false,
        unpacking: Self::A_THIRD,
    };

    /// The share of unpacking for an input that nothing is known of. Between
    /// what was measured for short reads of ancient DNA, 0.27, and for reads
    /// of 100 bases with many tags, 0.45 (`docs/decisions/0007-speed.md`).
    const A_THIRD: u16 = 333;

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

    /// The same threads, none of which unpacks: for an input that has no
    /// blocks for threads of their own to unpack, which is SAM text and CRAM
    /// ([`AlignmentFile::has_unpackers`](crate::source::AlignmentFile::has_unpackers)).
    /// The containers of a CRAM file are unpacked by the threads that count.
    /// The result of a run does not depend on it.
    #[must_use]
    pub const fn all_counting(self) -> Self {
        Self {
            all_count: true,
            ..self
        }
    }

    /// The same threads, divided for an input of which unpacking is this
    /// share of the work, between 0 and 1: with several threads, that share
    /// of them unpacks, and at least one does and at least one counts. The
    /// result of a run does not depend on it.
    ///
    /// [`RecordSizes::share_of_unpacking`](crate::source::RecordSizes::share_of_unpacking)
    /// estimates the share for a BAM file.
    #[must_use]
    pub fn unpacking(self, share: f64) -> Self {
        Self {
            unpacking: (share.clamp(0.0, 1.0) * 1000.0).round() as u16,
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
    /// The share of the threads that unpacking is of the work
    /// ([`Threads::unpacking`]), to the nearest whole thread, and one at
    /// least; one at least is left to count.
    pub const fn unpackers(self) -> usize {
        match self.total.get() {
            _ if self.all_count => 0,
            1 => 0,
            total => {
                let nearest = (total * self.unpacking as usize + 500) / 1000;
                if nearest < 1 {
                    1
                } else if nearest > total - 1 {
                    total - 1
                } else {
                    nearest
                }
            }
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

/// Decodes and counts the records of one batch. Gives what the counter put
/// aside for the batch, and how many of its records count towards a limit.
fn count_batch<R: RawRecords, C: Counter>(
    raw: &R,
    counter: &mut C,
    record: &mut Record,
) -> Result<(C::Ordered, u64), Stop<C::Error>> {
    let mut ordered = C::Ordered::default();
    let before = counter.counted();
    for index in 0..raw.len() {
        // Before anything else: a record that cannot be had stops the run,
        // wanted or not.
        raw.unpack(index).map_err(Stop::Read)?;
        if !counter.wants(raw, index) {
            continue;
        }
        counter.take(raw, index, record, &mut ordered)?;
    }
    let counted = counter.counted() - before;
    debug_assert!(counted <= raw.len() as u64, "a record counts once");
    Ok((ordered, counted))
}

/// The size of the next batch when at most `room` records may still be handed
/// out.
fn within(batch: BatchSize, room: u64) -> BatchSize {
    usize::try_from(room).map_or(batch, |room| batch.at_most(room))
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
    in_order: impl FnMut(C::Ordered),
) -> Result<Vec<C>, Stop<C::Error>>
where
    S: RecordSource + ?Sized,
    C: Counter,
{
    run_up_to(source, threads, None, counter, in_order)
}

/// [`run`], which stops after the record with which the counters have
/// [counted](Counter::counted) `most` records, if `most` is given. The input
/// is not read beyond that record, and the result is the one that [`run`]
/// gives for an input that ends with it.
///
/// # Panics
///
/// If a counter panics.
pub fn run_up_to<S, C>(
    source: &mut S,
    threads: Threads,
    most: Option<u64>,
    counter: impl Fn() -> C + Sync,
    mut in_order: impl FnMut(C::Ordered),
) -> Result<Vec<C>, Stop<C::Error>>
where
    S: RecordSource + ?Sized,
    C: Counter,
{
    let most = most.unwrap_or(u64::MAX);
    let workers = threads.workers();
    if workers == 0 {
        let mut only = counter();
        let mut record = Record::default();
        let mut raw = S::Raw::default();
        let mut counted = 0u64;
        while counted < most {
            // What was read before an error is counted first: an error in it
            // comes earlier in the input.
            let read = source.read_raw(&mut raw, within(threads.batch, most - counted));
            if !raw.is_empty() {
                let (ordered, of_batch) = count_batch(&raw, &mut only, &mut record)?;
                counted += of_batch;
                in_order(ordered);
            }
            if !read.map_err(Stop::Read)? {
                break;
            }
        }
        return Ok(vec![only]);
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
            // Records that can still be handed out without the limit being
            // passed, if every one of those that are out is counted.
            let room = most.saturating_sub(collected.counted + collected.out);
            if room == 0 {
                if collected.out == 0 {
                    break;
                }
                // Fails only if no worker is left, which a panic of theirs explains.
                match done.recv() {
                    Ok(result) => collected.take(result),
                    Err(_) => break,
                }
                continue;
            }
            let mut raw = collected.spare.pop().unwrap_or_default();
            let more = source
                .read_raw(&mut raw, within(threads.batch, room))
                .unwrap_or_else(|error| {
                    read_error = Some(error);
                    false
                });
            if !raw.is_empty() {
                collected.out += raw.len() as u64;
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

/// A batch that a worker is done with: its place in the input, what it gave
/// with the number of its records that count towards a limit, and its
/// buffers.
type Done<R, C> = (
    u64,
    Result<(<C as Counter>::Ordered, u64), Stop<<C as Counter>::Error>>,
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
            Ok((C::Ordered::default(), 0))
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
    /// Records of the batches that have not come back.
    out: u64,
    /// Records that count towards a limit, in the batches that have come back.
    counted: u64,
}

impl<'a, R: RawRecords, C: Counter, F: FnMut(C::Ordered)> Collected<'a, R, C, F> {
    fn new(in_order: &'a mut F) -> Self {
        Self {
            in_order,
            waiting: BTreeMap::new(),
            next: 0,
            error: None,
            spare: Vec::new(),
            out: 0,
            counted: 0,
        }
    }

    fn take(&mut self, (index, result, mut raw): Done<R, C>) {
        self.out -= raw.len() as u64;
        // Only the buffers are kept: there may be many spare batches.
        raw.release();
        self.spare.push(raw);
        match result {
            Ok((ordered, counted)) => {
                self.counted += counted;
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

        fn name(&self, index: usize) -> &[u8] {
            &self[index].name
        }

        fn decode(&self, index: usize, record: &mut Record) -> Result<(), ReadError> {
            record.clone_from(&self[index]);
            Ok(())
        }

        fn whole(&self, _: usize, _: &mut crate::sink::WholeRecord) -> Result<(), ReadError> {
            unimplemented!("the pool counts records")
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
        /// Records whose name ends with one of these digits are not wanted.
        unwanted: &'a [u8],
        /// A record counts towards a limit if its position is a multiple of
        /// this. With zero none does.
        every: u64,
        counted: u64,
    }

    impl<'a> Adder<'a> {
        fn new(fails_at: &'a [(u64, Duration)]) -> Self {
            Self {
                sum: 0,
                records: 0,
                fails_at,
                unwanted: &[],
                every: 0,
                counted: 0,
            }
        }
    }

    impl Counter for Adder<'_> {
        type Ordered = Vec<String>;
        type Error = u64;

        fn wants<R: RawRecords>(&mut self, raw: &R, index: usize) -> bool {
            let last = raw.name(index).last();
            last.is_none_or(|last| !self.unwanted.contains(last))
        }

        fn count(&mut self, record: &Record, names: &mut Vec<String>) -> Result<(), u64> {
            let position = record.position.expect("the list gives every record one");
            if let Some((_, wait)) = self.fails_at.iter().find(|(at, _)| *at == position) {
                thread::sleep(*wait);
                return Err(position);
            }
            self.sum += position;
            self.records += 1;
            if self.every > 0 && position.is_multiple_of(self.every) {
                self.counted += 1;
            }
            names.push(String::from_utf8(record.name.clone()).expect("a number"));
            Ok(())
        }

        fn counted(&self) -> u64 {
            self.counted
        }
    }

    type Outcome = Result<(u64, u64, Vec<String>, usize), Stop<u64>>;

    /// What a worker makes of one batch.
    type Batch = Result<(Vec<String>, u64), Stop<u64>>;

    /// One run: sum, number of records, the names in the order they were
    /// handed over, and the number of counters.
    fn outcome(mut list: List, threads: Threads, fails_at: &[(u64, Duration)]) -> Outcome {
        let mut names = Vec::new();
        let counters = run(
            &mut list,
            threads,
            || Adder::new(fails_at),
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
        let split = |total, share: Option<f64>| {
            let threads = match share {
                Some(share) => Threads::new(total).unpacking(share),
                None => Threads::new(total),
            };
            (threads.unpackers(), threads.workers())
        };
        // One thread does everything itself.
        for share in [None, Some(0.0), Some(0.5), Some(1.0)] {
            assert_eq!(split(1, share), (0, 0));
            assert_eq!(split(0, share), (0, 0));
            assert_eq!(split(2, share), (1, 1));
        }
        // Nothing known of the input: a third unpacks.
        assert_eq!(split(3, None), (1, 2));
        assert_eq!(split(4, None), (1, 3));
        assert_eq!(split(8, None), (3, 5));
        assert_eq!(split(16, None), (5, 11));
        // The shares that were measured, and the divisions that were the
        // fastest with them: short reads of ancient DNA,
        for (total, unpackers) in [(3, 1), (4, 1), (6, 2), (8, 2), (10, 3), (12, 3)] {
            assert_eq!(split(total, Some(0.27)), (unpackers, total - unpackers));
        }
        // and reads of 100 bases with many tags.
        for (total, unpackers) in [(3, 1), (4, 2), (5, 2), (6, 3), (10, 4), (12, 5), (16, 7)] {
            assert_eq!(split(total, Some(0.44)), (unpackers, total - unpackers));
        }
        // Whatever the share, both kinds of thread are there.
        for total in 2..=64 {
            for share in [-1.0, 0.0, 0.01, 0.3, 0.5, 0.99, 1.0, 7.0, f64::NAN] {
                let threads = Threads::new(total).unpacking(share);
                assert_eq!(threads.unpackers() + threads.workers(), total);
                assert!(threads.unpackers() >= 1 && threads.workers() >= 1);
            }
            assert_eq!(Threads::new(total).unpacking(0.0).unpackers(), 1);
            assert_eq!(Threads::new(total).unpacking(1.0).workers(), 1);
            let none = Threads::new(total).unpacking(0.9).all_counting();
            assert_eq!((none.unpackers(), none.workers()), (0, total));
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
                || Adder::new(&[(400, Duration::ZERO)]),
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
        let counter = work(&jobs, &to_reader, Adder::new(&fails_at), &failed);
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
            matches!(&results[1], (5, Ok((names, 0))) if names.is_empty()),
            "{results:?}"
        );
        assert!(
            matches!(&results[2], (7, Ok((names, 0))) if names.is_empty()),
            "{results:?}"
        );
        assert_eq!(counter.records, 5);
    }

    /// The names that a run with a limit hands over, and the records that
    /// were read from the input.
    fn up_to(
        count: usize,
        threads: Threads,
        most: Option<u64>,
        every: u64,
        fails_at: &[(u64, Duration)],
    ) -> Result<(Vec<String>, usize, u64), Stop<u64>> {
        let mut list = List::of(count);
        let mut names = Vec::new();
        let counters = run_up_to(
            &mut list,
            threads,
            most,
            || Adder {
                every,
                ..Adder::new(fails_at)
            },
            |batch: Vec<String>| names.extend(batch),
        )?;
        let counted = counters.iter().map(Counter::counted).sum();
        Ok((names, list.at, counted))
    }

    /// Every seventh record counts, the first one too. The run ends with the
    /// record that makes the limit, and the input is read no further.
    #[test]
    fn a_limit_ends_the_run_with_the_record_that_reaches_it() {
        let count = 3000usize;
        for threads in ways() {
            for most in [1u64, 2, 3, 64, 65, 300, 428] {
                let (names, read, counted) =
                    up_to(count, threads, Some(most), 7, &[]).expect("no error");
                let last = (most - 1) * 7;
                let expected: Vec<String> = (0..=last).map(|n| n.to_string()).collect();
                assert_eq!(names, expected, "{threads:?}, {most}");
                assert_eq!(read as u64, last + 1, "{threads:?}, {most}");
                assert_eq!(counted, most, "{threads:?}, {most}");
            }
        }
    }

    #[test]
    fn a_limit_that_is_not_reached_changes_nothing() {
        let count = 3000usize;
        let all: Vec<String> = (0..count).map(|n| n.to_string()).collect();
        for threads in ways() {
            // 429 records count. No limit, one that is not reached, and one
            // that no record counts towards.
            for (most, every) in [(None, 7), (Some(430), 7), (Some(u64::MAX), 7), (Some(5), 0)] {
                let (names, read, counted) =
                    up_to(count, threads, most, every, &[]).expect("no error");
                assert_eq!(names, all, "{threads:?}, {most:?}");
                assert_eq!(read, count, "{threads:?}, {most:?}");
                assert_eq!(counted, if every == 0 { 0 } else { 429 });
            }
            // The limit is reached with the last record but one: the last one
            // is not read.
            let (names, read, _) = up_to(2997, threads, Some(428), 7, &[]).expect("no error");
            assert_eq!((names.len(), read), (2990, 2990), "{threads:?}");
        }
    }

    #[test]
    fn with_a_limit_of_nothing_nothing_is_read() {
        for threads in ways() {
            let (names, read, counted) = up_to(100, threads, Some(0), 1, &[]).expect("no error");
            assert_eq!((names.len(), read, counted), (0, 0, 0), "{threads:?}");
        }
    }

    /// An error is found if it comes before the record that reaches the
    /// limit, and not if it comes after it.
    #[test]
    fn a_limit_hides_the_errors_behind_it_and_no_other() {
        for threads in ways() {
            // The limit is reached with record 693.
            let fails_at = [(600, Duration::from_millis(20)), (601, Duration::ZERO)];
            match up_to(3000, threads, Some(100), 7, &fails_at) {
                Err(Stop::Count(600)) => {}
                other => panic!("{threads:?}: {other:?}"),
            }
            let (names, read, _) =
                up_to(3000, threads, Some(100), 7, &[(694, Duration::ZERO)]).expect("no error");
            assert_eq!((names.len(), read), (694, 694), "{threads:?}");
            match up_to(3000, threads, Some(100), 7, &[(693, Duration::ZERO)]) {
                Err(Stop::Count(693)) => {}
                other => panic!("{threads:?}: {other:?}"),
            }
        }
    }

    #[test]
    fn a_record_that_is_not_wanted_is_not_counted() {
        for threads in ways() {
            let mut list = List::of(1000);
            let mut names = Vec::new();
            let counters = run(
                &mut list,
                threads,
                || Adder {
                    unwanted: b"37",
                    ..Adder::new(&[(33, Duration::ZERO), (707, Duration::ZERO)])
                },
                |batch: Vec<String>| names.extend(batch),
            )
            .unwrap_or_else(|_| panic!("{threads:?}: the records that fail are not wanted"));
            let expected: Vec<String> = (0..1000)
                .filter(|n| n % 10 != 3 && n % 10 != 7)
                .map(|n| n.to_string())
                .collect();
            assert_eq!(names, expected, "{threads:?}");
            let records: u64 = counters.iter().map(|counter| counter.records).sum();
            assert_eq!(records, 800, "{threads:?}");
        }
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
