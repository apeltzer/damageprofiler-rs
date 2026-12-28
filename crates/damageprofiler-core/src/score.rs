//! One pass that gives every read its PMD score ([`crate::pmd`]) and writes
//! the reads with it, a table of the scores, or both.

use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};

use crate::pass::{self, Batch, PassError, Skipped};
use crate::pmd::{Pmdtools, Score, Scorer, names_udg};
use crate::pool::{Counter, Stop, Threads};
use crate::python_format;
use crate::record::Record;
use crate::reference::ReferenceProvider;
use crate::resolve::{Origin, ReferenceResolver};
use crate::sink::{AlignmentWriter, WholeRecord, sam_line};
use crate::source::{Header, RawRecords, RecordSource};
use crate::tags::Tags;

/// The name of the tag that holds the score, as PMDtools has it.
pub const TAG: [u8; 2] = *b"DS";

/// The first line of the table.
pub const COLUMNS: &str = "read\tflag\treference\tposition\tscore\tsites\n";

/// Which rules find the bases of a read that tell something.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Rules {
    /// Those of this tool, as `profile` counts them.
    #[default]
    Native,
    /// Those of PMDtools 0.60, slips included.
    Pmdtools,
}

/// What a run does with the reads.
#[derive(Clone, Debug)]
pub struct Settings {
    /// How a score is computed.
    pub scorer: Scorer,
    /// Whose rules are followed.
    pub rules: Rules,
    /// Reads with a lower score are not written, nor are those without one.
    pub at_least: Option<f64>,
    /// Reads with this score or a higher one are not written, nor are those
    /// without one.
    pub below: Option<f64>,
    /// Whether reads are written with their score in the tag [`TAG`].
    pub tag: bool,
}

impl Settings {
    /// Whether a read with this score is written.
    fn keeps(&self, score: Option<Score>) -> bool {
        match score {
            Some(score) => {
                self.at_least.is_none_or(|least| score.value >= least)
                    && self.below.is_none_or(|most| score.value < most)
            }
            None => self.at_least.is_none() && self.below.is_none(),
        }
    }
}

/// What a run did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Totals {
    /// Records read.
    pub records: u64,
    /// Those that are written, if any are.
    pub kept: u64,
    /// Reads without a score by reason, in the order of [`Skipped::ALL`].
    pub unscored: [u64; Skipped::ALL.len()],
    /// Reads whose `MD` tag gives other bases than the reference.
    pub md_differs: u64,
}

impl Totals {
    /// Reads with a score.
    pub fn scored(&self) -> u64 {
        self.records - self.unscored.iter().sum::<u64>()
    }

    fn add(&mut self, other: &Self) {
        self.records += other.records;
        self.kept += other.kept;
        for (mine, theirs) in self.unscored.iter_mut().zip(other.unscored) {
            *mine += theirs;
        }
        self.md_differs += other.md_differs;
    }
}

struct ScoreCounter<'a> {
    settings: &'a Settings,
    header: &'a Header,
    references: &'a [Vec<u8>],
    resolver: ReferenceResolver<'a>,
    pmdtools: Pmdtools,
    /// Whether reads are written, and whether the table is.
    writes: bool,
    lists: bool,
    /// Set when nothing more can be written.
    stop: &'a AtomicBool,
    totals: Totals,
    line: Vec<u8>,
}

/// The `MD` tag among the optional fields, if it is a text.
fn md_of(tags: &Tags) -> Option<&[u8]> {
    tags.iter()
        .find(|(name, kind, _)| name == b"MD" && *kind == b'Z')
        .and_then(|(_, _, value)| value.strip_suffix(b"\0"))
}

impl ScoreCounter<'_> {
    fn native(&mut self, record: &Record) -> Result<Result<Score, Skipped>, PassError> {
        let (aligned, origin) = match pass::bases_under(&mut self.resolver, record)? {
            Ok(found) => found,
            Err(reason) => return Ok(Err(reason)),
        };
        if origin == (Origin::ReferenceOverMd { differs: true }) {
            self.totals.md_differs += 1;
        }
        match self.settings.scorer.score(record, &aligned) {
            Ok(score) => Ok(score.ok_or(Skipped::NoQualities)),
            Err(source) => Err(PassError::Record {
                read: record.to_string(),
                source,
            }),
        }
    }

    fn pmdtools(&mut self, whole: &WholeRecord) -> Result<Score, Skipped> {
        self.line.clear();
        sam_line(whole, self.references, &mut self.line);
        md_of(&whole.tags)
            .and_then(|md| {
                let udg = names_udg(&self.line);
                self.pmdtools
                    .score(&self.settings.scorer, &whole.record, md, udg)
            })
            .ok_or(Skipped::Pmdtools)
    }

    /// Counts a read with its score, adds its line to the table, and says
    /// whether it is to be written.
    fn note(
        &mut self,
        record: &Record,
        score: Result<Score, Skipped>,
        lines: &mut Vec<u8>,
    ) -> bool {
        self.totals.records += 1;
        if let Err(reason) = score {
            self.totals.unscored[reason as usize] += 1;
        }
        let score = score.ok();
        if self.lists {
            let name = if record.name.is_empty() {
                b"*"
            } else {
                &record.name[..]
            };
            lines.extend_from_slice(name);
            lines.extend_from_slice(format!("\t{}\t", record.flags.0).as_bytes());
            let reference = self.header.reference(record.reference_id);
            lines.extend_from_slice(reference.map_or(b"*", |reference| &reference.name[..]));
            let position = record.position.map_or(0, |position| position + 1);
            let text = match score {
                Some(score) => format!("\t{position}\t{}\t{}\n", text(score), score.sites),
                None => format!("\t{position}\tNA\tNA\n"),
            };
            lines.extend_from_slice(text.as_bytes());
        }
        let kept = self.settings.keeps(score);
        self.totals.kept += u64::from(kept);
        kept
    }
}

/// A score as PMDtools writes it: rounded to three decimals by Python.
fn text(score: Score) -> String {
    python_format::round(score.value, 3)
}

impl ScoreCounter<'_> {
    /// Decodes a record, hands it to `first`, and scores it.
    fn take_after<R: RawRecords, E: From<PassError>>(
        &mut self,
        raw: &R,
        index: usize,
        record: &mut Record,
        batch: &mut Batch,
        first: impl FnOnce(&Record) -> Result<(), E>,
    ) -> Result<(), Stop<E>> {
        let failed = |error: PassError| Stop::Count(E::from(error));
        if self.stop.load(Ordering::Relaxed) {
            return Err(failed(PassError::Stopped));
        }
        let pmdtools = self.settings.rules == Rules::Pmdtools;
        if !self.writes && !pmdtools {
            raw.decode(index, record).map_err(Stop::Read)?;
            first(record).map_err(Stop::Count)?;
            let score = self.native(record).map_err(failed)?;
            self.note(record, score, &mut batch.lines);
            return Ok(());
        }
        let mut whole = WholeRecord::default();
        raw.whole(index, &mut whole).map_err(Stop::Read)?;
        first(&whole.record).map_err(Stop::Count)?;
        let score = if pmdtools {
            self.pmdtools(&whole)
        } else {
            self.native(&whole.record).map_err(failed)?
        };
        if self.note(&whole.record, score, &mut batch.lines) && self.writes {
            if self.settings.tag {
                match score {
                    Ok(score) => whole.tags.set_text(TAG, text(score).as_bytes()),
                    // One of an earlier run would pass for one of this.
                    Err(_) => whole.tags.remove(TAG),
                }
            }
            batch.reads.push(whole);
        }
        Ok(())
    }
}

/// A counter of something else that sees every record before it is scored.
struct Beside<'a, C> {
    other: C,
    score: ScoreCounter<'a>,
}

impl<C: Counter<Error: From<PassError>>> Counter for Beside<'_, C> {
    type Ordered = (C::Ordered, Batch);
    type Error = C::Error;

    fn count(&mut self, _: &Record, _: &mut Self::Ordered) -> Result<(), C::Error> {
        unreachable!("every record is taken from its batch")
    }

    fn take<R: RawRecords>(
        &mut self,
        raw: &R,
        index: usize,
        record: &mut Record,
        (ordered, batch): &mut Self::Ordered,
    ) -> Result<(), Stop<C::Error>> {
        // Every record is scored, whether the other counter wants it or not.
        let wanted = self.other.wants(raw, index);
        let other = &mut self.other;
        self.score.take_after(raw, index, record, batch, |record| {
            if wanted {
                other.count(record, ordered)
            } else {
                Ok(())
            }
        })
    }
}

/// What to score, and where to.
///
/// The optional fields of the reads have to be kept
/// ([`AlignmentFile::keep_tags`](crate::source::AlignmentFile::keep_tags))
/// unless only the table is written by the native rules.
pub struct Work<'a> {
    /// How the reads are scored, and which are written.
    pub settings: &'a Settings,
    /// Where the reads go that the settings keep.
    pub reads: Option<AlignmentWriter>,
    /// Where a line for each read goes.
    pub table: Option<&'a mut dyn Write>,
}

/// Scores the reads of `source`, and writes them and the table. Both are
/// finished.
pub fn score<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    work: Work<'_>,
    threads: Threads,
) -> Result<Totals, PassError> {
    /// Counts nothing.
    struct Nothing;
    impl Counter for Nothing {
        type Ordered = ();
        type Error = PassError;

        fn count(&mut self, _: &Record, (): &mut ()) -> Result<(), PassError> {
            Ok(())
        }
    }
    score_beside(source, reference, work, threads, || Nothing, |()| ()).map(|(_, totals)| totals)
}

/// [`score`] in one pass with other counters, which see each record that they
/// want before it is scored. `in_order` and the counters that come back are
/// those of [`pool::run`](crate::pool::run).
pub(crate) fn score_beside<S, C>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    work: Work<'_>,
    threads: Threads,
    other: impl Fn() -> C + Sync,
    mut in_order: impl FnMut(C::Ordered),
) -> Result<(Vec<C>, Totals), C::Error>
where
    S: RecordSource + ?Sized,
    C: Counter<Error: From<PassError>>,
{
    let Work {
        settings,
        reads,
        mut table,
    } = work;
    let header = source.header().clone();
    let references: Vec<Vec<u8>> = header
        .references
        .iter()
        .map(|reference| reference.name.clone())
        .collect();
    let stop = AtomicBool::new(false);
    let (writes, lists) = (reads.is_some(), table.is_some());
    if let Some(table) = &mut table {
        table
            .write_all(COLUMNS.as_bytes())
            .map_err(PassError::Table)?;
    }
    let counters = pass::run_beside(
        source,
        threads,
        reads,
        table,
        &stop,
        || Beside {
            other: other(),
            score: ScoreCounter {
                settings,
                header: &header,
                references: &references,
                resolver: ReferenceResolver::new(&header, reference),
                pmdtools: Pmdtools::default(),
                writes,
                lists,
                stop: &stop,
                totals: Totals::default(),
                line: Vec::new(),
            },
        },
        |(ordered, batch)| {
            in_order(ordered);
            batch
        },
    )?;
    let mut totals = Totals::default();
    let others = counters
        .into_iter()
        .map(|counter| {
            totals.add(&counter.score.totals);
            counter.other
        })
        .collect();
    Ok((others, totals))
}

#[cfg(test)]
mod tests {
    use std::io;

    use std::num::NonZero;

    use super::*;
    use crate::filter::ReadFilter;
    use crate::grouping::By;
    use crate::library::Library;
    use crate::profile::{Emit, Window, count_and_score};
    use crate::sampling::Sampling;
    use crate::sink::Format;
    use crate::source::{AlignmentFile, BatchSize};

    fn settings(at_least: Option<f64>, below: Option<f64>) -> Settings {
        Settings {
            scorer: Scorer::new(Library::default(), 0),
            rules: Rules::Native,
            at_least,
            below,
            tag: true,
        }
    }

    #[test]
    fn a_threshold_belongs_to_the_reads_above_it() {
        let three = Some(Score {
            value: 3.0,
            sites: 1,
        });
        assert!(settings(Some(3.0), None).keeps(three));
        assert!(!settings(None, Some(3.0)).keeps(three));
        assert!(settings(None, Some(3.001)).keeps(three));
        assert!(!settings(Some(3.001), None).keeps(three));
        // A read without a score passes neither.
        assert!(settings(None, None).keeps(None));
        assert!(!settings(Some(-1e9), None).keeps(None));
        assert!(!settings(None, Some(1e9)).keeps(None));
    }

    /// Takes the first writes and fails at every later one.
    struct Full {
        room: usize,
        refused: usize,
    }

    impl Write for Full {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            if self.room == 0 {
                self.refused += 1;
                // Time for the other threads to finish batches that come later.
                std::thread::sleep(std::time::Duration::from_millis(50));
                return Err(io::Error::other("no space left"));
            }
            self.room -= 1;
            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// Takes everything, and fails at the end.
    struct Unfinished;
    impl Write for Unfinished {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Err(io::Error::other("no space left"))
        }
    }

    /// What is still in a buffer at the end can fail as well.
    #[test]
    fn a_table_that_cannot_be_finished_is_an_error() {
        let sam: &[u8] = b"@SQ\tSN:a\tLN:9\n";
        let mut input = AlignmentFile::from_reader(sam).expect("a header");
        let settings = settings(None, None);
        let table: Option<&mut dyn Write> = Some(&mut Unfinished);
        let work = Work {
            settings: &settings,
            reads: None,
            table,
        };
        let error = score(&mut input, None, work, Threads::ONE).expect_err("nothing is written");
        assert_eq!(error.to_string(), "cannot write the table: no space left");
    }

    /// The run ends soon after, with the reason, and not at the end of a
    /// large input.
    #[test]
    fn a_table_that_cannot_be_written_ends_the_run() {
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/simulated.sam"
        );
        for threads in [1, 4] {
            let mut input = AlignmentFile::open(path).expect("the fixture");
            let mut table = Full {
                room: 3,
                refused: 0,
            };
            let threads = Threads::new(threads).with_batch(BatchSize::of_records(10));
            let settings = settings(None, None);
            let work = Work {
                settings: &settings,
                reads: None,
                table: Some(&mut table),
            };
            let result = score(&mut input, None, work, threads);
            let error = result.expect_err("the table is full");
            assert_eq!(error.to_string(), "cannot write the table: no space left");
            assert_eq!(table.refused, 1, "nothing is tried after that");
            if threads.total() == 1 {
                let left = input.read_record(&mut Record::default());
                assert!(left.expect("a record"), "the input is not read to its end");
            }
        }
    }

    /// The last block is written when all reads are there, and a disk can be
    /// full then too.
    #[test]
    fn reads_that_cannot_be_finished_are_an_error() {
        let sam: &[u8] = b"@SQ\tSN:one\tLN:100\nr\t0\tone\t1\t9\t4M\t*\t0\t0\tACGT\tIIII\tMD:Z:4\n";
        let mut input = AlignmentFile::from_reader(sam).expect("a header");
        input.keep_tags();
        let settings = settings(None, None);
        let header = input.header_text();
        let reads = AlignmentWriter::new(Box::new(Unfinished), Format::Sam, &header, None, 0);
        let work = Work {
            settings: &settings,
            reads: Some(reads.expect("a writer")),
            table: None,
        };
        let error = score(&mut input, None, work, Threads::ONE).expect_err("no end");
        assert!(error.to_string().contains("no space left"), "{error}");
    }

    /// A limit would leave reads without a score, so it is a mistake of the caller.
    #[test]
    #[should_panic(expected = "every read is scored")]
    fn scores_and_a_limit_do_not_go_together() {
        let mut input = AlignmentFile::open(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/simulated.sam"
        ))
        .expect("the fixture");
        let settings = settings(None, None);
        let work = Work {
            settings: &settings,
            reads: None,
            table: None,
        };
        let sampling = Sampling {
            subsample: None,
            max_reads: NonZero::new(5),
        };
        let _ = count_and_score(
            &mut input,
            None,
            Window::new(25, 0),
            &By::default(),
            &sampling,
            None,
            None,
            &ReadFilter::DEFAULT,
            Emit::NONE,
            Some(work),
            Threads::ONE,
        );
    }
}
