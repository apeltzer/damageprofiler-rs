//! One pass that gives every read its PMD score ([`crate::pmd`]) and writes
//! the reads with it, a table of the scores, or both.

use std::fmt;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};

use crate::pmd::{Pmdtools, Score, Scorer, names_udg};
use crate::pool::{self, Counter, Stop, Threads};
use crate::python_format;
use crate::record::Record;
use crate::reference::{ReferenceError, ReferenceProvider};
use crate::resolve::{Origin, ReferenceResolver, ResolveError};
use crate::sink::{AlignmentWriter, WholeRecord, WriteError, sam_line};
use crate::source::{Header, RawRecords, ReadError, RecordSource};
use crate::tags::Tags;
use crate::view::WalkError;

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

/// Why a read has no score.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Unscored {
    /// It is not mapped.
    Unmapped,
    /// It has no bases or no CIGAR string.
    NoAlignment,
    /// It has no base qualities.
    NoQualities,
    /// Its `MD` tag does not fit it, and there is no reference.
    MdUnusable,
    /// It runs past the end of its reference sequence.
    PastReferenceEnd,
    /// It is not placed on a reference sequence of the header.
    Unplaced,
    /// PMDtools 0.60 leaves it out, or ends with an error at it.
    Pmdtools,
}

impl Unscored {
    /// All reasons.
    pub const ALL: [Self; 7] = [
        Self::Unmapped,
        Self::NoAlignment,
        Self::NoQualities,
        Self::MdUnusable,
        Self::PastReferenceEnd,
        Self::Unplaced,
        Self::Pmdtools,
    ];
}

impl fmt::Display for Unscored {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unmapped => "not mapped",
            Self::NoAlignment => "no bases or no CIGAR string",
            Self::NoQualities => "no base qualities",
            Self::MdUnusable => "an MD tag that does not fit the read",
            Self::PastReferenceEnd => "past the end of the reference sequence",
            Self::Unplaced => "not placed on a reference sequence",
            Self::Pmdtools => {
                "left out by PMDtools: no MD tag or one that does not fit, hard clips, padding, \
                 skipped regions, or fewer than two base qualities"
            }
        })
    }
}

/// What a run did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Totals {
    /// Records read.
    pub records: u64,
    /// Those that are written, if any are.
    pub kept: u64,
    /// Reads without a score by reason, in the order of [`Unscored::ALL`].
    pub unscored: [u64; Unscored::ALL.len()],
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

/// Why a run stopped.
#[derive(Debug, thiserror::Error)]
pub enum ScoreError {
    /// The input could not be read.
    #[error(transparent)]
    Read(#[from] ReadError),
    /// A read has no `MD` tag and no reference was given.
    #[error("read {0}: it has no MD tag; give the reference the reads were aligned to")]
    NoMd(String),
    /// The reference could not be read, or lacks the sequence of a read.
    #[error("read {read}: {source}")]
    Reference {
        /// The name of the read.
        read: String,
        /// What went wrong.
        #[source]
        source: ReferenceError,
    },
    /// A record contradicts itself.
    #[error("read {read}: {source}")]
    Record {
        /// The name of the read.
        read: String,
        /// What went wrong.
        #[source]
        source: WalkError,
    },
    /// The reads could not be written.
    #[error(transparent)]
    Write(#[from] WriteError),
    /// The table could not be written.
    #[error("cannot write the table: {0}")]
    Table(io::Error),
    /// Writing failed; the reason is with the writer.
    #[error("writing failed")]
    Stopped,
}

/// What a batch gives: the reads to write and the lines of the table.
#[derive(Default)]
struct Batch {
    reads: Vec<WholeRecord>,
    lines: Vec<u8>,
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
    fn native(&mut self, record: &Record) -> Result<Result<Score, Unscored>, ScoreError> {
        let read = || record.to_string();
        if record.flags.is_unmapped() {
            return Ok(Err(Unscored::Unmapped));
        }
        if record.sequence.is_empty() || record.cigar.is_empty() {
            return Ok(Err(Unscored::NoAlignment));
        }
        if record.qualities.is_empty() {
            return Ok(Err(Unscored::NoQualities));
        }
        let (aligned, origin) = match self.resolver.native(record) {
            Ok(resolved) => resolved,
            Err(ResolveError::NoMd) => return Err(ScoreError::NoMd(read())),
            Err(ResolveError::Md(_) | ResolveError::Unusable { .. }) => {
                return Ok(Err(Unscored::MdUnusable));
            }
            Err(ResolveError::PastTheEnd { .. }) => return Ok(Err(Unscored::PastReferenceEnd)),
            Err(ResolveError::Unplaced) => return Ok(Err(Unscored::Unplaced)),
            Err(ResolveError::Reference(source)) => {
                let read = read();
                return Err(ScoreError::Reference { read, source });
            }
        };
        if origin == (Origin::ReferenceOverMd { differs: true }) {
            self.totals.md_differs += 1;
        }
        match self.settings.scorer.score(record, &aligned) {
            Ok(score) => Ok(score.ok_or(Unscored::NoQualities)),
            Err(source) => {
                let read = read();
                Err(ScoreError::Record { read, source })
            }
        }
    }

    fn pmdtools(&mut self, whole: &WholeRecord) -> Result<Score, Unscored> {
        self.line.clear();
        sam_line(whole, self.references, &mut self.line);
        md_of(&whole.tags)
            .and_then(|md| {
                let udg = names_udg(&self.line);
                self.pmdtools
                    .score(&self.settings.scorer, &whole.record, md, udg)
            })
            .ok_or(Unscored::Pmdtools)
    }

    /// Counts a read with its score, adds its line to the table, and says
    /// whether it is to be written.
    fn note(
        &mut self,
        record: &Record,
        score: Result<Score, Unscored>,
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

impl Counter for ScoreCounter<'_> {
    type Ordered = Batch;
    type Error = ScoreError;

    /// Where only the table is written and the optional fields are not needed.
    fn count(&mut self, record: &Record, batch: &mut Batch) -> Result<(), ScoreError> {
        let score = self.native(record)?;
        self.note(record, score, &mut batch.lines);
        Ok(())
    }

    fn take<R: RawRecords>(
        &mut self,
        raw: &R,
        index: usize,
        record: &mut Record,
        batch: &mut Batch,
    ) -> Result<(), Stop<ScoreError>> {
        if self.stop.load(Ordering::Relaxed) {
            return Err(Stop::Count(ScoreError::Stopped));
        }
        let pmdtools = self.settings.rules == Rules::Pmdtools;
        if !self.writes && !pmdtools {
            raw.decode(index, record).map_err(Stop::Read)?;
            return self.count(record, batch).map_err(Stop::Count);
        }
        let mut whole = WholeRecord::default();
        raw.whole(index, &mut whole).map_err(Stop::Read)?;
        let score = if pmdtools {
            self.pmdtools(&whole)
        } else {
            self.native(&whole.record).map_err(Stop::Count)?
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

/// Scores the reads of `source`, and writes those that the settings keep to
/// `reads` and a line for each read to `table`. Both are finished.
///
/// The optional fields of the reads have to be kept
/// ([`AlignmentFile::keep_tags`](crate::source::AlignmentFile::keep_tags))
/// unless only the table is written by the native rules.
pub fn score<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    settings: &Settings,
    threads: Threads,
    mut reads: Option<AlignmentWriter>,
    mut table: Option<&mut dyn Write>,
) -> Result<Totals, ScoreError> {
    let header = source.header().clone();
    let references: Vec<Vec<u8>> = header
        .references
        .iter()
        .map(|reference| reference.name.clone())
        .collect();
    let stop = AtomicBool::new(false);
    let (writes, lists) = (reads.is_some(), table.is_some());
    let mut failed = None;
    if let Some(table) = &mut table {
        table
            .write_all(COLUMNS.as_bytes())
            .map_err(ScoreError::Table)?;
    }
    let counters = pool::run(
        source,
        threads,
        || ScoreCounter {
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
        |batch: Batch| {
            if failed.is_some() {
                return;
            }
            let written = match &mut table {
                Some(table) => table.write_all(&batch.lines).map_err(ScoreError::Table),
                None => Ok(()),
            }
            .and_then(|()| match &mut reads {
                Some(writer) => batch
                    .reads
                    .iter()
                    .try_for_each(|read| writer.write(read))
                    .map_err(ScoreError::Write),
                None => Ok(()),
            });
            if let Err(error) = written {
                stop.store(true, Ordering::Relaxed);
                failed = Some(error);
            }
        },
    );
    if let Some(error) = failed {
        return Err(error);
    }
    let counters = counters.map_err(|stop| match stop {
        Stop::Read(error) => ScoreError::Read(error),
        Stop::Count(error) => error,
    })?;
    if let Some(writer) = reads {
        writer.finish()?;
    }
    if let Some(table) = table {
        table.flush().map_err(ScoreError::Table)?;
    }
    let mut totals = Totals::default();
    for counter in &counters {
        totals.add(&counter.totals);
    }
    Ok(totals)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::library::Library;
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
            let result = score(&mut input, None, &settings, threads, None, Some(&mut table));
            let error = result.expect_err("the table is full");
            assert_eq!(error.to_string(), "cannot write the table: no space left");
            assert_eq!(table.refused, 1, "nothing is tried after that");
            if threads.total() == 1 {
                let left = input.read_record(&mut Record::default());
                assert!(left.expect("a record"), "the input is not read to its end");
            }
        }
    }
}
