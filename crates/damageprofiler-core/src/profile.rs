//! The native profile: what the `profile` command counts and writes.
//!
//! [`count`] sends every read that passes the filters through the
//! [`NativeView`] into a [`Tally`]. [`Profile`] then writes the tables and the
//! summary file. Nothing here follows an original tool: positions, filters and
//! file formats are this tool's own, and where they differ from DamageProfiler
//! 1.1 the difference is an entry of `docs/deviations.md`.
//!
//! # Which reads are counted
//!
//! Unmapped, secondary, supplementary, QC-fail and duplicate reads are left
//! out (PLAN.md, OP-08). Of the others, a read is skipped and reported when no
//! reference bases can be found for it:
//!
//! * its `MD` tag contradicts its CIGAR or its sequence and no reference was
//!   given (D-17);
//! * it has no usable `MD` tag and runs past the end of its reference sequence,
//!   or is not placed on one (D-18).
//!
//! A read without any `MD` tag when no reference was given stops the run: that
//! is a property of the file, not of one read, and the remedy is to give the
//! reference.
//!
//! # The files
//!
//! Positions are written 1-based: position 1 is the terminal base of the
//! molecule at that end. All tables carry a `stratum` column, which is `all`
//! until reads can be grouped (milestone M2).

use std::fmt::Write as _;
use std::io;
use std::path::Path;

use serde_json::{Map, Value, json};

use crate::counts::{End, Symbol};
use crate::pool::{self, Counter, Stop, Threads};
use crate::record::{Flags, Record, Strand};
use crate::reference::{ReferenceError, ReferenceProvider};
use crate::resolve::{Origin, ReferenceResolver, ResolveError};
use crate::source::{ReadError, RecordSource};
use crate::statistics::Summary;
use crate::tally::{Accumulator, Tally};
use crate::view::{AlignmentView, Context, NativeView, WalkError};

/// Positions counted from each end unless the caller says otherwise.
pub const DEFAULT_WINDOW: u32 = 25;

/// Version of the layout of `damageprofiler-rs.json`. It stays below 1 and may
/// change without notice until the schema is published (milestone M3).
pub const FORMAT_VERSION: &str = "0.1";

/// Name of the one stratum there is until reads can be grouped.
pub const ALL: &str = "all";

/// The files of a profile, in the order they are written.
pub const FILES: [&str; 6] = [
    "damageprofiler-rs.json",
    "counts.tsv",
    "frequencies.tsv",
    "lengths.tsv",
    "edit_distance.tsv",
    "composition.tsv",
];

/// The flags that keep a read out of the counts, with the names they have in
/// the summary file. A read with several of them is counted under the first.
pub const EXCLUDED_FLAGS: [(&str, u16); 5] = [
    ("unmapped", Flags::UNMAPPED),
    ("secondary", Flags::SECONDARY),
    ("supplementary", Flags::SUPPLEMENTARY),
    ("qc_fail", Flags::QC_FAIL),
    ("duplicate", Flags::DUPLICATE),
];

/// How many skipped reads are kept by name for the user to look at.
const EXAMPLES: usize = 10;

/// Why a read that passed the filters was not counted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SkipReason {
    /// The `MD` tag is unusable and there is no reference to take the bases from.
    MdUnusable,
    /// The alignment runs past the end of its reference sequence.
    PastReferenceEnd,
    /// The read is flagged as mapped but is not placed on a reference sequence
    /// of the header, and it has no usable `MD` tag.
    Unplaced,
}

impl SkipReason {
    /// All reasons, in the order of the summary file.
    pub const ALL: [Self; 3] = [Self::MdUnusable, Self::PastReferenceEnd, Self::Unplaced];

    /// The name of the reason in the summary file.
    pub const fn name(self) -> &'static str {
        match self {
            Self::MdUnusable => "md_unusable",
            Self::PastReferenceEnd => "past_reference_end",
            Self::Unplaced => "unplaced",
        }
    }
}

/// Why counting stopped.
#[derive(Debug, thiserror::Error)]
pub enum ProfileError {
    /// The input could not be read.
    #[error(transparent)]
    Read(#[from] ReadError),
    /// A read has no `MD` tag and no reference was given.
    #[error("read {read}: it has no MD tag; give the reference the reads were aligned to")]
    NoMd {
        /// The read, as a line for the user.
        read: String,
    },
    /// The reference could not be read, or lacks the sequence of a read.
    #[error("read {read}: {source}")]
    Reference {
        /// The read, as a line for the user.
        read: String,
        /// What went wrong.
        #[source]
        source: ReferenceError,
    },
    /// A record contradicts itself.
    #[error("read {read}: {source}")]
    Record {
        /// The read, as a line for the user.
        read: String,
        /// What is wrong with it.
        #[source]
        source: WalkError,
    },
}

/// What was counted in one input, and what was left out.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Profile {
    /// The counters of the reads that were used.
    pub tally: Tally,
    /// Records in the input.
    pub records: u64,
    /// Reads left out for a flag, in the order of [`EXCLUDED_FLAGS`].
    pub filtered: [u64; 5],
    /// Reads skipped for want of reference bases, in the order of
    /// [`SkipReason::ALL`].
    pub skipped: [u64; 3],
    /// The first skipped reads, each with what was wrong.
    pub skipped_examples: Vec<String>,
    /// Reads with an unusable `MD` tag whose bases came from the reference.
    pub md_replaced: u64,
}

impl Profile {
    fn new(window: u32) -> Self {
        Self {
            tally: Tally::native(window),
            records: 0,
            filtered: [0; 5],
            skipped: [0; 3],
            skipped_examples: Vec::new(),
            md_replaced: 0,
        }
    }

    /// Adds what another thread has counted.
    fn add(&mut self, other: &Self) {
        self.tally.merge(&other.tally);
        self.records += other.records;
        for (mine, theirs) in self.filtered.iter_mut().zip(other.filtered) {
            *mine += theirs;
        }
        for (mine, theirs) in self.skipped.iter_mut().zip(other.skipped) {
            *mine += theirs;
        }
        self.md_replaced += other.md_replaced;
    }

    /// Number of reads that were counted.
    pub const fn used(&self) -> u64 {
        self.tally.reads
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.tally.counts.window()
    }
}

/// Counts for the profile on one thread.
struct ProfileCounter<'a> {
    resolver: ReferenceResolver<'a>,
    /// The sums of this thread. Its list of examples stays empty.
    sums: Profile,
}

impl ProfileCounter<'_> {
    fn skip(
        &mut self,
        reason: SkipReason,
        record: &Record,
        why: &dyn std::fmt::Display,
        examples: &mut Vec<String>,
    ) {
        self.sums.skipped[reason as usize] += 1;
        // No batch can add more to the list than the list takes.
        if examples.len() < EXAMPLES {
            examples.push(format!("{record}: {why}"));
        }
    }
}

impl Counter for ProfileCounter<'_> {
    /// The skipped reads of the batch, for the examples.
    type Ordered = Vec<String>;
    type Error = ProfileError;

    fn count(&mut self, record: &Record, examples: &mut Vec<String>) -> Result<(), ProfileError> {
        self.sums.records += 1;
        for (index, (_, flag)) in EXCLUDED_FLAGS.iter().enumerate() {
            if record.flags.has(*flag) {
                self.sums.filtered[index] += 1;
                return Ok(());
            }
        }
        let read = || record.to_string();
        match self.resolver.native(record) {
            Ok((aligned, origin)) => {
                NativeView
                    .walk(record, &aligned, &mut self.sums.tally)
                    .map_err(|source| ProfileError::Record {
                        read: read(),
                        source,
                    })?;
                if matches!(origin, Origin::ReferenceAfterMd(_)) {
                    self.sums.md_replaced += 1;
                }
            }
            Err(ResolveError::NoMd) => return Err(ProfileError::NoMd { read: read() }),
            Err(error @ (ResolveError::Md(_) | ResolveError::Unusable { .. })) => {
                self.skip(SkipReason::MdUnusable, record, &error, examples);
            }
            Err(error @ ResolveError::PastTheEnd { .. }) => {
                self.skip(SkipReason::PastReferenceEnd, record, &error, examples);
            }
            Err(error @ ResolveError::Unplaced) => {
                self.skip(SkipReason::Unplaced, record, &error, examples);
            }
            Err(ResolveError::Reference(source)) => {
                return Err(ProfileError::Reference {
                    read: read(),
                    source,
                });
            }
        }
        Ok(())
    }
}

/// Counts the reads of `source` for the `profile` command on the calling
/// thread. See [`count_with`].
pub fn count<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: u32,
) -> Result<Profile, ProfileError> {
    count_with(source, reference, window, Threads::ONE)
}

/// Counts the reads of `source` for the `profile` command.
///
/// `window` is the number of positions counted from each end. The result does
/// not depend on `threads` ([`pool`]).
pub fn count_with<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: u32,
    threads: Threads,
) -> Result<Profile, ProfileError> {
    let header = source.header().clone();
    let mut profile = Profile::new(window);
    let mut examples = Vec::new();
    let counters = pool::run(
        source,
        threads,
        || ProfileCounter {
            resolver: ReferenceResolver::new(&header, reference),
            sums: Profile::new(window),
        },
        |batch: Vec<String>| {
            let room = EXAMPLES - examples.len();
            examples.extend(batch.into_iter().take(room));
        },
    )
    .map_err(|stop| match stop {
        Stop::Read(error) => ProfileError::Read(error),
        Stop::Count(error) => error,
    })?;
    for counter in &counters {
        profile.add(&counter.sums);
    }
    profile.skipped_examples = examples;
    Ok(profile)
}

/// What a [`Profile`] is written with: the facts about the run that are not
/// in the counters.
#[derive(Clone, Copy, Debug)]
pub struct ProfileReport<'a> {
    /// The counted input.
    pub profile: &'a Profile,
    /// The input file as the user named it.
    pub input: &'a str,
    /// The reference file as the user named it, if one was given.
    pub reference: Option<&'a str>,
    /// Version of the tool.
    pub version: &'a str,
}

const STRANDS: [(Strand, char); 2] = [(Strand::Forward, '+'), (Strand::Reverse, '-')];
const ENDS: [(End, &str); 2] = [(End::Five, "5p"), (End::Three, "3p")];
const READ_BASES: [Symbol; 5] = [Symbol::A, Symbol::C, Symbol::G, Symbol::T, Symbol::Other];

/// The twelve substitutions, by reference base and then read base.
fn substitutions() -> impl Iterator<Item = (Symbol, Symbol)> {
    Symbol::BASES.into_iter().flat_map(|reference| {
        Symbol::BASES
            .into_iter()
            .filter(move |&read| read != reference)
            .map(move |read| (reference, read))
    })
}

impl ProfileReport<'_> {
    fn window(&self) -> u32 {
        self.profile.window()
    }

    /// How often `reference` faced `read` at a position, both strands together.
    fn pair(&self, end: End, position: u32, reference: Symbol, read: Symbol) -> u64 {
        STRANDS
            .iter()
            .map(|&(strand, _)| {
                self.profile
                    .tally
                    .counts
                    .get(end, strand, position, reference, read)
            })
            .sum()
    }

    /// How often `reference` was under an `A`, `C`, `G` or `T` of the read.
    fn covered(&self, end: End, position: u32, reference: Symbol) -> u64 {
        Symbol::BASES
            .iter()
            .map(|&read| self.pair(end, position, reference, read))
            .sum()
    }

    /// The share of `reference` bases that the read shows as `read`, or `None`
    /// where no such reference base was covered.
    fn frequency(&self, end: End, position: u32, reference: Symbol, read: Symbol) -> Option<f64> {
        let covered = self.covered(end, position, reference);
        // Counts stay far below 2^53, so both conversions are exact.
        (covered > 0).then(|| self.pair(end, position, reference, read) as f64 / covered as f64)
    }

    /// `counts.tsv`: every pair of reference and read symbol that was seen, by
    /// end, strand, position and context. Pairs that were never seen have no row.
    ///
    /// A `-` as reference is an inserted base, a `-` as read a deleted one, `N`
    /// anything that is not `A`, `C`, `G` or `T`. `context` is `CpG`, `nonCpG` or
    /// `unknown` for a reference `C` or `G`, and `.` for everything else.
    pub fn counts(&self) -> String {
        let counts = &self.profile.tally.counts;
        let mut out =
            String::from("stratum\tend\tstrand\tposition\treference\tread\tcontext\tcount\n");
        for (end, end_name) in ENDS {
            for (strand, strand_name) in STRANDS {
                for position in 0..self.window() {
                    for reference in Symbol::ALL {
                        let contexts: &[(Context, &str)] =
                            if matches!(reference, Symbol::C | Symbol::G) {
                                &[
                                    (Context::CpG, "CpG"),
                                    (Context::NonCpG, "nonCpG"),
                                    (Context::Unknown, "unknown"),
                                ]
                            } else {
                                &[(Context::None, ".")]
                            };
                        for read in Symbol::ALL {
                            for &(context, context_name) in contexts {
                                let count = counts.get_in_context(
                                    end, strand, position, reference, read, context,
                                );
                                if count > 0 {
                                    let _ = writeln!(
                                        out,
                                        "{ALL}\t{end_name}\t{strand_name}\t{}\t{}\t{}\t{context_name}\t{count}",
                                        position + 1,
                                        reference.to_char(),
                                        read.to_char(),
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    }

    /// `frequencies.tsv`: per end and position, both strands together, how
    /// often each reference base was covered by an `A`, `C`, `G` or `T` of the
    /// read, and the share of each substitution among those. `NA` where the
    /// reference base was not covered.
    pub fn frequencies(&self) -> String {
        let mut out = String::from("stratum\tend\tposition\tA\tC\tG\tT");
        for (reference, read) in substitutions() {
            let _ = write!(out, "\t{}>{}", reference.to_char(), read.to_char());
        }
        out.push('\n');
        for (end, end_name) in ENDS {
            for position in 0..self.window() {
                let _ = write!(out, "{ALL}\t{end_name}\t{}", position + 1);
                for reference in Symbol::BASES {
                    let _ = write!(out, "\t{}", self.covered(end, position, reference));
                }
                for (reference, read) in substitutions() {
                    match self.frequency(end, position, reference, read) {
                        Some(frequency) => {
                            let _ = write!(out, "\t{frequency}");
                        }
                        None => out.push_str("\tNA"),
                    }
                }
                out.push('\n');
            }
        }
        out
    }

    /// `lengths.tsv`: number of reads per strand and molecule length.
    pub fn lengths(&self) -> String {
        let mut out = String::from("stratum\tstrand\tlength\tcount\n");
        for (strand, strand_name) in STRANDS {
            for (length, count) in self.profile.tally.lengths(strand).iter() {
                let _ = writeln!(out, "{ALL}\t{strand_name}\t{length}\t{count}");
            }
        }
        out
    }

    /// `edit_distance.tsv`: number of reads per edit distance.
    pub fn edit_distance(&self) -> String {
        let mut out = String::from("stratum\tedit_distance\tcount\n");
        for (distance, count) in self.profile.tally.edit_distances.iter() {
            let _ = writeln!(out, "{ALL}\t{distance}\t{count}");
        }
        out
    }

    /// `composition.tsv`: the bases of the reads by end, strand and position.
    /// Soft-clipped bases are not in it.
    pub fn composition(&self) -> String {
        let counts = &self.profile.tally.counts;
        let mut out = String::from("stratum\tend\tstrand\tposition\tA\tC\tG\tT\tN\n");
        for (end, end_name) in ENDS {
            for (strand, strand_name) in STRANDS {
                for position in 0..self.window() {
                    let _ = write!(out, "{ALL}\t{end_name}\t{strand_name}\t{}", position + 1);
                    for read in READ_BASES {
                        let _ = write!(out, "\t{}", counts.read_total(end, strand, position, read));
                    }
                    out.push('\n');
                }
            }
        }
        out
    }

    /// One substitution frequency per position of the window; `null` where the
    /// reference base was not covered.
    fn curve(&self, end: End, reference: Symbol, read: Symbol) -> Value {
        (0..self.window())
            .map(|position| json!(self.frequency(end, position, reference, read)))
            .collect()
    }

    /// `damageprofiler-rs.json`: what was run, what happened to the reads, and
    /// the summary of the one stratum.
    pub fn json(&self) -> String {
        let profile = self.profile;
        let tally = &profile.tally;
        let named = |names: &[&str], counts: &[u64]| -> Value {
            let map: Map<String, Value> = names
                .iter()
                .zip(counts)
                .map(|(name, count)| ((*name).to_owned(), json!(count)))
                .collect();
            Value::Object(map)
        };
        let flag_names: Vec<&str> = EXCLUDED_FLAGS.iter().map(|(name, _)| *name).collect();
        let skip_names: Vec<&str> = SkipReason::ALL.iter().map(|reason| reason.name()).collect();

        let all_lengths = || tally.lengths.iter();
        let length = Summary::of(all_lengths()).map_or(Value::Null, |summary| {
            json!({
                "mean": summary.mean,
                "median": summary.median,
                "std_dev": summary.std_dev,
                "min": all_lengths().filter_map(|histogram| histogram.min()).min(),
                "max": all_lengths().filter_map(|histogram| histogram.max()).max(),
            })
        });
        let mut damage = Map::new();
        for (end, end_name) in ENDS {
            damage.insert(
                end_name.to_owned(),
                json!({
                    "C>T": self.curve(end, Symbol::C, Symbol::T),
                    "G>A": self.curve(end, Symbol::G, Symbol::A),
                }),
            );
        }

        let document = json!({
            "tool_name": "damageprofiler-rs",
            "tool_version": self.version,
            "format_version": FORMAT_VERSION,
            "input": self.input,
            "reference": self.reference,
            "settings": {
                "command": "profile",
                "positions": "native",
                "window": self.window(),
                "excluded_flags": flag_names,
            },
            "reads": {
                "records": profile.records,
                "used": profile.used(),
                "filtered": named(&flag_names, &profile.filtered),
                "skipped": named(&skip_names, &profile.skipped),
                "md_replaced_by_reference": profile.md_replaced,
            },
            "strata": [{
                "name": ALL,
                "reads": tally.reads,
                "reads_forward": tally.lengths(Strand::Forward).total(),
                "reads_reverse": tally.lengths(Strand::Reverse).total(),
                "length": length,
                "damage": damage,
            }],
        });
        let mut text =
            serde_json::to_string_pretty(&document).expect("a value of strings and numbers");
        text.push('\n');
        text
    }

    /// The content of one of the [`FILES`].
    pub fn file(&self, name: &str) -> Option<String> {
        Some(match name {
            "damageprofiler-rs.json" => self.json(),
            "counts.tsv" => self.counts(),
            "frequencies.tsv" => self.frequencies(),
            "lengths.tsv" => self.lengths(),
            "edit_distance.tsv" => self.edit_distance(),
            "composition.tsv" => self.composition(),
            _ => return None,
        })
    }

    /// Writes all [`FILES`] into `directory`, which has to exist.
    pub fn write_to(&self, directory: &Path) -> io::Result<()> {
        for name in FILES {
            let content = self.file(name).expect("a name out of FILES");
            std::fs::write(directory.join(name), content)?;
        }
        Ok(())
    }
}
