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
//! out (PLAN.md, OP-08), unless a [`ReadFilter`] says otherwise; it can also
//! leave reads out by mapping quality, name and length, and keep bases below
//! a base quality out of the counts. Of the reads that pass, a read is
//! skipped and reported when no reference bases can be found for it:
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
//! molecule at that end.
//!
//! # Strata
//!
//! Reads can be grouped by reference sequence, sample, library and read group
//! ([`By`]). Every table has a `stratum` column: `all` for all counted reads,
//! which always comes first, and then one block of rows per group, named as
//! [`crate::grouping`] describes. `strata.tsv` lists every group with its
//! number of reads. A group with fewer reads than
//! [`ProfileReport::min_reads_per_stratum`] is counted, is part of `all` and
//! is listed in `strata.tsv`, but has no rows in the other tables and no
//! entry in the summary file.
//!
//! # Fewer reads
//!
//! With a [`Sampling`], only a random share of the records is looked at, or
//! counting stops with the read that makes a given number, or both: then the
//! first so many of the share are counted. A record that is not part of the
//! share is not decoded, so nothing is known about it but that it was there:
//! it is one of [`Profile::records`] and of [`Profile::not_sampled`] and is
//! in no other number. When counting stops, the input is read no further, and
//! every number is the one of an input that ends with the last read that was
//! counted.
//!
//! # Reads of some places
//!
//! With a [`Selection`], only the reads on some reference sequences or over
//! some regions are looked at. Every other record is as if the input did not
//! have it: it is in no number, [`Profile::records`] included. That is so
//! because an input with an index is not read whole, and what a run says must
//! not depend on whether there was an index.

use std::fmt::Write as _;
use std::io::{self, Write as _};
use std::num::NonZero;
use std::path::Path;
use std::sync::Arc;

use serde_json::{Map, Value, json};

use crate::counts::{Counts, End, Symbol};
use crate::filter::{self, Masked, REASONS, ReadFilter};
use crate::grouping::{By, Stratifier};
use crate::histogram::Histogram as Counted;
use crate::json_layout;
use crate::library::{Library, Strandedness, Treatment};
use crate::mapdamage::MapDamage;
use crate::mask::{Mask, MaskedBases, Masking};
use crate::pairs::{FragmentEnd, Mate, Pairs, fragment_flanks, fragment_length};
use crate::pass::PassError;
use crate::pattern::{Pattern, PatternCheck, Sites};
use crate::plot::{Curve, DamagePlot, Drawing, Ends, Histogram, Kind, Panel, Style, reads_text};
use crate::pmdtools::Pmdtools;
use crate::pool::{self, Counter, Stop, Threads};
use crate::record::{Record, Strand};
use crate::reference::{ReferenceError, ReferenceProvider};
use crate::resolve::{
    Composition, Compositions, Origin, ReferenceResolver, ResolveError, composition,
};
use crate::sampling::{Sampling, Subsample};
use crate::score;
use crate::selection::{Place, Selection};
use crate::source::{Header, RawRecords, ReadError, RecordSource};
use crate::statistics::Summary;
use crate::strata::{Local, Shared, Stratum};
use crate::tally::{Accumulator, Flanks, TENTHS_OF_ALL, Tally};
use crate::view::{
    AlignedReference, AlignmentView, Context, EventSink, NativeView, WalkError, flanks,
};

/// Positions counted from each end unless the caller says otherwise.
pub const DEFAULT_WINDOW: u32 = 25;

/// Version of the layout of `damageprofiler-rs.json`, described by the schema
/// `schema/damageprofiler-rs-1.8.schema.json` of the repository. A key added
/// raises the second number, anything else that changes the first. 1.1 added
/// the settings and reasons of the read filters, 1.2 the reference bases
/// next to the molecules and the bases of the reference sequences, 1.3 the
/// kind of library and the damage that it shows, 1.4 the reads whose `MD`
/// tag gives other bases than the reference, 1.5 the identities of the reads
/// and the statistics of their edit distances and identities, 1.6 how the
/// reads of pairs were counted, 1.7 the reference positions taken as `N`,
/// 1.8 the kind of library that the damage shows.
pub const FORMAT_VERSION: &str = "1.8";

/// Reference bases counted next to each end of a molecule unless the caller
/// says otherwise, when there is a reference: as many as mapDamage counts.
pub const DEFAULT_AROUND: u32 = 10;

/// The reference bases next to each end that mapDamage 2.2.3 counts in
/// `dnacomp.txt` unless told otherwise.
const MAPDAMAGE_AROUND: u32 = 10;

pub use crate::grouping::ALL;

mod report;
mod summary;
pub use report::{MOST_GROUPS_DRAWN, MOST_GROUPS_LISTED, REPORT};
pub use summary::{SummaryError, SummaryFile};

/// The plots of a profile, in the folder `plots` of the output and in the
/// order they are written: the substitution frequencies at both ends, the
/// read lengths, the edit distances and the identities of all counted reads.
pub const PLOTS: [&str; 4] = [
    "damage.svg",
    "lengths.svg",
    "edit_distance.svg",
    "identity.svg",
];

/// The positions from each end that the damage plot shows unless told
/// otherwise, if the window has as many.
pub const DEFAULT_PLOT_POSITIONS: u32 = 25;

/// How the plots of a profile are drawn.
#[derive(Clone, Copy, Debug)]
pub struct PlotOptions<'a> {
    /// The title of every plot, such as the name of the input.
    pub title: &'a str,
    /// Positions from each end in the damage plot; no more than the window
    /// are shown.
    pub positions: u32,
    /// The top of the frequency axis of the damage plot, the same for every
    /// sample; chosen from the data if `None`.
    pub top: Option<f64>,
}

/// The files of a profile, in the order they are written.
pub const FILES: [&str; 8] = [
    "damageprofiler-rs.json",
    "strata.tsv",
    "counts.tsv",
    "frequencies.tsv",
    "lengths.tsv",
    "edit_distance.tsv",
    "identity.tsv",
    "composition.tsv",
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
    /// The reads could not be scored or written in the same pass.
    #[error(transparent)]
    Score(#[from] PassError),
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
    /// A reference sequence could not be read to count its bases.
    #[error("counting the bases of {sequence}: {source}")]
    Composition {
        /// The name of the sequence.
        sequence: String,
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

/// One group of reads of a profile.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ProfileStratum {
    /// The name of the group in the output files.
    pub name: String,
    /// Its value for each key, as the output files write it.
    pub values: Vec<String>,
    /// The counters of its reads.
    pub counts: Stratum,
}

/// What was counted in one input, and what was left out.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Profile {
    /// The counters of the reads that were used.
    pub tally: Tally,
    /// What the reads were grouped by.
    pub by: By,
    /// The groups, in the order of the output; empty if the reads were not
    /// grouped. Every counted read is in exactly one of them.
    pub strata: Vec<ProfileStratum>,
    /// Records that were read from the input: all of them, unless counting
    /// stopped at a given number of reads. With a [`Selection`], the records
    /// that it holds.
    pub records: u64,
    /// Records that were not looked at because they are not part of the
    /// random share that was asked for.
    pub not_sampled: u64,
    /// Which reads and bases were counted.
    pub filter: ReadFilter,
    /// Reads left out by the filter, in the order of
    /// [`filter::Reason::ALL`].
    pub filtered: [u64; REASONS],
    /// Reads skipped for want of reference bases, in the order of
    /// [`SkipReason::ALL`].
    pub skipped: [u64; 3],
    /// The first skipped reads, each with what was wrong.
    pub skipped_examples: Vec<String>,
    /// Reads with an unusable `MD` tag whose bases came from the reference.
    pub md_replaced: u64,
    /// Reads with a usable `MD` tag that gives other bases than the
    /// reference, whose bases came from the reference.
    pub md_differs: u64,
    /// The counts of mapDamage's tables, if they were asked for.
    pub mapdamage: Option<MapDamage>,
    /// The counts of PMDtools' files, if they were asked for.
    pub pmdtools: Option<Pmdtools>,
    /// The bases of the reference sequences that counted reads lie on, if
    /// reference bases next to the molecules were counted.
    pub genome: Option<Genome>,
    /// How the reads of pairs were counted.
    pub pairs: Pairs,
    /// Counted reads that were the first and the last of a pair, and so
    /// gave one end of their fragment; 0 with [`Pairs::Reads`].
    pub mates: [u64; 2],
    /// The number of masked stretches and positions, if a mask was given.
    pub mask: Option<(u64, u64)>,
    /// Counted reads with a masked reference base under their alignment.
    pub masked: u64,
}

/// The bases of the reference sequences that counted reads lie on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Genome {
    /// Number of sequences.
    pub sequences: u64,
    /// Their bases: `A`, `C`, `G`, `T` in either case, and all others.
    pub bases: Composition,
}

/// The files in the layouts of other tools that a run counts for, besides its
/// own.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Emit {
    /// The tables of mapDamage 2.2.3 ([`crate::mapdamage`]).
    pub mapdamage: bool,
    /// The files of PMDtools 0.60 ([`crate::pmdtools`]), for a library of
    /// this treatment.
    pub pmdtools: Option<Treatment>,
}

impl Emit {
    /// None of them.
    pub const NONE: Self = Self {
        mapdamage: false,
        pmdtools: None,
    };
}

impl Profile {
    fn new(window: u32, around: u32) -> Self {
        Self {
            tally: Tally::native(window).with_flanks(around),
            by: By::NOTHING,
            strata: Vec::new(),
            records: 0,
            not_sampled: 0,
            filter: ReadFilter::DEFAULT,
            filtered: [0; REASONS],
            skipped: [0; 3],
            skipped_examples: Vec::new(),
            md_replaced: 0,
            md_differs: 0,
            mapdamage: None,
            pmdtools: None,
            genome: None,
            pairs: Pairs::Fragments,
            mates: [0; 2],
            mask: None,
            masked: 0,
        }
    }

    /// Adds what another thread has counted, apart from its groups.
    fn add(&mut self, other: &Self) {
        self.tally.merge(&other.tally);
        self.records += other.records;
        self.not_sampled += other.not_sampled;
        for (mine, theirs) in self.filtered.iter_mut().zip(other.filtered) {
            *mine += theirs;
        }
        for (mine, theirs) in self.skipped.iter_mut().zip(other.skipped) {
            *mine += theirs;
        }
        self.md_replaced += other.md_replaced;
        self.md_differs += other.md_differs;
        for (mine, theirs) in self.mates.iter_mut().zip(other.mates) {
            *mine += theirs;
        }
        self.masked += other.masked;
        if let (Some(mine), Some(theirs)) = (&mut self.mapdamage, &other.mapdamage) {
            mine.add(theirs);
        }
        if let (Some(mine), Some(theirs)) = (&mut self.pmdtools, &other.pmdtools) {
            mine.add(theirs);
        }
    }

    /// Number of reads that were counted.
    pub const fn used(&self) -> u64 {
        self.tally.reads
    }

    /// Number of positions counted from each end.
    pub const fn window(&self) -> u32 {
        self.tally.counts.window()
    }

    /// Number of reference bases counted next to each end; 0 if none were.
    pub const fn around(&self) -> u32 {
        self.tally.flanks.around()
    }
}

/// Counts for the profile on one thread.
struct ProfileCounter<'a> {
    resolver: ReferenceResolver<'a>,
    /// The sums of this thread. Its list of examples stays empty, and so does
    /// its tally when the reads are grouped.
    sums: Profile,
    /// The groups of this thread, if the reads are grouped.
    groups: Option<(&'a Stratifier, Local<'a, Stratum>)>,
    /// The share of the records that is looked at, if not all of them.
    subsample: Option<Subsample>,
    /// The places whose reads are looked at, if not all of them.
    selection: Option<&'a Selection>,
    /// The reference positions taken as `N`, if any.
    mask: Option<&'a Mask>,
    /// The reference of the read at hand with its masked bases.
    masked: MaskedBases,
    /// Which reads and bases are counted.
    filter: ReadFilter,
    /// Reads that this thread has counted.
    used: u64,
    /// Whether reference bases are counted next to the molecules.
    flanked: bool,
    /// For every sequence of the header, whether a read on it was counted;
    /// empty if no reference bases are counted next to the molecules.
    sequences: Vec<bool>,
    /// The reference bases next to the two ends of the read at hand.
    five: Vec<Symbol>,
    three: Vec<Symbol>,
}

/// Counts the reference bases next to a molecule.
fn add_flanks<C>(tally: &mut Tally<C>, strand: Strand, five: &[Symbol], three: &[Symbol]) {
    tally.flanks.add(End::Five, strand, five.iter().copied());
    tally.flanks.add(End::Three, strand, three.iter().copied());
}

/// Walks a read into a sink as the end of a fragment that `mate` says, with
/// the fragment's `length` for the first read of a pair, and `matches` at
/// masked positions taken off its edit distance.
#[inline(always)]
fn walk_end<S: EventSink>(
    record: &Record,
    aligned: &AlignedReference<'_>,
    sink: &mut S,
    min_base_quality: u8,
    mate: Mate,
    length: Option<u32>,
    matches: u32,
) -> Result<(), WalkError> {
    match (mate, matches) {
        (Mate::Single, 0) => walk(record, aligned, sink, min_base_quality),
        _ => walk(
            record,
            aligned,
            &mut FragmentEnd {
                sink,
                mate,
                length,
                matches,
            },
            min_base_quality,
        ),
    }
}

/// Walks a record into a sink, without the bases below `min_base_quality`.
#[inline(always)]
fn walk<S: EventSink>(
    record: &Record,
    aligned: &AlignedReference<'_>,
    sink: &mut S,
    min_base_quality: u8,
) -> Result<(), WalkError> {
    if min_base_quality == 0 {
        NativeView.walk(record, aligned, sink)
    } else {
        NativeView.walk(
            record,
            aligned,
            &mut Masked {
                sink,
                min_base_quality,
            },
        )
    }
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

    fn wants<R: RawRecords>(&mut self, raw: &R, index: usize) -> bool {
        // A record whose place cannot be told is one that cannot be decoded
        // either, and decoding it says why.
        if let Some(selection) = self.selection
            && let Some(place) = raw.place(index)
            && !selection.holds(place)
        {
            return false;
        }
        let wanted = self
            .subsample
            .is_none_or(|subsample| subsample.keeps(raw.name(index)));
        if !wanted {
            self.sums.records += 1;
            self.sums.not_sampled += 1;
        }
        wanted
    }

    fn counted(&self) -> u64 {
        self.used
    }

    fn count(&mut self, record: &Record, examples: &mut Vec<String>) -> Result<(), ProfileError> {
        // Asked again of the record itself, for an input that cannot tell
        // the place of a record before it is decoded.
        if let Some(selection) = self.selection
            && !selection.holds(Place::of(record))
        {
            return Ok(());
        }
        self.sums.records += 1;
        let mate = self.sums.pairs.mate(record);
        let length = match mate {
            Mate::Single => None,
            Mate::First | Mate::Last => fragment_length(record),
        };
        let reason = match mate {
            Mate::Single => self.filter.reason(record),
            Mate::First | Mate::Last => self
                .filter
                .reason_measured(record, || length.map(u64::from)),
        };
        if let Some(reason) = reason {
            self.sums.filtered[reason.index()] += 1;
            return Ok(());
        }
        let quality = self.filter.min_base_quality;
        let read = || record.to_string();
        match self.resolver.native(record) {
            Ok((aligned, origin)) => {
                let (aligned, masking) = match (self.mask, record.reference_id, record.position) {
                    (Some(mask), Some(id), Some(position)) => {
                        // The bases beside the alignment and its flanks too.
                        let from = position.saturating_sub(aligned.left.len() as u64 + 1);
                        let to =
                            position + record.reference_span() + aligned.right.len() as u64 + 1;
                        match mask.within(id, from, to) {
                            [] => (aligned, Masking::default()),
                            stretches => self.masked.apply(record, position, &aligned, stretches),
                        }
                    }
                    _ => (aligned, Masking::default()),
                };
                if self.flanked {
                    flanks(record, &aligned, &mut self.five, &mut self.three);
                    fragment_flanks(mate, &mut self.five, &mut self.three);
                }
                let (five, three) = (&self.five[..], &self.three[..]);
                let strand = mate.strand(record);
                let walked = match &mut self.groups {
                    None => walk_end(
                        record,
                        &aligned,
                        &mut self.sums.tally,
                        quality,
                        mate,
                        length,
                        masking.matches,
                    )
                    .map(|()| add_flanks(&mut self.sums.tally, strand, five, three)),
                    Some((stratifier, groups)) => {
                        let settings = &self.sums.tally;
                        groups.count(
                            stratifier.stratum(record),
                            || Stratum::like(settings),
                            // The form of the stratum is looked at once per
                            // read, so that a column costs what it costs
                            // without groups.
                            |stratum| {
                                let walked = match stratum {
                                    Stratum::Small(tally) => walk_end(
                                        record,
                                        &aligned,
                                        &mut **tally,
                                        quality,
                                        mate,
                                        length,
                                        masking.matches,
                                    )
                                    .map(|()| {
                                        add_flanks(tally, strand, five, three);
                                    }),
                                    Stratum::Mid(tally) => walk_end(
                                        record,
                                        &aligned,
                                        &mut **tally,
                                        quality,
                                        mate,
                                        length,
                                        masking.matches,
                                    )
                                    .map(|()| {
                                        add_flanks(tally, strand, five, three);
                                    }),
                                    Stratum::Full(tally) => walk_end(
                                        record,
                                        &aligned,
                                        &mut **tally,
                                        quality,
                                        mate,
                                        length,
                                        masking.matches,
                                    )
                                    .map(|()| {
                                        add_flanks(tally, strand, five, three);
                                    }),
                                };
                                stratum.settle();
                                walked
                            },
                        )
                    }
                };
                let walked = walked.and_then(|()| match &mut self.sums.mapdamage {
                    Some(mapdamage) => mapdamage.count(record, &aligned, quality),
                    None => Ok(()),
                });
                walked.map_err(|source| ProfileError::Record {
                    read: read(),
                    source,
                })?;
                if let Some(pmdtools) = &mut self.sums.pmdtools {
                    pmdtools.count(record, &aligned);
                }
                self.used += 1;
                match mate {
                    Mate::Single => {}
                    Mate::First => self.sums.mates[0] += 1,
                    Mate::Last => self.sums.mates[1] += 1,
                }
                if masking.bases > 0 {
                    self.sums.masked += 1;
                }
                if let Some(counted) = record
                    .reference_id
                    .and_then(|id| self.sequences.get_mut(id as usize))
                {
                    *counted = true;
                }
                match origin {
                    Origin::ReferenceAfterMd(_) => self.sums.md_replaced += 1,
                    Origin::ReferenceOverMd { differs: true } => self.sums.md_differs += 1,
                    _ => {}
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

/// Counts the reads of `source` for the `profile` command, all in one group.
/// See [`count_by`].
pub fn count_with<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: u32,
    threads: Threads,
) -> Result<Profile, ProfileError> {
    count_by(source, reference, window, &By::NOTHING, threads)
}

/// Counts all reads of `source` for the `profile` command, in groups if `by`
/// has keys. See [`count_sampled`].
pub fn count_by<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: u32,
    by: &By,
    threads: Threads,
) -> Result<Profile, ProfileError> {
    count_sampled(source, reference, window, by, &Sampling::ALL, threads)
}

/// Counts the reads of `source` for the `profile` command, wherever they are
/// aligned. See [`count_selected`].
pub fn count_sampled<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: u32,
    by: &By,
    sampling: &Sampling,
    threads: Threads,
) -> Result<Profile, ProfileError> {
    count_selected(
        source,
        reference,
        Window::new(window, 0),
        by,
        sampling,
        None,
        None,
        &ReadFilter::DEFAULT,
        Emit::NONE,
        threads,
    )
}

/// How much of each end of a molecule is counted, and which ends the reads
/// of pairs give.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Window {
    /// Positions of the molecule from each end.
    pub positions: u32,
    /// Reference bases next to each end, if there is a reference.
    pub around: u32,
    /// Whether the two reads of a pair are the two ends of a fragment.
    pub pairs: Pairs,
}

impl Window {
    /// `positions` of the molecule and `around` reference bases next to it,
    /// with the reads of pairs as the ends of their fragments.
    pub const fn new(positions: u32, around: u32) -> Self {
        Self {
            positions,
            around,
            pairs: Pairs::Fragments,
        }
    }

    /// The same, with the reads of pairs counted as `pairs` says.
    pub const fn with_pairs(self, pairs: Pairs) -> Self {
        Self { pairs, ..self }
    }
}

/// Counts the reads of `source` for the `profile` command.
///
/// `window` says how many positions are counted from each end, and how many
/// reference bases next to each end if there is a `reference`. With keys in
/// `by`, the reads are also counted per group; the tally of all reads is then
/// the sum of the groups. `selection` says which places the reads are taken
/// from, if not from everywhere, and `sampling` which of those reads are
/// looked at, if not all of them. `mask` names reference positions whose
/// bases are taken as `N` ([`crate::mask`]). `filter` leaves reads and bases
/// out of those. `emit` says what else is counted of the reads that are left. The
/// result does not depend on `threads` ([`pool`]), nor on whether
/// `source` hands out every record or only those that may be in the
/// selection.
#[allow(clippy::too_many_arguments)]
pub fn count_selected<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: Window,
    by: &By,
    sampling: &Sampling,
    selection: Option<&Selection>,
    mask: Option<&Mask>,
    filter: &ReadFilter,
    emit: Emit,
    threads: Threads,
) -> Result<Profile, ProfileError> {
    count_and_score(
        source, reference, window, by, sampling, selection, mask, filter, emit, None, threads,
    )
    .map(|(profile, _)| profile)
}

/// [`count_selected`], and in the same pass the scores of `scores`, if any
/// are asked for, as [`score::score`] gives them: for every record that
/// `source` hands out, whatever is counted. The mask does not change them.
///
/// # Panics
///
/// If reads are scored with a limit on the reads that are counted, which
/// would end the pass before every read has its score.
#[allow(clippy::too_many_arguments)]
pub fn count_and_score<S: RecordSource + ?Sized>(
    source: &mut S,
    reference: Option<&dyn ReferenceProvider>,
    window: Window,
    by: &By,
    sampling: &Sampling,
    selection: Option<&Selection>,
    mask: Option<&Mask>,
    filter: &ReadFilter,
    emit: Emit,
    scores: Option<score::Work<'_>>,
    threads: Threads,
) -> Result<(Profile, Option<score::Totals>), ProfileError> {
    let header = source.header().clone();
    let around = if reference.is_some() {
        window.around
    } else {
        0
    };
    let pairs = window.pairs;
    let window = window.positions;
    let mut profile = Profile::new(window, around);
    profile.filter = *filter;
    profile.pairs = pairs;
    profile.mask = mask.map(|mask| (mask.regions(), mask.positions()));
    // mapDamage's table of base composition counts flanks of its own width.
    let wanted = if emit.mapdamage {
        around.max(MAPDAMAGE_AROUND)
    } else {
        around
    };
    let compositions = (around > 0).then(|| Compositions::new(header.references.len()));
    if emit.mapdamage {
        let names: Arc<[String]> = header
            .references
            .iter()
            .map(|reference| String::from_utf8_lossy(&reference.name).into_owned())
            .collect();
        profile.mapdamage = Some(MapDamage::new(names));
    }
    if let Some(treatment) = emit.pmdtools {
        profile.pmdtools = Some(Pmdtools::new(treatment, filter.min_base_quality));
    }
    let mut examples = Vec::new();
    let stratifier = (!by.is_empty()).then(|| Stratifier::new(&header, by));
    let shared = Shared::new(threads);
    let counter = || ProfileCounter {
        resolver: match &compositions {
            Some(compositions) => ReferenceResolver::new(&header, reference)
                .with_flanks(wanted)
                .with_compositions(compositions),
            None => ReferenceResolver::new(&header, reference).with_flanks(wanted),
        },
        sums: Profile {
            mapdamage: profile.mapdamage.as_ref().map(MapDamage::empty_like),
            pmdtools: profile.pmdtools.as_ref().map(Pmdtools::empty_like),
            pairs,
            ..Profile::new(window, around)
        },
        groups: stratifier
            .as_ref()
            .map(|stratifier| (stratifier, shared.local())),
        subsample: sampling.subsample,
        selection,
        mask,
        masked: MaskedBases::default(),
        filter: *filter,
        used: 0,
        flanked: around > 0,
        sequences: if around > 0 {
            vec![false; header.references.len()]
        } else {
            Vec::new()
        },
        five: Vec::new(),
        three: Vec::new(),
    };
    let in_order = |batch: Vec<String>| {
        let room = EXAMPLES - examples.len();
        examples.extend(batch.into_iter().take(room));
    };
    let most = sampling.max_reads.map(NonZero::get);
    let (counters, totals) = match scores {
        None => pool::run_up_to(source, threads, most, counter, in_order)
            .map(|counters| (counters, None))
            .map_err(|stop| match stop {
                Stop::Read(error) => ProfileError::Read(error),
                Stop::Count(error) => error,
            })?,
        Some(work) => {
            assert!(most.is_none(), "every read is scored");
            let (counters, totals) =
                score::score_beside(source, reference, work, threads, counter, in_order)?;
            (counters, Some(totals))
        }
    };
    let mut locals = Vec::new();
    let mut sequences = vec![
        false;
        if around > 0 {
            header.references.len()
        } else {
            0
        }
    ];
    for counter in counters {
        profile.add(&counter.sums);
        locals.extend(counter.groups.map(|(_, local)| local));
        for (all, mine) in sequences.iter_mut().zip(&counter.sequences) {
            *all |= mine;
        }
    }
    if let (Some(compositions), Some(reference)) = (&compositions, reference) {
        profile.genome = Some(genome(&header, reference, compositions, &sequences)?);
    }
    profile.skipped_examples = examples;
    if let Some(stratifier) = &stratifier {
        let mut groups: Vec<(u64, Stratum)> = shared.collect(locals).into_iter().collect();
        groups.sort_unstable_by_key(|&(stratum, _)| stratifier.rank(stratum));
        profile.by = by.clone();
        profile.strata.reserve_exact(groups.len());
        for (stratum, counts) in groups {
            counts.add_to(&mut profile.tally);
            let values = stratifier.written_values(stratum);
            profile.strata.push(ProfileStratum {
                name: crate::grouping::name_of(&values),
                values,
                counts,
            });
        }
    }
    Ok((profile, totals))
}

/// The bases of the sequences marked in `sequences`, as far as the reference
/// has them. Those that were not read whole while counting are read now.
fn genome(
    header: &Header,
    reference: &dyn ReferenceProvider,
    compositions: &Compositions,
    sequences: &[bool],
) -> Result<Genome, ProfileError> {
    let mut genome = Genome::default();
    for (id, info) in (0..).zip(&header.references) {
        if !sequences.get(id as usize).copied().unwrap_or(false) {
            continue;
        }
        let bases = match compositions.get(id) {
            Some(bases) => bases,
            None => match reference.sequence(&info.name) {
                Ok(sequence) => composition(&sequence),
                // Reads on a sequence the reference lacks had MD tags.
                Err(ReferenceError::UnknownSequence(_)) => continue,
                Err(source) => {
                    return Err(ProfileError::Composition {
                        sequence: String::from_utf8_lossy(&info.name).into_owned(),
                        source,
                    });
                }
            },
        };
        genome.sequences += 1;
        for (all, these) in genome.bases.iter_mut().zip(bases) {
            *all += these;
        }
    }
    Ok(genome)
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
    /// The fewest reads a group needs to get rows in the tables and an entry
    /// in the summary file. `all` is written whatever it holds.
    pub min_reads_per_stratum: u64,
    /// Which reads were to be counted, as [`count_selected`] was told.
    pub sampling: Sampling,
    /// Which places the reads were taken from, if not from everywhere.
    pub selection: Option<SelectionReport<'a>>,
    /// The kind of library, which says which counts show its damage.
    pub library: Library,
    /// The BED file of `--mask-bed` as the user named it, if one was given.
    pub mask: Option<&'a str>,
}

/// The places whose reads were looked at, for the summary file.
#[derive(Clone, Copy, Debug)]
pub struct SelectionReport<'a> {
    /// The selection, as [`count_selected`] was told.
    pub selection: &'a Selection,
    /// The names of the reference sequences of the input, in the order of
    /// its header.
    pub names: &'a [String],
    /// The file with the regions as the user named it, if one was given.
    pub regions: Option<&'a str>,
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

/// How often `reference` faced `read` at a position, both strands together.
fn pair(counts: &Counts, end: End, position: u32, reference: Symbol, read: Symbol) -> u64 {
    STRANDS
        .iter()
        .map(|&(strand, _)| counts.get(end, strand, position, reference, read))
        .sum()
}

/// How often `reference` was under an `A`, `C`, `G` or `T` of the read.
fn covered(counts: &Counts, end: End, position: u32, reference: Symbol) -> u64 {
    Symbol::BASES
        .iter()
        .map(|&read| pair(counts, end, position, reference, read))
        .sum()
}

/// The share of `reference` bases that the read shows as `read`, or `None`
/// where no such reference base was covered.
fn frequency(
    counts: &Counts,
    end: End,
    position: u32,
    reference: Symbol,
    read: Symbol,
) -> Option<f64> {
    let covered = covered(counts, end, position, reference);
    // Counts stay far below 2^53, so both conversions are exact.
    (covered > 0).then(|| pair(counts, end, position, reference, read) as f64 / covered as f64)
}

/// The title of the plots and the report unless one is given: the file name
/// of the input as it was named, or `standard input` for `-`.
pub fn default_title(input: &str) -> String {
    if input == "-" {
        return "standard input".to_owned();
    }
    Path::new(input).file_name().map_or_else(
        || input.to_owned(),
        |name| name.to_string_lossy().into_owned(),
    )
}

/// The [`PLOTS`] of the reads of one tally, with their names, as SVG
/// documents.
fn plot_files(tally: &Tally, options: &PlotOptions) -> [(&'static str, String); 4] {
    let [damage, lengths, distances, identities] = drawings(tally, options.title, options);
    [
        (PLOTS[0], damage.svg()),
        (PLOTS[1], lengths.svg()),
        (PLOTS[2], distances.svg()),
        (PLOTS[3], identities.svg()),
    ]
}

/// The four plots of the reads of one tally, under `title`: the damage at
/// both ends, the lengths, the edit distances and the identities, in the
/// order of [`PLOTS`].
fn drawings(tally: &Tally, title: &str, options: &PlotOptions) -> [Drawing; 4] {
    let counts = &tally.counts;
    let positions = options.positions.min(counts.window());
    let curves = |end: End| -> Vec<Curve> {
        substitutions()
            .map(|(reference, read)| Curve {
                name: format!("{}>{}", reference.to_char(), read.to_char()),
                kind: match (reference, read) {
                    (Symbol::C, Symbol::T) => Kind::CToT,
                    (Symbol::G, Symbol::A) => Kind::GToA,
                    _ => Kind::Other,
                },
                values: (0..positions)
                    .map(|position| frequency(counts, end, position, reference, read))
                    .collect(),
            })
            .collect()
    };
    let damage = DamagePlot {
        title: title.to_owned(),
        subtitle: format!(
            "{}; substitution frequency by position from each end of the molecule",
            reads_text(tally.reads)
        ),
        positions: positions as usize,
        top: options.top,
        ends: Ends::Both,
        style: Style::NATIVE,
        five_prime: curves(End::Five),
        three_prime: curves(End::Three),
    };
    let mut lengths = std::collections::BTreeMap::new();
    for (strand, _) in STRANDS {
        for (length, count) in tally.lengths(strand).iter() {
            *lengths.entry(length).or_insert(0) += count;
        }
    }
    let lengths = Histogram {
        title: title.to_owned(),
        subtitle: None,
        what: "Molecule lengths".to_owned(),
        axis: "Length, clipped bases included".to_owned(),
        panels: vec![Panel {
            name: None,
            bins: lengths.into_iter().collect(),
        }],
    };
    let distances = Histogram {
        title: title.to_owned(),
        subtitle: None,
        what: "Edit distances".to_owned(),
        axis: "Edit distance: mismatches, inserted and deleted bases".to_owned(),
        panels: vec![Panel {
            name: None,
            bins: tally.edit_distances.iter().collect(),
        }],
    };
    // In whole percent, rounded down like the tenths.
    let mut percents = std::collections::BTreeMap::new();
    for (tenths, count) in identities(&tally.divergences) {
        *percents.entry(tenths / 10).or_insert(0) += count;
    }
    let identities = Histogram {
        title: title.to_owned(),
        subtitle: None,
        what: "Identities".to_owned(),
        axis: "Identity in percent, rounded down: matching columns of aligned, inserted and deleted bases"
            .to_owned(),
        panels: vec![Panel {
            name: None,
            bins: percents.into_iter().collect(),
        }],
    };
    [
        damage.drawing(),
        lengths.drawing(),
        distances.drawing(),
        identities.drawing(),
    ]
}

/// The contexts that a reference symbol is counted in, with their names.
const fn contexts(reference: Symbol) -> &'static [(Context, &'static str)] {
    if matches!(reference, Symbol::C | Symbol::G) {
        &[
            (Context::CpG, "CpG"),
            (Context::NonCpG, "nonCpG"),
            (Context::Unknown, "unknown"),
        ]
    } else {
        &[(Context::None, ".")]
    }
}

/// The rows of one stratum in `counts.tsv`.
fn counts_rows(out: &mut String, name: &str, tally: &Tally) {
    let counts = &tally.counts;
    for (end, end_name) in ENDS {
        for (strand, strand_name) in STRANDS {
            for position in 0..counts.window() {
                for reference in Symbol::ALL {
                    for read in Symbol::ALL {
                        for &(context, context_name) in contexts(reference) {
                            let count = counts
                                .get_in_context(end, strand, position, reference, read, context);
                            if count > 0 {
                                let _ = writeln!(
                                    out,
                                    "{name}\t{end_name}\t{strand_name}\t{}\t{}\t{}\t{context_name}\t{count}",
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
}

/// The rows of one stratum in `frequencies.tsv`.
fn frequencies_rows(out: &mut String, name: &str, tally: &Tally) {
    let counts = &tally.counts;
    for (end, end_name) in ENDS {
        for position in 0..counts.window() {
            let _ = write!(out, "{name}\t{end_name}\t{}", position + 1);
            for reference in Symbol::BASES {
                let _ = write!(out, "\t{}", covered(counts, end, position, reference));
            }
            for (reference, read) in substitutions() {
                match frequency(counts, end, position, reference, read) {
                    Some(frequency) => {
                        let _ = write!(out, "\t{frequency}");
                    }
                    None => out.push_str("\tNA"),
                }
            }
            out.push('\n');
        }
    }
}

/// The rows of one stratum in `lengths.tsv`.
fn lengths_rows(out: &mut String, name: &str, tally: &Tally) {
    for (strand, strand_name) in STRANDS {
        for (length, count) in tally.lengths(strand).iter() {
            let _ = writeln!(out, "{name}\t{strand_name}\t{length}\t{count}");
        }
    }
}

/// The rows of one stratum in `edit_distance.tsv`.
fn edit_distance_rows(out: &mut String, name: &str, tally: &Tally) {
    for (distance, count) in tally.edit_distances.iter() {
        let _ = writeln!(out, "{name}\t{distance}\t{count}");
    }
}

/// The rows of one stratum in `identity.tsv`.
fn identity_rows(out: &mut String, name: &str, tally: &Tally) {
    for (tenths, count) in identities(&tally.divergences) {
        let _ = writeln!(out, "{name}\t{}.{}\t{count}", tenths / 10, tenths % 10);
    }
}

/// The identities that a histogram of divergences holds, in tenths of a
/// percent, with their counts, smallest first.
fn identities(divergences: &Counted) -> Vec<(u32, u64)> {
    let mut identities: Vec<(u32, u64)> = divergences
        .iter()
        .map(|(divergence, count)| (TENTHS_OF_ALL - divergence, count))
        .collect();
    identities.reverse();
    identities
}

/// The mean of the values of a histogram, or `None` if it is empty.
fn mean(histogram: &Counted) -> Option<f64> {
    Summary::of(std::iter::once(histogram)).map(|summary| summary.mean)
}

/// The statistics of identities in percent, from their divergences.
struct IdentityStats {
    mean: f64,
    median: f64,
    std_dev: f64,
    min: f64,
    max: f64,
}

impl IdentityStats {
    /// `None` if there are no divergences.
    fn of(divergences: &Counted) -> Option<Self> {
        let summary = Summary::of(std::iter::once(divergences))?;
        let percent = |tenths: f64| 100.0 - tenths / 10.0;
        Some(Self {
            mean: percent(summary.mean),
            median: percent(summary.median),
            std_dev: summary.std_dev / 10.0,
            min: percent(f64::from(divergences.max()?)),
            max: percent(f64::from(divergences.min()?)),
        })
    }
}

/// The mean edit distance and the mean identity of a group, as `strata.tsv`
/// writes them.
fn means_text(distances: &Counted, divergences: &Counted) -> String {
    let text =
        |value: Option<f64>| value.map_or_else(|| "NA".to_owned(), |value| value.to_string());
    format!(
        "{}\t{}",
        text(mean(distances)),
        text(IdentityStats::of(divergences).map(|stats| stats.mean))
    )
}

/// The rows of one stratum in `composition.tsv`: the reference bases next
/// to the end, if they were counted, at negative positions, and then the read
/// bases.
fn composition_rows(out: &mut String, name: &str, tally: &Tally) {
    let counts = &tally.counts;
    let flanks = &tally.flanks;
    for (end, end_name) in ENDS {
        for (strand, strand_name) in STRANDS {
            for distance in (0..flanks.around()).rev() {
                let _ = write!(out, "{name}\t{end_name}\t{strand_name}\t-{}", distance + 1);
                for base in READ_BASES {
                    let _ = write!(out, "\t{}", flanks.get(end, strand, distance, base));
                }
                out.push('\n');
            }
            for position in 0..counts.window() {
                let _ = write!(out, "{name}\t{end_name}\t{strand_name}\t{}", position + 1);
                for read in READ_BASES {
                    let _ = write!(out, "\t{}", counts.read_total(end, strand, position, read));
                }
                out.push('\n');
            }
        }
    }
}

/// One substitution frequency per position of the window; `null` where the
/// reference base was not covered.
fn curve(counts: &Counts, end: End, reference: Symbol, read: Symbol) -> Value {
    (0..counts.window())
        .map(|position| json!(frequency(counts, end, position, reference, read)))
        .collect()
}

/// A histogram as `[value, count]` pairs, smallest value first: the rows of
/// `lengths.tsv` or `edit_distance.tsv`.
fn pairs(histogram: impl Iterator<Item = (u32, u64)>) -> Value {
    histogram
        .map(|(value, count)| json!([value, count]))
        .collect()
}

/// `counts.tsv` in the summary file: one entry for every end, strand,
/// reference symbol, read symbol and context that was seen at a position of
/// the window, with its count at every position. In the order of the rows of
/// the table.
fn counts_json(counts: &Counts) -> Value {
    let mut entries = Vec::new();
    for (end, end_name) in ENDS {
        for (strand, strand_name) in STRANDS {
            for reference in Symbol::ALL {
                for read in Symbol::ALL {
                    for &(context, context_name) in contexts(reference) {
                        let along: Vec<u64> = (0..counts.window())
                            .map(|position| {
                                counts
                                    .get_in_context(end, strand, position, reference, read, context)
                            })
                            .collect();
                        if along.iter().any(|&count| count > 0) {
                            entries.push(json!({
                                "end": end_name,
                                "strand": strand_name.to_string(),
                                "reference": reference.to_char().to_string(),
                                "read": read.to_char().to_string(),
                                "context": context_name,
                                "counts": along,
                            }));
                        }
                    }
                }
            }
        }
    }
    Value::Array(entries)
}

/// The reference bases of `composition.tsv` in the summary file: by end and
/// strand, the number of each base at every distance from the end, the one
/// next to the end first.
fn flanks_json(flanks: &Flanks) -> Value {
    let mut ends = Map::new();
    for (end, end_name) in ENDS {
        let mut strands = Map::new();
        for (strand, strand_name) in STRANDS {
            let mut bases = Map::new();
            for base in READ_BASES {
                let along: Vec<u64> = (0..flanks.around())
                    .map(|distance| flanks.get(end, strand, distance, base))
                    .collect();
                bases.insert(base.to_char().to_string(), json!(along));
            }
            strands.insert(strand_name.to_string(), Value::Object(bases));
        }
        ends.insert(end_name.to_owned(), Value::Object(strands));
    }
    Value::Object(ends)
}

/// `composition.tsv` in the summary file: by end and strand, the number of
/// each read base at every position of the window.
fn composition_json(counts: &Counts) -> Value {
    let mut ends = Map::new();
    for (end, end_name) in ENDS {
        let mut strands = Map::new();
        for (strand, strand_name) in STRANDS {
            let mut bases = Map::new();
            for read in READ_BASES {
                let along: Vec<u64> = (0..counts.window())
                    .map(|position| counts.read_total(end, strand, position, read))
                    .collect();
                bases.insert(read.to_char().to_string(), json!(along));
            }
            strands.insert(strand_name.to_string(), Value::Object(bases));
        }
        ends.insert(end_name.to_owned(), Value::Object(strands));
    }
    Value::Object(ends)
}

/// The damage that `library` shows, at every position of the window of each
/// end: the substitution and its frequency, `null` where there is none.
fn deamination_json(counts: &Counts, library: Library) -> Value {
    let mut ends = Map::new();
    for (end, end_name) in ENDS {
        let (reference, read) = library.substitution(end);
        let frequencies: Vec<Value> = (0..counts.window())
            .map(|position| json!(library.frequency(counts, end, position)))
            .collect();
        ends.insert(
            end_name.to_owned(),
            json!({
                "substitution": format!("{}>{}", reference.to_char(), read.to_char()),
                "frequencies": frequencies,
            }),
        );
    }
    Value::Object(ends)
}

/// The kind of library that the damage shows, whether it is that of
/// `library`, and the sites it is called from.
fn pattern_json(counts: &Counts, library: Library) -> Value {
    let pattern = Pattern::of(counts);
    let sites = |sites: Sites| {
        json!({
            "sites": sites.sites,
            "changed": sites.changed,
            "rate": sites.rate(),
        })
    };
    let seen = &pattern.counts;
    json!({
        "library": {
            "seen": pattern.strandedness.map(Strandedness::name),
            "agrees": pattern.strandedness_agrees(library),
            "by_cpg": pattern.by_cpg,
        },
        "treatment": {
            "seen": pattern.treatment.map(Treatment::name),
            "agrees": pattern.treatment_agrees(library),
        },
        "sites": {
            "5p_first_c_to_t": sites(seen.five_first),
            "5p_second_c_to_t": sites(seen.five_second),
            "5p_background_c_to_t": sites(seen.five_background),
            "5p_first_cpg_c_to_t": sites(seen.five_first_cpg),
            "3p_last_c_to_t": sites(seen.three_c_to_t),
            "3p_last_g_to_a": sites(seen.three_g_to_a),
            "3p_cpg_c_to_t": sites(seen.three_cpg_c_to_t),
            "3p_cpg_g_to_a": sites(seen.three_cpg_g_to_a),
        },
    })
}

/// The mean, median, standard deviation, smallest and largest edit
/// distance; `null` without reads.
fn edit_distance_stats_json(distances: &Counted) -> Value {
    Summary::of(std::iter::once(distances)).map_or(Value::Null, |summary| {
        json!({
            "mean": summary.mean,
            "median": summary.median,
            "std_dev": summary.std_dev,
            "min": distances.min(),
            "max": distances.max(),
        })
    })
}

/// The mean, median, standard deviation, smallest and largest identity in
/// percent; `null` without identities.
fn identity_stats_json(divergences: &Counted) -> Value {
    IdentityStats::of(divergences).map_or(Value::Null, |stats| {
        json!({
            "mean": stats.mean,
            "median": stats.median,
            "std_dev": stats.std_dev,
            "min": stats.min,
            "max": stats.max,
        })
    })
}

/// The entry of one stratum in the summary file.
fn stratum_json(name: &str, keys: Option<Value>, tally: &Tally, library: Library) -> Value {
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
                "C>T": curve(&tally.counts, end, Symbol::C, Symbol::T),
                "G>A": curve(&tally.counts, end, Symbol::G, Symbol::A),
            }),
        );
    }
    let mut entry = Map::new();
    entry.insert("name".to_owned(), json!(name));
    if let Some(keys) = keys {
        entry.insert("keys".to_owned(), keys);
    }
    entry.insert("reads".to_owned(), json!(tally.reads));
    entry.insert(
        "reads_forward".to_owned(),
        json!(tally.strands[Strand::Forward as usize]),
    );
    entry.insert(
        "reads_reverse".to_owned(),
        json!(tally.strands[Strand::Reverse as usize]),
    );
    entry.insert("length".to_owned(), length);
    entry.insert("damage".to_owned(), Value::Object(damage));
    entry.insert(
        "deamination".to_owned(),
        deamination_json(&tally.counts, library),
    );
    entry.insert("pattern".to_owned(), pattern_json(&tally.counts, library));
    let mut lengths = Map::new();
    for (strand, strand_name) in STRANDS {
        lengths.insert(strand_name.to_string(), pairs(tally.lengths(strand).iter()));
    }
    entry.insert("lengths".to_owned(), Value::Object(lengths));
    entry.insert(
        "edit_distance".to_owned(),
        pairs(tally.edit_distances.iter()),
    );
    entry.insert(
        "edit_distance_stats".to_owned(),
        edit_distance_stats_json(&tally.edit_distances),
    );
    entry.insert(
        "identity".to_owned(),
        identities(&tally.divergences)
            .into_iter()
            .map(|(tenths, count)| json!([f64::from(tenths) / 10.0, count]))
            .collect(),
    );
    entry.insert(
        "identity_stats".to_owned(),
        identity_stats_json(&tally.divergences),
    );
    entry.insert("counts".to_owned(), counts_json(&tally.counts));
    entry.insert("composition".to_owned(), composition_json(&tally.counts));
    entry.insert("flanks".to_owned(), flanks_json(&tally.flanks));
    Value::Object(entry)
}

impl ProfileReport<'_> {
    /// Whether counting stopped because as many reads were counted as were
    /// asked for at most. The input was then read no further, and whether it
    /// has more reads is not known.
    pub fn stopped_at_max_reads(&self) -> bool {
        self.sampling
            .max_reads
            .is_some_and(|most| self.profile.used() >= most.get())
    }

    fn window(&self) -> u32 {
        self.profile.window()
    }

    /// The groups that have rows in the tables.
    fn written_strata(&self) -> impl Iterator<Item = &ProfileStratum> {
        self.profile
            .strata
            .iter()
            .filter(|stratum| stratum.counts.reads() >= self.min_reads_per_stratum)
    }

    /// Number of groups that have rows in the tables.
    pub fn strata_in_tables(&self) -> usize {
        self.written_strata().count()
    }

    /// What the damage of all reads shows, and the groups of the tables
    /// whose own damage shows another kind of library than the one counted.
    pub fn pattern_check(&self) -> PatternCheck {
        let groups = self
            .written_strata()
            .filter_map(|stratum| {
                let pattern = match &stratum.counts {
                    Stratum::Full(tally) => Pattern::of(&tally.counts),
                    Stratum::Small(tally) => Pattern::of(&tally.counts.to_dense()),
                    Stratum::Mid(tally) => Pattern::of(&tally.counts.to_dense()),
                };
                pattern
                    .disagrees(self.library)
                    .then(|| (stratum.name.clone(), pattern))
            })
            .collect();
        PatternCheck {
            all: Pattern::of(&self.profile.tally.counts),
            groups,
        }
    }

    /// Calls `each` for `all` and then for every group that the tables hold,
    /// with the group, if it is one, and its counters.
    fn for_each(
        &self,
        mut each: impl FnMut(&str, Option<&ProfileStratum>, &Tally) -> io::Result<()>,
    ) -> io::Result<()> {
        each(ALL, None, &self.profile.tally)?;
        for stratum in self.written_strata() {
            match &stratum.counts {
                Stratum::Full(tally) => each(&stratum.name, Some(stratum), tally)?,
                // One at a time: all of them at full size could be far more
                // than the run has needed so far.
                Stratum::Small(tally) => each(&stratum.name, Some(stratum), &tally.to_full())?,
                Stratum::Mid(tally) => each(&stratum.name, Some(stratum), &tally.to_full())?,
            }
        }
        Ok(())
    }

    /// Writes a table: the line of column names, then the rows of each
    /// stratum.
    fn table(
        &self,
        out: &mut dyn io::Write,
        columns: &str,
        rows: fn(&mut String, &str, &Tally),
    ) -> io::Result<()> {
        out.write_all(columns.as_bytes())?;
        let mut text = String::new();
        self.for_each(|name, _, tally| {
            text.clear();
            rows(&mut text, name, tally);
            out.write_all(text.as_bytes())
        })
    }

    /// `strata.tsv`: every group with its value for each key, its number of
    /// reads and their mean edit distance and identity, also the groups that
    /// are too small for the other tables. The first row is `all`.
    fn write_strata(&self, out: &mut dyn io::Write) -> io::Result<()> {
        let keys = self.profile.by.keys();
        let mut text = String::from("stratum");
        for key in keys {
            let _ = write!(text, "\t{}", key.column());
        }
        text.push_str("\treads\treads_forward\treads_reverse\tmean_edit_distance\tmean_identity\n");
        let all = &self.profile.tally;
        text.push_str(ALL);
        for _ in keys {
            let _ = write!(text, "\t{ALL}");
        }
        let _ = writeln!(
            text,
            "\t{}\t{}\t{}\t{}",
            all.reads,
            all.strands[Strand::Forward as usize],
            all.strands[Strand::Reverse as usize],
            means_text(&all.edit_distances, &all.divergences),
        );
        out.write_all(text.as_bytes())?;
        for stratum in &self.profile.strata {
            text.clear();
            text.push_str(&stratum.name);
            for value in &stratum.values {
                let _ = write!(text, "\t{value}");
            }
            let forward = stratum.counts.reads_on(Strand::Forward);
            let reverse = stratum.counts.reads_on(Strand::Reverse);
            let _ = writeln!(
                text,
                "\t{}\t{forward}\t{reverse}\t{}",
                stratum.counts.reads(),
                means_text(
                    stratum.counts.edit_distances(),
                    stratum.counts.divergences()
                ),
            );
            out.write_all(text.as_bytes())?;
        }
        Ok(())
    }

    /// `damageprofiler-rs.json`: what was run, what happened to the reads, and
    /// for `all` and every group that the tables hold, a summary and the
    /// numbers of the tables. Laid out as [`crate::json_layout`] says.
    fn write_json(&self, out: &mut dyn io::Write) -> io::Result<()> {
        let profile = self.profile;
        let named = |names: &[&str], counts: &[u64]| -> Value {
            let map: Map<String, Value> = names
                .iter()
                .zip(counts)
                .map(|(name, count)| ((*name).to_owned(), json!(count)))
                .collect();
            Value::Object(map)
        };
        let reason_names: Vec<&str> = filter::Reason::ALL
            .iter()
            .map(|reason| reason.name())
            .collect();
        let filter = &profile.filter;
        let skip_names: Vec<&str> = SkipReason::ALL.iter().map(|reason| reason.name()).collect();
        let by: Vec<&str> = profile.by.keys().iter().map(|key| key.column()).collect();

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
                "around": profile.around(),
                "library": self.library.strandedness.name(),
                "treatment": self.library.treatment.name(),
                "pairs": profile.pairs.name(),
                "excluded_flags": filter::flag_names(filter.excluded_flags),
                "required_flags": filter::flag_names(filter.required_flags),
                "min_mapping_quality": filter.min_mapping_quality,
                "only_merged": filter.only_merged,
                "min_length": filter.min_length,
                "max_length": filter.max_length,
                "min_base_quality": filter.min_base_quality,
                "by": by,
                "min_reads_per_stratum": self.min_reads_per_stratum,
                "subsample": self.sampling.subsample.map(|subsample| subsample.fraction()),
                "seed": self.sampling.subsample.map(|subsample| subsample.seed()),
                "max_reads": self.sampling.max_reads,
                "references": self.selection.and_then(|chosen| {
                    let ids = chosen.selection.references()?;
                    Some(ids.iter().map(|&id| chosen.names[id as usize].as_str()).collect::<Vec<_>>())
                }),
                "regions": self.selection.and_then(|chosen| {
                    let (regions, positions) = chosen.selection.regions()?;
                    Some(json!({
                        "file": chosen.regions,
                        "regions": regions,
                        "positions": positions,
                    }))
                }),
                "mask": profile.mask.map(|(regions, positions)| json!({
                    "file": self.mask,
                    "regions": regions,
                    "positions": positions,
                })),
            },
            "reads": {
                "records": profile.records,
                "stopped_at_max_reads": self.stopped_at_max_reads(),
                "not_sampled": profile.not_sampled,
                "used": profile.used(),
                "filtered": named(&reason_names, &profile.filtered),
                "skipped": named(&skip_names, &profile.skipped),
                "md_replaced_by_reference": profile.md_replaced,
                "md_differs_from_reference": profile.md_differs,
                "first_mates": profile.mates[0],
                "last_mates": profile.mates[1],
                "masked": profile.masked,
            },
            "reference_composition": profile.genome.map(|genome| {
                let [a, c, g, t, other] = genome.bases;
                json!({
                    "sequences": genome.sequences,
                    "A": a,
                    "C": c,
                    "G": g,
                    "T": t,
                    "N": other,
                })
            }),
            "strata_counted": profile.strata.len(),
            "strata": [],
        });
        // The entries of the strata are written one by one into the place of
        // the empty list, so that many of them never exist at the same time.
        let mut text = String::new();
        json_layout::write(&mut text, &document, 0, false);
        let (before, after) = text
            .rsplit_once("[]")
            .expect("the list of strata is the last thing in the document");
        out.write_all(before.as_bytes())?;
        out.write_all(b"[")?;
        let mut first = true;
        let mut entry = String::new();
        self.for_each(|name, stratum, tally| {
            let keys = stratum.map(|stratum| {
                let map: Map<String, Value> = by
                    .iter()
                    .zip(&stratum.values)
                    .map(|(key, value)| ((*key).to_owned(), json!(value)))
                    .collect();
                Value::Object(map)
            });
            entry.clear();
            entry.push_str(if first { "\n    " } else { ",\n    " });
            first = false;
            json_layout::write(
                &mut entry,
                &stratum_json(name, keys, tally, self.library),
                4,
                true,
            );
            out.write_all(entry.as_bytes())
        })?;
        out.write_all(b"\n  ]")?;
        out.write_all(after.as_bytes())?;
        out.write_all(b"\n")
    }

    /// Writes the content of one of the [`FILES`]. `None` for another name.
    ///
    /// `counts.tsv` has every pair of reference and read symbol that was seen,
    /// by end, strand, position and context; pairs that were never seen have
    /// no row. A `-` as reference is an inserted base, a `-` as read a deleted
    /// one, `N` anything that is not `A`, `C`, `G` or `T`. `context` is `CpG`,
    /// `nonCpG` or `unknown` for a reference `C` or `G`, and `.` for
    /// everything else.
    ///
    /// `frequencies.tsv` has, per end and position, both strands together,
    /// how often each reference base was covered by an `A`, `C`, `G` or `T`
    /// of the read, and the share of each substitution among those; `NA`
    /// where the reference base was not covered.
    ///
    /// `lengths.tsv` has the number of reads per strand and molecule length,
    /// `edit_distance.tsv` the number of reads per edit distance,
    /// `identity.tsv` the number of reads per identity in percent, rounded
    /// down to tenths ([`crate::tally::divergence`]), and `composition.tsv` the
    /// bases of the reads by end, strand and position, without soft-clipped
    /// bases.
    pub fn write(&self, name: &str, out: &mut dyn io::Write) -> Option<io::Result<()>> {
        Some(match name {
            "damageprofiler-rs.json" => self.write_json(out),
            "strata.tsv" => self.write_strata(out),
            "counts.tsv" => self.table(
                out,
                "stratum\tend\tstrand\tposition\treference\tread\tcontext\tcount\n",
                counts_rows,
            ),
            "frequencies.tsv" => {
                let mut columns = String::from("stratum\tend\tposition\tA\tC\tG\tT");
                for (reference, read) in substitutions() {
                    let _ = write!(columns, "\t{}>{}", reference.to_char(), read.to_char());
                }
                columns.push('\n');
                self.table(out, &columns, frequencies_rows)
            }
            "lengths.tsv" => self.table(out, "stratum\tstrand\tlength\tcount\n", lengths_rows),
            "edit_distance.tsv" => {
                self.table(out, "stratum\tedit_distance\tcount\n", edit_distance_rows)
            }
            "identity.tsv" => self.table(out, "stratum\tidentity\tcount\n", identity_rows),
            "composition.tsv" => self.table(
                out,
                "stratum\tend\tstrand\tposition\tA\tC\tG\tT\tN\n",
                composition_rows,
            ),
            _ => return None,
        })
    }

    /// The content of one of the [`FILES`] as text. For a profile with very
    /// many groups, [`ProfileReport::write`] is the one to use.
    pub fn file(&self, name: &str) -> Option<String> {
        let mut bytes = Vec::new();
        self.write(name, &mut bytes)?
            .expect("writing to memory does not fail");
        Some(String::from_utf8(bytes).expect("the writers write text"))
    }

    /// The [`PLOTS`] of all counted reads, with their names, as SVG
    /// documents.
    pub fn plots(&self, options: &PlotOptions) -> [(&'static str, String); 4] {
        plot_files(&self.profile.tally, options)
    }

    /// `damageprofiler-rs.json` as text.
    pub fn json(&self) -> String {
        self.file("damageprofiler-rs.json")
            .expect("a name out of FILES")
    }

    /// Writes all [`FILES`] into `directory`, which has to exist.
    pub fn write_to(&self, directory: &Path) -> io::Result<()> {
        for name in FILES {
            let mut out = io::BufWriter::new(std::fs::File::create(directory.join(name))?);
            self.write(name, &mut out).expect("a name out of FILES")?;
            out.flush()?;
        }
        Ok(())
    }
}
