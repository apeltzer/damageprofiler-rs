//! The `profile` command: this tool's own counting and output.
//!
//! One pass over the input with the native position convention, then the
//! tables and the summary file of [`damageprofiler_core::profile`]. With
//! `--by` the reads are also counted per reference sequence, sample, library
//! or read group, in the same pass. `--references` and `--regions` take the
//! reads of some places only, and `--subsample` and `--max-reads` count
//! fewer reads than the input has. The read filters leave reads out by flag,
//! mapping quality, name and length, and bases by quality. The plots of all
//! reads go into the folder `plots`, and `report.html` shows them with the
//! main numbers. With `-r`, the reference bases next to the ends of the
//! molecules are counted too, `--around` of them. `--library` and
//! `--treatment` say which counts show the damage of the library in the
//! summary file and the report; they change no table. `--emit mapdamage-2.2.3`
//! writes the tables of mapDamage 2.2.3 too, into `compat/mapdamage`, and
//! `--emit pmdtools-0.60` the files of PMDtools 0.60, into `compat/pmdtools`.
//! `--score-output` and `--score-table` write what `score` writes, from the
//! same pass, for every read of the input. The other formats follow in later
//! milestones; an option that does not exist yet is an error, not ignored.

use std::fs;
use std::io::{self, BufReader, Write};
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;

use clap::{Args, ValueEnum};
use damageprofiler_core::filter::{
    self, DEFAULT_EXCLUDED, FilterError, MAX_BASE_QUALITY, ReadFilter, Reason,
};
use damageprofiler_core::grouping::By;
use damageprofiler_core::library::{Library, Strandedness, Treatment};
use damageprofiler_core::mapdamage;
use damageprofiler_core::mask::Mask;
use damageprofiler_core::pairs::Pairs;
use damageprofiler_core::pattern::PatternCheck;
use damageprofiler_core::pmd::Scorer;
use damageprofiler_core::pmdtools;
use damageprofiler_core::profile::{
    self, DEFAULT_AROUND, DEFAULT_PLOT_POSITIONS, DEFAULT_WINDOW, Emit, FILES, PLOTS, PlotOptions,
    Profile, ProfileError, ProfileReport, REPORT, SelectionReport, SkipReason, Window,
};
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::sampling::{Sampling, Subsample};
use damageprofiler_core::score::{Rules, Settings, Totals, Work};
use damageprofiler_core::selection::{self, NotInHeader, Selection, SelectionError};
use damageprofiler_core::sink;
use damageprofiler_core::source::{Header, IndexUse, RecordSource as _};

use crate::input::{self, Failure};
use crate::output::{self, OutputFormat};
use crate::score as scores;

/// Options of `profile`.
#[derive(Args, Debug)]
pub struct Options {
    /// Alignments to profile: a SAM, BAM or CRAM file, or - for standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// Directory for the output files; it is created if it does not exist
    #[arg(short, long, value_name = "DIR")]
    outdir: PathBuf,

    /// Reference the reads were aligned to, as FASTA. Needed for CRAM input
    /// and for reads without an MD tag
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Number of positions to count from each end of the molecule
    #[arg(long, value_name = "N", default_value_t = DEFAULT_WINDOW,
          value_parser = clap::value_parser!(u32).range(1..=10_000))]
    window: u32,

    /// Number of reference bases to count next to each end of the molecule,
    /// 0 for none. Needs --reference; 10 with it unless given
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(0..=1_000))]
    around: Option<u32>,

    /// Kind of library, which says which substitution shows damage at the 3'
    /// end in the summary file and the report
    #[arg(long, value_name = "TYPE", default_value = "ds")]
    library: LibraryType,

    /// Treatment of the library with UDG, which says which reference Cs keep
    /// their damage in the summary file and the report
    #[arg(long, value_name = "UDG", default_value = "none")]
    treatment: Udg,

    /// How the two reads of a pair that were not merged are counted: as the
    /// two ends of their fragment, with its template length, or each as a
    /// molecule of its own
    #[arg(long, value_name = "AS", default_value = "fragments")]
    pairs: PairsAs,

    /// Count the reads per group as well as all together. One or more of
    /// reference, sample, library, read-group, separated by commas
    #[arg(long, value_name = "KEYS", default_value = "", hide_default_value = true,
          value_parser = |keys: &str| By::parse(keys))]
    by: By,

    /// Fewest reads a group needs to get rows in the tables. Smaller groups
    /// are still counted and listed in strata.tsv
    #[arg(long, value_name = "N", default_value_t = 1)]
    min_reads_per_stratum: u64,

    /// Count only the reads on these reference sequences: their names,
    /// separated by commas
    #[arg(long, value_name = "NAMES", value_delimiter = ',')]
    references: Option<Vec<String>>,

    /// Count only the reads on the reference sequences named in this file,
    /// one name on a line
    #[arg(long, value_name = "FILE", conflicts_with = "references")]
    references_file: Option<PathBuf>,

    /// Count only the reads that overlap a region of this BED file
    #[arg(long, value_name = "BED")]
    regions: Option<PathBuf>,

    /// Take the reference bases at the positions of this BED file as N, as if
    /// the reference were masked there: they count as no substitution, and
    /// a C or G beside them has no known context. The edit distances are
    /// those against the reference as it is
    #[arg(long, value_name = "BED")]
    mask_bed: Option<PathBuf>,

    /// Read the whole input also when --references or --regions is given and
    /// the input has an index. The counts are the same; a run takes longer
    #[arg(long)]
    no_index: bool,

    /// Count only a random share of the reads, a fraction above 0 and at most 1.
    /// Reads are chosen by their names and --seed, the two reads of a pair
    /// together
    #[arg(long, value_name = "FRACTION", value_parser = fraction)]
    subsample: Option<f64>,

    /// Seed for --subsample. The same seed chooses the same reads; another
    /// seed chooses others
    #[arg(long, value_name = "N", default_value_t = 0)]
    seed: u64,

    /// Stop when this many reads have been counted. The rest of the input is
    /// not read
    #[arg(long, value_name = "N", conflicts_with_all = ["score_output", "score_table"])]
    max_reads: Option<NonZero<u64>>,

    /// Leave out reads with any of these flags: a number such as 0xf04, or
    /// names separated by commas, such as secondary,duplicate. Unmapped reads
    /// are always left out [default: unmapped,secondary,supplementary,
    /// qc_fail,duplicate]
    #[arg(long, value_name = "FLAGS", value_parser = flags)]
    exclude_flags: Option<u16>,

    /// Leave out reads without all of these flags, given as for
    /// --exclude-flags
    #[arg(long, value_name = "FLAGS", value_parser = flags)]
    require_flags: Option<u16>,

    /// Leave out reads with a lower mapping quality. Reads whose mapping
    /// quality is not available (255) are kept
    #[arg(long, value_name = "Q", default_value_t = 0)]
    min_mapq: u8,

    /// Count only merged reads: those whose names begin with M_ or MT_, as
    /// AdapterRemoval names them
    #[arg(long)]
    only_merged: bool,

    /// Leave out molecules shorter than this, in bases with those clipped off
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    min_length: Option<u32>,

    /// Leave out molecules longer than this
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    max_length: Option<u32>,

    /// Do not count read bases of a lower base quality, nor the reference
    /// bases they are aligned to. Reads without base qualities are left out
    #[arg(long, value_name = "Q", default_value_t = 0,
          value_parser = clap::value_parser!(u8).range(0..=i64::from(MAX_BASE_QUALITY)))]
    min_baseq: u8,

    /// Threads to work with. The output is the same for any number
    #[arg(short = '@', long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u32).range(1..=input::MOST_THREADS as i64))]
    threads: u32,

    /// Write no plots into plots/
    #[arg(long)]
    no_plots: bool,

    /// Write no report.html
    #[arg(long)]
    no_report: bool,

    /// Positions from each end in the damage plot, at most --window. 25, or
    /// the window if it is smaller, unless given
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..=10_000))]
    plot_positions: Option<u32>,

    /// Top of the frequency axis of the damage plot, to give plots of several
    /// samples the same scale: above 0 and at most 1. Chosen from the data
    /// unless given
    #[arg(long, value_name = "FREQUENCY", value_parser = top_frequency)]
    ymax: Option<f64>,

    /// Title of the plots and the report; the name of the input file unless
    /// given
    #[arg(long, value_name = "TEXT")]
    title: Option<String>,

    /// Write the files of another tool too, in its layout, under compat/.
    /// Formats separated by commas, or the option given again
    #[arg(long, value_name = "FORMAT", value_delimiter = ',')]
    emit: Vec<Format>,

    #[command(flatten)]
    scores: ScoreOptions,
}

/// What `score` writes, from the same pass over the input. Every read of the
/// input has its score, whichever reads are counted.
#[derive(Args, Debug)]
#[command(next_help_heading = "Scores in the same pass")]
struct ScoreOptions {
    /// File for all reads with their PMD scores in the tag DS, as the command
    /// score writes them, or - for standard output. SAM, BAM or CRAM by the
    /// end of its name
    #[arg(long, value_name = "FILE")]
    score_output: Option<PathBuf>,

    /// File for a table with the PMD score of every read, as the command score
    /// writes it, or - for standard output
    #[arg(long, value_name = "TSV")]
    score_table: Option<PathBuf>,

    /// Format of --score-output, whatever its name; BAM on standard output
    /// unless given
    #[arg(long, value_name = "FORMAT", requires = "score_output")]
    score_output_format: Option<OutputFormat>,

    /// Write only reads with this score or a higher one to --score-output
    #[arg(long, value_name = "SCORE", requires = "score_output",
          allow_negative_numbers = true, value_parser = scores::number)]
    score_threshold: Option<f64>,

    /// Write only reads with a lower score than this to --score-output
    #[arg(long, value_name = "SCORE", requires = "score_output",
          allow_negative_numbers = true, value_parser = scores::number)]
    score_upper_threshold: Option<f64>,

    /// Do not add the tag DS to the reads of --score-output
    #[arg(long, requires = "score_output")]
    score_no_tag: bool,
}

impl ScoreOptions {
    /// Whether any scores are asked for.
    const fn given(&self) -> bool {
        self.score_output.is_some() || self.score_table.is_some()
    }
}

/// The kind of library, as `--library` takes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub(crate) enum LibraryType {
    /// Double-stranded: damage shows as C>T at the 5' end and G>A at the 3'
    /// end
    Ds,
    /// Single-stranded: damage shows as C>T at both ends
    Ss,
}

/// How the reads of pairs are counted, as `--pairs` takes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum PairsAs {
    /// The first read is the 5' end of the fragment and the last read its 3'
    /// end, and the template length of a proper pair its length
    Fragments,
    /// Each read is a molecule with two ends and its own length, as
    /// DamageProfiler counts it
    Reads,
}

/// The treatment with UDG, as `--treatment` takes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub(crate) enum Udg {
    /// Not treated: every C keeps its damage
    None,
    /// UDG-half: Cs in CpG context keep their damage, and the first and the
    /// last base in any context
    Half,
    /// Full UDG: only Cs in CpG context keep their damage
    Full,
}

/// The kind of library of `--library` and `--treatment`.
pub(crate) const fn library(kind: LibraryType, treatment: Udg) -> Library {
    Library {
        strandedness: match kind {
            LibraryType::Ds => Strandedness::Double,
            LibraryType::Ss => Strandedness::Single,
        },
        treatment: match treatment {
            Udg::None => Treatment::None,
            Udg::Half => Treatment::Half,
            Udg::Full => Treatment::Full,
        },
    }
}

impl Options {
    /// The kind of library of `--library` and `--treatment`.
    const fn library(&self) -> Library {
        library(self.library, self.treatment)
    }
}

/// A layout of another tool that `--emit` writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Format {
    /// misincorporation.txt, dnacomp.txt (with --reference),
    /// lgdistribution.txt, 5pCtoT_freq.txt and 3pGtoA_freq.txt of mapDamage
    /// 2.2.3, in compat/mapdamage/results_<input name>/
    #[value(name = "mapdamage-2.2.3")]
    MapDamage,
    /// deamination.txt, platypus.txt and first.txt of PMDtools 0.60, as its
    /// --deamination, --platypus and --first write them, with the treatment
    /// of --treatment, in compat/pmdtools/
    #[value(name = "pmdtools-0.60")]
    Pmdtools,
}

/// The top of the frequency axis, as `--ymax` takes it.
pub(crate) fn top_frequency(text: &str) -> Result<f64, String> {
    let top: f64 = text.parse().map_err(|_| "not a number".to_owned())?;
    if top > 0.0 && top <= 1.0 {
        Ok(top)
    } else {
        Err("a frequency above 0 and at most 1".to_owned())
    }
}

/// A set of flags, as `--exclude-flags` and `--require-flags` take it.
fn flags(text: &str) -> Result<u16, String> {
    filter::parse_flags(text).map_err(|error| error.to_string())
}

/// A fraction of the reads, as `--subsample` takes it.
fn fraction(text: &str) -> Result<f64, String> {
    let fraction: f64 = text.parse().map_err(|_| "not a number".to_owned())?;
    Subsample::new(fraction, 0)
        .map(|subsample| subsample.fraction())
        .map_err(|error| error.to_string())
}

impl Options {
    /// How the plots, in `plots/` and in the report, are drawn; `None` with
    /// `--no-plots` and `--no-report`. A usage error if the damage plot is
    /// to show more positions than are counted, or if an option of the plots
    /// is given when nothing is drawn.
    fn plots(&self) -> Result<Option<(String, u32, Option<f64>)>, Failure> {
        if self.no_plots && self.no_report {
            let given = [
                (self.plot_positions.is_some(), "--plot-positions"),
                (self.ymax.is_some(), "--ymax"),
                (self.title.is_some(), "--title"),
            ];
            if let Some((_, option)) = given.iter().find(|(given, _)| *given) {
                return Err(Failure {
                    code: crate::exit::USAGE,
                    message: format!(
                        "{option} cannot be used with --no-plots and --no-report: nothing is drawn"
                    ),
                });
            }
            return Ok(None);
        }
        let positions = match self.plot_positions {
            Some(positions) if positions > self.window => {
                return Err(Failure {
                    code: crate::exit::USAGE,
                    message: format!(
                        "--plot-positions {positions} is more than the {} positions counted \
                         (--window)",
                        self.window
                    ),
                });
            }
            Some(positions) => positions,
            None => DEFAULT_PLOT_POSITIONS.min(self.window),
        };
        let title = self
            .title
            .clone()
            .unwrap_or_else(|| profile::default_title(&self.input.to_string_lossy()));
        Ok(Some((title, positions, self.ymax)))
    }

    /// Which reads and bases are counted; a usage error if no read could
    /// pass.
    fn filter(&self) -> Result<ReadFilter, Failure> {
        ReadFilter {
            excluded_flags: self.exclude_flags.unwrap_or(DEFAULT_EXCLUDED),
            required_flags: self.require_flags.unwrap_or(0),
            min_mapping_quality: self.min_mapq,
            only_merged: self.only_merged,
            min_length: self.min_length,
            max_length: self.max_length,
            min_base_quality: self.min_baseq,
        }
        .checked()
        .map_err(|error| {
            let mut message = error.to_string();
            if matches!(error, FilterError::RequiredAndExcluded(_)) && self.exclude_flags.is_none()
            {
                message.push_str(&format!(
                    " (without --exclude-flags, those are {})",
                    filter::flag_names(DEFAULT_EXCLUDED).join(",")
                ));
            }
            Failure {
                code: crate::exit::USAGE,
                message,
            }
        })
    }

    /// How much of each end is counted; a usage error if reference bases are
    /// asked for without a reference.
    fn window(&self) -> Result<Window, Failure> {
        let around = match (self.around, &self.reference) {
            (Some(around), None) if around > 0 => {
                return Err(Failure {
                    code: crate::exit::USAGE,
                    message: format!(
                        "--around {around} needs --reference: the bases next to the reads are \
                         taken from it"
                    ),
                });
            }
            (Some(around), _) => around,
            (None, Some(_)) => DEFAULT_AROUND,
            (None, None) => 0,
        };
        let pairs = match self.pairs {
            PairsAs::Fragments => Pairs::Fragments,
            PairsAs::Reads => Pairs::Reads,
        };
        Ok(Window::new(self.window, around).with_pairs(pairs))
    }

    /// Which reads are counted.
    fn emit(&self) -> Emit {
        Emit {
            mapdamage: self.emit.contains(&Format::MapDamage),
            pmdtools: self
                .emit
                .contains(&Format::Pmdtools)
                .then(|| self.library().treatment),
        }
    }

    /// The folder of the files of PMDtools.
    fn pmdtools_folder(&self) -> PathBuf {
        self.outdir.join("compat").join("pmdtools")
    }

    /// The folder of the files of mapDamage.
    fn mapdamage_folder(&self) -> PathBuf {
        self.outdir
            .join("compat")
            .join("mapdamage")
            .join(mapdamage::folder(&self.input.to_string_lossy()))
    }

    fn sampling(&self) -> Sampling {
        Sampling {
            subsample: self.subsample.map(|fraction| {
                Subsample::new(fraction, self.seed).expect("checked when the option was read")
            }),
            max_reads: self.max_reads,
        }
    }
}

impl Options {
    /// The format of the reads that are written with their scores, if any
    /// are; a usage error if the options of the scores do not fit together
    /// or name a file that the profile is written to.
    fn scored_format(&self) -> Result<Option<sink::Format>, Failure> {
        let scores = &self.scores;
        scores::check_thresholds(
            scores.score_threshold,
            scores.score_upper_threshold,
            "--score-",
        )?;
        if let (Some(output), Some(table)) = (&scores.score_output, &scores.score_table)
            && output::same_place(output, table)
        {
            return Err(output::usage(
                "--score-output and --score-table are the same file",
            ));
        }
        for (path, option) in [
            (&scores.score_output, "--score-output"),
            (&scores.score_table, "--score-table"),
        ] {
            if let Some(path) = path
                && self.own_files().any(|own| output::same_place(path, &own))
            {
                return Err(output::usage(format!(
                    "{} ({option}) is a file of the profile in --outdir",
                    path.display()
                )));
            }
        }
        scores
            .score_output
            .as_ref()
            .map(|path| {
                output::format(
                    path,
                    scores.score_output_format,
                    "--score-output-format",
                    self.reference.is_some(),
                )
            })
            .transpose()
    }

    /// The files that a profile can have.
    fn own_files(&self) -> impl Iterator<Item = PathBuf> {
        let inside = |folder: PathBuf| move |name| folder.join(name);
        FILES
            .into_iter()
            .chain([REPORT])
            .map(inside(self.outdir.clone()))
            .chain(PLOTS.into_iter().map(inside(self.outdir.join("plots"))))
            .chain(mapdamage::MapDamage::files(true).map(inside(self.mapdamage_folder())))
            .chain(
                pmdtools::FILES
                    .into_iter()
                    .map(inside(self.pmdtools_folder())),
            )
    }
}

/// Opens a file that an option names.
fn open_listed(path: &Path, option: &str) -> Result<BufReader<fs::File>, Failure> {
    fs::File::open(path).map(BufReader::new).map_err(|error| {
        Failure::input(format!(
            "cannot read {} (--{option}): {error}",
            path.display()
        ))
    })
}

/// Says which names of a list the input does not have. `where_from` is how
/// the names were given, as it follows "name" or "names", and `effect` what
/// one name and several names do then.
fn warn_of_unknown(unknown: &NotInHeader, where_from: &str, effect: [&str; 2]) {
    if unknown.names == 0 {
        return;
    }
    let more = unknown.names - unknown.examples.len();
    let one = unknown.names == 1;
    eprintln!(
        "warning: {} {} {where_from} {} of the input and {}: {}{}",
        unknown.names,
        if one { "name" } else { "names" },
        if one {
            "is not a reference sequence"
        } else {
            "are not reference sequences"
        },
        if one { effect[0] } else { effect[1] },
        unknown.examples.join(", "),
        if more > 0 {
            format!(", and {more} more")
        } else {
            String::new()
        }
    );
}

impl Options {
    /// The places whose reads are counted, if the options name any.
    fn selection(&self, header: &Header) -> Result<Option<Selection>, Failure> {
        let failed = |path: &Path, option: &str, error: &SelectionError| {
            Failure::input(format!("{} (--{option}): {error}", path.display()))
        };
        let references = match (&self.references, &self.references_file) {
            (Some(names), _) => Some(
                names
                    .iter()
                    .map(|name| name.trim().as_bytes().to_vec())
                    .filter(|name| !name.is_empty())
                    .collect::<Vec<_>>(),
            ),
            (None, Some(path)) => Some(
                selection::read_names(open_listed(path, "references-file")?)
                    .map_err(|error| failed(path, "references-file", &error))?,
            ),
            (None, None) => None,
        };
        let regions = match &self.regions {
            Some(path) => Some(
                selection::read_bed(open_listed(path, "regions")?)
                    .map_err(|error| failed(path, "regions", &error))?,
            ),
            None => None,
        };
        if references.is_none() && regions.is_none() {
            return Ok(None);
        }
        let chosen =
            Selection::new(header, references.as_deref(), regions.as_deref()).map_err(|error| {
                match (&error, &self.references_file, &self.regions) {
                    (
                        SelectionError::NoneKnown { regions: true, .. }
                        | SelectionError::Empty { regions: true },
                        _,
                        Some(path),
                    ) => failed(path, "regions", &error),
                    (_, Some(path), _) => failed(path, "references-file", &error),
                    _ => Failure::input(format!("--references: {error}")),
                }
            })?;
        let given = if self.references.is_some() {
            "given with --references"
        } else {
            "of --references-file"
        };
        let choose = ["chooses no reads", "choose no reads"];
        warn_of_unknown(&chosen.unknown_references, given, choose);
        warn_of_unknown(&chosen.unknown_in_regions, "in the regions", choose);
        Ok(Some(chosen))
    }

    /// The reference positions of `--mask-bed`, if it is given.
    fn mask(&self, header: &Header) -> Result<Option<Mask>, Failure> {
        let Some(path) = &self.mask_bed else {
            return Ok(None);
        };
        let failed = |error: &SelectionError| {
            Failure::input(format!("{} (--mask-bed): {error}", path.display()))
        };
        let regions =
            selection::read_bed(open_listed(path, "mask-bed")?).map_err(|error| failed(&error))?;
        let mask = Mask::new(header, &regions).map_err(|error| failed(&error))?;
        warn_of_unknown(
            &mask.unknown,
            "in the mask",
            ["masks nothing", "mask nothing"],
        );
        Ok(Some(mask))
    }
}

/// Why reads were left out, for the summary on standard error: the flag, or
/// the option that left them out.
fn left_out(filter: &ReadFilter, reason: Reason) -> String {
    match reason {
        Reason::Flag(_) => reason.name().to_owned(),
        Reason::WithoutRequiredFlags => format!(
            "without all of {} (--require-flags)",
            filter::flag_names(filter.required_flags).join(",")
        ),
        Reason::MappingQuality => format!(
            "mapping quality below {} (--min-mapq)",
            filter.min_mapping_quality
        ),
        Reason::NotMerged => "not merged (--only-merged)".to_owned(),
        Reason::Length => match (filter.min_length, filter.max_length) {
            (Some(min), Some(max)) => {
                format!("length outside {min} to {max} (--min-length, --max-length)")
            }
            (Some(min), None) => format!("shorter than {min} (--min-length)"),
            (None, Some(max)) => format!("longer than {max} (--max-length)"),
            (None, None) => "length".to_owned(),
        },
        Reason::NoBaseQualities => "no base qualities (--min-baseq)".to_owned(),
    }
}

/// Says what there is to say about the index of the input, and gives the
/// index if the input is read by it.
fn warn_of_index(used: IndexUse) -> Option<PathBuf> {
    match used {
        IndexUse::NoIndex => None,
        IndexUse::Used { index, older } => {
            if older {
                eprintln!(
                    "warning: the index {} is older than the input. If the input was changed \
                     since the index was written, reads are missing from the counts; \
                     --no-index reads the whole input",
                    index.display()
                );
            }
            Some(index)
        }
        IndexUse::NotUsed { index, why } => {
            eprintln!(
                "warning: the index {} {why}. The whole input is read",
                index.display()
            );
            None
        }
    }
}

/// What a run gives: the counts, the number of groups that the tables hold,
/// the index that the input was read by, if it was, what the substitutions say
/// of the library, and what became of the scores, if any were asked for.
type Done = (
    Profile,
    usize,
    Option<PathBuf>,
    PatternCheck,
    Option<Totals>,
);

/// Counts and writes. An error is a message for the user.
fn run(options: &Options) -> Result<Done, Failure> {
    let plots = options.plots()?;
    let filter = options.filter()?;
    let window = options.window()?;
    let scored_format = options.scored_format()?;
    let scoring = options.scores.given();
    let input_name = options.input.to_string_lossy();
    let (threads, packers) = output::share(options.threads, scored_format);
    let (mut input, threads) = input::open(
        &input_name,
        true,
        threads,
        if scoring { input::WORK_OF_SCORING } else { 1.0 },
    )?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    if let Some((_, check)) = &reference {
        // A reference of another length is another reference: bases taken from
        // it would be wrong without any sign of it (PLAN.md, exit code 2).
        if let Some(mismatch) = check.mismatch() {
            return Err(Failure::input(format!(
                "the reference does not fit the input: {mismatch}"
            )));
        }
        if let Some(note) = check.missing_note() {
            eprintln!("note: {note}");
        }
    }
    let provider = reference
        .as_ref()
        .map(|(fasta, _)| &**fasta as &dyn ReferenceProvider);
    let sampling = options.sampling();
    let chosen = options.selection(input.header())?;
    let mask = options.mask(input.header())?;
    let by_index = match &chosen {
        // Every read has a score, not only those in the selection.
        Some(selection) if !options.no_index && !scoring => {
            warn_of_index(input.read_only(selection))
        }
        _ => None,
    };
    let names: Vec<String> = match &chosen {
        Some(_) => input
            .header()
            .references
            .iter()
            .map(|reference| String::from_utf8_lossy(&reference.name).into_owned())
            .collect(),
        None => Vec::new(),
    };
    if scored_format.is_some() {
        input.keep_tags();
    }
    // Everything that can be wrong with the command line and the input is
    // known by now, before a file is overwritten.
    if scoring {
        // One of the files may be in it.
        fs::create_dir_all(&options.outdir)
            .map_err(|error| cannot_write(&options.outdir, &error))?;
    }
    let writer = match (&options.scores.score_output, scored_format) {
        (Some(path), Some(format)) => Some(output::writer(
            path,
            &options.input,
            format,
            &input.header_text(),
            reference.as_ref().map(|(fasta, _)| Arc::clone(fasta)),
            packers,
        )?),
        _ => None,
    };
    let mut table = match &options.scores.score_table {
        Some(path) => Some(output::create(path, &options.input)?),
        None => None,
    };
    let settings = Settings {
        scorer: Scorer::new(options.library(), options.min_baseq),
        rules: Rules::Native,
        at_least: options.scores.score_threshold,
        below: options.scores.score_upper_threshold,
        tag: !options.scores.score_no_tag,
    };
    let work = scoring.then(|| Work {
        settings: &settings,
        reads: writer,
        table: table.as_mut().map(|table| table as &mut dyn Write),
    });
    let counted = profile::count_and_score(
        &mut input,
        provider,
        window,
        &options.by,
        &sampling,
        chosen.as_ref(),
        mask.as_ref(),
        &filter,
        options.emit(),
        work,
        threads,
    );
    // Also when counting failed: the last read of a file that was cut off is
    // a likely place for it to fail. Not for a stream that was left before
    // its end because enough reads were counted: its end was not seen, or
    // only by a thread that had read ahead, which is a matter of timing.
    let left_early = counted.as_ref().is_ok_and(|(profile, _)| {
        sampling
            .max_reads
            .is_some_and(|most| profile.used() >= most.get())
    });
    if !(left_early && input_name == "-") {
        input::warn_if_cut_off(&input);
    }
    let (counted, totals) = counted.map_err(|error| {
        let mut failure = match &error {
            ProfileError::Read(read) => input::read_failure(&input_name, read),
            ProfileError::Score(error) => output::failure(&input_name, error),
            _ => Failure::input(format!("{input_name}: {error}")),
        };
        if let Some(index) = &by_index {
            // The numbers of records in the message are not those of the
            // file, and an index of another file is a likely reason.
            failure.message.push_str(&format!(
                ". Only the parts of the input that its index {} names were read, and records \
                 are numbered as they were read; --no-index reads the whole input",
                index.display()
            ));
        }
        failure
    })?;

    let reference_name = options
        .reference
        .as_ref()
        .map(|path| path.to_string_lossy());
    let regions_name = options.regions.as_ref().map(|path| path.to_string_lossy());
    let mask_name = options.mask_bed.as_ref().map(|path| path.to_string_lossy());
    let report = ProfileReport {
        profile: &counted,
        input: &input_name,
        reference: reference_name.as_deref(),
        version: damageprofiler_core::VERSION,
        min_reads_per_stratum: options.min_reads_per_stratum,
        sampling,
        selection: chosen.as_ref().map(|selection| SelectionReport {
            selection,
            names: &names,
            regions: regions_name.as_deref(),
        }),
        library: options.library(),
        mask: mask_name.as_deref(),
    };
    let in_tables = report.strata_in_tables();
    let check = report.pattern_check();
    fs::create_dir_all(&options.outdir)
        .and_then(|()| report.write_to(&options.outdir))
        .and_then(|()| match &plots {
            Some((title, positions, top)) => {
                let drawing = PlotOptions {
                    title,
                    positions: *positions,
                    top: *top,
                };
                if !options.no_plots {
                    let directory = options.outdir.join("plots");
                    fs::create_dir_all(&directory)?;
                    report
                        .plots(&drawing)
                        .iter()
                        .try_for_each(|(name, svg)| fs::write(directory.join(name), svg))?;
                }
                if !options.no_report {
                    fs::write(options.outdir.join(REPORT), report.html(&drawing))?;
                }
                Ok(())
            }
            None => Ok(()),
        })
        .and_then(|()| match &counted.mapdamage {
            Some(tables) => {
                let directory = options.mapdamage_folder();
                fs::create_dir_all(&directory)?;
                tables.write_to(
                    &directory,
                    &mapdamage::About {
                        version: damageprofiler_core::VERSION,
                        input: &input_name,
                        reference: reference_name.as_deref(),
                        min_base_quality: filter.min_base_quality,
                    },
                )
            }
            None => Ok(()),
        })
        .and_then(|()| match &counted.pmdtools {
            Some(files) => {
                let directory = options.pmdtools_folder();
                fs::create_dir_all(&directory)?;
                files.write_to(&directory)
            }
            None => Ok(()),
        })
        .map_err(|error| cannot_write(&options.outdir, &error))?;
    Ok((counted, in_tables, by_index, check, totals))
}

fn cannot_write(folder: &Path, error: &io::Error) -> Failure {
    Failure::input(format!("cannot write to {}: {error}", folder.display()))
}

/// Says on standard error what was done with the reads.
fn report(
    counted: &Profile,
    in_tables: usize,
    by_index: Option<&Path>,
    check: &PatternCheck,
    options: &Options,
) {
    let selected = options.references.is_some()
        || options.references_file.is_some()
        || options.regions.is_some();
    eprintln!(
        "{} of {} records {}counted; {} files written to {}",
        counted.used(),
        counted.records,
        if selected { "in the selection " } else { "" },
        FILES.len()
            + if options.no_plots { 0 } else { PLOTS.len() }
            + usize::from(!options.no_report)
            + if counted.mapdamage.is_some() {
                mapdamage::MapDamage::files(options.reference.is_some()).count()
            } else {
                0
            }
            + if counted.pmdtools.is_some() {
                pmdtools::FILES.len()
            } else {
                0
            },
        options.outdir.display()
    );
    if counted.mapdamage.is_some() {
        eprintln!(
            "  the tables of mapDamage {} in {}{}",
            mapdamage::VERSION,
            options.mapdamage_folder().display(),
            if options.reference.is_some() {
                ""
            } else {
                ", without dnacomp.txt, which needs --reference"
            }
        );
    }
    if let Some(files) = &counted.pmdtools {
        eprintln!(
            "  the files of PMDtools {} in {}, as with its {}",
            pmdtools::VERSION,
            options.pmdtools_folder().display(),
            match options.library().treatment {
                Treatment::None => "--UDGminus",
                Treatment::Half => "--UDGhalf",
                Treatment::Full => "--CpG",
            }
        );
        if files.left_out() > 0 {
            eprintln!(
                "  {} left out of them, as PMDtools leaves them out: with hard clips, padding or \
                 skipped regions, or without base qualities",
                files.left_out()
            );
        }
    }
    if let Some(index) = by_index {
        eprintln!(
            "  only the parts of the input that its index {} names were read",
            index.display()
        );
    }
    if !counted.by.is_empty() {
        let keys: Vec<&str> = counted.by.keys().iter().map(|key| key.name()).collect();
        let groups = counted.strata.len();
        eprintln!(
            "  {groups} {} by {}; {in_tables} with at least {} {} in the tables",
            if groups == 1 { "group" } else { "groups" },
            keys.join(", "),
            options.min_reads_per_stratum,
            if options.min_reads_per_stratum == 1 {
                "read"
            } else {
                "reads"
            },
        );
    }
    if let Some(fraction) = options.subsample {
        eprintln!(
            "  {} left out: not in the share of {fraction} (--subsample, seed {})",
            counted.not_sampled, options.seed
        );
    }
    if let Some(most) = options.max_reads
        && counted.used() >= most.get()
    {
        eprintln!("  stopped at {most} reads (--max-reads); the rest of the input was not read");
    }
    for (reason, count) in Reason::ALL.into_iter().zip(counted.filtered) {
        if count > 0 {
            eprintln!("  {count} left out: {}", left_out(&counted.filter, reason));
        }
    }
    if counted.md_replaced > 0 {
        eprintln!(
            "  {} with an MD tag that does not fit the read; the reference was used instead",
            counted.md_replaced
        );
    }
    if counted.md_differs > 0 {
        eprintln!(
            "  warning: {} with an MD tag that gives other bases than the reference; the \
             reference was used. The tags may belong to another reference.",
            counted.md_differs
        );
    }
    for (reason, count) in SkipReason::ALL.iter().zip(counted.skipped) {
        if count > 0 {
            eprintln!("  warning: {count} skipped: {}", reason.name());
        }
    }
    let skipped: u64 = counted.skipped.iter().sum();
    for read in &counted.skipped_examples {
        eprintln!("    {read}");
    }
    if skipped > counted.skipped_examples.len() as u64 {
        eprintln!(
            "    ... and {} more",
            skipped - counted.skipped_examples.len() as u64
        );
    }
    if counted.used() == 0 {
        eprintln!("  warning: no reads to count; the files hold no counts.");
    }
    let library = options.library();
    for sentence in check.all.disagreements(library) {
        eprintln!("  note: {sentence}");
    }
    if let Some(note) = check.groups_note(library) {
        eprintln!("  note: {note}");
    }
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok((counted, in_tables, by_index, check, totals)) => {
            report(&counted, in_tables, by_index.as_deref(), &check, options);
            if let Some(totals) = totals {
                scores::report(&totals, options.scores.score_output.as_deref(), false);
            }
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
