//! The `profile` command: this tool's own counting and output.
//!
//! One pass over the input with the native position convention, then the
//! tables and the summary file of [`damageprofiler_core::profile`]. With
//! `--by` the reads are also counted per reference sequence, sample, library
//! or read group, in the same pass. `--subsample` and `--max-reads` count
//! fewer reads than the input has. Plots, the report, filters and the formats
//! of the other tools follow in later milestones; an option that does not
//! exist yet is an error, not ignored.

use std::fs;
use std::num::NonZero;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::Args;
use damageprofiler_core::grouping::By;
use damageprofiler_core::pool::Threads;
use damageprofiler_core::profile::{
    self, DEFAULT_WINDOW, EXCLUDED_FLAGS, FILES, Profile, ProfileError, ProfileReport, SkipReason,
};
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::sampling::{Sampling, Subsample};

use crate::input::{self, Failure};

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

    /// Count the reads per group as well as all together. One or more of
    /// reference, sample, library, read-group, separated by commas
    #[arg(long, value_name = "KEYS", default_value = "", hide_default_value = true,
          value_parser = |keys: &str| By::parse(keys))]
    by: By,

    /// Fewest reads a group needs to get rows in the tables. Smaller groups
    /// are still counted and listed in strata.tsv
    #[arg(long, value_name = "N", default_value_t = 1)]
    min_reads_per_stratum: u64,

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
    #[arg(long, value_name = "N")]
    max_reads: Option<NonZero<u64>>,

    /// Threads to work with. The output is the same for any number
    #[arg(short = '@', long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u32).range(1..=input::MOST_THREADS as i64))]
    threads: u32,
}

/// A fraction of the reads, as `--subsample` takes it.
fn fraction(text: &str) -> Result<f64, String> {
    let fraction: f64 = text.parse().map_err(|_| "not a number".to_owned())?;
    Subsample::new(fraction, 0)
        .map(|subsample| subsample.fraction())
        .map_err(|error| error.to_string())
}

impl Options {
    /// Which reads are counted.
    fn sampling(&self) -> Sampling {
        Sampling {
            subsample: self.subsample.map(|fraction| {
                Subsample::new(fraction, self.seed).expect("checked when the option was read")
            }),
            max_reads: self.max_reads,
        }
    }
}

/// Counts and writes; gives the counts and the number of groups that the
/// tables hold. An error is a message for the user.
fn run(options: &Options) -> Result<(Profile, usize), Failure> {
    let input_name = options.input.to_string_lossy();
    let threads = Threads::new(options.threads as usize);
    let mut input = input::open(&input_name, true, threads)?;
    let threads = input::threads_for(&input, threads);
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
    let counted = profile::count_sampled(
        &mut input,
        provider,
        options.window,
        &options.by,
        &sampling,
        threads,
    );
    // Also when counting failed: the last read of a file that was cut off is
    // a likely place for it to fail. Not for a stream that was left before
    // its end because enough reads were counted: its end was not seen, or
    // only by a thread that had read ahead, which is a matter of timing.
    let left_early = counted.as_ref().is_ok_and(|profile| {
        sampling
            .max_reads
            .is_some_and(|most| profile.used() >= most.get())
    });
    if !(left_early && input_name == "-") {
        input::warn_if_cut_off(&input);
    }
    let counted = counted.map_err(|error| match &error {
        ProfileError::Read(read) => input::read_failure(&input_name, read),
        _ => Failure::input(format!("{input_name}: {error}")),
    })?;

    let reference_name = options
        .reference
        .as_ref()
        .map(|path| path.to_string_lossy());
    let report = ProfileReport {
        profile: &counted,
        input: &input_name,
        reference: reference_name.as_deref(),
        version: damageprofiler_core::VERSION,
        min_reads_per_stratum: options.min_reads_per_stratum,
        sampling,
    };
    let in_tables = report.strata_in_tables();
    fs::create_dir_all(&options.outdir)
        .and_then(|()| report.write_to(&options.outdir))
        .map_err(|error| {
            Failure::input(format!(
                "cannot write to {}: {error}",
                options.outdir.display()
            ))
        })?;
    Ok((counted, in_tables))
}

/// Says on standard error what was done with the reads.
fn report(counted: &Profile, in_tables: usize, options: &Options) {
    eprintln!(
        "{} of {} records counted; {} files written to {}",
        counted.used(),
        counted.records,
        FILES.len(),
        options.outdir.display()
    );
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
    for ((name, _), count) in EXCLUDED_FLAGS.iter().zip(counted.filtered) {
        if count > 0 {
            eprintln!("  {count} left out: {name}");
        }
    }
    if counted.md_replaced > 0 {
        eprintln!(
            "  {} with an MD tag that does not fit the read; the reference was used instead",
            counted.md_replaced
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
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok((counted, in_tables)) => {
            report(&counted, in_tables, options);
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
