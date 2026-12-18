//! The `profile` command: this tool's own counting and output.
//!
//! One pass over the input with the native position convention, then the
//! tables and the summary file of [`damageprofiler_core::profile`]. Plots, the
//! report, strata, filters and the formats of the other tools follow in later
//! milestones; an option that does not exist yet is an error, not ignored.

use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::Args;
use damageprofiler_core::profile::{
    self, DEFAULT_WINDOW, EXCLUDED_FLAGS, FILES, Profile, ProfileReport, SkipReason,
};
use damageprofiler_core::reference::{IndexedFasta, ReferenceProvider};
use damageprofiler_core::source::AlignmentFile;

use crate::exit;

/// Options of `profile`.
#[derive(Args, Debug)]
pub struct Options {
    /// Alignments to profile: a SAM or BAM file
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// Directory for the output files; it is created if it does not exist
    #[arg(short, long, value_name = "DIR")]
    outdir: PathBuf,

    /// Reference the reads were aligned to, as FASTA. Needed for reads without
    /// an MD tag
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Number of positions to count from each end of the molecule
    #[arg(long, value_name = "N", default_value_t = DEFAULT_WINDOW,
          value_parser = clap::value_parser!(u32).range(1..=10_000))]
    window: u32,
}

/// Counts and writes. An error is a message for the user.
fn run(options: &Options) -> Result<Profile, String> {
    let reference = options
        .reference
        .as_ref()
        .map(IndexedFasta::open)
        .transpose()
        .map_err(|error| error.to_string())?;
    let provider = reference
        .as_ref()
        .map(|fasta| fasta as &dyn ReferenceProvider);
    let mut input = AlignmentFile::open(&options.input).map_err(|error| error.to_string())?;
    let counted = profile::count(&mut input, provider, options.window)
        .map_err(|error| format!("{}: {error}", options.input.display()))?;

    let input_name = options.input.to_string_lossy();
    let reference_name = options
        .reference
        .as_ref()
        .map(|path| path.to_string_lossy());
    let report = ProfileReport {
        profile: &counted,
        input: &input_name,
        reference: reference_name.as_deref(),
        version: damageprofiler_core::VERSION,
    };
    fs::create_dir_all(&options.outdir)
        .and_then(|()| report.write_to(&options.outdir))
        .map_err(|error| format!("cannot write to {}: {error}", options.outdir.display()))?;
    Ok(counted)
}

/// Says on standard error what was done with the reads.
fn report(counted: &Profile, options: &Options) {
    eprintln!(
        "{} of {} records counted; {} files written to {}",
        counted.used(),
        counted.records,
        FILES.len(),
        options.outdir.display()
    );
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
        Ok(counted) => {
            report(&counted, options);
            ExitCode::SUCCESS
        }
        Err(message) => {
            eprintln!("error: {message}");
            ExitCode::from(exit::INPUT)
        }
    }
}
