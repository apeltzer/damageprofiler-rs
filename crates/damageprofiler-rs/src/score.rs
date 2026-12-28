//! The `score` command: a PMD score for every read, as a tag, as a table, or
//! to choose the reads that are written.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use damageprofiler_core::filter::MAX_BASE_QUALITY;
use damageprofiler_core::pass::Skipped;
use damageprofiler_core::pmd::{self, Scorer};
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::score::{self, Rules, Settings, Totals, Work};

use crate::input::{self, Failure};
use crate::output::{self, OutputFormat, same_place, usage};
use crate::profile::{LibraryType, Udg, library};

/// Options of `score`.
#[derive(Args, Debug)]
pub struct Options {
    /// Alignments to score: a SAM, BAM or CRAM file, or - for standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// File for the reads with their scores in the tag DS, or - for standard
    /// output. SAM, BAM or CRAM by the end of its name
    #[arg(short, long, value_name = "FILE", required_unless_present = "table")]
    output: Option<PathBuf>,

    /// File for a table with the score of every read, or - for standard output
    #[arg(long, value_name = "TSV")]
    table: Option<PathBuf>,

    /// Format of --output, whatever its name; BAM on standard output unless
    /// given
    #[arg(long, value_name = "FORMAT", requires = "output")]
    output_format: Option<OutputFormat>,

    /// Reference the reads were aligned to, as FASTA. Needed for CRAM and for
    /// reads without an MD tag
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Write only reads with this score or a higher one to --output
    #[arg(short, long, value_name = "SCORE", requires = "output",
          allow_negative_numbers = true, value_parser = number)]
    threshold: Option<f64>,

    /// Write only reads with a lower score than this to --output
    #[arg(long, value_name = "SCORE", requires = "output",
          allow_negative_numbers = true, value_parser = number)]
    upper_threshold: Option<f64>,

    /// Do not add the tag DS
    #[arg(long, requires = "output")]
    no_tag: bool,

    /// Kind of library, which says where damage shows
    #[arg(long, value_name = "TYPE", default_value = "ds")]
    library: LibraryType,

    /// Treatment of the library with UDG, which says which reference Cs keep
    /// their damage
    #[arg(long, value_name = "UDG", default_value = "none")]
    treatment: Udg,

    /// Leave bases of a lower base quality out of the score
    #[arg(long, value_name = "Q", default_value_t = 0,
          value_parser = clap::value_parser!(u8).range(0..=i64::from(MAX_BASE_QUALITY)))]
    min_baseq: u8,

    /// Give the scores of another tool, its slips included
    #[arg(long, value_name = "TOOL")]
    compat: Option<Compat>,

    /// Threads to work with. The output is the same for any number
    #[arg(short = '@', long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u32).range(1..=input::MOST_THREADS as i64))]
    threads: u32,
}

/// The tools of `--compat`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Compat {
    /// PMDtools 0.60. The reference bases come from the MD tags alone
    #[value(name = "pmdtools-0.60")]
    Pmdtools,
}

/// A score, as the thresholds take it.
pub fn number(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(number) if !number.is_nan() => Ok(number),
        _ => Err("not a number".to_owned()),
    }
}

/// A usage error if no score is between the thresholds. `prefix` is what
/// their options begin with.
pub fn check_thresholds(
    at_least: Option<f64>,
    below: Option<f64>,
    prefix: &str,
) -> Result<(), Failure> {
    match (at_least, below) {
        (Some(least), Some(below)) if least >= below => Err(usage(format!(
            "no score is at least {least} ({prefix}threshold) and below {below} \
             ({prefix}upper-threshold)"
        ))),
        _ => Ok(()),
    }
}

fn run(options: &Options) -> Result<Totals, Failure> {
    let has_reference = options.reference.is_some();
    let format = match &options.output {
        Some(output) => Some(output::format(
            output,
            options.output_format,
            "--output-format",
            has_reference,
        )?),
        None => None,
    };
    if let (Some(output), Some(table)) = (&options.output, &options.table)
        && same_place(output, table)
    {
        return Err(usage("--output and --table are the same file"));
    }
    check_thresholds(options.threshold, options.upper_threshold, "--")?;
    let input_name = options.input.to_string_lossy();
    let (threads, packers) = output::share(options.threads, format);
    let (mut input, threads) = input::open(&input_name, true, threads, input::WORK_OF_SCORING)?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    let fasta = output::fitting(reference)?;
    let rules = match options.compat {
        Some(Compat::Pmdtools) => Rules::Pmdtools,
        None => Rules::Native,
    };
    if format.is_some() || rules == Rules::Pmdtools {
        input.keep_tags();
    }

    // Everything that can be wrong with the command line and the input is
    // known by now, before a file is overwritten.
    let writer = match (&options.output, format) {
        (Some(path), Some(format)) => Some(output::writer(
            path,
            &options.input,
            format,
            &input.header_text(),
            fasta.clone(),
            packers,
        )?),
        _ => None,
    };
    let mut table = match &options.table {
        Some(path) => Some(output::create(path, &options.input)?),
        None => None,
    };

    let settings = Settings {
        scorer: Scorer::new(
            library(options.library, options.treatment),
            options.min_baseq,
        ),
        rules,
        at_least: options.threshold,
        below: options.upper_threshold,
        tag: !options.no_tag,
    };
    let work = Work {
        settings: &settings,
        reads: writer,
        table: table.as_mut().map(|table| table as &mut dyn Write),
    };
    let done = score::score(
        &mut input,
        fasta
            .as_deref()
            .map(|fasta| fasta as &dyn ReferenceProvider),
        work,
        threads,
    );
    input::warn_if_cut_off(&input);
    done.map_err(|error| output::failure(&input_name, &error))
}

/// Says on standard error what was done, with the reads written to `output`.
pub fn report(totals: &Totals, output: Option<&Path>, as_pmdtools: bool) {
    let written = match output {
        Some(output) => format!("; {} written to {}", totals.kept, output.display()),
        None => String::new(),
    };
    eprintln!(
        "{} of {} records scored{written}",
        totals.scored(),
        totals.records
    );
    if as_pmdtools {
        eprintln!("  as PMDtools {} scores them", pmd::VERSION);
    }
    for (reason, count) in Skipped::ALL.iter().zip(totals.unscored) {
        if count > 0 {
            eprintln!("  {count} without a score: {reason}");
        }
    }
    output::warn_of_tags(totals.md_differs);
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok(totals) => {
            report(&totals, options.output.as_deref(), options.compat.is_some());
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
