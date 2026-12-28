//! The `score` command: a PMD score for every read, as a tag, as a table, or
//! to choose the reads that are written.

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;

use clap::{Args, ValueEnum};
use damageprofiler_core::filter::MAX_BASE_QUALITY;
use damageprofiler_core::pmd::{self, Scorer};
use damageprofiler_core::pool::Threads;
use damageprofiler_core::program::{Program, add_program};
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::score::{self, Rules, ScoreError, Settings, Totals, Unscored};
use damageprofiler_core::sink::{self, AlignmentWriter, Format, Output};

use crate::exit;
use crate::input::{self, Failure};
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

/// The formats of `--output-format`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    Sam,
    Bam,
    Cram,
}

/// The tools of `--compat`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Compat {
    /// PMDtools 0.60. The reference bases come from the MD tags alone
    #[value(name = "pmdtools-0.60")]
    Pmdtools,
}

/// A score, as the thresholds take it.
fn number(text: &str) -> Result<f64, String> {
    match text.parse::<f64>() {
        Ok(number) if !number.is_nan() => Ok(number),
        _ => Err("not a number".to_owned()),
    }
}

fn usage(message: impl Into<String>) -> Failure {
    Failure {
        code: exit::USAGE,
        message: message.into(),
    }
}

/// Whether a path stands for standard output.
fn is_stdout(path: &Path) -> bool {
    path.as_os_str() == "-"
}

impl Options {
    /// The format of `--output`, if it is given; a usage error if it cannot
    /// be told or needs what is not given.
    fn format(&self) -> Result<Option<Format>, Failure> {
        let Some(output) = &self.output else {
            return Ok(None);
        };
        let format = match self.output_format {
            Some(OutputFormat::Sam) => Format::Sam,
            Some(OutputFormat::Bam) => Format::Bam,
            Some(OutputFormat::Cram) => Format::Cram,
            None if is_stdout(output) => Format::Bam,
            None => Format::of(output).ok_or_else(|| {
                usage(format!(
                    "{}: the name does not end with .sam, .bam or .cram; give the format with \
                     --output-format",
                    output.display()
                ))
            })?,
        };
        if format == Format::Cram && self.reference.is_none() {
            return Err(usage("writing CRAM needs --reference"));
        }
        Ok(Some(format))
    }

    /// The input as a file, unless it is standard input.
    fn input_file(&self) -> Option<&Path> {
        (self.input.as_os_str() != "-").then_some(&*self.input)
    }

    /// Opens a file to write to, which must not be the input.
    fn create(&self, path: &Path) -> Result<Output, Failure> {
        if is_stdout(path) {
            return Ok(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())));
        }
        sink::create(path, self.input_file()).map_err(|error| Failure::input(error.to_string()))
    }
}

/// Whether two names are the same file.
fn same_file(one: &Path, other: &Path) -> bool {
    one == other
        || matches!(
            (one.canonicalize(), other.canonicalize()),
            (Ok(one), Ok(other)) if one == other
        ) && File::open(one).is_ok_and(|file| file.metadata().is_ok_and(|data| data.is_file()))
}

fn run(options: &Options) -> Result<Totals, Failure> {
    let format = options.format()?;
    if let (Some(output), Some(table)) = (&options.output, &options.table)
        && same_file(output, table)
    {
        return Err(usage("--output and --table are the same file"));
    }
    if let (Some(least), Some(below)) = (options.threshold, options.upper_threshold)
        && least >= below
    {
        return Err(usage(format!(
            "no score is at least {least} (--threshold) and below {below} (--upper-threshold)"
        )));
    }
    let input_name = options.input.to_string_lossy();
    // Packing BAM is about half of the work.
    let total = options.threads as usize;
    let packers = if format == Some(Format::Bam) {
        total / 2
    } else {
        0
    };
    let threads = Threads::new(total - packers);
    let (mut input, threads) = input::open(&input_name, true, threads)?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    if let Some((_, check)) = &reference {
        if let Some(mismatch) = check.mismatch() {
            return Err(Failure::input(format!(
                "the reference does not fit the input: {mismatch}"
            )));
        }
        if let Some(note) = check.missing_note() {
            eprintln!("note: {note}");
        }
    }
    let rules = match options.compat {
        Some(Compat::Pmdtools) => Rules::Pmdtools,
        None => Rules::Native,
    };
    if format.is_some() || rules == Rules::Pmdtools {
        input.keep_tags();
    }
    let fasta = reference.map(|(fasta, _)| fasta);

    // Everything that can be wrong with the command line and the input is
    // known by now, before a file is overwritten.
    let writer = match (&options.output, format) {
        (Some(path), Some(format)) => {
            let arguments: Vec<String> = std::env::args_os()
                .map(|argument| argument.to_string_lossy().into_owned())
                .collect();
            let header = add_program(
                &input.header_text(),
                &Program {
                    name: "damageprofiler-rs".to_owned(),
                    version: damageprofiler_core::VERSION.to_owned(),
                    command_line: arguments.join(" "),
                },
            );
            let writer = AlignmentWriter::new(
                options.create(path)?,
                format,
                &header,
                fasta
                    .clone()
                    .map(|fasta| fasta as Arc<dyn ReferenceProvider>),
                packers,
            )
            .map_err(|error| Failure::input(format!("{}: {error}", path.display())))?;
            Some(writer)
        }
        _ => None,
    };
    let mut table = match &options.table {
        Some(path) => Some(options.create(path)?),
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
    let done = score::score(
        &mut input,
        fasta
            .as_deref()
            .map(|fasta| fasta as &dyn ReferenceProvider),
        &settings,
        threads,
        writer,
        table.as_mut().map(|table| table as &mut dyn Write),
    );
    input::warn_if_cut_off(&input);
    done.map_err(|error| match &error {
        ScoreError::Read(read) => input::read_failure(&input_name, read),
        ScoreError::Write(_) | ScoreError::Table(_) => Failure::input(error.to_string()),
        _ => Failure::input(format!("{input_name}: {error}")),
    })
}

/// Says on standard error what was done.
fn report(totals: &Totals, options: &Options) {
    let written = match &options.output {
        Some(output) => format!("; {} written to {}", totals.kept, output.display()),
        None => String::new(),
    };
    eprintln!(
        "{} of {} records scored{written}",
        totals.scored(),
        totals.records
    );
    if options.compat.is_some() {
        eprintln!("  as PMDtools {} scores them", pmd::VERSION);
    }
    for (reason, count) in Unscored::ALL.iter().zip(totals.unscored) {
        if count > 0 {
            eprintln!("  {count} without a score: {reason}");
        }
    }
    if totals.md_differs > 0 {
        eprintln!(
            "  warning: {} with an MD tag that gives other bases than the reference; the \
             reference was used. The tags may belong to another reference.",
            totals.md_differs
        );
    }
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok(totals) => {
            report(&totals, options);
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
