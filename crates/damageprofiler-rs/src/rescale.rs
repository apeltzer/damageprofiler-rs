//! The `rescale` command: lower qualities for bases that may be damage.

use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use damageprofiler_core::pass::Skipped;
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::rescale::{self, Probabilities, Rules, Totals};

use crate::input::{self, Failure};
use crate::output::{self, OutputFormat, same_file, usage};

/// Options of `rescale`.
#[derive(Args, Debug)]
pub struct Options {
    /// Alignments to rescale: a SAM, BAM or CRAM file, or - for standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// File for the reads, or - for standard output. SAM, BAM or CRAM by the
    /// end of its name
    #[arg(short, long, value_name = "FILE")]
    output: PathBuf,

    /// How likely a substitution is damage at each position: correction.tsv
    /// of `fit --mcmc`, or Stats_out_MCMC_correct_prob.csv of mapDamage
    #[arg(long, value_name = "FILE")]
    correction: PathBuf,

    /// Format of --output, whatever its name; BAM on standard output unless
    /// given
    #[arg(long, value_name = "FORMAT")]
    output_format: Option<OutputFormat>,

    /// Reference the reads were aligned to, as FASTA. Needed for CRAM and for
    /// reads without an MD tag
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Rescale only this many bases at the 5' end; all that are in
    /// --correction unless given
    #[arg(long, value_name = "N")]
    length_5p: Option<u32>,

    /// Rescale only this many bases at the 3' end; all that are in
    /// --correction unless given
    #[arg(long, value_name = "N")]
    length_3p: Option<u32>,

    /// Find the position of a base in its molecule by the rules of another tool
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
    /// mapDamage 2.2.3. Clipped bases do not count, and of pairs only those
    /// whose reads face each other are rescaled, from the 5' end of each read
    #[value(name = "mapdamage-2.2.3")]
    MapDamage,
}

fn run(options: &Options) -> Result<Totals, Failure> {
    let format = output::format(
        &options.output,
        options.output_format,
        "--output-format",
        options.reference.is_some(),
    )?;
    if same_file(&options.output, &options.correction) {
        return Err(usage("--output and --correction are the same file"));
    }
    let of_table = |error: &dyn std::fmt::Display| {
        Failure::input(format!("{}: {error}", options.correction.display()))
    };
    let text = fs::read_to_string(&options.correction).map_err(|error| of_table(&error))?;
    let table = Probabilities::parse(&text)
        .map_err(|error| of_table(&error))?
        .within(
            options.length_5p.map(|length| length as usize),
            options.length_3p.map(|length| length as usize),
        );

    let input_name = options.input.to_string_lossy();
    let (threads, packers) = output::share(options.threads, Some(format));
    let (mut input, threads) = input::open(&input_name, true, threads, 1.0)?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    let fasta = output::fitting(reference)?;
    input.keep_tags();
    // Everything that can be wrong with the command line and the input is
    // known by now, before a file is overwritten.
    let writer = output::writer(
        &options.output,
        &options.input,
        format,
        &input.header_text(),
        fasta.clone(),
        packers,
    )?;
    let rules = match options.compat {
        Some(Compat::MapDamage) => Rules::MapDamage,
        None => Rules::Native,
    };
    let done = rescale::rescale(
        &mut input,
        fasta
            .as_deref()
            .map(|fasta| fasta as &dyn ReferenceProvider),
        &table,
        rules,
        threads,
        writer,
    );
    input::warn_if_cut_off(&input);
    done.map_err(|error| output::failure(&input_name, &error))
}

/// Says on standard error what was done.
fn report(totals: &Totals, options: &Options) {
    eprintln!(
        "{} of {} records rescaled, {} bases with a lower quality; written to {}",
        totals.rescaled(),
        totals.records,
        totals.lowered,
        options.output.display()
    );
    if options.compat.is_some() {
        eprintln!("  as mapDamage 2.2.3 rescales them");
    }
    for (reason, count) in Skipped::ALL.iter().zip(totals.skipped) {
        if count > 0 {
            eprintln!("  {count} left as they were: {reason}");
        }
    }
    output::warn_of_tags(totals.md_differs);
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
