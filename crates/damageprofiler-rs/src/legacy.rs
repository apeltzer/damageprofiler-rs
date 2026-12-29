//! The `legacy` command: the command line of the Java DamageProfiler 1.1.
//!
//! The Java tool takes single-dash options with long names (`-only_merged`),
//! which clap does not parse, so the arguments are read here by hand. The
//! output is the text files and `dmgprof.json` of DamageProfiler 1.1, byte for
//! byte, in the same places: in `-o`, or in `-o/<name>/` for each reference
//! name given with `-s` or `-sf`.
//!
//! Where the Java tool crashes or exits with 0 after an error, this command
//! does not follow it; see the deviations register in `PLAN.md`.

use std::collections::HashSet;
use std::fs;
use std::path::{Component, Path, PathBuf};
use std::process::ExitCode;

use damageprofiler_core::legacy::{self, Compat, LegacyCounts, LegacyError, PlotSettings};
use damageprofiler_core::plot::Colour;
use damageprofiler_core::pool::Threads;
use damageprofiler_core::reference::ReferenceProvider;

use crate::exit;
use crate::input::{self, Failure};

/// The version of the Java tool whose output is written.
const JAVA_VERSION: &str = "1.1";

/// Positions counted from each end. The Java tool has `-l` for it, but resets
/// the value to 100 after the first read and fails for any other (D-04).
const LENGTH: u32 = 100;

const HELP: &str = "\
Run with the command line of the Java DamageProfiler 1.1 and write its output files.

Usage: damageprofiler-rs legacy -i <INPUT> -o <OUTPUT> [OPTIONS]

Options:
  -i <INPUT>          REQUIRED. The input SAM, BAM or CRAM file.
  -o <OUTPUT>         REQUIRED. The output folder. It is created if it does not exist.
  -r <REFERENCE>      The reference (FASTA). Needed for CRAM input and for reads
                      without an MD tag.
  -t <THRESHOLD>      Number of positions in the frequency tables and in dmgprof.json,
                      1 to 100. Default: 25
  -s <SPECIES>        Reference sequence names, separated by commas. One set of files
                      per name is written to <OUTPUT>/<name>/, from the reads on it.
                      With more than one name, <INPUT>_summary.pdf sums them up.
  -sf <SPECIES FILE>  File with one reference sequence name per line. Wins over -s.
  -l <LENGTH>         Number of positions counted from each end. Only 100 is accepted:
                      DamageProfiler 1.1 fails for any other value.
  -only_merged        Use only reads whose name starts with 'M_'.
  -sslib              Single-stranded library: the G>A line of the damage plots is drawn
                      thin. No number changes.
  -title <TITLE>      Title of the plots. Default: the input file name without its
                      extension.
  -yaxis_dp_max <MAX_VALUE>
                      Top of the frequency axis of the damage plots. 0 fits it to the
                      frequencies. Default: 0.4
  -color_c_t <COLOR>, -color_g_a <COLOR>, -color_insertions <COLOR>,
  -color_deletions <COLOR>, -color_other <COLOR>
                      Colours of the lines of the damage plots, as a hexadecimal code
                      (#ff0000, ff0000 or #f00) or a name (red). Defaults: red, blue,
                      #ff00ff, green, grey.
  --compat <MODE>     dp-1.1 (default): files identical to the Java tool's, defects
                      included. fixed: the same files with three defects corrected:
                      read counts in editDistance.txt, the missing tab in
                      misincorporation.txt, and mean, median and standard deviation
                      in dmgprof.json. Not an option of DamageProfiler 1.1.
  --threads <N>       Threads to work with. Default: 1. The files are the same for any
                      number. Not an option of DamageProfiler 1.1.
  -Xm..., -XX..., -D...
                      Options of the Java runtime, such as -Xmx4g. Ignored.
  -h, --help          Show this help.
  -v, --version       Show the version.

Written are the nine text files and dmgprof.json of DamageProfiler 1.1, identical to the
Java tool's, including its known defects, and its plots under the same names, as SVG and
PDF files drawn by this tool. Not written: the log.
";

/// A wrong command line.
#[derive(Debug, PartialEq, Eq)]
pub struct UsageError(String);

/// What the arguments ask for.
#[derive(Debug, PartialEq)]
pub enum Request {
    /// `-h`
    Help,
    /// `-v`
    Version,
    /// A run.
    Run(Options),
}

/// The options of a run.
#[derive(Debug, Default, PartialEq)]
pub struct Options {
    /// `-i` as given: it goes into the file headers.
    pub input: String,
    /// `-o`
    pub output: PathBuf,
    /// `-r`
    pub reference: Option<PathBuf>,
    /// `-t`
    pub threshold: u32,
    /// `-s`
    pub species: Option<String>,
    /// `-sf`
    pub species_file: Option<PathBuf>,
    /// `-only_merged`
    pub only_merged: bool,
    /// `-title`, `-yaxis_dp_max`, the colours and `-sslib`.
    pub plots: PlotSettings,
    /// Whether the defects of the Java tool's writers are reproduced (`--compat`).
    pub compat: Compat,
    /// `--threads`
    pub threads: usize,
}

/// Whether an argument is for the Java runtime, such as `-Xmx4g`. The start
/// script of the Bioconda package takes out every argument that begins like
/// this, wherever it stands, before DamageProfiler sees the rest.
fn is_for_java(argument: &str) -> bool {
    ["-Xm", "-XX", "-D"]
        .iter()
        .any(|start| argument.starts_with(start))
}

/// Reads the Java command line. An option and its value are two arguments, or
/// one joined by `=`. Options of the Java runtime are ignored.
pub fn parse(arguments: &[String]) -> Result<Request, UsageError> {
    if arguments.is_empty() {
        return Err(UsageError(
            "no arguments. Without arguments the Java DamageProfiler starts its graphical \
             interface, which this tool does not have; use DamageProfiler 1.1 for that."
                .into(),
        ));
    }
    let mut options = Options {
        threshold: 25,
        threads: 1,
        ..Options::default()
    };
    let (mut input, mut output) = (None, None);
    let mut rest = arguments.iter().filter(|argument| !is_for_java(argument));
    while let Some(argument) = rest.next() {
        let (name, joined) = match argument.split_once('=') {
            Some((name, value)) if name.starts_with('-') => (name, Some(value.to_owned())),
            _ => (argument.as_str(), None),
        };
        let mut value = || -> Result<String, UsageError> {
            joined
                .clone()
                .or_else(|| rest.next().cloned())
                .ok_or_else(|| UsageError(format!("option {name} needs a value")))
        };
        let number = |text: String| -> Result<u32, UsageError> {
            text.parse()
                .map_err(|_| UsageError(format!("option {name}: `{text}` is not a whole number")))
        };
        match name {
            "-h" | "--help" => return Ok(Request::Help),
            "-v" | "--version" => return Ok(Request::Version),
            "-i" => input = Some(value()?),
            "-o" => output = Some(value()?),
            "-r" => options.reference = Some(value()?.into()),
            "-t" => {
                options.threshold = number(value()?)?;
                if !(1..=LENGTH).contains(&options.threshold) {
                    return Err(UsageError(format!(
                        "option -t: {} is not between 1 and {LENGTH}. DamageProfiler 1.1 counts \
                         {LENGTH} positions and fails for a larger -t.",
                        options.threshold
                    )));
                }
            }
            "-l" => {
                let length = number(value()?)?;
                if length != LENGTH {
                    return Err(UsageError(format!(
                        "option -l: only {LENGTH} is accepted. DamageProfiler 1.1 resets -l to \
                         {LENGTH} after the first read and fails for any other value; the \
                         `profile` command counts as many positions as asked for."
                    )));
                }
            }
            "-s" => options.species = Some(value()?),
            "-sf" => options.species_file = Some(value()?.into()),
            "-only_merged" => options.only_merged = true,
            "--compat" => {
                options.compat = match value()?.as_str() {
                    "dp-1.1" => Compat::Java,
                    "fixed" => Compat::Fixed,
                    other => {
                        return Err(UsageError(format!(
                            "option --compat: `{other}` is neither dp-1.1 nor fixed"
                        )));
                    }
                };
            }
            "--threads" => {
                options.threads = number(value()?)? as usize;
                if !(1..=input::MOST_THREADS).contains(&options.threads) {
                    return Err(UsageError(format!(
                        "option --threads: {} is not between 1 and {}",
                        options.threads,
                        input::MOST_THREADS
                    )));
                }
            }
            "-sslib" => options.plots.style.thick_g_to_a = false,
            "-title" => options.plots.title = Some(value()?),
            "-yaxis_dp_max" => {
                let text = value()?;
                options.plots.top = text
                    .trim()
                    .parse::<f64>()
                    .ok()
                    .filter(|top| top.is_finite() && *top >= 0.0)
                    .ok_or_else(|| {
                        UsageError(format!(
                            "option -yaxis_dp_max: `{text}` is not a number of 0 or more. 0 fits \
                             the axis to the frequencies."
                        ))
                    })?;
            }
            "-color_c_t" | "-color_g_a" | "-color_insertions" | "-color_deletions"
            | "-color_other" => {
                let colour = Colour::web(&value()?)
                    .map_err(|error| UsageError(format!("option {name}: {error}")))?;
                let style = &mut options.plots.style;
                match name {
                    "-color_c_t" => style.c_to_t = colour,
                    "-color_g_a" => style.g_to_a = colour,
                    "-color_insertions" => style.insertions = colour,
                    "-color_deletions" => style.deletions = colour,
                    _ => style.other = colour,
                }
            }
            _ => return Err(UsageError(format!("unrecognized option: {argument}"))),
        }
    }
    options.input = input.ok_or_else(|| UsageError("option -i (input file) is required".into()))?;
    options.output = output
        .ok_or_else(|| UsageError("option -o (output folder) is required".into()))?
        .into();
    Ok(Request::Run(options))
}

/// The reference names to restrict the reads to: the lines of the `-sf` file,
/// or else the comma-separated names of `-s`.
fn species(options: &Options) -> Result<Option<Vec<String>>, String> {
    let names: Vec<String> = if let Some(path) = &options.species_file {
        let text = fs::read_to_string(path)
            .map_err(|error| format!("cannot read the species file {}: {error}", path.display()))?;
        text.lines()
            .map(str::trim)
            .filter(|name| !name.is_empty())
            .map(str::to_owned)
            .collect()
    } else if let Some(list) = &options.species {
        list.split(',').map(str::to_owned).collect()
    } else {
        return Ok(None);
    };
    if names.is_empty() {
        return Err("the species list is empty".into());
    }
    for name in &names {
        // The name becomes a directory under the output folder.
        let inside = Path::new(name)
            .components()
            .all(|part| matches!(part, Component::Normal(_)));
        if name.is_empty() || !inside {
            return Err(format!(
                "reference name `{name}` cannot be used as a directory under the output folder"
            ));
        }
    }
    Ok(Some(names))
}

/// Counts and writes. An error is a message for the user.
fn run(options: &Options) -> Result<(), Failure> {
    let species = species(options).map_err(Failure::input)?;
    let threads = Threads::new(options.threads);
    let (mut input, threads) = input::open(&options.input, false, threads, 1.0)?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    if let Some((_, check)) = &reference {
        // The Java tool does not compare the two (D-20), and with MD tags it
        // does not read the reference at all. So this is no error here.
        if let Some(mismatch) = check.mismatch() {
            eprintln!(
                "  warning: the reference does not fit the input: {mismatch}. DamageProfiler 1.1 \
                 does not check this; reads without a usable MD tag get their bases from this \
                 reference all the same."
            );
        } else if let Some(note) = check.missing_note() {
            eprintln!("  note: {note}");
        }
    }
    let provider = reference
        .as_ref()
        .map(|(fasta, _)| &**fasta as &dyn ReferenceProvider);
    let groups = legacy::count_groups(
        &mut input,
        provider,
        options.only_merged,
        species.as_deref(),
        threads,
    );
    // Also when counting failed: the last read of a file that was cut off is
    // a likely place for it to fail.
    input::warn_if_cut_off(&input);
    let groups = groups.map_err(|error| match &error {
        LegacyError::Read(read) => input::read_failure(&options.input, read),
        _ => Failure::input(format!("{}: {error}", options.input)),
    })?;

    // With more than one name, the Java tool also writes a summary of them
    // all; its pages are kept until every group has been written. A name
    // given twice has its files written twice, but one page.
    let summarised = species.as_ref().is_some_and(|names| names.len() > 1);
    let mut summary = Vec::new();
    let mut summarised_names = HashSet::new();
    // One group at a time: each has its full table only while it is written.
    for group in groups {
        let directory = match &group.species {
            Some(name) => options.output.join(name),
            None => options.output.clone(),
        };
        let files = group.report(
            &options.input,
            options.threshold,
            JAVA_VERSION,
            options.compat,
        );
        fs::create_dir_all(&directory)
            .and_then(|()| files.write_to(&directory))
            .and_then(|()| {
                files
                    .plots(&options.plots, group.records, group.species.as_deref())
                    .into_iter()
                    .try_for_each(|(name, content)| fs::write(directory.join(name), content))
            })
            .map_err(|error| {
                Failure::input(format!("cannot write to {}: {error}", directory.display()))
            })?;
        report(&group, &directory);
        if summarised
            && let Some(name) = &group.species
            && summarised_names.insert(name.clone())
        {
            summary.push(files.summary_page(&options.plots, group.records, name));
        }
        if !files.order_is_known() {
            eprintln!(
                "  warning: the read lengths or edit distances are so many that the order in \
                 which DamageProfiler 1.1 writes them is not certain (D-19). Rows and JSON keys \
                 may be in another order than the Java tool's, and mean and standard deviation \
                 may differ from its values in their last digits."
            );
        }
    }
    if summarised {
        let path = options.output.join(legacy::summary_name(&options.input));
        fs::write(&path, legacy::summary_pdf(&options.input, &summary))
            .map_err(|error| Failure::input(format!("cannot write {}: {error}", path.display())))?;
        eprintln!(
            "summary of {} reference sequences written to {}",
            summary.len(),
            path.display()
        );
    }
    Ok(())
}

/// Says on standard error what was done with the reads.
fn report(group: &LegacyCounts, directory: &Path) {
    let of = group
        .species
        .as_ref()
        .map(|name| format!(" on {name}"))
        .unwrap_or_default();
    eprintln!(
        "{} reads{of} counted, files written to {}",
        group.tally.reads,
        directory.display()
    );
    let recomputed = group.recomputed - group.skipped;
    if recomputed > 0 {
        eprintln!(
            "  {recomputed} with an MD tag that does not fit the read; the reference was used instead"
        );
    }
    for read in &group.skipped_examples {
        eprintln!("  skipped, no usable reference bases: {read}");
    }
    let unnamed = group.skipped - group.skipped_examples.len() as u64;
    if unnamed > 0 {
        eprintln!("  ... and {unnamed} more skipped for the same reason");
    }
    if group.tally.reads == 0 {
        // With a list of names the Java tool leaves out a name without reads
        // and goes on; in every other case it stops with an error (D-11).
        let java = if group.species.is_some() && group.used_reads == 0 {
            "writes nothing for this name"
        } else {
            "fails here"
        };
        eprintln!("  warning: no reads to count. DamageProfiler 1.1 {java}; the files hold zeros.");
    }
}

/// Runs the command and gives its exit code.
pub fn main(arguments: &[String]) -> ExitCode {
    let options = match parse(arguments) {
        Ok(Request::Help) => {
            print!("{HELP}");
            return ExitCode::SUCCESS;
        }
        Ok(Request::Version) => {
            println!(
                "damageprofiler-rs {} (legacy mode: command line and output of DamageProfiler v{JAVA_VERSION})",
                damageprofiler_core::VERSION
            );
            return ExitCode::SUCCESS;
        }
        Ok(Request::Run(options)) => options,
        Err(UsageError(message)) => {
            eprintln!("error: {message}\n\nFor the options, run: damageprofiler-rs legacy -h");
            return ExitCode::from(exit::USAGE);
        }
    };
    match options.compat {
        Compat::Java => eprintln!(
            "damageprofiler-rs {}, legacy mode: output as DamageProfiler {JAVA_VERSION} writes \
             it, with its known defects (D-01 to D-10 in docs/deviations.md)",
            damageprofiler_core::VERSION
        ),
        Compat::Fixed => eprintln!(
            "damageprofiler-rs {}, legacy mode with --compat fixed: the files of DamageProfiler \
             {JAVA_VERSION} with D-01, D-02 and D-03 corrected (docs/deviations.md). They are \
             not identical to the Java tool's.",
            damageprofiler_core::VERSION
        ),
    }
    match run(&options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arguments(text: &str) -> Vec<String> {
        text.split_whitespace().map(str::to_owned).collect()
    }

    fn run_options(text: &str) -> Options {
        match parse(&arguments(text)) {
            Ok(Request::Run(options)) => options,
            other => panic!("{text}: {other:?}"),
        }
    }

    #[test]
    fn the_java_options_are_understood() {
        let options = run_options(
            "-i in.bam -o out -r ref.fa -t 10 -s chr1,chr2 -sf names.txt -l 100 -only_merged \
             -sslib -title T -yaxis_dp_max 0.3 -color_c_t #ff0000",
        );
        assert_eq!(options.input, "in.bam");
        assert_eq!(options.output, PathBuf::from("out"));
        assert_eq!(options.reference, Some(PathBuf::from("ref.fa")));
        assert_eq!(options.threshold, 10);
        assert_eq!(options.species.as_deref(), Some("chr1,chr2"));
        assert_eq!(options.species_file, Some(PathBuf::from("names.txt")));
        assert!(options.only_merged);
        assert_eq!(options.plots.title.as_deref(), Some("T"));
        assert_eq!(options.plots.top, 0.3);
        assert_eq!(options.plots.style.c_to_t, Colour::rgb(255, 0, 0));
        assert!(!options.plots.style.thick_g_to_a);
    }

    #[test]
    fn plot_options_that_are_no_plot_options_are_usage_errors() {
        for (text, says) in [
            ("-yaxis_dp_max -0.1", "not a number of 0 or more"),
            ("-yaxis_dp_max high", "not a number of 0 or more"),
            ("-yaxis_dp_max NaN", "not a number of 0 or more"),
            (
                "-color_g_a rgb(0,0,255)",
                "-color_g_a: `rgb(0,0,255)` is not a colour",
            ),
            ("-color_other #12345", "is not a colour"),
        ] {
            let error = parse(&arguments(&format!("-i a.sam -o out {text}"))).expect_err(text);
            assert!(error.0.contains(says), "{text}: {}", error.0);
        }
        let options = run_options("-i a.sam -o out -yaxis_dp_max 0 -color_deletions DarkGreen");
        assert_eq!(options.plots.top, 0.0);
        assert_eq!(options.plots.style.deletions, Colour::rgb(0, 100, 0));
        let defaults = run_options("-i a.sam -o out").plots;
        assert_eq!(defaults, PlotSettings::default());
        assert_eq!(defaults.top, 0.4);
    }

    #[test]
    fn defaults_and_joined_values() {
        let options = run_options("-i=a=b.sam -o=out");
        assert_eq!(options.input, "a=b.sam");
        assert_eq!(options.threshold, 25);
        assert_eq!(options.threads, 1);
        assert_eq!(run_options("-i a.sam -o out --threads 8").threads, 8);
        assert!(!options.only_merged);
        // A value that contains `=` is not taken apart.
        assert_eq!(run_options("-i a=b.sam -o out").input, "a=b.sam");
    }

    #[test]
    fn options_of_the_java_runtime_are_ignored() {
        let plain = run_options("-i in.bam -o out -t 10");
        for text in [
            "-Xmx4g -i in.bam -o out -t 10",
            "-i in.bam -o out -Xms512m -Xmx3276m -t 10",
            "-i in.bam -XX:+UseSerialGC -o out -t 10 -Djava.io.tmpdir=/tmp",
            // The start script takes them out before options get their values.
            "-i -Xmx4g in.bam -o out -t 10",
        ] {
            assert_eq!(run_options(text), plain, "{text}");
        }
        for text in ["-Xmx4g", "-i in.bam -o out -X", "-i in.bam -o out -d"] {
            assert!(parse(&arguments(text)).is_err(), "`{text}` was accepted");
        }
    }

    #[test]
    fn help_and_version_win() {
        assert_eq!(parse(&arguments("-i x -h")), Ok(Request::Help));
        assert_eq!(parse(&arguments("--help")), Ok(Request::Help));
        assert_eq!(parse(&arguments("-v")), Ok(Request::Version));
        assert_eq!(parse(&arguments("--version")), Ok(Request::Version));
    }

    #[test]
    fn wrong_command_lines_are_refused() {
        for text in [
            "",
            "-i in.bam",
            "-o out",
            "-i in.bam -o",
            "-i in.bam -o out -bogus",
            "-i in.bam -o out -t many",
            "-i in.bam -o out -t 0",
            "-i in.bam -o out -t 101",
            "-i in.bam -o out -l 50",
            "-i in.bam -o out -l 200",
            "-i in.bam -o out --threads 0",
            "-i in.bam -o out --threads 257",
            "-i in.bam -o out --threads many",
            "-i in.bam -o out extra",
        ] {
            assert!(parse(&arguments(text)).is_err(), "`{text}` was accepted");
        }
    }

    #[test]
    fn species_names_must_stay_inside_the_output_folder() {
        let with = |species: &str| Options {
            species: Some(species.to_owned()),
            ..Options::default()
        };
        assert_eq!(
            species(&with("chr1,chr2")),
            Ok(Some(vec!["chr1".into(), "chr2".into()]))
        );
        assert_eq!(
            species(&with("gi|15826865|ref|NC_002677.1|")),
            Ok(Some(vec!["gi|15826865|ref|NC_002677.1|".into()]))
        );
        assert!(species(&with("../elsewhere")).is_err());
        assert!(species(&with("/etc")).is_err());
        assert!(species(&with("chr1,,chr2")).is_err());
        assert_eq!(species(&Options::default()), Ok(None));
    }
}
