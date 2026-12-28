//! The `trim` command: mask or soft-clip the ends of reads.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use damageprofiler_core::counts::End;
use damageprofiler_core::library::{Library, Treatment};
use damageprofiler_core::pass::Skipped;
use damageprofiler_core::program::no_longer_sorted;
use damageprofiler_core::reference::ReferenceProvider;
use damageprofiler_core::trim::{self, Action, Lengths, Rules, TooDeep, Totals};

use crate::input::{self, Failure};
use crate::output::{self, OutputFormat, same_file, usage};
use crate::profile::{LibraryType, Udg, library};
use crate::report;

/// Options of `trim`.
#[derive(Args, Debug)]
#[command(after_help = "\
How many bases to trim comes from --length-5p and --length-3p, else from \
--profile, else from --treatment. One of them is needed.")]
pub struct Options {
    /// Alignments to trim: a SAM, BAM or CRAM file, or - for standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// File for the reads, or - for standard output. SAM, BAM or CRAM by the
    /// end of its name
    #[arg(short, long, value_name = "FILE")]
    output: PathBuf,

    /// Format of --output, whatever its name; BAM on standard output unless
    /// given
    #[arg(long, value_name = "FORMAT")]
    output_format: Option<OutputFormat>,

    /// Reference the reads were aligned to, as FASTA. Needed for CRAM, and for
    /// --only-damage with reads without an MD tag
    #[arg(short, long, value_name = "FASTA")]
    reference: Option<PathBuf>,

    /// Bases to trim at the 5' end
    #[arg(long, value_name = "N")]
    length_5p: Option<u32>,

    /// Bases to trim at the 3' end
    #[arg(long, value_name = "N")]
    length_3p: Option<u32>,

    /// Trim as far as this file, damageprofiler-rs.json of `profile`, shows
    /// damage above --max-frequency at each end
    #[arg(long, value_name = "FILE")]
    profile: Option<PathBuf>,

    /// How much damage may be left: trimming ends before the first position
    /// whose frequency of damage in --profile is this or less
    #[arg(long, value_name = "FREQUENCY", default_value_t = 0.01, requires = "profile",
          value_parser = frequency)]
    max_frequency: f64,

    /// Which strands the library was built from. Damage is C>T at both ends of
    /// a single-stranded library, and G>A at the 3' end of a double-stranded
    /// one. That of --profile unless given, else ds
    #[arg(long, value_name = "TYPE")]
    library: Option<LibraryType>,

    /// Treatment with uracil-DNA glycosylase (UDG). Without other lengths, 10
    /// bases are trimmed at each end after none and 2 after half; full leaves
    /// no ends to trim. That of --profile unless given, else none
    #[arg(long, value_name = "UDG")]
    treatment: Option<Udg>,

    /// Soft-clip the bases instead of masking them. The positions of reads
    /// change, so the output has to be sorted again
    #[arg(long)]
    soft_clip: bool,

    /// Mask only bases that damage can have changed: those aligned to a C at
    /// the 5' end, and to a G, or a C with --library ss, at the 3' end; after
    /// UDG only those that keep their damage
    #[arg(long, conflicts_with_all = ["soft_clip", "compat"])]
    only_damage: bool,

    /// Trim by the rules of another tool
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
    /// trimBam of bamUtil 1.0.15. Hard-clipped bases do not count, both ends
    /// of every read are trimmed, unmapped reads are masked too, and the MD
    /// and NM tags stay as they were
    #[value(name = "bamutil-1.0.15")]
    BamUtil,
}

fn frequency(text: &str) -> Result<f64, String> {
    text.parse()
        .ok()
        .filter(|value| (0.0..=1.0).contains(value))
        .ok_or_else(|| "not a number from 0 to 1".to_owned())
}

/// What to trim, as the options say it.
struct Work {
    lengths: Lengths,
    library: Library,
}

/// Says why `--profile` gives no length.
fn too_deep(path: &Path, limit: f64, error: TooDeep) -> Failure {
    let (end, option) = match error.end {
        End::Five => ("5'", "--length-5p"),
        End::Three => ("3'", "--length-3p"),
    };
    let positions = error.positions;
    let why = match error.lowest {
        Some(lowest) => format!(
            "the damage at the {end} end does not fall to {limit} within the {positions} \
             positions of the file; the lowest frequency is {lowest:.4}. Give a higher \
             --max-frequency, or {option}, or a profile with a larger --window"
        ),
        None => format!("it has no bases that show the damage at the {end} end; give {option}"),
    };
    Failure::input(format!("{}: {why}", path.display()))
}

/// The lengths and the kind of library.
fn work(options: &Options) -> Result<Work, Failure> {
    let given = (options.length_5p, options.length_3p);
    let chosen = |default: Library| Library {
        strandedness: options.library.map_or(default.strandedness, |kind| {
            library(kind, Udg::None).strandedness
        }),
        treatment: options.treatment.map_or(default.treatment, |treatment| {
            library(LibraryType::Ds, treatment).treatment
        }),
    };
    if let Some(path) = &options.profile {
        let content = report::text_of(path)?;
        let summary = report::summary(path, &content)?;
        let library = chosen(summary.library());
        // The damage among the bases that are masked: all, unless told
        // otherwise.
        let looked_at = Library {
            treatment: if options.only_damage {
                library.treatment
            } else {
                Treatment::None
            },
            ..library
        };
        let limit = options.max_frequency;
        let depth = |end, given: Option<u32>| match given {
            Some(length) => Ok(length),
            None => trim::depth(&summary.all().counts, looked_at, end, limit)
                .map_err(|error| too_deep(path, limit, error)),
        };
        return Ok(Work {
            lengths: Lengths {
                five: depth(End::Five, given.0)?,
                three: depth(End::Three, given.1)?,
            },
            library,
        });
    }
    let library = chosen(Library::default());
    let preset = match (options.treatment, given) {
        (Some(_), _) => trim::preset(library.treatment),
        (None, (None, None)) => {
            return Err(usage(
                "how many bases to trim? Give --length-5p and --length-3p, --treatment or \
                 --profile",
            ));
        }
        (None, _) => Some(0),
    };
    let length = |given: Option<u32>| {
        given.or(preset).ok_or_else(|| {
            usage(
                "after --treatment full, damage is left at methylated bases wherever they are, \
                 and not at the ends; give --length-5p and --length-3p to trim nevertheless",
            )
        })
    };
    Ok(Work {
        lengths: Lengths {
            five: length(given.0)?,
            three: length(given.1)?,
        },
        library,
    })
}

fn run(options: &Options) -> Result<(Totals, Lengths), Failure> {
    let format = output::format(
        &options.output,
        options.output_format,
        "--output-format",
        options.reference.is_some(),
    )?;
    if let Some(profile) = &options.profile
        && same_file(&options.output, profile)
    {
        return Err(usage("--output and --profile are the same file"));
    }
    if options.input == Path::new("-") && options.profile.as_deref() == Some(Path::new("-")) {
        return Err(usage("--input and --profile are both standard input"));
    }
    let Work { lengths, library } = work(options)?;
    let action = if options.soft_clip {
        Action::Clip
    } else if options.only_damage {
        Action::MaskDamage(library)
    } else {
        Action::Mask
    };
    let rules = match options.compat {
        Some(Compat::BamUtil) => Rules::BamUtil,
        None => Rules::Native,
    };

    let input_name = options.input.to_string_lossy();
    let (threads, packers) = output::share(options.threads, Some(format));
    let (mut input, threads) = input::open(&input_name, true, threads, 1.0)?;
    let reference = input::open_reference(options.reference.as_deref(), &mut input)?;
    let fasta = output::fitting(reference)?;
    input.keep_tags();
    let mut header = input.header_text();
    if action == Action::Clip && rules == Rules::Native {
        header = no_longer_sorted(&header);
    }
    // Everything that can be wrong with the command line and the input is
    // known by now, before a file is overwritten.
    let writer = output::writer(
        &options.output,
        &options.input,
        format,
        &header,
        fasta.clone(),
        packers,
    )?;
    let done = trim::trim(
        &mut input,
        fasta
            .as_deref()
            .map(|fasta| fasta as &dyn ReferenceProvider),
        lengths,
        action,
        rules,
        threads,
        writer,
    );
    input::warn_if_cut_off(&input);
    let totals = done.map_err(|error| output::failure(&input_name, &error))?;
    Ok((totals, lengths))
}

/// Says on standard error what was done.
fn report(totals: &Totals, lengths: Lengths, options: &Options) {
    let done = if options.soft_clip {
        "clipped"
    } else {
        "masked"
    };
    eprintln!(
        "{} of {} records trimmed, {} bases {done}; written to {}",
        totals.trimmed,
        totals.records,
        totals.bases,
        options.output.display()
    );
    let only = if options.only_damage {
        ", of these only bases that damage can have changed"
    } else {
        ""
    };
    eprintln!(
        "  {} bases at the 5' end and {} at the 3' end{only}",
        lengths.five, lengths.three
    );
    if options.compat.is_some() {
        eprintln!("  as trimBam of bamUtil 1.0.15 trims them");
    }
    if totals.unmapped > 0 {
        eprintln!(
            "  {} have no aligned base left and are unmapped now",
            totals.unmapped
        );
    }
    for (reason, count) in Skipped::ALL.iter().zip(totals.skipped) {
        if count > 0 {
            eprintln!("  {count} left as they were: {reason}");
        }
    }
    if totals.untagged > 0 {
        eprintln!(
            "  {} lost their MD or NM tag, which cannot be worked out again without --reference",
            totals.untagged
        );
    }
    if options.soft_clip && totals.trimmed > 0 {
        eprintln!(
            "  note: positions have changed; sort the output, and for pairs run samtools \
             fixmate, before it is indexed"
        );
    }
    output::warn_of_tags(totals.md_differs);
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok((totals, lengths)) => {
            report(&totals, lengths, options);
            ExitCode::SUCCESS
        }
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
