//! `fit`: the parameters of the damage model of Briggs et al., in the
//! formulation of mapDamage, that make the counts of a run of `profile` most
//! likely, with 95% confidence intervals, for all reads and for each group.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Args, ValueEnum};
use damageprofiler_core::briggs::{
    Composition, Data, Estimate, Fit, FitOptions, Model, NickModel, Smoother, fit, pairs_from,
};
use damageprofiler_core::counts::{Counts, End};
use damageprofiler_core::library::{Strandedness, Treatment};
use serde_json::{Value, json};

use crate::input::Failure;
use crate::report::{summary, text_of};

/// Positions from each end that are fitted unless told otherwise, as in
/// mapDamage.
const POSITIONS: u32 = 12;

/// Where the share of the damage that shows as C>T comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Nicks {
    /// The data, smoothed along the read
    Smoothed,
    /// The data as they are
    Raw,
    /// All at the 5' end, none at the 3' end
    Fixed,
}

/// Options of `fit`.
#[derive(Args, Debug)]
pub struct Options {
    /// The summary file of a run of profile, damageprofiler-rs.json, or - for
    /// standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// Directory for fit.tsv and fit.json; it is created if it does not exist
    #[arg(short, long, value_name = "DIR")]
    outdir: PathBuf,

    /// Positions from each end to fit, at most the window of the run. 12, or
    /// the window if it is smaller, unless given
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..=10_000))]
    positions: Option<u32>,

    /// Substitutions after Jukes and Cantor in place of HKY85: all bases
    /// equally frequent, and transversions as frequent as transitions
    #[arg(long)]
    jukes_cantor: bool,

    /// Where the share of the damage that shows as C>T comes from, for a
    /// double-stranded library
    #[arg(long, value_enum, default_value = "smoothed")]
    nicks: Nicks,

    /// Fit the overhangs of the 3' end on their own
    #[arg(long)]
    different_overhangs: bool,
}

fn usage(message: String) -> Failure {
    Failure {
        code: crate::exit::USAGE,
        message,
    }
}

/// A number with six significant digits, `inf` for one without limit.
fn number(value: f64) -> String {
    let rounded: f64 = format!("{value:.5e}").parse().expect("a number");
    format!("{rounded}")
}

/// The same number for JSON, which has no infinity: `null`.
fn json_number(value: f64) -> Value {
    number(value)
        .parse::<f64>()
        .map_or(Value::Null, Value::from)
}

/// The bases A, C, G and T under the reads at the fitted positions.
fn bases_under_reads(counts: &Counts, positions: u32) -> [u64; 4] {
    let mut bases = [0; 4];
    for end in [End::Five, End::Three] {
        for pairs in pairs_from(counts, end, positions) {
            for (sum, row) in bases.iter_mut().zip(pairs) {
                *sum += row.iter().sum::<u64>();
            }
        }
    }
    bases
}

/// What was fitted for a group.
struct Fitted {
    stratum: String,
    reads: u64,
    fell_back: bool,
    fit: Option<Fit>,
}

fn run(options: &Options) -> Result<(), Failure> {
    let content = text_of(&options.input)?;
    let summary = summary(&options.input, &content)?;
    let window = summary.window();
    let positions = match options.positions {
        Some(positions) if positions > window => {
            return Err(usage(format!(
                "--positions {positions} is more than the {window} positions counted in {}",
                options.input.display()
            )));
        }
        Some(positions) => positions,
        None => POSITIONS.min(window),
    };
    let library = summary.library();
    let single_stranded = library.strandedness == Strandedness::Single;
    if single_stranded && options.nicks != Nicks::Smoothed {
        return Err(usage(
            "--nicks is for a double-stranded library; that of the run is single-stranded, \
             where all damage shows as C>T"
                .to_owned(),
        ));
    }
    let (nick_model, nicks) = if single_stranded {
        (NickModel::SingleStranded, "single-stranded")
    } else {
        match options.nicks {
            Nicks::Smoothed => (NickModel::Smoothed, "smoothed"),
            Nicks::Raw => (NickModel::Raw, "raw"),
            Nicks::Fixed => (NickModel::Fixed, "fixed"),
        }
    };
    if nick_model == NickModel::Smoothed
        && !(Smoother::MIN..=Smoother::MAX).contains(&(positions as usize))
    {
        return Err(usage(format!(
            "nick frequencies can be smoothed over {} to {} positions, not {positions}; \
             --nicks raw or fixed takes any number",
            Smoother::MIN,
            Smoother::MAX
        )));
    }

    // The composition of the genome, or what stands in for it.
    let (source, bases) = if options.jukes_cantor {
        ("equal", [1; 4])
    } else if let Some(bases) = summary.reference_composition() {
        ("reference", bases)
    } else {
        ("reads", bases_under_reads(&summary.all().counts, positions))
    };
    let all: u64 = bases.iter().sum();
    let shares = bases.map(|base| base as f64 / all as f64);
    let composition = Composition::new(shares).ok();
    if composition.is_none() && summary.all().reads > 0 {
        return Err(Failure::input(format!(
            "{}: HKY85 needs all four bases in the reference, which has {} A, {} C, {} G and {} T; \
             --jukes-cantor does not",
            options.input.display(),
            bases[0],
            bases[1],
            bases[2],
            bases[3]
        )));
    }
    if source == "reads" && composition.is_some() {
        eprintln!(
            "note: the run had no reference file, so the composition of the genome is taken from \
             the reference bases under the reads"
        );
    }
    if library.treatment != Treatment::None {
        eprintln!(
            "note: the library was treated with UDG; the model knows no treatment, so the \
             estimates describe the damage that is left"
        );
    }

    let fit_options = FitOptions {
        rho_is_one: options.jukes_cantor,
        different_overhangs: options.different_overhangs,
    };
    let fit_one = |stratum: &str, reads: u64, counts: &Counts| -> Result<Fitted, Failure> {
        let mut fell_back = false;
        let mut result = None;
        if let Some(composition) = composition {
            let model = Data::both(
                &pairs_from(counts, End::Five, positions),
                &pairs_from(counts, End::Three, positions),
            )
            .and_then(|data| Model::new(data, composition, nick_model))
            .map_err(|error| Failure::input(error.to_string()))?;
            result = fit(&model, fit_options);
            fell_back = model.nicks().fell_back();
        }
        Ok(Fitted {
            stratum: stratum.to_owned(),
            reads,
            fell_back,
            fit: result,
        })
    };
    let mut fitted = vec![fit_one("all", summary.all().reads, &summary.all().counts)?];
    for (name, tally) in summary.groups() {
        fitted.push(fit_one(name, tally.reads, &tally.counts)?);
    }

    let mut table = String::from("stratum\treads\tparameter\testimate\tlower\tupper\n");
    let mut strata = Vec::new();
    for Fitted {
        stratum,
        reads,
        fell_back,
        fit,
    } in &fitted
    {
        let estimates = fit.as_ref().map_or(&[][..], |fit| &fit.estimates);
        for Estimate {
            parameter,
            value,
            lower,
            upper,
        } in estimates
        {
            writeln!(
                table,
                "{stratum}\t{reads}\t{}\t{}\t{}\t{}",
                parameter.name(),
                value.map_or_else(|| "NA".to_owned(), number),
                number(*lower),
                number(*upper)
            )
            .expect("writing to a string");
        }
        let parameters: serde_json::Map<String, Value> = estimates
            .iter()
            .map(|estimate| {
                (
                    estimate.parameter.name().to_owned(),
                    json!({
                        "estimate": estimate.value.map_or(Value::Null, json_number),
                        "lower": json_number(estimate.lower),
                        "upper": json_number(estimate.upper),
                    }),
                )
            })
            .collect();
        strata.push(json!({
            "name": stratum,
            "reads": reads,
            "nicks": if *fell_back { "fixed" } else { nicks },
            "log_likelihood": fit.as_ref().map(|fit| fit.log_likelihood),
            "parameters": parameters,
        }));
    }
    let document = json!({
        "tool_name": "damageprofiler-rs",
        "tool_version": damageprofiler_core::VERSION,
        "format_version": "0.1",
        "input": options.input.to_string_lossy(),
        "settings": {
            "command": "fit",
            "positions": positions,
            "substitutions": if options.jukes_cantor { "jukes-cantor" } else { "hky85" },
            "composition": {
                "from": source,
                "A": bases[0], "C": bases[1], "G": bases[2], "T": bases[3],
            },
            "nicks": nicks,
            "different_overhangs": options.different_overhangs,
            "confidence": 0.95,
        },
        "strata": strata,
    });
    let json = serde_json::to_string_pretty(&document).expect("written to a string") + "\n";
    fs::create_dir_all(&options.outdir)
        .and_then(|()| fs::write(options.outdir.join("fit.tsv"), table))
        .and_then(|()| fs::write(options.outdir.join("fit.json"), json))
        .map_err(|error| {
            Failure::input(format!(
                "cannot write to {}: {error}",
                options.outdir.display()
            ))
        })?;

    let empty = fitted.iter().filter(|group| group.fit.is_none()).count();
    if empty > 0 {
        eprintln!("warning: nothing to fit in {empty} of {}", of(fitted.len()));
    }
    let fell_back = fitted.iter().filter(|group| group.fell_back).count();
    if fell_back > 0 {
        eprintln!(
            "note: too few C>T and G>A at some position for nick frequencies from the data in \
             {fell_back} of {}; they are fixed there: C>T at the 5' end, G>A at the 3' end",
            of(fitted.len())
        );
    }
    eprintln!("2 files written to {}", options.outdir.display());
    Ok(())
}

/// `n` sets of reads: all reads, and the groups.
fn of(n: usize) -> String {
    match n {
        1 => "1 (all reads)".to_owned(),
        n => format!("{n} (all reads and {} groups)", n - 1),
    }
}

/// Runs the command and gives its exit code.
pub fn main(options: &Options) -> ExitCode {
    match run(options) {
        Ok(()) => ExitCode::SUCCESS,
        Err(failure) => {
            eprintln!("error: {}", failure.message);
            ExitCode::from(failure.code)
        }
    }
}
