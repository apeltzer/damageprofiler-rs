//! `fit`: the parameters of the damage model of Briggs et al., in the
//! formulation of mapDamage, that make the counts of a run of `profile` most
//! likely, with 95% confidence intervals, for all reads and for each group;
//! with `--mcmc` also draws from their posterior distribution.

use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use clap::{Args, ValueEnum};
use damageprofiler_core::briggs::mcmc::{
    Chain, ChainOptions, iterations_csv, quantile, sample, summarise, summary_csv,
};
use damageprofiler_core::briggs::predict::{
    Correction, Predictions, correction, correction_csv, predictions,
};
use damageprofiler_core::briggs::{
    Composition, Data, Estimate, Fit, FitOptions, Model, NickModel, Smoother, fit, pairs_from,
};
use damageprofiler_core::counts::{Counts, End};
use damageprofiler_core::decay::{self, Decay, Interval, q_values};
use damageprofiler_core::library::{Library, Strandedness, Treatment};
use damageprofiler_core::mapdamage;
use damageprofiler_core::plot::{self, chain::Trace};
use serde_json::{Value, json};

use crate::input::Failure;
use crate::report::{summary, text_of};

/// Positions from each end that are fitted unless told otherwise, as in
/// mapDamage.
const POSITIONS: u32 = 12;

/// Version of the layout of `fit.json`, described by the schema
/// `schema/fit-<version>.schema.json`.
const FORMAT_VERSION: &str = "1.0";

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

/// Which ends are fitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Ends {
    /// The 5' and the 3' end
    Both,
    /// The 5' end alone
    #[value(name = "5p")]
    Five,
    /// The 3' end alone
    #[value(name = "3p")]
    Three,
}

impl Ends {
    const fn list(self) -> &'static [End] {
        match self {
            Self::Both => &[End::Five, End::Three],
            Self::Five => &[End::Five],
            Self::Three => &[End::Three],
        }
    }

    const fn name(self) -> &'static str {
        match self {
            Self::Both => "both",
            Self::Five => "5p",
            Self::Three => "3p",
        }
    }
}

/// A layout of another tool that `--emit` writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
enum Format {
    /// Stats_out_MCMC_iter.csv, Stats_out_MCMC_iter_summ_stat.csv,
    /// Stats_out_MCMC_correct_prob.csv, and the plots Stats_out_MCMC_trace.pdf,
    /// Stats_out_MCMC_hist.pdf and Stats_out_MCMC_post_pred.pdf of mapDamage
    /// 2.2.3, of all reads, in compat/mapdamage/results_<input name>/
    #[value(name = "mapdamage-2.2.3")]
    MapDamage,
}

/// Options of `fit`.
#[derive(Args, Debug)]
pub struct Options {
    /// The summary file of a run of profile, damageprofiler-rs.json, or - for
    /// standard input
    #[arg(short, long, value_name = "FILE")]
    input: PathBuf,

    /// Directory for fit.tsv, decay.tsv and fit.json; it is created if it does not exist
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

    /// Which ends to fit
    #[arg(long, value_enum, default_value = "both")]
    ends: Ends,

    /// Threads for the groups. The files are the same for any number
    #[arg(short = '@', long, value_name = "N", default_value_t = 1,
          value_parser = clap::value_parser!(u32).range(1..=crate::input::MOST_THREADS as i64))]
    threads: u32,

    /// Also draw from the posterior distribution of the parameters, with the
    /// Markov chain and the priors of mapDamage, and write posterior.tsv and
    /// correction.tsv
    #[arg(long, help_heading = "Posterior distribution")]
    mcmc: bool,

    /// Seed of the random numbers. The same seed gives the same draws
    #[arg(
        long,
        value_name = "SEED",
        default_value = "0",
        requires = "mcmc",
        help_heading = "Posterior distribution"
    )]
    seed: u64,

    /// Iterations that are kept
    #[arg(long = "iter", value_name = "N", default_value = "50000", requires = "mcmc",
          value_parser = clap::value_parser!(u32).range(2..=10_000_000),
          help_heading = "Posterior distribution")]
    iterations: u32,

    /// Iterations of each round of burn-in
    #[arg(long = "burn", value_name = "N", default_value = "10000", requires = "mcmc",
          value_parser = clap::value_parser!(u32).range(0..=10_000_000),
          help_heading = "Posterior distribution")]
    burn_in: u32,

    /// Rounds of burn-in, after each of which the sizes of the steps are
    /// adjusted; 0 is one round without
    #[arg(long, value_name = "N", default_value = "10", requires = "mcmc",
          value_parser = clap::value_parser!(u32).range(0..=1_000),
          help_heading = "Posterior distribution")]
    adjust: u32,

    /// Draw the dispersion of the lengths of overhangs too, which are
    /// negative binomial then and not geometric
    #[arg(
        long = "var-disp",
        requires = "mcmc",
        help_heading = "Posterior distribution"
    )]
    varying_dispersion: bool,

    /// Also write the files of another tool
    #[arg(
        long,
        value_enum,
        value_name = "FORMAT",
        requires = "mcmc",
        help_heading = "Posterior distribution"
    )]
    emit: Option<Format>,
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

/// A probability with six significant digits, short also if it is very small.
fn probability(value: f64) -> String {
    if value == 0.0 || value >= 1e-4 {
        number(value)
    } else {
        let rounded: f64 = format!("{value:.5e}").parse().expect("a number");
        format!("{rounded:e}")
    }
}

/// How often the bases that show the damage of the library were covered and
/// damaged at the fitted positions, those of the 5' end first.
fn damage_rows(counts: &Counts, library: Library, ends: Ends, positions: u32) -> Vec<decay::Row> {
    ends.list()
        .iter()
        .flat_map(|&end| (0..positions).map(move |distance| (end, distance)))
        .map(|(end, distance)| {
            let (covered, damaged) = library.counted(counts, end, distance);
            decay::Row {
                distance,
                covered,
                damaged,
            }
        })
        .collect()
}

/// The bases A, C, G and T under the reads at the fitted positions.
fn bases_under_reads(counts: &Counts, ends: Ends, positions: u32) -> [u64; 4] {
    let mut bases = [0; 4];
    for &end in ends.list() {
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
    /// The reference bases that show damage under the reads, and how many do.
    damage: (u64, u64),
    decay: Option<Decay>,
    posterior: Option<Posterior>,
}

/// The posterior distribution of a parameter as it is reported.
struct Row {
    name: &'static str,
    /// Mean, standard deviation, median, and the ends of the central 95%.
    numbers: [f64; 5],
    effective_draws: f64,
    acceptance: f64,
}

struct Posterior {
    rows: Vec<Row>,
    /// How likely a substitution is damage, at each position.
    correction: Vec<Correction>,
    /// The draws and what they predict, for the files of mapDamage alone.
    kept: Option<(Chain, Vec<Predictions>)>,
}

/// Draws of which the posterior-predictive plot is made, as in mapDamage.
const PREDICTED: usize = 10_000;

impl Posterior {
    fn new(model: &Model, chain: Chain, keep: Option<u64>) -> Self {
        let rows = chain
            .parameters
            .iter()
            .map(|&parameter| {
                let mut draws = chain.values(parameter);
                let summary = summarise(&draws);
                draws.sort_by(f64::total_cmp);
                Row {
                    name: parameter.name(),
                    numbers: [
                        summary.mean,
                        summary.standard_deviation,
                        quantile(&draws, 0.5),
                        quantile(&draws, 0.025),
                        quantile(&draws, 0.975),
                    ],
                    effective_draws: summary.effective_draws,
                    acceptance: summary.acceptance,
                }
            })
            .collect();
        Self {
            rows,
            correction: correction(model, &chain),
            kept: keep.map(|seed| {
                let predicted = predictions(model, &chain, PREDICTED, seed);
                (chain, predicted)
            }),
        }
    }
}

/// Effective draws below which a posterior distribution is called unsure.
const FEW_DRAWS: f64 = 100.0;

/// Runs `work` for the numbers below `n` on some threads; the results are in
/// the order of the numbers.
fn on_threads<T: Send>(n: usize, threads: u32, work: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(n));
    std::thread::scope(|scope| {
        for _ in 0..(threads as usize).min(n) {
            scope.spawn(|| {
                loop {
                    let index = next.fetch_add(1, Ordering::Relaxed);
                    if index >= n {
                        break;
                    }
                    let result = work(index);
                    results
                        .lock()
                        .expect("no thread panicked")
                        .push((index, result));
                }
            });
        }
    });
    let mut results = results.into_inner().expect("no thread panicked");
    results.sort_by_key(|&(index, _)| index);
    results.into_iter().map(|(_, result)| result).collect()
}

/// The files of mapDamage, by name.
fn mapdamage_files(
    chain: &Chain,
    correction: &[Correction],
    predicted: &[Predictions],
    five_prime: usize,
    input: &str,
) -> Vec<(&'static str, Vec<u8>)> {
    let columns = chain.columns();
    let traces: Vec<Trace<'_>> = columns
        .iter()
        .map(|(name, draws)| Trace { name, draws })
        .collect();
    let trace = plot::chain::traces("Draws from the posterior distribution", input, &traces);
    let histogram = plot::chain::histograms("Posterior distribution", input, &traces);
    let prediction =
        plot::predictive::predictive("Posterior prediction", input, predicted, five_prime);
    vec![
        (
            "Stats_out_MCMC_iter.csv",
            iterations_csv(&columns).into_bytes(),
        ),
        (
            "Stats_out_MCMC_iter_summ_stat.csv",
            summary_csv(&columns).into_bytes(),
        ),
        (
            "Stats_out_MCMC_trace.pdf",
            plot::pdf("Draws from the posterior distribution", &[&trace]),
        ),
        (
            "Stats_out_MCMC_hist.pdf",
            plot::pdf("Posterior distribution", &[&histogram]),
        ),
        (
            "Stats_out_MCMC_post_pred.pdf",
            plot::pdf("Posterior prediction", &[&prediction]),
        ),
        (
            "Stats_out_MCMC_correct_prob.csv",
            correction_csv(correction, five_prime).into_bytes(),
        ),
    ]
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
    if options.different_overhangs && options.ends != Ends::Both {
        return Err(usage(
            "--different-overhangs needs both ends, not --ends 5p or 3p".to_owned(),
        ));
    }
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
        (
            "reads",
            bases_under_reads(&summary.all().counts, options.ends, positions),
        )
    };
    let all: u64 = bases.iter().sum();
    let shares = bases.map(|base| base as f64 / all as f64);
    let composition = Composition::new(shares).ok();
    // That the reads show no base of a kind is a matter of their number, but
    // that a reference has none is a mistake.
    if composition.is_none() && source == "reference" && summary.all().reads > 0 {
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
    let chain_options = options.mcmc.then_some(ChainOptions {
        seed: options.seed,
        adjust: options.adjust,
        burn_in: options.burn_in,
        iterations: options.iterations,
        varying_dispersion: options.varying_dispersion,
    });
    let fit_one = |stratum: &str, reads: u64, counts: &Counts| -> Result<Fitted, Failure> {
        let mut fell_back = false;
        let mut result = None;
        let mut posterior = None;
        if let Some(composition) = composition {
            let five = || pairs_from(counts, End::Five, positions);
            let three = || pairs_from(counts, End::Three, positions);
            let model = match options.ends {
                Ends::Both => Data::both(&five(), &three()),
                Ends::Five => Data::five_prime(&five()),
                Ends::Three => Data::three_prime(&three()),
            }
            .and_then(|data| Model::new(data, composition, nick_model))
            .map_err(|error| Failure::input(error.to_string()))?;
            result = fit(&model, fit_options);
            fell_back = model.nicks().fell_back();
            if let (Some(chain_options), Some(fit)) = (&chain_options, &result) {
                let chain = sample(&model, fit, fit_options, chain_options);
                let keep = options.emit.is_some() && stratum == "all";
                posterior = Some(Posterior::new(&model, chain, keep.then_some(options.seed)));
            }
        }
        let rows = damage_rows(counts, library, options.ends, positions);
        Ok(Fitted {
            stratum: stratum.to_owned(),
            reads,
            fell_back,
            fit: result,
            damage: rows.iter().fold((0, 0), |sum, row| {
                (sum.0 + row.covered, sum.1 + row.damaged)
            }),
            decay: decay::fit(&rows),
            posterior,
        })
    };
    let groups: Vec<_> = summary.groups().collect();
    let fitted = on_threads(groups.len() + 1, options.threads, |index| {
        match index.checked_sub(1) {
            None => fit_one("all", summary.all().reads, &summary.all().counts),
            Some(index) => {
                let (name, tally) = &groups[index];
                fit_one(name, tally.reads, &tally.counts)
            }
        }
    })
    .into_iter()
    .collect::<Result<Vec<_>, _>>()?;

    let mut table = String::from("stratum\treads\tparameter\testimate\tlower\tupper\n");
    let mut draws = String::from(
        "stratum\treads\tparameter\tmean\tsd\tmedian\tlower\tupper\teffective_draws\tacceptance\n",
    );
    let mut corrections = String::from("stratum\tend\tposition\tC>T\tG>A\n");
    // Of the rows of the data, those of the 5' end come first.
    let five_prime = match options.ends {
        Ends::Both | Ends::Five => positions as usize,
        Ends::Three => 0,
    };
    let mut decays = String::from(
        "stratum\treads\tcovered\tdamaged\tamplitude\tamplitude_lower\tamplitude_upper\t\
         decay\tdecay_lower\tdecay_upper\tbackground\tbackground_lower\tbackground_upper\t\
         constant\tstatistic\tp_value\tq_value\n",
    );
    // All reads are no finding of their own next to the groups.
    let p_values: Vec<Option<f64>> = fitted
        .iter()
        .skip(1)
        .map(|group| group.decay.map(|decay| decay.p_value))
        .collect();
    let q_values = std::iter::once(None).chain(q_values(&p_values));
    let unknown: Vec<Estimate> = fit_options
        .parameters()
        .into_iter()
        .map(Estimate::unknown)
        .collect();
    let mut few = 0;
    let mut strata = Vec::new();
    for (
        Fitted {
            stratum,
            reads,
            fell_back,
            fit,
            damage,
            decay,
            posterior,
        },
        q_value,
    ) in fitted.iter().zip(q_values)
    {
        let estimates = fit.as_ref().map_or(&unknown, |fit| &fit.estimates);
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
        let mut stratum_json = json!({
            "name": stratum,
            "reads": reads,
            "nicks": if *fell_back { "fixed" } else { nicks },
            "log_likelihood": fit.as_ref().map(|fit| fit.log_likelihood),
            "parameters": parameters,
        });
        let of = |interval: fn(&Decay) -> Interval| {
            decay.as_ref().map_or((None, Interval::ANY), |decay| {
                let interval = interval(decay);
                (interval.known(), (interval.lower, interval.upper))
            })
        };
        let intervals = [
            ("amplitude", of(|decay| decay.amplitude)),
            ("decay", of(|decay| decay.decay)),
            ("background", of(|decay| decay.background)),
        ];
        write!(decays, "{stratum}\t{reads}\t{}\t{}", damage.0, damage.1)
            .expect("writing to a string");
        let mut object = serde_json::Map::new();
        object.insert("covered".to_owned(), damage.0.into());
        object.insert("damaged".to_owned(), damage.1.into());
        for (name, (value, (lower, upper))) in intervals {
            write!(
                decays,
                "\t{}\t{}\t{}",
                value.map_or_else(|| "NA".to_owned(), number),
                number(lower),
                number(upper)
            )
            .expect("writing to a string");
            object.insert(
                name.to_owned(),
                json!({
                    "estimate": value.map_or(Value::Null, json_number),
                    "lower": json_number(lower),
                    "upper": json_number(upper),
                }),
            );
        }
        for (name, value, written) in [
            (
                "constant",
                decay.map(|decay| decay.constant),
                number as fn(f64) -> String,
            ),
            ("statistic", decay.map(|decay| decay.statistic), number),
            ("p_value", decay.map(|decay| decay.p_value), probability),
            ("q_value", q_value, probability),
        ] {
            let text = value.map_or_else(|| "NA".to_owned(), written);
            write!(decays, "\t{text}").expect("writing to a string");
            object.insert(name.to_owned(), value.map_or(Value::Null, json_number));
        }
        decays.push('\n');
        stratum_json["decay"] = Value::Object(object);
        if options.mcmc {
            stratum_json["posterior"] = Value::Null;
            stratum_json["correction"] = Value::Null;
        }
        if let Some(posterior) = posterior {
            let mut object = serde_json::Map::new();
            for row in &posterior.rows {
                write!(draws, "{stratum}\t{reads}\t{}", row.name).expect("writing to a string");
                for value in row.numbers {
                    write!(draws, "\t{}", number(value)).expect("writing to a string");
                }
                writeln!(
                    draws,
                    "\t{:.0}\t{}",
                    row.effective_draws,
                    number(row.acceptance)
                )
                .expect("writing to a string");
                let [mean, sd, median, lower, upper] = row.numbers.map(json_number);
                object.insert(
                    row.name.to_owned(),
                    json!({
                        "mean": mean, "sd": sd, "median": median, "lower": lower, "upper": upper,
                        "effective_draws": json_number(row.effective_draws.round()),
                        "acceptance": json_number(row.acceptance),
                    }),
                );
            }
            few += usize::from(
                posterior
                    .rows
                    .iter()
                    .any(|row| row.effective_draws < FEW_DRAWS),
            );
            stratum_json["posterior"] = Value::Object(object);
            let (five, three) = posterior.correction.split_at(five_prime);
            let three: Vec<Correction> = three.iter().rev().copied().collect();
            let mut by_end = serde_json::Map::new();
            for (end, rows) in [("5p", five), ("3p", &three[..])] {
                if rows.is_empty() {
                    continue;
                }
                for (index, row) in rows.iter().enumerate() {
                    writeln!(
                        corrections,
                        "{stratum}\t{end}\t{}\t{}\t{}",
                        index + 1,
                        number(row.c_to_t),
                        number(row.g_to_a)
                    )
                    .expect("writing to a string");
                }
                let of = |value: fn(&Correction) -> f64| -> Vec<Value> {
                    rows.iter().map(|row| json_number(value(row))).collect()
                };
                by_end.insert(
                    end.to_owned(),
                    json!({"C>T": of(|row| row.c_to_t), "G>A": of(|row| row.g_to_a)}),
                );
            }
            stratum_json["correction"] = Value::Object(by_end);
        }
        strata.push(stratum_json);
    }
    let mut document = json!({
        "tool_name": "damageprofiler-rs",
        "tool_version": damageprofiler_core::VERSION,
        "format_version": FORMAT_VERSION,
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
            "ends": options.ends.name(),
            "confidence": 0.95,
        },
        "strata": strata,
    });
    if options.mcmc {
        document["settings"]["mcmc"] = json!({
            "seed": options.seed,
            "iterations": options.iterations,
            "burn_in": options.burn_in,
            "adjust": options.adjust,
            "varying_dispersion": options.varying_dispersion,
        });
    }
    let json = serde_json::to_string_pretty(&document).expect("written to a string") + "\n";
    let mut files = vec![
        (options.outdir.join("fit.tsv"), table.into_bytes()),
        (options.outdir.join("decay.tsv"), decays.into_bytes()),
        (options.outdir.join("fit.json"), json.into_bytes()),
    ];
    if options.mcmc {
        files.push((options.outdir.join("posterior.tsv"), draws.into_bytes()));
        files.push((
            options.outdir.join("correction.tsv"),
            corrections.into_bytes(),
        ));
    }
    if let Some(posterior) = &fitted[0].posterior
        && let Some((chain, predicted)) = &posterior.kept
    {
        let folder = options
            .outdir
            .join("compat")
            .join("mapdamage")
            .join(mapdamage::folder(summary.input()));
        for (name, content) in mapdamage_files(
            chain,
            &posterior.correction,
            predicted,
            five_prime,
            summary.input(),
        ) {
            files.push((folder.join(name), content));
        }
    }
    for (path, content) in &files {
        let folder = path.parent().expect("a file in a folder");
        fs::create_dir_all(folder)
            .and_then(|()| fs::write(path, content))
            .map_err(|error| Failure::input(format!("cannot write {}: {error}", path.display())))?;
    }

    let empty = fitted.iter().filter(|group| group.fit.is_none()).count();
    if composition.is_none() && all > 0 {
        eprintln!(
            "warning: the reads cover {} A, {} C, {} G and {} T of the reference at the fitted \
             positions, and the damage model needs the shares of all four; give profile the \
             reference with -r, or use --jukes-cantor",
            bases[0], bases[1], bases[2], bases[3]
        );
    }
    if empty > 0 {
        eprintln!(
            "warning: nothing to fit in {empty} of {}; every estimate is NA there",
            of(fitted.len())
        );
        if options.emit.is_some() && fitted[0].posterior.is_none() {
            eprintln!("warning: no files of mapDamage, since there are no draws of all reads");
        }
    }
    let open = fitted
        .iter()
        .filter_map(|group| group.fit.as_ref())
        .filter(|fit| {
            fit.estimates
                .iter()
                .any(|estimate| estimate.value.is_none())
        })
        .count();
    if open > 0 {
        eprintln!(
            "note: the data exclude no value of some parameter in {open} of {}; its estimate is \
             NA there{}",
            of(fitted.len()),
            if options.mcmc {
                ", and its posterior distribution mostly the prior"
            } else {
                ""
            }
        );
    }
    let fell_back = fitted.iter().filter(|group| group.fell_back).count();
    if fell_back > 0 {
        eprintln!(
            "note: too few C>T and G>A at some position for nick frequencies from the data in \
             {fell_back} of {}; they are fixed there: C>T at the 5' end, G>A at the 3' end",
            of(fitted.len())
        );
    }
    if few > 0 {
        eprintln!(
            "warning: the draws of a parameter are worth fewer than {FEW_DRAWS} independent ones \
             in {few} of {}; see effective_draws in posterior.tsv. More of them (--iter) or \
             more reads help",
            of(fitted.len())
        );
    }
    eprintln!(
        "{} files written to {}",
        files.len(),
        options.outdir.display()
    );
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
