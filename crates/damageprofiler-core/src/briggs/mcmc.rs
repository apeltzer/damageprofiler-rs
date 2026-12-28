//! Draws from the posterior distribution of the parameters of the damage
//! model, by the Markov chain of mapDamage 2.2.3 with a seed.
//!
//! As in mapDamage, one parameter at a time takes a step drawn from a normal
//! distribution, which is kept or not by the rule of Metropolis. The priors
//! are mapDamage's: flat from 0 to 1 for probabilities, normal around 1 with
//! a standard deviation of 500 for the two rates, and the upper half of a
//! normal distribution with a standard deviation of 100 for the dispersion.
//! Rounds of burn-in, whose draws are thrown away, adjust the size of the
//! steps by mapDamage's rule.
//!
//! Unlike mapDamage, the chain begins at the maximum of the likelihood and
//! not at the best of random starts, the sizes of the steps begin at what the
//! likelihood is like there, and the overhangs of the 3' end always follow
//! `lambda_right` (D-41). See `docs/decisions/0028-mcmc.md`.
//!
//! The stream of random numbers is ChaCha with 12 rounds, and all arithmetic
//! is the same on every platform, so a seed gives the same draws everywhere.

use std::fmt::Write as _;

use rand_chacha::ChaCha12Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

use super::fit::Climb;
use super::{Fit, FitOptions, Model, Parameter, Parameters, substitution_matrix};
use crate::r_format::write_table;

/// Standard deviation of the prior of `theta` and `rho`.
const RATE_SPREAD: f64 = 500.0;
/// Standard deviation of the normal distribution whose upper half is the
/// prior of the dispersion.
const DISPERSION_SPREAD: f64 = 100.0;

/// How the chain runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChainOptions {
    /// Seed of the random numbers.
    pub seed: u64,
    /// Rounds of burn-in after each of which the sizes of the steps are
    /// adjusted; with 0 there is one round without.
    pub adjust: u32,
    /// Iterations of each round.
    pub burn_in: u32,
    /// Iterations that are kept.
    pub iterations: u32,
    /// Whether the dispersion of the overhangs is a parameter too.
    pub varying_dispersion: bool,
}

/// The draws from the posterior distribution.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    /// The parameters that were drawn, in the order of [`Parameter`].
    pub parameters: Vec<Parameter>,
    /// The draws; parameters that were not drawn have the value they had.
    pub draws: Vec<Parameters>,
    /// The log-likelihood of each draw.
    pub log_likelihoods: Vec<f64>,
}

/// Uniform and normal random numbers.
pub(super) struct Random {
    stream: ChaCha12Rng,
    /// Normal numbers come in pairs; this is the second of one.
    spare: Option<f64>,
}

impl Random {
    /// Another `stream` gives numbers that have nothing to do with those of the
    /// chain, which is 0.
    pub(super) fn new(seed: u64, stream: u64) -> Self {
        // Not `seed_from_u64`, whose rule is that of a version of rand_core.
        let mut key = [0; 32];
        key[..8].copy_from_slice(&seed.to_le_bytes());
        key[8..16].copy_from_slice(&stream.to_le_bytes());
        Self {
            stream: ChaCha12Rng::from_seed(key),
            spare: None,
        }
    }

    /// From 0 to below 1, in steps of 2^-53.
    pub(super) fn uniform(&mut self) -> f64 {
        (self.stream.next_u64() >> 11) as f64 / (1_u64 << 53) as f64
    }

    /// Mean 0 and standard deviation 1, by Marsaglia's polar method.
    pub(super) fn normal(&mut self) -> f64 {
        if let Some(spare) = self.spare.take() {
            return spare;
        }
        loop {
            let (x, y) = (2.0 * self.uniform() - 1.0, 2.0 * self.uniform() - 1.0);
            let square = x * x + y * y;
            if square > 0.0 && square < 1.0 {
                let scale = (-2.0 * libm::log(square) / square).sqrt();
                self.spare = Some(y * scale);
                return x * scale;
            }
        }
    }
}

/// The logarithm of the prior of a parameter, but for a constant. Minus
/// infinity where it cannot be.
fn ln_prior(parameter: Parameter, value: f64) -> f64 {
    let normal = |distance: f64, spread: f64| -0.5 * (distance / spread) * (distance / spread);
    match parameter {
        Parameter::Theta if value >= 0.0 => normal(value - 1.0, RATE_SPREAD),
        Parameter::Rho if value > 0.0 => normal(value - 1.0, RATE_SPREAD),
        Parameter::Dispersion if value > 0.0 => normal(value, DISPERSION_SPREAD),
        Parameter::Theta | Parameter::Rho | Parameter::Dispersion => f64::NEG_INFINITY,
        _ if (0.0..=1.0).contains(&value) => 0.0,
        _ => f64::NEG_INFINITY,
    }
}

/// Where the chain is.
struct State {
    at: Parameters,
    substitutions: [[f64; 4]; 4],
    log_likelihood: f64,
}

/// Draws from the posterior distribution, from the maximum `fit` on, which
/// was found with `options`.
pub fn sample(model: &Model, fit: &Fit, options: FitOptions, chain: &ChainOptions) -> Chain {
    let mut parameters: Vec<Parameter> = fit.estimates.iter().map(|e| e.parameter).collect();
    let shared = !options.different_overhangs;

    // A rate at its bound stands for 0 or no limit, where a chain would stay
    // for long, and at a probability of 0 the data may be impossible.
    let mut at = fit.parameters;
    at.theta = at.theta.max(1e-6);
    at.rho = at.rho.clamp(0.01, 100.0);
    for parameter in [
        Parameter::DeltaD,
        Parameter::DeltaS,
        Parameter::Lambda,
        Parameter::LambdaRight,
    ] {
        let inside = parameter.get(&at).clamp(1e-6, 1.0 - 1e-6);
        parameter.set(&mut at, inside, false);
    }

    // For one parameter with a normal distribution, steps of 2.4 standard
    // deviations are best. Where the likelihood says nothing, half the range.
    let mut steps: Vec<f64> = Climb { model, shared }
        .standard_errors(&at, &parameters)
        .into_iter()
        .map(|error| (2.4 * error).min(0.5))
        .collect();
    if chain.varying_dispersion {
        parameters.push(Parameter::Dispersion);
        steps.push(0.5);
    }

    let substitutions = substitution_matrix(at.theta, at.rho, &model.composition);
    let mut state = State {
        at,
        substitutions,
        log_likelihood: model.log_likelihood_with(&substitutions, &at),
    };
    let mut random = Random::new(chain.seed, 0);
    for _ in 0..chain.adjust.max(1) {
        let mut moves = vec![0_u32; parameters.len()];
        for _ in 0..chain.burn_in {
            iterate(
                model,
                &mut state,
                &parameters,
                &steps,
                shared,
                &mut random,
                &mut moves,
            );
        }
        if chain.adjust > 0 && chain.burn_in > 0 {
            for (step, &moves) in steps.iter_mut().zip(&moves) {
                *step = adjusted(*step, f64::from(moves) / f64::from(chain.burn_in));
            }
        }
    }

    let mut draws = Vec::with_capacity(chain.iterations as usize);
    let mut log_likelihoods = Vec::with_capacity(chain.iterations as usize);
    let mut moves = vec![0; parameters.len()];
    for _ in 0..chain.iterations {
        iterate(
            model,
            &mut state,
            &parameters,
            &steps,
            shared,
            &mut random,
            &mut moves,
        );
        draws.push(state.at);
        log_likelihoods.push(state.log_likelihood);
    }
    Chain {
        parameters,
        draws,
        log_likelihoods,
    }
}

/// The size of the steps after a round in which this share of them was kept:
/// mapDamage's rule, which aims at about 0.22.
fn adjusted(step: f64, ratio: f64) -> f64 {
    if ratio < 0.1 {
        step / 2.0
    } else if ratio > 0.3 {
        step * 2.0
    } else {
        step
    }
}

/// One step of every parameter.
fn iterate(
    model: &Model,
    state: &mut State,
    parameters: &[Parameter],
    steps: &[f64],
    shared: bool,
    random: &mut Random,
    moves: &mut [u32],
) {
    for ((&parameter, step), moves) in parameters.iter().zip(steps).zip(moves) {
        let now = parameter.get(&state.at);
        let next = now + step * random.normal();
        // Drawn in any case, so that the numbers that follow do not depend on
        // whether the step was possible.
        let chance = random.uniform();
        let prior = ln_prior(parameter, next);
        if prior == f64::NEG_INFINITY {
            continue;
        }
        let mut at = state.at;
        parameter.set(&mut at, next, shared);
        let substitutions = if matches!(parameter, Parameter::Theta | Parameter::Rho) {
            substitution_matrix(at.theta, at.rho, &model.composition)
        } else {
            state.substitutions
        };
        let log_likelihood = model.log_likelihood_with(&substitutions, &at);
        let gain = log_likelihood + prior - state.log_likelihood - ln_prior(parameter, now);
        if libm::log(chance) < gain {
            *state = State {
                at,
                substitutions,
                log_likelihood,
            };
            *moves += 1;
        }
    }
}

/// The columns of mapDamage's files, in its order.
const COLUMNS: [(Parameter, &str); 7] = [
    (Parameter::Theta, "Theta"),
    (Parameter::DeltaD, "DeltaD"),
    (Parameter::DeltaS, "DeltaS"),
    (Parameter::Lambda, "Lambda"),
    (Parameter::Rho, "Rho"),
    (Parameter::LambdaRight, "LambdaRight"),
    (Parameter::Dispersion, "LambdaDisp"),
];

/// The posterior distribution of one parameter, from the draws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Summary {
    /// Mean of the draws.
    pub mean: f64,
    /// Their standard deviation.
    pub standard_deviation: f64,
    /// How many different values there are, as a share of the draws:
    /// mapDamage's acceptance ratio.
    pub acceptance: f64,
    /// How many independent draws would give the mean as precisely.
    pub effective_draws: f64,
}

impl Chain {
    /// The draws of one parameter.
    pub fn values(&self, parameter: Parameter) -> Vec<f64> {
        self.draws.iter().map(|draw| parameter.get(draw)).collect()
    }

    /// The columns of mapDamage's files with their draws, `LogLik` last.
    pub fn columns(&self) -> Vec<(&'static str, Vec<f64>)> {
        COLUMNS
            .into_iter()
            .filter(|(parameter, _)| self.parameters.contains(parameter))
            .map(|(parameter, name)| (name, self.values(parameter)))
            .chain([("LogLik", self.log_likelihoods.clone())])
            .collect()
    }
}

/// The first line of a file that R's `write.csv` writes.
fn header(columns: &[(&'static str, Vec<f64>)]) -> String {
    let names: Vec<String> = columns
        .iter()
        .map(|(name, _)| format!(",\"{name}\""))
        .collect();
    format!("\"\"{}\n", names.concat())
}

/// `Stats_out_MCMC_iter.csv` of mapDamage: every draw.
pub fn iterations_csv(columns: &[(&'static str, Vec<f64>)]) -> String {
    let mut out = header(columns);
    let rows = columns.first().map_or(0, |(_, draws)| draws.len());
    for row in 0..rows {
        let _ = write!(out, "\"{}\"", row + 1);
        for (_, draws) in columns {
            let _ = write!(out, ",{}", write_table(draws[row]));
        }
        out.push('\n');
    }
    out
}

/// `Stats_out_MCMC_iter_summ_stat.csv` of mapDamage: mean, standard
/// deviation, acceptance ratio, and the quantiles in steps of 2.5%.
pub fn summary_csv(columns: &[(&'static str, Vec<f64>)]) -> String {
    let mut out = header(columns);
    let mut line = |name: &str, values: Vec<f64>| {
        let _ = write!(out, "\"{name}\"");
        for value in values {
            // R writes NA for the standard deviation of a single draw.
            let text = if value.is_nan() {
                "NA".to_owned()
            } else {
                write_table(value)
            };
            let _ = write!(out, ",{text}");
        }
        out.push('\n');
    };
    let summaries: Vec<Summary> = columns.iter().map(|(_, draws)| summarise(draws)).collect();
    line("Mean", summaries.iter().map(|s| s.mean).collect());
    line(
        "Std.",
        summaries.iter().map(|s| s.standard_deviation).collect(),
    );
    line(
        "Acceptance ratio",
        summaries.iter().map(|s| s.acceptance).collect(),
    );
    let sorted: Vec<Vec<f64>> = columns
        .iter()
        .map(|(_, draws)| {
            let mut sorted = draws.clone();
            sorted.sort_by(f64::total_cmp);
            sorted
        })
        .collect();
    for step in 0..=40 {
        let share = f64::from(step) * 0.025;
        let tenths = step * 25;
        let name = if tenths % 10 == 0 {
            format!("{}%", tenths / 10)
        } else {
            format!("{}.{}%", tenths / 10, tenths % 10)
        };
        line(&name, sorted.iter().map(|s| quantile(s, share)).collect());
    }
    out
}

/// Summarises draws, of which there has to be one at least.
pub fn summarise(draws: &[f64]) -> Summary {
    let n = draws.len() as f64;
    let mean = draws.iter().sum::<f64>() / n;
    let squares: f64 = draws.iter().map(|x| (x - mean) * (x - mean)).sum();
    // A value that was left does not come back, so the different values are
    // the runs of equal ones.
    let runs = 1 + draws.windows(2).filter(|pair| pair[0] != pair[1]).count();
    Summary {
        mean,
        standard_deviation: (squares / (n - 1.0)).sqrt(),
        acceptance: runs as f64 / n,
        effective_draws: effective(draws, mean, squares / n),
    }
}

/// The effective number of draws after Geyer: sums of two neighbouring
/// autocorrelations are added up as long as they are positive, none taken as
/// larger than the one before.
fn effective(draws: &[f64], mean: f64, variance: f64) -> f64 {
    let n = draws.len();
    if variance <= 0.0 {
        return 1.0;
    }
    let correlation = |lag: usize| {
        draws[lag..]
            .iter()
            .zip(draws)
            .map(|(a, b)| (a - mean) * (b - mean))
            .sum::<f64>()
            / (n as f64 * variance)
    };
    let mut time = -1.0;
    let mut last = f64::INFINITY;
    // Draws that are alike over a tenth of the chain are too few anyway.
    for lag in (0..(n / 10).max(2).min(n - 1)).step_by(2) {
        let pair = (correlation(lag) + correlation(lag + 1)).min(last);
        if pair <= 0.0 {
            break;
        }
        time += 2.0 * pair;
        last = pair;
    }
    (n as f64 / time.max(1.0 / n as f64)).min(n as f64)
}

/// The value below which a share of the sorted draws lies, as R's `quantile`
/// finds it (type 7).
pub fn quantile(sorted: &[f64], share: f64) -> f64 {
    let place = (sorted.len() - 1) as f64 * share;
    let below = place.floor();
    let low = sorted[below as usize];
    let part = place - below;
    if part == 0.0 {
        low
    } else {
        low + part * (sorted[below as usize + 1] - low)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Composition, Data, Estimate, NickModel, Pairs};
    use super::*;

    /// Counts at `positions` of both ends, with damage that falls off.
    fn model(positions: u64, nicks: NickModel) -> Model {
        let at = |position: u64, five: bool| -> Pairs {
            let damaged = 40 / (position + 1) + 3;
            let (c, g) = if five { (damaged, 2) } else { (2, damaged) };
            [
                [296, 1, 2, 1],
                [1, 197 - c, 1, 1 + c],
                [1 + g, 1, 197 - g, 1],
                [1, 2, 1, 296],
            ]
        };
        let end = |five| (0..positions).map(|i| at(i, five)).collect::<Vec<_>>();
        Model::new(
            Data::both(&end(true), &end(false)).unwrap(),
            Composition::new([0.3, 0.2, 0.2, 0.3]).unwrap(),
            nicks,
        )
        .unwrap()
    }

    const OPTIONS: ChainOptions = ChainOptions {
        seed: 0,
        adjust: 10,
        burn_in: 1_000,
        iterations: 20_000,
        varying_dispersion: false,
    };

    const AT: Parameters = Parameters {
        theta: 0.02,
        rho: 0.8,
        delta_d: 0.02,
        delta_s: 0.4,
        lambda: 0.4,
        lambda_right: 0.3,
        dispersion: 1.5,
    };

    /// With one parameter free, the posterior distribution follows from
    /// adding up over a fine grid. The chain has to have its mean and its
    /// standard deviation.
    #[test]
    fn the_draws_of_one_parameter_are_those_of_its_posterior_distribution() {
        let model = model(8, NickModel::Fixed);
        let model = &model;
        let check = |at: Parameters, parameter: Parameter, most: f64, points: u32| {
            let (mut sum, mut mean, mut square) = (0.0, 0.0, 0.0);
            let top = model.log_likelihood(&at);
            for i in 0..points {
                let value = (f64::from(i) + 0.5) / f64::from(points) * most;
                let mut here = at;
                parameter.set(&mut here, value, false);
                let weight =
                    libm::exp(model.log_likelihood(&here) - top + ln_prior(parameter, value));
                sum += weight;
                mean += weight * value;
                square += weight * value * value;
            }
            mean /= sum;
            let deviation = (square / sum - mean * mean).sqrt();

            let dispersion = parameter == Parameter::Dispersion;
            let fit = Fit {
                estimates: if dispersion {
                    Vec::new()
                } else {
                    vec![Estimate {
                        parameter,
                        value: None,
                        lower: 0.0,
                        upper: 0.0,
                    }]
                },
                parameters: at,
                log_likelihood: top,
            };
            let options = ChainOptions {
                varying_dispersion: dispersion,
                iterations: 50_000,
                ..OPTIONS
            };
            let apart = FitOptions {
                different_overhangs: true,
                ..FitOptions::default()
            };
            let chain = sample(model, &fit, apart, &options);
            assert_eq!(chain.parameters, [parameter]);
            let ours = summarise(&chain.values(parameter));
            let error = deviation / ours.effective_draws.sqrt();
            assert!(
                (ours.mean - mean).abs() < 4.0 * error,
                "{parameter:?}: {ours:?}, not {mean}"
            );
            assert!(
                (ours.standard_deviation / deviation - 1.0).abs() < 0.08,
                "{parameter:?}: {ours:?}, not {deviation}"
            );
            assert!(ours.acceptance > 0.09 && ours.acceptance < 0.45, "{ours:?}");
        };
        // Points as close as the distribution is narrow.
        std::thread::scope(|scope| {
            // The dispersion changes nothing if overhangs are damaged as the
            // rest is. Then all there is is its prior.
            let no_overhangs = Parameters {
                delta_s: AT.delta_d,
                ..AT
            };
            for (at, parameter, most, points) in [
                (AT, Parameter::Theta, 0.1, 2_000),
                (AT, Parameter::Rho, 5.0, 2_000),
                (AT, Parameter::DeltaD, 0.2, 2_000),
                (AT, Parameter::DeltaS, 1.0, 2_000),
                (AT, Parameter::Lambda, 1.0, 2_000),
                (AT, Parameter::LambdaRight, 1.0, 2_000),
                (AT, Parameter::Dispersion, 400.0, 20_000),
                (no_overhangs, Parameter::Dispersion, 600.0, 2_000),
            ] {
                scope.spawn(move || check(at, parameter, most, points));
            }
        });
    }

    #[test]
    fn a_seed_gives_the_same_draws_on_every_platform() {
        let model = model(8, NickModel::Smoothed);
        let fit = super::super::fit(&model, FitOptions::default()).unwrap();
        let chain = |seed| {
            let options = ChainOptions {
                seed,
                adjust: 2,
                burn_in: 100,
                iterations: 200,
                varying_dispersion: true,
            };
            sample(&model, &fit, FitOptions::default(), &options)
        };
        assert_eq!(chain(7), chain(7));
        assert_ne!(chain(7).draws, chain(8).draws);
        let mut random = Random::new(1, 0);
        let first = [random.uniform(), random.normal(), random.normal()];
        assert_eq!(first.map(f64::to_bits), FIRST);
        // Another stream of the same seed is another sequence.
        let mut other = Random::new(1, 1);
        assert!([other.uniform(), other.normal(), other.normal()] != first);
    }

    /// The first three random numbers of seed 1, to the last bit.
    const FIRST: [u64; 3] = [
        4_606_854_810_701_606_336,
        4_601_166_263_669_256_697,
        13_826_919_213_848_945_975,
    ];

    #[test]
    fn normal_numbers_have_the_moments_and_tails_they_should() {
        let mut random = Random::new(3, 0);
        let draws: Vec<f64> = (0..200_000).map(|_| random.normal()).collect();
        let summary = summarise(&draws);
        assert!(summary.mean.abs() < 0.01, "{summary:?}");
        assert!((summary.standard_deviation - 1.0).abs() < 0.01);
        assert!(summary.effective_draws > 190_000.0, "{summary:?}");
        let beyond = draws.iter().filter(|x| x.abs() > 1.959_964).count();
        assert!((9_500..10_500).contains(&beyond), "{beyond}");
    }

    #[test]
    fn the_priors_are_those_of_mapdamage() {
        // Differences of dnorm(log = TRUE) in R, as the constant is left out.
        for parameter in [Parameter::Theta, Parameter::Rho] {
            let change = ln_prior(parameter, 501.0) - ln_prior(parameter, 1.0);
            assert!((change + 0.5).abs() < 1e-12);
            assert_eq!(ln_prior(parameter, -0.1), f64::NEG_INFINITY);
        }
        let dispersion = |value| ln_prior(Parameter::Dispersion, value);
        assert!((dispersion(200.0) - dispersion(100.0) + 1.5).abs() < 1e-12);
        assert_eq!(dispersion(0.0), f64::NEG_INFINITY);
        assert_eq!(
            ln_prior(Parameter::Theta, 0.0),
            ln_prior(Parameter::Theta, 2.0)
        );
        assert_eq!(ln_prior(Parameter::DeltaS, 0.3), 0.0);
        assert_eq!(ln_prior(Parameter::DeltaS, 1.1), f64::NEG_INFINITY);
    }

    #[test]
    fn draws_that_follow_each_other_count_less() {
        // Each is 0.9 times the last plus noise: worth (1 - 0.9) / (1 + 0.9).
        let mut random = Random::new(5, 0);
        let mut last = 0.0;
        let draws: Vec<f64> = (0..200_000)
            .map(|_| {
                last = 0.9 * last + random.normal();
                last
            })
            .collect();
        let worth = summarise(&draws).effective_draws / 200_000.0;
        assert!((worth - 0.1 / 1.9).abs() < 0.006, "{worth}");
        // Draws that never move are worth one.
        assert!((summarise(&[0.5; 100]).effective_draws - 1.0).abs() < 1e-12);
    }

    #[test]
    fn quantiles_and_files_are_those_of_r() {
        // quantile(c(1, 2, 4, 8), c(0, .025, .5, .975, 1))
        let sorted = [1.0, 2.0, 4.0, 8.0];
        for (share, expected) in [
            (0.0, 1.0),
            (0.025, 1.075),
            (0.5, 3.0),
            (0.975, 7.7),
            (1.0, 8.0),
        ] {
            assert!((quantile(&sorted, share) - expected).abs() < 1e-12);
        }
        let columns = [
            ("Theta", vec![0.5, 0.25, 0.25]),
            ("LogLik", vec![-3.0, -2.5, -1.0]),
        ];
        assert_eq!(
            iterations_csv(&columns),
            "\"\",\"Theta\",\"LogLik\"\n\"1\",0.5,-3\n\"2\",0.25,-2.5\n\"3\",0.25,-1\n"
        );
        let summary = summary_csv(&columns);
        let lines: Vec<&str> = summary.lines().collect();
        assert_eq!(lines.len(), 45);
        assert_eq!(lines[1], "\"Mean\",0.333333333333333,-2.16666666666667");
        assert_eq!(lines[2], "\"Std.\",0.144337567297406,1.04083299973307");
        assert_eq!(lines[3], "\"Acceptance ratio\",0.666666666666667,1");
        assert_eq!(lines[4], "\"0%\",0.25,-3");
        assert_eq!(lines[5], "\"2.5%\",0.25,-2.975");
        assert_eq!(lines[44], "\"100%\",0.5,-1");
    }

    #[test]
    fn steps_are_adjusted_and_both_ends_follow_lambda_unless_they_are_different() {
        let model = model(8, NickModel::Fixed);
        assert_eq!(
            [0.05, 0.2, 0.4].map(|ratio| adjusted(1.0, ratio)),
            [0.5, 1.0, 2.0]
        );
        for different_overhangs in [false, true] {
            let options = FitOptions {
                different_overhangs,
                ..FitOptions::default()
            };
            let fit = super::super::fit(&model, options).unwrap();
            let chain = sample(&model, &fit, options, &OPTIONS);
            let same = chain.draws.iter().all(|d| d.lambda == d.lambda_right);
            assert_eq!(same, !different_overhangs);
            // The log-likelihood of a draw is that of its parameters (D-41).
            for (draw, log_likelihood) in chain.draws.iter().zip(&chain.log_likelihoods).step_by(97)
            {
                assert_eq!(model.log_likelihood(draw), *log_likelihood);
            }
        }
    }
}
