//! What the draws from the posterior distribution say of each position: how
//! likely a `C>T` or `G>A` is damage, and which frequencies of substitutions
//! other reads of the same sample would have.
//!
//! mapDamage draws each parameter on its own for both, from its draws, which
//! loses that they depend on each other. Here a draw stays together (D-43).
//! See `docs/decisions/0029-correction-probabilities.md`.

use std::fmt::Write as _;

use super::mcmc::{Chain, Random, quantile};
use super::{A, C, G, Model, Parameters, T, substitution_matrix};
use crate::r_format::write_table;

/// How likely a substitution at a position is damage and not a difference
/// between the sample and the reference.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Correction {
    /// Of a T where the reference has a C.
    pub c_to_t: f64,
    /// Of an A where the reference has a G.
    pub g_to_a: f64,
}

/// The mean of [`Correction`] over all draws, for each row of the data in
/// mapDamage's order: from the 5' end inwards, then from the inside to the 3'
/// end.
pub fn correction(model: &Model, chain: &Chain) -> Vec<Correction> {
    let mut sums = vec![Correction::default(); model.data.rows.len()];
    for draw in &chain.draws {
        let substitutions = substitution_matrix(draw.theta, draw.rho, &model.composition);
        for (sum, (c_to_t, g_to_a)) in sums.iter_mut().zip(model.damage(draw)) {
            sum.c_to_t += share(substitutions[C][C] * c_to_t, substitutions[C][T]);
            sum.g_to_a += share(substitutions[G][G] * g_to_a, substitutions[G][A]);
        }
    }
    let n = chain.draws.len() as f64;
    for sum in &mut sums {
        sum.c_to_t /= n;
        sum.g_to_a /= n;
    }
    sums
}

/// The share of the damage in all; 0 where nothing can happen.
fn share(damage: f64, other: f64) -> f64 {
    if damage > 0.0 {
        damage / (damage + other)
    } else {
        0.0
    }
}

/// `Stats_out_MCMC_correct_prob.csv` of mapDamage, whose positions count from 1
/// at the 5' end and from -1 at the 3' end. `five_prime` is how many of the
/// rows are from the 5' end.
pub fn correction_csv(rows: &[Correction], five_prime: usize) -> String {
    let mut out = String::from("\"\",\"Position\",\"C.T\",\"G.A\"\n");
    for (index, row) in rows.iter().enumerate() {
        let position = if index < five_prime {
            (index + 1).to_string()
        } else {
            format!("-{}", rows.len() - index)
        };
        let _ = writeln!(
            out,
            "\"{}\",{position},{},{}",
            index + 1,
            write_table(row.c_to_t),
            write_table(row.g_to_a)
        );
    }
    out
}

/// A frequency in the data, and in data that the model would give.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Prediction {
    /// The frequency in the data; `None` without the reference base there.
    pub observed: Option<f64>,
    /// Mean of the simulated frequencies.
    pub mean: f64,
    /// Lower end of their central 95%.
    pub lower: f64,
    /// Upper end.
    pub upper: f64,
}

/// The predictions at one position.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Predictions {
    /// `C>T`.
    pub c_to_t: Prediction,
    /// `G>A`.
    pub g_to_a: Prediction,
    /// The mean frequency of the ten other substitutions.
    pub others: Prediction,
}

/// Simulates reads from the model, as many as there are, with the parameters
/// of `samples` draws that are spread evenly over the chain. The rows are
/// those of [`correction`].
pub fn predictions(model: &Model, chain: &Chain, samples: usize, seed: u64) -> Vec<Predictions> {
    // The three frequencies that are drawn of each row: for each reference
    // base, how many others than the two damages, and the two damages.
    let mut random = Random::new(seed, 1);
    let rows = model.data.rows.len();
    let mut simulated = vec![[const { Vec::new() }; 3]; rows];
    let n = chain.draws.len();
    let samples = samples.min(n);
    for sample in 0..samples {
        let draw: &Parameters = &chain.draws[sample * n / samples];
        let substitutions = substitution_matrix(draw.theta, draw.rho, &model.composition);
        let probabilities = model.probabilities(&substitutions, draw);
        for ((row, pairs), out) in probabilities
            .iter()
            .zip(&model.data.rows)
            .zip(&mut simulated)
        {
            let of = pairs.map(|counts| counts.iter().sum::<u64>());
            let mut frequency = |reference: usize, probability: f64| {
                let count = random.binomial(of[reference], probability.clamp(0.0, 1.0));
                count as f64 / of[reference].max(1) as f64
            };
            out[0].push(frequency(C, row[C][T]));
            out[1].push(frequency(G, row[G][A]));
            let mut others = 0.0;
            for reference in [A, C, G, T] {
                others += frequency(reference, other_substitutions(&row[reference], reference));
            }
            out[2].push(others / 10.0);
        }
    }
    model
        .data
        .rows
        .iter()
        .zip(simulated)
        .map(|(pairs, simulated)| {
            let counts = pairs.map(|counts| counts.map(|count| count as f64));
            let of = counts.map(|counts| counts.iter().sum::<f64>());
            let frequency =
                |reference: usize, count: f64| (of[reference] > 0.0).then(|| count / of[reference]);
            let others = [A, C, G, T]
                .into_iter()
                .map(|r| frequency(r, other_substitutions(&counts[r], r)))
                .sum::<Option<f64>>();
            let observed = [
                frequency(C, counts[C][T]),
                frequency(G, counts[G][A]),
                others.map(|sum| sum / 10.0),
            ];
            let mut all = simulated
                .into_iter()
                .zip(observed)
                .map(|(mut values, observed)| {
                    let mean = values.iter().sum::<f64>() / values.len() as f64;
                    values.sort_by(f64::total_cmp);
                    Prediction {
                        observed,
                        mean,
                        lower: quantile(&values, 0.025),
                        upper: quantile(&values, 0.975),
                    }
                });
            let mut next = || all.next().expect("there are three");
            Predictions {
                c_to_t: next(),
                g_to_a: next(),
                others: next(),
            }
        })
        .collect()
}

/// The sum over the read bases that differ from the reference base, without
/// those that damage makes.
fn other_substitutions(row: &[f64; 4], reference: usize) -> f64 {
    (0..4)
        .filter(|&read| read != reference && !matches!((reference, read), (C, T) | (G, A)))
        .map(|read| row[read])
        .sum()
}

impl Random {
    /// How many of `n` succeed, each with the probability `p`.
    ///
    /// While there are many, one of them is drawn that splits them in two:
    /// if each succeeds if its uniform number is below `p`, the number in the
    /// middle has a beta distribution, and all on one side of it are decided
    /// (Devroye 1986, section X.4). The last few are drawn one by one.
    fn binomial(&mut self, mut n: u64, mut p: f64) -> u64 {
        let mut successes = 0;
        while n > 20 {
            let place = 1 + n / 2;
            let (low, high) = (self.gamma(place), self.gamma(n + 1 - place));
            let middle = low / (low + high);
            if middle <= p {
                successes += place;
                n -= place;
                p = ((p - middle) / (1.0 - middle)).clamp(0.0, 1.0);
            } else {
                n = place - 1;
                p = (p / middle).min(1.0);
            }
        }
        successes + (0..n).filter(|_| self.uniform() < p).count() as u64
    }

    /// A gamma distribution with a whole shape of 1 or more, after Marsaglia
    /// and Tsang (2000).
    fn gamma(&mut self, shape: u64) -> f64 {
        let d = shape as f64 - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let root = 1.0 + c * x;
            if root <= 0.0 {
                continue;
            }
            let v = root * root * root;
            if libm::log(self.uniform()) < 0.5 * x * x + d - d * v + d * libm::log(v) {
                return d * v;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Composition, Data, NickModel, Pairs};
    use super::*;

    /// Two positions of each end, both from the end inwards. The first of the
    /// 5' end has no T, the second no G.
    fn model() -> Model {
        let rows: [Pairs; 4] = [
            [[990, 4, 3, 3], [2, 700, 1, 297], [5, 1, 993, 1], [0; 4]],
            [[995, 1, 3, 1], [2, 896, 2, 100], [0; 4], [2, 3, 1, 994]],
            [[992, 1, 5, 2], [1, 996, 1, 2], [292, 1, 706, 1], [1; 4]],
            [[993, 2, 4, 1], [1, 994, 1, 4], [90, 1, 908, 1], [2; 4]],
        ];
        Model::new(
            Data::both(&rows[..2], &rows[2..]).unwrap(),
            Composition::new([0.3, 0.2, 0.2, 0.3]).unwrap(),
            NickModel::Raw,
        )
        .unwrap()
    }

    fn draw(theta: f64, delta_s: f64, lambda: f64) -> Parameters {
        Parameters {
            theta,
            rho: 0.5,
            delta_d: 0.02,
            delta_s,
            lambda,
            lambda_right: lambda,
            dispersion: 1.0,
        }
    }

    fn chain(draws: Vec<Parameters>) -> Chain {
        Chain {
            parameters: Vec::new(),
            log_likelihoods: vec![0.0; draws.len()],
            draws,
        }
    }

    #[test]
    fn a_correction_is_the_share_of_the_damage() {
        let model = model();
        let at = draw(0.01, 0.6, 0.4);
        let substitutions = substitution_matrix(at.theta, at.rho, &model.composition);
        let rows = correction(&model, &chain(vec![at]));
        // The overhangs reach the first base with 0.6 / 2, the second with
        // 0.36 / 2; the rows of the 3' end begin inside.
        for (index, overhang) in [0.3, 0.18, 0.18, 0.3].into_iter().enumerate() {
            let damage = overhang * 0.6 + (1.0 - overhang) * 0.02;
            let nick = model.nicks.shares[index];
            let c_to_t = substitutions[C][C] * nick * damage;
            let g_to_a = substitutions[G][G] * (1.0 - nick) * damage;
            let expected = [
                c_to_t / (c_to_t + substitutions[C][T]),
                g_to_a / (g_to_a + substitutions[G][A]),
            ];
            let row = rows[index];
            assert!((row.c_to_t - expected[0]).abs() < 1e-12, "{index} {row:?}");
            assert!((row.g_to_a - expected[1]).abs() < 1e-12, "{index} {row:?}");
        }
        // C>T is the damage of the 5' end, G>A that of the 3' end.
        assert!(rows[0].c_to_t > 0.9 && rows[0].g_to_a < rows[0].c_to_t);
        assert!(rows[3].g_to_a > 0.9);
    }

    /// The values of a draw belong together: the mean is that of the values at
    /// each draw, not the value for a mix of them.
    #[test]
    fn a_correction_is_the_mean_over_whole_draws() {
        let model = model();
        let (one, other) = (draw(0.001, 0.1, 0.2), draw(0.08, 0.9, 0.7));
        let alone = [one, other].map(|at| correction(&model, &chain(vec![at])));
        // Three times one, once the other.
        let rows = correction(&model, &chain(vec![one, one, other, one]));
        for (index, row) in rows.iter().enumerate() {
            let mean = |of: fn(&Correction) -> f64| {
                0.75 * of(&alone[0][index]) + 0.25 * of(&alone[1][index])
            };
            assert!((row.c_to_t - mean(|row| row.c_to_t)).abs() < 1e-12);
            assert!((row.g_to_a - mean(|row| row.g_to_a)).abs() < 1e-12);
        }
    }

    #[test]
    fn without_damage_nothing_is_corrected() {
        let model = model();
        for theta in [0.0, 0.01] {
            let mut at = draw(theta, 0.0, 0.4);
            at.delta_d = 0.0;
            let rows = correction(&model, &chain(vec![at]));
            assert_eq!(rows, vec![Correction::default(); 4]);
        }
        // All of it is damage without other substitutions.
        let rows = correction(&model, &chain(vec![draw(0.0, 0.5, 0.4)]));
        assert_eq!(rows[0].c_to_t, 1.0);
    }

    #[test]
    fn the_table_has_the_positions_of_mapdamage() {
        let rows = [0.5, 0.25, 0.125].map(|c_to_t| Correction {
            c_to_t,
            g_to_a: 0.0,
        });
        let header = "\"\",\"Position\",\"C.T\",\"G.A\"\n";
        assert_eq!(
            correction_csv(&rows, 1),
            format!("{header}\"1\",1,0.5,0\n\"2\",-2,0.25,0\n\"3\",-1,0.125,0\n")
        );
        assert!(correction_csv(&rows, 3).contains("\"3\",3,"));
        assert!(correction_csv(&rows, 0).contains("\"1\",-3,"));
    }

    /// The counts of each number of successes against the exact probabilities.
    #[test]
    fn binomial_numbers_have_their_distribution() {
        let mut random = Random::new(1, 1);
        for (n, p) in [(5, 0.3), (21, 0.5), (60, 0.02), (60, 0.97), (1_000, 0.01)] {
            let draws = 100_000;
            let mut seen = vec![0_u32; n as usize + 1];
            for _ in 0..draws {
                seen[random.binomial(n, p) as usize] += 1;
            }
            let (mut chi, mut cells) = (0.0, 0.0);
            let mut probability = libm::exp(n as f64 * libm::log(1.0 - p));
            for (k, &count) in seen.iter().enumerate() {
                let expected = probability * f64::from(draws);
                if expected >= 5.0 {
                    let off = f64::from(count) - expected;
                    chi += off * off / expected;
                    cells += 1.0;
                }
                probability *= (n as f64 - k as f64) / (k as f64 + 1.0) * p / (1.0 - p);
            }
            // The mean of chi squared, and five of its standard deviations.
            assert!(cells >= 5.0, "{n} {p}: {cells}");
            let most = cells + 5.0 * (2.0_f64 * cells).sqrt();
            assert!(chi < most, "{n} {p}: {chi} of {cells}");
        }
    }

    #[test]
    fn large_binomial_numbers_have_their_mean_and_variance() {
        let mut random = Random::new(2, 1);
        for (n, p) in [(3_000_000_u64, 0.3), (50_000_000, 0.000_1), (100_000, 0.5)] {
            let draws = 20_000;
            let expected = n as f64 * p;
            let spread = (expected * (1.0 - p)).sqrt();
            let (mut sum, mut square) = (0.0, 0.0);
            for _ in 0..draws {
                let z = (random.binomial(n, p) as f64 - expected) / spread;
                sum += z;
                square += z * z;
            }
            let (mean, square) = (sum / f64::from(draws), square / f64::from(draws));
            assert!(mean.abs() < 0.03, "{n} {p}: {mean}");
            assert!((square - 1.0).abs() < 0.05, "{n} {p}: {square}");
        }
        for n in [0, 7, 1_000] {
            assert_eq!(random.binomial(n, 0.0), 0);
            assert_eq!(random.binomial(n, 1.0), n);
        }
    }

    #[test]
    fn predictions_have_the_spread_of_the_reads_and_of_the_draws() {
        let model = model();
        let n = 20_000;
        let at = [draw(0.01, 0.6, 0.4), draw(0.01, 0.7, 0.4)];
        let chain = chain((0..n).map(|i| at[i % 2]).collect());
        let rows = predictions(&model, &chain, n, 0);
        assert_eq!(rows.len(), 4);
        let of = |at: &Parameters| {
            let matrix = substitution_matrix(at.theta, at.rho, &model.composition);
            model.probabilities(&matrix, at)[0]
        };
        let [one, other] = [of(&at[0]), of(&at[1])];
        let mean = f64::midpoint(one[C][T], other[C][T]);
        let half = (one[C][T] - other[C][T]).abs() / 2.0;
        // 1,000 reads with a C there.
        let spread = (mean * (1.0 - mean) / 1_000.0).sqrt();
        let first = rows[0].c_to_t;
        assert!((first.mean - mean).abs() < 0.0005, "{first:?} {mean}");
        // Half of the samples come from each draw, and those are so far apart
        // that each has one of the tails: 5% of its own samples.
        assert!(half > spread);
        let width = 2.0 * (half + 1.645 * spread);
        assert!(
            ((first.upper - first.lower) / width - 1.0).abs() < 0.03,
            "{first:?} {width}"
        );
        assert_eq!(first.observed, Some(0.297));
        assert_eq!(rows[3].g_to_a.observed, Some(0.292));
        // A row without a G, and one without a T.
        assert_eq!(rows[1].g_to_a.observed, None);
        assert_eq!(rows[1].others.observed, None);
        assert_eq!(rows[1].g_to_a.upper, 0.0);
        assert_eq!(rows[0].others.observed, None);
        // Everything but the two damages: 8, 2 and 2 of 1,000 for A, C and G,
        // and three of the four T.
        let others = (0.008 + 0.002 + 0.002 + 0.75) / 10.0;
        assert!((rows[3].others.observed.unwrap() - others).abs() < 1e-12);
        let expected = |row: &[[f64; 4]; 4]| {
            (1.0 - row[A][A]) + (row[C][A] + row[C][G]) + (row[G][C] + row[G][T])
        };
        // The row without a T has nothing to add for it.
        let expected = f64::midpoint(expected(&one), expected(&other)) / 10.0;
        assert!((rows[0].others.mean - expected).abs() < 0.0001);
        assert_eq!(predictions(&model, &chain, 500, 3), {
            predictions(&model, &chain, 500, 3)
        });
        assert_ne!(
            predictions(&model, &chain, 500, 3),
            predictions(&model, &chain, 500, 4)
        );
    }

    /// Fewer samples than draws are spread over the whole chain.
    #[test]
    fn the_samples_come_from_the_whole_chain() {
        let model = model();
        let mut draws = vec![draw(0.01, 0.1, 0.2); 500];
        draws.extend(vec![draw(0.01, 0.9, 0.2); 500]);
        let all = predictions(&model, &chain(draws.clone()), 1_000, 0)[0].c_to_t;
        let some = predictions(&model, &chain(draws), 100, 0)[0].c_to_t;
        assert!((all.mean - some.mean).abs() < 0.01, "{all:?} {some:?}");
        assert!(some.upper - some.lower > 0.2, "{some:?}");
    }
}
