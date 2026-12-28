//! The damage model of Briggs et al. (2007) in the formulation of mapDamage
//! 2.2.3, as the logarithm of the likelihood of its parameters.
//!
//! The [`Data`] are, for the first positions from one or both ends of the
//! molecules, how often each reference base was read as each base. The model
//! says how likely each read base is under a reference base:
//!
//! * The sample differs from the reference by substitutions, whose
//!   probabilities [`substitution_matrix`] gives after HKY85 or Jukes-Cantor.
//! * A position is in a single-stranded overhang with the probability of
//!   [`overhangs`]. A C is deaminated with the probability `delta_s` there and
//!   `delta_d` in the double-stranded part.
//! * The deaminated C shows as `C>T` with the probability of [`Nicks`], and
//!   on the opposite strand, as `G>A`, otherwise.
//!
//! The read bases under each reference base at each position are one draw from
//! a multinomial distribution, and [`Model::log_likelihood`] is the sum of
//! their logarithms.
//!
//! The logarithms and exponentials come from the crate `libm`, whose code is
//! the same on every platform, as `docs/decisions/0008-determinism.md` asks.
//!
//! Where a count is 0 and its probability is 0, the term is 0 here and NaN in
//! mapDamage, which then stops. See `docs/decisions/0026-briggs-likelihood.md`.

mod fit;
pub mod mcmc;
pub mod predict;
mod smoother;

pub use fit::{Estimate, Fit, FitOptions, Parameter, fit};
pub use smoother::Smoother;

use thiserror::Error;

use crate::counts::{Counts, End, Symbol};
use crate::record::Strand;

/// Index of each base in the tables of this module.
const A: usize = 0;
const C: usize = 1;
const G: usize = 2;
const T: usize = 3;

/// Why the model cannot be set up.
#[derive(Clone, Copy, Debug, PartialEq, Error)]
pub enum ModelError {
    /// A base has no share in the composition, or the shares do not add up.
    #[error("the shares of A, C, G and T have to be above 0 and add up to 1, not {0:?}")]
    Composition([f64; 4]),
    /// The two ends of the data have different numbers of positions, or none.
    #[error("both ends need the same number of positions, at least one, not {0} and {1}")]
    Positions(usize, usize),
    /// The nick frequencies cannot be smoothed at this number of positions.
    #[error(
        "nick frequencies can be smoothed over {min} to {max} positions, not {0}",
        min = Smoother::MIN,
        max = Smoother::MAX
    )]
    Smoothing(usize),
}

/// How often each reference base was read as each base at one position:
/// `[reference][read]`, both in the order A, C, G, T.
pub type Pairs = [[u64; 4]; 4];

/// The counts of the first positions from one end, both strands together,
/// beginning at the end of the molecule. Deleted bases, which mapDamage counts
/// as unchanged, are left out, as in the frequencies of `profile`.
pub fn pairs_from(counts: &Counts, end: End, positions: u32) -> Vec<Pairs> {
    const BASES: [Symbol; 4] = [Symbol::A, Symbol::C, Symbol::G, Symbol::T];
    (0..positions)
        .map(|position| {
            BASES.map(|reference| {
                BASES.map(|read| {
                    [Strand::Forward, Strand::Reverse]
                        .into_iter()
                        .map(|strand| counts.get(end, strand, position, reference, read))
                        .sum()
                })
            })
        })
        .collect()
}

/// The counts that the model is fitted to.
///
/// The positions are kept in mapDamage's order: from the 5' end inwards, then
/// from the inside to the 3' end.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Data {
    rows: Vec<Pairs>,
    /// How many of the rows, the first ones, are from the 5' end.
    five_prime: usize,
}

impl Data {
    /// The counts at both ends. Each slice begins at the end of the molecule.
    pub fn both(five_prime: &[Pairs], three_prime: &[Pairs]) -> Result<Self, ModelError> {
        if five_prime.is_empty() || five_prime.len() != three_prime.len() {
            return Err(ModelError::Positions(five_prime.len(), three_prime.len()));
        }
        Ok(Self {
            rows: five_prime
                .iter()
                .chain(three_prime.iter().rev())
                .copied()
                .collect(),
            five_prime: five_prime.len(),
        })
    }

    /// The counts at the 5' end alone, as with mapDamage's `--forward`.
    pub fn five_prime(rows: &[Pairs]) -> Result<Self, ModelError> {
        if rows.is_empty() {
            return Err(ModelError::Positions(0, 0));
        }
        Ok(Self {
            rows: rows.to_vec(),
            five_prime: rows.len(),
        })
    }

    /// The counts at the 3' end alone, as with mapDamage's `--reverse`. The
    /// slice begins at the end of the molecule.
    pub fn three_prime(rows: &[Pairs]) -> Result<Self, ModelError> {
        if rows.is_empty() {
            return Err(ModelError::Positions(0, 0));
        }
        Ok(Self {
            rows: rows.iter().rev().copied().collect(),
            five_prime: 0,
        })
    }

    /// The counts, in mapDamage's order.
    pub fn rows(&self) -> &[Pairs] {
        &self.rows
    }
}

/// The shares of A, C, G and T in the genome.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Composition([f64; 4]);

impl Composition {
    /// A quarter each. With `rho` = 1 this makes HKY85 the model of Jukes and
    /// Cantor, mapDamage's `--jukes-cantor`.
    pub const EQUAL: Self = Self([0.25; 4]);

    /// Checks the shares: all above 0, with the sum 1 up to rounding (1.5e-8,
    /// R's tolerance in `all.equal`).
    pub fn new(shares: [f64; 4]) -> Result<Self, ModelError> {
        let sum: f64 = shares.iter().sum();
        if shares.iter().all(|&share| share > 0.0) && (sum - 1.0).abs() < 1.5e-8 {
            Ok(Self(shares))
        } else {
            Err(ModelError::Composition(shares))
        }
    }
}

/// The parameters of the model, with mapDamage's names in brackets.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parameters {
    /// Rate of substitutions between sample and reference (`Theta`).
    pub theta: f64,
    /// Rate of transversions relative to transitions (`Rho`). It has to stay
    /// 1 for Jukes-Cantor.
    pub rho: f64,
    /// Probability of deamination in the double-stranded part (`DeltaD`).
    pub delta_d: f64,
    /// Probability of deamination in the overhangs (`DeltaS`).
    pub delta_s: f64,
    /// Probability that an overhang ends at each base (`Lambda`), of the 5'
    /// end.
    pub lambda: f64,
    /// The same at the 3' end (`LambdaRight`), equal to `lambda` unless
    /// mapDamage has `--diff-hangs`.
    pub lambda_right: f64,
    /// Size parameter of the negative binomial distribution of the lengths of
    /// overhangs (`LambdaDisp`). They are geometric at 1, where it stays
    /// unless mapDamage has `--var-disp`.
    pub dispersion: f64,
}

impl Parameters {
    /// Whether every parameter is where its prior in mapDamage allows it.
    fn possible(&self) -> bool {
        let probability = 0.0..=1.0;
        self.theta >= 0.0
            && self.theta.is_finite()
            && self.rho > 0.0
            && self.rho.is_finite()
            && self.dispersion > 0.0
            && self.dispersion.is_finite()
            && probability.contains(&self.delta_d)
            && probability.contains(&self.delta_s)
            && probability.contains(&self.lambda)
            && probability.contains(&self.lambda_right)
    }
}

/// The probability of each base of the sample (column) where the reference has
/// a base (row), after HKY85 with the composition of the genome.
///
/// This is the exponential of the matrix with the rates `theta` times the
/// share of the new base, times `rho` for a transversion. mapDamage finds it
/// from eigenvectors; here it has its closed form, written with `expm1` so
/// that small probabilities keep their digits.
///
/// mapDamage 2.2.3 uses the transpose of this matrix, whose rows do not add up
/// to 1 unless the four shares are equal. This tool uses the correct matrix
/// everywhere, by decision (D-38 in `docs/deviations.md`).
pub fn substitution_matrix(theta: f64, rho: f64, composition: &Composition) -> [[f64; 4]; 4] {
    let shares = &composition.0;
    // 0 for purines, 1 for pyrimidines, which alternate in A, C, G, T.
    let class = [shares[A] + shares[G], shares[C] + shares[T]];
    let transversions = libm::expm1(-(theta * rho));
    let within = class.map(|own| libm::expm1(-(theta * (own + rho * (1.0 - own)))));
    let mut matrix = [[0.0; 4]; 4];
    for (from, row) in matrix.iter_mut().enumerate() {
        for (to, probability) in row.iter_mut().enumerate() {
            let share = shares[to];
            let own = class[to % 2];
            *probability = if from == to {
                1.0 + share * (1.0 / own - 1.0) * transversions
                    + (own - share) / own * within[to % 2]
            } else if from % 2 == to % 2 {
                share * ((1.0 / own - 1.0) * transversions - within[to % 2] / own)
            } else {
                -share * transversions
            };
        }
    }
    matrix
}

/// The probability that each of the first positions from an end is in a
/// single-stranded overhang.
///
/// Half of the ends have an overhang at the strand that is read, and its
/// length is negative binomial. A `lambda` of 0 gives overhangs without end,
/// so 1/2 at every position; mapDamage has NaN there.
pub fn overhangs(lambda: f64, dispersion: f64, positions: usize) -> Vec<f64> {
    if lambda == 0.0 {
        return vec![0.5; positions];
    }
    let more = 1.0 - lambda;
    if dispersion == 1.0 {
        let mut longer = 1.0;
        return (0..positions)
            .map(|_| {
                longer *= more;
                longer / 2.0
            })
            .collect();
    }
    let mut of_length = libm::exp(dispersion * libm::log(lambda));
    let mut up_to = 0.0;
    (0..positions)
        .map(|length| {
            up_to += of_length;
            let length = length as f64;
            of_length *= (length + dispersion) / (length + 1.0) * more;
            ((1.0 - up_to) / 2.0).max(0.0)
        })
        .collect()
}

/// How the share of the damage that shows as `C>T` is set.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NickModel {
    /// From the data, smoothed along the read: mapDamage's default.
    #[default]
    Smoothed,
    /// From the data as they are: `--use-raw-nick-freq`.
    Raw,
    /// All at the 5' end and none at the 3' end: `--fix-nicks`.
    Fixed,
    /// All at both ends, for a single-stranded library: `--single-stranded`.
    SingleStranded,
}

/// The share of the damage at each position that shows as `C>T`; the rest
/// shows as `G>A`.
#[derive(Clone, Debug, PartialEq)]
pub struct Nicks {
    shares: Vec<f64>,
    fell_back: bool,
}

impl Nicks {
    /// Sets the shares for the data.
    ///
    /// The two models that use the data need a `C>T` or `G>A` and both
    /// reference bases at every position. Without, the shares are those of
    /// [`NickModel::Fixed`], and [`Nicks::fell_back`] says so.
    pub fn new(data: &Data, model: NickModel) -> Result<Self, ModelError> {
        let fixed = |fell_back| Self {
            shares: (0..data.rows.len())
                .map(|row| if row < data.five_prime { 1.0 } else { 0.0 })
                .collect(),
            fell_back,
        };
        let smooth = match model {
            NickModel::SingleStranded => {
                return Ok(Self {
                    shares: vec![1.0; data.rows.len()],
                    fell_back: false,
                });
            }
            NickModel::Fixed => return Ok(fixed(false)),
            NickModel::Raw => false,
            NickModel::Smoothed => true,
        };
        let Some(raw) = data.rows.iter().map(share_of_c_to_t).collect() else {
            return Ok(fixed(true));
        };
        let mut shares: Vec<f64> = raw;
        if smooth {
            let (left, right) = shares.split_at(data.five_prime);
            let positions = left.len().max(right.len());
            let smoother = Smoother::new(positions).ok_or(ModelError::Smoothing(positions))?;
            shares = [left, right]
                .into_iter()
                .filter(|end| !end.is_empty())
                .flat_map(|end| smoother.smooth(end))
                .map(|share| share.clamp(0.0, 1.0))
                .collect();
        }
        Ok(Self {
            shares,
            fell_back: false,
        })
    }

    /// The shares, in the order of [`Data::rows`].
    pub fn shares(&self) -> &[f64] {
        &self.shares
    }

    /// Whether the data had too few substitutions, so that the shares are
    /// fixed although the data were to set them.
    pub fn fell_back(&self) -> bool {
        self.fell_back
    }
}

/// The frequency of `C>T` over the sum of those of `C>T` and `G>A`, if there
/// is one.
fn share_of_c_to_t(pairs: &Pairs) -> Option<f64> {
    let frequency = |reference: usize, read: usize| {
        let of: u64 = pairs[reference].iter().sum();
        (of > 0).then(|| pairs[reference][read] as f64 / of as f64)
    };
    let (c_to_t, g_to_a) = (frequency(C, T)?, frequency(G, A)?);
    let both = g_to_a + c_to_t;
    (both > 0.0).then_some(c_to_t / both)
}

/// The probability of each read base (column) under a reference base (row):
/// first the substitutions, then the damage, which turns C into T with the
/// probability `c_to_t` and G into A with the probability `g_to_a`.
fn read_bases(substitutions: &[[f64; 4]; 4], c_to_t: f64, g_to_a: f64) -> [[f64; 4]; 4] {
    substitutions.map(|row| {
        [
            row[A] + row[G] * g_to_a,
            row[C] * (1.0 - c_to_t),
            row[G] * (1.0 - g_to_a),
            row[C] * c_to_t + row[T],
        ]
    })
}

/// The logarithm of the number of orders in which the read bases under one
/// reference base can come.
fn ln_orders(counts: &[u64; 4]) -> f64 {
    let ln_factorial = |count: u64| libm::lgamma(count as f64 + 1.0);
    ln_factorial(counts.iter().sum()) - counts.iter().map(|&count| ln_factorial(count)).sum::<f64>()
}

/// The data with all that does not change with the parameters.
#[derive(Clone, Debug)]
pub struct Model {
    data: Data,
    composition: Composition,
    nicks: Nicks,
    /// The part of the log-likelihood that no parameter changes.
    constant: f64,
}

impl Model {
    /// Sets up the model.
    pub fn new(
        data: Data,
        composition: Composition,
        nick_model: NickModel,
    ) -> Result<Self, ModelError> {
        let nicks = Nicks::new(&data, nick_model)?;
        let constant = data.rows.iter().flatten().map(ln_orders).sum();
        Ok(Self {
            data,
            composition,
            nicks,
            constant,
        })
    }

    /// The nick frequencies in use.
    pub fn nicks(&self) -> &Nicks {
        &self.nicks
    }

    /// The natural logarithm of the probability of the data under the
    /// parameters. It is minus infinity for parameters that are not possible,
    /// and for those under which something in the data cannot happen.
    pub fn log_likelihood(&self, parameters: &Parameters) -> f64 {
        if !parameters.possible() {
            return f64::NEG_INFINITY;
        }
        let substitutions =
            substitution_matrix(parameters.theta, parameters.rho, &self.composition);
        self.log_likelihood_with(&substitutions, parameters)
    }

    /// [`Model::log_likelihood`] with these probabilities of substitutions in
    /// place of those of `theta` and `rho`. The tests give it the matrix of
    /// mapDamage.
    pub fn log_likelihood_with(
        &self,
        substitutions: &[[f64; 4]; 4],
        parameters: &Parameters,
    ) -> f64 {
        if !parameters.possible() {
            return f64::NEG_INFINITY;
        }
        let probabilities = self.probabilities(substitutions, parameters);
        let mut sum = self.constant;
        for (pairs, probabilities) in self.data.rows.iter().zip(&probabilities) {
            for (counts, probabilities) in pairs.iter().zip(probabilities) {
                for (&count, &probability) in counts.iter().zip(probabilities) {
                    if count > 0 {
                        sum += count as f64 * libm::log(probability);
                    }
                }
            }
        }
        sum
    }

    /// The probability of each read base under each reference base, for every
    /// row of the data.
    fn probabilities(
        &self,
        substitutions: &[[f64; 4]; 4],
        parameters: &Parameters,
    ) -> Vec<[[f64; 4]; 4]> {
        self.damage(parameters)
            .into_iter()
            .map(|(c_to_t, g_to_a)| read_bases(substitutions, c_to_t, g_to_a))
            .collect()
    }

    /// The probabilities that damage turns a C into T and a G into A, for
    /// every row of the data.
    fn damage(&self, parameters: &Parameters) -> Vec<(f64, f64)> {
        let five_prime = self.data.five_prime;
        let three_prime = self.data.rows.len() - five_prime;
        let left = overhangs(parameters.lambda, parameters.dispersion, five_prime);
        let right = overhangs(parameters.lambda_right, parameters.dispersion, three_prime);
        left.iter()
            .chain(right.iter().rev())
            .zip(&self.nicks.shares)
            .map(|(&overhang, &nick)| {
                let damage = overhang * parameters.delta_s + (1.0 - overhang) * parameters.delta_d;
                (nick * damage, (1.0 - nick) * damage)
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHARES: [f64; 4] = [0.31, 0.19, 0.2, 0.3];

    const START: Parameters = Parameters {
        theta: 0.005,
        rho: 1.0,
        delta_d: 0.03,
        delta_s: 0.3,
        lambda: 0.3,
        lambda_right: 0.3,
        dispersion: 1.0,
    };

    fn product(a: &[[f64; 4]; 4], b: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
        let mut out = [[0.0; 4]; 4];
        for (i, row) in out.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = (0..4).map(|k| a[i][k] * b[k][j]).sum();
            }
        }
        out
    }

    fn assert_close(a: f64, b: f64, tolerance: f64) {
        assert!((a - b).abs() <= tolerance, "{a} and {b}");
    }

    /// Undamaged positions but for some `C>T` and `G>A`.
    fn pairs(c_to_t: u64, g_to_a: u64) -> Pairs {
        let mut pairs = [[0; 4]; 4];
        for (base, row) in pairs.iter_mut().enumerate() {
            row[base] = 100;
        }
        pairs[C][T] = c_to_t;
        pairs[G][A] = g_to_a;
        pairs
    }

    #[test]
    fn substitutions_are_probabilities_that_keep_the_composition() {
        let composition = Composition::new(SHARES).unwrap();
        for (theta, rho) in [(0.0, 1.0), (0.001, 0.5), (0.3, 4.0), (50.0, 1.0)] {
            let matrix = substitution_matrix(theta, rho, &composition);
            for row in &matrix {
                assert_close(row.iter().sum(), 1.0, 1e-15);
                assert!(row.iter().all(|&probability| probability >= 0.0));
            }
            for (to, share) in SHARES.iter().enumerate() {
                let after = (0..4).map(|from| SHARES[from] * matrix[from][to]).sum();
                assert_close(after, *share, 1e-15);
            }
        }
    }

    #[test]
    fn substitutions_over_two_times_are_those_over_their_sum() {
        let composition = Composition::new(SHARES).unwrap();
        let at = |theta| substitution_matrix(theta, 2.5, &composition);
        let (one, both) = (product(&at(0.1), &at(0.25)), at(0.35));
        for (a, b) in one.iter().flatten().zip(both.iter().flatten()) {
            assert_close(*a, *b, 1e-15);
        }
        // And for a short time they are the rates.
        let short = at(1e-9);
        assert_close(short[A][G] / 1e-9, SHARES[G], 1e-8);
        assert_close(short[A][C] / 1e-9, 2.5 * SHARES[C], 1e-8);
    }

    #[test]
    fn compositions_are_checked() {
        for shares in [
            [0.0, 0.5, 0.25, 0.25],
            [0.3; 4],
            [f64::NAN, 0.3, 0.3, 0.3],
            [-0.1, 0.5, 0.3, 0.3],
        ] {
            assert!(Composition::new(shares).is_err());
        }
    }

    #[test]
    fn a_dispersion_near_one_is_nearly_geometric() {
        let geometric = overhangs(0.3, 1.0, 12);
        let near = overhangs(0.3, 1.0 + 1e-12, 12);
        for (a, b) in geometric.iter().zip(&near) {
            assert_close(*a, *b, 1e-11);
        }
    }

    #[test]
    fn overhangs_without_end_are_the_limit_of_long_ones() {
        assert_eq!(overhangs(0.0, 1.0, 3), [0.5; 3]);
        for share in overhangs(1e-12, 1.0, 3) {
            assert_close(share, 0.5, 1e-11);
        }
    }

    #[test]
    fn data_are_checked() {
        let one = [pairs(1, 1)];
        assert_eq!(Data::both(&[], &[]), Err(ModelError::Positions(0, 0)));
        assert_eq!(Data::both(&one, &[]), Err(ModelError::Positions(1, 0)));
        assert!(Data::five_prime(&[]).is_err());
        assert!(Data::three_prime(&[]).is_err());
    }

    #[test]
    fn nicks_fall_back_where_a_position_has_no_damage() {
        let some = vec![pairs(3, 1); 6];
        let (c_to_t, g_to_a) = (3.0 / 103.0, 1.0 / 101.0);
        let expected = c_to_t / (c_to_t + g_to_a);
        let mut none = some.clone();
        none[4] = pairs(0, 0);
        for model in [NickModel::Smoothed, NickModel::Raw] {
            let nicks = Nicks::new(&Data::both(&some, &some).unwrap(), model).unwrap();
            assert!(!nicks.fell_back());
            for share in nicks.shares() {
                assert_close(*share, expected, 1e-12);
            }
            let nicks = Nicks::new(&Data::both(&some, &none).unwrap(), model).unwrap();
            assert!(nicks.fell_back());
            assert_eq!(nicks.shares()[..6], [1.0; 6]);
            assert_eq!(nicks.shares()[6..], [0.0; 6]);
        }
    }

    #[test]
    fn too_few_or_too_many_positions_are_not_smoothed() {
        for positions in [1, Smoother::MIN - 1, Smoother::MAX + 1] {
            let data = Data::five_prime(&vec![pairs(3, 1); positions]).unwrap();
            assert_eq!(
                Nicks::new(&data, NickModel::Smoothed),
                Err(ModelError::Smoothing(positions))
            );
            assert!(Nicks::new(&data, NickModel::Raw).is_ok());
        }
    }

    #[test]
    fn what_cannot_happen_has_no_likelihood_and_what_did_not_happen_does_not_matter() {
        let without_substitutions = Parameters {
            theta: 0.0,
            ..START
        };
        let composition = Composition::EQUAL;
        let damaged = Data::five_prime(&[pairs(5, 0); 3]).unwrap();
        let model = Model::new(damaged, composition, NickModel::Fixed).unwrap();
        // mapDamage has NaN here, from 0 times the logarithm of 0.
        assert!(model.log_likelihood(&without_substitutions).is_finite());

        let mut diverged = pairs(5, 0);
        diverged[A][C] = 1;
        let model = Model::new(
            Data::five_prime(&[diverged]).unwrap(),
            composition,
            NickModel::Fixed,
        )
        .unwrap();
        assert_eq!(
            model.log_likelihood(&without_substitutions),
            f64::NEG_INFINITY
        );
        assert!(model.log_likelihood(&START).is_finite());
    }

    #[test]
    fn parameters_out_of_range_have_no_likelihood() {
        let data = Data::five_prime(&[pairs(5, 1); 3]).unwrap();
        let model = Model::new(data, Composition::EQUAL, NickModel::Fixed).unwrap();
        assert!(model.log_likelihood(&START).is_finite());
        let changes: [fn(&mut Parameters); 10] = [
            |p| p.theta = -0.1,
            |p| p.theta = f64::INFINITY,
            |p| p.rho = 0.0,
            |p| p.delta_d = 1.1,
            |p| p.delta_d = f64::NAN,
            |p| p.delta_s = -0.1,
            |p| p.lambda = 1.1,
            |p| p.lambda_right = -0.1,
            |p| p.dispersion = 0.0,
            |p| p.rho = f64::NAN,
        ];
        for change in changes {
            let mut parameters = START;
            change(&mut parameters);
            assert_eq!(model.log_likelihood(&parameters), f64::NEG_INFINITY);
        }
    }

    #[test]
    fn the_likelihoods_of_all_outcomes_add_up_to_one() {
        // Two reads over a reference C: every way of reading them.
        let mut sum = 0.0;
        for a in 0..=2 {
            for c in 0..=2 - a {
                for g in 0..=2 - a - c {
                    let mut pairs = [[0; 4]; 4];
                    pairs[C] = [a, c, g, 2 - a - c - g];
                    let data = Data::three_prime(&[pairs]).unwrap();
                    let composition = Composition::new(SHARES).unwrap();
                    let model = Model::new(data, composition, NickModel::SingleStranded).unwrap();
                    sum += libm::exp(model.log_likelihood(&START));
                }
            }
        }
        assert_close(sum, 1.0, 1e-14);
    }
}
