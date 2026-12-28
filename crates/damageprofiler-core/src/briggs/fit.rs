//! The parameters of the damage model under which the data are most likely,
//! with 95% confidence intervals.
//!
//! The maximum is climbed to by Fisher scoring with the damping of Marquardt,
//! within the bounds of the parameters, from a few fixed starts. An interval
//! holds the values of a parameter for which the likelihood, at the best
//! values of the others, is not below that of the maximum by more than the
//! 95% point of chi-squared with one degree of freedom allows. So it can end
//! at a bound, and is all that is possible where the data say nothing. Such a
//! parameter has no estimate, since the most likely value is then no better
//! supported than any other.
//!
//! Nothing is random, and all arithmetic is the same on every platform.
//!
//! The intervals take the nick frequencies as known and the bases as
//! independent of each other. Where a parameter is at a bound, 95% is
//! approximate.

use super::{Model, Pairs, Parameters, substitution_matrix};

/// Half the 95% point of chi-squared with one degree of freedom.
const DROP: f64 = 1.920_729_410_347_062;

/// What is nearer to the end of what is possible than this is reported as that
/// end. A climb stops a little before a bound, since the last steps are not
/// worth it, and a rate of one in a million is beyond what reads can show.
const NEAR: f64 = 1e-6;

/// Where the climbs begin: `delta_d`, `delta_s` and `lambda`. Along `lambda`
/// the likelihood can have several peaks where there is little damage.
const STARTS: [(f64, f64, f64); 7] = [
    (0.01, 0.3, 0.3),
    (0.05, 0.8, 0.1),
    (0.001, 0.05, 0.6),
    (0.01, 0.7, 0.7),
    (0.1, 0.02, 0.3),
    (0.001, 0.5, 0.95),
    (0.002, 0.0, 0.0),
];

/// The parameters with the damage of one of [`STARTS`].
fn with_damage(at: Parameters, (delta_d, delta_s, lambda): (f64, f64, f64)) -> Parameters {
    Parameters {
        delta_d,
        delta_s,
        lambda,
        lambda_right: lambda,
        ..at
    }
}

/// The parameters that can be fitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameter {
    /// [`Parameters::theta`]
    Theta,
    /// [`Parameters::rho`]
    Rho,
    /// [`Parameters::delta_d`]
    DeltaD,
    /// [`Parameters::delta_s`]
    DeltaS,
    /// [`Parameters::lambda`]
    Lambda,
    /// [`Parameters::lambda_right`]
    LambdaRight,
    /// [`Parameters::dispersion`], which [`super::mcmc`] can draw and
    /// [`fit`] leaves as it is.
    Dispersion,
}

impl Parameter {
    /// The name in the files.
    pub const fn name(self) -> &'static str {
        match self {
            Self::Theta => "theta",
            Self::Rho => "rho",
            Self::DeltaD => "delta_d",
            Self::DeltaS => "delta_s",
            Self::Lambda => "lambda",
            Self::LambdaRight => "lambda_right",
            Self::Dispersion => "dispersion",
        }
    }

    /// The least and the largest value that is tried. For the two rates these
    /// stand for 0 and for no limit.
    const fn bounds(self) -> (f64, f64) {
        match self {
            Self::Theta => (0.0, 10.0),
            Self::Rho => (1e-6, 1e6),
            Self::Dispersion => (0.0, f64::INFINITY),
            _ => (0.0, 1.0),
        }
    }

    /// Its value among all parameters.
    pub fn get(self, at: &Parameters) -> f64 {
        match self {
            Self::Theta => at.theta,
            Self::Rho => at.rho,
            Self::DeltaD => at.delta_d,
            Self::DeltaS => at.delta_s,
            Self::Lambda => at.lambda,
            Self::LambdaRight => at.lambda_right,
            Self::Dispersion => at.dispersion,
        }
    }

    /// Sets the value, cut to the bounds. Without a `lambda_right` of its own
    /// (`shared`), the 3' end follows `lambda`.
    pub(super) fn set(self, at: &mut Parameters, value: f64, shared: bool) {
        let (least, most) = self.bounds();
        let value = value.clamp(least, most);
        match self {
            Self::Theta => at.theta = value,
            Self::Rho => at.rho = value,
            Self::DeltaD => at.delta_d = value,
            Self::DeltaS => at.delta_s = value,
            Self::Lambda => {
                at.lambda = value;
                if shared {
                    at.lambda_right = value;
                }
            }
            Self::LambdaRight => at.lambda_right = value,
            Self::Dispersion => at.dispersion = value,
        }
    }

    /// The least and the largest value that is possible, as they are reported.
    pub const fn range(self) -> (f64, f64) {
        match self {
            Self::Theta | Self::Rho | Self::Dispersion => (0.0, f64::INFINITY),
            _ => (0.0, 1.0),
        }
    }

    /// A value as it is reported: one that is [`NEAR`] an end of the range is
    /// that end. `rho` is a ratio, so for it that is a factor.
    fn reported(self, value: f64) -> f64 {
        let (least, most) = self.range();
        let last = match self {
            Self::Theta => self.bounds().1,
            Self::Rho => 0.1 / NEAR,
            _ => 1.0 - NEAR,
        };
        let first = if matches!(self, Self::Rho) {
            10.0 * NEAR
        } else {
            NEAR
        };
        if value <= first {
            least
        } else if value >= last {
            most
        } else {
            value
        }
    }
}

/// Which parameters are fitted besides `theta`, `delta_d`, `delta_s` and
/// `lambda`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FitOptions {
    /// `rho` stays 1, as for Jukes-Cantor, which also needs
    /// [`super::Composition::EQUAL`].
    pub rho_is_one: bool,
    /// The overhangs of the 3' end have a `lambda_right` of their own.
    pub different_overhangs: bool,
}

/// A parameter with its 95% confidence interval.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Estimate {
    /// Which one.
    pub parameter: Parameter,
    /// The most likely value; `None` if the interval is all that is possible,
    /// as that of `lambda` where there is no damage.
    pub value: Option<f64>,
    /// The lower end of the interval.
    pub lower: f64,
    /// The upper end of the interval; infinite if the data set no limit.
    pub upper: f64,
}

impl Estimate {
    /// What is known of a parameter without data.
    pub const fn unknown(parameter: Parameter) -> Self {
        let (lower, upper) = parameter.range();
        Self {
            parameter,
            value: None,
            lower,
            upper,
        }
    }
}

/// The result of [`fit`].
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// The fitted parameters, in the order of [`Parameter`].
    pub estimates: Vec<Estimate>,
    /// All parameters at the maximum.
    pub parameters: Parameters,
    /// The log-likelihood there.
    pub log_likelihood: f64,
}

impl FitOptions {
    /// The parameters that are fitted, in the order of [`Fit::estimates`].
    pub fn parameters(self) -> Vec<Parameter> {
        let mut free = vec![Parameter::Theta];
        if !self.rho_is_one {
            free.push(Parameter::Rho);
        }
        free.extend([Parameter::DeltaD, Parameter::DeltaS, Parameter::Lambda]);
        if self.different_overhangs {
            free.push(Parameter::LambdaRight);
        }
        free
    }
}

/// Fits the model. `None` without a single count.
pub fn fit(model: &Model, options: FitOptions) -> Option<Fit> {
    if model.data.rows.iter().flatten().flatten().all(|&n| n == 0) {
        return None;
    }
    let free = options.parameters();
    let climb = Climb {
        model,
        shared: !options.different_overhangs,
    };

    let theta = other_mismatches(&model.data.rows);
    let mut best: Option<Point> = None;
    for start in STARTS {
        let rates = Parameters {
            theta,
            rho: 1.0,
            delta_d: 0.0,
            delta_s: 0.0,
            lambda: 0.0,
            lambda_right: 0.0,
            dispersion: 1.0,
        };
        let point = climb.from(with_damage(rates, start), &free);
        if best.is_none_or(|best| point.height > best.height) {
            best = Some(point);
        }
    }
    let mut best = best?;

    // Following a parameter can lead to a higher maximum than the starts did.
    // Then the intervals begin again from there.
    let estimates = 'again: loop {
        let errors = climb.standard_errors(&best.at, &free);
        let mut estimates = Vec::with_capacity(free.len());
        for (&parameter, error) in free.iter().zip(errors) {
            let mut ends = [0.0; 2];
            for (end, upwards) in ends.iter_mut().zip([false, true]) {
                match climb.end_of_interval(&best, parameter, error, upwards, &free) {
                    Ok(value) => *end = parameter.reported(value),
                    Err(higher) => {
                        best = climb.from(higher.at, &free);
                        continue 'again;
                    }
                }
            }
            // That holds too for one that changes nothing at the maximum.
            let open = (ends[0], ends[1]) == parameter.range();
            estimates.push(Estimate {
                parameter,
                value: (!open).then(|| parameter.reported(parameter.get(&best.at))),
                lower: ends[0],
                upper: ends[1],
            });
        }
        break estimates;
    };
    Some(Fit {
        estimates,
        parameters: best.at,
        log_likelihood: best.height,
    })
}

/// A start for `theta`: twice the share of the read bases that differ from
/// the reference otherwise than by `C>T` and `G>A`.
fn other_mismatches(rows: &[Pairs]) -> f64 {
    let (mut other, mut all) = (0, 0);
    for pairs in rows {
        for (reference, counts) in pairs.iter().enumerate() {
            for (read, &count) in counts.iter().enumerate() {
                all += count;
                if reference != read && !matches!((reference, read), (1, 3) | (2, 0)) {
                    other += count;
                }
            }
        }
    }
    (2.0 * other as f64 / all as f64).clamp(1e-4, 1.0)
}

/// Parameters and the log-likelihood under them.
#[derive(Clone, Copy, Debug)]
struct Point {
    at: Parameters,
    height: f64,
}

pub(super) struct Climb<'a> {
    pub(super) model: &'a Model,
    /// Whether both ends have the same overhangs.
    pub(super) shared: bool,
}

impl Climb<'_> {
    fn probabilities(&self, at: &Parameters) -> Vec<[[f64; 4]; 4]> {
        let matrix = substitution_matrix(at.theta, at.rho, &self.model.composition);
        self.model.probabilities(&matrix, at)
    }

    /// The slope of the log-likelihood along the free parameters, and the
    /// expected information about them.
    fn slope_and_information(
        &self,
        at: &Parameters,
        free: &[Parameter],
    ) -> (Vec<f64>, Vec<Vec<f64>>) {
        let here = self.probabilities(at);
        let changes: Vec<Vec<[[f64; 4]; 4]>> = free
            .iter()
            .map(|parameter| {
                let value = parameter.get(at);
                let step = 1e-4 * value.max(1e-4);
                let (mut below, mut above) = (*at, *at);
                parameter.set(&mut below, value - step, self.shared);
                parameter.set(&mut above, value + step, self.shared);
                let width = parameter.get(&above) - parameter.get(&below);
                let mut change = self.probabilities(&above);
                for (row, below) in change.iter_mut().zip(self.probabilities(&below)) {
                    for (cell, below) in row.iter_mut().flatten().zip(below.iter().flatten()) {
                        *cell = (*cell - below) / width;
                    }
                }
                change
            })
            .collect();
        let mut slope = vec![0.0; free.len()];
        let mut information = vec![vec![0.0; free.len()]; free.len()];
        for (row, pairs) in self.model.data.rows.iter().enumerate() {
            for (reference, counts) in pairs.iter().enumerate() {
                let total = counts.iter().sum::<u64>() as f64;
                for (read, &count) in counts.iter().enumerate() {
                    let probability = here[row][reference][read];
                    if probability <= 0.0 {
                        continue;
                    }
                    for (i, change) in changes.iter().enumerate() {
                        let relative = change[row][reference][read] / probability;
                        slope[i] += count as f64 * relative;
                        for (j, other) in changes.iter().enumerate().take(i + 1) {
                            information[i][j] += total * relative * other[row][reference][read];
                        }
                    }
                }
            }
        }
        for i in 0..free.len() {
            for j in 0..i {
                information[j][i] = information[i][j];
            }
        }
        (slope, information)
    }

    /// Climbs from a point to a maximum along the free parameters.
    fn from(&self, start: Parameters, free: &[Parameter]) -> Point {
        const STEPS: usize = 500;
        /// What a step has to promise to be worth taking.
        const WORTH: f64 = 1e-10;

        let mut point = Point {
            at: start,
            height: self.model.log_likelihood(&start),
        };
        let mut damping = 1e-3;
        for _ in 0..STEPS {
            let (slope, information) = self.slope_and_information(&point.at, free);
            // A parameter at a bound that would go beyond stays there, and so
            // does one that changes nothing.
            let moving: Vec<usize> = (0..free.len())
                .filter(|&i| {
                    let (least, most) = free[i].bounds();
                    let value = free[i].get(&point.at);
                    information[i][i] > 0.0
                        && !(value <= least && slope[i] <= 0.0)
                        && !(value >= most && slope[i] >= 0.0)
                })
                .collect();
            let mut climbed = false;
            while damping < 1e12 {
                let Some((step, shortened)) =
                    step_within(&point.at, free, &slope, &information, &moving, damping)
                else {
                    damping *= 10.0;
                    continue;
                };
                let promise: f64 = slope.iter().zip(&step).map(|(slope, s)| slope * s).sum();
                if promise < WORTH {
                    if shortened {
                        // Going all the way to a bound is not worth it, but
                        // a shorter step can be.
                        damping *= 10.0;
                        continue;
                    }
                    break;
                }
                let mut at = point.at;
                for (parameter, s) in free.iter().zip(&step) {
                    let value = parameter.get(&at) + s;
                    parameter.set(&mut at, value, self.shared);
                }
                let height = self.model.log_likelihood(&at);
                if height > point.height {
                    point = Point { at, height };
                    damping = (damping / 10.0).max(1e-9);
                    climbed = true;
                    break;
                }
                damping *= 10.0;
            }
            if !climbed {
                break;
            }
        }
        point
    }

    /// The standard error of each free parameter by the information at a
    /// point, to begin the search for the ends of the intervals with.
    pub(super) fn standard_errors(&self, at: &Parameters, free: &[Parameter]) -> Vec<f64> {
        let (_, information) = self.slope_and_information(at, free);
        information
            .iter()
            .enumerate()
            .map(|(i, row)| {
                if row[i] > 0.0 {
                    1.0 / row[i].sqrt()
                } else {
                    f64::INFINITY
                }
            })
            .collect()
    }

    /// The value on one side of the maximum where the likelihood has dropped
    /// by [`DROP`], or the bound. `Err` with a point that is higher than the
    /// maximum if there is one on the way.
    ///
    /// The search follows the others from the maximum, which can leave them on
    /// a lower peak. So the end it finds is tried from all of [`STARTS`], and
    /// the search goes on from there if one of them does better.
    fn end_of_interval(
        &self,
        best: &Point,
        parameter: Parameter,
        error: f64,
        upwards: bool,
        free: &[Parameter],
    ) -> Result<f64, Point> {
        let others: Vec<Parameter> = free.iter().copied().filter(|p| *p != parameter).collect();
        let (least, most) = parameter.bounds();
        let bound = if upwards { most } else { least };
        let top = parameter.get(&best.at);
        // About proportional to the distance from the maximum, which the
        // search for its zero is quick on. The others start from where they
        // were best for the last value inside the interval.
        let beyond = |value: f64, from: &Parameters| -> Result<(f64, Parameters), Point> {
            let mut start = *from;
            parameter.set(&mut start, value, self.shared);
            let point = self.from(start, &others);
            let drop = best.height - point.height;
            if drop < -1e-6 {
                return Err(point);
            }
            Ok((drop.max(0.0).sqrt() - DROP.sqrt(), point.at))
        };

        let mut inside = (top, -DROP.sqrt());
        let mut near = best.at;
        loop {
            let end = self.crossing(&beyond, &mut inside, &mut near, error, bound)?;
            if end == bound {
                return Ok(bound);
            }
            let mut higher = false;
            for start in STARTS {
                let (height, at) = beyond(end, &with_damage(near, start))?;
                if height < -1e-6 && (!higher || height < inside.1) {
                    inside = (end, height);
                    near = at;
                    higher = true;
                }
            }
            if !higher {
                return Ok(end);
            }
        }
    }

    /// Where `beyond` crosses zero between a value inside the interval, which
    /// is moved along, and the bound; the bound if it does not.
    fn crossing(
        &self,
        beyond: &impl Fn(f64, &Parameters) -> Result<(f64, Parameters), Point>,
        inside: &mut (f64, f64),
        near: &mut Parameters,
        error: f64,
        bound: f64,
    ) -> Result<f64, Point> {
        let mut step = (2.0 * error).max(1e-9);
        let mut outside = loop {
            if inside.0 == bound {
                return Ok(bound);
            }
            let value = if bound > inside.0 {
                (inside.0 + step).min(bound)
            } else {
                (inside.0 - step).max(bound)
            };
            let (height, at) = beyond(value, near)?;
            if height > 0.0 {
                break (value, height);
            }
            *inside = (value, height);
            *near = at;
            step *= 2.0;
        };

        // Regula falsi with the correction of the Illinois algorithm, and the
        // middle where a value is infinite.
        let mut last_inside = None;
        for _ in 0..100 {
            let width = outside.0 - inside.0;
            if width.abs() <= 1e-9 * inside.0.abs().max(1e-6) {
                break;
            }
            let part = -inside.1 / (outside.1 - inside.1);
            let value = inside.0
                + width
                    * if part.is_finite() && part > 0.0 {
                        part
                    } else {
                        0.5
                    };
            let (height, at) = beyond(value, near)?;
            if height.abs() < 1e-8 {
                return Ok(value);
            }
            if height > 0.0 {
                outside = (value, height);
                if last_inside == Some(false) {
                    inside.1 /= 2.0;
                }
                last_inside = Some(false);
            } else {
                *inside = (value, height);
                *near = at;
                if last_inside == Some(true) {
                    outside.1 /= 2.0;
                }
                last_inside = Some(true);
            }
        }
        Ok(inside.0)
    }
}

/// A step for every free parameter that stays within the bounds. One that
/// would leave them goes to its bound, and the others are chosen again, given
/// that. Otherwise they would go where they are best only if it could leave.
/// Also says whether one was moved to its bound.
fn step_within(
    at: &Parameters,
    free: &[Parameter],
    slope: &[f64],
    information: &[Vec<f64>],
    moving: &[usize],
    damping: f64,
) -> Option<(Vec<f64>, bool)> {
    let mut step = vec![0.0; free.len()];
    let mut shortened = false;
    let mut moving = moving.to_vec();
    let mut slope = slope.to_vec();
    loop {
        let part = damped_step(&slope, information, &moving, damping)?;
        let leaving = moving.iter().zip(&part).position(|(&i, s)| {
            let (least, most) = free[i].bounds();
            !(least..=most).contains(&(free[i].get(at) + s))
        });
        let Some(place) = leaving else {
            for (&i, s) in moving.iter().zip(&part) {
                step[i] = *s;
            }
            return Some((step, shortened));
        };
        let i = moving.remove(place);
        let (least, most) = free[i].bounds();
        let to = if part[place] < 0.0 { least } else { most };
        step[i] = to - free[i].get(at);
        shortened |= step[i] != 0.0;
        for (slope, row) in slope.iter_mut().zip(information) {
            *slope -= row[i] * step[i];
        }
    }
}

/// Solves (I + damping diag(I)) s = slope for the parameters that move.
/// `None` if the matrix is not positive definite in the arithmetic at hand.
fn damped_step(
    slope: &[f64],
    information: &[Vec<f64>],
    moving: &[usize],
    damping: f64,
) -> Option<Vec<f64>> {
    // Scaled to a diagonal of 1, as the parameters are of different sizes.
    let scale: Vec<f64> = moving.iter().map(|&i| information[i][i].sqrt()).collect();
    let n = moving.len();
    let mut root = vec![vec![0.0; n]; n];
    let mut half: Vec<f64> = Vec::with_capacity(n);
    for i in 0..n {
        for j in 0..=i {
            let mut rest = information[moving[i]][moving[j]] / (scale[i] * scale[j]);
            if i == j {
                rest += damping;
            }
            rest -= (0..j).map(|k| root[i][k] * root[j][k]).sum::<f64>();
            root[i][j] = if i == j {
                if rest.is_nan() || rest <= 1e-14 {
                    return None;
                }
                rest.sqrt()
            } else {
                rest / root[j][j]
            };
        }
        let known: f64 = (0..i).map(|k| root[i][k] * half[k]).sum();
        half.push((slope[moving[i]] / scale[i] - known) / root[i][i]);
    }
    let mut step = vec![0.0; n];
    for i in (0..n).rev() {
        let known: f64 = (i + 1..n).map(|k| root[k][i] * step[k]).sum();
        step[i] = (half[i] - known) / root[i][i];
    }
    for (step, scale) in step.iter_mut().zip(&scale) {
        *step /= scale;
    }
    Some(step)
}

#[cfg(test)]
mod tests {
    use super::super::{Composition, Data, NickModel};
    use super::*;

    const TRUTH: Parameters = Parameters {
        theta: 0.006,
        rho: 0.6,
        delta_d: 0.02,
        delta_s: 0.6,
        lambda: 0.35,
        lambda_right: 0.35,
        dispersion: 1.0,
    };

    fn composition() -> Composition {
        Composition::new([0.3, 0.2, 0.2, 0.3]).unwrap()
    }

    /// A generator of random numbers from 0 to 1 (SplitMix64).
    struct Random(u64);

    impl Random {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
        }
    }

    /// Data of the model with `reads` of each reference base at each position:
    /// drawn at random, or the expected counts.
    fn data(truth: &Parameters, reads: u64, mut random: Option<&mut Random>) -> Data {
        let empty = Data::both(&[[[0; 4]; 4]; 12], &[[[0; 4]; 4]; 12]).unwrap();
        let model = Model::new(empty.clone(), composition(), NickModel::Fixed).unwrap();
        let matrix = substitution_matrix(truth.theta, truth.rho, &composition());
        let mut rows = empty.rows;
        for (pairs, probabilities) in rows.iter_mut().zip(model.probabilities(&matrix, truth)) {
            for (counts, probabilities) in pairs.iter_mut().zip(probabilities) {
                match &mut random {
                    Some(random) => {
                        for _ in 0..reads {
                            let mut left = random.next();
                            let read = probabilities.iter().position(|probability| {
                                left -= probability;
                                left < 0.0
                            });
                            counts[read.unwrap_or(3)] += 1;
                        }
                    }
                    None => {
                        for (count, probability) in counts.iter_mut().zip(probabilities) {
                            *count = (reads as f64 * probability).round() as u64;
                        }
                    }
                }
            }
        }
        Data {
            rows,
            five_prime: 12,
        }
    }

    fn fitted(data: Data, options: FitOptions) -> Fit {
        let model = Model::new(data, composition(), NickModel::Fixed).unwrap();
        fit(&model, options).unwrap()
    }

    #[test]
    fn expected_counts_give_the_parameters_back() {
        let other = Parameters {
            lambda_right: 0.2,
            ..TRUTH
        };
        for (truth, different_overhangs) in [(TRUTH, false), (other, true)] {
            let options = FitOptions {
                different_overhangs,
                ..FitOptions::default()
            };
            let fit = fitted(data(&truth, 1_000_000_000, None), options);
            assert_eq!(fit.estimates.len(), if different_overhangs { 6 } else { 5 });
            for estimate in &fit.estimates {
                let truth = estimate.parameter.get(&truth);
                assert!(
                    (estimate.value.unwrap() - truth).abs() < 1e-5 * truth,
                    "{estimate:?}, not {truth}"
                );
                assert!(estimate.lower < truth && truth < estimate.upper);
            }
        }
    }

    #[test]
    fn the_likelihood_at_the_ends_of_the_intervals_has_dropped_as_it_should() {
        let model = Model::new(data(&TRUTH, 5_000, None), composition(), NickModel::Fixed).unwrap();
        let fit = fit(&model, FitOptions::default()).unwrap();
        let climb = Climb {
            model: &model,
            shared: true,
        };
        let free: Vec<Parameter> = fit.estimates.iter().map(|e| e.parameter).collect();
        for estimate in &fit.estimates {
            for end in [estimate.lower, estimate.upper] {
                let mut at = fit.parameters;
                estimate.parameter.set(&mut at, end, true);
                let others: Vec<_> = free
                    .iter()
                    .copied()
                    .filter(|p| *p != estimate.parameter)
                    .collect();
                let drop = fit.log_likelihood - climb.from(at, &others).height;
                assert!((drop - DROP).abs() < 1e-5, "{estimate:?}: {drop}");
            }
        }
    }

    #[test]
    fn about_95_of_100_intervals_have_the_parameter() {
        const THREADS: u64 = 4;
        let runs = 200;
        let hits_of = |seed: u64| {
            let mut random = Random(seed);
            let mut hits = [0_u32; 5];
            for _ in 0..runs / THREADS {
                let fit = fitted(
                    data(&TRUTH, 2_000, Some(&mut random)),
                    FitOptions::default(),
                );
                for (hit, estimate) in hits.iter_mut().zip(&fit.estimates) {
                    let truth = estimate.parameter.get(&TRUTH);
                    *hit += u32::from(estimate.lower <= truth && truth <= estimate.upper);
                }
            }
            hits
        };
        let mut hits = [0; 5];
        std::thread::scope(|scope| {
            let threads: Vec<_> = (1..=THREADS)
                .map(|seed| scope.spawn(move || hits_of(seed)))
                .collect();
            for thread in threads {
                for (sum, hit) in hits.iter_mut().zip(thread.join().unwrap()) {
                    *sum += hit;
                }
            }
        });
        // 190 expected, with a standard deviation of 3.1.
        for hit in hits {
            assert!((179..=200).contains(&hit), "{hits:?} of {runs}");
        }
    }

    /// The tolerance of PLAN.md (OP-11). `rho`, a ratio of two rare events, is
    /// not a probability and gets three times as much.
    #[test]
    fn reads_drawn_from_the_model_give_the_parameters_within_a_hundredth() {
        // 100,000 reads, a quarter of them with each base at a position.
        let fit = fitted(
            data(&TRUTH, 25_000, Some(&mut Random(7))),
            FitOptions::default(),
        );
        for estimate in &fit.estimates {
            let off = (estimate.value.unwrap() - estimate.parameter.get(&TRUTH)).abs();
            let allowed = match estimate.parameter {
                Parameter::Rho => 0.03,
                _ => 0.01,
            };
            assert!(off < allowed, "{estimate:?}");
        }
    }

    #[test]
    fn without_damage_the_deltas_are_near_0_and_lambda_is_open() {
        let truth = Parameters {
            delta_d: 0.0,
            delta_s: 0.0,
            ..TRUTH
        };
        let fit = fitted(data(&truth, 100_000, None), FitOptions::default());
        let [_, _, delta_d, delta_s, lambda] = fit.estimates[..] else {
            panic!("five parameters");
        };
        assert!(
            delta_d.value.unwrap() < 1e-4 && delta_d.lower == 0.0,
            "{delta_d:?}"
        );
        assert!(delta_s.lower == 0.0, "{delta_s:?}");
        assert!(lambda.lower == 0.0 && lambda.upper == 1.0, "{lambda:?}");
    }

    #[test]
    fn data_without_a_mismatch_or_without_a_count() {
        let mut same = [[0; 4]; 4];
        for (base, row) in same.iter_mut().enumerate() {
            row[base] = 1_000;
        }
        let rows = [same; 12];
        let fit_all = fitted(Data::both(&rows, &rows).unwrap(), FitOptions::default());
        for estimate in &fit_all.estimates {
            if matches!(estimate.parameter, Parameter::Theta | Parameter::DeltaD) {
                assert_eq!(estimate.value, Some(0.0), "{estimate:?}");
                assert_eq!(estimate.lower, 0.0);
                assert!(estimate.upper > 0.0);
            }
        }
        let none = [[[0; 4]; 4]; 12];
        let model = Model::new(
            Data::both(&none, &none).unwrap(),
            composition(),
            NickModel::Fixed,
        )
        .unwrap();
        assert_eq!(fit(&model, FitOptions::default()), None);
    }

    /// Little damage gives the likelihood several peaks along `lambda`. No
    /// point of a grid may be better than an end of an interval allows.
    #[test]
    fn the_intervals_hold_with_little_damage_too() {
        let truth = Parameters {
            delta_d: 0.0005,
            delta_s: 0.002,
            ..TRUTH
        };
        std::thread::scope(|scope| {
            for seed in 1..=4 {
                scope.spawn(move || {
                    let drawn = data(&truth, 1_500, Some(&mut Random(seed)));
                    let model = Model::new(drawn, composition(), NickModel::Fixed).unwrap();
                    let fit = fit(&model, FitOptions::default()).unwrap();
                    let climb = Climb {
                        model: &model,
                        shared: true,
                    };
                    for estimate in &fit.estimates {
                        let parameter = estimate.parameter;
                        let (least, most) = parameter.bounds();
                        let others: Vec<_> = fit
                            .estimates
                            .iter()
                            .map(|e| e.parameter)
                            .filter(|p| *p != parameter)
                            .collect();
                        for end in [estimate.lower, estimate.upper] {
                            // The best of many starts, not only of STARTS.
                            let mut height = f64::NEG_INFINITY;
                            for lambda in [0.0, 0.03, 0.2, 0.45, 0.8, 0.99, 1.0] {
                                for (delta_d, delta_s) in [(1e-4, 0.9), (3e-3, 1e-4), (0.03, 0.03)]
                                {
                                    let mut at =
                                        with_damage(fit.parameters, (delta_d, delta_s, lambda));
                                    parameter.set(&mut at, end, true);
                                    height = height.max(climb.from(at, &others).height);
                                }
                            }
                            let drop = fit.log_likelihood - height;
                            if (end <= least && least == 0.0) || end >= most {
                                assert!(drop < DROP + 1e-5, "{seed}: {estimate:?}, {drop}");
                            } else if end > 0.0 {
                                assert!((drop - DROP).abs() < 1e-4, "{seed}: {estimate:?}, {drop}");
                            }
                        }
                    }
                });
            }
        });
    }

    #[test]
    fn a_parameter_that_changes_nothing_has_no_estimate() {
        // Data without damage: with both deltas at 0, lambda does nothing.
        let mut rows = [[[0; 4]; 4]; 12];
        for pairs in &mut rows {
            for (base, row) in pairs.iter_mut().enumerate() {
                *row = [5; 4];
                row[base] = 1_000;
            }
            pairs[1][3] = 0;
            pairs[2][0] = 0;
        }
        let fit = fitted(Data::both(&rows, &rows).unwrap(), FitOptions::default());
        let [_, _, delta_d, delta_s, lambda] = fit.estimates[..] else {
            panic!("five parameters");
        };
        assert_eq!(delta_d.value, Some(0.0));
        for open in [delta_s, lambda] {
            assert_eq!(open.value, None);
            assert_eq!((open.lower, open.upper), (0.0, 1.0));
        }
    }

    /// With transversions alone, the likelihood rises for ever towards a
    /// `theta` of 0 and a `rho` without limit. That is what is reported, and
    /// not where the climb gave up.
    #[test]
    fn a_limit_that_is_never_reached_is_reported_as_the_limit() {
        let mut rows = [[[0; 4]; 4]; 12];
        for pairs in &mut rows {
            for (base, row) in pairs.iter_mut().enumerate() {
                row[base] = 100;
            }
        }
        rows[7][0][1] = 2;
        let transversions = fitted(Data::both(&rows, &rows).unwrap(), FitOptions::default());
        let [theta, rho, ..] = transversions.estimates[..] else {
            panic!("five parameters");
        };
        assert_eq!((theta.value, theta.lower), (Some(0.0), 0.0));
        assert_eq!((rho.value, rho.upper), (Some(f64::INFINITY), f64::INFINITY));
        assert!(rho.lower > 0.0, "{rho:?}");

        // And with transitions alone, rho is 0.
        rows[7][0][1] = 0;
        rows[7][0][2] = 2;
        let transitions = fitted(Data::both(&rows, &rows).unwrap(), FitOptions::default());
        let rho = transitions.estimates[1];
        assert_eq!((rho.value, rho.lower), (Some(0.0), 0.0));
        assert!(rho.upper.is_finite(), "{rho:?}");
    }

    #[test]
    fn what_is_near_the_end_of_the_range_is_that_end() {
        for (parameter, value, reported) in [
            (Parameter::Theta, 9e-7, 0.0),
            (Parameter::Theta, 2e-6, 2e-6),
            (Parameter::Theta, 10.0, f64::INFINITY),
            (Parameter::Rho, 9e-6, 0.0),
            (Parameter::Rho, 2e-5, 2e-5),
            (Parameter::Rho, 9e4, 9e4),
            (Parameter::Rho, 2e5, f64::INFINITY),
            (Parameter::DeltaS, 1.0 - 5e-7, 1.0),
            (Parameter::Lambda, 0.999, 0.999),
            (Parameter::LambdaRight, 5e-7, 0.0),
        ] {
            assert_eq!(parameter.reported(value), reported, "{parameter:?} {value}");
        }
    }

    /// A parameter has an estimate exactly if its interval leaves something
    /// out, for few counts as for many.
    #[test]
    fn an_estimate_is_given_where_the_data_exclude_a_value() {
        let mut given = [false; 2];
        let mut random = Random(3);
        for reads in [1, 2, 4, 8, 30, 300] {
            let fit = fitted(
                data(&TRUTH, reads, Some(&mut random)),
                FitOptions::default(),
            );
            for estimate in &fit.estimates {
                let whole = (estimate.lower, estimate.upper) == estimate.parameter.range();
                assert_eq!(estimate.value.is_none(), whole, "{reads}: {estimate:?}");
                given[usize::from(whole)] = true;
            }
        }
        assert_eq!(given, [true, true]);
    }

    #[test]
    fn rho_can_stay_1() {
        let options = FitOptions {
            rho_is_one: true,
            ..FitOptions::default()
        };
        let fit = fitted(data(&TRUTH, 10_000, None), options);
        assert_eq!(fit.parameters.rho, 1.0);
        assert!(fit.estimates.iter().all(|e| e.parameter != Parameter::Rho));
    }
}
