//! Whether the damage falls off from the ends of the molecules as it does in
//! old DNA: a fit of `background + amplitude * (1 - decay)^(position - 1)` to
//! how often a base is damaged at each position, and a test of it against the
//! same frequency everywhere.
//!
//! This is the curve that PyDamage and metaDMG fit. It says less than the
//! model of [`crate::briggs`] and needs fewer reads, so it suits many small
//! groups, such as the references of a metagenome.
//! See `docs/decisions/0030-exponential-decay.md`.
//!
//! The counts are binomial. For a given decay the logarithm of the likelihood
//! is concave in the frequencies at the end and far from it, so it has one
//! maximum, and only the decay has to be searched for. Nothing is random.

/// How often a base that damage changes was seen at a position, and how often
/// changed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Row {
    /// The distance from the end of the molecule, from 0.
    pub distance: u32,
    /// The reference bases under a base of a read.
    pub covered: u64,
    /// Those that the read shows damaged.
    pub damaged: u64,
}

/// A value with its 95% confidence interval, from the likelihood at the best
/// values of the others.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    /// The most likely value.
    pub value: f64,
    /// The lower end.
    pub lower: f64,
    /// The upper end.
    pub upper: f64,
}

impl Interval {
    /// All that is possible: what is known without data.
    pub const ANY: (f64, f64) = (0.0, 1.0);

    /// The value, unless the interval is all that is possible. Then the data
    /// say nothing of it.
    pub fn known(self) -> Option<f64> {
        ((self.lower, self.upper) != Self::ANY).then_some(self.value)
    }
}

/// The result of [`fit`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Decay {
    /// How much more frequent damage is at the first base than far from it.
    pub amplitude: Interval,
    /// The share of it that is lost from one position to the next. Without an
    /// amplitude it says nothing.
    pub decay: Interval,
    /// The frequency far from the ends.
    pub background: Interval,
    /// The frequency if it is the same everywhere.
    pub constant: f64,
    /// Twice the difference of the log-likelihoods of the two.
    pub statistic: f64,
    /// The probability of such a statistic without decay, by chi-squared with
    /// two degrees of freedom. It is on the safe side: too large, if anything.
    pub p_value: f64,
}

/// Half the 95% point of chi-squared with one degree of freedom.
const DROP: f64 = 1.920_729_410_347_062;

/// The decays that are tried first. Below the first, the curve is a straight
/// line over any window that is fitted.
const DECAYS: [f64; 16] = [
    0.001, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.27, 0.35, 0.44, 0.54, 0.65, 0.76, 0.87, 0.95, 1.0,
];

/// A row with the weight of the amplitude there.
#[derive(Clone, Copy)]
struct Weighted {
    damaged: f64,
    intact: f64,
    weight: f64,
}

/// The frequency far from the ends, and that at the first base.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Line {
    far: f64,
    near: f64,
}

impl Line {
    fn at(self, weight: f64) -> f64 {
        // Exact where both are the same.
        self.far + (self.near - self.far) * weight
    }
}

/// What is held fixed while the likelihood is maximised.
#[derive(Clone, Copy)]
enum Held {
    Nothing,
    Amplitude(f64),
    Background(f64),
}

/// The counts, and the frequency if it is the same everywhere.
struct Search {
    rows: Vec<Row>,
    constant: f64,
}

/// A maximum: the height above that of the constant, and where.
#[derive(Clone, Copy, Debug)]
struct Peak {
    height: f64,
    decay: f64,
    line: Line,
}

/// Fits the curve. `None` without a single count.
pub fn fit(rows: &[Row]) -> Option<Decay> {
    let rows: Vec<Row> = rows.iter().copied().filter(|row| row.covered > 0).collect();
    let covered: u64 = rows.iter().map(|row| row.covered).sum();
    if covered == 0 {
        return None;
    }
    let damaged: u64 = rows.iter().map(|row| row.damaged).sum();
    let search = Search {
        rows,
        constant: damaged as f64 / covered as f64,
    };
    let best = search.highest(Held::Nothing);
    let least = best.height - DROP;
    let amplitude = best.line.near - best.line.far;
    let height = |held| search.highest(held).height;
    let interval = |value: f64, held: fn(f64) -> Held| Interval {
        value,
        lower: crossing(value, 0.0, |x| height(held(x)) - least),
        upper: crossing(value, 1.0, |x| height(held(x)) - least),
    };
    let statistic = 2.0 * best.height;
    Some(Decay {
        amplitude: interval(amplitude, Held::Amplitude),
        decay: search.decays(best, least),
        background: interval(best.line.far, Held::Background),
        constant: search.constant,
        statistic,
        p_value: libm::exp(-best.height),
    })
}

/// Where `height`, which is not negative at `inside`, falls below 0 on the way
/// to `limit`; `limit` if it does not. By halving, with the steps of the false
/// position method where they are better.
fn crossing(inside: f64, limit: f64, height: impl Fn(f64) -> f64) -> f64 {
    let (mut good, mut bad) = (inside, limit);
    let mut above = DROP;
    let mut below = height(limit);
    if below >= 0.0 {
        return limit;
    }
    for round in 0..200 {
        if (good - bad).abs() <= 1e-9 * good.abs().max(1e-6) {
            break;
        }
        // Every third step halves, so that the interval always shrinks.
        let middle = if round % 3 == 2 || below == f64::NEG_INFINITY {
            f64::midpoint(good, bad)
        } else {
            let share = above / (above - below);
            good + (bad - good) * share.clamp(0.01, 0.99)
        };
        let here = height(middle);
        if here.abs() < 1e-9 {
            return middle;
        }
        if here > 0.0 {
            (good, above) = (middle, here);
        } else {
            (bad, below) = (middle, here);
        }
    }
    good
}

impl Search {
    fn weighted(&self, decay: f64) -> Vec<Weighted> {
        let most = self.rows.iter().map(|row| row.distance).max().unwrap_or(0);
        let mut weights = Vec::with_capacity(most as usize + 1);
        let mut weight = 1.0;
        for _ in 0..=most {
            weights.push(weight);
            weight *= 1.0 - decay;
        }
        self.rows
            .iter()
            .map(|row| Weighted {
                damaged: row.damaged as f64,
                intact: (row.covered - row.damaged) as f64,
                weight: weights[row.distance as usize],
            })
            .collect()
    }

    /// The log-likelihood above that of the constant.
    fn height(&self, rows: &[Weighted], line: Line) -> f64 {
        let mut sum = 0.0;
        for row in rows {
            let p = line.at(row.weight);
            if row.damaged > 0.0 {
                sum += row.damaged * libm::log(p / self.constant);
            }
            if row.intact > 0.0 {
                sum += row.intact * libm::log((1.0 - p) / (1.0 - self.constant));
            }
        }
        if sum.is_nan() { f64::NEG_INFINITY } else { sum }
    }

    /// The maximum for a decay.
    fn at_decay(&self, decay: f64, held: Held) -> Peak {
        let rows = self.weighted(decay);
        let line = match held {
            Held::Nothing => self.best_line(&rows),
            Held::Amplitude(amplitude) => {
                let far = steepest(&rows, 0.0, 1.0 - amplitude, |row, far| {
                    (far + amplitude * row.weight, 1.0)
                });
                Line {
                    far,
                    near: (far + amplitude).min(1.0),
                }
            }
            Held::Background(far) => {
                let near = steepest(&rows, far, 1.0, |row, near| {
                    (Line { far, near }.at(row.weight), row.weight)
                });
                Line { far, near }
            }
        };
        Peak {
            height: self.height(&rows, line),
            decay,
            line,
        }
    }

    /// The best line that does not rise away from the end.
    fn best_line(&self, rows: &[Weighted]) -> Line {
        let constant = Line {
            far: self.constant,
            near: self.constant,
        };
        let mut line = constant;
        let mut height = 0.0;
        for _ in 0..200 {
            let before = height;
            let mut better = false;
            if let Some(next) = newton(rows, line) {
                let there = self.height(rows, next);
                if there > height {
                    (line, height) = (next, there);
                    better = true;
                }
            }
            if !better {
                // One after the other, which cannot get stuck in a corner.
                let near = steepest(rows, 0.0, 1.0, |row, near| {
                    (Line { near, ..line }.at(row.weight), row.weight)
                });
                let next = Line { near, ..line };
                let far = steepest(rows, 0.0, 1.0, |row, far| {
                    (Line { far, ..next }.at(row.weight), 1.0 - row.weight)
                });
                let there = self.height(rows, Line { far, ..next });
                if there > height {
                    (line, height) = (Line { far, ..next }, there);
                }
            }
            if height - before <= 1e-11 {
                break;
            }
        }
        // It has one maximum. If that rises, the best that does not is flat.
        // Less than this is rounding.
        if line.near <= line.far || height < 1e-9 {
            constant
        } else {
            line
        }
    }

    /// The maximum over all decays.
    fn highest(&self, held: Held) -> Peak {
        let peaks = DECAYS.map(|decay| self.at_decay(decay, held));
        let mut best = 0;
        for (index, peak) in peaks.iter().enumerate() {
            if peak.height > peaks[best].height {
                best = index;
            }
        }
        let mut peak = peaks[best];
        // The golden section between the neighbours.
        let (mut low, mut high) = (
            DECAYS[best.saturating_sub(1)],
            DECAYS[(best + 1).min(DECAYS.len() - 1)],
        );
        const PART: f64 = 0.381_966_011_250_105_1;
        let mut left = self.at_decay(low + PART * (high - low), held);
        let mut right = self.at_decay(high - PART * (high - low), held);
        while high - low > 1e-6 * high {
            if left.height >= right.height {
                high = right.decay;
                right = left;
                left = self.at_decay(low + PART * (high - low), held);
            } else {
                low = left.decay;
                left = right;
                right = self.at_decay(high - PART * (high - low), held);
            }
        }
        for found in [left, right] {
            if found.height > peak.height {
                peak = found;
            }
        }
        peak
    }

    /// The interval of the decay: from the least to the largest with a
    /// likelihood that is high enough.
    fn decays(&self, best: Peak, least: f64) -> Interval {
        let height = |decay| self.at_decay(decay, Held::Nothing).height - least;
        let end = |decays: &mut dyn Iterator<Item = f64>, limit: f64| {
            let mut outside = None;
            for decay in decays {
                if height(decay) >= 0.0 {
                    return outside.map_or(limit, |outside| crossing(decay, outside, height));
                }
                outside = Some(decay);
            }
            crossing(best.decay, outside.unwrap_or(limit), height)
        };
        Interval {
            value: best.decay,
            lower: end(&mut DECAYS.into_iter().filter(|&d| d < best.decay), 0.0),
            upper: end(
                &mut DECAYS.into_iter().rev().filter(|&d| d > best.decay),
                1.0,
            ),
        }
    }
}

/// A step of Newton's method for both frequencies, cut to what is possible.
/// `None` if the counts do not tell them apart.
fn newton(rows: &[Weighted], line: Line) -> Option<Line> {
    let (mut far, mut near) = (0.0, 0.0);
    let (mut far_far, mut far_near, mut near_near) = (0.0, 0.0, 0.0);
    for row in rows {
        let p = line.at(row.weight);
        let (mut slope, mut bend) = (0.0, 0.0);
        if row.damaged > 0.0 {
            slope += row.damaged / p;
            bend += row.damaged / (p * p);
        }
        if row.intact > 0.0 {
            slope -= row.intact / (1.0 - p);
            bend += row.intact / ((1.0 - p) * (1.0 - p));
        }
        let (a, b) = (1.0 - row.weight, row.weight);
        far += a * slope;
        near += b * slope;
        far_far += a * a * bend;
        far_near += a * b * bend;
        near_near += b * b * bend;
    }
    let determinant = far_far * near_near - far_near * far_near;
    let step = Line {
        far: (line.far + (near_near * far - far_near * near) / determinant).clamp(0.0, 1.0),
        near: (line.near + (far_far * near - far_near * far) / determinant).clamp(0.0, 1.0),
    };
    (step.far.is_finite() && step.near.is_finite()).then_some(step)
}

/// The value from `low` to `high` with the highest likelihood. `probability`
/// gives that of damage for a row and a value, and its slope, which is not
/// negative and does not depend on the value. Then the slope of the
/// log-likelihood only falls.
fn steepest(
    rows: &[Weighted],
    low: f64,
    high: f64,
    probability: impl Fn(&Weighted, f64) -> (f64, f64),
) -> f64 {
    let slope = |value: f64| {
        let (mut slope, mut bend) = (0.0, 0.0);
        for row in rows {
            let (p, by) = probability(row, value);
            if by == 0.0 {
                continue;
            }
            if row.damaged > 0.0 {
                slope += by * row.damaged / p;
                bend += by * by * row.damaged / (p * p);
            }
            if row.intact > 0.0 {
                slope -= by * row.intact / (1.0 - p);
                bend += by * by * row.intact / ((1.0 - p) * (1.0 - p));
            }
        }
        (slope, bend)
    };
    if slope(low).0 <= 0.0 {
        return low;
    }
    if slope(high).0 >= 0.0 {
        return high;
    }
    let (mut left, mut right) = (low, high);
    let mut value = f64::midpoint(low, high);
    for _ in 0..200 {
        let (up, bend) = slope(value);
        if up == 0.0 {
            break;
        }
        if up > 0.0 {
            left = value;
        } else {
            right = value;
        }
        let step = value + up / bend;
        let next = if step > left && step < right {
            step
        } else {
            f64::midpoint(left, right)
        };
        if (next - value).abs() <= 1e-14 * value.abs() {
            break;
        }
        value = next;
    }
    value
}

/// The p-values adjusted for their number, after Benjamini and Hochberg: the
/// share of false findings among all that are at least as significant. Those
/// that are missing do not count.
pub fn q_values(p_values: &[Option<f64>]) -> Vec<Option<f64>> {
    let mut order: Vec<(usize, f64)> = p_values
        .iter()
        .enumerate()
        .filter_map(|(index, p)| p.map(|p| (index, p)))
        .collect();
    order.sort_by(|a, b| a.1.total_cmp(&b.1));
    let n = order.len() as f64;
    let mut q_values = vec![None; p_values.len()];
    let mut least = 1.0_f64;
    for (rank, (index, p)) in order.into_iter().enumerate().rev() {
        least = least.min(p * n / (rank + 1) as f64);
        q_values[index] = Some(least);
    }
    q_values
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(counts: &[(u64, u64)]) -> Vec<Row> {
        counts
            .iter()
            .zip(0..)
            .map(|(&(covered, damaged), distance)| Row {
                distance,
                covered,
                damaged,
            })
            .collect()
    }

    /// Counts that are what the curve gives, but for rounding.
    fn curve(n: u64, positions: u32, amplitude: f64, decay: f64, background: f64) -> Vec<Row> {
        let mut weight = 1.0;
        (0..positions)
            .map(|distance| {
                let p = background + amplitude * weight;
                weight *= 1.0 - decay;
                Row {
                    distance,
                    covered: n,
                    damaged: (n as f64 * p).round() as u64,
                }
            })
            .collect()
    }

    fn log_likelihood(rows: &[Row], a: f64, q: f64, c: f64) -> f64 {
        rows.iter()
            .map(|row| {
                let p = c + a * libm::pow(1.0 - q, f64::from(row.distance));
                let (k, n) = (row.damaged as f64, row.covered as f64);
                let part = |n: f64, p: f64| if n == 0.0 { 0.0 } else { n * libm::log(p) };
                part(k, p) + part(n - k, 1.0 - p)
            })
            .sum()
    }

    #[test]
    fn the_curve_is_found_again() {
        for (a, q, c) in [
            (0.3, 0.3, 0.01),
            (0.05, 0.6, 0.002),
            (0.5, 0.08, 0.0),
            (0.02, 0.2, 0.1),
            (0.7, 0.95, 0.3),
        ] {
            let found = fit(&curve(1_000_000_000, 15, a, q, c)).unwrap();
            for (name, interval, value) in [
                ("amplitude", found.amplitude, a),
                ("decay", found.decay, q),
                ("background", found.background, c),
            ] {
                assert!((interval.value - value).abs() < 1e-5, "{name} {found:?}");
                assert!(
                    interval.lower <= interval.value && interval.value <= interval.upper,
                    "{name} {found:?}"
                );
                assert!(interval.upper - interval.lower < 0.001, "{name} {found:?}");
            }
            assert_eq!(found.p_value, 0.0);
        }
    }

    /// No point of a fine grid is higher, for counts of every kind, and the
    /// ends of the intervals are where the grid says.
    #[test]
    fn no_other_curve_is_more_likely() {
        for counts in [
            &[(50, 20), (60, 12), (40, 3), (55, 1), (52, 2), (48, 0)][..],
            &[(5, 1), (3, 0), (7, 0), (4, 1)],
            &[(20, 2), (20, 3), (20, 5), (20, 8)],
            &[(20, 20), (20, 5), (20, 0), (20, 0)],
            &[(20, 9), (20, 8), (20, 7), (20, 6), (20, 5)],
            &[(9, 4), (0, 0), (0, 0), (30, 1), (31, 0)],
            &[(10, 0), (10, 4), (10, 0), (10, 0)],
            // Changed more often than not, everywhere.
            &[(20, 19), (20, 16), (20, 15), (20, 16)],
        ] {
            let rows = rows(counts);
            let found = fit(&rows).unwrap();
            let flat = log_likelihood(&rows, 0.0, 0.5, found.constant);
            let best = flat + found.statistic / 2.0;
            let here = log_likelihood(
                &rows,
                found.amplitude.value,
                found.decay.value,
                found.background.value,
            );
            assert!((best - here).abs() < 1e-9, "{counts:?} {found:?}");
            let n = 100;
            let grid = |i: usize| i as f64 / n as f64;
            // The span of each value with a likelihood that is high enough.
            let mut spans = [(1.0_f64, 0.0_f64); 3];
            for (i, j) in (0..=n).flat_map(|i| (0..=n - i).map(move |j| (i, j))) {
                for k in 1..=n {
                    let at = [grid(i), grid(k), grid(j)];
                    let there = log_likelihood(&rows, at[0], at[1], at[2]);
                    assert!(there <= best + 1e-9, "{counts:?} {at:?} {found:?}");
                    if there >= best - DROP {
                        for (span, value) in spans.iter_mut().zip(at) {
                            *span = (span.0.min(value), span.1.max(value));
                        }
                    }
                }
            }
            for (span, interval) in
                spans
                    .into_iter()
                    .zip([found.amplitude, found.decay, found.background])
            {
                // The grid cannot see further than the interval reaches, and
                // sees nearly as far.
                assert!(interval.lower <= span.0 + 1e-9, "{counts:?} {found:?}");
                assert!(interval.upper >= span.1 - 1e-9, "{counts:?} {found:?}");
                assert!(interval.lower > span.0 - 0.04, "{counts:?} {found:?}");
                assert!(interval.upper < span.1 + 0.04, "{counts:?} {found:?}");
            }
        }
    }

    #[test]
    fn what_does_not_fall_off_is_flat() {
        for counts in [
            &[(20, 2), (20, 2), (20, 2)][..],
            &[(20, 0), (20, 0), (20, 0)],
            &[(20, 20), (20, 20)],
            &[(20, 1), (20, 5), (20, 9)],
            &[(20, 7)],
        ] {
            let found = fit(&rows(counts)).unwrap();
            assert_eq!(found.amplitude.value, 0.0, "{counts:?}");
            assert_eq!(found.amplitude.lower, 0.0, "{counts:?}");
            assert_eq!((found.statistic, found.p_value), (0.0, 1.0), "{counts:?}");
            assert_eq!(found.background.value, found.constant, "{counts:?}");
            assert_eq!((found.decay.lower, found.decay.upper), (0.0, 1.0));
        }
        // Without a base at the end, damage there could be anything. One
        // unchanged base excludes that it is certain.
        let elsewhere = fit(&rows(&[(0, 0), (1, 0), (1, 0)])).unwrap();
        assert_eq!(elsewhere.amplitude.known(), None);
        assert_eq!(elsewhere.decay.known(), None);
        assert_eq!(elsewhere.background.known(), Some(0.0));
        let one = fit(&rows(&[(1, 0), (1, 0)])).unwrap();
        assert_eq!(one.amplitude.known(), Some(0.0));
        assert!((one.amplitude.upper - 0.853_5).abs() < 1e-4, "{one:?}");
        assert_eq!(fit(&[]), None);
        assert_eq!(fit(&rows(&[(0, 0), (0, 0)])), None);
    }

    /// Without decay, no more than 5% of p-values are below 0.05, nor 1% below
    /// 0.01, for few reads and for many.
    #[test]
    fn the_test_is_on_the_safe_side() {
        // The generator of Lehmer, for the test alone.
        let mut state = 0x1234_5678_9abc_def1_u128;
        let mut uniform = || {
            state = state.wrapping_mul(0xda94_2042_e4dd_58b5);
            (state >> 75) as f64 / (1_u64 << 53) as f64
        };
        for (n, p) in [
            (1, 0.1),
            (2, 0.3),
            (3, 0.02),
            (5, 0.1),
            (20, 0.02),
            (100, 0.02),
            (400, 0.3),
        ] {
            let runs = 2_000;
            let mut below = [0; 2];
            for _ in 0..runs {
                let counts: Vec<(u64, u64)> = (0..24)
                    .map(|_| (n, (0..n).filter(|_| uniform() < p).count() as u64))
                    .collect();
                // Both ends of 12 positions.
                let mut rows = rows(&counts);
                for row in &mut rows[12..] {
                    row.distance -= 12;
                }
                let search = Search {
                    constant: counts.iter().map(|c| c.1).sum::<u64>() as f64 / (24 * n) as f64,
                    rows,
                };
                let p_value = libm::exp(-search.highest(Held::Nothing).height);
                below[0] += u32::from(p_value < 0.05);
                below[1] += u32::from(p_value < 0.01);
            }
            let shares = below.map(|count| f64::from(count) / f64::from(runs));
            assert!(shares[0] < 0.05 && shares[1] < 0.01, "{n} {p}: {shares:?}");
            // But not useless either, with more than a handful.
            assert!(n < 20 || shares[0] > 0.005, "{n} {p}: {shares:?}");
        }
    }

    #[test]
    fn q_values_are_those_of_benjamini_and_hochberg() {
        // p.adjust(c(0.01, 0.04, 0.03, 0.005, 0.8), "BH") of R.
        let p = [
            Some(0.01),
            Some(0.04),
            None,
            Some(0.03),
            Some(0.005),
            Some(0.8),
        ];
        let expected = [
            Some(0.025),
            Some(0.05),
            None,
            Some(0.05),
            Some(0.025),
            Some(0.8),
        ];
        for (q, expected) in q_values(&p).into_iter().zip(expected) {
            match (q, expected) {
                (Some(q), Some(expected)) => assert!((q - expected).abs() < 1e-15),
                (q, expected) => assert_eq!(q, expected),
            }
        }
        assert_eq!(q_values(&[Some(0.9), Some(1.0)]), [Some(1.0), Some(1.0)]);
        assert_eq!(q_values(&[None]), [None]);
    }
}
