//! The smoothing spline with which mapDamage smooths the nick frequencies:
//! `predict(gam(y ~ s(x)))` of the R package gam, for `x` = 1, 2, ..., n.
//!
//! It is a cubic spline with a knot at every position that trades its
//! distance from the data against its curvature. What it makes of the data is
//! linear in them, so it is a matrix that depends on n alone. The weight of
//! the curvature is meant to give this matrix the trace 5 (4 degrees of
//! freedom and the mean). gam searches for it until a tolerance is reached,
//! which leaves the trace at 4.99974 for 12 positions, and that shows in the
//! fifth decimal of the result. So the search is done here as gam does it, in
//! `splsm2` of `splsm.f`, `sbart.c` and `sgram.f`, where the integral of the
//! squared curvature has 0.333 in place of a third. The result is that of the
//! best weight the search met, which `backf1` of `backfit.f` uses from its
//! second round on; the function `gam.s` by itself returns that of the last
//! weight tried.

/// Order of a cubic B-spline.
const ORDER: usize = 4;

/// The trace that the search aims at.
const TRACE: f64 = 5.0;

/// The smoother for a number of positions.
#[derive(Clone, Debug, PartialEq)]
pub struct Smoother {
    /// The matrix, row by row.
    matrix: Vec<Vec<f64>>,
}

impl Smoother {
    /// The fewest positions: with fewer the trace cannot be 5.
    pub const MIN: usize = 5;

    /// The most positions: from 50 on, gam has fewer knots than positions.
    pub const MAX: usize = 49;

    /// The smoother for this many positions, from [`Smoother::MIN`] to
    /// [`Smoother::MAX`].
    pub fn new(positions: usize) -> Option<Self> {
        (Self::MIN..=Self::MAX).contains(&positions).then(|| Self {
            matrix: Spline::new(positions).search(),
        })
    }

    /// The smoothed values.
    ///
    /// # Panics
    ///
    /// If there are not as many values as the smoother has positions.
    pub fn smooth(&self, values: &[f64]) -> Vec<f64> {
        assert_eq!(values.len(), self.matrix.len(), "one value per position");
        self.matrix
            .iter()
            .map(|row| row.iter().zip(values).map(|(a, b)| a * b).sum())
            .collect()
    }

    /// The matrix, row by row.
    pub fn matrix(&self) -> &[Vec<f64>] {
        &self.matrix
    }
}

/// A square or oblong matrix, row by row.
type Matrix = Vec<Vec<f64>>;

/// The parts of the problem that do not change with the weight.
struct Spline {
    /// The value of each B-spline (column) at each position (row).
    values: Matrix,
    /// The products of the columns of `values`.
    products: Matrix,
    /// The integrals of the products of the second derivatives.
    curvature: Matrix,
    /// What makes the weight independent of the scale.
    ratio: f64,
}

impl Spline {
    fn new(positions: usize) -> Self {
        let last = positions - 1;
        let count = positions + 2;
        // The positions on the scale from 0 to 1, the ends four times.
        let knots: Vec<f64> = (0..count + ORDER)
            .map(|knot| knot.saturating_sub(ORDER - 1).min(last) as f64 / last as f64)
            .collect();

        let values: Matrix = (0..positions)
            .map(|position| {
                // The last position is the right end of the last interval.
                let interval = position.min(last - 1) + ORDER - 1;
                let x = knots[position + ORDER - 1];
                (0..count)
                    .map(|spline| value(&knots, interval, spline, ORDER, x))
                    .collect()
            })
            .collect();

        let mut products = vec![vec![0.0; count]; count];
        for row in &values {
            add_products(&mut products, |i, j| row[i] * row[j]);
        }

        let mut curvature = vec![vec![0.0; count]; count];
        for interval in ORDER - 1..ORDER - 1 + last {
            let (from, to) = (knots[interval], knots[interval + 1]);
            // The second derivative is a line: its start and its rise.
            let start: Vec<f64> = (0..count)
                .map(|spline| second_derivative(&knots, interval, spline, from))
                .collect();
            let rise: Vec<f64> = (0..count)
                .map(|spline| second_derivative(&knots, interval, spline, to) - start[spline])
                .collect();
            add_products(&mut curvature, |i, j| {
                (to - from)
                    * (start[i] * start[j]
                        + (rise[i] * start[j] + rise[j] * start[i]) * 0.5
                        + rise[i] * rise[j] * 0.333)
            });
        }

        let trace = |matrix: &Matrix| -> f64 { (ORDER - 2..count - 3).map(|i| matrix[i][i]).sum() };
        let ratio = trace(&products) / trace(&curvature);
        Self {
            values,
            products,
            curvature,
            ratio,
        }
    }

    /// The matrix of the smoother at a point of the search.
    fn at(&self, spar: f64) -> Matrix {
        let weight = self.ratio * libm::exp2(4.0 * (spar * 6.0 - 2.0));
        let sum: Matrix = self
            .products
            .iter()
            .zip(&self.curvature)
            .map(|(a, b)| a.iter().zip(b).map(|(a, b)| a + weight * b).collect())
            .collect();
        let root = cholesky(sum);
        // With sum = L L', the smoother is V (L L')^-1 V' = W W' for the rows
        // of W that solve L w = v.
        let halves: Matrix = self.values.iter().map(|row| solve(&root, row)).collect();
        halves
            .iter()
            .map(|a| {
                halves
                    .iter()
                    .map(|b| a.iter().zip(b).map(|(a, b)| a * b).sum())
                    .collect()
            })
            .collect()
    }

    /// Brent's search for the minimum of the squared distance of the trace
    /// from [`TRACE`], step by step as in `sbart.c`, where the names of the
    /// variables are from.
    fn search(&self) -> Matrix {
        /// The squared inverse of the golden ratio.
        const GOLD: f64 = 0.381_966_011_250_105_1;
        const TOLERANCE: f64 = 1e-4;
        const EPSILON: f64 = 2e-8;
        const STEPS: usize = 200;

        let distance = |spar: f64| {
            let trace: f64 = self
                .at(spar)
                .iter()
                .enumerate()
                .map(|(i, row)| row[i])
                .sum();
            3.0 + (TRACE - trace) * (TRACE - trace)
        };

        let (mut a, mut b) = (-1.5_f64, 2.0_f64);
        let mut x = a + GOLD * (b - a);
        let (mut v, mut w) = (x, x);
        let mut fx = distance(x);
        let (mut fv, mut fw) = (fx, fx);
        let (mut d, mut e) = (0.0_f64, 0.0_f64);
        for _ in 0..STEPS {
            let middle = (a + b) * 0.5;
            let tol1 = EPSILON * x.abs() + TOLERANCE / 3.0;
            let tol2 = tol1 * 2.0;
            if (x - middle).abs() <= tol2 - (b - a) * 0.5 {
                break;
            }
            let mut parabola = false;
            if e.abs() > tol1 {
                let r = (x - w) * (fx - fv);
                let q = (x - v) * (fx - fw);
                let mut p = (x - v) * q - (x - w) * r;
                let mut q = (q - r) * 2.0;
                if q > 0.0 {
                    p = -p;
                }
                q = q.abs();
                let before = e;
                e = d;
                if p.abs() < (0.5 * q * before).abs()
                    && q != 0.0
                    && p > q * (a - x)
                    && p < q * (b - x)
                {
                    parabola = true;
                    d = p / q;
                    let u = x + d;
                    if u - a < tol2 || b - u < tol2 {
                        d = tol1.copysign(middle - x);
                    }
                }
            }
            if !parabola {
                e = if x >= middle { a - x } else { b - x };
                d = GOLD * e;
            }
            let u = x + if d.abs() >= tol1 { d } else { tol1.copysign(d) };
            let fu = distance(u);
            if fu <= fx {
                if u >= x {
                    a = x;
                } else {
                    b = x;
                }
                (v, fv) = (w, fw);
                (w, fw) = (x, fx);
                (x, fx) = (u, fu);
            } else {
                if u < x {
                    a = u;
                } else {
                    b = u;
                }
                if fu <= fw || w == x {
                    (v, fv) = (w, fw);
                    (w, fw) = (u, fu);
                } else if fu <= fv || v == x || v == w {
                    (v, fv) = (u, fu);
                }
            }
        }
        self.at(x)
    }
}

/// Adds a product for each pair of B-splines to a matrix.
fn add_products(matrix: &mut Matrix, product: impl Fn(usize, usize) -> f64) {
    for (i, row) in matrix.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell += product(i, j);
        }
    }
}

/// The value at `x` of a B-spline, by the recursion of Cox and de Boor, with
/// the polynomial it is between the knots `interval` and `interval + 1`.
fn value(knots: &[f64], interval: usize, spline: usize, order: usize, x: f64) -> f64 {
    if order == 1 {
        return if spline == interval { 1.0 } else { 0.0 };
    }
    let (from, to) = (spline, spline + order);
    let mut sum = 0.0;
    let rising = knots[to - 1] - knots[from];
    if rising > 0.0 {
        sum += (x - knots[from]) / rising * value(knots, interval, spline, order - 1, x);
    }
    let falling = knots[to] - knots[from + 1];
    if falling > 0.0 {
        sum += (knots[to] - x) / falling * value(knots, interval, spline + 1, order - 1, x);
    }
    sum
}

/// The second derivative at `x` of a cubic B-spline between two knots.
fn second_derivative(knots: &[f64], interval: usize, spline: usize, x: f64) -> f64 {
    // The derivative of a B-spline is a difference of two of the order below.
    let difference = |spline: usize, order: usize, below: &dyn Fn(usize) -> f64| {
        let part = |spline: usize| {
            let width = knots[spline + order - 1] - knots[spline];
            if width > 0.0 {
                (order - 1) as f64 / width * below(spline)
            } else {
                0.0
            }
        };
        part(spline) - part(spline + 1)
    };
    difference(spline, ORDER, &|spline| {
        difference(spline, ORDER - 1, &|spline| {
            value(knots, interval, spline, ORDER - 2, x)
        })
    })
}

/// The lower triangle L with L L' the given positive definite matrix.
fn cholesky(mut matrix: Matrix) -> Matrix {
    for i in 0..matrix.len() {
        for j in 0..=i {
            let inner: f64 = (0..j).map(|k| matrix[i][k] * matrix[j][k]).sum();
            let rest = matrix[i][j] - inner;
            matrix[i][j] = if i == j {
                rest.sqrt()
            } else {
                rest / matrix[j][j]
            };
        }
    }
    matrix
}

/// Solves L w = v for a lower triangle L.
fn solve(root: &Matrix, v: &[f64]) -> Vec<f64> {
    let mut w: Vec<f64> = Vec::with_capacity(v.len());
    for (row, value) in root.iter().zip(v) {
        let inner: f64 = row.iter().zip(&w).map(|(a, b)| a * b).sum();
        w.push((value - inner) / row[w.len()]);
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_line_stays_as_it_is() {
        for positions in Smoother::MIN..=Smoother::MAX {
            let smoother = Smoother::new(positions).unwrap();
            let line: Vec<f64> = (0..positions).map(|x| 0.9 - 0.01 * x as f64).collect();
            for (smoothed, value) in smoother.smooth(&line).iter().zip(&line) {
                assert!((smoothed - value).abs() < 1e-9, "{positions} positions");
            }
        }
    }

    #[test]
    fn the_trace_is_near_five() {
        for positions in Smoother::MIN + 1..=Smoother::MAX {
            let smoother = Smoother::new(positions).unwrap();
            let trace: f64 = (0..positions).map(|i| smoother.matrix()[i][i]).sum();
            assert!((trace - TRACE).abs() < 2e-3, "{positions}: {trace}");
        }
    }

    #[test]
    fn the_basis_adds_up_to_one_and_is_known_at_the_second_knot() {
        let spline = Spline::new(8);
        for row in &spline.values {
            assert!((row.iter().sum::<f64>() - 1.0).abs() < 1e-14);
        }
        for (value, expected) in
            spline.values[1][1..4]
                .iter()
                .zip([1.0 / 4.0, 7.0 / 12.0, 1.0 / 6.0])
        {
            assert!((value - expected).abs() < 1e-14);
        }
    }
}
