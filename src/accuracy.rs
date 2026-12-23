// SPDX-License-Identifier: Apache-2.0
//! Measure an answer on the original problem, apart from the solver.
use crate::{
    Error, Problem,
    scaling::{INFINITY, MIN_SCALING},
    vector::length,
};

/// The solver reads a bound of this size or more as "no bound".
const NO_BOUND: f64 = INFINITY * MIN_SCALING;

/// How far an answer x, y is from an exact optimum, in the units of the problem.
///
/// [`Problem::measure`] computes it. All four errors are zero at an exact optimum of a
/// convex problem. An error is NaN or infinite when the answer is not usable.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Accuracy {
    /// The cost at x, `0.5 x'Px + q'x`.
    pub objective: f64,
    /// Primal error: the largest distance from an entry of `Ax` to its bounds.
    pub primal: f64,
    /// Dual error: the largest entry of `Px + q + A'y` without its sign.
    pub dual: f64,
    /// Gap between the primal and the dual cost, `x'Px + q'x + u'max(y, 0) + l'min(y, 0)`,
    /// without its sign. Missing bounds do not count here.
    pub gap: f64,
    /// The largest multiplier in y that belongs to a missing bound, without its sign.
    pub stray: f64,
    scales: [f64; 4],
}

impl Accuracy {
    /// True when each error is at most `eps_abs + eps_rel * size`.
    ///
    /// The size is the largest term in the sum that gives the error. These are the rules of
    /// the solver for `solved`, here on the original problem. An error or a size that is
    /// NaN or infinite gives false.
    ///
    /// ```
    /// # let problem = osqp::Problem::from_entries(
    /// #     &[(0, 0, 1.0)], vec![1.0], &[(0, 0, 1.0)], vec![1.0], vec![f64::INFINITY])?;
    /// assert!(problem.measure(&[1.0], &[-2.0])?.within(1e-9, 0.0));
    /// assert!(!problem.measure(&[1.1], &[-2.0])?.within(1e-3, 1e-3));
    /// assert!(!problem.measure(&[f64::NAN], &[-2.0])?.within(1e-3, 1e-3));
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn within(&self, eps_abs: f64, eps_rel: f64) -> bool {
        [self.primal, self.dual, self.gap, self.stray]
            .iter()
            .zip(self.scales)
            .all(|(error, size)| {
                error.is_finite() && size.is_finite() && *error <= eps_abs + eps_rel * size
            })
    }
}

/// The larger size of the two. Unlike `f64::max`, it keeps a NaN.
fn largest(found: f64, value: f64) -> f64 {
    let value = value.abs();
    if value.is_nan() || value > found {
        value
    } else {
        found
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Add `value * from[col]` to `to[row]`.
fn add_term(to: &mut [f64], row: usize, value: f64, from: &[f64], col: usize) {
    if let (Some(to), Some(from)) = (to.get_mut(row), from.get(col)) {
        *to += value * from;
    }
}

impl Problem {
    /// Measure how good an answer x, y is.
    ///
    /// The answer can come from any solver. This call shares no code with the solve and
    /// reads no status, so it also finds a wrong status. It uses plain sums in double
    /// precision: an error near the rounding of the largest term is not reliable.
    ///
    /// It does not check that the problem is convex, and it does not read infeasibility
    /// certificates. After an update of a solver, measure on a problem with the new data.
    ///
    /// # Errors
    /// Returns a shape error when x or y has a wrong length.
    ///
    /// ```
    /// use osqp::{Problem, Settings, setup};
    /// // Minimize 0.5 x^2 + x subject to x >= 1.
    /// let problem = Problem::from_entries(
    ///     &[(0, 0, 1.0)], vec![1.0], &[(0, 0, 1.0)], vec![1.0], vec![f64::INFINITY])?;
    /// let mut solver = setup(problem.clone(), Settings::default())?;
    /// solver.solve()?;
    /// let answer = solver.get_solution()?;
    /// let accuracy = problem.measure(
    ///     &answer.x.unwrap_or_default(), &answer.y.unwrap_or_default())?;
    /// assert!(accuracy.within(1e-3, 1e-3));
    /// assert!((accuracy.objective - 1.5).abs() < 1e-2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn measure(&self, x: &[f64], y: &[f64]) -> Result<Accuracy, Error> {
        length(x.len(), self.n())?;
        length(y.len(), self.m())?;
        let (mut px, mut aty) = (vec![0.0; x.len()], vec![0.0; x.len()]);
        let mut ax = vec![0.0; y.len()];
        for (row, col, value) in self.p().to_triplets() {
            add_term(&mut px, row, value, x, col);
            // P holds its upper triangle only.
            if row != col {
                add_term(&mut px, col, value, x, row);
            }
        }
        for (row, col, value) in self.a().to_triplets() {
            add_term(&mut ax, row, value, x, col);
            add_term(&mut aty, col, value, y, row);
        }

        let (mut primal, mut primal_size) = (0.0, 0.0);
        let (mut support, mut stray) = (0.0, 0.0);
        for (((&ax, &y), &lower), &upper) in ax.iter().zip(y).zip(self.l()).zip(self.u()) {
            let nearest = if ax < lower {
                lower
            } else if ax > upper {
                upper
            } else {
                ax
            };
            primal = largest(primal, ax - nearest);
            primal_size = largest(largest(primal_size, ax), nearest);
            let bound = if y > 0.0 { upper } else { lower };
            if y != 0.0 && bound.abs() >= NO_BOUND {
                stray = largest(stray, y);
            } else {
                support += bound * y;
            }
        }
        let (mut dual, mut dual_size) = (0.0, 0.0);
        for ((&px, &q), &aty) in px.iter().zip(self.q()).zip(&aty) {
            dual = largest(dual, px + q + aty);
            dual_size = largest(largest(largest(dual_size, px), q), aty);
        }
        let (quadratic, linear) = (dot(x, &px), dot(self.q(), x));
        Ok(Accuracy {
            objective: 0.5 * quadratic + linear,
            primal,
            dual,
            gap: (quadratic + linear + support).abs(),
            stray,
            scales: [
                primal_size,
                dual_size,
                largest(largest(largest(0.0, quadratic), linear), support),
                y.iter().copied().fold(0.0, largest),
            ],
        })
    }
}
