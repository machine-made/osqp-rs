// SPDX-License-Identifier: Apache-2.0
use crate::{Error, Info, Solver, vector};

/// Why a monitor stopped a solve. See [`Solver::solve_with`].
///
/// ```
/// assert_ne!(osqp::StopReason::TimeLimit, osqp::StopReason::Interrupted);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum StopReason {
    /// The time for this solve is used up. The status is [`Status::TimeLimit`](crate::Status).
    TimeLimit,
    /// The caller wants no answer now. The status is [`Status::Interrupted`](crate::Status).
    Interrupted,
}

/// The state of a running solve after one iteration. See [`Solver::solve_with`].
///
/// ```
/// use osqp::{CscMatrix, Problem, Settings, Triangle, setup};
/// use std::ops::ControlFlow;
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
/// let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
/// let mut path = Vec::new();
/// setup(problem, Settings::default())?.solve_with(|progress| {
///     path.push((progress.iteration(), progress.x()));
///     ControlFlow::Continue(())
/// })?;
/// assert_eq!(path.first().map(|step| step.0), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy)]
pub struct Progress<'a> {
    pub(crate) solver: &'a Solver,
    pub(crate) iteration: i64,
}

impl Progress<'_> {
    /// Iterations done in this solve, from 1.
    ///
    /// ```
    /// const ITERATION: fn(&osqp::Progress<'_>) -> i64 = |progress| progress.iteration();
    /// let _ = ITERATION;
    /// ```
    #[must_use]
    pub fn iteration(&self) -> i64 {
        self.iteration
    }

    /// Residuals and objective at the last termination check.
    ///
    /// `info().iter` names the iteration they belong to. It is smaller than
    /// [`Progress::iteration`] between two checks.
    ///
    /// ```
    /// const RESIDUAL: fn(&osqp::Progress<'_>) -> f64 = |progress| progress.info().prim_res;
    /// let _ = RESIDUAL;
    /// ```
    #[must_use]
    pub fn info(&self) -> &Info {
        self.solver.info()
    }

    /// Copy the current x in the units of the problem.
    ///
    /// # Errors
    /// Returns a shape error if the scaling and the iterate differ in length.
    ///
    /// ```
    /// const X: fn(&osqp::Progress<'_>) -> Result<Vec<f64>, osqp::Error> = |p| p.x();
    /// let _ = X;
    /// ```
    pub fn x(&self) -> Result<Vec<f64>, Error> {
        let mut primal = self.solver.work.x.clone();
        if self.solver.settings.scaling != 0 {
            vector::ew_prod(&mut primal, None, &self.solver.scaling.diagonal)?;
        }
        Ok(primal)
    }
}
