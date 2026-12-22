// SPDX-License-Identifier: Apache-2.0
use std::ops::ControlFlow;

use crate::{
    Info, Problem, Progress, Settings, SettingsValues, Solution, Status, StopReason,
    linsys::LinSys, vector,
};
use crate::{
    admm::Work,
    scaling::{Data, INFINITY, Scaling, c_max, c_min},
    termination,
};

/// A failed numerical operation.
///
/// ```
/// use osqp::SolverError;
/// let error = SolverError::RhoUpdate { code: 1 };
/// assert!(error.to_string().contains("Rho update"));
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum SolverError {
    /// A vector, matrix, or checked count is invalid.
    #[error(transparent)]
    Data(#[from] crate::Error),
    /// KKT setup, solve, or refactorization failed.
    #[error(transparent)]
    LinearSystem(#[from] crate::linsys::Error),
    /// Rho refactorization returned a local backend error.
    #[error(
        "Rho update returned code {code}; set up a new solver with well-conditioned convex data"
    )]
    RhoUpdate {
        /// Local backend code.
        code: i64,
    },
}

impl SolverError {
    /// Return the global C setup code and text for a setup rejection.
    ///
    /// Local backend update codes are separate from these global codes.
    ///
    /// ```
    /// let error = osqp::SolverError::from(osqp::Error::LowerTriangle);
    /// assert_eq!(error.setup_error(), Some((1, "Problem data validation.")));
    /// ```
    #[must_use]
    pub fn setup_error(&self) -> Option<(i64, &'static str)> {
        match self {
            Self::Data(error) => error.setup_error(),
            Self::LinearSystem(
                crate::linsys::Error::ZeroPivot { .. } | crate::linsys::Error::Nonconvex { .. },
            ) => Some((
                4,
                "KKT matrix factorization.\nThe problem seems to be non-convex.",
            )),
            _ => None,
        }
    }
}

/// An initialized direct solver with optional solution polishing.
///
/// ```
/// use osqp::{CscMatrix, Problem, Settings, Status, Triangle, setup};
/// // Minimize 0.5 x^2 + x subject to x >= 1.
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
/// let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
/// let mut solver = setup(problem, Settings::default())?;
/// assert_eq!(solver.solve()?.status_val, Status::Solved);
/// assert!(solver.get_solution()?.x.is_some());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[non_exhaustive]
pub struct Solver {
    pub(crate) data: Data,
    pub(crate) settings: SettingsValues,
    pub(crate) scaling: Scaling,
    pub(crate) work: Work,
    pub(crate) info: Info,
    pub(crate) linsys: LinSys,
    pub(crate) constraint_types: Vec<i64>,
    solution: Solution,
    last_rel_kkt: f64,
    rel_kkt: f64,
}

/// Set up a validated problem using the builtin direct solver settings.
///
/// All validated settings are accepted. This library never prints.
/// No external calls are applied.
///
/// # Errors
/// Returns a typed data or factorization error. Setup does not prove convexity.
///
/// ```
/// use osqp::{CscMatrix, Problem, Settings, Triangle, setup};
/// // Minimize 0.5 x^2 + x subject to x >= 1.
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
/// let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
/// let solver = setup(problem, Settings::default())?;
/// assert_eq!(solver.info().iter, 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[expect(
    clippy::needless_pass_by_value,
    reason = "The public contract transfers ownership of the validated settings at setup"
)]
pub fn setup(problem: Problem, settings: Settings) -> Result<Solver, SolverError> {
    let mut settings = settings.values().clone();
    let mut data = Data::new(&problem)?;
    // `data` holds its own copy, so free the input before the factorization.
    drop(problem);
    let scaling = Scaling::new(&mut data, settings.scaling)?;
    let work = Work::new(&data, settings.rho, settings.rho_is_vec != 0)?;
    let constraint_types = crate::update::constraint_types(&data)?;
    settings.rho = c_min(
        c_max(settings.rho, crate::admm::RHO_MIN),
        crate::admm::RHO_MAX,
    );
    // osqp_setup: automatic intervals depend on the adaptation method, not timing.
    if settings.adaptive_rho_interval == 0 {
        settings.adaptive_rho_interval = match settings.adaptive_rho {
            1 if settings.check_termination != 0 => settings
                .check_termination
                .checked_mul(4)
                .ok_or(crate::Error::IndexCount)?,
            1 => 100,
            3 => 1,
            _ => 0,
        };
    }
    // Scaling can overflow a finite input.
    crate::csc::check_finite(&data.p_values)?;
    crate::csc::check_finite(&data.a_values)?;
    let linsys = LinSys::from_parts(
        (&data.p, &data.p_values),
        (&data.a, &data.a_values),
        (settings.rho_is_vec != 0).then(|| work.rho()),
        settings.sigma,
        settings.rho,
        false,
    )?;
    let info = Info {
        status_val: Status::Unsolved,
        status: Status::Unsolved.as_str().to_owned(),
        iter: 0,
        obj_val: INFINITY,
        prim_res: INFINITY,
        dual_res: INFINITY,
        rho_estimate: settings.rho,
        status_polish: 0,
        rho_updates: 0,
        warm_start_previous: false,
        warm_start_status: None,
    };
    let solution = if settings.allocate_solution != 0 {
        Solution {
            x: Some(vec![0.0; data.q.len()]),
            y: Some(vec![0.0; data.lower.len()]),
            prim_inf_cert: None,
            dual_inf_cert: None,
        }
    } else {
        Solution::default()
    };
    Ok(Solver {
        data,
        settings,
        scaling,
        work,
        info,
        linsys,
        constraint_types,
        solution,
        last_rel_kkt: INFINITY,
        rel_kkt: INFINITY,
    })
}

impl Solver {
    /// Run ADMM and store the solution in original problem units.
    ///
    /// Infeasibility and iteration limits are statuses in the returned information.
    /// Repeated solves retain valid iterates when warm starting is enabled.
    ///
    /// # Errors
    /// Returns a typed kernel or linear-system error on a failed operation.
    /// [`Solver::get_solution`] then returns the current iterate, as in C. After a
    /// failed polish that is the solution found before polishing.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Settings, Status, Triangle, setup};
    /// // Minimize 0.5 x^2 + x subject to x >= 1.
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = setup(problem, Settings::default())?;
    /// assert_eq!(solver.solve()?.status_val, Status::Solved);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn solve(&mut self) -> Result<Info, SolverError> {
        self.solve_with(|_| ControlFlow::Continue(()))
    }

    /// Run [`Solver::solve`] and call `monitor` after each iteration.
    ///
    /// Return `ControlFlow::Break` to stop. The answer so far is then stored, as at
    /// the iteration limit, and the status is `TimeLimit` or `Interrupted`. If that
    /// answer already meets the strict or the relaxed tolerances, the status says so
    /// instead. Another solve goes on from that point when warm starting is on.
    ///
    /// The monitor is not called after an iteration in which an exit test ends the
    /// solve. A monitor that never stops leaves every result bit the same as in [`Solver::solve`].
    /// The crate reads no clock, so the caller chooses one. This also works in a
    /// browser, where `std::time::Instant` is not available.
    ///
    /// # Errors
    /// The same as [`Solver::solve`].
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Settings, StopReason, Triangle, setup};
    /// use std::{ops::ControlFlow, time::{Duration, Instant}};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = setup(problem, Settings::default())?;
    /// let start = Instant::now();
    /// let info = solver.solve_with(|_| {
    ///     if start.elapsed() > Duration::from_millis(5) {
    ///         ControlFlow::Break(StopReason::TimeLimit)
    ///     } else {
    ///         ControlFlow::Continue(())
    ///     }
    /// })?;
    /// assert!(info.iter >= 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn solve_with(
        &mut self,
        monitor: impl FnMut(&Progress<'_>) -> ControlFlow<StopReason>,
    ) -> Result<Info, SolverError> {
        let outcome = self.run(monitor);
        // osqp_solve skips store_solution on an error, but osqp_get_solution then
        // reads the workspace. Store it here, so a failed solve cannot return the
        // zeros from setup or the solution of an earlier solve.
        if self.settings.allocate_solution != 0 {
            match self.collect_solution() {
                Ok(solution) => self.solution = solution,
                Err(error) => return Err(outcome.err().unwrap_or(error)),
            }
        }
        outcome?;
        Ok(self.info.clone())
    }

    fn run(
        &mut self,
        mut monitor: impl FnMut(&Progress<'_>) -> ControlFlow<StopReason>,
    ) -> Result<(), SolverError> {
        // Not in C: C keeps both fields from the previous solve. A solve that stops at
        // the iteration limit would then repeat the old status, also when it is solved.
        termination::set_status(&mut self.info, Status::Unsolved);
        self.info.status_polish = 0;
        if self.settings.warm_starting == 0 {
            self.work.cold_start();
        }
        let mut checked = false;
        let mut last = self.settings.max_iter;
        let mut limit = Status::MaxIterations;
        for iteration in 1..=self.settings.max_iter {
            self.work
                .step(&self.data, &self.settings, &mut self.linsys, iteration)?;
            checked = self.settings.check_termination != 0
                && iteration
                    .checked_rem(self.settings.check_termination)
                    .ok_or(crate::Error::IndexCount)?
                    == 0;
            let adapt = self.settings.adaptive_rho != 0
                && self.settings.adaptive_rho_interval != 0
                && iteration
                    .checked_rem(self.settings.adaptive_rho_interval)
                    .ok_or(crate::Error::IndexCount)?
                    == 0;
            if checked || adapt || iteration == 1 {
                self.update_info(iteration)?;
            }
            if checked && self.check_termination(false)? {
                break;
            }
            if adapt
                && (self.settings.adaptive_rho != 3
                    || self.rel_kkt <= self.settings.adaptive_rho_fraction * self.last_rel_kkt)
            {
                let estimate = self.work.rho_estimate(&self.data, self.settings.rho);
                self.info.rho_estimate = estimate;
                if estimate > self.settings.rho * self.settings.adaptive_rho_tolerance
                    || estimate < self.settings.rho / self.settings.adaptive_rho_tolerance
                {
                    self.settings.rho = estimate;
                    self.work.adapt_rho(
                        estimate,
                        self.settings.rho_is_vec != 0,
                        &mut self.linsys,
                    )?;
                    self.info.rho_updates = self
                        .info
                        .rho_updates
                        .checked_add(1)
                        .ok_or(crate::Error::IndexCount)?;
                    self.last_rel_kkt = self.rel_kkt;
                }
            }
            let progress = Progress {
                solver: self,
                iteration,
            };
            if let ControlFlow::Break(reason) = monitor(&progress) {
                last = iteration;
                limit = match reason {
                    StopReason::TimeLimit => Status::TimeLimit,
                    StopReason::Interrupted => Status::Interrupted,
                };
                break;
            }
        }
        if !checked {
            self.update_info(last)?;
            self.check_termination(false)?;
        }
        if termination::has_solution(self.info.status_val) {
            self.info.obj_val =
                self.work
                    .objective(&self.data, &self.scaling, self.settings.scaling != 0)?;
        }
        if self.info.status_val == Status::Unsolved && !self.check_termination(true)? {
            termination::set_status(&mut self.info, limit);
        }
        self.info.rho_estimate = self.work.rho_estimate(&self.data, self.settings.rho);
        if self.settings.polishing != 0 && self.info.status_val == Status::Solved {
            crate::polish::polish(self)?;
        }
        Ok(())
    }

    /// Borrow the current information, including the unsolved setup state.
    ///
    /// ```
    /// const STATUS: fn(&osqp::Solver) -> osqp::Status = |s| s.info().status_val;
    /// let _ = STATUS;
    /// ```
    #[must_use]
    pub fn info(&self) -> &Info {
        &self.info
    }

    /// Copy the stored solution or certificates in original problem units.
    ///
    /// With `allocate_solution = 0`, copies directly from the current workspace.
    /// Certificate retrieval then normalizes the certificate and resets iterates.
    ///
    /// # Errors
    /// Returns a typed kernel error if solution unscaling fails.
    ///
    /// ```
    /// const COPY: fn(&mut osqp::Solver) -> Result<osqp::Solution, osqp::SolverError> =
    ///     osqp::Solver::get_solution;
    /// let _ = COPY;
    /// ```
    pub fn get_solution(&mut self) -> Result<Solution, SolverError> {
        if self.settings.allocate_solution == 0 {
            self.collect_solution()
        } else {
            Ok(self.solution.clone())
        }
    }

    pub(crate) fn update_info(&mut self, iteration: i64) -> Result<(), SolverError> {
        self.info.iter = iteration;
        (self.info.prim_res, self.info.dual_res) = self.work.residuals(
            &self.data,
            &self.scaling,
            self.settings.scaling != 0 && self.settings.scaled_termination == 0,
        )?;
        self.info.obj_val =
            self.work
                .objective(&self.data, &self.scaling, self.settings.scaling != 0)?;
        let gap = if self.settings.scaling != 0 {
            self.scaling.cost_inv * self.work.scaled_dual_gap
        } else {
            self.work.scaled_dual_gap
        };
        // auxil.c:update_info uses the signed duality gap in this maximum.
        self.rel_kkt = c_max(c_max(self.info.dual_res, self.info.prim_res), gap);
        Ok(())
    }

    fn check_termination(&mut self, approximate: bool) -> Result<bool, SolverError> {
        termination::check(
            &mut self.work,
            &self.data,
            &self.scaling,
            &self.settings,
            &mut self.info,
            approximate,
        )
    }

    fn collect_solution(&mut self) -> Result<Solution, SolverError> {
        let status = self.info.status_val;
        let mut solution = Solution::default();
        if termination::has_solution(status) {
            let mut primal = self.work.x.clone();
            let mut dual = self.work.y.clone();
            if self.settings.scaling != 0 {
                vector::ew_prod(&mut primal, None, &self.scaling.diagonal)?;
                vector::ew_prod(&mut dual, None, &self.scaling.constraints)?;
                vector::mult_scalar(&mut dual, self.scaling.cost_inv);
            }
            solution.x = Some(primal);
            solution.y = Some(dual);
            self.work.delta_x.fill(crate::termination::NAN_SENTINEL);
            self.work.delta_y.fill(crate::termination::NAN_SENTINEL);
        } else {
            // auxil.c:store_solution resets iterates after a certificate or divergence.
            self.work.cold_start();
            if matches!(
                status,
                Status::PrimalInfeasible | Status::PrimalInfeasibleInaccurate
            ) {
                let norm = vector::norm_inf(&self.work.delta_y);
                let mut certificate = self.work.delta_y.clone();
                vector::mult_scalar(&mut certificate, 1.0 / norm);
                self.work.delta_y.clone_from(&certificate);
                solution.prim_inf_cert = Some(certificate);
                self.work.delta_x.fill(crate::termination::NAN_SENTINEL);
            }
            if matches!(
                status,
                Status::DualInfeasible | Status::DualInfeasibleInaccurate
            ) {
                let norm = vector::norm_inf(&self.work.delta_x);
                let mut certificate = self.work.delta_x.clone();
                vector::mult_scalar(&mut certificate, 1.0 / norm);
                self.work.delta_x.clone_from(&certificate);
                solution.dual_inf_cert = Some(certificate);
                self.work.delta_y.fill(crate::termination::NAN_SENTINEL);
            }
        }
        Ok(solution)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_second_solve_does_not_keep_the_first_status() -> Result<(), SolverError> {
        let problem = crate::Problem::new(
            crate::CscMatrix::from_triplets(
                2,
                2,
                &[(0, 0, 4.0), (1, 1, 2.0)],
                crate::Triangle::Upper,
            )?,
            vec![1.0, 1.0],
            crate::CscMatrix::from_triplets(
                1,
                2,
                &[(0, 0, 1.0), (0, 1, 1.0)],
                crate::Triangle::Full,
            )?,
            vec![1.0],
            vec![1.0],
        )?;
        let settings = crate::SettingsValues {
            polishing: 1,
            warm_starting: 0,
            ..crate::SettingsValues::default()
        };
        let mut solver = setup(problem, Settings::new(settings.clone())?)?;
        let first = solver.solve()?;
        assert_eq!(first.status_val, Status::Solved);
        assert_eq!(first.status_polish, 1);
        // Ten iterations cannot reach 1e-12. C OSQP 1.0.0 reports solved here.
        solver.update_settings(&crate::SettingsValues {
            eps_abs: 1e-12,
            eps_rel: 1e-12,
            max_iter: 10,
            ..settings
        })?;
        let second = solver.solve()?;
        assert_eq!(second.iter, 10);
        assert!(second.prim_res > 1e-6);
        assert_eq!(second.status_val, Status::MaxIterations);
        assert_eq!(second.status_polish, 0);
        Ok(())
    }

    fn slow_problem(settings: crate::SettingsValues) -> Result<Solver, SolverError> {
        let problem = crate::Problem::new(
            crate::CscMatrix::from_triplets(
                2,
                2,
                &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
                crate::Triangle::Upper,
            )?,
            vec![1.0, 1.0],
            crate::CscMatrix::from_triplets(
                3,
                2,
                &[(0, 0, 1.0), (1, 0, 1.0), (0, 1, 1.0), (2, 1, 1.0)],
                crate::Triangle::Full,
            )?,
            vec![1.0, 0.0, 0.0],
            vec![1.0, 0.7, 0.7],
        )?;
        setup(problem, Settings::new(settings)?)
    }

    fn strict() -> crate::SettingsValues {
        crate::SettingsValues {
            eps_abs: 1e-10,
            eps_rel: 1e-10,
            ..crate::SettingsValues::default()
        }
    }

    #[test]
    fn a_stop_gives_the_answer_of_that_iteration() -> Result<(), SolverError> {
        for stop in [1, 2, 24, 25, 26, 49] {
            let mut seen = None;
            let mut stopped = slow_problem(strict())?;
            let info = stopped.solve_with(|progress| {
                if progress.iteration() == stop {
                    seen = progress.x().ok();
                    ControlFlow::Break(StopReason::TimeLimit)
                } else {
                    ControlFlow::Continue(())
                }
            })?;
            // The iteration limit is the reference: it has frozen C cases.
            let mut limited = slow_problem(crate::SettingsValues {
                max_iter: stop,
                ..strict()
            })?;
            let mut expected = limited.solve()?;
            assert_eq!(stopped.get_solution()?, limited.get_solution()?);
            assert_eq!(seen, stopped.get_solution()?.x);
            if expected.status_val == Status::MaxIterations {
                termination::set_status(&mut expected, Status::TimeLimit);
            }
            assert_eq!(info, expected, "stop at {stop}");
            assert_eq!(info.iter, stop);
        }
        Ok(())
    }

    #[test]
    fn a_monitor_that_never_stops_changes_no_bit() -> Result<(), SolverError> {
        let mut plain = slow_problem(strict())?;
        let mut watched = slow_problem(strict())?;
        let mut calls = 0_i64;
        let expected = plain.solve()?;
        let info = watched.solve_with(|progress| {
            assert_eq!(progress.info().status_val, Status::Unsolved);
            calls = progress.iteration();
            ControlFlow::Continue(())
        })?;
        assert_eq!(info, expected);
        assert_eq!(watched.get_solution()?, plain.get_solution()?);
        assert_eq!(expected.status_val, Status::Solved);
        // No call follows the iteration that ends the solve.
        assert_eq!(Some(calls), expected.iter.checked_sub(1));
        Ok(())
    }

    #[test]
    fn an_interrupted_solve_goes_on_from_its_iterate() -> Result<(), SolverError> {
        let mut solver = slow_problem(strict())?;
        let stop = |_: &Progress<'_>| ControlFlow::Break(StopReason::Interrupted);
        assert_eq!(solver.solve_with(stop)?.status_val, Status::Interrupted);
        assert_eq!(solver.solve()?.status_val, Status::Solved);
        Ok(())
    }

    #[test]
    fn solution_storage_preserves_c_workspace_effects() -> Result<(), SolverError> {
        let quiet = crate::SettingsValues {
            verbose: 0,
            ..crate::SettingsValues::default()
        };
        let upper = crate::Triangle::Upper;
        let full = crate::Triangle::Full;
        // (problem, settings): primal infeasible, dual infeasible, nonconvex
        let cases = [
            (
                crate::Problem::new(
                    crate::CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], upper)?,
                    vec![0.0],
                    crate::CscMatrix::from_triplets(2, 1, &[(0, 0, 1.0), (1, 0, 1.0)], full)?,
                    vec![1.0, -1e30],
                    vec![1e30, 0.0],
                )?,
                quiet.clone(),
            ),
            (
                crate::Problem::new(
                    crate::CscMatrix::from_triplets(1, 1, &[], upper)?,
                    vec![-1.0],
                    crate::CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], full)?,
                    vec![0.0],
                    vec![1e30],
                )?,
                quiet.clone(),
            ),
            (
                crate::Problem::new(
                    crate::CscMatrix::from_triplets(1, 1, &[(0, 0, -0.01)], upper)?,
                    vec![1.0],
                    crate::CscMatrix::from_triplets(0, 1, &[], full)?,
                    vec![],
                    vec![],
                )?,
                crate::SettingsValues {
                    max_iter: 10000,
                    scaling: 0,
                    sigma: 1.0,
                    ..quiet
                },
            ),
        ];
        for (problem, base) in cases {
            for allocate in [0, 1] {
                let mut values = base.clone();
                values.allocate_solution = allocate;
                let mut solver = setup(problem.clone(), Settings::new(values)?)?;
                solver.solve()?;
                if allocate == 0 {
                    assert!(solver.work.x.iter().any(|x| x.to_bits() != 0));
                } else {
                    assert!(
                        solver
                            .work
                            .x
                            .iter()
                            .chain(&solver.work.y)
                            .chain(&solver.work.z)
                            .all(|x| x.to_bits() == 0)
                    );
                }
                let solution = solver.get_solution()?;
                assert!(
                    solver
                        .work
                        .x
                        .iter()
                        .chain(&solver.work.y)
                        .chain(&solver.work.z)
                        .all(|x| x.to_bits() == 0)
                );
                if let Some(certificate) = solution.prim_inf_cert {
                    assert_eq!(solver.work.delta_y, certificate);
                    assert_eq!(vector::norm_inf(&certificate).to_bits(), 1.0_f64.to_bits());
                }
                if let Some(certificate) = solution.dual_inf_cert {
                    assert_eq!(solver.work.delta_x, certificate);
                    assert_eq!(vector::norm_inf(&certificate).to_bits(), 1.0_f64.to_bits());
                }
            }
        }
        Ok(())
    }
}
