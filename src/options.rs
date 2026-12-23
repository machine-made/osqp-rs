// SPDX-License-Identifier: Apache-2.0
//! Settings with Rust types, for a caller that needs no C codes.
use crate::{Error, Settings, SettingsValues};
use std::num::NonZeroU32;

/// How the solver changes the penalty rho during a solve.
///
/// `None` as the interval lets setup choose it.
///
/// ```
/// use osqp::{AdaptiveRho, SolverOptions};
/// use std::num::NonZeroU32;
/// let mut options = SolverOptions::default();
/// options.adaptive_rho = AdaptiveRho::Iterations { interval: NonZeroU32::new(20) };
/// assert_eq!(options.settings()?.values().adaptive_rho_interval, 20);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum AdaptiveRho {
    /// Keep rho.
    Off,
    /// Test rho after each `interval` iterations. The automatic interval is four
    /// termination intervals, or 100 iterations without termination checks.
    Iterations {
        /// Iterations between two tests.
        interval: Option<NonZeroU32>,
    },
    /// Test rho after each `interval` iterations, and only when the KKT error is at most
    /// `fraction` times its value at the last change. The automatic interval is 1.
    KktError {
        /// Iterations between two tests.
        interval: Option<NonZeroU32>,
        /// Positive fraction of the last KKT error.
        fraction: f64,
    },
}

/// The settings that change a solve, with Rust types.
///
/// The defaults are those of [`SettingsValues`]. The C settings without an effect in this
/// port are not here: device, linear solver, printing, profiler, conjugate gradient and time
/// limit. For a time limit, pass a monitor to [`Solver::solve_with`](crate::Solver::solve_with).
///
/// ```
/// use osqp::{Problem, SolverOptions, setup};
/// // Minimize 0.5 x^2 + x subject to x >= 1. The answer is x = 1.
/// let problem = Problem::from_entries(
///     &[(0, 0, 1.0)], vec![1.0], &[(0, 0, 1.0)], vec![1.0], vec![f64::INFINITY])?;
/// let mut options = SolverOptions::default();
/// options.polishing = true;
/// options.max_iter = 200;
/// let mut solver = setup(problem, options.settings()?)?;
/// solver.solve()?;
/// let x = solver.get_solution()?.x.unwrap_or_default();
/// assert!((x[0] - 1.0).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
#[expect(
    clippy::struct_excessive_bools,
    reason = "Each one is an independent switch with the name of its C setting"
)]
pub struct SolverOptions {
    /// Number of scaling passes; zero disables them.
    pub scaling: u32,
    /// Penalty at the start, positive.
    pub rho: f64,
    /// Use a separate penalty for each constraint type.
    pub rho_is_vec: bool,
    /// Rule that changes rho during a solve.
    pub adaptive_rho: AdaptiveRho,
    /// Rho changes only by more than this factor, at least 1.
    pub adaptive_rho_tolerance: f64,
    /// Regularization, positive.
    pub sigma: f64,
    /// Relaxation, strictly between 0 and 2.
    pub alpha: f64,
    /// Iteration limit, positive.
    pub max_iter: u32,
    /// Absolute tolerance, nonnegative.
    pub eps_abs: f64,
    /// Relative tolerance, nonnegative. One of the two must be positive.
    pub eps_rel: f64,
    /// Primal infeasibility tolerance, positive.
    pub eps_prim_inf: f64,
    /// Dual infeasibility tolerance, positive.
    pub eps_dual_inf: f64,
    /// Iterations between two termination checks. With `None`, only the last iteration checks.
    pub check_termination: Option<NonZeroU32>,
    /// Require a small duality gap too.
    pub check_dualgap: bool,
    /// Test the scaled residuals, not those in the units of the problem.
    pub scaled_termination: bool,
    /// Start each solve from the last iterate.
    pub warm_starting: bool,
    /// Polish a solved answer.
    pub polishing: bool,
    /// Polish regularization, positive.
    pub delta: f64,
    /// Number of polish refinement steps.
    pub polish_refine_iter: u32,
    /// Allocate the solution at setup, not when it is read.
    pub allocate_solution: bool,
}

impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            scaling: 10,
            rho: 0.1,
            rho_is_vec: true,
            adaptive_rho: AdaptiveRho::Iterations {
                interval: NonZeroU32::new(50),
            },
            adaptive_rho_tolerance: 5.0,
            sigma: 1e-6,
            alpha: 1.6,
            max_iter: 4000,
            eps_abs: 1e-3,
            eps_rel: 1e-3,
            eps_prim_inf: 1e-4,
            eps_dual_inf: 1e-4,
            check_termination: NonZeroU32::new(25),
            check_dualgap: true,
            scaled_termination: false,
            warm_starting: true,
            polishing: false,
            delta: 1e-6,
            polish_refine_iter: 3,
            allocate_solution: true,
        }
    }
}

impl SolverOptions {
    /// Check the ranges and return the settings for [`setup`](crate::setup).
    ///
    /// # Errors
    /// Returns `Error::Setting` for the first value outside its range.
    ///
    /// ```
    /// let mut options = osqp::SolverOptions::default();
    /// options.alpha = 2.0;
    /// assert!(options.settings().is_err());
    /// ```
    pub fn settings(&self) -> Result<Settings, Error> {
        Settings::new(self.into())
    }
}

/// The C form of the options, also for [`Solver::update_settings`](crate::Solver::update_settings).
///
/// Settings that are not in the options get their default values.
impl From<&SolverOptions> for SettingsValues {
    fn from(options: &SolverOptions) -> Self {
        let count = |interval: Option<NonZeroU32>| interval.map_or(0, |n| i64::from(n.get()));
        let defaults = Self::default();
        let (adaptive_rho, adaptive_rho_interval, adaptive_rho_fraction) =
            match options.adaptive_rho {
                AdaptiveRho::Off => (0, 0, defaults.adaptive_rho_fraction),
                AdaptiveRho::Iterations { interval } => {
                    (1, count(interval), defaults.adaptive_rho_fraction)
                }
                AdaptiveRho::KktError { interval, fraction } => (3, count(interval), fraction),
            };
        Self {
            scaling: i64::from(options.scaling),
            rho: options.rho,
            rho_is_vec: i64::from(options.rho_is_vec),
            adaptive_rho,
            adaptive_rho_interval,
            adaptive_rho_fraction,
            adaptive_rho_tolerance: options.adaptive_rho_tolerance,
            sigma: options.sigma,
            alpha: options.alpha,
            max_iter: i64::from(options.max_iter),
            eps_abs: options.eps_abs,
            eps_rel: options.eps_rel,
            eps_prim_inf: options.eps_prim_inf,
            eps_dual_inf: options.eps_dual_inf,
            check_termination: count(options.check_termination),
            check_dualgap: i64::from(options.check_dualgap),
            scaled_termination: i64::from(options.scaled_termination),
            warm_starting: i64::from(options.warm_starting),
            polishing: i64::from(options.polishing),
            delta: options.delta,
            polish_refine_iter: i64::from(options.polish_refine_iter),
            allocate_solution: i64::from(options.allocate_solution),
            ..defaults
        }
    }
}
