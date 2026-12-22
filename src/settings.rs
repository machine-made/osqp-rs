// SPDX-License-Identifier: Apache-2.0
use crate::Error;

/// Raw OSQP fields. Invalid values are retained when reading error cases.
///
/// ```
/// use osqp::{Settings, SettingsValues};
/// let mut values = SettingsValues::default();
/// values.max_iter = 10;
/// let settings = Settings::new(values)?;
/// assert_eq!(settings.values().max_iter, 10);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SettingsValues {
    /// Device identifier; not checked by the builtin source.
    pub device: i64,
    /// Linear solver code; builtin setup accepts 1.
    pub linsys_solver: i64,
    /// Allocate solution storage, 0 or 1.
    pub allocate_solution: i64,
    /// Progress output flag, 0 or 1.
    pub verbose: i64,
    /// Profiler annotation level, 0 through 2.
    pub profiler_level: i64,
    /// Warm start flag, 0 or 1.
    pub warm_starting: i64,
    /// Number of scaling passes; zero disables them.
    pub scaling: i64,
    /// Polish flag, 0 or 1.
    pub polishing: i64,
    /// Positive penalty parameter.
    pub rho: f64,
    /// Vector penalty flag, 0 or 1.
    pub rho_is_vec: i64,
    /// Positive regularization parameter.
    pub sigma: f64,
    /// Relaxation parameter strictly between 0 and 2.
    pub alpha: f64,
    /// Positive CG iteration limit.
    pub cg_max_iter: i64,
    /// Positive CG tolerance reduction interval.
    pub cg_tol_reduction: i64,
    /// CG residual fraction strictly between 0 and 1.
    pub cg_tol_fraction: f64,
    /// CG preconditioner code; not checked by upstream validation.
    pub cg_precond: i64,
    /// Rho adaptation method: 0, 1, or 3 in this build.
    pub adaptive_rho: i64,
    /// Nonnegative adaptation interval.
    pub adaptive_rho_interval: i64,
    /// Positive adaptation fraction.
    pub adaptive_rho_fraction: f64,
    /// Minimum rho change ratio, at least 1.
    pub adaptive_rho_tolerance: f64,
    /// Positive iteration limit.
    pub max_iter: i64,
    /// Nonnegative absolute convergence tolerance.
    pub eps_abs: f64,
    /// Nonnegative relative convergence tolerance.
    pub eps_rel: f64,
    /// Positive primal infeasibility tolerance.
    pub eps_prim_inf: f64,
    /// Positive dual infeasibility tolerance.
    pub eps_dual_inf: f64,
    /// Scaled termination flag, 0 or 1.
    pub scaled_termination: i64,
    /// Nonnegative termination check interval.
    pub check_termination: i64,
    /// Duality gap check flag, 0 or 1.
    pub check_dualgap: i64,
    /// Positive time limit in seconds; unused with timing off.
    pub time_limit: f64,
    /// Positive polish regularization.
    pub delta: f64,
    /// Nonnegative polish refinement count.
    pub polish_refine_iter: i64,
}

impl Default for SettingsValues {
    fn default() -> Self {
        // osqp_api.c:osqp_set_default_settings, builtin double precision.
        Self {
            device: 0,
            linsys_solver: 1,
            allocate_solution: 1,
            verbose: 1,
            profiler_level: 0,
            warm_starting: 1,
            scaling: 10,
            polishing: 0,
            rho: 0.1,
            rho_is_vec: 1,
            sigma: 1e-6,
            alpha: 1.6,
            cg_max_iter: 20,
            cg_tol_reduction: 10,
            cg_tol_fraction: 0.15,
            cg_precond: 1,
            adaptive_rho: 1,
            adaptive_rho_interval: 50,
            adaptive_rho_fraction: 0.4,
            adaptive_rho_tolerance: 5.0,
            max_iter: 4000,
            eps_abs: 1e-3,
            eps_rel: 1e-3,
            eps_prim_inf: 1e-4,
            eps_dual_inf: 1e-4,
            scaled_termination: 0,
            check_termination: 25,
            check_dualgap: 1,
            time_limit: 1e10,
            delta: 1e-6,
            polish_refine_iter: 3,
        }
    }
}

/// Immutable settings that pass setup validation.
///
/// ```
/// use osqp::{Settings, SettingsValues};
/// let settings = Settings::new(SettingsValues::default())?;
/// assert_eq!(settings.values().max_iter, 4000);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Settings(SettingsValues);

impl Settings {
    /// Validate a complete settings value using the builtin setup rules.
    ///
    /// # Errors
    /// Returns `Error::Setting` for the first failed source rule.
    ///
    /// ```
    /// use osqp::{Settings, SettingsValues};
    /// let settings = Settings::new(SettingsValues::default())?;
    /// assert_eq!(settings.values().verbose, 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[expect(
        clippy::too_many_lines,
        reason = "Keep source validation order visible in one function"
    )]
    pub fn new(v: SettingsValues) -> Result<Self, Error> {
        macro_rules! check {
            ($field:ident, $bad:expr, $reason:literal) => {
                if $bad {
                    return Err(Error::Setting {
                        field: stringify!($field),
                        reason: $reason,
                    });
                }
            };
        }
        for (field, value) in [
            ("rho", v.rho),
            ("sigma", v.sigma),
            ("alpha", v.alpha),
            ("cg_tol_fraction", v.cg_tol_fraction),
            ("adaptive_rho_fraction", v.adaptive_rho_fraction),
            ("adaptive_rho_tolerance", v.adaptive_rho_tolerance),
            ("eps_abs", v.eps_abs),
            ("eps_rel", v.eps_rel),
            ("eps_prim_inf", v.eps_prim_inf),
            ("eps_dual_inf", v.eps_dual_inf),
            ("time_limit", v.time_limit),
            ("delta", v.delta),
        ] {
            if !value.is_finite() {
                return Err(Error::Setting {
                    field,
                    reason: "setting must be finite",
                });
            }
        }
        check!(
            linsys_solver,
            v.linsys_solver != 1,
            "linsys_solver not recognized"
        );
        check!(
            allocate_solution,
            !(0..=1).contains(&v.allocate_solution),
            "allocate_solution must be either 0 or 1"
        );
        check!(
            verbose,
            !(0..=1).contains(&v.verbose),
            "verbose must be either 0 or 1"
        );
        check!(
            profiler_level,
            !(0..=2).contains(&v.profiler_level),
            "profiler_level must be either 0, 1 or 2"
        );
        check!(
            warm_starting,
            !(0..=1).contains(&v.warm_starting),
            "warm_start must be either 0 or 1"
        );
        check!(scaling, v.scaling < 0, "scaling must be nonnegative");
        check!(
            polishing,
            !(0..=1).contains(&v.polishing),
            "polishing must be either 0 or 1"
        );
        check!(rho, v.rho <= 0.0, "rho must be positive");
        check!(
            rho_is_vec,
            !(0..=1).contains(&v.rho_is_vec),
            "rho_is_vec must be either 0 or 1"
        );
        check!(sigma, v.sigma <= 0.0, "sigma must be positive");
        check!(
            alpha,
            v.alpha <= 0.0 || v.alpha >= 2.0,
            "alpha must be strictly between 0 and 2"
        );
        check!(
            cg_max_iter,
            v.cg_max_iter <= 0,
            "cg_max_iter must be positive"
        );
        check!(
            cg_tol_reduction,
            v.cg_tol_reduction <= 0,
            "cg_tol_reduction must be positive"
        );
        check!(
            cg_tol_fraction,
            v.cg_tol_fraction <= 0.0 || v.cg_tol_fraction >= 1.0,
            "cg_tol_fraction must be strictly between 0 and 1"
        );
        check!(
            adaptive_rho,
            !(0..4).contains(&v.adaptive_rho),
            "adaptive_rho not a valid choice"
        );
        check!(
            adaptive_rho,
            v.adaptive_rho == 2,
            "adaptive_rho time-based adaptation requires profiling to be enabled"
        );
        check!(
            adaptive_rho_interval,
            v.adaptive_rho_interval < 0,
            "adaptive_rho_interval must be nonnegative"
        );
        check!(
            adaptive_rho_fraction,
            v.adaptive_rho_fraction <= 0.0,
            "adaptive_rho_fraction must be positive"
        );
        check!(
            adaptive_rho_tolerance,
            v.adaptive_rho_tolerance < 1.0,
            "adaptive_rho_tolerance must be >= 1"
        );
        check!(max_iter, v.max_iter <= 0, "max_iter must be positive");
        check!(eps_abs, v.eps_abs < 0.0, "eps_abs must be nonnegative");
        check!(eps_rel, v.eps_rel < 0.0, "eps_rel must be nonnegative");
        check!(
            eps_rel,
            v.eps_abs == 0.0 && v.eps_rel == 0.0,
            "at least one of eps_abs and eps_rel must be positive"
        );
        check!(
            eps_prim_inf,
            v.eps_prim_inf <= 0.0,
            "eps_prim_inf must be positive"
        );
        check!(
            eps_dual_inf,
            v.eps_dual_inf <= 0.0,
            "eps_dual_inf must be positive"
        );
        check!(
            scaled_termination,
            !(0..=1).contains(&v.scaled_termination),
            "scaled_termination must be either 0 or 1"
        );
        check!(
            check_termination,
            v.check_termination < 0,
            "check_termination must be nonnegative"
        );
        check!(
            check_dualgap,
            !(0..=1).contains(&v.check_dualgap),
            "check_dualgap must be either 0 or 1"
        );
        check!(
            time_limit,
            v.time_limit <= 0.0,
            "time_limit must be positive\n"
        );
        check!(delta, v.delta <= 0.0, "delta must be positive");
        check!(
            polish_refine_iter,
            v.polish_refine_iter < 0,
            "polish_refine_iter must be nonnegative"
        );
        Ok(Self(v))
    }
    /// Access the validated fields without permitting changes.
    ///
    /// ```
    /// use osqp::{Settings, SettingsValues};
    /// let settings = Settings::new(SettingsValues::default())?;
    /// assert_eq!(settings.values().max_iter, 4000);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn values(&self) -> &SettingsValues {
        &self.0
    }
}

impl SettingsValues {
    pub(crate) fn set(&mut self, name: &str, value: f64) -> Result<(), Error> {
        macro_rules! fields {
            (float: $($f:ident),*; int: $($i:ident),*) => {
                match name {
                    $(stringify!($f) => self.$f = value,)*
                    $(stringify!($i) => {
                        if !(-1_000_000.0..=1_000_000.0).contains(&value) || value.fract() != 0.0 {
                            return Err(Error::Format { detail: format!("invalid integer setting {name}") });
                        }
                        #[expect(clippy::cast_possible_truncation, reason = "The driver range and integer check precede this cast")]
                        { self.$i = value as i64; }
                    },)*
                    _ => return Err(Error::Format { detail: format!("unknown setting {name}") }),
                }
            };
        }
        fields!(float: rho, sigma, alpha, eps_abs, eps_rel, eps_prim_inf, eps_dual_inf,
            delta, adaptive_rho_tolerance, adaptive_rho_fraction, cg_tol_fraction, time_limit;
            int: adaptive_rho, adaptive_rho_interval, scaling, polishing, polish_refine_iter,
            max_iter, check_termination, warm_starting, scaled_termination, check_dualgap,
            rho_is_vec, allocate_solution, verbose, profiler_level, device, cg_max_iter,
            cg_tol_reduction, cg_precond, linsys_solver);
        Ok(())
    }
}
