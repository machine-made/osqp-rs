// SPDX-License-Identifier: Apache-2.0
use crate::Status;

/// Solve information in the frozen output schema. Timing is excluded.
///
/// ```
/// const READ_OBJECTIVE: fn(&osqp::Info) -> f64 = |info| info.obj_val;
/// let _ = READ_OBJECTIVE;
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Info {
    /// Numeric solver status, represented by a typed variant.
    pub status_val: Status,
    /// Original status text.
    pub status: String,
    /// Number of iterations.
    pub iter: i64,
    /// Primal objective in cost units.
    pub obj_val: f64,
    /// Primal residual norm in constraint units.
    pub prim_res: f64,
    /// Dual residual norm in dual equation units.
    pub dual_res: f64,
    /// Estimated penalty parameter.
    pub rho_estimate: f64,
    /// Polish outcome: -2, -1, 0, 1, or 2.
    pub status_polish: i64,
    /// Number of penalty updates.
    pub rho_updates: i64,
    /// Driver flag for a solve from a previous solution.
    pub warm_start_previous: bool,
    /// Status of that previous solve; None means no previous solve.
    pub warm_start_status: Option<Status>,
}
