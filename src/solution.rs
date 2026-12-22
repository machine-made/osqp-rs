// SPDX-License-Identifier: Apache-2.0
/// Solution and certificates in original problem units.
///
/// Empty vectors differ from absent vectors. Certificate presence follows
/// the status rules in `CONTRACT.md`.
///
/// ```
/// const READ_PRIMAL_LEN: fn(&osqp::Solution) -> Option<usize> =
///     |solution| solution.x.as_ref().map(Vec::len);
/// let _ = READ_PRIMAL_LEN;
/// ```
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Solution {
    /// Primal solution, n entries when present.
    pub x: Option<Vec<f64>>,
    /// Constraint multipliers, m entries when present.
    pub y: Option<Vec<f64>>,
    /// Primal infeasibility certificate, m entries when present.
    pub prim_inf_cert: Option<Vec<f64>>,
    /// Dual infeasibility certificate, n entries when present.
    pub dual_inf_cert: Option<Vec<f64>>,
}
