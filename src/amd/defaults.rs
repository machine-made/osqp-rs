// SPDX-License-Identifier: Apache-2.0
/// The five C controls, including reserved zeros.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert_eq!(osqp::amd::defaults(), [10.0, 1.0, 0.0, 0.0, 0.0]);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn defaults() -> [f64; 5] {
    [10.0, 1.0, 0.0, 0.0, 0.0]
}
