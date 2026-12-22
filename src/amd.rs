// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! AMD 2.4.6 ordering with the pinned C list and arithmetic order.
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{amd, CscMatrix, Triangle};
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
//! assert_eq!(amd::order(&a, amd::AmdControl::default())?.p, [0]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```

// Signed markers and C loop names let each step be checked against AMD.
#![expect(
    clippy::many_single_char_names,
    reason = "Keep C array and loop names for the numerical port"
)]
#![expect(
    clippy::cast_precision_loss,
    reason = "C converts the same signed counts to double at these points"
)]
#![expect(
    clippy::similar_names,
    reason = "Keep the distinct C names for list links and element sizes"
)]
#![expect(
    clippy::comparison_chain,
    clippy::if_not_else,
    reason = "Keep the C branch order for comparison with the original"
)]
mod aat;
mod defaults;
#[path = "amd/1.rs"]
mod one;
mod order;
mod post_tree;
mod postorder;
mod preprocess;
#[path = "amd/2.rs"]
mod two;
mod valid;

pub use aat::{Aat, aat};
pub use defaults::defaults;
pub use one::{One, one};
pub(crate) use order::order_arrays;
pub use order::{Ordering, order, order_pattern};
pub use post_tree::post_tree;
pub use postorder::{Postorder, postorder};
pub use preprocess::{Preprocessed, preprocess};
pub use two::{Two, two};
pub use valid::{Pattern, Validity, valid};

const EMPTY: i64 = -1;
const INFO: usize = 20;

/// C ordering failures, before an invalid index or size can be used.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert!(matches!(osqp::amd::valid(-1, 0, &[0], &[]),
///     Err(osqp::amd::Error::Invalid { .. })));
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// C `AMD_INVALID` (-2), or a Rust slice or tree invariant.
    #[error("AMD input error: {detail}; supply a valid pattern or forest")]
    Invalid {
        /// The failed invariant.
        detail: &'static str,
    },
    /// C `AMD_OUT_OF_MEMORY` (-1) from a size check, before allocation.
    #[error("AMD workspace size overflow; supply a smaller pattern")]
    Size,
    /// C cannot convert a nonfinite threshold to an integer.
    #[error("AMD dense control is not finite; supply a finite threshold")]
    Control,
}

/// The two matrix controls; defaults match `amd_l_defaults`.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert_eq!(osqp::amd::AmdControl::default().dense, 10.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct AmdControl {
    /// Dense if degree exceeds this value times sqrt(n).
    pub dense: f64,
    /// Absorb elements with zero external degree.
    pub aggressive: bool,
}

impl Default for AmdControl {
    fn default() -> Self {
        Self {
            dense: 10.0,
            aggressive: true,
        }
    }
}

impl AmdControl {
    /// Select finite dense threshold and absorption behavior.
    /// # Errors
    /// Returns `Error::Control` for NaN or infinity.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// let control = osqp::amd::AmdControl::new(2.0, false)?;
    /// assert!(!control.aggressive);
    /// # Ok::<(), osqp::amd::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    pub fn new(dense: f64, aggressive: bool) -> Result<Self, Error> {
        if !dense.is_finite() {
            return Err(Error::Control);
        }
        Ok(Self { dense, aggressive })
    }
}

fn invalid(detail: &'static str) -> Error {
    Error::Invalid { detail }
}

const OUTSIDE: &str = "index is outside the checked array";

// A passing check does not build an error. Building one on every access slows ordering.
#[cold]
pub(super) fn outside() -> Error {
    invalid(OUTSIDE)
}

#[cold]
pub(super) fn no_fit() -> Error {
    Error::Size
}

// Keep each check in the caller. A separate call slows ordering.
#[inline]
pub(super) fn at<T>(items: &[T], index: usize) -> Result<&T, Error> {
    items.get(index).ok_or_else(outside)
}

#[inline]
pub(super) fn at_mut<T>(items: &mut [T], index: usize) -> Result<&mut T, Error> {
    items.get_mut(index).ok_or_else(outside)
}

// A negative index sets the high bit. One compare then rejects it and a long index.
#[inline]
fn position(len: usize, index: i64) -> Result<usize, Error> {
    #[expect(
        clippy::cast_sign_loss,
        reason = "a negative index sets the high bit and fails the length compare"
    )]
    let wide = index as u64;
    let limit = u64::try_from(len).map_err(|_| outside())?;
    if wide >= limit {
        return Err(outside());
    }
    #[expect(
        clippy::cast_possible_truncation,
        reason = "the length compare shows that the index fits in the address size"
    )]
    Ok(wide as usize)
}

#[inline]
pub(super) fn idx(index: i64) -> Result<usize, Error> {
    usize::try_from(index).map_err(|_| outside())
}

#[inline]
pub(super) fn as_i64(index: usize) -> Result<i64, Error> {
    i64::try_from(index).map_err(|_| no_fit())
}

#[inline]
pub(super) fn fit<T, E>(result: Result<T, E>) -> Result<T, Error> {
    result.map_err(|_| no_fit())
}

#[inline]
pub(super) fn read<T: Copy>(items: &[T], index: i64) -> Result<T, Error> {
    let slot = position(items.len(), index)?;
    #[expect(
        clippy::indexing_slicing,
        reason = "position rejects a negative index and an index at or past the slice length"
    )]
    Ok(items[slot])
}

#[inline]
pub(super) fn put<T>(items: &mut [T], index: i64, value: T) -> Result<(), Error> {
    let slot = position(items.len(), index)?;
    #[expect(
        clippy::indexing_slicing,
        reason = "position rejects a negative index and an index at or past the slice length"
    )]
    {
        items[slot] = value;
    }
    Ok(())
}

#[inline]
pub(super) fn add(left: i64, right: i64) -> Result<i64, Error> {
    left.checked_add(right).ok_or_else(no_fit)
}

#[inline]
pub(super) fn sub(left: i64, right: i64) -> Result<i64, Error> {
    left.checked_sub(right).ok_or_else(no_fit)
}

#[inline]
pub(super) fn neg(value: i64) -> Result<i64, Error> {
    value.checked_neg().ok_or_else(no_fit)
}

#[inline]
pub(super) fn inc(value: i64) -> Result<i64, Error> {
    add(value, 1)
}

#[inline]
pub(super) fn dec(value: i64) -> Result<i64, Error> {
    sub(value, 1)
}

#[inline]
pub(super) fn add_at(items: &mut [i64], index: i64, extra: i64) -> Result<(), Error> {
    let slot = position(items.len(), index)?;
    let next = add(*at(items, slot)?, extra)?;
    *at_mut(items, slot)? = next;
    Ok(())
}

#[inline]
pub(super) fn sub_at(items: &mut [i64], index: i64, extra: i64) -> Result<(), Error> {
    let slot = position(items.len(), index)?;
    let next = sub(*at(items, slot)?, extra)?;
    *at_mut(items, slot)? = next;
    Ok(())
}

pub(super) fn add_usize(left: usize, right: usize) -> Result<usize, Error> {
    left.checked_add(right).ok_or_else(no_fit)
}

pub(super) fn sub_usize(left: usize, right: usize) -> Result<usize, Error> {
    left.checked_sub(right).ok_or_else(no_fit)
}

pub(super) fn mul_usize(left: usize, right: usize) -> Result<usize, Error> {
    left.checked_mul(right).ok_or_else(no_fit)
}

pub(super) fn split_n<T>(items: &mut [T], n: usize) -> Result<(&mut [T], &mut [T]), Error> {
    items.split_at_mut_checked(n).ok_or_else(outside)
}

#[inline]
pub(super) fn flip(i: i64) -> Result<i64, Error> {
    sub(neg(i)?, 2)
}

// Only validated nonnegative offsets reach this conversion. Negative C
// markers are tested before indexing, just as in the original routines.
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "Validated nonnegative offsets fit the allocated arrays"
)]
fn u(i: i64) -> usize {
    i as usize
}

fn workspace(n: usize, nz: usize, nzaat: usize) -> Result<usize, Error> {
    let limit = usize::MAX
        .checked_div(size_of::<i64>())
        .ok_or_else(no_fit)?;
    if n >= limit || nz >= limit {
        return Err(Error::Size);
    }
    let slack = nzaat.checked_div(5).ok_or_else(no_fit)?;
    let slen = nzaat
        .checked_add(slack)
        .and_then(|v| n.checked_mul(7).and_then(|extra| v.checked_add(extra)))
        .ok_or_else(no_fit)?;
    if slen >= limit || !matches!(i64::try_from(slen), Ok(v) if v < i64::MAX) {
        return Err(Error::Size);
    }
    Ok(slen)
}

#[cfg(test)]
mod tests {
    #![expect(
        clippy::unwrap_used,
        reason = "The size check returns a known workspace length"
    )]
    #[test]
    fn size_checks_do_not_allocate() {
        let by_8 = usize::MAX.checked_div(8).unwrap();
        let by_7 = usize::MAX.checked_div(7).unwrap();
        assert!(super::workspace(by_8, 0, 0).is_err());
        assert!(super::workspace(1, by_8, 0).is_err());
        assert!(super::workspace(1, 0, usize::MAX).is_err());
        assert!(super::workspace(by_7, 0, 0).is_err());
        assert_eq!(super::workspace(2, 3, 4).unwrap(), 18);
    }
}

#[cfg(kani)]
mod kani_proofs {
    // The length is the wide sum when every bound holds. Overflow returns an error.
    #[kani::proof]
    #[kani::unwind(2)]
    fn prove_workspace_size_fits() {
        let n: usize = kani::any();
        let nz: usize = kani::any();
        let nzaat: usize = kani::any();
        let got = super::workspace(n, nz, nzaat);
        let Some(limit) = usize::MAX.checked_div(size_of::<i64>()) else {
            assert!(got.is_err());
            return;
        };
        let nnz = nzaat as u128;
        let wide = nnz + nnz / 5 + (n as u128) * 7;
        let fits = match usize::try_from(wide) {
            Ok(slen) => {
                n < limit
                    && nz < limit
                    && slen < limit
                    && slen as u128 == wide
                    && matches!(i64::try_from(slen), Ok(v) if v < i64::MAX)
            }
            Err(_) => false,
        };
        match got {
            Ok(slen) => {
                assert!(fits);
                assert_eq!(slen as u128, wide);
            }
            Err(_) => assert!(!fits),
        }
    }

    // A negative index has a high bit. It is inside only a very long slice.
    #[kani::proof]
    #[kani::unwind(2)]
    fn prove_position_accepts_in_slice_indexes() {
        let len: usize = kani::any();
        let index: i64 = kani::any();
        let got = super::position(len, index);
        #[expect(
            clippy::cast_sign_loss,
            reason = "a negative index sets the high bit and the compare uses that pattern"
        )]
        let bits = index as u64;
        let inside = match u64::try_from(len) {
            Ok(limit) => bits < limit,
            Err(_) => false,
        };
        match got {
            Ok(slot) => {
                assert!(inside);
                assert_eq!(slot as u64, bits);
                assert!(slot < len);
            }
            Err(_) => assert!(!inside),
        }
    }
}
