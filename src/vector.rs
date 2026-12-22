// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! Vector loops from OSQP 1.0.0, with C comparison and reduction order.
//!
//! An absent source means the old output, for C's alias branches.
//! All input lengths are checked before any output is changed.
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! let mut y = [2.0];
//! osqp::vector::add_scaled(&mut y, 1.0, None, 3.0, &[4.0])?;
//! assert_eq!(y, [14.0]);
//! # Ok::<(), osqp::Error>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```
use crate::Error;

pub(crate) fn length(actual: usize, expected: usize) -> Result<(), Error> {
    if actual == expected {
        Ok(())
    } else {
        Err(Error::Shape {
            detail: "kernel slice lengths differ",
        })
    }
}

// glob_opts.h uses comparisons, which keep the second operand on ties or NaN.
pub(crate) fn c_max(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}
fn c_min(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}
pub(crate) fn c_abs(a: f64) -> f64 {
    if a < 0.0 { -a } else { a }
}

/// Copy source bits to output.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let mut y = [0.0]; osqp::vector::copy(&mut y, &[-0.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn copy(out: &mut [f64], a: &[f64]) -> Result<(), Error> {
    from_raw(out, a)
}

/// Copy a raw slice to output.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::from_raw(&mut [0.0], &[1.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn from_raw(out: &mut [f64], a: &[f64]) -> Result<(), Error> {
    length(a.len(), out.len())?;
    out.copy_from_slice(a);
    Ok(())
}

/// Copy a vector to a raw slice.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::to_raw(&mut [0.0], &[1.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn to_raw(out: &mut [f64], a: &[f64]) -> Result<(), Error> {
    from_raw(out, a)
}

/// Copy raw integers to output.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::i_from_raw(&mut [0], &[1])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn i_from_raw(out: &mut [i64], a: &[i64]) -> Result<(), Error> {
    length(a.len(), out.len())?;
    out.copy_from_slice(a);
    Ok(())
}

/// Copy integers to a raw slice.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::i_to_raw(&mut [0], &[1])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn i_to_raw(out: &mut [i64], a: &[i64]) -> Result<(), Error> {
    i_from_raw(out, a)
}

/// Set each entry to a scalar, with no arithmetic.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// osqp::vector::set_scalar(&mut [0.0], -0.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn set_scalar(out: &mut [f64], scalar: f64) {
    out.fill(scalar);
}

/// Set each entry from the sign of its integer test.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::set_scalar_conditional(&mut [0.0], &[-1], -2.0, 0.0, 2.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn set_scalar_conditional(
    out: &mut [f64],
    test: &[i64],
    negative: f64,
    zero: f64,
    positive: f64,
) -> Result<(), Error> {
    length(test.len(), out.len())?;
    for (v, &t) in out.iter_mut().zip(test) {
        *v = match t.cmp(&0) {
            std::cmp::Ordering::Equal => zero,
            std::cmp::Ordering::Greater => positive,
            std::cmp::Ordering::Less => negative,
        };
    }
    Ok(())
}

/// Replace entries strictly below the absolute tolerance with positive zero.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// osqp::vector::round_to_zero(&mut [-0.0], 1e-8);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn round_to_zero(out: &mut [f64], tolerance: f64) {
    for v in out {
        if c_abs(*v) < tolerance {
            *v = 0.0;
        }
    }
}

/// Multiply entries in place, including nonfinite entries.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// osqp::vector::mult_scalar(&mut [2.0], 3.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn mult_scalar(out: &mut [f64], scalar: f64) {
    for v in out {
        *v *= scalar;
    }
}

fn sources(out: &[f64], a: Option<&[f64]>, b: &[f64]) -> Result<(), Error> {
    length(b.len(), out.len())?;
    if let Some(a) = a {
        length(a.len(), out.len())?;
    }
    Ok(())
}

/// Add a and b. None uses the old output for a.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::plus(&mut [2.0], None, &[3.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn plus(out: &mut [f64], a: Option<&[f64]>, b: &[f64]) -> Result<(), Error> {
    sources(out, a, b)?;
    if let Some(source) = a {
        for ((slot, &left), &right) in out.iter_mut().zip(source).zip(b) {
            *slot = left + right;
        }
    } else {
        for (slot, &right) in out.iter_mut().zip(b) {
            *slot += right;
        }
    }
    Ok(())
}

/// Subtract b from a. None uses the old output for a.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::minus(&mut [2.0], None, &[3.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn minus(out: &mut [f64], a: Option<&[f64]>, b: &[f64]) -> Result<(), Error> {
    sources(out, a, b)?;
    if let Some(source) = a {
        for ((slot, &left), &right) in out.iter_mut().zip(source).zip(b) {
            *slot = left - right;
        }
    } else {
        for (slot, &right) in out.iter_mut().zip(b) {
            *slot -= right;
        }
    }
    Ok(())
}

/// Form sca*a + scb*b, with the C alias branch when a is None.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::add_scaled(&mut [2.0], 1.0, None, 3.0, &[4.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[expect(
    clippy::float_cmp,
    reason = "C selects the alias branch with exact scalar equality"
)]
pub fn add_scaled(
    out: &mut [f64],
    sca: f64,
    a: Option<&[f64]>,
    scb: f64,
    b: &[f64],
) -> Result<(), Error> {
    sources(out, a, b)?;
    // The scalar test does not depend on the index.
    if a.is_none() && sca == 1.0 {
        for (slot, &right) in out.iter_mut().zip(b) {
            *slot += scb * right;
        }
    } else if let Some(source) = a {
        for ((slot, &left), &right) in out.iter_mut().zip(source).zip(b) {
            *slot = sca * left + scb * right;
        }
    } else {
        for (slot, &right) in out.iter_mut().zip(b) {
            *slot = sca * *slot + scb * right;
        }
    }
    Ok(())
}

/// Form three scaled terms. None reads the old output for that source.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::add_scaled3(&mut [2.0], 1.0, None, 3.0, &[4.0], 0.5, Some(&[2.0]))?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[expect(
    clippy::float_cmp,
    reason = "C selects the alias branch with exact scalar equality"
)]
pub fn add_scaled3(
    out: &mut [f64],
    sca: f64,
    a: Option<&[f64]>,
    scb: f64,
    b: &[f64],
    scc: f64,
    c: Option<&[f64]>,
) -> Result<(), Error> {
    sources(out, a, b)?;
    if let Some(c) = c {
        length(c.len(), out.len())?;
    }
    // The scalar test does not depend on the index.
    // When a is absent and sca is 1, the kernel groups the last two terms.
    if a.is_none() && sca == 1.0 {
        if let Some(third) = c {
            for ((slot, &right), &extra) in out.iter_mut().zip(b).zip(third) {
                *slot += scb * right + scc * extra;
            }
        } else {
            for (slot, &right) in out.iter_mut().zip(b) {
                let extra = *slot;
                *slot += scb * right + scc * extra;
            }
        }
    } else if let Some(source) = a {
        if let Some(third) = c {
            for (((slot, &left), &right), &extra) in out.iter_mut().zip(source).zip(b).zip(third) {
                *slot = sca * left + scb * right + scc * extra;
            }
        } else {
            for ((slot, &left), &right) in out.iter_mut().zip(source).zip(b) {
                let extra = *slot;
                *slot = sca * left + scb * right + scc * extra;
            }
        }
    } else if let Some(third) = c {
        for ((slot, &right), &extra) in out.iter_mut().zip(b).zip(third) {
            let old = *slot;
            *slot = sca * old + scb * right + scc * extra;
        }
    } else {
        for (slot, &right) in out.iter_mut().zip(b) {
            let old = *slot;
            *slot = sca * old + scb * right + scc * old;
        }
    }
    Ok(())
}

/// Infinity norm; unordered terms do not increase the result.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert_eq!(osqp::vector::norm_inf(&[f64::NAN, -2.0]), 2.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn norm_inf(a: &[f64]) -> f64 {
    let mut norm = 0.0;
    for &v in a {
        let absolute = c_abs(v);
        if absolute > norm {
            norm = absolute;
        }
    }
    norm
}

/// Infinity norm of scale times a, in C order.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::vector::scaled_norm_inf(&[2.0], &[-3.0])?, 6.0);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn scaled_norm_inf(scale: &[f64], a: &[f64]) -> Result<f64, Error> {
    length(scale.len(), a.len())?;
    let mut norm = 0.0;
    for (&factor, &value) in scale.iter().zip(a) {
        let absolute = c_abs(factor * value);
        if absolute > norm {
            norm = absolute;
        }
    }
    Ok(norm)
}

/// Sum C absolute values from left to right.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert_eq!(osqp::vector::norm_1(&[-2.0, 3.0]), 5.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn norm_1(a: &[f64]) -> f64 {
    let mut value = 0.0;
    for &v in a {
        value += c_abs(v);
    }
    value
}

/// Sum entry products from left to right.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::vector::dot_prod(&[2.0], &[3.0])?, 6.0);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn dot_prod(a: &[f64], b: &[f64]) -> Result<f64, Error> {
    length(a.len(), b.len())?;
    let mut value = 0.0;
    for (&left, &right) in a.iter().zip(b) {
        value += left * right;
    }
    Ok(value)
}

/// Dot with the positive (1), negative (-1), or full (other) part of b.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::vector::dot_prod_signed(&[2.0], &[-3.0], 1)?, 0.0);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn dot_prod_signed(a: &[f64], b: &[f64], sign: i64) -> Result<f64, Error> {
    length(a.len(), b.len())?;
    if sign != 1 && sign != -1 {
        return dot_prod(a, b);
    }
    let mut value = 0.0;
    // The sign test does not depend on the index.
    if sign == 1 {
        for (&left, &right) in a.iter().zip(b) {
            value += left * c_max(right, 0.0);
        }
    } else {
        for (&left, &right) in a.iter().zip(b) {
            value += left * c_min(right, 0.0);
        }
    }
    Ok(value)
}

/// Multiply entries. None uses the old output for a.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::ew_prod(&mut [2.0], None, &[3.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_prod(out: &mut [f64], a: Option<&[f64]>, b: &[f64]) -> Result<(), Error> {
    sources(out, a, b)?;
    if let Some(source) = a {
        for ((slot, &left), &right) in out.iter_mut().zip(source).zip(b) {
            *slot = left * right;
        }
    } else {
        for (slot, &right) in out.iter_mut().zip(b) {
            *slot *= right;
        }
    }
    Ok(())
}

/// Return false only for a true lower > upper comparison, as in C.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert!(osqp::vector::all_leq(&[f64::NAN], &[0.0])?);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn all_leq(lower: &[f64], upper: &[f64]) -> Result<bool, Error> {
    length(lower.len(), upper.len())?;
    for (&low, &high) in lower.iter().zip(upper) {
        if low > high {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Apply C min(C max(z, lower), upper); unordered comparisons select the second term.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::ew_bound_vec(&mut [0.0], &[2.0], &[-1.0], &[1.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_bound_vec(out: &mut [f64], z: &[f64], lower: &[f64], upper: &[f64]) -> Result<(), Error> {
    sources(out, Some(z), lower)?;
    length(upper.len(), out.len())?;
    for (((slot, &value), &low), &high) in out.iter_mut().zip(z).zip(lower).zip(upper) {
        *slot = c_min(c_max(value, low), high);
    }
    Ok(())
}

/// Project onto the polar recession cone with strict C bound tests.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::project_polar_reccone(&mut [2.0], &[-f64::INFINITY], &[f64::INFINITY], 1e20)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn project_polar_reccone(
    out: &mut [f64],
    lower: &[f64],
    upper: &[f64],
    infinity: f64,
) -> Result<(), Error> {
    sources(out, Some(lower), upper)?;
    for ((slot, &low), &high) in out.iter_mut().zip(lower).zip(upper) {
        if high > infinity {
            if low < -infinity {
                *slot = 0.0;
            } else {
                *slot = c_min(*slot, 0.0);
            }
        } else if low < -infinity {
            *slot = c_max(*slot, 0.0);
        }
    }
    Ok(())
}

/// Test a recession direction; unordered comparisons do not reject it.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert!(osqp::vector::in_reccone(&[0.0], &[-1.0], &[1.0], 1e20, 1e-8)?);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn in_reccone(
    y: &[f64],
    lower: &[f64],
    upper: &[f64],
    infinity: f64,
    tolerance: f64,
) -> Result<bool, Error> {
    sources(y, Some(lower), upper)?;
    for ((&entry, &low), &high) in y.iter().zip(lower).zip(upper) {
        if (high < infinity && entry > tolerance) || (low > -infinity && entry < -tolerance) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Divide positive one by each source entry, preserving zero signs.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::ew_reciprocal(&mut [0.0], &[-0.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_reciprocal(out: &mut [f64], a: &[f64]) -> Result<(), Error> {
    length(a.len(), out.len())?;
    for (slot, &source) in out.iter_mut().zip(a) {
        *slot = 1.0 / source;
    }
    Ok(())
}

/// Square root in place, where the C source calls libm sqrt.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// osqp::vector::ew_sqrt(&mut [4.0]);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_sqrt(out: &mut [f64]) {
    for v in out {
        *v = v.sqrt();
    }
}

/// C maximum; selects b on a tie or unordered comparison.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::ew_max_vec(&mut [0.0], &[f64::NAN], &[-0.0])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_max_vec(out: &mut [f64], a: &[f64], b: &[f64]) -> Result<(), Error> {
    sources(out, Some(a), b)?;
    for ((slot, &left), &right) in out.iter_mut().zip(a).zip(b) {
        *slot = c_max(left, right);
    }
    Ok(())
}

/// Set loose (-1), equality (1), or inequality (0) flags and report any change.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert!(osqp::vector::ew_bounds_type(&mut [0], &[1.0], &[1.0], 1e-8, 1e20)?);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ew_bounds_type(
    out: &mut [i64],
    lower: &[f64],
    upper: &[f64],
    tolerance: f64,
    infinity: f64,
) -> Result<bool, Error> {
    length(lower.len(), out.len())?;
    length(upper.len(), out.len())?;
    let mut changed = false;
    for ((slot, &low), &high) in out.iter_mut().zip(lower).zip(upper) {
        let old = *slot;
        *slot = if low < -infinity && high > infinity {
            -1
        } else {
            i64::from(high - low < tolerance)
        };
        changed = changed || *slot != old;
    }
    Ok(changed)
}

/// Replace z strictly below the threshold; copy every other entry.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::set_scalar_if_lt(&mut [0.0], &[-1.0], 0.0, 2.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn set_scalar_if_lt(
    out: &mut [f64],
    z: &[f64],
    threshold: f64,
    scalar: f64,
) -> Result<(), Error> {
    length(z.len(), out.len())?;
    for (slot, &value) in out.iter_mut().zip(z) {
        *slot = if value < threshold { scalar } else { value };
    }
    Ok(())
}

/// Replace z strictly above the threshold; copy every other entry.
/// # Errors
/// Returns a shape error when lengths differ.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// osqp::vector::set_scalar_if_gt(&mut [0.0], &[1.0], 0.0, 2.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn set_scalar_if_gt(
    out: &mut [f64],
    z: &[f64],
    threshold: f64,
    scalar: f64,
) -> Result<(), Error> {
    length(z.len(), out.len())?;
    for (slot, &value) in out.iter_mut().zip(z) {
        *slot = if value > threshold { scalar } else { value };
    }
    Ok(())
}
