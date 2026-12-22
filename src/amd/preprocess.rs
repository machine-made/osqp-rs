// SPDX-License-Identifier: Apache-2.0
use super::{EMPTY, Error, Pattern, add, add_at, add_usize, at, at_mut, put, read};

/// Sorted transpose and the exact C work arrays, including spare row slots.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(1, vec![0, 2], vec![0, 0])?;
/// assert_eq!(osqp::amd::preprocess(&p)?.ri, [0, 0]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct Preprocessed {
    /// Transpose column pointers.
    pub rp: Vec<i64>,
    /// Transpose row indices; slots past `rp[n]` remain zero.
    pub ri: Vec<i64>,
    /// C insertion pointers on return.
    pub w: Vec<i64>,
    /// Last column in which each row occurred.
    pub flag: Vec<i64>,
}

/// Remove duplicates and build the transpose in C scan order.
/// # Errors
/// Returns an invalid-input error when an index is outside a work array.
/// Returns a size error when a count does not fit.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(0, vec![0], vec![])?;
/// assert_eq!(osqp::amd::preprocess(&p)?.rp, [0]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn preprocess(a: &Pattern) -> Result<Preprocessed, Error> {
    let n = a.size();
    let mut r = Preprocessed {
        rp: vec![0; add_usize(n, 1)?],
        ri: vec![0; a.ai.len()],
        w: vec![0; n],
        flag: vec![EMPTY; n],
    };
    for j in 0..a.n {
        let mut p = read(&a.ap, j)?;
        let end = read(&a.ap, add(j, 1)?)?;
        while p < end {
            let i = read(&a.ai, p)?;
            if read(&r.flag, i)? != j {
                add_at(&mut r.w, i, 1)?;
                put(&mut r.flag, i, j)?;
            }
            p = add(p, 1)?;
        }
    }
    for i in 0..n {
        let sum = add(*at(&r.rp, i)?, *at(&r.w, i)?)?;
        *at_mut(&mut r.rp, add_usize(i, 1)?)? = sum;
    }
    for i in 0..n {
        *at_mut(&mut r.w, i)? = *at(&r.rp, i)?;
        *at_mut(&mut r.flag, i)? = EMPTY;
    }
    for j in 0..a.n {
        let mut p = read(&a.ap, j)?;
        let end = read(&a.ap, add(j, 1)?)?;
        while p < end {
            let i = read(&a.ai, p)?;
            if read(&r.flag, i)? != j {
                let dest = read(&r.w, i)?;
                put(&mut r.ri, dest, j)?;
                add_at(&mut r.w, i, 1)?;
                put(&mut r.flag, i, j)?;
            }
            p = add(p, 1)?;
        }
    }
    Ok(r)
}
