// SPDX-License-Identifier: Apache-2.0
use super::{
    AmdControl, Error, INFO, Pattern, Validity, aat, add, at, at_mut, preprocess, workspace,
};
use crate::CscMatrix;

/// AMD permutation and all C statistics.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(0, vec![0], vec![])?;
/// assert_eq!(osqp::amd::order_pattern(&p, Default::default())?.status, 0);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct Ordering {
    /// C status 0, or 1 when a jumbled pattern was preprocessed.
    pub status: i64,
    /// Permutation, new index to old index.
    pub p: Vec<i64>,
    /// All 20 C Info slots.
    pub info: [f64; INFO],
}

/// Order the pattern of a validated square CSC matrix.
/// # Errors
/// Rejects rectangular matrices, bad controls, and size overflow.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::CscMatrix::from_triplets(0, 0, &[], osqp::Triangle::Full)?;
/// assert!(osqp::amd::order(&a, Default::default())?.p.is_empty());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn order(a: &CscMatrix, control: AmdControl) -> Result<Ordering, Error> {
    if a.rows() != a.cols() {
        return Err(super::invalid("square matrix required"));
    }
    order_arrays(a.col_ptr(), a.row_idx(), control)
}

/// Order a square pattern given as index arrays.
pub(crate) fn order_arrays(
    col_ptr: &[usize],
    row_idx: &[usize],
    control: AmdControl,
) -> Result<Ordering, Error> {
    let cols = col_ptr.len().checked_sub(1).ok_or(Error::Size)?;
    let n = i64::try_from(cols).map_err(|_| Error::Size)?;
    let ap = col_ptr
        .iter()
        .map(|&p| i64::try_from(p).map_err(|_| Error::Size))
        .collect::<Result<_, _>>()?;
    let ai = row_idx
        .iter()
        .map(|&i| i64::try_from(i).map_err(|_| Error::Size))
        .collect::<Result<_, _>>()?;
    order_pattern(&Pattern::new(n, ap, ai)?, control)
}

/// Order a raw validated pattern, preprocessing jumbled columns as C does.
/// # Errors
/// Rejects bad controls and workspace overflow.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::amd::Pattern::new(1, vec![0, 2], vec![0, 0])?;
/// assert_eq!(osqp::amd::order_pattern(&a, Default::default())?.status, 1);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn order_pattern(a: &Pattern, control: AmdControl) -> Result<Ordering, Error> {
    AmdControl::new(control.dense, control.aggressive)?;
    let n = a.size();
    if n == 0 {
        let mut info = [-1.0; INFO];
        *at_mut(&mut info, 0)? = 0.0;
        *at_mut(&mut info, 1)? = 0.0;
        return Ok(Ordering {
            status: 0,
            p: vec![],
            info,
        });
    }
    let mut mem = 0.0;
    mem += a.n as f64;
    mem += a.n as f64;
    let processed;
    let status = i64::from(a.validity == Validity::Jumbled);
    let c = if status == 1 {
        let r = preprocess(a)?;
        mem += add(a.n, 1)? as f64;
        mem += (*at(&a.ap, n)?).max(1) as f64;
        processed = Pattern::new(a.n, r.rp, r.ri)?;
        &processed
    } else {
        a
    };
    let counts = aat(c)?;
    let slen = workspace(n, a.ai.len(), counts.nzaat)?;
    mem += slen as f64;
    let mut r = super::one::raw(c, control, counts)?;
    *at_mut(&mut r.info, 7)? = mem * size_of::<i64>() as f64;
    *at_mut(&mut r.info, 0)? = status as f64;
    Ok(Ordering {
        status,
        p: r.p,
        info: r.info,
    })
}
