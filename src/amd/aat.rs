// SPDX-License-Identifier: Apache-2.0
use super::{Error, INFO, Pattern, add, add_at, add_usize, as_i64, at, at_mut, fit, idx, read};

/// Symmetric column counts, scan pointers, and C Info values.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(0, vec![0], vec![])?;
/// assert_eq!(osqp::amd::aat(&p)?.nzaat, 0);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct Aat {
    /// Entries in A+A', excluding diagonal entries.
    pub nzaat: usize,
    /// Per-column counts.
    pub len: Vec<i64>,
    /// Lower-triangle scan pointers.
    pub tp: Vec<i64>,
    /// All 20 C Info slots.
    pub info: [f64; INFO],
}

/// Count A+A' with the original upper and lower scans.
/// # Errors
/// Rejects jumbled columns.
/// An index outside a work array returns an invalid-input error.
/// Returns a size error when a count does not fit.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(1, vec![0, 1], vec![0])?;
/// assert_eq!(osqp::amd::aat(&p)?.info[4], 1.0);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn aat(a: &Pattern) -> Result<Aat, Error> {
    a.sorted()?;
    let n = a.size();
    let mut r = Aat {
        nzaat: 0,
        len: vec![0; n],
        tp: vec![0; n],
        info: [-1.0; INFO],
    };
    let mut nzdiag = 0_i64;
    let mut nzboth = 0_i64;
    let nz = *at(&a.ap, n)?;
    for k in 0..a.n {
        let mut p = read(&a.ap, k)?;
        let p2 = read(&a.ap, add(k, 1)?)?;
        while p < p2 {
            let j = read(&a.ai, p)?;
            if j < k {
                add_at(&mut r.len, j, 1)?;
                add_at(&mut r.len, k, 1)?;
                p = add(p, 1)?;
            } else if j == k {
                p = add(p, 1)?;
                nzdiag = add(nzdiag, 1)?;
                break;
            } else {
                break;
            }
            let pj2 = read(&a.ap, add(j, 1)?)?;
            let mut pj = read(&r.tp, j)?;
            while pj < pj2 {
                let i = read(&a.ai, pj)?;
                if i < k {
                    add_at(&mut r.len, i, 1)?;
                    add_at(&mut r.len, j, 1)?;
                    pj = add(pj, 1)?;
                } else if i == k {
                    pj = add(pj, 1)?;
                    nzboth = add(nzboth, 1)?;
                    break;
                } else {
                    break;
                }
            }
            *at_mut(&mut r.tp, idx(j)?)? = pj;
        }
        *at_mut(&mut r.tp, idx(k)?)? = p;
    }
    for j in 0..n {
        let start = *at(&r.tp, j)?;
        let end = *at(&a.ap, add_usize(j, 1)?)?;
        let mut pj = start;
        while pj < end {
            let i = read(&a.ai, pj)?;
            add_at(&mut r.len, i, 1)?;
            add_at(&mut r.len, as_i64(j)?, 1)?;
            pj = add(pj, 1)?;
        }
    }
    let sym = if nz == nzdiag {
        1.0
    } else {
        let off = super::sub(nz, nzdiag)?;
        (2.0 * nzboth as f64) / (off as f64)
    };
    for k in 0..n {
        let count = fit(usize::try_from(*at(&r.len, k)?))?;
        r.nzaat = add_usize(r.nzaat, count)?;
    }
    *at_mut(&mut r.info, 0)? = 0.0;
    *at_mut(&mut r.info, 1)? = a.n as f64;
    *at_mut(&mut r.info, 2)? = nz as f64;
    *at_mut(&mut r.info, 3)? = sym;
    *at_mut(&mut r.info, 4)? = nzdiag as f64;
    *at_mut(&mut r.info, 5)? = r.nzaat as f64;
    Ok(r)
}
