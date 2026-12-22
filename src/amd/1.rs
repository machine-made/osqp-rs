// SPDX-License-Identifier: Apache-2.0
use super::{
    AmdControl, Error, INFO, Pattern, aat, add, add_at, at_mut, put, read, split_n, workspace,
};

/// C `AMD_1` permutation and complete packed workspace.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::amd::Pattern::new(1, vec![0, 1], vec![0])?;
/// assert_eq!(osqp::amd::one(&a, Default::default())?.p, [0]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct One {
    /// Permutation, new index to old index.
    pub p: Vec<i64>,
    /// Inverse permutation.
    pub pinv: Vec<i64>,
    /// C column lengths after elimination.
    pub len: Vec<i64>,
    /// Packed Pe, Nv, Head, Elen, Degree, W, and Iw.
    pub s: Vec<i64>,
    /// All 20 C Info slots.
    pub info: [f64; INFO],
}

/// Construct symmetric lists in C insertion order and run `AMD_2`.
/// # Errors
/// Rejects empty or jumbled input, bad controls, and size overflow.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::amd::Pattern::new(0, vec![0], vec![])?;
/// assert!(osqp::amd::one(&a, Default::default()).is_err());
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn one(a: &Pattern, control: AmdControl) -> Result<One, Error> {
    let counts = aat(a)?;
    raw(a, control, counts)
}

pub(super) fn raw(a: &Pattern, control: AmdControl, counts: super::Aat) -> Result<One, Error> {
    if a.n == 0 {
        return Err(super::invalid("AMD_1 requires nonempty input"));
    }
    AmdControl::new(control.dense, control.aggressive)?;
    let n = a.size();
    let slen = workspace(n, a.ai.len(), counts.nzaat)?;
    let mut r = One {
        p: vec![0; n],
        pinv: vec![0; n],
        len: counts.len,
        s: vec![0; slen],
        info: counts.info,
    };
    let (pe, rest) = split_n(&mut r.s, n)?;
    let (nv, rest) = split_n(rest, n)?;
    let (head, rest) = split_n(rest, n)?;
    let (elen, rest) = split_n(rest, n)?;
    let (degree, rest) = split_n(rest, n)?;
    let (w, iw) = split_n(rest, n)?;
    let mut pfree = 0_i64;
    for (j, &len_j) in r.len.iter().enumerate() {
        *at_mut(pe, j)? = pfree;
        *at_mut(nv, j)? = pfree;
        pfree = add(pfree, len_j)?;
    }
    // Nv and W are the C Sp and Tp aliases until AMD_2 initializes them.
    for k in 0..a.n {
        let mut p = read(&a.ap, k)?;
        let p2 = read(&a.ap, add(k, 1)?)?;
        while p < p2 {
            let j = read(&a.ai, p)?;
            if j < k {
                put(iw, read(nv, j)?, k)?;
                add_at(nv, j, 1)?;
                put(iw, read(nv, k)?, j)?;
                add_at(nv, k, 1)?;
                p = add(p, 1)?;
            } else if j == k {
                p = add(p, 1)?;
                break;
            } else {
                break;
            }
            let mut pj = read(w, j)?;
            let pj2 = read(&a.ap, add(j, 1)?)?;
            while pj < pj2 {
                let i = read(&a.ai, pj)?;
                if i < k {
                    put(iw, read(nv, i)?, j)?;
                    add_at(nv, i, 1)?;
                    put(iw, read(nv, j)?, i)?;
                    add_at(nv, j, 1)?;
                    pj = add(pj, 1)?;
                } else if i == k {
                    pj = add(pj, 1)?;
                    break;
                } else {
                    break;
                }
            }
            put(w, j, pj)?;
        }
        put(w, k, p)?;
    }
    for j in 0..a.n {
        let mut pj = read(w, j)?;
        let end = read(&a.ap, add(j, 1)?)?;
        while pj < end {
            let i = read(&a.ai, pj)?;
            put(iw, read(nv, i)?, j)?;
            add_at(nv, i, 1)?;
            put(iw, read(nv, j)?, i)?;
            add_at(nv, j, 1)?;
            pj = add(pj, 1)?;
        }
    }
    super::two::raw(
        a.n,
        pe,
        iw,
        &mut r.len,
        pfree,
        nv,
        &mut r.pinv,
        &mut r.p,
        head,
        elen,
        degree,
        w,
        control,
        &mut r.info,
    )?;
    Ok(r)
}
