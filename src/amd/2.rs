// SPDX-License-Identifier: Apache-2.0
use super::{
    AmdControl, EMPTY, Error, INFO, Pattern, aat, add, add_at, at, at_mut, fit, flip, idx, inc,
    mul_usize, neg, no_fit, put, read, sub, sub_at, sub_usize,
};

/// Complete `AMD_2` state after ordering sorted symmetric row lists.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::amd::Pattern::new(1, vec![0, 1], vec![0])?;
/// assert_eq!(osqp::amd::two(&a, Default::default())?.last, [0]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct Two {
    /// Assembly tree parents after path compression.
    pub pe: Vec<i64>,
    /// Destructively updated adjacency workspace.
    pub iw: Vec<i64>,
    /// Remaining element lengths.
    pub len: Vec<i64>,
    /// Pivots per element; zero for absorbed or dense variables.
    pub nv: Vec<i64>,
    /// Inverse permutation.
    pub next: Vec<i64>,
    /// Permutation.
    pub last: Vec<i64>,
    /// Element indices in postorder, followed by -1.
    pub head: Vec<i64>,
    /// Element front sizes; -1 for unordered variables.
    pub elen: Vec<i64>,
    /// Final approximate degrees.
    pub degree: Vec<i64>,
    /// Element postorder ranks; -1 for unordered variables.
    pub w: Vec<i64>,
    /// All 20 C Info slots.
    pub info: [f64; INFO],
}

/// Run `AMD_2` on sorted row lists of the pattern A+A'.
/// # Errors
/// Rejects empty or jumbled input, bad controls, and size overflow.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::amd::Pattern::new(0, vec![0], vec![])?;
/// assert!(osqp::amd::two(&a, Default::default()).is_err());
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn two(a: &Pattern, control: AmdControl) -> Result<Two, Error> {
    if a.n == 0 {
        return Err(super::invalid("AMD_2 requires nonempty input"));
    }
    AmdControl::new(control.dense, control.aggressive)?;
    let counts = aat(a)?;
    let n = a.size();
    let slen = super::workspace(n, a.ai.len(), counts.nzaat)?;
    let mut rows = vec![Vec::new(); n];
    for j in 0..a.n {
        let mut p = read(&a.ap, j)?;
        let end = read(&a.ap, add(j, 1)?)?;
        while p < end {
            let i = read(&a.ai, p)?;
            if i != j {
                at_mut(&mut rows, idx(j)?)?.push(i);
                at_mut(&mut rows, idx(i)?)?.push(j);
            }
            p = inc(p)?;
        }
    }
    let iw_len = sub_usize(slen, mul_usize(6, n)?)?;
    let mut r = Two {
        pe: vec![0; n],
        iw: vec![0; iw_len],
        len: counts.len,
        nv: vec![0; n],
        next: vec![0; n],
        last: vec![0; n],
        head: vec![0; n],
        elen: vec![0; n],
        degree: vec![0; n],
        w: vec![0; n],
        info: counts.info,
    };
    let mut pfree = 0_i64;
    for (j, row) in rows.iter_mut().enumerate() {
        row.sort_unstable();
        row.dedup();
        *at_mut(&mut r.pe, j)? = pfree;
        for &i in row.iter() {
            put(&mut r.iw, pfree, i)?;
            pfree = inc(pfree)?;
        }
    }
    raw(
        a.n,
        &mut r.pe,
        &mut r.iw,
        &mut r.len,
        pfree,
        &mut r.nv,
        &mut r.next,
        &mut r.last,
        &mut r.head,
        &mut r.elen,
        &mut r.degree,
        &mut r.w,
        control,
        &mut r.info,
    )?;
    Ok(r)
}

fn clear_flag(mut wflg: i64, wbig: i64, w: &mut [i64]) -> i64 {
    if wflg < 2 || wflg >= wbig {
        for x in w {
            if *x != 0 {
                *x = 1;
            }
        }
        wflg = 2;
    }
    wflg
}

#[expect(
    clippy::too_many_arguments,
    reason = "The work slices are the disjoint C arrays, including AMD_1 aliases"
)]
#[expect(
    clippy::too_many_lines,
    reason = "Keep the AMD_2 elimination and postorder phases in source order"
)]
#[expect(
    clippy::cast_possible_truncation,
    reason = "C truncates the dense threshold; finite out-of-range values are clamped to n"
)]
#[expect(
    clippy::manual_midpoint,
    reason = "C computes the sum before division; midpoint can change the bits"
)]
pub(super) fn raw(
    n: i64,
    pe: &mut [i64],
    iw: &mut [i64],
    len: &mut [i64],
    mut pfree: i64,
    nv: &mut [i64],
    next: &mut [i64],
    last: &mut [i64],
    head: &mut [i64],
    elen: &mut [i64],
    degree: &mut [i64],
    w: &mut [i64],
    control: AmdControl,
    info: &mut [f64; INFO],
) -> Result<(), Error> {
    let iwlen = fit(i64::try_from(iw.len()))?;
    let (mut lnz, mut ndiv, mut nms_lu, mut nms_ldl, mut dmax) = (0.0, 0.0, 0.0, 0.0, 1.0_f64);
    let (mut mindeg, mut ncmpa, mut nel, mut lemax) = (0_i64, 0_i64, 0_i64, 0_i64);
    let dense = if control.dense < 0.0 {
        sub(n, 2)?
    } else {
        (control.dense * (n as f64).sqrt()) as i64
    };
    let dense = dense.max(16).min(n);
    let nodes = fit(usize::try_from(n))?;
    for i in 0..nodes {
        *at_mut(last, i)? = EMPTY;
        *at_mut(head, i)? = EMPTY;
        *at_mut(next, i)? = EMPTY;
        *at_mut(nv, i)? = 1;
        *at_mut(w, i)? = 1;
        *at_mut(elen, i)? = 0;
        *at_mut(degree, i)? = *at(len, i)?;
    }
    let wbig = sub(i64::MAX, n)?;
    let mut wflg = clear_flag(0, wbig, w);
    let mut ndense = 0_i64;
    for i in 0..n {
        let deg = read(degree, i)?;
        if deg == 0 {
            put(elen, i, flip(1)?)?;
            nel = inc(nel)?;
            put(pe, i, EMPTY)?;
            put(w, i, 0)?;
        } else if deg > dense {
            ndense = inc(ndense)?;
            put(nv, i, 0)?;
            put(elen, i, EMPTY)?;
            nel = inc(nel)?;
            put(pe, i, EMPTY)?;
        } else {
            let inext = read(head, deg)?;
            if inext != EMPTY {
                put(last, inext, i)?;
            }
            put(next, i, inext)?;
            put(head, deg, i)?;
        }
    }
    while nel < n {
        let mut deg = mindeg;
        while read(head, deg)? == EMPTY {
            deg = inc(deg)?;
        }
        let me = read(head, deg)?;
        mindeg = deg;
        let inext = read(next, me)?;
        if inext != EMPTY {
            put(last, inext, EMPTY)?;
        }
        put(head, deg, inext)?;
        let elenme = read(elen, me)?;
        let mut nvpiv = read(nv, me)?;
        nel = add(nel, nvpiv)?;
        put(nv, me, neg(nvpiv)?)?;
        let mut degme = 0_i64;
        let mut pme1;
        let pme2 = if elenme == 0 {
            pme1 = read(pe, me)?;
            let mut end = sub(pme1, 1)?;
            let scan_end = add(pme1, read(len, me)?)?;
            for p in pme1..scan_end {
                let i = read(iw, p)?;
                let nvi = read(nv, i)?;
                if nvi > 0 {
                    degme = add(degme, nvi)?;
                    put(nv, i, neg(nvi)?)?;
                    end = inc(end)?;
                    put(iw, end, i)?;
                    let ilast = read(last, i)?;
                    let inext = read(next, i)?;
                    if inext != EMPTY {
                        put(last, inext, ilast)?;
                    }
                    if ilast != EMPTY {
                        put(next, ilast, inext)?;
                    } else {
                        put(head, read(degree, i)?, inext)?;
                    }
                }
            }
            end
        } else {
            let mut p = read(pe, me)?;
            pme1 = pfree;
            let slenme = sub(read(len, me)?, elenme)?;
            let knt1_end = add(elenme, 2)?;
            for knt1 in 1..knt1_end {
                let (e, mut pj, ln) = if knt1 > elenme {
                    (me, p, slenme)
                } else {
                    let e = read(iw, p)?;
                    p = inc(p)?;
                    (e, read(pe, e)?, read(len, e)?)
                };
                let knt2_end = add(ln, 1)?;
                for knt2 in 1..knt2_end {
                    let i = read(iw, pj)?;
                    pj = inc(pj)?;
                    let nvi = read(nv, i)?;
                    if nvi > 0 {
                        if pfree >= iwlen {
                            // Save list heads with flipped node markers so the
                            // compactor can keep the original object order.
                            put(pe, me, p)?;
                            sub_at(len, me, knt1)?;
                            if read(len, me)? == 0 {
                                put(pe, me, EMPTY)?;
                            }
                            put(pe, e, pj)?;
                            put(len, e, sub(ln, knt2)?)?;
                            if read(len, e)? == 0 {
                                put(pe, e, EMPTY)?;
                            }
                            ncmpa = inc(ncmpa)?;
                            for j in 0..n {
                                let pn = read(pe, j)?;
                                if pn >= 0 {
                                    put(pe, j, read(iw, pn)?)?;
                                    put(iw, pn, flip(j)?)?;
                                }
                            }
                            let (mut psrc, mut pdst) = (0_i64, 0_i64);
                            let pend = sub(pme1, 1)?;
                            while psrc <= pend {
                                let j = flip(read(iw, psrc)?)?;
                                psrc = inc(psrc)?;
                                if j >= 0 {
                                    put(iw, pdst, read(pe, j)?)?;
                                    put(pe, j, pdst)?;
                                    pdst = inc(pdst)?;
                                    let lenj = read(len, j)?;
                                    let span = sub(lenj, 1)?;
                                    for _ in 0..span {
                                        put(iw, pdst, read(iw, psrc)?)?;
                                        pdst = inc(pdst)?;
                                        psrc = inc(psrc)?;
                                    }
                                }
                            }
                            let p1 = pdst;
                            for psrc in pme1..pfree {
                                put(iw, pdst, read(iw, psrc)?)?;
                                pdst = inc(pdst)?;
                            }
                            pme1 = p1;
                            pfree = pdst;
                            pj = read(pe, e)?;
                            p = read(pe, me)?;
                        }
                        degme = add(degme, nvi)?;
                        put(nv, i, neg(nvi)?)?;
                        put(iw, pfree, i)?;
                        pfree = inc(pfree)?;
                        let ilast = read(last, i)?;
                        let inext = read(next, i)?;
                        if inext != EMPTY {
                            put(last, inext, ilast)?;
                        }
                        if ilast != EMPTY {
                            put(next, ilast, inext)?;
                        } else {
                            put(head, read(degree, i)?, inext)?;
                        }
                    }
                }
                if e != me {
                    put(pe, e, flip(me)?)?;
                    put(w, e, 0)?;
                }
            }
            sub(pfree, 1)?
        };
        put(degree, me, degme)?;
        put(pe, me, pme1)?;
        put(len, me, add(sub(pme2, pme1)?, 1)?)?;
        put(elen, me, flip(add(nvpiv, degme)?)?)?;
        wflg = clear_flag(wflg, wbig, w);
        let pme_stop = add(pme2, 1)?;
        for pme in pme1..pme_stop {
            let i = read(iw, pme)?;
            let eln = read(elen, i)?;
            if eln > 0 {
                let nvi = neg(read(nv, i)?)?;
                let wnvi = sub(wflg, nvi)?;
                let start = read(pe, i)?;
                let stop = add(read(pe, i)?, eln)?;
                for p in start..stop {
                    let e = read(iw, p)?;
                    let mut we = read(w, e)?;
                    if we >= wflg {
                        we = sub(we, nvi)?;
                    } else if we != 0 {
                        we = add(read(degree, e)?, wnvi)?;
                    }
                    put(w, e, we)?;
                }
            }
        }
        for pme in pme1..pme_stop {
            let i = read(iw, pme)?;
            let p1 = read(pe, i)?;
            let p2 = sub(add(p1, read(elen, i)?)?, 1)?;
            let mut pn = p1;
            let mut hash = 0_u64;
            let mut deg = 0_i64;
            // The aggressive and ordinary scans keep the same surviving
            // element order; only zero-external-degree absorption differs.
            let element_stop = add(p2, 1)?;
            for p in p1..element_stop {
                let e = read(iw, p)?;
                let we = read(w, e)?;
                if we != 0 {
                    let dext = sub(we, wflg)?;
                    if !control.aggressive || dext > 0 {
                        deg = add(deg, dext)?;
                        put(iw, pn, e)?;
                        pn = inc(pn)?;
                        hash = hash.wrapping_add(fit(u64::try_from(e))?);
                    } else {
                        put(pe, e, flip(me)?)?;
                        put(w, e, 0)?;
                    }
                }
            }
            put(elen, i, add(sub(pn, p1)?, 1)?)?;
            let p3 = pn;
            let p4 = add(p1, read(len, i)?)?;
            for p in add(p2, 1)?..p4 {
                let j = read(iw, p)?;
                let nvj = read(nv, j)?;
                if nvj > 0 {
                    deg = add(deg, nvj)?;
                    put(iw, pn, j)?;
                    pn = inc(pn)?;
                    hash = hash.wrapping_add(fit(u64::try_from(j))?);
                }
            }
            if read(elen, i)? == 1 && p3 == pn {
                put(pe, i, flip(me)?)?;
                let nvi = neg(read(nv, i)?)?;
                degme = sub(degme, nvi)?;
                nvpiv = add(nvpiv, nvi)?;
                nel = add(nel, nvi)?;
                put(nv, i, 0)?;
                put(elen, i, EMPTY)?;
            } else {
                let old = read(degree, i)?;
                put(degree, i, old.min(deg))?;
                put(iw, pn, read(iw, p3)?)?;
                put(iw, p3, read(iw, p1)?)?;
                put(iw, p1, me)?;
                put(len, i, add(sub(pn, p1)?, 1)?)?;
                let modulus = fit(u64::try_from(n))?;
                hash = hash.checked_rem(modulus).ok_or_else(no_fit)?;
                let bucket = fit(usize::try_from(hash))?;
                let j = *at(head, bucket)?;
                if j <= EMPTY {
                    put(next, i, flip(j)?)?;
                    *at_mut(head, bucket)? = flip(i)?;
                } else {
                    put(next, i, read(last, j)?)?;
                    put(last, j, i)?;
                }
                put(last, i, fit(i64::try_from(hash))?)?;
            }
        }
        put(degree, me, degme)?;
        lemax = lemax.max(degme);
        wflg = add(wflg, lemax)?;
        wflg = clear_flag(wflg, wbig, w);
        for pme in pme1..pme_stop {
            let mut i = read(iw, pme)?;
            if read(nv, i)? < 0 {
                let hash = idx(read(last, i)?)?;
                let j = *at(head, hash)?;
                if j == EMPTY {
                    i = EMPTY;
                } else if j < EMPTY {
                    i = flip(j)?;
                    *at_mut(head, hash)? = EMPTY;
                } else {
                    i = read(last, j)?;
                    put(last, j, EMPTY)?;
                }
                while i != EMPTY && read(next, i)? != EMPTY {
                    let ln = read(len, i)?;
                    let eln = read(elen, i)?;
                    let mark_start = add(read(pe, i)?, 1)?;
                    let mark_stop = add(read(pe, i)?, ln)?;
                    for p in mark_start..mark_stop {
                        put(w, read(iw, p)?, wflg)?;
                    }
                    let mut jlast = i;
                    let mut j = read(next, i)?;
                    while j != EMPTY {
                        let mut ok = read(len, j)? == ln && read(elen, j)? == eln;
                        let mut p = add(read(pe, j)?, 1)?;
                        while ok && p < add(read(pe, j)?, ln)? {
                            if read(w, read(iw, p)?)? != wflg {
                                ok = false;
                            }
                            p = inc(p)?;
                        }
                        if ok {
                            put(pe, j, flip(i)?)?;
                            let nvj = read(nv, j)?;
                            add_at(nv, i, nvj)?;
                            put(nv, j, 0)?;
                            put(elen, j, EMPTY)?;
                            j = read(next, j)?;
                            put(next, jlast, j)?;
                        } else {
                            jlast = j;
                            j = read(next, j)?;
                        }
                    }
                    wflg = inc(wflg)?;
                    i = read(next, i)?;
                }
            }
        }
        let mut p = pme1;
        let nleft = sub(n, nel)?;
        for pme in pme1..pme_stop {
            let i = read(iw, pme)?;
            let nvi = neg(read(nv, i)?)?;
            if nvi > 0 {
                put(nv, i, nvi)?;
                let left = sub(add(read(degree, i)?, degme)?, nvi)?;
                let right = sub(nleft, nvi)?;
                let deg = left.min(right);
                let inext = read(head, deg)?;
                if inext != EMPTY {
                    put(last, inext, i)?;
                }
                put(next, i, inext)?;
                put(last, i, EMPTY)?;
                put(head, deg, i)?;
                mindeg = mindeg.min(deg);
                put(degree, i, deg)?;
                put(iw, p, i)?;
                p = inc(p)?;
            }
        }
        put(nv, me, nvpiv)?;
        put(len, me, sub(p, pme1)?)?;
        if read(len, me)? == 0 {
            put(pe, me, EMPTY)?;
            put(w, me, 0)?;
        }
        if elenme != 0 {
            pfree = p;
        }
        let f = nvpiv as f64;
        let r = add(degme, ndense)? as f64;
        dmax = dmax.max(f + r);
        let lnzme = f * r + (f - 1.0) * f / 2.0;
        lnz += lnzme;
        ndiv += lnzme;
        let s = f * r * r + r * (f - 1.0) * f + (f - 1.0) * f * (2.0 * f - 1.0) / 6.0;
        nms_lu += s;
        nms_ldl += (s + lnzme) / 2.0;
    }
    let f = ndense as f64;
    dmax = dmax.max(f);
    let lnzme = (f - 1.0) * f / 2.0;
    lnz += lnzme;
    ndiv += lnzme;
    let s = (f - 1.0) * f * (2.0 * f - 1.0) / 6.0;
    nms_lu += s;
    nms_ldl += (s + lnzme) / 2.0;
    *at_mut(info, 9)? = lnz;
    *at_mut(info, 10)? = ndiv;
    *at_mut(info, 11)? = nms_ldl;
    *at_mut(info, 12)? = nms_lu;
    *at_mut(info, 6)? = ndense as f64;
    *at_mut(info, 13)? = dmax;
    *at_mut(info, 8)? = ncmpa as f64;
    *at_mut(info, 0)? = 0.0;
    for slot in &mut *pe {
        *slot = flip(*slot)?;
    }
    for slot in &mut *elen {
        *slot = flip(*slot)?;
    }
    for i in 0..n {
        if read(nv, i)? == 0 {
            let mut j = read(pe, i)?;
            if j == EMPTY {
                continue;
            }
            while read(nv, j)? == 0 {
                j = read(pe, j)?;
            }
            let e = j;
            j = i;
            while read(nv, j)? == 0 {
                let jnext = read(pe, j)?;
                put(pe, j, e)?;
                j = jnext;
            }
        }
    }
    super::postorder::raw(pe, nv, elen, w, head, next, last)?;
    head.fill(EMPTY);
    next.fill(EMPTY);
    for e in 0..n {
        let k = read(w, e)?;
        if k != EMPTY {
            put(head, k, e)?;
        }
    }
    nel = 0;
    for k in 0..n {
        let e = read(head, k)?;
        if e == EMPTY {
            break;
        }
        put(next, e, nel)?;
        nel = add(nel, read(nv, e)?)?;
    }
    for i in 0..n {
        if read(nv, i)? == 0 {
            let e = read(pe, i)?;
            if e != EMPTY {
                let nxt = read(next, e)?;
                put(next, i, nxt)?;
                add_at(next, e, 1)?;
            } else {
                put(next, i, nel)?;
                nel = inc(nel)?;
            }
        }
    }
    for i in 0..n {
        let k = read(next, i)?;
        put(last, k, i)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn clear_flag_preserves_absorbed_elements_at_both_limits() {
        let mut w = [0, 9, 1];
        let wbig = i64::MAX.checked_sub(3).unwrap_or_default();
        assert_ne!(wbig, 0);
        assert_eq!(super::clear_flag(0, wbig, &mut w), 2);
        assert_eq!(w, [0, 1, 1]);
        w = [0, 7, 1];
        assert_eq!(super::clear_flag(8, 8, &mut w), 2);
        assert_eq!(w, [0, 1, 1]);
        w = [0, 4, 1];
        assert_eq!(super::clear_flag(7, 8, &mut w), 7);
        assert_eq!(w, [0, 4, 1]);
    }
}
