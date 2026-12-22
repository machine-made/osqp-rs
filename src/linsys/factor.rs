// SPDX-License-Identifier: Apache-2.0
//! Elimination tree and numeric factor in the permuted column order.
//!
//! `qdldl::factor` accepts sorted columns only.
//! A symmetric permutation leaves columns unsorted.
//! Sorting those columns changes factor bits.
//! These loops follow `QDLDL_etree` and `QDLDL_factor` on that raw order.
//! They also keep the work arrays that the public factor does not return.

/// A numeric factor stopped before a usable diagonal.
pub(super) enum NumericError {
    /// `D[pivot]` compared equal to zero, including negative zero.
    ZeroPivot { pivot: usize },
    /// An index or a count does not fit the caller arrays.
    Overflow,
}

/// Arrays for one `QDLDL_factor` call. The caller owns every buffer.
pub(super) struct Numeric<'a> {
    /// Column pointers of the upper matrix.
    pub ap: &'a [usize],
    /// Row indices in the stored column order.
    pub ai: &'a [usize],
    /// Nonzero values in the same order as `ai`.
    pub ax: &'a [f64],
    /// Strict lower counts from the elimination tree.
    pub lnz: &'a [i64],
    /// Parent of each column, or -1 at a root.
    pub etree: &'a [i64],
    /// Output column pointers of L.
    pub lp: &'a mut [usize],
    /// Output row indices of L.
    pub li: &'a mut [usize],
    /// Output values of L.
    pub lx: &'a mut [f64],
    /// Output diagonal pivots.
    pub d: &'a mut [f64],
    /// Output reciprocal pivots.
    pub dinv: &'a mut [f64],
    /// Column visit flags. C calls this `bwork`.
    pub bwork: &'a mut [u8],
    /// Three work vectors: row list, path buffer, and next L slot.
    pub iwork: &'a mut [i64],
    /// Numeric row accumulator. C calls this `fwork`.
    pub fwork: &'a mut [f64],
}

/// Compute the elimination tree, column counts, and total strict lower entries.
/// `work` receives C's parent-walk marks. A negative code is C's code.
pub(super) fn elimination_tree(
    ap: &[usize],
    ai: &[usize],
    work: &mut [i64],
    lnz: &mut [i64],
    etree: &mut [i64],
) -> Result<usize, i64> {
    let n = etree.len();
    if work.len() < n || lnz.len() != n || ap.len() != n.saturating_add(1) {
        return Err(-1);
    }
    for i in 0..n {
        let Some(mark) = work.get_mut(i) else {
            return Err(-1);
        };
        let Some(count) = lnz.get_mut(i) else {
            return Err(-1);
        };
        let Some(parent) = etree.get_mut(i) else {
            return Err(-1);
        };
        *mark = 0;
        *count = 0;
        *parent = -1;
        let start = ap.get(i).copied().ok_or(-1)?;
        let end = ap.get(i.checked_add(1).ok_or(-1)?).copied().ok_or(-1)?;
        if start == end {
            return Err(-1);
        }
    }
    for j in 0..n {
        let j_index = i64::try_from(j).map_err(|_| -2_i64)?;
        let Some(mark) = work.get_mut(j) else {
            return Err(-1);
        };
        *mark = j_index;
        let start = ap.get(j).copied().ok_or(-1)?;
        let end = ap.get(j.checked_add(1).ok_or(-1)?).copied().ok_or(-1)?;
        if start > end {
            return Err(-1);
        }
        for p in start..end {
            let mut row = ai.get(p).copied().ok_or(-1)?;
            if row > j {
                return Err(-1);
            }
            loop {
                let seen = work.get(row).copied().ok_or(-1)?;
                if seen == j_index {
                    break;
                }
                let Some(parent) = etree.get_mut(row) else {
                    return Err(-1);
                };
                if *parent == -1 {
                    *parent = j_index;
                }
                let parent = *parent;
                let Some(count) = lnz.get_mut(row) else {
                    return Err(-1);
                };
                *count = count.checked_add(1).ok_or(-2_i64)?;
                let Some(seen) = work.get_mut(row) else {
                    return Err(-1);
                };
                *seen = j_index;
                if parent < 0 {
                    return Err(-1);
                }
                row = usize::try_from(parent).map_err(|_| -1_i64)?;
            }
        }
    }
    let mut sum = 0_i64;
    for count in lnz.iter().take(n) {
        sum = sum.checked_add(*count).ok_or(-2_i64)?;
    }
    usize::try_from(sum).map_err(|_| -2_i64)
}

fn lengths(n: usize, data: &Numeric<'_>) -> bool {
    data.ap.len() == n.saturating_add(1)
        && data.lnz.len() == n
        && data.etree.len() == n
        && data.lp.len() == n.saturating_add(1)
        && data.d.len() == n
        && data.dinv.len() == n
        && data.bwork.len() == n
        && data.fwork.len() == n
        && data.iwork.len() == n.saturating_mul(3)
        && data.ai.len() == data.ax.len()
}

/// Factor one upper matrix into the caller arrays.
///
/// # Errors
/// Returns a zero pivot or an index that does not fit the arrays.
pub(super) fn factor_numeric(data: &mut Numeric<'_>) -> Result<usize, NumericError> {
    let n = data.d.len();
    if n == 0 || !lengths(n, data) {
        return Err(NumericError::Overflow);
    }
    let ap = data.ap;
    let ai = data.ai;
    let ax = data.ax;
    let lnz = data.lnz;
    let etree = data.etree;
    let lp = &mut *data.lp;
    let li = &mut *data.li;
    let lx = &mut *data.lx;
    let d = &mut *data.d;
    let dinv = &mut *data.dinv;
    let bwork = &mut *data.bwork;
    let fwork = &mut *data.fwork;
    let iwork = &mut *data.iwork;
    let (y_idx, rest) = iwork.split_at_mut(n);
    let (elim, next_space) = rest.split_at_mut(n);
    let Some(lp0) = lp.get_mut(0) else {
        return Err(NumericError::Overflow);
    };
    *lp0 = 0;
    for i in 0..n {
        let count = usize::try_from(lnz.get(i).copied().ok_or(NumericError::Overflow)?)
            .map_err(|_| NumericError::Overflow)?;
        let previous = lp.get(i).copied().ok_or(NumericError::Overflow)?;
        let next = previous.checked_add(count).ok_or(NumericError::Overflow)?;
        let slot = i.checked_add(1).ok_or(NumericError::Overflow)?;
        *lp.get_mut(slot).ok_or(NumericError::Overflow)? = next;
        *bwork.get_mut(i).ok_or(NumericError::Overflow)? = 0;
        *fwork.get_mut(i).ok_or(NumericError::Overflow)? = 0.0;
        *d.get_mut(i).ok_or(NumericError::Overflow)? = 0.0;
        *next_space.get_mut(i).ok_or(NumericError::Overflow)? =
            i64::try_from(previous).map_err(|_| NumericError::Overflow)?;
    }
    let diag = ax.first().copied().ok_or(NumericError::Overflow)?;
    *d.first_mut().ok_or(NumericError::Overflow)? = diag;
    // C rejects a zero pivot. Negative zero compares equal to zero.
    if diag == 0.0 {
        return Err(NumericError::ZeroPivot { pivot: 0 });
    }
    let mut positive = usize::from(diag > 0.0);
    *dinv.first_mut().ok_or(NumericError::Overflow)? = 1.0 / diag;
    for k in 1..n {
        positive = column(
            k,
            positive,
            Column {
                ap,
                ai,
                ax,
                etree,
                lp,
                li: &mut *li,
                lx: &mut *lx,
                d: &mut *d,
                dinv: &mut *dinv,
                bwork: &mut *bwork,
                fwork: &mut *fwork,
                y_idx: &mut *y_idx,
                elim: &mut *elim,
                next_space: &mut *next_space,
            },
        )?;
    }
    Ok(positive)
}

struct Column<'a> {
    ap: &'a [usize],
    ai: &'a [usize],
    ax: &'a [f64],
    etree: &'a [i64],
    lp: &'a [usize],
    li: &'a mut [usize],
    lx: &'a mut [f64],
    d: &'a mut [f64],
    dinv: &'a mut [f64],
    bwork: &'a mut [u8],
    fwork: &'a mut [f64],
    y_idx: &'a mut [i64],
    elim: &'a mut [i64],
    next_space: &'a mut [i64],
}

fn column(k: usize, positive: usize, mut c: Column<'_>) -> Result<usize, NumericError> {
    let nnz_y = mark_column(k, &mut c)?;
    apply_column(k, nnz_y, positive, &mut c)
}

fn mark_column(k: usize, c: &mut Column<'_>) -> Result<usize, NumericError> {
    let k_index = i64::try_from(k).map_err(|_| NumericError::Overflow)?;
    let start = c.ap.get(k).copied().ok_or(NumericError::Overflow)?;
    let end =
        c.ap.get(k.checked_add(1).ok_or(NumericError::Overflow)?)
            .copied()
            .ok_or(NumericError::Overflow)?;
    if start > end {
        return Err(NumericError::Overflow);
    }
    let mut nnz_y = 0_usize;
    for p in start..end {
        let row = c.ai.get(p).copied().ok_or(NumericError::Overflow)?;
        let value = c.ax.get(p).copied().ok_or(NumericError::Overflow)?;
        if row == k {
            *c.d.get_mut(k).ok_or(NumericError::Overflow)? = value;
            continue;
        }
        *c.fwork.get_mut(row).ok_or(NumericError::Overflow)? = value;
        if c.bwork.get(row).copied().ok_or(NumericError::Overflow)? != 0 {
            continue;
        }
        *c.bwork.get_mut(row).ok_or(NumericError::Overflow)? = 1;
        let row_index = i64::try_from(row).map_err(|_| NumericError::Overflow)?;
        *c.elim.get_mut(0).ok_or(NumericError::Overflow)? = row_index;
        let mut nnz_e = 1_usize;
        let mut next = c.etree.get(row).copied().ok_or(NumericError::Overflow)?;
        while next != -1 && next < k_index {
            let next_row = usize::try_from(next).map_err(|_| NumericError::Overflow)?;
            if c.bwork
                .get(next_row)
                .copied()
                .ok_or(NumericError::Overflow)?
                != 0
            {
                break;
            }
            *c.bwork.get_mut(next_row).ok_or(NumericError::Overflow)? = 1;
            *c.elim.get_mut(nnz_e).ok_or(NumericError::Overflow)? = next;
            nnz_e = nnz_e.checked_add(1).ok_or(NumericError::Overflow)?;
            next = c
                .etree
                .get(next_row)
                .copied()
                .ok_or(NumericError::Overflow)?;
        }
        while nnz_e != 0 {
            nnz_e = nnz_e.checked_sub(1).ok_or(NumericError::Overflow)?;
            let node = c.elim.get(nnz_e).copied().ok_or(NumericError::Overflow)?;
            *c.y_idx.get_mut(nnz_y).ok_or(NumericError::Overflow)? = node;
            nnz_y = nnz_y.checked_add(1).ok_or(NumericError::Overflow)?;
        }
    }
    Ok(nnz_y)
}

fn apply_column(
    k: usize,
    nnz_y: usize,
    mut positive: usize,
    c: &mut Column<'_>,
) -> Result<usize, NumericError> {
    for i in (0..nnz_y).rev() {
        let cidx = usize::try_from(c.y_idx.get(i).copied().ok_or(NumericError::Overflow)?)
            .map_err(|_| NumericError::Overflow)?;
        let tmp = usize::try_from(
            c.next_space
                .get(cidx)
                .copied()
                .ok_or(NumericError::Overflow)?,
        )
        .map_err(|_| NumericError::Overflow)?;
        let y_cidx = c.fwork.get(cidx).copied().ok_or(NumericError::Overflow)?;
        let col_start = c.lp.get(cidx).copied().ok_or(NumericError::Overflow)?;
        if col_start > tmp {
            return Err(NumericError::Overflow);
        }
        for j in col_start..tmp {
            let dest = c.li.get(j).copied().ok_or(NumericError::Overflow)?;
            let l_value = c.lx.get(j).copied().ok_or(NumericError::Overflow)?;
            let entry = c.fwork.get_mut(dest).ok_or(NumericError::Overflow)?;
            *entry -= l_value * y_cidx;
        }
        *c.li.get_mut(tmp).ok_or(NumericError::Overflow)? = k;
        let dinv = c.dinv.get(cidx).copied().ok_or(NumericError::Overflow)?;
        let l_value = y_cidx * dinv;
        *c.lx.get_mut(tmp).ok_or(NumericError::Overflow)? = l_value;
        let pivot = c.d.get_mut(k).ok_or(NumericError::Overflow)?;
        *pivot -= y_cidx * l_value;
        let next = tmp.checked_add(1).ok_or(NumericError::Overflow)?;
        *c.next_space.get_mut(cidx).ok_or(NumericError::Overflow)? =
            i64::try_from(next).map_err(|_| NumericError::Overflow)?;
        *c.fwork.get_mut(cidx).ok_or(NumericError::Overflow)? = 0.0;
        *c.bwork.get_mut(cidx).ok_or(NumericError::Overflow)? = 0;
    }
    let pivot = c.d.get(k).copied().ok_or(NumericError::Overflow)?;
    // C rejects a zero pivot. Negative zero compares equal to zero.
    if pivot == 0.0 {
        return Err(NumericError::ZeroPivot { pivot: k });
    }
    if pivot > 0.0 {
        positive = positive.checked_add(1).ok_or(NumericError::Overflow)?;
    }
    *c.dinv.get_mut(k).ok_or(NumericError::Overflow)? = 1.0 / pivot;
    Ok(positive)
}
