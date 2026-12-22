// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! QDLDL 0.1.8 with the pinned C elimination and arithmetic order.
//!
//! No permutation is applied. See `CONTRACT.md` for array sizes and limits.
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{CscMatrix, Triangle, qdldl};
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
//! let symbolic = qdldl::etree(&a)?;
//! let f = qdldl::factor(&a, &symbolic)?;
//! let mut x = [4.0];
//! qdldl::solve(&f.lp, &f.li, &f.lx, &f.dinv, &mut x)?;
//! assert_eq!(x, [2.0]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```
use crate::{CscMatrix, Triangle};

/// Checked failures, with C codes and partial arrays where C defines them.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert!(matches!(osqp::qdldl::lsolve(&[], &[], &[], &mut []),
///     Err(osqp::qdldl::Error::Shape { .. })));
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A shape or pattern is invalid; no output has been changed.
    #[error("QDLDL shape error: {detail}; supply matching validated arrays")]
    Shape {
        /// The array or invariant that failed.
        detail: &'static str,
    },
    /// C etree returned a negative code. Partial arrays use zeroed storage.
    #[error(
        "QDLDL_etree returned C code {code}; supply nonempty upper columns with a representable L count"
    )]
    Tree {
        /// -1 for an empty column; -2 for count overflow.
        code: i64,
        /// Arrays at the point of failure; these cannot be used by factor.
        partial: Box<Symbolic>,
    },
    /// C factor returned -1 at a zero pivot, including negative zero.
    #[error(
        "QDLDL_factor returned C code {code} at pivot {pivot}; supply a matrix with nonzero pivots"
    )]
    ZeroPivot {
        /// C's -1 failure return.
        code: i64,
        /// The zero-based pivot index.
        pivot: usize,
        /// Partly filled arrays, for diagnosis rather than solving.
        partial: Box<Factor>,
    },
    /// C factor reads element zero even for an empty input.
    #[error("QDLDL_factor has no empty-input contract; supply at least one column")]
    Empty,
}

const OUTSIDE: &str = "index is outside the checked array";
const NO_FIT: &str = "count does not fit in an index";

fn shape(detail: &'static str) -> Error {
    Error::Shape { detail }
}

// Build the error only when an index fails. Building it on every access slows factor and solve.
fn at<T>(items: &[T], index: usize) -> Result<&T, Error> {
    items.get(index).ok_or_else(|| shape(OUTSIDE))
}

fn at_mut<T>(items: &mut [T], index: usize) -> Result<&mut T, Error> {
    items.get_mut(index).ok_or_else(|| shape(OUTSIDE))
}

fn add(value: usize, extra: usize) -> Result<usize, Error> {
    value.checked_add(extra).ok_or_else(|| shape(NO_FIT))
}

fn slice_at<T>(items: &[T], start: usize, end: usize) -> Result<&[T], Error> {
    items.get(start..end).ok_or_else(|| shape(OUTSIDE))
}

/// Immutable elimination tree, column counts, and the source CSC pattern.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, qdldl};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// let s = qdldl::etree(&a)?;
/// assert_eq!(s.parents(), &[None]);
/// assert_eq!(s.counts(), &[0]);
/// assert_eq!(s.nnz(), 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Symbolic {
    counts: Vec<usize>,
    parents: Vec<Option<usize>>,
    nnz: usize,
    col_ptr: Vec<usize>,
    row_idx: Vec<usize>,
    valid: bool,
}

impl Symbolic {
    /// L entries per column, excluding the implicit unit diagonal.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// let a = osqp::CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], osqp::Triangle::Upper)?;
    /// assert_eq!(osqp::qdldl::etree(&a)?.counts(), &[0]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn counts(&self) -> &[usize] {
        &self.counts
    }

    /// Parent indices, with `None` for C's -1 root marker.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// let a = osqp::CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], osqp::Triangle::Upper)?;
    /// assert_eq!(osqp::qdldl::etree(&a)?.parents(), &[None]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn parents(&self) -> &[Option<usize>] {
        &self.parents
    }

    /// Total entries in the strict lower triangle of L.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// let a = osqp::CscMatrix::from_triplets(0, 0, &[], osqp::Triangle::Upper)?;
    /// assert_eq!(osqp::qdldl::etree(&a)?.nnz(), 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn nnz(&self) -> usize {
        self.nnz
    }
}

/// Factor arrays in C order. Only a successful factor is valid for solves.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, qdldl};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, -2.0)], Triangle::Upper)?;
/// let f = qdldl::factor(&a, &qdldl::etree(&a)?)?;
/// assert_eq!(f.d, [-2.0]);
/// assert_eq!(f.positive_pivots, 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Factor {
    /// Column offsets, length n+1.
    pub lp: Vec<usize>,
    /// Strict lower row indices, length `symbolic.nnz()`.
    pub li: Vec<usize>,
    /// L values, with an implicit unit diagonal.
    pub lx: Vec<f64>,
    /// Diagonal pivots, length n.
    pub d: Vec<f64>,
    /// Reciprocal pivots, length n.
    pub dinv: Vec<f64>,
    /// C's nonnegative success return, including zero.
    pub positive_pivots: usize,
}

fn upper(a: &CscMatrix) -> Result<(), Error> {
    if a.triangle() != Triangle::Upper || a.rows() != a.cols() {
        return Err(shape(
            "a square matrix with the Upper storage rule is required",
        ));
    }
    Ok(())
}

fn column_bounds(pointers: &[usize], col: usize) -> Result<(usize, usize), Error> {
    let start = *at(pointers, col)?;
    let end = *at(pointers, add(col, 1)?)?;
    Ok((start, end))
}

/// Compute C's elimination tree, counts, and total strict lower entries.
/// # Errors
/// Returns a shape error, C code -1 for an empty column, or -2 on overflow.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let a = osqp::CscMatrix::from_triplets(0, 0, &[], osqp::Triangle::Upper)?;
/// assert_eq!(osqp::qdldl::etree(&a)?.nnz(), 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn etree(a: &CscMatrix) -> Result<Symbolic, Error> {
    upper(a)?;
    let n = a.cols();
    let mut s = Symbolic {
        counts: vec![0; n],
        // C's zeroed output storage is changed to -1 one column at a time.
        parents: vec![Some(0); n],
        nnz: 0,
        col_ptr: a.col_ptr().to_vec(),
        row_idx: a.row_idx().to_vec(),
        valid: false,
    };
    let mut work = vec![0; n];
    for i in 0..n {
        *at_mut(&mut work, i)? = 0;
        *at_mut(&mut s.counts, i)? = 0;
        *at_mut(&mut s.parents, i)? = None;
        let (start, end) = column_bounds(a.col_ptr(), i)?;
        if start == end {
            return Err(Error::Tree {
                code: -1,
                partial: Box::new(s),
            });
        }
    }
    for j in 0..n {
        *at_mut(&mut work, j)? = j;
        let (start, end) = column_bounds(a.col_ptr(), j)?;
        for &row in slice_at(a.row_idx(), start, end)? {
            let mut i = row;
            loop {
                if *at(&work, i)? == j {
                    break;
                }
                let parent = *at_mut(&mut s.parents, i)?.get_or_insert(j);
                let count_now = *at(&s.counts, i)?;
                let Some(next_count) = count_now.checked_add(1) else {
                    return Err(Error::Tree {
                        code: -2,
                        partial: Box::new(s),
                    });
                };
                *at_mut(&mut s.counts, i)? = next_count;
                *at_mut(&mut work, i)? = j;
                i = parent;
            }
        }
    }
    for &count in &s.counts {
        // C's index count is signed even though Rust offsets are unsigned.
        let Some(total) = s
            .nnz
            .checked_add(count)
            .filter(|&v| i64::try_from(v).is_ok())
        else {
            return Err(Error::Tree {
                code: -2,
                partial: Box::new(s),
            });
        };
        s.nnz = total;
    }
    s.valid = true;
    Ok(s)
}

struct ColumnScratch<'a> {
    markers: &'a mut [bool],
    y_idx: &'a mut [usize],
    elim: &'a mut [usize],
    next_space: &'a mut [usize],
    y: &'a mut [f64],
}

fn eliminate_column(
    k: usize,
    rows: &[usize],
    values: &[f64],
    parents: &[Option<usize>],
    f: &mut Factor,
    scratch: &mut ColumnScratch<'_>,
) -> Result<(), Error> {
    let mut nnz_y = 0_usize;
    for (&bidx, &aval) in rows.iter().zip(values) {
        if bidx == k {
            *at_mut(&mut f.d, k)? = aval;
            continue;
        }
        *at_mut(scratch.y, bidx)? = aval;
        if *at(scratch.markers, bidx)? {
            continue;
        }
        *at_mut(scratch.markers, bidx)? = true;
        *at_mut(scratch.elim, 0)? = bidx;
        let mut nnz_e = 1_usize;
        let mut next = *at(parents, bidx)?;
        while let Some(index) = next.filter(|&parent| parent < k) {
            if *at(scratch.markers, index)? {
                break;
            }
            *at_mut(scratch.markers, index)? = true;
            *at_mut(scratch.elim, nnz_e)? = index;
            nnz_e = add(nnz_e, 1)?;
            next = *at(parents, index)?;
        }
        for &index in slice_at(scratch.elim, 0, nnz_e)?.iter().rev() {
            *at_mut(scratch.y_idx, nnz_y)? = index;
            nnz_y = add(nnz_y, 1)?;
        }
    }
    for &cidx in slice_at(scratch.y_idx, 0, nnz_y)?.iter().rev() {
        let tmp = *at(scratch.next_space, cidx)?;
        let y_cidx = *at(scratch.y, cidx)?;
        let lp_c = *at(&f.lp, cidx)?;
        let l_rows = slice_at(&f.li, lp_c, tmp)?;
        let l_vals = slice_at(&f.lx, lp_c, tmp)?;
        for (&row, &l_val) in l_rows.iter().zip(l_vals) {
            *at_mut(scratch.y, row)? -= l_val * y_cidx;
        }
        *at_mut(&mut f.li, tmp)? = k;
        let l_new = y_cidx * *at(&f.dinv, cidx)?;
        *at_mut(&mut f.lx, tmp)? = l_new;
        *at_mut(&mut f.d, k)? -= y_cidx * l_new;
        *at_mut(scratch.next_space, cidx)? = add(tmp, 1)?;
        *at_mut(scratch.y, cidx)? = 0.0;
        *at_mut(scratch.markers, cidx)? = false;
    }
    Ok(())
}

/// Factor an upper matrix using symbolic data from exactly the same pattern.
/// # Errors
/// Returns shape or empty errors, or C code -1 with partial factor arrays.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, qdldl};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 0.0)], Triangle::Upper)?;
/// assert!(matches!(qdldl::factor(&a, &qdldl::etree(&a)?),
///     Err(qdldl::Error::ZeroPivot { pivot: 0, .. })));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[expect(
    clippy::many_single_char_names,
    reason = "Keep C's matrix and work array names for line-by-line parity review"
)]
pub fn factor(a: &CscMatrix, s: &Symbolic) -> Result<Factor, Error> {
    upper(a)?;
    if !s.valid || a.col_ptr() != s.col_ptr || a.row_idx() != s.row_idx {
        return Err(shape(
            "symbolic data must come from the same matrix pattern",
        ));
    }
    let n = a.cols();
    if n == 0 {
        return Err(Error::Empty);
    }
    let mut f = Factor {
        lp: vec![0; add(n, 1)?],
        li: vec![0; s.nnz],
        lx: vec![0.0; s.nnz],
        d: vec![0.0; n],
        dinv: vec![0.0; n],
        positive_pivots: 0,
    };
    let mut markers = vec![false; n];
    let work_len = n.checked_mul(3).ok_or_else(|| shape(NO_FIT))?;
    let mut iwork = vec![0; work_len];
    let (y_idx, rest) = iwork
        .split_at_mut_checked(n)
        .ok_or_else(|| shape(OUTSIDE))?;
    let (elim, next_space) = rest.split_at_mut_checked(n).ok_or_else(|| shape(OUTSIDE))?;
    let mut y = vec![0.0; n];
    let mut running = 0_usize;
    for i in 0..n {
        let next = add(running, *at(&s.counts, i)?)?;
        *at_mut(&mut f.lp, add(i, 1)?)? = next;
        *at_mut(&mut markers, i)? = false;
        *at_mut(&mut y, i)? = 0.0;
        *at_mut(&mut f.d, i)? = 0.0;
        *at_mut(next_space, i)? = *at(&f.lp, i)?;
        running = next;
    }
    *at_mut(&mut f.d, 0)? = *at(a.values(), 0)?;
    if *at(&f.d, 0)? == 0.0 {
        return Err(Error::ZeroPivot {
            code: -1,
            pivot: 0,
            partial: Box::new(f),
        });
    }
    if *at(&f.d, 0)? > 0.0 {
        f.positive_pivots = add(f.positive_pivots, 1)?;
    }
    *at_mut(&mut f.dinv, 0)? = 1.0 / *at(&f.d, 0)?;
    let mut scratch = ColumnScratch {
        markers: &mut markers,
        y_idx,
        elim,
        next_space,
        y: &mut y,
    };
    for k in 1..n {
        let (start, end) = column_bounds(a.col_ptr(), k)?;
        let rows = slice_at(a.row_idx(), start, end)?;
        let values = slice_at(a.values(), start, end)?;
        eliminate_column(k, rows, values, &s.parents, &mut f, &mut scratch)?;
        if *at(&f.d, k)? == 0.0 {
            return Err(Error::ZeroPivot {
                code: -1,
                pivot: k,
                partial: Box::new(f),
            });
        }
        if *at(&f.d, k)? > 0.0 {
            f.positive_pivots = add(f.positive_pivots, 1)?;
        }
        *at_mut(&mut f.dinv, k)? = 1.0 / *at(&f.d, k)?;
    }
    Ok(f)
}

fn lower(lp: &[usize], li: &[usize], lx: &[f64], n: usize) -> Result<(), Error> {
    if n.checked_add(1) != Some(lp.len())
        || li.len() != lx.len()
        || lp.first() != Some(&0)
        || lp.last() != Some(&li.len())
        || lp.windows(2).any(|window| match window {
            [start, end] => start > end,
            _ => true,
        })
    {
        return Err(shape("L pointers and value lengths differ"));
    }
    for (col, window) in lp.windows(2).enumerate() {
        let (start, end) = match window {
            [start, end] => (*start, *end),
            _ => return Err(shape("L pointers and value lengths differ")),
        };
        let rows = li
            .get(start..end)
            .ok_or_else(|| shape("L pointers and value lengths differ"))?;
        if rows.iter().any(|&r| r <= col || r >= n)
            || rows.windows(2).any(|pair| match pair {
                [left, right] => left >= right,
                _ => false,
            })
        {
            return Err(shape(
                "L rows must be sorted, unique, and strictly below the diagonal",
            ));
        }
    }
    Ok(())
}

// The two triangular loops need `lp.len() == x.len() + 1` and a factor that
// `lower` accepts. A violation panics on a slice bound; it cannot corrupt memory.
fn forward(lp: &[usize], li: &[usize], lx: &[f64], x: &mut [f64]) {
    for (i, window) in lp.windows(2).enumerate() {
        #[expect(
            clippy::indexing_slicing,
            reason = "The caller holds a factor whose ranges are inside L and whose rows are inside x"
        )]
        {
            let range = window[0]..window[1];
            let val = x[i];
            for (&row, &l_val) in li[range.clone()].iter().zip(&lx[range]) {
                x[row] -= l_val * val;
            }
        }
    }
}

fn backward(lp: &[usize], li: &[usize], lx: &[f64], x: &mut [f64]) {
    for (i, window) in lp.windows(2).enumerate().rev() {
        #[expect(
            clippy::indexing_slicing,
            reason = "The caller holds a factor whose ranges are inside L and whose rows are inside x"
        )]
        {
            let range = window[0]..window[1];
            let mut val = x[i];
            let (rows, remaining_rows) = li[range.clone()].as_chunks::<4>();
            let (values, remaining_values) = lx[range].as_chunks::<4>();
            for (row, l_val) in rows.iter().zip(values) {
                val -= l_val[0] * x[row[0]];
                val -= l_val[1] * x[row[1]];
                val -= l_val[2] * x[row[2]];
                val -= l_val[3] * x[row[3]];
            }
            for (&row, &l_val) in remaining_rows.iter().zip(remaining_values) {
                val -= l_val * x[row];
            }
            x[i] = val;
        }
    }
}

/// `solve` without the checks of L, for a factor that this crate computed.
///
/// The numeric factor writes sorted rows strictly below the diagonal, so the
/// ADMM loop does not read the whole of L a second time on every step.
/// `lp` has one entry more than `x`, and `dinv` has the length of `x`.
pub(crate) fn solve_factored(lp: &[usize], li: &[usize], lx: &[f64], dinv: &[f64], x: &mut [f64]) {
    forward(lp, li, lx, x);
    for (slot, &scale) in x.iter_mut().zip(dinv) {
        *slot *= scale;
    }
    backward(lp, li, lx, x);
}

/// Solve (I+L)x=b in place, with C's column order.
/// # Errors
/// Returns a shape error before changing x if any L array is invalid.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let mut x = [2.0, 3.0];
/// osqp::qdldl::lsolve(&[0, 1, 1], &[1], &[0.5], &mut x)?;
/// assert_eq!(x, [2.0, 2.0]);
/// # Ok::<(), osqp::qdldl::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn lsolve(lp: &[usize], li: &[usize], lx: &[f64], x: &mut [f64]) -> Result<(), Error> {
    lower(lp, li, lx, x.len())?;
    forward(lp, li, lx, x);
    Ok(())
}

/// Solve (I+L)'x=b in place, with C's reversed column order.
/// # Errors
/// Returns a shape error before changing x if any L array is invalid.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let mut x = [2.0, 4.0];
/// osqp::qdldl::ltsolve(&[0, 1, 1], &[1], &[0.5], &mut x)?;
/// assert_eq!(x, [0.0, 4.0]);
/// # Ok::<(), osqp::qdldl::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn ltsolve(lp: &[usize], li: &[usize], lx: &[f64], x: &mut [f64]) -> Result<(), Error> {
    lower(lp, li, lx, x.len())?;
    backward(lp, li, lx, x);
    Ok(())
}

/// Solve Ax=b through forward solve, reciprocal D, and transpose solve.
/// # Errors
/// Returns a shape error before changing x if any array length or row fails.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let mut x = [4.0];
/// osqp::qdldl::solve(&[0, 0], &[], &[], &[0.5], &mut x)?;
/// assert_eq!(x, [2.0]);
/// # Ok::<(), osqp::qdldl::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn solve(
    lp: &[usize],
    li: &[usize],
    lx: &[f64],
    dinv: &[f64],
    x: &mut [f64],
) -> Result<(), Error> {
    lower(lp, li, lx, x.len())?;
    if dinv.len() != x.len() {
        return Err(shape("Dinv length must equal the right-hand side length"));
    }
    solve_factored(lp, li, lx, dinv, x);
    Ok(())
}
