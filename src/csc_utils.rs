// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! CSC helpers in OSQP's stored order. See the KKT section of the contract.
//!
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{CscMatrix, Triangle, csc_utils};
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
//! assert!(csc_utils::csc_is_eq(&a, &csc_utils::csc_copy(&a), 0.0));
//! # Ok::<(), osqp::Error>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```
use crate::{CscMatrix, Error, Triangle};

fn ends(window: &[usize]) -> Result<(usize, usize), Error> {
    match window {
        [start, end] => Ok((*start, *end)),
        _ => Err(Error::ColumnPointers),
    }
}

/// Compare columns, pointers, indices, and absolute value differences as C does.
/// The row dimension is not compared. A NaN tolerance follows C comparisons.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// assert!(csc_utils::csc_is_eq(&a, &a, 0.0));
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn csc_is_eq(a: &CscMatrix, b: &CscMatrix, tolerance: f64) -> bool {
    if a.cols() != b.cols() {
        return false;
    }
    // C compares only the column end. Both matrices start the next column there.
    for (a_window, b_window) in a.col_ptr().windows(2).zip(b.col_ptr().windows(2)) {
        let (Ok((a_start, a_end)), Ok((_, b_end))) = (ends(a_window), ends(b_window)) else {
            return false;
        };
        if a_end != b_end {
            return false;
        }
        let (Some(a_rows), Some(b_rows), Some(a_vals), Some(b_vals)) = (
            a.row_idx().get(a_start..a_end),
            b.row_idx().get(a_start..a_end),
            a.values().get(a_start..a_end),
            b.values().get(a_start..a_end),
        ) else {
            return false;
        };
        for ((&a_row, &a_val), (&b_row, &b_val)) in
            a_rows.iter().zip(a_vals).zip(b_rows.iter().zip(b_vals))
        {
            let difference = a_val - b_val;
            let absolute = if difference < 0.0 {
                -difference
            } else {
                difference
            };
            if a_row != b_row || absolute > tolerance {
                return false;
            }
        }
    }
    true
}

/// Convert column counts into pointers and overwrite counts with start offsets.
/// # Errors
/// Returns an error for a wrong pointer length or an overflowing total, before mutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let mut p = [0; 3]; let mut counts = [2, 1];
/// assert_eq!(osqp::csc_utils::csc_cumsum(&mut p, &mut counts)?, 3);
/// assert_eq!(p, [0, 2, 3]); assert_eq!(counts, [0, 2]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_cumsum(p: &mut [usize], counts: &mut [usize]) -> Result<usize, Error> {
    if counts.len().checked_add(1) != Some(p.len()) {
        return Err(Error::ColumnPointers);
    }
    let mut total = 0_usize;
    for &count in counts.iter() {
        total = total.checked_add(count).ok_or(Error::ColumnPointers)?;
    }
    // The total above fits, so these same additions fit.
    let mut nz = 0_usize;
    for (slot, count) in p.iter_mut().zip(counts.iter_mut()) {
        *slot = nz;
        nz = nz.checked_add(*count).ok_or(Error::ColumnPointers)?;
        *count = *slot;
    }
    *p.last_mut().ok_or(Error::ColumnPointers)? = nz;
    Ok(total)
}

/// Select nonzero mask rows, with C's row renumbering and stored value bits.
/// # Errors
/// Returns a shape error for a wrong mask length.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, -0.0)], Triangle::Full)?;
/// assert_eq!(csc_utils::csc_submatrix_byrows(&a, &[0])?.rows(), 0);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_submatrix_byrows(a: &CscMatrix, mask: &[i64]) -> Result<CscMatrix, Error> {
    if mask.len() != a.rows() {
        return Err(Error::Shape {
            detail: "row mask length must equal the matrix row count",
        });
    }
    let mut mapping = vec![0; a.rows()];
    let mut rows = 0_usize;
    for (slot, &selected) in mapping.iter_mut().zip(mask) {
        if selected != 0 {
            *slot = rows;
            rows = rows.checked_add(1).ok_or(Error::IndexCount)?;
        }
    }
    let mut nz = 0_usize;
    for &row in a.row_idx() {
        if *mask.get(row).ok_or(Error::IndexRange)? != 0 {
            nz = nz.checked_add(1).ok_or(Error::IndexCount)?;
        }
    }
    let mut pointers = Vec::with_capacity(a.cols().checked_add(1).ok_or(Error::ColumnPointers)?);
    let mut indices = Vec::with_capacity(nz);
    let mut values = Vec::with_capacity(nz);
    let mut row_tail = a.row_idx();
    let mut val_tail = a.values();
    for window in a.col_ptr().windows(2) {
        let (start, end) = ends(window)?;
        let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
        let (col_rows, next_rows) = row_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        let (col_vals, next_vals) = val_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        pointers.push(values.len());
        for (&row, &value) in col_rows.iter().zip(col_vals) {
            if *mask.get(row).ok_or(Error::IndexRange)? != 0 {
                indices.push(*mapping.get(row).ok_or(Error::IndexRange)?);
                values.push(value);
            }
        }
        row_tail = next_rows;
        val_tail = next_vals;
    }
    pointers.push(values.len());
    CscMatrix::new(rows, a.cols(), pointers, indices, values, Triangle::Full)
}

/// Extract one diagonal value per column, using positive zero for absent entries.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(1, 1, &[], Triangle::Upper)?;
/// assert_eq!(csc_utils::csc_extract_diag(&a)[0].to_bits(), 0);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn csc_extract_diag(a: &CscMatrix) -> Vec<f64> {
    let mut diagonal = vec![0.0; a.cols()];
    let mut row_tail = a.row_idx();
    let mut val_tail = a.values();
    for (col, (window, slot)) in a.col_ptr().windows(2).zip(diagonal.iter_mut()).enumerate() {
        let Ok((start, end)) = ends(window) else {
            break;
        };
        let Some(count) = end.checked_sub(start) else {
            break;
        };
        let Some((col_rows, next_rows)) = row_tail.split_at_checked(count) else {
            break;
        };
        let Some((col_vals, next_vals)) = val_tail.split_at_checked(count) else {
            break;
        };
        for (&row, &value) in col_rows.iter().zip(col_vals) {
            if row == col {
                *slot = value;
            }
        }
        row_tail = next_rows;
        val_tail = next_vals;
    }
    diagonal
}

/// Invert a permutation; none denotes C's null identity permutation.
/// # Errors
/// Returns a shape, index, or entry-order error for an invalid permutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::csc_utils::csc_pinv(Some(&[2, 0, 1]), 3)?, Some(vec![1, 2, 0]));
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_pinv(permutation: Option<&[usize]>, n: usize) -> Result<Option<Vec<usize>>, Error> {
    let Some(permutation) = permutation else {
        return Ok(None);
    };
    if permutation.len() != n {
        return Err(Error::Shape {
            detail: "permutation length must equal the matrix order",
        });
    }
    let mut inverse = vec![usize::MAX; n];
    for (k, &index) in permutation.iter().enumerate() {
        let Some(slot) = inverse.get_mut(index) else {
            return Err(Error::IndexRange);
        };
        if *slot != usize::MAX {
            return Err(Error::EntryOrder);
        }
        *slot = k;
    }
    Ok(Some(inverse))
}

/// A symmetric permutation with C's raw order and a sorted validated pattern.
/// Column pointers are shared by both layouts; the pattern values are zero.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// let result = csc_utils::csc_symperm(&a, None)?;
/// assert_eq!(result.pattern.col_ptr(), &[0]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct SymmetricPermutation {
    /// Sorted zero-valued pattern; raw columns have the same pointer array.
    pub pattern: CscMatrix,
    /// Row indices in C's unsorted fill order.
    pub row_idx: Vec<usize>,
    /// Values in the raw fill order.
    pub values: Vec<f64>,
    /// Raw destination for each source entry, or none for a skipped lower entry.
    pub mapping: Vec<Option<usize>>,
}

fn locate(inverse: Option<&[usize]>, index: usize) -> Result<usize, Error> {
    match inverse {
        Some(permutation) => permutation.get(index).copied().ok_or(Error::IndexRange),
        None => Ok(index),
    }
}

/// Count the entries of each permuted upper column.
/// Return the column pointers and the first free slot of each column.
pub(crate) fn permuted_pointers(
    col_ptr: &[usize],
    row_idx: &[usize],
    inverse: Option<&[usize]>,
) -> Result<(Vec<usize>, Vec<usize>), Error> {
    let cols = col_ptr.len().checked_sub(1).ok_or(Error::ColumnPointers)?;
    let mut counts = vec![0_usize; cols];
    let mut row_tail = row_idx;
    for (j, window) in col_ptr.windows(2).enumerate() {
        let (start, end) = ends(window)?;
        let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
        let (col_rows, next_rows) = row_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        let j2 = locate(inverse, j)?;
        for &i in col_rows {
            if i > j {
                continue;
            }
            let dest = locate(inverse, i)?.max(j2);
            let slot = counts.get_mut(dest).ok_or(Error::IndexRange)?;
            *slot = slot.checked_add(1).ok_or(Error::IndexCount)?;
        }
        row_tail = next_rows;
    }
    let mut pointers = vec![0; col_ptr.len()];
    csc_cumsum(&mut pointers, &mut counts)?;
    Ok((pointers, counts))
}

/// Visit each stored entry in order with its slot and row in the permuted matrix.
/// An entry below the diagonal has no slot. `next` is the second result of
/// `permuted_pointers`.
pub(crate) fn permuted_fill(
    col_ptr: &[usize],
    row_idx: &[usize],
    inverse: Option<&[usize]>,
    mut next: Vec<usize>,
    mut visit: impl FnMut(Option<(usize, usize)>) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut row_tail = row_idx;
    for (j, window) in col_ptr.windows(2).enumerate() {
        let (start, end) = ends(window)?;
        let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
        let (col_rows, next_rows) = row_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        let j2 = locate(inverse, j)?;
        for &i in col_rows {
            if i > j {
                visit(None)?;
                continue;
            }
            let i2 = locate(inverse, i)?;
            let slot = next.get_mut(i2.max(j2)).ok_or(Error::IndexRange)?;
            let dest = *slot;
            *slot = dest.checked_add(1).ok_or(Error::IndexCount)?;
            visit(Some((dest, i2.min(j2))))?;
        }
        row_tail = next_rows;
    }
    Ok(())
}

/// Permute the upper triangle, counting and filling columns in C's order.
/// # Errors
/// Returns an error for a nonsquare matrix or invalid inverse permutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// assert_eq!(csc_utils::csc_symperm(&a, None)?.mapping, [Some(0)]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_symperm(
    a: &CscMatrix,
    inverse: Option<&[usize]>,
) -> Result<SymmetricPermutation, Error> {
    if a.rows() != a.cols() {
        return Err(Error::Shape {
            detail: "symmetric permutation needs a square matrix",
        });
    }
    csc_pinv(inverse, a.cols())?;
    let (pointers, counts) = permuted_pointers(a.col_ptr(), a.row_idx(), inverse)?;
    let nz = *pointers.last().ok_or(Error::ColumnPointers)?;
    let mut row_idx = vec![0; nz];
    let mut values = vec![0.0; nz];
    let mut mapping = vec![None; a.values().len()];
    let mut sources = a.values().iter().zip(&mut mapping);
    permuted_fill(a.col_ptr(), a.row_idx(), inverse, counts, |placed| {
        let (&value, mapped) = sources.next().ok_or(Error::ColumnPointers)?;
        if let Some((dest, row)) = placed {
            *row_idx.get_mut(dest).ok_or(Error::IndexRange)? = row;
            *values.get_mut(dest).ok_or(Error::IndexRange)? = value;
            *mapped = Some(dest);
        }
        Ok(())
    })?;
    // C's order can be unsorted. Validate a separate pattern without moving raw entries.
    let mut sorted_rows = row_idx.clone();
    let mut cursor = 0_usize;
    for window in pointers.windows(2) {
        let (_, end) = ends(window)?;
        sorted_rows
            .get_mut(cursor..end)
            .ok_or(Error::ColumnPointers)?
            .sort_unstable();
        cursor = end;
    }
    let pattern = CscMatrix::new(
        a.cols(),
        a.cols(),
        pointers,
        sorted_rows,
        vec![0.0; nz],
        Triangle::Upper,
    )?;
    Ok(SymmetricPermutation {
        pattern,
        row_idx,
        values,
        mapping,
    })
}

/// Copy a validated matrix without changing value bits.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, -0.0)], Triangle::Upper)?;
/// let bits: Vec<u64> = csc_utils::csc_copy(&a)
///     .values()
///     .iter()
///     .map(|value| value.to_bits())
///     .collect();
/// assert_eq!(bits, [(-0.0_f64).to_bits()]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn csc_copy(a: &CscMatrix) -> CscMatrix {
    a.clone()
}

/// Expand stored entries into dense column-major storage with positive zeros.
/// # Errors
/// Returns a shape error if the dense storage size is too large.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// assert!(csc_utils::csc_to_dns(&a)?.is_empty());
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_to_dns(a: &CscMatrix) -> Result<Vec<f64>, Error> {
    let size = a.rows().checked_mul(a.cols()).ok_or(Error::Shape {
        detail: "dense matrix size is too large",
    })?;
    let mut dense = Vec::new();
    dense.try_reserve_exact(size).map_err(|_| Error::Shape {
        detail: "dense matrix size is too large",
    })?;
    dense.resize(size, 0.0);
    let mut col = 0_usize;
    let mut row_tail = a.row_idx();
    let mut val_tail = a.values();
    for window in a.col_ptr().windows(2) {
        let (start, end) = ends(window)?;
        let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
        let (col_rows, next_rows) = row_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        let (col_vals, next_vals) = val_tail
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        for (&row, &value) in col_rows.iter().zip(col_vals) {
            let offset = col
                .checked_mul(a.rows())
                .and_then(|base| base.checked_add(row))
                .ok_or(Error::Shape {
                    detail: "dense matrix size is too large",
                })?;
            *dense.get_mut(offset).ok_or(Error::IndexRange)? = value;
        }
        row_tail = next_rows;
        val_tail = next_vals;
        col = col.checked_add(1).ok_or(Error::IndexCount)?;
    }
    Ok(dense)
}

/// Keep an owned matrix on success; drop it on failure, as C's cleanup helper does.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_utils};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// assert!(csc_utils::csc_done(a, false).is_none());
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[must_use]
pub fn csc_done(matrix: CscMatrix, success: bool) -> Option<CscMatrix> {
    if success { Some(matrix) } else { None }
}
