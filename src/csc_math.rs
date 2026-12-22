// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! Sparse kernels from OSQP 1.0.0, in stored column and row order.
//!
//! The matrix supplies a validated pattern. Values are separate so that
//! nonfinite intermediate results do not weaken problem data validation.
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{CscMatrix, Triangle, csc_math};
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Full)?;
//! let mut y = [1.0];
//! csc_math::matrix_axpy(&a, a.values(), &[3.0], &mut y, 1.0, 1.0)?;
//! assert_eq!(y, [7.0]);
//! # Ok::<(), osqp::Error>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```
use crate::{
    CscMatrix, Error, Triangle,
    vector::{c_abs, c_max, length},
};

/// Set each vector entry to the scalar.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// osqp::csc_math::vec_set_scalar(&mut [1.0], 0.0);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn vec_set_scalar(out: &mut [f64], scalar: f64) {
    out.fill(scalar);
}

fn values_length(a: &CscMatrix, values: &[f64]) -> Result<(), Error> {
    length(values.len(), a.row_idx().len())
}

// CscMatrix stores monotone column pointers that end at the entry count.
// A failed split returns a column-pointer error.
fn column_count(window: &[usize], start: usize) -> Result<(usize, usize), Error> {
    let end = match window {
        [_, end] => *end,
        _ => return Err(Error::ColumnPointers),
    };
    let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
    Ok((end, count))
}

#[inline]
fn walk_columns(
    pointers: &[usize],
    mut rows: &[usize],
    mut values: &[f64],
    mut body: impl FnMut(usize, &[usize], &[f64]) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut start = 0usize;
    for (col, window) in pointers.windows(2).enumerate() {
        let (end, count) = column_count(window, start)?;
        let (col_rows, row_tail) = rows.split_at_checked(count).ok_or(Error::ColumnPointers)?;
        let (col_vals, val_tail) = values
            .split_at_checked(count)
            .ok_or(Error::ColumnPointers)?;
        body(col, col_rows, col_vals)?;
        rows = row_tail;
        values = val_tail;
        start = end;
    }
    Ok(())
}

#[inline]
fn walk_columns_mut(
    pointers: &[usize],
    mut rows: &[usize],
    mut values: &mut [f64],
    mut body: impl FnMut(usize, &[usize], &mut [f64]) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut start = 0usize;
    for (col, window) in pointers.windows(2).enumerate() {
        let (end, count) = column_count(window, start)?;
        let (col_rows, row_tail) = rows.split_at_checked(count).ok_or(Error::ColumnPointers)?;
        let (col_vals, val_tail) = values
            .split_at_mut_checked(count)
            .ok_or(Error::ColumnPointers)?;
        body(col, col_rows, col_vals)?;
        rows = row_tail;
        values = val_tail;
        start = end;
    }
    Ok(())
}

#[inline]
#[expect(
    clippy::float_cmp,
    reason = "C has exact alpha branches for one and minus one"
)]
fn axpy_entry(slot: &mut f64, alpha: f64, value: f64, factor: f64) {
    // C keeps a separate product for alpha -1, 1, and every other value.
    if alpha == -1.0 {
        *slot -= value * factor;
    } else if alpha == 1.0 {
        *slot += value * factor;
    } else {
        *slot += alpha * value * factor;
    }
}

/// Replace all values, or the indexed subset in the supplied order.
/// # Errors
/// Returns shape or index errors before any value changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Full)?;
/// csc_math::csc_update_values(&a, &mut [2.0], &[3.0], None)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_update_values(
    a: &CscMatrix,
    values: &mut [f64],
    new: &[f64],
    indices: Option<&[usize]>,
) -> Result<(), Error> {
    values_length(a, values)?;
    if let Some(indices) = indices {
        length(indices.len(), new.len())?;
        if indices.iter().any(|&index| index >= values.len()) {
            return Err(Error::IndexRange);
        }
        for (&index, &value) in indices.iter().zip(new) {
            let slot = values.get_mut(index).ok_or(Error::IndexRange)?;
            *slot = value;
        }
    } else {
        length(new.len(), values.len())?;
        values.copy_from_slice(new);
    }
    Ok(())
}

/// Multiply stored values by a scalar.
/// # Errors
/// Returns a shape error if the value count differs.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_scale(&a, &mut [], 2.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_scale(a: &CscMatrix, values: &mut [f64], scalar: f64) -> Result<(), Error> {
    values_length(a, values)?;
    for v in values {
        *v *= scalar;
    }
    Ok(())
}

/// Multiply stored values by the diagonal entry of their row.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_lmult_diag(&a, &mut [], &[])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_lmult_diag(a: &CscMatrix, values: &mut [f64], diagonal: &[f64]) -> Result<(), Error> {
    values_length(a, values)?;
    length(diagonal.len(), a.rows())?;
    walk_columns_mut(a.col_ptr(), a.row_idx(), values, |_col, rows, vals| {
        for (slot, &row) in vals.iter_mut().zip(rows) {
            let scale = *diagonal.get(row).ok_or(Error::IndexRange)?;
            *slot *= scale;
        }
        Ok(())
    })
}

/// Multiply stored values by the diagonal entry of their column.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_rmult_diag(&a, &mut [], &[])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_rmult_diag(a: &CscMatrix, values: &mut [f64], diagonal: &[f64]) -> Result<(), Error> {
    values_length(a, values)?;
    length(diagonal.len(), a.cols())?;
    walk_columns_mut(a.col_ptr(), a.row_idx(), values, |col, _rows, vals| {
        let scale = *diagonal.get(col).ok_or(Error::IndexRange)?;
        for value in vals {
            *value *= scale;
        }
        Ok(())
    })
}

#[expect(
    clippy::float_cmp,
    reason = "C has exact beta branches for zero, one, and minus one"
)]
fn scale_y(y: &mut [f64], beta: f64) {
    if beta == 0.0 {
        y.fill(0.0);
    } else if beta == 1.0 {
    } else if beta == -1.0 {
        for v in y {
            *v = -*v;
        }
    } else {
        for v in y {
            *v *= beta;
        }
    }
}

fn product_lengths(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &[f64],
    transpose: bool,
) -> Result<(), Error> {
    values_length(a, values)?;
    length(x.len(), if transpose { a.rows() } else { a.cols() })?;
    length(y.len(), if transpose { a.cols() } else { a.rows() })
}

/// Form y = alpha*A*x + beta*y from stored entries only.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_axpy(&a, &[], &[], &mut [], 1.0, 0.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_axpy(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
    alpha: f64,
    beta: f64,
) -> Result<(), Error> {
    product_lengths(a, values, x, y, false)?;
    scale_y(y, beta);
    if values.is_empty() || alpha == 0.0 {
        return Ok(());
    }
    walk_columns(a.col_ptr(), a.row_idx(), values, |col, rows, vals| {
        let x_col = *x.get(col).ok_or(Error::IndexRange)?;
        for (&row, &value) in rows.iter().zip(vals) {
            let slot = y.get_mut(row).ok_or(Error::IndexRange)?;
            axpy_entry(slot, alpha, value, x_col);
        }
        Ok(())
    })
}

/// Form y = alpha*A'*x + beta*y from stored entries only.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_atxpy(&a, &[], &[], &mut [], 1.0, 0.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_atxpy(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
    alpha: f64,
    beta: f64,
) -> Result<(), Error> {
    product_lengths(a, values, x, y, true)?;
    scale_y(y, beta);
    if values.is_empty() || alpha == 0.0 {
        return Ok(());
    }
    walk_columns(a.col_ptr(), a.row_idx(), values, |col, rows, vals| {
        let slot = y.get_mut(col).ok_or(Error::IndexRange)?;
        for (&row, &value) in rows.iter().zip(vals) {
            let factor = *x.get(row).ok_or(Error::IndexRange)?;
            axpy_entry(slot, alpha, value, factor);
        }
        Ok(())
    })
}

/// Form a symmetric product from validated upper triangle storage.
/// # Errors
/// Returns a shape error for full storage or wrong slice lengths.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// csc_math::csc_axpy_sym_triu(&a, &[], &[], &mut [], 1.0, 0.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_axpy_sym_triu(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
    alpha: f64,
    beta: f64,
) -> Result<(), Error> {
    product_lengths(a, values, x, y, false)?;
    if a.triangle() != Triangle::Upper {
        return Err(Error::Shape {
            detail: "symmetric product needs upper triangle storage",
        });
    }
    scale_y(y, beta);
    if values.is_empty() || alpha == 0.0 {
        return Ok(());
    }
    walk_columns(a.col_ptr(), a.row_idx(), values, |col, rows, vals| {
        let x_col = *x.get(col).ok_or(Error::IndexRange)?;
        for (&row, &value) in rows.iter().zip(vals) {
            {
                let slot = y.get_mut(row).ok_or(Error::IndexRange)?;
                axpy_entry(slot, alpha, value, x_col);
            }
            if row != col {
                let factor = *x.get(row).ok_or(Error::IndexRange)?;
                let slot = y.get_mut(col).ok_or(Error::IndexRange)?;
                axpy_entry(slot, alpha, value, factor);
            }
        }
        Ok(())
    })
}

/// Form a matrix product, including mirror entries for upper storage.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// csc_math::matrix_axpy(&a, &[], &[], &mut [], 1.0, 0.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn matrix_axpy(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
    alpha: f64,
    beta: f64,
) -> Result<(), Error> {
    if a.triangle() == Triangle::Upper {
        csc_axpy_sym_triu(a, values, x, y, alpha, beta)
    } else {
        csc_axpy(a, values, x, y, alpha, beta)
    }
}

/// Form a transposed product, including mirror entries for upper storage.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::matrix_atxpy(&a, &[], &[], &mut [], 1.0, 0.0)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn matrix_atxpy(
    a: &CscMatrix,
    values: &[f64],
    x: &[f64],
    y: &mut [f64],
    alpha: f64,
    beta: f64,
) -> Result<(), Error> {
    if a.triangle() == Triangle::Upper {
        csc_axpy_sym_triu(a, values, x, y, alpha, beta)
    } else {
        csc_atxpy(a, values, x, y, alpha, beta)
    }
}

/// Compute infinity norms of stored columns, with C maximum comparisons.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_col_norm_inf(&a, &[], &mut [])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_col_norm_inf(a: &CscMatrix, values: &[f64], out: &mut [f64]) -> Result<(), Error> {
    values_length(a, values)?;
    length(out.len(), a.cols())?;
    out.fill(0.0);
    walk_columns(a.col_ptr(), a.row_idx(), values, |col, _rows, vals| {
        for &value in vals {
            let slot = out.get_mut(col).ok_or(Error::IndexRange)?;
            *slot = c_max(c_abs(value), *slot);
        }
        Ok(())
    })
}

/// Compute infinity norms of stored rows, with C maximum comparisons.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// csc_math::csc_row_norm_inf(&a, &[], &mut [])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn csc_row_norm_inf(a: &CscMatrix, values: &[f64], out: &mut [f64]) -> Result<(), Error> {
    values_length(a, values)?;
    length(out.len(), a.rows())?;
    out.fill(0.0);
    walk_columns(a.col_ptr(), a.row_idx(), values, |_col, rows, vals| {
        for (&row, &value) in rows.iter().zip(vals) {
            let slot = out.get_mut(row).ok_or(Error::IndexRange)?;
            *slot = c_max(c_abs(value), *slot);
        }
        Ok(())
    })
}

/// Compute row norms, with mirror entries for upper storage.
/// # Errors
/// Returns a shape error before output changes.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// csc_math::matrix_row_norm_inf(&a, &[], &mut [])?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn matrix_row_norm_inf(a: &CscMatrix, values: &[f64], out: &mut [f64]) -> Result<(), Error> {
    if a.triangle() != Triangle::Upper {
        return csc_row_norm_inf(a, values, out);
    }
    values_length(a, values)?;
    length(out.len(), a.rows())?;
    out.fill(0.0);
    // matrix.c selects csc_row_norm_inf_sym_triu for this storage rule.
    walk_columns(a.col_ptr(), a.row_idx(), values, |col, rows, vals| {
        for (&row, &value) in rows.iter().zip(vals) {
            let absolute = c_abs(value);
            {
                let slot = out.get_mut(col).ok_or(Error::IndexRange)?;
                *slot = c_max(absolute, *slot);
            }
            if row != col {
                let slot = out.get_mut(row).ok_or(Error::IndexRange)?;
                *slot = c_max(absolute, *slot);
            }
        }
        Ok(())
    })
}

/// Select nonzero mask rows. Return a zero-valued pattern and separate values.
/// # Errors
/// Returns a shape error for upper storage or a wrong slice length.
/// An index count that does not fit returns an overflow error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, csc_math};
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// let (pattern, values) = csc_math::matrix_submatrix_byrows(&a, &[], &[])?;
/// assert_eq!(pattern.rows(), 0); assert!(values.is_empty());
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn matrix_submatrix_byrows(
    a: &CscMatrix,
    values: &[f64],
    mask: &[i64],
) -> Result<(CscMatrix, Vec<f64>), Error> {
    values_length(a, values)?;
    length(mask.len(), a.rows())?;
    if a.triangle() != Triangle::Full {
        return Err(Error::Shape {
            detail: "row selection needs full matrix storage",
        });
    }
    let mut mapping = vec![0; a.rows()];
    let mut selected_rows = 0usize;
    for (slot, &flag) in mapping.iter_mut().zip(mask) {
        if flag != 0 {
            *slot = selected_rows;
            selected_rows = selected_rows.checked_add(1).ok_or(Error::IndexCount)?;
        }
    }
    // The stored pointer vector already has one slot past the last column.
    let mut pointers = Vec::with_capacity(a.col_ptr().len());
    let mut indices = Vec::new();
    let mut selected = Vec::new();
    walk_columns(a.col_ptr(), a.row_idx(), values, |_col, rows, vals| {
        pointers.push(selected.len());
        for (&row, &value) in rows.iter().zip(vals) {
            let flag = *mask.get(row).ok_or(Error::IndexRange)?;
            if flag != 0 {
                let mapped = *mapping.get(row).ok_or(Error::IndexRange)?;
                indices.push(mapped);
                selected.push(value);
            }
        }
        Ok(())
    })?;
    pointers.push(selected.len());
    let pattern = CscMatrix::new(
        selected_rows,
        a.cols(),
        pointers,
        indices,
        vec![0.0; selected.len()],
        Triangle::Full,
    )?;
    Ok((pattern, selected))
}

// These wrappers in matrix.c call the CSC function without another branch.
pub use csc_col_norm_inf as matrix_col_norm_inf;
pub use csc_lmult_diag as matrix_lmult_diag;
pub use csc_rmult_diag as matrix_rmult_diag;
pub use csc_scale as matrix_mult_scalar;
pub use csc_update_values as matrix_update_values;
