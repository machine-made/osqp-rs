// SPDX-License-Identifier: Apache-2.0
use std::sync::Arc;

use crate::Error;

/// A zero-based row, column, and value, in column then row order.
///
/// ```
/// let entry: osqp::Triplet = (0, 1, -0.0);
/// assert_eq!(entry.2.to_bits(), (-0.0_f64).to_bits());
/// ```
pub type Triplet = (usize, usize, f64);

/// Storage rule for matrix entries.
///
/// ```
/// use osqp::{CscMatrix, Triangle};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// assert_eq!(p.triangle(), Triangle::Upper);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Triangle {
    /// All rows can be stored, as in A.
    Full,
    /// Only row <= column can be stored in a square P.
    Upper,
}

/// Owned, validated compressed sparse columns. Stored zeros are retained.
///
/// ```
/// use osqp::{CscMatrix, Triangle};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// assert_eq!(p.col_ptr(), &[0, 1]);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CscMatrix {
    rows: usize,
    cols: usize,
    // A clone shares the pattern, which no method changes.
    col_ptr: Arc<Vec<usize>>,
    row_idx: Arc<Vec<usize>>,
    values: Vec<f64>,
    triangle: Triangle,
}

// A later pointer must not precede the previous one.
// A short window counts as a decrease, as in the checker.
#[inline]
fn column_pointers_decrease(col_ptr: &[usize]) -> bool {
    col_ptr.windows(2).any(|window| match window {
        [start, end] => start > end,
        _ => true,
    })
}

/// Reject NaN and infinite matrix values.
pub(crate) fn check_finite(values: &[f64]) -> Result<(), Error> {
    if values.iter().any(|value| !value.is_finite()) {
        return Err(Error::NonFinite { field: "matrix" });
    }
    Ok(())
}

fn check_pattern(
    rows: usize,
    cols: usize,
    col_ptr: &[usize],
    row_idx: &[usize],
    triangle: Triangle,
) -> Result<(), Error> {
    if triangle == Triangle::Upper && rows != cols {
        return Err(Error::Shape {
            detail: "P is not square",
        });
    }
    if cols.checked_add(1) != Some(col_ptr.len())
        || col_ptr.first() != Some(&0)
        || col_ptr.last() != Some(&row_idx.len())
        || column_pointers_decrease(col_ptr)
    {
        return Err(Error::ColumnPointers);
    }
    for (col, window) in col_ptr.windows(2).enumerate() {
        let (start, end) = match window {
            [start, end] => (*start, *end),
            _ => return Err(Error::ColumnPointers),
        };
        let Some(indices) = row_idx.get(start..end) else {
            return Err(Error::ColumnPointers);
        };
        if indices.iter().any(|&row| row >= rows) {
            return Err(Error::IndexRange);
        }
        if indices.windows(2).any(|pair| match pair {
            [left, right] => left >= right,
            _ => false,
        }) {
            return Err(Error::EntryOrder);
        }
        if triangle == Triangle::Upper && indices.iter().any(|&row| row > col) {
            return Err(Error::LowerTriangle);
        }
    }
    Ok(())
}

impl CscMatrix {
    /// Share the pattern without the values, under the given storage tag.
    /// The caller keeps the values in a separate array.
    /// Count entries with `row_idx().len()`, because `values()` is empty.
    pub(crate) fn pattern_only(&self, triangle: Triangle) -> Result<Self, Error> {
        check_pattern(self.rows, self.cols, &self.col_ptr, &self.row_idx, triangle)?;
        Ok(Self {
            rows: self.rows,
            cols: self.cols,
            col_ptr: Arc::clone(&self.col_ptr),
            row_idx: Arc::clone(&self.row_idx),
            values: Vec::new(),
            triangle,
        })
    }

    /// Check all CSC invariants and take ownership of the arrays.
    ///
    /// # Errors
    /// Returns a shape, pointer, index, order, triangle, or finite-value error.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::new(1, 1, vec![0, 1], vec![0], vec![1.0], Triangle::Upper)?;
    /// assert_eq!(p.cols(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    pub fn new(
        rows: usize,
        cols: usize,
        col_ptr: Vec<usize>,
        row_idx: Vec<usize>,
        values: Vec<f64>,
        triangle: Triangle,
    ) -> Result<Self, Error> {
        if triangle == Triangle::Upper && rows != cols {
            return Err(Error::Shape {
                detail: "P is not square",
            });
        }
        if row_idx.len() != values.len() {
            return Err(Error::Shape {
                detail: "index and value counts differ",
            });
        }
        check_pattern(rows, cols, &col_ptr, &row_idx, triangle)?;
        check_finite(&values)?;
        Ok(Self {
            rows,
            cols,
            col_ptr: Arc::new(col_ptr),
            row_idx: Arc::new(row_idx),
            values,
            triangle,
        })
    }

    /// Build CSC from strictly sorted triplets without changing value bits.
    ///
    /// # Errors
    /// Returns an error for invalid dimensions, indices, order, or values.
    /// An entry total that does not fit returns an index-count error.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, -0.0)], Triangle::Upper)?;
    /// let bits: Vec<u64> = p.values().iter().map(|value| value.to_bits()).collect();
    /// assert_eq!(bits, [(-0.0_f64).to_bits()]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    pub fn from_triplets(
        rows: usize,
        cols: usize,
        entries: &[Triplet],
        triangle: Triangle,
    ) -> Result<Self, Error> {
        let size = cols.checked_add(1).ok_or(Error::ColumnPointers)?;
        let mut col_ptr = Vec::new();
        col_ptr.try_reserve_exact(size).map_err(|_| Error::Shape {
            detail: "column count is too large",
        })?;
        col_ptr.resize(size, 0);
        let mut previous = None;
        for &(row, col, _) in entries {
            if row >= rows || col >= cols {
                return Err(Error::IndexRange);
            }
            if previous.is_some_and(|last| last >= (col, row)) {
                return Err(Error::EntryOrder);
            }
            previous = Some((col, row));
            add_next(&mut col_ptr, col, 1)?;
        }
        for col in 0..cols {
            let add = *col_ptr.get(col).ok_or(Error::ColumnPointers)?;
            add_next(&mut col_ptr, col, add)?;
        }
        Self::new(
            rows,
            cols,
            col_ptr,
            entries.iter().map(|e| e.0).collect(),
            entries.iter().map(|e| e.2).collect(),
            triangle,
        )
    }

    /// Build CSC from entries in any order. Entries at the same place are added,
    /// in the given order.
    ///
    /// With `Triangle::Upper` the entries describe a symmetric matrix. Give the upper
    /// triangle, the lower triangle, or both. Where both hold an entry, the two values
    /// must be equal. Only the upper triangle is stored.
    ///
    /// Equal means equal to the last bit, except that 0.0 equals -0.0. A computed matrix,
    /// such as a product F'F, can miss that by rounding. Give one triangle of it.
    ///
    /// # Errors
    /// Returns an error for invalid dimensions, indices, or values, for a sum that is
    /// not finite, and for two unequal values in a symmetric matrix.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let both = [(1, 1, 2.0), (0, 1, 1.0), (0, 0, 3.0), (1, 0, 1.0), (0, 0, 1.0)];
    /// let p = CscMatrix::from_entries(2, 2, &both, Triangle::Upper)?;
    /// assert_eq!(p.to_triplets(), [(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    pub fn from_entries(
        rows: usize,
        cols: usize,
        entries: &[Triplet],
        triangle: Triangle,
    ) -> Result<Self, Error> {
        if triangle == Triangle::Upper && rows != cols {
            return Err(Error::Shape {
                detail: "P is not square",
            });
        }
        // Check before mirroring, which keeps one value of a pair. A comparison with NaN
        // is false, so a NaN in the lower triangle would otherwise be lost.
        if entries.iter().any(|entry| !entry.2.is_finite()) {
            return Err(Error::NonFinite { field: "matrix" });
        }
        let mut stored = add_duplicates(entries.to_vec());
        if triangle == Triangle::Upper {
            stored = keep_upper(stored)?;
        }
        Self::from_triplets(rows, cols, &stored, triangle)
    }

    /// Return triplets in the original column then row order.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// assert_eq!(p.to_triplets(), vec![(0, 0, 1.0)]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn to_triplets(&self) -> Vec<Triplet> {
        let mut out = Vec::with_capacity(self.values.len());
        for (col, window) in self.col_ptr.windows(2).enumerate() {
            let (start, end) = match window {
                [start, end] => (*start, *end),
                _ => continue,
            };
            // CscMatrix checks these ranges at construction.
            // A missing range skips that column.
            let Some(rows) = self.row_idx.get(start..end) else {
                continue;
            };
            let Some(values) = self.values.get(start..end) else {
                continue;
            };
            for (&row, &value) in rows.iter().zip(values) {
                out.push((row, col, value));
            }
        }
        out
    }
    /// Number of rows.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// assert_eq!(p.rows(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn rows(&self) -> usize {
        self.rows
    }
    /// Number of columns.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// assert_eq!(p.cols(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn cols(&self) -> usize {
        self.cols
    }
    /// Column offsets, including the final entry count.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// assert_eq!(p.col_ptr(), &[0, 1]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn col_ptr(&self) -> &[usize] {
        &self.col_ptr
    }
    /// Row indices in stored order.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// assert_eq!(p.row_idx(), &[0]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn row_idx(&self) -> &[usize] {
        &self.row_idx
    }
    /// Values in stored order, including zeros.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let bits: Vec<u64> = p.values().iter().map(|value| value.to_bits()).collect();
    /// assert_eq!(bits, [1.0_f64.to_bits()]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }
    /// The validated triangle rule.
    ///
    /// ```
    /// use osqp::{CscMatrix, Triangle};
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(a.triangle(), Triangle::Full);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn triangle(&self) -> Triangle {
        self.triangle
    }
}

// Sort by column then row. The sort is stable, so equal places add in the given order.
fn add_duplicates(mut entries: Vec<Triplet>) -> Vec<Triplet> {
    entries.sort_by_key(|&(row, col, _)| (col, row));
    let mut unique: Vec<Triplet> = Vec::with_capacity(entries.len());
    for (row, col, value) in entries {
        match unique.last_mut() {
            Some(last) if (last.0, last.1) == (row, col) => last.2 += value,
            _ => unique.push((row, col, value)),
        }
    }
    unique
}

// Mirror the lower triangle of a symmetric matrix. Every place occurs once in the input.
fn keep_upper(entries: Vec<Triplet>) -> Result<Vec<Triplet>, Error> {
    let (mut upper, lower): (Vec<Triplet>, Vec<Triplet>) =
        entries.into_iter().partition(|&(row, col, _)| row <= col);
    upper.extend(lower.into_iter().map(|(row, col, value)| (col, row, value)));
    upper.sort_by_key(|&(row, col, _)| (col, row));
    // The sort is stable, so the value from the upper triangle comes first and stays.
    let mut unique: Vec<Triplet> = Vec::with_capacity(upper.len());
    for (row, col, value) in upper {
        match unique.last() {
            Some(last) if (last.0, last.1) == (row, col) => {
                if (last.2 - value).abs() > 0.0 {
                    return Err(Error::Asymmetric { row, col });
                }
            }
            _ => unique.push((row, col, value)),
        }
    }
    Ok(unique)
}

fn add_next(col_ptr: &mut [usize], col: usize, add: usize) -> Result<(), Error> {
    // The next pointer is one past this column. The sum must fit in that slot.
    let next = col.checked_add(1).ok_or(Error::ColumnPointers)?;
    let slot = col_ptr.get_mut(next).ok_or(Error::ColumnPointers)?;
    *slot = slot.checked_add(add).ok_or(Error::IndexCount)?;
    Ok(())
}

#[cfg(kani)]
mod kani_proofs {
    // The length stays in 0 to 4. The scan then stays inside the unwind bound.
    #[kani::proof]
    #[kani::unwind(8)]
    fn prove_column_pointers_stay_monotone() {
        let raw: [u8; 4] = kani::any();
        let [a, b, c, d] = raw;
        let wide = [
            usize::from(a),
            usize::from(b),
            usize::from(c),
            usize::from(d),
        ];
        let pick: u8 = kani::any();
        let len = usize::from(pick % 5);
        let Some(ptrs) = wide.get(..len) else {
            return;
        };
        let mut index = 0usize;
        let mut saw_drop = false;
        let mut monotone = true;
        loop {
            let Some(next) = index.checked_add(1) else {
                break;
            };
            if next >= ptrs.len() {
                break;
            }
            let Some(&start) = ptrs.get(index) else {
                break;
            };
            let Some(&end) = ptrs.get(next) else {
                break;
            };
            if start > end {
                saw_drop = true;
                monotone = false;
            }
            index = next;
        }
        let decreases = super::column_pointers_decrease(ptrs);
        assert_eq!(decreases, saw_drop);
        assert_eq!(!decreases, monotone);
    }
}
