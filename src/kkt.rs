// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! Upper CSC KKT assembly from OSQP 1.0.0, before ordering or factorization.
//!
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{CscMatrix, Triangle, kkt};
//! let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
//! let k = kkt::form_kkt(&p, &a, 1.0, Some(&[0.25]), 0.0)?;
//! assert_eq!(k.values(), &[3.0, 1.0, -0.25]);
//! # Ok::<(), osqp::Error>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```
#![expect(
    clippy::used_underscore_items,
    reason = "Keep the private C helper names for source comparison"
)]
use crate::{CscMatrix, Error, Triangle};

/// A KKT pattern, numerical values, and checked source maps.
/// Values are separate so nonfinite intermediate results remain representable.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, kkt};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
/// let k = kkt::form_kkt(&p, &a, 1.0, Some(&[0.25]), 0.0)?;
/// assert_eq!(k.pattern().cols(), 2);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Debug)]
#[expect(
    clippy::struct_field_names,
    reason = "Keep the C PtoKKT and AtoKKT map names"
)]
#[non_exhaustive]
pub struct Kkt {
    pattern: CscMatrix,
    values: Vec<f64>,
    p_to_kkt: Vec<usize>,
    a_to_kkt: Vec<usize>,
    rho_diag: Vec<usize>,
    p: CscMatrix,
    a: CscMatrix,
}

impl Kkt {
    /// Validated upper CSC pattern, with zero placeholder values.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, kkt};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
    /// assert_eq!(k.pattern().cols(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn pattern(&self) -> &CscMatrix {
        &self.pattern
    }
    /// KKT values in stored column order.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, kkt};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
    /// let bits: Vec<u64> = k.values().iter().map(|value| value.to_bits()).collect();
    /// assert_eq!(bits, [3.0_f64.to_bits()]);
    /// # Ok::<(), osqp::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn values(&self) -> &[f64] {
        &self.values
    }
    /// Destination for every stored P entry.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, kkt};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
    /// assert_eq!(k.p_to_kkt(), &[0]);
    /// # Ok::<(), osqp::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn p_to_kkt(&self) -> &[usize] {
        &self.p_to_kkt
    }
    /// Destination for every stored A entry.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, kkt};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// let k = kkt::form_kkt(&p, &a, 1.0, Some(&[0.25]), 0.0)?;
    /// assert_eq!(k.a_to_kkt().len(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn a_to_kkt(&self) -> &[usize] {
        &self.a_to_kkt
    }
    /// Stored positions of the lower block diagonal.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, kkt};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// let k = kkt::form_kkt(&p, &a, 1.0, Some(&[0.25]), 0.0)?;
    /// assert_eq!(k.rho_diag().len(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn rho_diag(&self) -> &[usize] {
        &self.rho_diag
    }
}

/// One matrix block: a pattern and its values, which can be stored apart.
#[derive(Clone, Copy)]
pub(crate) struct Block<'a> {
    pub(crate) pattern: &'a CscMatrix,
    pub(crate) values: &'a [f64],
}

/// An assembled upper KKT matrix with the maps from P, A and the lower diagonal.
pub(crate) struct Assembled {
    pub(crate) col_ptr: Vec<usize>,
    pub(crate) row_idx: Vec<usize>,
    pub(crate) values: Vec<f64>,
    pub(crate) p_map: Vec<usize>,
    pub(crate) a_map: Vec<usize>,
    pub(crate) rho_map: Vec<usize>,
}

struct Assembly {
    p: Vec<usize>,
    i: Vec<usize>,
    x: Vec<f64>,
}

fn add(value: usize, extra: usize) -> Result<usize, Error> {
    value.checked_add(extra).ok_or(Error::IndexCount)
}

fn ends(window: &[usize]) -> Result<(usize, usize), Error> {
    match window {
        [start, end] => Ok((*start, *end)),
        _ => Err(Error::ColumnPointers),
    }
}

fn bump(slot: &mut usize, extra: usize) -> Result<(), Error> {
    *slot = add(*slot, extra)?;
    Ok(())
}

fn missing(m: &CscMatrix, j: usize) -> Result<bool, Error> {
    let start = *m.col_ptr().get(j).ok_or(Error::ColumnPointers)?;
    let end = *m.col_ptr().get(add(j, 1)?).ok_or(Error::ColumnPointers)?;
    if start == end {
        return Ok(true);
    }
    let last = end.checked_sub(1).ok_or(Error::ColumnPointers)?;
    Ok(*m.row_idx().get(last).ok_or(Error::IndexRange)? != j)
}

fn _count_diagonal_entries(p: &CscMatrix) -> Result<usize, Error> {
    let mut count = 0_usize;
    for j in 0..p.cols() {
        if !missing(p, j)? {
            count = add(count, 1)?;
        }
    }
    Ok(count)
}

fn _kkt_colcount_block(
    k: &mut Assembly,
    m: &CscMatrix,
    initcol: usize,
    transpose: bool,
) -> Result<(), Error> {
    if transpose {
        for &row in m.row_idx() {
            let slot = k.p.get_mut(add(row, initcol)?).ok_or(Error::IndexRange)?;
            bump(slot, 1)?;
        }
    } else {
        for (j, window) in m.col_ptr().windows(2).enumerate() {
            let (start, end) = ends(window)?;
            let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
            let slot = k.p.get_mut(add(j, initcol)?).ok_or(Error::IndexRange)?;
            bump(slot, count)?;
        }
    }
    Ok(())
}

fn _kkt_colcount_missing_diag(
    k: &mut Assembly,
    m: &CscMatrix,
    initcol: usize,
) -> Result<(), Error> {
    for j in 0..m.cols() {
        if missing(m, j)? {
            let slot = k.p.get_mut(add(j, initcol)?).ok_or(Error::IndexRange)?;
            bump(slot, 1)?;
        }
    }
    Ok(())
}

fn _kkt_colcount_diag(k: &mut Assembly, initcol: usize, blockcols: usize) -> Result<(), Error> {
    let end = add(initcol, blockcols)?;
    for slot in k.p.get_mut(initcol..end).ok_or(Error::IndexRange)? {
        bump(slot, 1)?;
    }
    Ok(())
}

fn _kkt_colcount_to_colptr(k: &mut Assembly) -> Result<(), Error> {
    let mut currentptr = 0_usize;
    for pointer in &mut k.p {
        let count = *pointer;
        *pointer = currentptr;
        currentptr = add(currentptr, count)?;
    }
    Ok(())
}

fn place(k: &mut Assembly, col: usize, row: usize, value: f64) -> Result<usize, Error> {
    let dest = *k.p.get(col).ok_or(Error::IndexRange)?;
    *k.i.get_mut(dest).ok_or(Error::IndexRange)? = row;
    *k.x.get_mut(dest).ok_or(Error::IndexRange)? = value;
    bump(k.p.get_mut(col).ok_or(Error::IndexRange)?, 1)?;
    Ok(dest)
}

fn _kkt_fill_block(
    k: &mut Assembly,
    m: Block<'_>,
    mapping: &mut [usize],
    initrow: usize,
    initcol: usize,
    transpose: bool,
) -> Result<(), Error> {
    let mut map_tail = mapping;
    for (ii, window) in m.pattern.col_ptr().windows(2).enumerate() {
        let (start, end) = ends(window)?;
        let count = end.checked_sub(start).ok_or(Error::ColumnPointers)?;
        let (map_col, map_next) = map_tail
            .split_at_mut_checked(count)
            .ok_or(Error::ColumnPointers)?;
        let rows = m
            .pattern
            .row_idx()
            .get(start..end)
            .ok_or(Error::ColumnPointers)?;
        let vals = m.values.get(start..end).ok_or(Error::ColumnPointers)?;
        for ((&row_m, &value), mapped) in rows.iter().zip(vals).zip(map_col) {
            let (col, row) = if transpose {
                (add(row_m, initcol)?, add(ii, initrow)?)
            } else {
                (add(ii, initcol)?, add(row_m, initrow)?)
            };
            *mapped = place(k, col, row, value)?;
        }
        map_tail = map_next;
    }
    Ok(())
}

fn _kkt_fill_missing_diag_zeros(k: &mut Assembly, m: &CscMatrix) -> Result<(), Error> {
    for j in 0..m.cols() {
        if missing(m, j)? {
            place(k, j, j, 0.0)?;
        }
    }
    Ok(())
}

fn _kkt_fill_diag_zeros(
    k: &mut Assembly,
    mapping: &mut [usize],
    offset: usize,
) -> Result<(), Error> {
    for (j, mapped) in mapping.iter_mut().enumerate() {
        let col = add(j, offset)?;
        *mapped = place(k, col, col, 0.0)?;
    }
    Ok(())
}

fn _kkt_backshift_colptrs(k: &mut Assembly) {
    // Move each count into the next slot, then clear the first slot.
    k.p.rotate_right(1);
    if let Some(first) = k.p.first_mut() {
        *first = 0;
    }
}

fn _kkt_assemble_csc(
    k: &mut Assembly,
    pmap: &mut [usize],
    amap: &mut [usize],
    rmap: &mut [usize],
    p_block: Block<'_>,
    a_block: Block<'_>,
) -> Result<(), Error> {
    let (p, a) = (p_block.pattern, a_block.pattern);
    _kkt_colcount_block(k, p, 0, false)?;
    _kkt_colcount_missing_diag(k, p, 0)?;
    _kkt_colcount_block(k, a, p.cols(), true)?;
    _kkt_colcount_diag(k, p.cols(), a.rows())?;
    _kkt_colcount_to_colptr(k)?;
    _kkt_fill_block(k, p_block, pmap, 0, 0, false)?;
    _kkt_fill_missing_diag_zeros(k, p)?;
    _kkt_fill_block(k, a_block, amap, 0, p.cols(), true)?;
    _kkt_fill_diag_zeros(k, rmap, p.cols())?;
    _kkt_backshift_colptrs(k);
    Ok(())
}

fn last_in_column(pointers: &[usize], col: usize) -> Result<usize, Error> {
    let end = *pointers.get(add(col, 1)?).ok_or(Error::IndexRange)?;
    end.checked_sub(1).ok_or(Error::IndexCount)
}

fn _kkt_shifts_param1(k: &mut Assembly, param1: f64, n: usize) -> Result<(), Error> {
    for col in 0..n {
        let index = last_in_column(&k.p, col)?;
        *k.x.get_mut(index).ok_or(Error::IndexRange)? += param1;
    }
    Ok(())
}

fn _kkt_shifts_param2(
    k: &mut Assembly,
    param2: Option<&[f64]>,
    scalar: f64,
    startcol: usize,
    width: usize,
) -> Result<(), Error> {
    if let Some(param2) = param2 {
        for (i, &value) in param2.iter().enumerate() {
            let index = last_in_column(&k.p, add(i, startcol)?)?;
            *k.x.get_mut(index).ok_or(Error::IndexRange)? -= value;
        }
    } else {
        for i in 0..width {
            let index = last_in_column(&k.p, add(i, startcol)?)?;
            *k.x.get_mut(index).ok_or(Error::IndexRange)? -= scalar;
        }
    }
    Ok(())
}

fn param_length(param2: Option<&[f64]>, m: usize) -> Result<(), Error> {
    if param2.is_some_and(|p| p.len() != m) {
        return Err(Error::Shape {
            detail: "parameter vector length must equal the constraint count",
        });
    }
    Ok(())
}

/// Assemble the upper KKT arrays. Both callers pass validated patterns.
pub(crate) fn assemble(
    p_block: Block<'_>,
    a_block: Block<'_>,
    sigma: f64,
    param2: Option<&[f64]>,
    scalar: f64,
) -> Result<Assembled, Error> {
    let (p, a) = (p_block.pattern, a_block.pattern);
    if p.triangle() != Triangle::Upper || a.triangle() != Triangle::Full || a.cols() != p.cols() {
        return Err(Error::Shape {
            detail: "KKT needs upper square P and full A with the same column count",
        });
    }
    param_length(param2, a.rows())?;
    if p_block.values.len() != p.row_idx().len() || a_block.values.len() != a.row_idx().len() {
        return Err(Error::Shape {
            detail: "index and value counts differ",
        });
    }
    let too_large = || Error::Shape {
        detail: "KKT size is too large",
    };
    let n = p.cols().checked_add(a.rows()).ok_or_else(too_large)?;
    let size = n.checked_add(1).ok_or_else(too_large)?;
    let present = _count_diagonal_entries(p)?;
    let absent = p.cols().checked_sub(present).ok_or_else(too_large)?;
    let nz = p
        .row_idx()
        .len()
        .checked_add(absent)
        .and_then(|v| v.checked_add(a.row_idx().len()))
        .and_then(|v| v.checked_add(a.rows()))
        .ok_or_else(too_large)?;
    let mut pointers = Vec::new();
    pointers.try_reserve_exact(size).map_err(|_| too_large())?;
    pointers.resize(size, 0);
    let mut indices = Vec::new();
    indices.try_reserve_exact(nz).map_err(|_| too_large())?;
    indices.resize(nz, 0);
    let mut values = Vec::new();
    values.try_reserve_exact(nz).map_err(|_| too_large())?;
    values.resize(nz, 0.0);
    let mut k = Assembly {
        p: pointers,
        i: indices,
        x: values,
    };
    let mut pmap = vec![0; p.row_idx().len()];
    let mut amap = vec![0; a.row_idx().len()];
    let mut rmap = vec![0; a.rows()];
    _kkt_assemble_csc(&mut k, &mut pmap, &mut amap, &mut rmap, p_block, a_block)?;
    _kkt_shifts_param1(&mut k, sigma, p.cols())?;
    _kkt_shifts_param2(&mut k, param2, scalar, p.cols(), a.rows())?;
    Ok(Assembled {
        col_ptr: k.p,
        row_idx: k.i,
        values: k.x,
        p_map: pmap,
        a_map: amap,
        rho_map: rmap,
    })
}

/// Assemble upper [[P + sigma I, A'], [A, -diag(param2)]].
/// A missing parameter vector selects the scalar fallback, without inversion.
/// # Errors
/// Returns a shape error for invalid blocks, parameter length, or size overflow.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, kkt};
/// let p = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// assert_eq!(kkt::form_kkt(&p, &a, 1.0, None, 0.0)?.pattern().col_ptr(), &[0]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn form_kkt(
    p: &CscMatrix,
    a: &CscMatrix,
    sigma: f64,
    param2: Option<&[f64]>,
    scalar: f64,
) -> Result<Kkt, Error> {
    let block = |matrix| Block {
        pattern: matrix,
        values: CscMatrix::values(matrix),
    };
    let k = assemble(block(p), block(a), sigma, param2, scalar)?;
    let size = k
        .col_ptr
        .len()
        .checked_sub(1)
        .ok_or(Error::ColumnPointers)?;
    let zeros = vec![0.0; k.values.len()];
    let pattern = CscMatrix::new(size, size, k.col_ptr, k.row_idx, zeros, Triangle::Upper)?;
    Ok(Kkt {
        pattern,
        values: k.values,
        p_to_kkt: k.p_map,
        a_to_kkt: k.a_map,
        rho_diag: k.rho_map,
        p: p.pattern_only(p.triangle())?,
        a: a.pattern_only(a.triangle())?,
    })
}

fn update_inputs(
    original: &CscMatrix,
    matrix: &CscMatrix,
    values: &[f64],
    indices: Option<&[usize]>,
) -> Result<(), Error> {
    if original.rows() != matrix.rows()
        || original.cols() != matrix.cols()
        || original.col_ptr() != matrix.col_ptr()
        || original.row_idx() != matrix.row_idx()
        || values.len() != original.row_idx().len()
    {
        return Err(Error::Shape {
            detail: "KKT update must keep the original pattern and full value length",
        });
    }
    if indices.is_some_and(|indices| indices.iter().any(|&i| i >= values.len())) {
        return Err(Error::IndexRange);
    }
    Ok(())
}

fn chosen_index(indices: Option<&[usize]>, j: usize) -> Result<usize, Error> {
    match indices {
        None => Ok(j),
        Some(indices) => indices.get(j).copied().ok_or(Error::IndexRange),
    }
}

/// Replace selected P entries, adding sigma only to updated diagonal entries.
/// Values use the full original pattern; indices choose entries in caller order.
/// # Errors
/// Returns an error for a changed pattern, wrong length, or invalid index before mutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, kkt};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let mut k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
/// kkt::update_kkt_p(&mut k, &p, &[4.0], None, 1.0)?;
/// assert_eq!(k.values(), &[5.0]);
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn update_kkt_p(
    k: &mut Kkt,
    p: &CscMatrix,
    values: &[f64],
    indices: Option<&[usize]>,
    sigma: f64,
) -> Result<(), Error> {
    update_inputs(&k.p, p, values, indices)?;
    write_p(&mut k.values, &k.p_to_kkt, p, values, indices, sigma)
}

/// Write selected P values through `map`, with sigma added on the diagonal.
pub(crate) fn write_p(
    dest: &mut [f64],
    map: &[usize],
    p: &CscMatrix,
    values: &[f64],
    indices: Option<&[usize]>,
    sigma: f64,
) -> Result<(), Error> {
    let count = indices.map_or(values.len(), <[usize]>::len);
    for j in 0..count {
        let pidx = chosen_index(indices, j)?;
        let kidx = *map.get(pidx).ok_or(Error::IndexRange)?;
        let value = *values.get(pidx).ok_or(Error::IndexRange)?;
        let row = *p.row_idx().get(pidx).ok_or(Error::IndexRange)?;
        let start = *p.col_ptr().get(row).ok_or(Error::ColumnPointers)?;
        let end = *p.col_ptr().get(add(row, 1)?).ok_or(Error::ColumnPointers)?;
        let on_diag = end
            .checked_sub(1)
            .is_some_and(|last| start < end && last == pidx);
        let slot = dest.get_mut(kidx).ok_or(Error::IndexRange)?;
        *slot = value;
        if on_diag {
            *slot += sigma;
        }
    }
    Ok(())
}

/// Replace selected A entries using the fixed assembly map.
/// # Errors
/// Returns an error for a changed pattern, wrong length, or invalid index before mutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, kkt};
/// let p = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full)?;
/// let mut k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
/// kkt::update_kkt_a(&mut k, &a, &[], None)?;
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn update_kkt_a(
    k: &mut Kkt,
    a: &CscMatrix,
    values: &[f64],
    indices: Option<&[usize]>,
) -> Result<(), Error> {
    update_inputs(&k.a, a, values, indices)?;
    write_a(&mut k.values, &k.a_to_kkt, values, indices)
}

/// Write selected A values through `map`.
pub(crate) fn write_a(
    dest: &mut [f64],
    map: &[usize],
    values: &[f64],
    indices: Option<&[usize]>,
) -> Result<(), Error> {
    let count = indices.map_or(values.len(), <[usize]>::len);
    for j in 0..count {
        let aidx = chosen_index(indices, j)?;
        let kidx = *map.get(aidx).ok_or(Error::IndexRange)?;
        *dest.get_mut(kidx).ok_or(Error::IndexRange)? =
            *values.get(aidx).ok_or(Error::IndexRange)?;
    }
    Ok(())
}

/// Assign the negated parameter on the lower diagonal, including negative zero.
/// # Errors
/// Returns a shape error for a wrong parameter length before mutation.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, kkt};
/// let p = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(1, 0, &[], Triangle::Full)?;
/// let mut k = kkt::form_kkt(&p, &a, 1.0, None, 0.0)?;
/// kkt::update_kkt_param2(&mut k, None, 0.0)?;
/// assert_eq!(k.values()[0].to_bits(), (-0.0_f64).to_bits());
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn update_kkt_param2(k: &mut Kkt, param2: Option<&[f64]>, scalar: f64) -> Result<(), Error> {
    write_param2(&mut k.values, &k.rho_diag, param2, scalar)
}

/// Write the negated lower diagonal through `map`.
pub(crate) fn write_param2(
    dest: &mut [f64],
    map: &[usize],
    param2: Option<&[f64]>,
    scalar: f64,
) -> Result<(), Error> {
    param_length(param2, map.len())?;
    if let Some(param2) = param2 {
        for (&index, &value) in map.iter().zip(param2) {
            *dest.get_mut(index).ok_or(Error::IndexRange)? = -value;
        }
    } else {
        for &index in map {
            *dest.get_mut(index).ok_or(Error::IndexRange)? = -scalar;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn assembly_rejects_each_wrong_value_count_alone() -> Result<(), Error> {
        let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
        let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
        for (p_values, a_values, accepted) in [
            (&[1.0][..], &[1.0][..], true),
            (&[1.0, 1.0], &[1.0], false),
            (&[1.0], &[1.0, 1.0], false),
        ] {
            let block = |pattern, values| Block { pattern, values };
            let result = assemble(block(&p, p_values), block(&a, a_values), 1.0, None, 1.0);
            assert_eq!(result.is_ok(), accepted);
        }
        Ok(())
    }
}
