// SPDX-License-Identifier: Apache-2.0
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports))]
//! QDLDL linear-system wrapper from OSQP 1.0.0.
//!
//! `new` builds the KKT matrix, orders it, and factors it.
//! `solve` permutes the right-hand side, solves, and permutes it back.
//! Matrix and rho updates rewrite selected values and factor again.
//! Settings updates and warm starts leave the factor unchanged.
//!
//! ```
//! # #[cfg(feature = "internals")]
//! # fn main() { (|| {
//! use osqp::{CscMatrix, Triangle, linsys::LinSys};
//! let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
//! let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
//! let mut solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
//! let mut rhs = [3.0];
//! assert_eq!(solver.solve(&mut rhs, 0)?, 0);
//! let value = rhs.first().ok_or("missing right-hand side")?;
//! assert_eq!(value.to_bits(), 1.0_f64.to_bits());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! # })().unwrap(); }
//! # #[cfg(not(feature = "internals"))] fn main() {}
//! ```

mod factor;

use crate::{
    CscMatrix,
    amd::{self, AmdControl},
    csc_utils::{csc_pinv, permuted_fill, permuted_pointers},
    kkt::{self, Assembled, Block},
    qdldl,
};

/// One matrix value replacement.
/// A count of zero leaves that matrix unchanged.
/// A missing index list selects the first `count` stored entries.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// use osqp::linsys::MatrixUpdate;
/// let update = MatrixUpdate::new(&[1.0, 2.0], None, 2);
/// assert_eq!(update.count, 2);
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct MatrixUpdate<'a> {
    /// Full values in stored column order.
    pub values: &'a [f64],
    /// Positions to replace, or none for a prefix.
    pub indices: Option<&'a [usize]>,
    /// How many positions to replace.
    pub count: usize,
}

impl<'a> MatrixUpdate<'a> {
    /// Select `count` stored entries.
    /// A missing index list selects the prefix of that length.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() {
    /// use osqp::linsys::MatrixUpdate;
    /// let update = MatrixUpdate::new(&[4.0], Some(&[0]), 1);
    /// assert_eq!(update.count, 1);
    /// # }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub const fn new(values: &'a [f64], indices: Option<&'a [usize]>, count: usize) -> Self {
        Self {
            values,
            indices,
            count,
        }
    }
}

/// Borrowed solver arrays in the C dump order.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, linsys::LinSys};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
/// assert_eq!(solver.state().n, 1);
/// assert_eq!(solver.state().m, 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct State<'a> {
    /// Variable count.
    pub n: usize,
    /// Constraint count.
    pub m: usize,
    /// Diagonal shift stored at init.
    pub sigma: f64,
    /// Reciprocal scalar rho stored for the lower block.
    pub rho_inv: f64,
    /// Permuted KKT matrix, or none while polishing.
    pub kkt: Option<CscView<'a>>,
    /// Permuted destinations of P entries, or none while polishing.
    pub p_to_kkt: Option<&'a [usize]>,
    /// Permuted destinations of A entries, or none while polishing.
    pub a_to_kkt: Option<&'a [usize]>,
    /// Permuted destinations of the lower diagonal, or none while polishing.
    pub rho_to_kkt: Option<&'a [usize]>,
    /// Row count of L.
    pub l_rows: usize,
    /// Column count of L.
    pub l_cols: usize,
    /// Column pointers of L.
    pub l_col_ptr: &'a [usize],
    /// Strict lower row indices of L.
    pub l_row_idx: &'a [usize],
    /// Strict lower values of L.
    pub l_values: &'a [f64],
    /// Diagonal pivots.
    pub d: &'a [f64],
    /// Reciprocal pivots.
    pub dinv: &'a [f64],
    /// New-to-old AMD permutation.
    pub perm: &'a [usize],
    /// Elimination parents. A root is -1.
    pub etree: &'a [i64],
    /// Strict lower counts per column.
    pub lnz: &'a [i64],
    /// Reciprocal rho vector, or none when init had no vector.
    pub rho_inv_vec: Option<&'a [f64]>,
    /// Permuted right-hand side workspace.
    pub bp: &'a [f64],
    /// Unpermuted factorization solution.
    pub sol: &'a [f64],
    /// QDLDL integer workspace, length `3 (n + m)`.
    pub iwork: &'a [i64],
    /// QDLDL visit flags.
    pub bwork: &'a [u8],
    /// QDLDL numeric workspace.
    pub fwork: &'a [f64],
}

/// One CSC matrix borrowed from the solver.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, linsys::LinSys};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
/// assert_eq!(solver.state().kkt.map(|view| view.rows), Some(1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct CscView<'a> {
    /// Row count.
    pub rows: usize,
    /// Column count.
    pub cols: usize,
    /// Column pointers, length `cols + 1`.
    pub col_ptr: &'a [usize],
    /// Row indices in stored order.
    pub row_idx: &'a [usize],
    /// Values in stored order.
    pub values: &'a [f64],
}

/// A rejected wrapper input or a C factor code.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::linsys::{Error, LinSys};
/// use osqp::{CscMatrix, Triangle};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let err = LinSys::new(&p, &a, Some(&[1.0]), 1.0, 1.0, false);
/// assert!(matches!(err, Err(Error::Shape { .. })));
/// # Ok::<(), osqp::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum Error {
    /// A dimension or count does not match.
    #[error("{detail}")]
    Shape {
        /// The failed shape rule.
        detail: &'static str,
    },
    /// An index is outside its array.
    #[error("Matrix index is out of range. Use an index inside the stored pattern.")]
    Index,
    /// Stored entries are not in upper CSC order.
    #[error("Matrix entries are not in column order. Supply a sorted upper pattern.")]
    Order,
    /// Column pointers are not monotone.
    #[error("Column pointers are not a valid CSC range.")]
    Pointers,
    /// P stores a lower entry.
    #[error("P has an entry below the diagonal. Supply its upper triangle.")]
    Triangle,
    /// A matrix value is NaN or infinite.
    #[error("Nonfinite value in {field}. Supply finite matrix values.")]
    NonFinite {
        /// The input that contains the value.
        field: &'static str,
    },
    /// AMD returned a negative status.
    #[error("AMD returned C code {code}. Supply a pattern AMD accepts.")]
    Amd {
        /// C `AMD_OUT_OF_MEMORY` is -1. C `AMD_INVALID` is -2.
        code: i64,
    },
    /// The elimination tree returned a negative code.
    #[error("Elimination tree returned C code {code}. Supply a nonempty upper matrix.")]
    Tree {
        /// C code -1 or -2.
        code: i64,
    },
    /// A pivot compared equal to zero.
    #[error("Factorization stopped at pivot {pivot} with C code {code}.")]
    ZeroPivot {
        /// C factor code -1.
        code: i64,
        /// Zero-based pivot index.
        pivot: usize,
    },
    /// The positive pivot count is below the variable count.
    #[error("Factorization found {positive_pivots} positive pivots and returned C code {code}.")]
    Nonconvex {
        /// C code -2 from the variable-count test.
        code: i64,
        /// Nonnegative pivots found before the test.
        positive_pivots: usize,
    },
}

/// Factored KKT system for the builtin direct solver.
///
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// use osqp::{CscMatrix, Triangle, linsys::LinSys};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
/// assert_eq!(solver.state().sigma.to_bits(), 1.0_f64.to_bits());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct LinSys {
    n: usize,
    m: usize,
    wide: usize,
    sigma: f64,
    rho_inv: f64,
    polishing: bool,
    perm_p: Vec<usize>,
    perm_i: Vec<usize>,
    perm_x: Vec<f64>,
    p_to_kkt: Option<Vec<usize>>,
    a_to_kkt: Option<Vec<usize>>,
    rho_to_kkt: Option<Vec<usize>>,
    p_pattern: Option<CscMatrix>,
    a_pattern: Option<CscMatrix>,
    l_p: Vec<usize>,
    l_i: Vec<usize>,
    l_x: Vec<f64>,
    d: Vec<f64>,
    dinv: Vec<f64>,
    perm: Vec<usize>,
    etree: Vec<i64>,
    lnz: Vec<i64>,
    rho_inv_vec: Option<Vec<f64>>,
    bp: Vec<f64>,
    sol: Vec<f64>,
    iwork: Vec<i64>,
    bwork: Vec<u8>,
    fwork: Vec<f64>,
}

struct Permuted {
    perm: Vec<usize>,
    p: Vec<usize>,
    i: Vec<usize>,
    x: Vec<f64>,
}

struct Factored {
    l_p: Vec<usize>,
    l_i: Vec<usize>,
    l_x: Vec<f64>,
    d: Vec<f64>,
    dinv: Vec<f64>,
    etree: Vec<i64>,
    lnz: Vec<i64>,
    iwork: Vec<i64>,
    bwork: Vec<u8>,
    fwork: Vec<f64>,
    positive: usize,
}

fn shape(detail: &'static str) -> Error {
    Error::Shape { detail }
}

fn matrix_error(err: &crate::Error) -> Error {
    match err {
        crate::Error::Shape { detail } => Error::Shape { detail },
        crate::Error::IndexRange => Error::Index,
        crate::Error::EntryOrder => Error::Order,
        crate::Error::ColumnPointers => Error::Pointers,
        crate::Error::LowerTriangle => Error::Triangle,
        crate::Error::NonFinite { field } => Error::NonFinite { field },
        _ => shape("Matrix input is not a valid CSC pattern."),
    }
}

fn amd_error(err: &amd::Error) -> Error {
    match err {
        amd::Error::Size => Error::Amd { code: -1 },
        amd::Error::Invalid { .. } | amd::Error::Control => Error::Amd { code: -2 },
    }
}

fn zeros(len: usize) -> Result<Vec<f64>, Error> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| shape("KKT size does not fit in an index."))?;
    values.resize(len, 0.0);
    Ok(values)
}

fn zero_bytes(len: usize) -> Result<Vec<u8>, Error> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| shape("KKT size does not fit in an index."))?;
    values.resize(len, 0);
    Ok(values)
}

fn zero_ints(len: usize) -> Result<Vec<i64>, Error> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| shape("KKT size does not fit in an index."))?;
    values.resize(len, 0);
    Ok(values)
}

fn zero_usize(len: usize) -> Result<Vec<usize>, Error> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| shape("KKT size does not fit in an index."))?;
    values.resize(len, 0);
    Ok(values)
}

// Order the KKT matrix, permute it, and move the three maps to the new slots.
// The unpermuted arrays end here, before the factor is allocated.
fn permute_matrix(mut kkt: Assembled) -> Result<(Permuted, [Vec<usize>; 3]), Error> {
    let n = kkt.col_ptr.len().saturating_sub(1);
    let ordering = amd::order_arrays(&kkt.col_ptr, &kkt.row_idx, AmdControl::default())
        .map_err(|err| amd_error(&err))?;
    if ordering.status < 0 {
        return Err(Error::Amd {
            code: ordering.status,
        });
    }
    let mut perm = Vec::new();
    perm.try_reserve_exact(n)
        .map_err(|_| shape("KKT size does not fit in an index."))?;
    for value in &ordering.p {
        let index = usize::try_from(*value).map_err(|_| Error::Index)?;
        if index >= n {
            return Err(Error::Index);
        }
        perm.push(index);
    }
    if perm.len() != n {
        return Err(shape("AMD did not return a full permutation."));
    }
    let inverse = csc_pinv(Some(&perm), n)
        .map_err(|err| matrix_error(&err))?
        .ok_or_else(|| shape("AMD did not return a full permutation."))?;
    if kkt.values.iter().any(|value| !value.is_finite()) {
        return Err(Error::NonFinite { field: "matrix" });
    }
    let (pointers, next) = permuted_pointers(&kkt.col_ptr, &kkt.row_idx, Some(&inverse))
        .map_err(|err| matrix_error(&err))?;
    let mut rows = zero_usize(kkt.row_idx.len())?;
    let mut values = zeros(kkt.row_idx.len())?;
    let mut mapping = zero_usize(kkt.row_idx.len())?;
    let mut sources = kkt.values.iter().zip(&mut mapping);
    permuted_fill(&kkt.col_ptr, &kkt.row_idx, Some(&inverse), next, |placed| {
        // The KKT matrix is upper, so each entry has a slot.
        let (dest, row) = placed.ok_or(crate::Error::LowerTriangle)?;
        let (&value, mapped) = sources.next().ok_or(crate::Error::ColumnPointers)?;
        *rows.get_mut(dest).ok_or(crate::Error::IndexRange)? = row;
        *values.get_mut(dest).ok_or(crate::Error::IndexRange)? = value;
        *mapped = dest;
        Ok(())
    })
    .map_err(|err| matrix_error(&err))?;
    for map in [&mut kkt.p_map, &mut kkt.a_map, &mut kkt.rho_map] {
        for slot in map.iter_mut() {
            *slot = *mapping.get(*slot).ok_or(Error::Index)?;
        }
    }
    Ok((
        Permuted {
            perm,
            p: pointers,
            i: rows,
            x: values,
        },
        [kkt.p_map, kkt.a_map, kkt.rho_map],
    ))
}

fn indices(update: MatrixUpdate<'_>, stored: usize) -> Result<Option<Vec<usize>>, Error> {
    if update.count > stored {
        return Err(shape("Update count exceeds the stored entry count."));
    }
    if update.values.len() != stored {
        return Err(shape("Update values must cover the stored pattern."));
    }
    match update.indices {
        Some(list) => {
            if list.len() < update.count {
                return Err(shape("Index list is shorter than the update count."));
            }
            let mut out = Vec::new();
            out.try_reserve_exact(update.count)
                .map_err(|_| shape("KKT size does not fit in an index."))?;
            for index in list.iter().take(update.count) {
                if *index >= stored {
                    return Err(Error::Index);
                }
                out.push(*index);
            }
            Ok(Some(out))
        }
        None if update.count == stored => Ok(None),
        None => Ok(Some((0..update.count).collect())),
    }
}

fn factor_error(err: &factor::NumericError) -> Error {
    match err {
        factor::NumericError::ZeroPivot { pivot } => Error::ZeroPivot {
            code: -1,
            pivot: *pivot,
        },
        factor::NumericError::Overflow => shape("Factor workspace count does not fit."),
    }
}

fn factor_permuted(permuted: &Permuted, wide: usize) -> Result<Factored, Error> {
    let mut lnz = zero_ints(wide)?;
    let mut parents = zero_ints(wide)?;
    let iwork_len = wide
        .checked_mul(3)
        .ok_or_else(|| shape("KKT size does not fit in an index."))?;
    let mut iwork = zero_ints(iwork_len)?;
    let work = iwork
        .get_mut(..wide)
        .ok_or_else(|| shape("KKT size does not fit in an index."))?;
    let nnz = factor::elimination_tree(&permuted.p, &permuted.i, work, &mut lnz, &mut parents)
        .map_err(|code| Error::Tree { code })?;
    let lp_len = wide
        .checked_add(1)
        .ok_or_else(|| shape("KKT size does not fit in an index."))?;
    let mut l_p = zero_usize(lp_len)?;
    let mut l_i = zero_usize(nnz)?;
    let mut l_x = zeros(nnz)?;
    let mut d = zeros(wide)?;
    let mut dinv = zeros(wide)?;
    let mut bwork = zero_bytes(wide)?;
    let mut fwork = zeros(wide)?;
    let positive = factor::factor_numeric(&mut factor::Numeric {
        ap: &permuted.p,
        ai: &permuted.i,
        ax: &permuted.x,
        lnz: &lnz,
        etree: &parents,
        lp: &mut l_p,
        li: &mut l_i,
        lx: &mut l_x,
        d: &mut d,
        dinv: &mut dinv,
        bwork: &mut bwork,
        iwork: &mut iwork,
        fwork: &mut fwork,
    })
    .map_err(|err| factor_error(&err))?;
    Ok(Factored {
        l_p,
        l_i,
        l_x,
        d,
        dinv,
        etree: parents,
        lnz,
        iwork,
        bwork,
        fwork,
        positive,
    })
}

impl LinSys {
    /// Factor `[[P + sigma I, A^T], [A, -diag(1/rho)]]`.
    /// Polishing uses `sigma` on the lower diagonal and keeps no KKT matrix.
    /// A zero-length rho slice allocates an empty reciprocal vector.
    /// No slice leaves that vector null.
    ///
    /// # Errors
    /// Returns a shape error, an AMD code, or a factor code.
    /// A factor error leaves no solver. C init then returns code 4.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// assert_eq!(solver.state().n, 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use = "a factor error drops the solver"]
    pub fn new(
        p: &CscMatrix,
        a: &CscMatrix,
        rho_vec: Option<&[f64]>,
        sigma: f64,
        rho: f64,
        polishing: bool,
    ) -> Result<Self, Error> {
        Self::from_parts(
            (p, p.values()),
            (a, a.values()),
            rho_vec,
            sigma,
            rho,
            polishing,
        )
    }

    /// Build from patterns and separate values, so the caller needs no matrix copy.
    pub(crate) fn from_parts(
        (p, p_values): (&CscMatrix, &[f64]),
        (a, a_values): (&CscMatrix, &[f64]),
        rho_vec: Option<&[f64]>,
        sigma: f64,
        rho: f64,
        polishing: bool,
    ) -> Result<Self, Error> {
        let variables = p.cols();
        let constraints = a.rows();
        let wide = variables
            .checked_add(constraints)
            .ok_or_else(|| shape("KKT size does not fit in an index."))?;
        if polishing && rho_vec.is_some() {
            return Err(shape(
                "Polishing rejects a rho vector. Supply scalar rho only.",
            ));
        }
        let rho_inv = 1.0 / rho;
        let rho_inv_vec = match rho_vec {
            Some(values) if values.len() != constraints => {
                return Err(shape("Rho vector length must equal the row count."));
            }
            Some(values) => Some(values.iter().map(|value| 1.0 / *value).collect::<Vec<_>>()),
            None => None,
        };
        let scalar = if polishing { sigma } else { rho_inv };
        let kkt = kkt::assemble(
            Block {
                pattern: p,
                values: p_values,
            },
            Block {
                pattern: a,
                values: a_values,
            },
            sigma,
            rho_inv_vec.as_deref(),
            scalar,
        )
        .map_err(|err| matrix_error(&err))?;
        let (permuted, [p_to, a_to, rho_to]) = permute_matrix(kkt)?;
        let factored = factor_permuted(&permuted, wide)?;
        let positive = factored.positive;
        if positive < variables {
            return Err(Error::Nonconvex {
                code: -2,
                positive_pivots: positive,
            });
        }
        let keep = !polishing;
        let pattern = |matrix: &CscMatrix| {
            keep.then(|| matrix.pattern_only(matrix.triangle()))
                .transpose()
                .map_err(|err| matrix_error(&err))
        };
        Ok(Self {
            n: variables,
            m: constraints,
            wide,
            sigma,
            rho_inv,
            polishing,
            perm_p: if keep { permuted.p } else { Vec::new() },
            perm_i: if keep { permuted.i } else { Vec::new() },
            perm_x: if keep { permuted.x } else { Vec::new() },
            p_to_kkt: keep.then_some(p_to),
            a_to_kkt: keep.then_some(a_to),
            rho_to_kkt: keep.then_some(rho_to),
            p_pattern: pattern(p)?,
            a_pattern: pattern(a)?,
            l_p: factored.l_p,
            l_i: factored.l_i,
            l_x: factored.l_x,
            d: factored.d,
            dinv: factored.dinv,
            perm: permuted.perm,
            etree: factored.etree,
            lnz: factored.lnz,
            rho_inv_vec,
            bp: zeros(wide)?,
            sol: zeros(wide)?,
            iwork: factored.iwork,
            bwork: factored.bwork,
            fwork: factored.fwork,
        })
    }

    /// Borrow the arrays recorded after init and after each later call.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// assert_eq!(solver.state().m, 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn state(&self) -> State<'_> {
        State {
            n: self.n,
            m: self.m,
            sigma: self.sigma,
            rho_inv: self.rho_inv,
            kkt: self.kkt_view(),
            p_to_kkt: self.p_to_kkt.as_deref(),
            a_to_kkt: self.a_to_kkt.as_deref(),
            rho_to_kkt: self.rho_to_kkt.as_deref(),
            l_rows: self.wide,
            l_cols: self.wide,
            l_col_ptr: &self.l_p,
            l_row_idx: &self.l_i,
            l_values: &self.l_x,
            d: &self.d,
            dinv: &self.dinv,
            perm: &self.perm,
            etree: &self.etree,
            lnz: &self.lnz,
            rho_inv_vec: self.rho_inv_vec.as_deref(),
            bp: &self.bp,
            sol: &self.sol,
            iwork: &self.iwork,
            bwork: &self.bwork,
            fwork: &self.fwork,
        }
    }

    /// Solve the KKT system and write C's updated right-hand side.
    /// The iteration argument is unused, as in the direct solver.
    ///
    /// # Errors
    /// Returns a shape error when the right-hand side length differs.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let mut solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// let mut rhs = [3.0];
    /// assert_eq!(solver.solve(&mut rhs, 0)?, 0);
    /// let bits: Vec<u64> = rhs.iter().map(|value| value.to_bits()).collect();
    /// assert_eq!(bits, [1.0_f64.to_bits()]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use = "the return code is zero only after a completed solve"]
    pub fn solve(&mut self, rhs: &mut [f64], _admm_iter: i64) -> Result<i64, Error> {
        if rhs.len() != self.wide {
            return Err(shape("Right-hand side length must equal n plus m."));
        }
        self.gather(rhs)?;
        // `new` returns only after a complete factor, and a later refactor writes
        // the same pattern, so L needs no check here.
        qdldl::solve_factored(&self.l_p, &self.l_i, &self.l_x, &self.dinv, &mut self.bp);
        if self.polishing {
            self.scatter(true, rhs)?;
        } else {
            self.scatter(false, rhs)?;
            self.write_back(rhs)?;
        }
        Ok(0)
    }

    /// Replace selected P and A values, then factor the same pattern.
    ///
    /// # Errors
    /// Returns a shape or index error before the factor when a count is invalid.
    /// A zero pivot or a short positive-pivot count returns `Ok(1)` and keeps the solver.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::linsys::{LinSys, MatrixUpdate};
    /// use osqp::{CscMatrix, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let mut solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// let code = solver.update_matrices(
    ///     MatrixUpdate::new(&[], None, 0),
    ///     MatrixUpdate::new(&[], None, 0),
    /// )?;
    /// assert_eq!(code, 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use = "a return of one keeps the previous factor"]
    pub fn update_matrices(
        &mut self,
        p_update: MatrixUpdate<'_>,
        a_update: MatrixUpdate<'_>,
    ) -> Result<i64, Error> {
        // Check both selections before the first write.
        let p_chosen = self.selection(self.p_pattern.as_ref(), p_update)?;
        let a_chosen = self.selection(self.a_pattern.as_ref(), a_update)?;
        if p_update.count != 0 {
            kkt::write_p(
                &mut self.perm_x,
                self.p_to_kkt.as_ref().ok_or(Error::Index)?,
                self.p_pattern.as_ref().ok_or(Error::Index)?,
                p_update.values,
                p_chosen.as_deref(),
                self.sigma,
            )
            .map_err(|err| matrix_error(&err))?;
        }
        if a_update.count != 0 {
            kkt::write_a(
                &mut self.perm_x,
                self.a_to_kkt.as_ref().ok_or(Error::Index)?,
                a_update.values,
                a_chosen.as_deref(),
            )
            .map_err(|err| matrix_error(&err))?;
        }
        self.refactor_status(true)
    }

    /// Replace the lower diagonal with a new reciprocal rho, then factor.
    ///
    /// # Errors
    /// Returns a shape error when the vector length differs or polishing has no KKT matrix.
    /// A negative factor code returns `Ok(1)` and keeps the solver.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let mut solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// assert_eq!(solver.update_rho_vec(None, 1.0)?, 0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use = "a return of one keeps the previous factor"]
    pub fn update_rho_vec(&mut self, rho_vec: Option<&[f64]>, rho_sc: f64) -> Result<i64, Error> {
        if self.polishing {
            return Err(shape("Polishing keeps no KKT matrix. Skip this update."));
        }
        if self.rho_inv_vec.is_some() {
            let Some(values) = rho_vec else {
                return Err(shape("Rho vector length must equal the constraint count."));
            };
            if values.len() != self.m {
                return Err(shape("Rho vector length must equal the constraint count."));
            }
            let inverse = self.rho_inv_vec.as_mut().ok_or(Error::Index)?;
            for (slot, value) in inverse.iter_mut().zip(values) {
                *slot = 1.0 / *value;
            }
        } else {
            self.rho_inv = 1.0 / rho_sc;
        }
        kkt::write_param2(
            &mut self.perm_x,
            self.rho_to_kkt.as_ref().ok_or(Error::Index)?,
            self.rho_inv_vec.as_deref(),
            self.rho_inv,
        )
        .map_err(|err| matrix_error(&err))?;
        self.refactor_status(false)
    }

    /// Ignore a primal warm start. Direct factors do not use it.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// solver.warm_start(&[0.0]);
    /// assert_eq!(solver.state().sigma.to_bits(), 1.0_f64.to_bits());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    pub fn warm_start(&self, _primal: &[f64]) {
        let _ = self.wide;
    }

    /// Ignore a settings update. Stored sigma and rho stay unchanged.
    ///
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// use osqp::{CscMatrix, Triangle, linsys::LinSys};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let solver = LinSys::new(&p, &a, None, 1.0, 1.0, false)?;
    /// solver.update_settings(5.0, 5.0);
    /// assert_eq!(solver.state().sigma.to_bits(), 1.0_f64.to_bits());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    pub fn update_settings(&self, _sigma: f64, _rho: f64) {
        let _ = self.wide;
    }

    fn kkt_view(&self) -> Option<CscView<'_>> {
        if self.polishing {
            return None;
        }
        Some(CscView {
            rows: self.wide,
            cols: self.wide,
            col_ptr: &self.perm_p,
            row_idx: &self.perm_i,
            values: &self.perm_x,
        })
    }

    fn gather(&mut self, rhs: &[f64]) -> Result<(), Error> {
        for j in 0..self.wide {
            let column = *self.perm.get(j).ok_or(Error::Index)?;
            let value = *rhs.get(column).ok_or(Error::Index)?;
            *self.bp.get_mut(j).ok_or(Error::Index)? = value;
        }
        Ok(())
    }

    fn scatter(&mut self, into_rhs: bool, rhs: &mut [f64]) -> Result<(), Error> {
        for j in 0..self.wide {
            let column = *self.perm.get(j).ok_or(Error::Index)?;
            let value = *self.bp.get(j).ok_or(Error::Index)?;
            if into_rhs {
                *rhs.get_mut(column).ok_or(Error::Index)? = value;
            } else {
                *self.sol.get_mut(column).ok_or(Error::Index)? = value;
            }
        }
        Ok(())
    }

    fn write_back(&mut self, rhs: &mut [f64]) -> Result<(), Error> {
        for j in 0..self.n {
            let value = *self.sol.get(j).ok_or(Error::Index)?;
            *rhs.get_mut(j).ok_or(Error::Index)? = value;
        }
        for j in 0..self.m {
            let index = self.n.checked_add(j).ok_or(Error::Index)?;
            let weight = if self.rho_inv_vec.is_some() {
                *self
                    .rho_inv_vec
                    .as_ref()
                    .and_then(|values| values.get(j))
                    .ok_or(Error::Index)?
            } else {
                self.rho_inv
            };
            let extra = *self.sol.get(index).ok_or(Error::Index)?;
            let slot = rhs.get_mut(index).ok_or(Error::Index)?;
            *slot += weight * extra;
        }
        Ok(())
    }

    fn selection(
        &self,
        pattern: Option<&CscMatrix>,
        update: MatrixUpdate<'_>,
    ) -> Result<Option<Vec<usize>>, Error> {
        if self.polishing {
            return Err(shape("Polishing keeps no KKT matrix. Skip this update."));
        }
        if update.count == 0 {
            return Ok(None);
        }
        indices(update, pattern.ok_or(Error::Index)?.row_idx().len())
    }

    fn refactor(&mut self) -> Result<usize, Error> {
        factor::factor_numeric(&mut factor::Numeric {
            ap: &self.perm_p,
            ai: &self.perm_i,
            ax: &self.perm_x,
            lnz: &self.lnz,
            etree: &self.etree,
            lp: &mut self.l_p,
            li: &mut self.l_i,
            lx: &mut self.l_x,
            d: &mut self.d,
            dinv: &mut self.dinv,
            bwork: &mut self.bwork,
            iwork: &mut self.iwork,
            fwork: &mut self.fwork,
        })
        .map_err(|err| factor_error(&err))
    }

    fn refactor_status(&mut self, require_variables: bool) -> Result<i64, Error> {
        match self.refactor() {
            Ok(positive) if !require_variables || positive == self.n => Ok(0),
            Ok(_) | Err(Error::ZeroPivot { .. }) => Ok(1),
            Err(err) => Err(err),
        }
    }
}
