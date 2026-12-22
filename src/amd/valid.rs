// SPDX-License-Identifier: Apache-2.0
use super::{Error, at, idx, invalid, outside, u};

/// Successful C validation status.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::amd::valid(1, 1, &[0, 1], &[0])?, osqp::amd::Validity::Sorted);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Validity {
    /// C status 0: sorted columns with no duplicates.
    Sorted,
    /// C status 1: ordering must preprocess the pattern first.
    Jumbled,
}

/// Check the raw signed CSC pattern, including Rust slice bounds.
/// # Errors
/// Returns C invalid input as `Error::Invalid`.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() {
/// assert!(osqp::amd::valid(1, 1, &[1, 1], &[]).is_err());
/// # }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn valid(rows: i64, cols: i64, ap: &[i64], ai: &[i64]) -> Result<Validity, Error> {
    if rows < 0
        || cols < 0
        || usize::try_from(cols).ok().and_then(|n| n.checked_add(1)) != Some(ap.len())
    {
        return Err(invalid("dimensions or column pointer length"));
    }
    let cols_us = usize::try_from(cols).map_err(|_| super::no_fit())?;
    let nz = *at(ap, cols_us)?;
    if *at(ap, 0)? != 0 || nz < 0 || usize::try_from(nz).map_or(true, |nz| nz > ai.len()) {
        return Err(invalid("first or final column pointer"));
    }
    let mut result = Validity::Sorted;
    for window in ap.windows(2) {
        let (p1, p2) = match window {
            [p1, p2] => (*p1, *p2),
            _ => return Err(invalid("decreasing column pointers")),
        };
        if p1 < 0 || p1 > p2 || p2 > nz {
            return Err(invalid("decreasing column pointers"));
        }
        let column = ai.get(idx(p1)?..idx(p2)?).ok_or_else(outside)?;
        let mut ilast = -1;
        for &i in column {
            if i < 0 || i >= rows {
                return Err(invalid("row index out of range"));
            }
            if i <= ilast {
                result = Validity::Jumbled;
            }
            ilast = i;
        }
    }
    Ok(result)
}

/// Owned square pattern; jumbled columns are allowed for preprocessing.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let p = osqp::amd::Pattern::new(1, vec![0, 1], vec![0])?;
/// assert_eq!(p.size(), 1);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Pattern {
    pub(super) n: i64,
    pub(super) ap: Vec<i64>,
    pub(super) ai: Vec<i64>,
    pub(super) validity: Validity,
}

impl Pattern {
    /// Validate raw signed CSC storage.
    /// # Errors
    /// Returns invalid-input or size-overflow errors before any traversal.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() {
    /// assert!(osqp::amd::Pattern::new(-1, vec![0], vec![]).is_err());
    /// # }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    pub fn new(n: i64, ap: Vec<i64>, ai: Vec<i64>) -> Result<Self, Error> {
        let validity = valid(n, n, &ap, &ai)?;
        super::workspace(u(n), ai.len(), 0)?;
        Ok(Self {
            n,
            ap,
            ai,
            validity,
        })
    }

    /// Number of rows and columns.
    /// ```
    /// # #[cfg(feature = "internals")]
    /// # fn main() { (|| {
    /// assert_eq!(osqp::amd::Pattern::new(0, vec![0], vec![])?.size(), 0);
    /// # Ok::<(), osqp::amd::Error>(())
    /// # })().unwrap(); }
    /// # #[cfg(not(feature = "internals"))] fn main() {}
    /// ```
    #[must_use]
    pub fn size(&self) -> usize {
        u(self.n)
    }

    pub(super) fn sorted(&self) -> Result<(), Error> {
        if self.validity != Validity::Sorted {
            return Err(invalid("sorted columns required"));
        }
        Ok(())
    }
}
