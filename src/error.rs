// SPDX-License-Identifier: Apache-2.0
use thiserror::Error;

/// A rejected input or file read. No error is printed by the library.
///
/// ```
/// use osqp::{Error, Status};
/// assert!(matches!(Status::try_from(0), Err(Error::Status { value: 0 })));
/// ```
#[derive(Debug, Error)]
#[non_exhaustive]
pub enum Error {
    /// The input file could not be read.
    #[error("Cannot read case; check the file and its access rights: {0}")]
    Io(#[from] std::io::Error),
    /// A case token, label, count, or call is invalid.
    #[error("Invalid case data: {detail}; use the reference case format")]
    Format {
        /// The failed format rule.
        detail: String,
    },
    /// Matrix or vector dimensions do not agree.
    #[error("Invalid shape: {detail}; supply matching dimensions and lengths")]
    Shape {
        /// The failed shape rule.
        detail: &'static str,
    },
    /// CSC pointers have the wrong length, order, or endpoint.
    #[error(
        "Invalid column pointers; start at zero, use monotone offsets, and end at the entry count"
    )]
    ColumnPointers,
    /// A row, column, or entry count does not fit in the index width.
    #[error("Index count overflow; use fewer rows, columns, or stored entries")]
    IndexCount,
    /// A row or column index exceeds its dimension.
    #[error("Matrix index is out of range; use indices below each dimension")]
    IndexRange,
    /// Entries are duplicated or not sorted by column and row.
    #[error("Invalid matrix entry order; sort by column then row and remove duplicates")]
    EntryOrder,
    /// P has a stored entry below its diagonal.
    #[error("P is not upper triangular; supply only its upper triangle")]
    LowerTriangle,
    /// P has two different values for the same pair of variables.
    #[error(
        "P is not symmetric at row {row} and column {col}; supply equal values or one triangle"
    )]
    Asymmetric {
        /// Row in the upper triangle.
        row: usize,
        /// Column in the upper triangle.
        col: usize,
    },
    /// A numeric input is not finite.
    #[error("Nonfinite value in {field}; supply finite input values")]
    NonFinite {
        /// The input that contains the value.
        field: &'static str,
    },
    /// A lower bound is greater than its upper bound.
    #[error(
        "Problem data validation. Lower bound at index {index} is greater than upper bound: {lower:e} > {upper:e}; supply lower <= upper"
    )]
    Bounds {
        /// Constraint offset.
        index: usize,
        /// Rejected lower bound.
        lower: f64,
        /// Rejected upper bound.
        upper: f64,
    },
    /// A setting fails a source validation rule.
    #[error("Solver settings validation. {reason}; correct setting {field}")]
    Setting {
        /// OSQP field name.
        field: &'static str,
        /// Original diagnostic, or a finite-input rule from the driver.
        reason: &'static str,
    },
    /// A status number has no OSQP variant.
    #[error("Unknown status {value}; use an OSQP status from 1 through 11")]
    Status {
        /// Rejected code.
        value: i64,
    },
    /// Polish factorization failed; the solve information records polish status -2.
    #[error(
        "Polish linear system returned C code {code}; use well-conditioned convex data: {source}"
    )]
    PolishLinearSystem {
        /// Global C initialization code (4 for a failed KKT factorization).
        code: i64,
        /// Backend failure with its local code and context.
        #[source]
        source: crate::linsys::Error,
    },
    /// A public update returned a local C code and diagnostic.
    #[error("Update returned C code {code}: {text}; correct the update input")]
    Update {
        /// Local C return code.
        code: i64,
        /// Diagnostic from the matching C update path.
        text: &'static str,
    },
    /// A checked operation in an update failed in the direct solver.
    #[error("Cannot update the linear system; check the matrix values: {source}")]
    UpdateLinearSystem {
        /// Backend failure and its context.
        #[source]
        source: crate::linsys::Error,
    },
}

impl Error {
    /// Return the global C setup code and text for a rejected input.
    ///
    /// I/O, parsing, and status errors have no C setup counterpart.
    ///
    /// ```
    /// let error = osqp::Error::LowerTriangle;
    /// assert_eq!(error.setup_error(), Some((1, "Problem data validation.")));
    /// ```
    #[must_use]
    pub fn setup_error(&self) -> Option<(i64, &'static str)> {
        match self {
            Self::Setting { .. } => Some((2, "Solver settings validation.")),
            Self::Shape { .. }
            | Self::ColumnPointers
            | Self::IndexCount
            | Self::IndexRange
            | Self::EntryOrder
            | Self::LowerTriangle
            | Self::Asymmetric { .. }
            | Self::NonFinite { .. }
            | Self::Bounds { .. } => Some((1, "Problem data validation.")),
            Self::Io(_)
            | Self::Format { .. }
            | Self::Status { .. }
            | Self::PolishLinearSystem { .. }
            | Self::Update { .. }
            | Self::UpdateLinearSystem { .. } => None,
        }
    }

    /// Return the C code and text for a rejected public update.
    ///
    /// Rust-only backend checks have no C call counterpart.
    ///
    /// ```
    /// let error = osqp::Error::Update { code: 1, text: "rho must be positive" };
    /// assert_eq!(error.call_error(), Some((1, "rho must be positive")));
    /// ```
    #[must_use]
    pub fn call_error(&self) -> Option<(i64, &'static str)> {
        match self {
            Self::Update { code, text } => Some((*code, *text)),
            _ => self.setup_error(),
        }
    }
}
