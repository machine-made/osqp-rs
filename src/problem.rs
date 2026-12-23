// SPDX-License-Identifier: Apache-2.0
#![expect(
    clippy::many_single_char_names,
    reason = "P, q, A, l, u, n, and m follow the source problem notation"
)]
use std::{path::Path, str::FromStr};

use crate::{CscMatrix, Error, SettingsValues, Triangle, Triplet, scaling::INFINITY};

/// A validated quadratic program with immutable problem data.
///
/// ```
/// use osqp::{CscMatrix, Problem, Triangle};
/// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
/// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
/// let problem = Problem::new(p, vec![1.0], a, vec![], vec![])?;
/// assert_eq!(problem.n(), 1);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Problem {
    p: CscMatrix,
    q: Vec<f64>,
    a: CscMatrix,
    l: Vec<f64>,
    u: Vec<f64>,
}

impl Problem {
    /// Validate dimensions, upper triangular P, finite vectors, and bounds.
    ///
    /// # Errors
    /// Returns a shape, triangle, finite-value, or bounds error.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(Problem::new(p, vec![1.0], a, vec![], vec![])?.n(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    pub fn new(
        p: CscMatrix,
        q: Vec<f64>,
        a: CscMatrix,
        l: Vec<f64>,
        u: Vec<f64>,
    ) -> Result<Self, Error> {
        let n = q.len();
        let m = l.len();
        if n == 0
            || p.rows() != n
            || p.cols() != n
            || a.rows() != m
            || a.cols() != n
            || u.len() != m
        {
            return Err(Error::Shape {
                detail: "n must be positive; P, A, q, l, and u must agree",
            });
        }
        if p.to_triplets().iter().any(|&(row, col, _)| row > col) {
            return Err(Error::LowerTriangle);
        }
        for (field, values) in [("q", &q), ("l", &l), ("u", &u)] {
            if values.iter().any(|v| !v.is_finite()) {
                return Err(Error::NonFinite { field });
            }
        }
        for (index, (&lower, &upper)) in l.iter().zip(&u).enumerate() {
            if lower > upper {
                return Err(Error::Bounds {
                    index,
                    lower,
                    upper,
                });
            }
        }
        Ok(Self { p, q, a, l, u })
    }
    /// Build a problem from plain data.
    ///
    /// It gives the same problem as [`Problem::new`], with fewer rules for the caller:
    ///
    /// - Matrix entries can have any order. Entries at the same place are added.
    /// - `p` can hold the upper triangle, the lower triangle, or both.
    /// - An infinite bound means no bound. It is stored as 1e30, the value OSQP uses.
    ///
    /// The lengths of `q` and `l` set the number of variables and constraints.
    ///
    /// # Errors
    /// Returns an error for a wrong length or index, for a P that is not symmetric, for
    /// NaN, for an infinite cost or matrix value, and for a lower bound above its upper
    /// bound. A lower bound of plus infinity or an upper bound of minus infinity is
    /// rejected.
    ///
    /// ```
    /// use osqp::{Problem, Settings, setup};
    /// // Minimize x0^2 + x1^2 - 4 x1 subject to x0 + x1 <= 1.
    /// let problem = Problem::from_entries(
    ///     &[(1, 1, 2.0), (0, 0, 2.0)],
    ///     vec![0.0, -4.0],
    ///     &[(0, 1, 1.0), (0, 0, 1.0)],
    ///     vec![f64::NEG_INFINITY],
    ///     vec![1.0],
    /// )?;
    /// let mut solver = setup(problem, Settings::default())?;
    /// solver.solve()?;
    /// let x = solver.get_solution()?.x.ok_or("no answer")?;
    /// assert!((x[0] + 0.5).abs() < 1e-2 && (x[1] - 1.5).abs() < 1e-2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_entries(
        p: &[Triplet],
        q: Vec<f64>,
        a: &[Triplet],
        l: Vec<f64>,
        u: Vec<f64>,
    ) -> Result<Self, Error> {
        let (n, m) = (q.len(), l.len());
        Self::new(
            CscMatrix::from_entries(n, n, p, Triangle::Upper)?,
            q,
            CscMatrix::from_entries(m, n, a, Triangle::Full)?,
            open_bounds(l, f64::NEG_INFINITY),
            open_bounds(u, f64::INFINITY),
        )
    }

    /// Number of variables.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(Problem::new(p, vec![1.0], a, vec![], vec![])?.n(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn n(&self) -> usize {
        self.q.len()
    }
    /// Number of constraints.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(Problem::new(p, vec![1.0], a, vec![], vec![])?.m(), 0);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn m(&self) -> usize {
        self.l.len()
    }
    /// Quadratic cost matrix.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(Problem::new(p, vec![1.0], a, vec![], vec![])?.p().rows(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn p(&self) -> &CscMatrix {
        &self.p
    }
    /// Linear cost in original units.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// let bits: Vec<u64> = Problem::new(p, vec![1.0], a, vec![], vec![])?
    ///     .q()
    ///     .iter()
    ///     .map(|value| value.to_bits())
    ///     .collect();
    /// assert_eq!(bits, [1.0_f64.to_bits()]);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn q(&self) -> &[f64] {
        &self.q
    }
    /// Constraint matrix.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert_eq!(Problem::new(p, vec![1.0], a, vec![], vec![])?.a().rows(), 0);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn a(&self) -> &CscMatrix {
        &self.a
    }
    /// Lower bounds in original units.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert!(Problem::new(p, vec![1.0], a, vec![], vec![])?.l().is_empty());
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn l(&self) -> &[f64] {
        &self.l
    }
    /// Upper bounds in original units.
    ///
    /// ```
    /// use osqp::{CscMatrix, Problem, Triangle};
    /// let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// let a = CscMatrix::from_triplets(0, 1, &[], Triangle::Full)?;
    /// assert!(Problem::new(p, vec![1.0], a, vec![], vec![])?.u().is_empty());
    /// # Ok::<(), osqp::Error>(())
    /// ```
    #[must_use]
    pub fn u(&self) -> &[f64] {
        &self.u
    }
}

/// Store the infinity that means "no bound" as 1e30 with the same sign.
/// Any other value stays, so that the caller's checks can reject it.
pub(crate) fn open_bounds(mut bounds: Vec<f64>, open: f64) -> Vec<f64> {
    for bound in &mut bounds {
        if bound.to_bits() == open.to_bits() {
            *bound = INFINITY.copysign(open);
        }
    }
    bounds
}

/// A vector selected by a reference update call.
///
/// ```
/// assert!(matches!(osqp::VectorTarget::Q, osqp::VectorTarget::Q));
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum VectorTarget {
    /// Linear cost, n entries.
    Q,
    /// Lower bounds, m entries.
    Lower,
    /// Upper bounds, m entries.
    Upper,
}

/// A matrix selected by a reference update call.
///
/// ```
/// assert!(matches!(osqp::MatrixTarget::P, osqp::MatrixTarget::P));
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MatrixTarget {
    /// Upper triangular cost matrix.
    P,
    /// Constraint matrix.
    A,
}

/// A parsed call, with rejected numeric arguments preserved for later parity.
///
/// ```
/// assert!(matches!(osqp::Call::ColdStart, osqp::Call::ColdStart));
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Call {
    /// Replace all entries of one vector.
    UpdateDataVec {
        /// Selected vector.
        target: VectorTarget,
        /// Replacement values.
        values: Vec<f64>,
    },
    /// Replace all stored matrix values without changing its pattern.
    UpdateDataMat {
        /// Selected matrix.
        target: MatrixTarget,
        /// Replacement values in CSC order.
        values: Vec<f64>,
    },
    /// Set rho; a nonpositive argument is kept for rejection tests.
    UpdateRho(f64),
    /// Ordered field updates, including repeats and rejected values.
    UpdateSettings(Vec<(String, f64)>),
    /// Set the primal iterate, the dual iterate, or both.
    WarmStart {
        /// n primal entries, if provided.
        x: Option<Vec<f64>>,
        /// m dual entries, if provided.
        y: Option<Vec<f64>>,
    },
    /// Reset iterates to zero.
    ColdStart,
}

/// A reference case before setup validation, including deliberate errors.
///
/// ```
/// // One variable and one constraint: minimize 0.5 x^2 + x subject to x >= 1.
/// let case: osqp::Case = concat!(
///     "OSQP_REFERENCE_V1\n1 1\n",
///     "P 1\n0 0 1\n",
///     "q 1\n",
///     "A 1\n0 0 1\n",
///     "l 1\n",
///     "u 1e+30\n",
///     "settings 0\n"
/// )
/// .parse()?;
/// assert_eq!(case.q.len(), 1);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Case {
    /// Upper triangular P.
    pub p: CscMatrix,
    /// Linear cost, n entries.
    pub q: Vec<f64>,
    /// Constraint matrix A.
    pub a: CscMatrix,
    /// Lower bounds, m entries; may exceed upper bounds in error cases.
    pub l: Vec<f64>,
    /// Upper bounds, m entries.
    pub u: Vec<f64>,
    /// Raw setup settings; driver default verbose is zero.
    pub settings: SettingsValues,
    /// Whether the driver first computes a previous solution.
    pub warm_start_previous: bool,
    /// None when there is no calls block; Some(empty) keeps a zero count.
    pub calls: Option<Vec<Call>>,
}

impl Case {
    /// Check setup data separately from the case syntax.
    ///
    /// # Errors
    /// Returns the same errors as `Problem::new`.
    ///
    /// ```
    /// // One variable and one constraint: minimize 0.5 x^2 + x subject to x >= 1.
    /// let case: osqp::Case = concat!(
    ///     "OSQP_REFERENCE_V1\n1 1\n",
    ///     "P 1\n0 0 1\n",
    ///     "q 1\n",
    ///     "A 1\n0 0 1\n",
    ///     "l 1\n",
    ///     "u 1e+30\n",
    ///     "settings 0\n"
    /// )
    /// .parse()?;
    /// assert_eq!(case.problem()?.n(), 1);
    /// # Ok::<(), osqp::Error>(())
    /// ```
    pub fn problem(&self) -> Result<Problem, Error> {
        Problem::new(
            self.p.clone(),
            self.q.clone(),
            self.a.clone(),
            self.l.clone(),
            self.u.clone(),
        )
    }
}

/// Read the finite, zero-based reference format without validating setup settings.
///
/// ```
/// // Write a one-variable case to a file, read it back, and remove the file.
/// let path = std::env::temp_dir().join(format!("osqp_read_case_{}.txt", std::process::id()));
/// std::fs::write(&path, concat!(
///     "OSQP_REFERENCE_V1\n1 1\n",
///     "P 1\n0 0 1\n",
///     "q 1\n",
///     "A 1\n0 0 1\n",
///     "l 1\n",
///     "u 1e+30\n",
///     "settings 0\n"
/// ))?;
/// let case = osqp::read_case(&path);
/// std::fs::remove_file(&path)?;
/// assert_eq!(case?.problem()?.n(), 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
/// Returns typed I/O, format, dimension, or matrix validation errors.
pub fn read_case(path: impl AsRef<Path>) -> Result<Case, Error> {
    std::fs::read_to_string(path)?.parse()
}

impl FromStr for Case {
    type Err = Error;

    fn from_str(input: &str) -> Result<Self, Error> {
        let mut reader = Reader { rest: input };
        reader.label("OSQP_REFERENCE_V1")?;
        let n = reader.count()?;
        let m = reader.count()?;
        if n == 0 || n > 10_000 || m > 10_000 {
            return Err(format_error("invalid case size"));
        }
        let p = reader.matrix("P", n, n, Triangle::Upper)?;
        let q = reader.vector("q", n)?;
        let a = reader.matrix("A", m, n, Triangle::Full)?;
        let l = reader.vector("l", m)?;
        let u = reader.vector("u", m)?;
        reader.label("settings")?;
        let mut settings = SettingsValues {
            verbose: 0,
            ..SettingsValues::default()
        };
        let mut warm_start_previous = false;
        for _ in 0..reader.count()? {
            let name = reader.word()?;
            let value = reader.number()?;
            if name == "warm_start_previous" {
                #[expect(
                    clippy::float_cmp,
                    reason = "The driver accepts only the exact integer flags zero and one"
                )]
                if value != 0.0 && value != 1.0 {
                    return Err(format_error("invalid previous warm start flag"));
                }
                warm_start_previous = value != 0.0;
            } else {
                settings.set(name, value)?;
            }
        }
        let calls = if reader.rest.trim().is_empty() {
            None
        } else {
            reader.label("calls")?;
            let count = reader.count()?;
            // Each call stays on one line so extra values cannot become another call.
            let lines: Vec<_> = reader
                .rest
                .lines()
                .filter(|line| !line.is_empty())
                .collect();
            if lines.len() != count {
                return Err(format_error("call count differs from line count"));
            }
            let mut calls = Vec::new();
            for line in lines {
                if line.len() >= 1_048_575 {
                    return Err(format_error("call line is too long"));
                }
                calls.push(parse_call(line, &p, &a, n, m)?);
            }
            Some(calls)
        };
        Ok(Self {
            p,
            q,
            a,
            l,
            u,
            settings,
            warm_start_previous,
            calls,
        })
    }
}

fn format_error(detail: impl Into<String>) -> Error {
    Error::Format {
        detail: detail.into(),
    }
}

struct Reader<'a> {
    rest: &'a str,
}

impl<'a> Reader<'a> {
    fn word(&mut self) -> Result<&'a str, Error> {
        let rest = self.rest.trim_start();
        if rest.is_empty() {
            return Err(format_error("missing token"));
        }
        let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
        self.rest = &rest[end..];
        Ok(&rest[..end])
    }
    fn label(&mut self, expected: &str) -> Result<(), Error> {
        let actual = self.word()?;
        if actual != expected {
            return Err(format_error(format!("expected {expected}, found {actual}")));
        }
        Ok(())
    }
    fn count(&mut self) -> Result<usize, Error> {
        let count = self
            .word()?
            .parse::<usize>()
            .map_err(|_| format_error("invalid case count"))?;
        if count > 1_000_000 {
            return Err(format_error("case count exceeds 1000000"));
        }
        Ok(count)
    }
    fn number(&mut self) -> Result<f64, Error> {
        let value = self
            .word()?
            .parse::<f64>()
            .map_err(|_| format_error("invalid case number"))?;
        if !value.is_finite() {
            return Err(Error::NonFinite { field: "case" });
        }
        Ok(value)
    }
    fn numbers(&mut self, count: usize) -> Result<Vec<f64>, Error> {
        (0..count).map(|_| self.number()).collect()
    }
    fn vector(&mut self, name: &str, count: usize) -> Result<Vec<f64>, Error> {
        self.label(name)?;
        self.numbers(count)
    }
    fn matrix(
        &mut self,
        name: &str,
        rows: usize,
        cols: usize,
        triangle: Triangle,
    ) -> Result<CscMatrix, Error> {
        self.label(name)?;
        let mut entries = Vec::new();
        for _ in 0..self.count()? {
            entries.push((self.count()?, self.count()?, self.number()?));
        }
        CscMatrix::from_triplets(rows, cols, &entries, triangle)
    }
}

fn parse_call(line: &str, p: &CscMatrix, a: &CscMatrix, n: usize, m: usize) -> Result<Call, Error> {
    let mut r = Reader { rest: line };
    let call = match r.word()? {
        "cold_start" => Call::ColdStart,
        "update_rho" => Call::UpdateRho(r.number()?),
        "update_settings" => {
            let mut updates = Vec::new();
            let mut check = SettingsValues::default();
            for _ in 0..r.count()? {
                let name = r.word()?;
                let value = r.number()?;
                check.set(name, value)?;
                updates.push((name.to_owned(), value));
            }
            Call::UpdateSettings(updates)
        }
        "warm_start" => {
            let target = r.word()?;
            if !["x", "y", "xy"].contains(&target) {
                return Err(format_error("invalid warm start target"));
            }
            let x = if target == "x" || target == "xy" {
                Some(r.numbers(n)?)
            } else {
                None
            };
            let y = if target == "y" || target == "xy" {
                Some(r.numbers(m)?)
            } else {
                None
            };
            Call::WarmStart { x, y }
        }
        "update_data_vec" => {
            let (target, count) = match r.word()? {
                "q" => (VectorTarget::Q, n),
                "l" => (VectorTarget::Lower, m),
                "u" => (VectorTarget::Upper, m),
                _ => return Err(format_error("invalid vector target")),
            };
            Call::UpdateDataVec {
                target,
                values: r.numbers(count)?,
            }
        }
        "update_data_mat" => {
            let (target, matrix) = match r.word()? {
                "P" => (MatrixTarget::P, p),
                "A" => (MatrixTarget::A, a),
                _ => return Err(format_error("invalid matrix target")),
            };
            if r.count()? != matrix.values().len() {
                return Err(format_error("matrix update must keep the pattern"));
            }
            let mut values = Vec::new();
            for (row, col, _) in matrix.to_triplets() {
                if r.count()? != row || r.count()? != col {
                    return Err(format_error("matrix update must keep the pattern"));
                }
                values.push(r.number()?);
            }
            Call::UpdateDataMat { target, values }
        }
        _ => return Err(format_error("unknown call")),
    };
    if !r.rest.trim().is_empty() {
        return Err(format_error("extra call data"));
    }
    Ok(call)
}
