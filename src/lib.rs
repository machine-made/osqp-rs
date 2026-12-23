// SPDX-License-Identifier: Apache-2.0
#![forbid(unsafe_code)]
//! A pure Rust port of the OSQP 1.0.0 quadratic program solver.
//!
//! The solver minimizes `0.5 x' P x + q' x` subject to `l <= A x <= u`, where P is
//! positive semidefinite and stored as its upper triangle. [`setup`] checks the
//! data and factors the KKT matrix. [`Solver::solve`] runs the ADMM iteration of
//! the direct solver. [`Solver::get_solution`] returns x and y, or an
//! infeasibility certificate. [`Problem::from_entries`] takes matrix entries in any
//! order and infinite bounds. [`SolverOptions`] holds the settings with Rust types.
//! [`Problem::measure`] measures an answer apart from the solver. Updates, warm starts,
//! cold starts, and polishing are methods and settings of [`Solver`].
//!
//! ```
//! use osqp::{CscMatrix, Problem, Settings, SettingsValues, Status, Triangle, setup};
//!
//! // Minimize 0.5 x^2 + x subject to x >= 1. The answer is x = 1 and y = -2.
//! let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
//! let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
//! let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
//! let mut values = SettingsValues::default();
//! values.eps_abs = 1e-8;
//! values.eps_rel = 1e-8;
//! let mut solver = setup(problem, Settings::new(values)?)?;
//! assert_eq!(solver.solve()?.status_val, Status::Solved);
//! let solution = solver.get_solution()?;
//! let (x, y) = (solution.x.unwrap_or_default(), solution.y.unwrap_or_default());
//! assert!((x[0] - 1.0).abs() < 1e-4 && (y[0] + 2.0).abs() < 1e-4);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! The modules `vector`, `csc_math`, `csc_utils`, `qdldl`, `kkt`, `amd`, and
//! `linsys` are the entry points of the parity tests, one per routine of the C
//! source. The `internals` feature exposes them to the parity tests. They carry
//! no stability promise. A program needs only [`setup`] and [`Solver`].
//!
//! # Contract
//!
//! Class: production kernel
//!
//! ## Purpose
//!
//! The crate solves convex quadratic programs with the OSQP 1.0.0 direct solver.
//! It reads reference cases.
//! It validates settings, problem shapes, and compressed sparse columns.
//! It runs setup, solve, updates, starts, and polishing.
//! `CONTRACT.md` holds the calls and the units.
//! The modules `vector`, `csc_math`, `csc_utils`, `qdldl`, `kkt`, `amd`, and `linsys` are public with `internals`.
//! Each C routine there is a parity-tested entry point named in `CONTRACT.md`.
//! These entry points carry no stability promise.
//!
//! ## Invariants
//!
//! Matrices keep sorted entries and finite values.
//! P stores its upper triangle.
//! Values use double precision.
//! Conversions keep value bits and input order.
//! Vector and CSC kernels preserve the C operation order.
//! Kernel value slices accept nonfinite intermediate values.
//! Matrix patterns remain validated.
//! NaNs compare as a class.
//! Every other result has the exact C bits on the frozen kernel corpus.
//! QDLDL factors upper matrices without permutation, in the same C order.
//! Its five routines have separate exact-bit reference tests.
//! CSC helpers and upper KKT assembly preserve the C entry order and the C value order.
//! Permutation results keep raw unsorted rows beside a validated pattern.
//! KKT updates check the original pattern before they change numerical values.
//! AMD orders square patterns with the pinned C tie breaks and work arrays.
//! Nine leaf routines and all 398 original solver ordering calls have separate exact reference tests.
//! The pinned C order can differ for a pattern and its transpose.
//! The crate makes no transpose-invariance claim.
//! The QDLDL linear-system wrapper factors the permuted KKT matrix.
//! Init, solve, matrix updates, and rho updates keep the C operation order.
//! Settings updates and warm starts do not change the factor.
//!
//! ## Error model
//!
//! Errors are typed.
//! The library never prints an error.
//! Parsing keeps rejected setup inputs for reference tests.
//! Validation is a separate step.
//! Empty factors and invalid patterns return typed errors.
//! Failures return typed errors that record the C codes.
//!
//! ## Determinism class
//!
//! Results are bit-identical across runs and thread counts on one CPU type.
//! No code path uses threads.
//!
//! ## Unsafe leaves
//!
//! The crate has no unsafe code.
//!
//! ## Features
//!
//! The `internals` feature exposes parity hooks for tests and benchmarks.
//! It is off by default. There is no C backend.
//!
//! ## What is not proven
//!
//! Bit equality with the C reference holds for the frozen cases only.
//! They are generated problems of up to 300 variables.
//! Statuses 8 (time limit) and 10 (interrupted) are outside the frozen build. Only a monitor
//! passed to `Solver::solve_with` returns them.
//! The indirect solver, the derivative and code generation paths, and GPU algebra are not ported.
//! Setup does not check convexity, and convergence is not proven for any problem.
//! On 246 timed pairs, the median Rust / C -O2 ratios are 1.243 for setup and
//! 1.220 for solve. Peak memory is at most 1.2 times the C peak on 315 real runs.
//! See `docs/PERFORMANCE.md` for
//! the method, range, and limits of these measurements.
//!
//! ```
//! use osqp::{Settings, SettingsValues, Status};
//! let settings = Settings::new(SettingsValues::default())?;
//! assert_eq!(settings.values().max_iter, 4000);
//! assert_eq!(Status::try_from(1)?, Status::Solved);
//! # Ok::<(), osqp::Error>(())
//! ```

mod accuracy;
mod admm;
#[cfg(feature = "internals")]
pub mod amd;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod amd;
mod csc;
#[cfg(feature = "internals")]
pub mod csc_math;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod csc_math;
#[cfg(feature = "internals")]
pub mod csc_utils;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod csc_utils;
mod error;
mod info;
#[cfg(feature = "internals")]
pub mod kkt;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod kkt;
#[cfg(feature = "internals")]
pub mod linsys;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod linsys;
mod options;
mod polish;
mod problem;
mod progress;
#[cfg(feature = "internals")]
pub mod qdldl;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod qdldl;
mod scaling;
mod settings;
mod solution;
mod solver;
mod status;
mod termination;
mod update;
#[cfg(feature = "internals")]
pub mod vector;
#[cfg(not(feature = "internals"))]
#[doc(hidden)]
pub(crate) mod vector;

pub use accuracy::Accuracy;
pub use csc::{CscMatrix, Triangle, Triplet};
pub use error::Error;
pub use info::Info;
pub use options::{AdaptiveRho, SolverOptions};
pub use problem::{Call, Case, MatrixTarget, Problem, VectorTarget, read_case};
pub use progress::{Progress, StopReason};
pub use settings::{Settings, SettingsValues};
pub use solution::Solution;
pub use solver::{Solver, SolverError, setup};
pub use status::Status;
