// SPDX-License-Identifier: Apache-2.0
use crate::Error;

/// OSQP solver status, separate from API return codes.
///
/// ```
/// assert_eq!(osqp::Status::try_from(11)?, osqp::Status::Unsolved);
/// # Ok::<(), osqp::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
#[repr(i64)]
pub enum Status {
    /// Requested tolerances met.
    Solved = 1,
    /// Tolerances met with a factor of ten.
    SolvedInaccurate = 2,
    /// Primal infeasibility certificate found.
    PrimalInfeasible = 3,
    /// Primal certificate found with relaxed tolerances.
    PrimalInfeasibleInaccurate = 4,
    /// Dual infeasibility certificate found.
    DualInfeasible = 5,
    /// Dual certificate found with relaxed tolerances.
    DualInfeasibleInaccurate = 6,
    /// Iteration limit reached.
    MaxIterations = 7,
    /// Time limit reached.
    TimeLimit = 8,
    /// A nonconvex problem was detected.
    NonConvex = 9,
    /// The user interrupted the solve.
    Interrupted = 10,
    /// Setup complete, no solve yet.
    Unsolved = 11,
}

impl TryFrom<i64> for Status {
    type Error = Error;
    fn try_from(value: i64) -> Result<Self, Error> {
        match value {
            1 => Ok(Self::Solved),
            2 => Ok(Self::SolvedInaccurate),
            3 => Ok(Self::PrimalInfeasible),
            4 => Ok(Self::PrimalInfeasibleInaccurate),
            5 => Ok(Self::DualInfeasible),
            6 => Ok(Self::DualInfeasibleInaccurate),
            7 => Ok(Self::MaxIterations),
            8 => Ok(Self::TimeLimit),
            9 => Ok(Self::NonConvex),
            10 => Ok(Self::Interrupted),
            11 => Ok(Self::Unsolved),
            _ => Err(Error::Status { value }),
        }
    }
}

impl Status {
    /// Text used by the C reference output.
    ///
    /// ```
    /// assert_eq!(osqp::Status::Solved.as_str(), "solved");
    /// ```
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Solved => "solved",
            Self::SolvedInaccurate => "solved inaccurate",
            Self::PrimalInfeasible => "primal infeasible",
            Self::PrimalInfeasibleInaccurate => "primal infeasible inaccurate",
            Self::DualInfeasible => "dual infeasible",
            Self::DualInfeasibleInaccurate => "dual infeasible inaccurate",
            Self::MaxIterations => "maximum iterations reached",
            Self::TimeLimit => "run time limit reached",
            Self::NonConvex => "problem non convex",
            Self::Interrupted => "interrupted",
            Self::Unsolved => "unsolved",
        }
    }
}
