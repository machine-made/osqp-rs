// SPDX-License-Identifier: Apache-2.0
//! Counts the memory allocations of repeated solver calls.

use allocation_counter::measure;
use osqp::{Problem, Settings, Solver, SolverError};

/// Minimize 2 x² + y² + x y + x + y with x + y = 1 and both between 0 and 0.7.
fn solver() -> Result<Solver, SolverError> {
    let problem = Problem::from_entries(
        &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
        vec![1.0, 1.0],
        &[(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (2, 1, 1.0)],
        vec![1.0, 0.0, 0.0],
        vec![1.0, 0.7, 0.7],
    )?;
    osqp::setup(problem, Settings::default())
}

/// Call `call` and return its value with its number of allocations.
fn counted<T>(call: impl FnOnce() -> Result<T, osqp::Error>) -> Result<(T, u64), osqp::Error> {
    let mut value = Err(osqp::Error::IndexRange);
    let info = measure(|| value = call());
    Ok((value?, info.count_total))
}

#[test]
fn the_counter_sees_an_allocation() -> Result<(), SolverError> {
    let (_, count) = counted(|| Ok(std::hint::black_box(vec![0_u8; 8])))?;
    assert_eq!(count, 1);
    Ok(())
}

#[test]
fn a_new_rho_and_a_warm_start_allocate_nothing() -> Result<(), SolverError> {
    let mut solver = solver()?;
    let ((), count) = counted(|| solver.update_rho(0.3))?;
    assert_eq!(count, 0, "update_rho");
    let ((), count) = counted(|| solver.warm_start(Some(&[0.3, 0.7]), Some(&[-2.9, 0.0, 0.2])))?;
    assert_eq!(count, 0, "warm_start");
    Ok(())
}
