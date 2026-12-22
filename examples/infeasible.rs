// SPDX-License-Identifier: Apache-2.0
//! Detect a primal infeasible problem and check its certificate.
use osqp::{CscMatrix, Problem, Settings, Status, Triangle, setup};

/// OSQP reads this value as "no bound".
const NO_BOUND: f64 = 1e30;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Both x >= 1 and x <= 0 cannot hold. Row 0 of A gives the lower bound and
    // row 1 gives the upper bound. Entries are (row, column, value).
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    let a = CscMatrix::from_triplets(2, 1, &[(0, 0, 1.0), (1, 0, 1.0)], Triangle::Full)?;
    let problem = Problem::new(p, vec![0.0], a, vec![1.0, -NO_BOUND], vec![NO_BOUND, 0.0])?;
    let columns = problem.a().to_triplets();
    let mut solver = setup(problem, Settings::default())?;
    let info = solver.solve()?;
    assert_eq!(info.status_val, Status::PrimalInfeasible);
    let Some(certificate) = solver.get_solution()?.prim_inf_cert else {
        return Err("a primal infeasible problem has a certificate".into());
    };
    println!("status: {}", info.status);
    println!("certificate: {certificate:?}");

    // A certificate y satisfies A'y = 0. A has one column, so A'y is one sum.
    let product: f64 = columns
        .iter()
        .filter_map(|&(row, _, value)| certificate.get(row).map(|y| value * y))
        .sum();
    println!("A' times the certificate: {product:e}");
    assert!(product.abs() <= 1e-4);
    Ok(())
}
