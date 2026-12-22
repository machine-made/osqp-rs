// SPDX-License-Identifier: Apache-2.0
//! Solve two small quadratic programs and check their known answers.
use osqp::{CscMatrix, Problem, Settings, SettingsValues, Status, Triangle, setup};

/// OSQP reads this value as "no bound".
const NO_BOUND: f64 = 1e30;

/// Solve with tight tolerances. Return x and y, the multipliers of l <= A x <= u.
fn solve(problem: Problem) -> Result<(Vec<f64>, Vec<f64>), Box<dyn std::error::Error>> {
    let mut values = SettingsValues::default();
    values.eps_abs = 1e-8;
    values.eps_rel = 1e-8;
    let mut solver = setup(problem, Settings::new(values)?)?;
    let info = solver.solve()?;
    assert_eq!(info.status_val, Status::Solved);
    let solution = solver.get_solution()?;
    let (Some(x), Some(y)) = (solution.x, solution.y) else {
        return Err("a solved problem has x and y".into());
    };
    Ok((x, y))
}

/// True when every entry of `got` is within 1e-4 of `want`.
fn near(got: &[f64], want: &[f64]) -> bool {
    got.len() == want.len() && got.iter().zip(want).all(|(g, w)| (g - w).abs() <= 1e-4)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Minimize 0.5 x^2 + x subject to x >= 1. The answer is x = 1 and y = -2.
    // P keeps its upper triangle only. Entries are (row, column, value).
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    let (x, y) = solve(Problem::new(p, vec![1.0], a, vec![1.0], vec![NO_BOUND])?)?;
    println!("analytic: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[1.0]) && near(&y, &[-2.0]));

    // Minimize 0.5 x'Px + q'x with P = [[4, 1], [1, 2]] and q = (1, 1),
    // subject to x0 + x1 = 1, 0 <= x0 <= 0.7 and 0 <= x1 <= 0.7.
    // The C reference (OSQP 1.0.0, driver built with gcc -O0 and -O2, same
    // settings) gives x = (0.29999999989974502, 0.70000000010024332) and
    // y = (-2.899999999135277, -1.3859012727587406e-18, 0.19999999903519308).
    // The assertions below use those values to 1e-4.
    let p = CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
        Triangle::Upper,
    )?;
    let a = CscMatrix::from_triplets(
        3,
        2,
        &[(0, 0, 1.0), (1, 0, 1.0), (0, 1, 1.0), (2, 1, 1.0)],
        Triangle::Full,
    )?;
    let problem = Problem::new(
        p,
        vec![1.0, 1.0],
        a,
        vec![1.0, 0.0, 0.0],
        vec![1.0, 0.7, 0.7],
    )?;
    let (x, y) = solve(problem)?;
    println!("two variables: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[0.3, 0.7]) && near(&y, &[-2.9, 0.0, 0.2]));
    Ok(())
}
