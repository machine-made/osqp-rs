// SPDX-License-Identifier: Apache-2.0
//! Change q, warm start from the previous solution, then polish.
use osqp::{CscMatrix, Problem, Settings, SettingsValues, Solver, Triangle, setup};

/// OSQP reads this value as "no bound".
const NO_BOUND: f64 = 1e30;

/// True when every entry of `got` is within 1e-4 of `want`.
fn near(got: &[f64], want: &[f64]) -> bool {
    got.len() == want.len() && got.iter().zip(want).all(|(g, w)| (g - w).abs() <= 1e-4)
}

/// Solve again and return x and y.
fn solve(solver: &mut Solver) -> Result<(Vec<f64>, Vec<f64>), Box<dyn std::error::Error>> {
    solver.solve()?;
    let solution = solver.get_solution()?;
    let (Some(x), Some(y)) = (solution.x, solution.y) else {
        return Err("a solved problem has x and y".into());
    };
    Ok((x, y))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Minimize 0.5 x^2 + q x subject to x >= 1. With q = 1 the answer is
    // x = 1 and y = -2. With q = 3 it is x = 1 and y = -4.
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![NO_BOUND])?;
    let mut values = SettingsValues::default();
    values.eps_abs = 1e-8;
    values.eps_rel = 1e-8;
    let mut solver = setup(problem, Settings::new(values.clone())?)?;
    let (x, y) = solve(&mut solver)?;
    println!("q = 1: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[1.0]) && near(&y, &[-2.0]));

    // Update q in place, start from the previous x and y, and solve again.
    solver.update_data_vec(Some(&[3.0]), None, None)?;
    solver.warm_start(Some(&x), Some(&y))?;
    let (x, y) = solve(&mut solver)?;
    println!("q = 3: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[1.0]) && near(&y, &[-4.0]));

    // Turn polishing on. After a solve with status solved, it refines x and y
    // on the active constraints. Polish status 1 means the refinement succeeded.
    values.polishing = 1;
    solver.update_settings(&values)?;
    let (x, y) = solve(&mut solver)?;
    let polish = solver.info().status_polish;
    println!("polished: x = {x:?}, y = {y:?}, polish status {polish}");
    assert!(near(&x, &[1.0]) && near(&y, &[-4.0]));
    assert_eq!(polish, 1);
    Ok(())
}
