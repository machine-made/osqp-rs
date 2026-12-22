// SPDX-License-Identifier: Apache-2.0
//! Time setup and solve for one case.
use std::time::Instant;

use osqp::{Settings, Status, read_case, setup};

const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
const FNV_PRIME: u64 = 0x0100_0000_01b3;

/// Hash little-endian IEEE-754 bytes with FNV-1a 64.
fn fnv1a64(values: &[f64]) -> u64 {
    let mut hash = FNV_OFFSET;
    for value in values {
        for byte in value.to_le_bytes() {
            hash ^= u64::from(byte);
            hash = hash.wrapping_mul(FNV_PRIME);
        }
    }
    hash
}

fn keeps_primal(status: Status) -> bool {
    !matches!(
        status,
        Status::PrimalInfeasible
            | Status::PrimalInfeasibleInaccurate
            | Status::DualInfeasible
            | Status::DualInfeasibleInaccurate
            | Status::NonConvex
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args();
    let _program = args.next();
    let path = args.next().ok_or("Use: speed_vs_c CASE.")?;
    if args.next().is_some() {
        return Err("Use: speed_vs_c CASE.".into());
    }
    let case = read_case(path)?;
    if case.warm_start_previous || case.calls.is_some() {
        return Err("The speed example does not time a warm start or a call list.".into());
    }
    let problem = case.problem()?;
    let settings = Settings::new(case.settings)?;
    let setup_start = Instant::now();
    let mut solver = setup(problem, settings)?;
    let setup_s = setup_start.elapsed().as_secs_f64();
    let solve_start = Instant::now();
    let info = solver.solve()?;
    let solve_s = solve_start.elapsed().as_secs_f64();
    let solution = solver.get_solution()?;
    let primal = if keeps_primal(info.status_val) {
        solution.x.as_deref().unwrap_or(&[])
    } else {
        &[]
    };
    println!("setup_s {setup_s:.9}");
    println!("solve_s {solve_s:.9}");
    println!("iter {}", info.iter);
    println!("status {}", info.status);
    println!("x_fnv {:016x}", fnv1a64(primal));
    Ok(())
}
