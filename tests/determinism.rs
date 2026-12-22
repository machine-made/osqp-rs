// SPDX-License-Identifier: Apache-2.0
//! Bit identity of one public call per kernel family.
//! The library starts no threads. This test starts four.

use osqp::{CscMatrix, Triangle, amd, csc_math, kkt, linsys, qdldl, vector};

type RunError = Box<dyn std::error::Error + Send + Sync>;

fn push_f64(out: &mut Vec<u64>, values: &[f64]) {
    for value in values {
        out.push(value.to_bits());
    }
}

fn push_i64(out: &mut Vec<u64>, values: &[i64]) {
    for value in values {
        out.push(u64::from_ne_bytes(value.to_ne_bytes()));
    }
}

fn vector_bits() -> Result<Vec<u64>, RunError> {
    let mut out = Vec::new();
    let dot = vector::dot_prod(&[1.0, -0.0], &[2.0, 4.0])?;
    out.push(dot.to_bits());
    Ok(out)
}

fn csc_bits() -> Result<Vec<u64>, RunError> {
    let a = CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 2.0), (1, 0, -1.0), (0, 1, -1.0), (1, 1, 2.0)],
        Triangle::Full,
    )?;
    let mut y = [0.0, 0.0];
    csc_math::matrix_axpy(&a, a.values(), &[1.0, -2.0], &mut y, 1.5, 0.0)?;
    let mut out = Vec::new();
    push_f64(&mut out, &y);
    Ok(out)
}

fn upper_poisson() -> Result<CscMatrix, RunError> {
    Ok(CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 2.0), (0, 1, -1.0), (1, 1, 2.0)],
        Triangle::Upper,
    )?)
}

fn identity() -> Result<CscMatrix, RunError> {
    Ok(CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 1.0), (1, 1, 1.0)],
        Triangle::Full,
    )?)
}

fn qdldl_bits() -> Result<Vec<u64>, RunError> {
    let a = upper_poisson()?;
    let symbolic = qdldl::etree(&a)?;
    let factor = qdldl::factor(&a, &symbolic)?;
    let mut x = [1.0, -3.0];
    qdldl::solve(&factor.lp, &factor.li, &factor.lx, &factor.dinv, &mut x)?;
    let mut out = Vec::new();
    push_f64(&mut out, &factor.lx);
    push_f64(&mut out, &factor.d);
    push_f64(&mut out, &factor.dinv);
    push_f64(&mut out, &x);
    Ok(out)
}

fn kkt_bits() -> Result<Vec<u64>, RunError> {
    let k = kkt::form_kkt(
        &upper_poisson()?,
        &identity()?,
        1.0e-6,
        Some(&[0.1, 0.2]),
        0.0,
    )?;
    let mut out = Vec::new();
    push_f64(&mut out, k.values());
    Ok(out)
}

fn amd_bits() -> Result<Vec<u64>, RunError> {
    let a = CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 2.0), (1, 0, -1.0), (0, 1, -1.0), (1, 1, 2.0)],
        Triangle::Full,
    )?;
    let ordering = amd::order(&a, amd::AmdControl::default())?;
    let mut out = Vec::new();
    push_f64(&mut out, &ordering.info);
    push_i64(&mut out, &ordering.p);
    Ok(out)
}

fn linsys_bits() -> Result<Vec<u64>, RunError> {
    let mut solver =
        linsys::LinSys::new(&upper_poisson()?, &identity()?, None, 1.0e-6, 0.1, false)?;
    let mut rhs = [1.0, 0.0, -1.0, 0.5];
    let code = solver.solve(&mut rhs, 0)?;
    let state = solver.state();
    let mut out = Vec::new();
    push_i64(&mut out, &[code]);
    push_f64(&mut out, &rhs);
    push_f64(&mut out, state.d);
    push_f64(&mut out, state.dinv);
    push_f64(&mut out, state.l_values);
    Ok(out)
}

fn solver_bits() -> Result<Vec<u64>, RunError> {
    use osqp::{Problem, Settings, SettingsValues, setup};
    let problem = Problem::new(
        upper_poisson()?,
        vec![1.0, -3.0],
        identity()?,
        vec![-1.0, -1.0],
        vec![1.0, 1.0],
    )?;
    let mut values = SettingsValues::default();
    values.verbose = 0;
    values.adaptive_rho = 0;
    values.max_iter = 50;
    let mut solver = setup(problem, Settings::new(values)?)?;
    let info = solver.solve()?;
    let solution = solver.get_solution()?;
    let mut out = Vec::new();
    // The thread check includes one public solve so the solver bits stay fixed.
    push_i64(&mut out, &[info.iter, info.status_val as i64]);
    push_f64(&mut out, &solution.x.ok_or("missing primal solution")?);
    push_f64(&mut out, &solution.y.ok_or("missing dual solution")?);
    push_f64(&mut out, &[info.obj_val, info.prim_res, info.dual_res]);
    Ok(out)
}

fn sample() -> Result<Vec<u64>, RunError> {
    let mut bits = Vec::new();
    bits.extend(vector_bits()?);
    bits.extend(csc_bits()?);
    bits.extend(qdldl_bits()?);
    bits.extend(kkt_bits()?);
    bits.extend(amd_bits()?);
    bits.extend(linsys_bits()?);
    bits.extend(solver_bits()?);
    Ok(bits)
}

#[test]
fn one_thread_and_four_threads_match_bits() -> Result<(), RunError> {
    let serial = sample()?;
    let parallel = std::thread::scope(|scope| {
        let mut guards = Vec::new();
        for _ in 0..4 {
            guards.push(scope.spawn(sample));
        }
        let mut runs = Vec::new();
        for guard in guards {
            let run = guard.join().map_err(|_| "a worker thread panicked")?;
            runs.push(run?);
        }
        Ok::<Vec<Vec<u64>>, RunError>(runs)
    })?;
    for bits in &parallel {
        assert_eq!(bits, &serial);
    }
    Ok(())
}
