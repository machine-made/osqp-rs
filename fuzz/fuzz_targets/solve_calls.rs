// SPDX-License-Identifier: Apache-2.0
#![no_main]

use libfuzzer_sys::fuzz_target;

fn byte_at(data: &[u8], index: &mut usize) -> Option<u8> {
    let value = data.get(*index).copied()?;
    *index = index.saturating_add(1);
    Some(value)
}

fn finite(data: &[u8], index: &mut usize) -> Option<f64> {
    Some(f64::from(i16::from(byte_at(data, index)?) - 128) / 16.0)
}

fn vector(data: &[u8], index: &mut usize, length: usize) -> Option<Vec<f64>> {
    let mut values = Vec::new();
    for _ in 0..length {
        values.push(finite(data, index)?);
    }
    Some(values)
}

fn apply(
    solver: &mut osqp::Solver,
    calls: &[u8],
    n: usize,
    m: usize,
    quadratic: usize,
    constraints: usize,
) {
    let mut index = 0;
    for _ in 0..8 {
        let Some(tag) = byte_at(calls, &mut index) else {
            return;
        };
        match tag % 6 {
            0 => {
                let Some(linear) = vector(calls, &mut index, n) else {
                    return;
                };
                let Some(lower) = vector(calls, &mut index, m) else {
                    return;
                };
                let Some(upper) = vector(calls, &mut index, m) else {
                    return;
                };
                let lower: Vec<_> = lower
                    .into_iter()
                    .zip(&upper)
                    .map(|(low, high)| low.min(*high))
                    .collect();
                let _ = solver.update_data_vec(Some(&linear), Some(&lower), Some(&upper));
            }
            1 => {
                let Some(which) = byte_at(calls, &mut index) else {
                    return;
                };
                let Some(slot) = byte_at(calls, &mut index) else {
                    return;
                };
                let Some(value) = finite(calls, &mut index) else {
                    return;
                };
                if which & 1 == 0 && quadratic > 0 {
                    let offset = usize::from(slot) % quadratic;
                    let _ = solver.update_data_mat(Some((&[value], Some(&[offset]))), None);
                } else if constraints > 0 {
                    let offset = usize::from(slot) % constraints;
                    let _ = solver.update_data_mat(None, Some((&[value], Some(&[offset]))));
                }
            }
            2 => {
                let Some(value) = finite(calls, &mut index) else {
                    return;
                };
                let _ = solver.update_rho(value.abs() + 1e-4);
            }
            3 => {
                let Some(choice) = byte_at(calls, &mut index) else {
                    return;
                };
                let mut values = osqp::SettingsValues::default();
                values.max_iter = i64::from(choice % 50) + 1;
                values.verbose = 0;
                let _ = solver.update_settings(&values);
            }
            4 => {
                let Some(primal) = vector(calls, &mut index, n) else {
                    return;
                };
                let Some(dual) = vector(calls, &mut index, m) else {
                    return;
                };
                let _ = solver.warm_start(Some(&primal), Some(&dual));
            }
            _ => solver.cold_start(),
        }
    }
}

fuzz_target!(|data: &[u8]| {
    let Some(prepared) = osqp_fuzz::prepared(data) else {
        return;
    };
    let n = prepared.problem.n();
    let m = prepared.problem.m();
    let quadratic = prepared.problem.p().values().len();
    let constraints = prepared.problem.a().values().len();
    let calls = prepared.calls;
    let Ok(mut solver) = osqp::setup(prepared.problem, prepared.settings) else {
        return;
    };
    if solver.solve().is_err() {
        return;
    }
    apply(&mut solver, &calls, n, m, quadratic, constraints);
    let Ok(info) = solver.solve() else {
        return;
    };
    osqp_fuzz::check_solved(&mut solver, info.status_val);
});
