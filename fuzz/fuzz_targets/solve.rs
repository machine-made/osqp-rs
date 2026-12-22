// SPDX-License-Identifier: Apache-2.0
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some(prepared) = osqp_fuzz::prepared(data) else {
        return;
    };
    let Ok(mut solver) = osqp::setup(prepared.problem, prepared.settings) else {
        return;
    };
    let Ok(info) = solver.solve() else {
        return;
    };
    osqp_fuzz::check_solved(&mut solver, info.status_val);
});
