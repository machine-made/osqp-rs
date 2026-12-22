// SPDX-License-Identifier: Apache-2.0
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data)
        && let Ok(case) = text.parse::<osqp::Case>()
    {
        osqp_fuzz::rebuild(&case.p);
        osqp_fuzz::rebuild(&case.a);
    }
    if let Some(parts) = osqp_fuzz::parts(data) {
        osqp_fuzz::call_both(&parts);
    }
});
