// SPDX-License-Identifier: Apache-2.0
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data)
        && let Ok(case) = text.parse::<osqp::Case>()
    {
        let control = osqp::amd::AmdControl::default();
        let _ = osqp::amd::order(&case.p, control);
        let _ = osqp::amd::order(&case.a, control);
    }
    let Some(parts) = osqp_fuzz::parts(data) else {
        return;
    };
    let Ok(matrix) = osqp::CscMatrix::new(
        parts.rows,
        parts.cols,
        parts.col_ptr,
        parts.row_idx,
        parts.values,
        parts.triangle,
    ) else {
        return;
    };
    let _ = osqp::amd::order(&matrix, osqp::amd::AmdControl::default());
    let mut bits = [0; 8];
    let take = data.len().min(bits.len());
    bits[..take].copy_from_slice(&data[..take]);
    let dense = f64::from_le_bytes(bits);
    let aggressive = data.get(8).is_some_and(|byte| byte & 1 == 1);
    if let Ok(control) = osqp::amd::AmdControl::new(dense, aggressive) {
        let _ = osqp::amd::order(&matrix, control);
    }
});
