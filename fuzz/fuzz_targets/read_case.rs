// SPDX-License-Identifier: Apache-2.0
#![no_main]

use libfuzzer_sys::fuzz_target;
use std::io::Write;

// The reader takes a path. One temp file carries these bytes to that call.
fuzz_target!(|data: &[u8]| {
    let mut path = std::env::temp_dir();
    path.push(format!("osqp-read-case-{}", std::process::id()));
    let mut file = match std::fs::File::create(&path) {
        Ok(file) => file,
        Err(_) => return,
    };
    if file.write_all(data).is_err() {
        drop(file);
        let _ = std::fs::remove_file(&path);
        return;
    }
    drop(file);
    let _ = osqp::read_case(&path);
    let _ = std::fs::remove_file(&path);
});
