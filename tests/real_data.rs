// SPDX-License-Identifier: Apache-2.0
//! Ignored comparison of real problems with saved C output.

use std::{
    fs,
    path::{Path, PathBuf},
    time::Instant,
};

use osqp::{Settings, SolverError, read_case, setup};
use serde_json::{Value, json};

type TestError = Box<dyn std::error::Error + Send + Sync>;

#[test]
#[ignore = "reads the problem cache and the saved C output"]
fn every_pair_matches_c() -> Result<(), TestError> {
    let cache = PathBuf::from(required("OSQP_REAL_DATA_CACHE")?);
    let manifest_path = PathBuf::from(required("OSQP_REAL_DATA_MANIFEST")?);
    let c_dir = env_path("OSQP_REAL_DATA_C_OUTPUT").unwrap_or_else(|| cache.join("c_output"));
    let report_path =
        env_path("OSQP_REAL_DATA_RESULT").unwrap_or_else(|| cache.join("rust_report.json"));
    let causes = load_causes()?;
    let manifest = read_json(&manifest_path)?;
    let problems = array(&manifest, "problems")?;
    let variants = array(&manifest, "variants")?;
    let expected = problems
        .len()
        .checked_mul(variants.len())
        .ok_or_else(|| TestError::from("The pair count overflows."))?;
    let mut pairs = Vec::new();
    for problem in problems {
        for variant in variants {
            pairs.push(compare_pair(problem, variant, &cache, &c_dir, &causes)?);
        }
    }
    let report = report_value(&pairs);
    write_json(&report_path, &report)?;
    let count = pairs.len();
    println!("pair count: {count}");
    if count < expected {
        return Err(format!("pair count {count} is below the manifest count {expected}").into());
    }
    unexplained(&pairs)?;
    Ok(())
}

fn required(name: &str) -> Result<String, TestError> {
    match std::env::var(name) {
        Ok(value) if !value.is_empty() => Ok(value),
        _ => Err(format!("{name} is unset.").into()),
    }
}

fn env_path(name: &str) -> Option<PathBuf> {
    let value = std::env::var(name).ok()?;
    if value.is_empty() {
        None
    } else {
        Some(PathBuf::from(value))
    }
}

fn load_causes() -> Result<Value, TestError> {
    let path = env_path("OSQP_REAL_DATA_CAUSES").unwrap_or_else(|| {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("reference/parity/real_data_causes.json")
    });
    if !path.is_file() {
        return Ok(json!({}));
    }
    read_json(&path)
}

fn read_json(path: &Path) -> Result<Value, TestError> {
    Ok(serde_json::from_slice(&fs::read(path)?)?)
}

fn write_json(path: &Path, value: &Value) -> Result<(), TestError> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }
    let mut bytes = serde_json::to_vec_pretty(value)?;
    bytes.push(b'\n');
    fs::write(path, bytes)?;
    Ok(())
}

fn array<'a>(value: &'a Value, name: &str) -> Result<&'a Vec<Value>, TestError> {
    value
        .get(name)
        .and_then(Value::as_array)
        .ok_or_else(|| format!("The manifest has no {name}.").into())
}

fn text_field<'a>(value: &'a Value, name: &str) -> Result<&'a str, TestError> {
    value
        .get(name)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("The manifest has no {name}.").into())
}

fn safe_name(name: &str) -> Result<(), TestError> {
    if name.is_empty() || name.contains('/') || name.contains('\\') || name.contains("..") {
        return Err("A problem name is not safe.".into());
    }
    Ok(())
}

fn compare_pair(
    problem: &Value,
    variant: &Value,
    cache: &Path,
    c_dir: &Path,
    causes: &Value,
) -> Result<Value, TestError> {
    let problem_name = text_field(problem, "name")?;
    let variant_name = text_field(variant, "name")?;
    safe_name(problem_name)?;
    safe_name(variant_name)?;
    let stem = format!("{problem_name}__{variant_name}");
    let c_path = c_dir.join(format!("{stem}.json"));
    if !c_path.is_file() {
        return Ok(draft(problem_name, variant_name, None, "missing", causes));
    }
    let c_value = read_json(&c_path)?;
    if c_value.get("timeout_c").and_then(Value::as_bool) == Some(true) {
        let mut pair = base(problem_name, variant_name, None, 0, false);
        insert_string(&mut pair, "skipped", "timeout_c");
        return Ok(pair);
    }
    let case_path = cache.join("cases").join(format!("{stem}.txt"));
    if !case_path.is_file() {
        return Ok(draft(problem_name, variant_name, None, "missing", causes));
    }
    let rust = solve_case(&case_path)?;
    if c_value.get("driver_error").is_some() {
        return Ok(from_rust(
            problem_name,
            variant_name,
            &rust,
            "driver",
            causes,
        ));
    }
    if let Some(code) = c_value.get("setup_error").and_then(Value::as_i64) {
        return Ok(compare_setup(
            problem_name,
            variant_name,
            code,
            &rust,
            causes,
        ));
    }
    compare_solve(problem_name, variant_name, &c_value, &rust, causes)
}

fn solve_case(path: &Path) -> Result<RustSide, TestError> {
    let case = match read_case(path) {
        Ok(case) => case,
        Err(error) => {
            println!("case read failed: {error}");
            return Ok(RustSide::Failed { seconds: 0.0 });
        }
    };
    let started = Instant::now();
    let built = case
        .problem()
        .map_err(SolverError::from)
        .and_then(|problem| {
            let settings = Settings::new(case.settings.clone())?;
            setup(problem, settings)
        });
    let mut solver = match built {
        Ok(solver) => solver,
        Err(error) => return Ok(setup_or_failed(&error, started)),
    };
    let info = match solver.solve() {
        Ok(info) => info,
        Err(error) => return Ok(setup_or_failed(&error, started)),
    };
    let solution = solver.get_solution()?;
    Ok(RustSide::Solved {
        status: info.status_val as i64,
        iter: info.iter,
        x: solution.x,
        y: solution.y,
        objective: info.obj_val,
        seconds: started.elapsed().as_secs_f64(),
    })
}

fn setup_or_failed(error: &SolverError, started: Instant) -> RustSide {
    let seconds = started.elapsed().as_secs_f64();
    let Some((code, _)) = error.setup_error() else {
        println!("solver failed without a C code: {error}");
        return RustSide::Failed { seconds };
    };
    RustSide::Setup { code, seconds }
}

enum RustSide {
    Solved {
        status: i64,
        iter: i64,
        x: Option<Vec<f64>>,
        y: Option<Vec<f64>>,
        objective: f64,
        seconds: f64,
    },
    Setup {
        code: i64,
        seconds: f64,
    },
    Failed {
        seconds: f64,
    },
}

fn compare_setup(
    problem: &str,
    variant: &str,
    c_code: i64,
    rust: &RustSide,
    causes: &Value,
) -> Value {
    match rust {
        RustSide::Setup { code, seconds } => {
            let field = if *code == c_code {
                None
            } else {
                Some("setup_error")
            };
            let mut pair = base(problem, variant, Some(*seconds), 0, field.is_none());
            insert_i64(&mut pair, "c_setup_error", c_code);
            insert_i64(&mut pair, "rust_setup_error", *code);
            attach(&mut pair, problem, variant, field, causes);
            pair
        }
        RustSide::Solved {
            seconds,
            status,
            iter,
            ..
        } => {
            let mut pair = base(problem, variant, Some(*seconds), 0, false);
            insert_i64(&mut pair, "c_setup_error", c_code);
            insert_i64(&mut pair, "rust_status", *status);
            insert_i64(&mut pair, "rust_iter", *iter);
            attach(&mut pair, problem, variant, Some("setup_error"), causes);
            pair
        }
        RustSide::Failed { seconds } => {
            let mut pair = base(problem, variant, Some(*seconds), 0, false);
            insert_i64(&mut pair, "c_setup_error", c_code);
            attach(&mut pair, problem, variant, Some("setup_error"), causes);
            pair
        }
    }
}

fn compare_solve(
    problem: &str,
    variant: &str,
    c_value: &Value,
    rust: &RustSide,
    causes: &Value,
) -> Result<Value, TestError> {
    let RustSide::Solved {
        status,
        iter,
        x,
        y,
        objective,
        seconds,
    } = rust
    else {
        let seconds = rust_seconds(rust);
        let mut pair = base(problem, variant, Some(seconds), 0, false);
        if let RustSide::Setup { code, .. } = rust {
            insert_i64(&mut pair, "rust_setup_error", *code);
        }
        if let Some(c_status) = c_value.get("status_val").and_then(Value::as_i64) {
            insert_i64(&mut pair, "c_status", c_status);
        }
        if let Some(c_iter) = c_value.get("iter").and_then(Value::as_i64) {
            insert_i64(&mut pair, "c_iter", c_iter);
        }
        attach(&mut pair, problem, variant, Some("setup_error"), causes);
        return Ok(pair);
    };
    let c_status = integer(c_value, "status_val")?;
    let c_iter = integer(c_value, "iter")?;
    let mut first: Option<&str> = None;
    if c_status != *status {
        first = Some("status_val");
    }
    if first.is_none() && c_iter != *iter {
        first = Some("iter");
    }
    let (x_match, x_ulp) = compare_vector(x.as_ref(), field(c_value, "x")?)?;
    let (y_match, y_ulp) = compare_vector(y.as_ref(), field(c_value, "y")?)?;
    let objective_ulp = ulp_between(*objective, number(field(c_value, "obj_val")?)?);
    if first.is_none() && !x_match {
        first = Some("x");
    }
    if first.is_none() && !y_match {
        first = Some("y");
    }
    if first.is_none() && objective_ulp != 0 {
        first = Some("obj_val");
    }
    let worst = x_ulp.max(y_ulp).max(objective_ulp);
    let mut pair = base(problem, variant, Some(*seconds), worst, first.is_none());
    insert_i64(&mut pair, "c_status", c_status);
    insert_i64(&mut pair, "c_iter", c_iter);
    insert_i64(&mut pair, "rust_status", *status);
    insert_i64(&mut pair, "rust_iter", *iter);
    attach(&mut pair, problem, variant, first, causes);
    Ok(pair)
}

fn from_rust(
    problem: &str,
    variant: &str,
    rust: &RustSide,
    field_name: &str,
    causes: &Value,
) -> Value {
    let mut pair = base(problem, variant, Some(rust_seconds(rust)), 0, false);
    if let RustSide::Solved { status, iter, .. } = rust {
        insert_i64(&mut pair, "rust_status", *status);
        insert_i64(&mut pair, "rust_iter", *iter);
    }
    if let RustSide::Setup { code, .. } = rust {
        insert_i64(&mut pair, "rust_setup_error", *code);
    }
    attach(&mut pair, problem, variant, Some(field_name), causes);
    pair
}

fn rust_seconds(rust: &RustSide) -> f64 {
    match rust {
        RustSide::Solved { seconds, .. }
        | RustSide::Setup { seconds, .. }
        | RustSide::Failed { seconds } => *seconds,
    }
}

fn draft(
    problem: &str,
    variant: &str,
    seconds: Option<f64>,
    field_name: &str,
    causes: &Value,
) -> Value {
    let mut pair = base(problem, variant, seconds, 0, false);
    attach(&mut pair, problem, variant, Some(field_name), causes);
    pair
}

fn base(problem: &str, variant: &str, seconds: Option<f64>, worst: u64, equal: bool) -> Value {
    json!({
        "problem": problem,
        "variant": variant,
        "c_status": Value::Null,
        "c_iter": Value::Null,
        "rust_status": Value::Null,
        "rust_iter": Value::Null,
        "rust_seconds": seconds,
        "worst_ulp": worst,
        "equal": equal,
    })
}

fn attach(
    pair: &mut Value,
    problem: &str,
    variant: &str,
    field_name: Option<&str>,
    causes: &Value,
) {
    let Some(field_name) = field_name else {
        return;
    };
    insert_string(pair, "first_field", field_name);
    if let Some(cause) = cause_for(causes, problem, variant, field_name) {
        insert_string(pair, "cause", &cause);
    }
}

fn cause_for(causes: &Value, problem: &str, variant: &str, field_name: &str) -> Option<String> {
    let key = format!("{problem}__{variant}");
    let entry = causes.get(key)?;
    if entry.get("first_field").and_then(Value::as_str) != Some(field_name) {
        return None;
    }
    let text = entry.get("cause").and_then(Value::as_str)?;
    if text.is_empty() {
        None
    } else {
        Some(text.to_owned())
    }
}

fn insert_string(pair: &mut Value, key: &str, text: &str) {
    if let Some(object) = pair.as_object_mut() {
        object.insert(key.to_owned(), Value::String(text.to_owned()));
    }
}

fn insert_i64(pair: &mut Value, key: &str, value: i64) {
    if let Some(object) = pair.as_object_mut() {
        object.insert(key.to_owned(), json!(value));
    }
}

fn field<'a>(value: &'a Value, name: &str) -> Result<&'a Value, TestError> {
    value
        .get(name)
        .ok_or_else(|| format!("The C output has no {name}.").into())
}

fn integer(value: &Value, name: &str) -> Result<i64, TestError> {
    field(value, name)?
        .as_i64()
        .ok_or_else(|| format!("The C output has no {name}.").into())
}

fn compare_vector(rust: Option<&Vec<f64>>, c_value: &Value) -> Result<(bool, u64), TestError> {
    if c_value.is_null() {
        return Ok((rust.is_none(), 0));
    }
    let Some(c_values) = c_value.as_array() else {
        return Ok((false, 0));
    };
    let Some(rust_values) = rust else {
        return Ok((false, 0));
    };
    if rust_values.len() != c_values.len() {
        return Ok((false, 0));
    }
    let mut worst = 0_u64;
    let mut matched = true;
    for (left, right) in rust_values.iter().zip(c_values) {
        let bits = ulp_between(*left, number(right)?);
        worst = worst.max(bits);
        if bits != 0 {
            matched = false;
        }
    }
    Ok((matched, worst))
}

fn number(value: &Value) -> Result<f64, TestError> {
    if let Some(parsed) = value.as_f64() {
        return Ok(parsed);
    }
    match value.as_str() {
        Some("NaN") => Ok(f64::NAN),
        Some("Infinity") => Ok(f64::INFINITY),
        Some("-Infinity") => Ok(f64::NEG_INFINITY),
        _ => Err("The C output has a bad number.".into()),
    }
}

fn ulp_between(left: f64, right: f64) -> u64 {
    if left.is_nan() && right.is_nan() {
        0
    } else {
        ordered(left).abs_diff(ordered(right))
    }
}

fn ordered(value: f64) -> u64 {
    let bits = value.to_bits();
    if value.is_sign_negative() {
        !bits
    } else {
        bits | (1_u64 << 63)
    }
}

fn report_value(pairs: &[Value]) -> Value {
    let mut equal_count = 0_u64;
    for pair in pairs {
        if pair.get("equal").and_then(Value::as_bool) == Some(true) {
            equal_count = equal_count.saturating_add(1);
        }
    }
    json!({
        "pair_count": pairs.len(),
        "equal_count": equal_count,
        "pairs": pairs,
    })
}

fn unexplained(pairs: &[Value]) -> Result<(), TestError> {
    for pair in pairs {
        if pair.get("equal").and_then(Value::as_bool) == Some(true) {
            continue;
        }
        if pair.get("skipped").and_then(Value::as_str) == Some("timeout_c") {
            continue;
        }
        let field_name = pair
            .get("first_field")
            .and_then(Value::as_str)
            .unwrap_or("");
        let cause = pair.get("cause").and_then(Value::as_str).unwrap_or("");
        if field_name.is_empty() || cause.is_empty() {
            let problem = pair
                .get("problem")
                .and_then(Value::as_str)
                .unwrap_or("pair");
            let variant = pair
                .get("variant")
                .and_then(Value::as_str)
                .unwrap_or("variant");
            return Err(format!("No cause for {problem} {variant}.").into());
        }
    }
    Ok(())
}
