// SPDX-License-Identifier: Apache-2.0
//! Full output parity for every frozen solve and public call.
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
};

use osqp::{
    Call, Case, Info, MatrixTarget, Settings, SettingsValues, Solution, Solver, SolverError,
    VectorTarget, read_case, setup,
};
use serde_json::{Value, json};

type TestError = Box<dyn std::error::Error + Send + Sync>;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("reference")
}

fn load(path: &Path) -> Result<Value, TestError> {
    Ok(serde_json::from_slice(&fs::read(path)?)?)
}

fn scalar(value: f64) -> Value {
    if value.is_nan() {
        json!("NaN")
    } else if value == f64::INFINITY {
        json!("Infinity")
    } else if value == f64::NEG_INFINITY {
        json!("-Infinity")
    } else {
        json!(value)
    }
}

fn output(info: &Info, solution: &Solution) -> Value {
    json!({
        "status_val": info.status_val as i64, "status": info.status, "iter": info.iter,
        "obj_val": scalar(info.obj_val), "prim_res": scalar(info.prim_res), "dual_res": scalar(info.dual_res),
        "rho_estimate": scalar(info.rho_estimate), "status_polish": info.status_polish,
        "rho_updates": info.rho_updates,
        "warm_start_previous": i64::from(info.warm_start_previous),
        "warm_start_status": info.warm_start_status.map_or(0, |s| s as i64),
        "x": solution.x, "y": solution.y,
        "prim_inf_cert": solution.prim_inf_cert, "dual_inf_cert": solution.dual_inf_cert,
    })
}

fn solve(path: &Path) -> Result<Value, TestError> {
    let case = read_case(path)?;
    let mut values = case.settings.clone();
    let mut solver = setup(case.problem()?, Settings::new(values.clone())?)?;
    assert_eq!(solver.info().status_val, osqp::Status::Unsolved);
    let mut previous_status = None;
    if case.warm_start_previous {
        previous_status = Some(solver.solve()?.status_val);
        let previous = solver.get_solution()?;
        assert!(previous.x.is_some() && previous.y.is_some());
        solver = setup(case.problem()?, Settings::new(values.clone())?)?;
        solver.warm_start(previous.x.as_deref(), previous.y.as_deref())?;
    }
    let mut info = solver.solve()?;
    info.warm_start_previous = case.warm_start_previous;
    info.warm_start_status = previous_status;
    let first = output(&info, &solver.get_solution()?);
    let Some(calls) = case.calls else {
        return Ok(first);
    };
    // Preserve each input line independently of the parsed call and the golden.
    let text = fs::read_to_string(path)?;
    let lines: Vec<_> = text
        .lines()
        .skip_while(|line| !line.starts_with("calls "))
        .skip(1)
        .collect();
    assert_eq!(lines.len(), calls.len());
    let mut records = Vec::new();
    for (call, line) in calls.iter().zip(lines) {
        let result = replay_call(&mut solver, &mut values, call)?;
        let (code, error) = match result {
            Ok(()) => (0, None),
            Err(error) => {
                let (code, text) = error.call_error().ok_or("missing C update error")?;
                (code, Some(text))
            }
        };
        records.push(json!({"call": line, "return_code": code, "error": error}));
    }
    let info = solver.solve()?;
    let second = output(&info, &solver.get_solution()?);
    Ok(json!({"first": first, "calls": records, "second": second}))
}

fn replay_call(
    solver: &mut Solver,
    settings: &mut SettingsValues,
    call: &Call,
) -> Result<Result<(), osqp::Error>, TestError> {
    Ok(match call {
        Call::UpdateDataVec { target, values } => match target {
            VectorTarget::Q => solver.update_data_vec(Some(values), None, None),
            VectorTarget::Lower => solver.update_data_vec(None, Some(values), None),
            VectorTarget::Upper => solver.update_data_vec(None, None, Some(values)),
            _ => return Err("unknown vector target".into()),
        },
        Call::UpdateDataMat { target, values } => match target {
            MatrixTarget::P => solver.update_data_mat(Some((values, None)), None),
            MatrixTarget::A => solver.update_data_mat(None, Some((values, None))),
            _ => return Err("unknown matrix target".into()),
        },
        Call::UpdateRho(value) => solver.update_rho(*value),
        Call::UpdateSettings(updates) => {
            let mut candidate = settings.clone();
            for (name, value) in updates {
                set_setting(&mut candidate, name, *value)?;
            }
            let result = solver.update_settings(&candidate);
            if result.is_ok() {
                *settings = candidate;
            }
            result
        }
        Call::WarmStart { x, y } => {
            let result = solver.warm_start(x.as_deref(), y.as_deref());
            if result.is_ok() {
                settings.warm_starting = 1;
            }
            result
        }
        Call::ColdStart => {
            solver.cold_start();
            Ok(())
        }
        _ => return Err("unknown call".into()),
    })
}

fn set_setting(values: &mut SettingsValues, name: &str, value: f64) -> Result<(), TestError> {
    macro_rules! fields {
        (float: $($float:ident),*; int: $($integer:ident),*) => {
            match name {
                $(stringify!($float) => values.$float = value,)*
                $(stringify!($integer) => values.$integer = value.to_string().parse()?,)*
                _ => return Err(format!("unknown setting {name}").into()),
            }
        };
    }
    fields!(float: rho, sigma, alpha, eps_abs, eps_rel, eps_prim_inf, eps_dual_inf,
        delta, adaptive_rho_tolerance, adaptive_rho_fraction, cg_tol_fraction, time_limit;
        int: adaptive_rho, adaptive_rho_interval, scaling, polishing, polish_refine_iter,
        max_iter, check_termination, warm_starting, scaled_termination, check_dualgap,
        rho_is_vec, allocate_solution, verbose, profiler_level, device, cg_max_iter,
        cg_tol_reduction, cg_precond, linsys_solver);
    Ok(())
}

fn paths() -> Result<Vec<PathBuf>, TestError> {
    let mut paths = fs::read_dir(root().join("corpus"))?
        .map(|entry| entry.map(|entry| entry.path()))
        .collect::<Result<Vec<_>, _>>()?;
    paths.sort();
    Ok(paths)
}

fn setup_rejection(case: &Case) -> Result<Value, TestError> {
    let result = case
        .problem()
        .map_err(SolverError::from)
        .and_then(|problem| {
            let settings = Settings::new(case.settings.clone())?;
            setup(problem, settings)
        });
    let error = result.err().ok_or("setup unexpectedly succeeded")?;
    let (code, text) = error.setup_error().ok_or("missing C setup error")?;
    Ok(json!({"setup_error": code, "error": text}))
}

#[derive(Default)]
struct Deviation {
    values: u64,
    mismatches: u64,
    ulp: u64,
    absolute: f64,
    relative: f64,
}

impl Deviation {
    fn merge(&mut self, other: &Self) {
        self.values = self.values.saturating_add(other.values);
        self.mismatches = self.mismatches.saturating_add(other.mismatches);
        self.ulp = self.ulp.max(other.ulp);
        self.absolute = self.absolute.max(other.absolute);
        self.relative = self.relative.max(other.relative);
    }

    fn json(&self) -> Value {
        json!({"values": self.values, "failures": self.mismatches, "max_ulp": self.ulp,
            "max_absolute_error": self.absolute, "max_relative_error": self.relative})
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

fn numeric(value: &Value) -> Option<f64> {
    value.as_f64().or_else(|| match value.as_str() {
        Some("NaN") => Some(f64::NAN),
        Some("Infinity") => Some(f64::INFINITY),
        Some("-Infinity") => Some(f64::NEG_INFINITY),
        _ => None,
    })
}

fn compare(
    actual: &Value,
    expected: &Value,
    rule: &Value,
    deviation: &mut Deviation,
    path: &str,
    differences: &mut Vec<String>,
) -> Result<(), TestError> {
    if let Some(array) = expected.as_array() {
        let other = actual.as_array().ok_or("candidate array missing")?;
        assert_eq!(other.len(), array.len(), "{path}: array length");
        for (index, (a, b)) in other.iter().zip(array).enumerate() {
            compare(
                a,
                b,
                rule,
                deviation,
                &format!("{path}[{index}]"),
                differences,
            )?;
        }
        return Ok(());
    }
    deviation.values = deviation.values.saturating_add(1);
    let matched = if rule.get("kind").and_then(Value::as_str) == Some("ulp") && !expected.is_null()
    {
        let left = numeric(actual).ok_or("candidate scalar missing")?;
        let right = numeric(expected).ok_or("reference scalar missing")?;
        let ulp = ordered(left).abs_diff(ordered(right));
        if left.is_finite() && right.is_finite() {
            let absolute = (left - right).abs();
            let denominator = left.abs().max(right.abs());
            let relative = if denominator > 0.0 {
                absolute / denominator
            } else {
                0.0
            };
            deviation.ulp = deviation.ulp.max(ulp);
            deviation.absolute = deviation.absolute.max(absolute);
            deviation.relative = deviation.relative.max(relative);
        }
        (left.is_nan() && right.is_nan())
            || ulp
                <= rule
                    .get("value")
                    .and_then(Value::as_u64)
                    .ok_or("invalid ULP tolerance")?
    } else {
        assert_eq!(rule.get("value").and_then(Value::as_u64), Some(0));
        actual == expected
    };
    if !matched {
        deviation.mismatches = deviation.mismatches.saturating_add(1);
        differences.push(format!("{path}: Rust={actual}, C={expected}"));
    }
    Ok(())
}

fn assert_golden_bits(actual: &Value, expected: &Value) -> Result<(), TestError> {
    let tolerances = load(&root().join("tolerances.json"))?;
    let fields = expected.as_object().ok_or("reference object missing")?;
    assert_eq!(
        actual.as_object().ok_or("candidate object missing")?.len(),
        fields.len()
    );
    let mut differences = Vec::new();
    for (field, value) in fields {
        let rule = tolerances
            .get("fields")
            .and_then(|rules| rules.get(field))
            .ok_or("missing rule")?;
        compare(
            actual.get(field).ok_or("missing field")?,
            value,
            rule,
            &mut Deviation::default(),
            field,
            &mut differences,
        )?;
    }
    assert!(differences.is_empty(), "{differences:?}");
    Ok(())
}

fn compare_fields(
    actual: &Value,
    expected: &Value,
    rules: &serde_json::Map<String, Value>,
    deviations: &mut BTreeMap<String, Deviation>,
) -> Result<Vec<String>, TestError> {
    if expected.get("first").is_some() {
        assert_eq!(expected.as_object().ok_or("missing case object")?.len(), 3);
        assert_eq!(
            actual.as_object().ok_or("missing candidate object")?.len(),
            3
        );
        let mut differences = Vec::new();
        for name in ["first", "second"] {
            differences.extend(compare_solve_fields(
                actual.get(name).ok_or("missing candidate solve")?,
                expected.get(name).ok_or("missing reference solve")?,
                rules,
                deviations,
                &format!("{name}."),
            )?);
        }
        let calls = expected
            .get("calls")
            .and_then(Value::as_array)
            .ok_or("missing calls")?;
        let candidate_calls = actual
            .get("calls")
            .and_then(Value::as_array)
            .ok_or("missing candidate calls")?;
        compare(
            &json!(candidate_calls.len()),
            &json!(calls.len()),
            rules.get("calls").ok_or("missing calls rule")?,
            deviations.entry("calls".into()).or_default(),
            "calls.length",
            &mut differences,
        )?;
        for (index, (actual, expected)) in candidate_calls.iter().zip(calls).enumerate() {
            assert_eq!(actual.as_object().ok_or("missing call object")?.len(), 3);
            assert_eq!(
                expected
                    .as_object()
                    .ok_or("missing reference call object")?
                    .len(),
                3
            );
            for field in ["call", "return_code", "error"] {
                let key = format!("calls[].{field}");
                compare(
                    actual.get(field).ok_or("missing call field")?,
                    expected.get(field).ok_or("missing reference call field")?,
                    rules.get(&key).ok_or("missing call rule")?,
                    deviations.entry(key).or_default(),
                    &format!("calls[{index}].{field}"),
                    &mut differences,
                )?;
            }
        }
        return Ok(differences);
    }
    compare_solve_fields(actual, expected, rules, deviations, "")
}

fn compare_solve_fields(
    actual: &Value,
    expected: &Value,
    rules: &serde_json::Map<String, Value>,
    deviations: &mut BTreeMap<String, Deviation>,
    prefix: &str,
) -> Result<Vec<String>, TestError> {
    let expected_fields = expected.as_object().ok_or("reference object missing")?;
    let actual_fields = actual.as_object().ok_or("candidate object missing")?;
    assert_eq!(
        expected_fields.keys().collect::<Vec<_>>(),
        actual_fields.keys().collect::<Vec<_>>()
    );
    assert_eq!(expected_fields.len(), 15);
    let mut differences = Vec::new();
    for (field, value) in expected_fields {
        let key = format!("{prefix}{field}");
        let rule = rules.get(&key).ok_or("missing field rule")?;
        assert!(
            rule.get("reason")
                .and_then(Value::as_str)
                .is_some_and(|s| !s.is_empty())
        );
        compare(
            actual.get(field).ok_or("missing candidate field")?,
            value,
            rule,
            deviations.entry(key.clone()).or_default(),
            &key,
            &mut differences,
        )?;
    }
    Ok(differences)
}

fn save_report(report: &Value) -> Result<(), TestError> {
    let stored = root().join("solver/parity.json");
    if let Some(path) = std::env::var_os("OSQP_SOLVER_PARITY_REPORT") {
        fs::write(path, serde_json::to_string_pretty(report)? + "\n")?;
    }
    if stored.exists() {
        assert_eq!(
            load(&stored)?,
            *report,
            "stored solver parity report is stale"
        );
    }
    Ok(())
}

fn input_hashes() -> Result<Value, TestError> {
    let output = std::process::Command::new("python3")
        .arg("-c")
        .arg("import hashlib,json,pathlib,sys; p=pathlib.Path(sys.argv[1]); print(json.dumps({k:hashlib.sha256((p/v).read_bytes()).hexdigest() for k,v in [('manifest','MANIFEST.sha256'),('spread','spread.json'),('tolerances','tolerances.json')]}))")
        .arg(root()).output()?;
    if !output.status.success() {
        return Err("cannot hash frozen solver inputs".into());
    }
    Ok(serde_json::from_slice(&output.stdout)?)
}

fn check_inventory(level: &str, paths: &[PathBuf]) -> Result<(), TestError> {
    assert_eq!(paths.len(), 395);
    let golden_names = fs::read_dir(root().join("golden").join(level))?
        .map(|entry| {
            entry.map(|entry| {
                entry
                    .path()
                    .with_extension("txt")
                    .file_name()
                    .map(ToOwned::to_owned)
            })
        })
        .collect::<Result<BTreeSet<_>, _>>()?;
    let case_names: BTreeSet<_> = paths
        .iter()
        .map(|p| p.file_name().map(ToOwned::to_owned))
        .collect();
    assert_eq!(golden_names, case_names, "all cases must be accounted for");
    Ok(())
}

fn branch_groups(candidates: &BTreeMap<String, Value>) -> Result<Value, TestError> {
    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    let mut statuses = BTreeSet::new();
    for (name, value) in candidates {
        let solves = if let Some(first) = value.get("first") {
            vec![first, value.get("second").ok_or("missing second solve")?]
        } else {
            vec![value]
        };
        for value in solves {
            let status = value
                .get("status")
                .and_then(Value::as_str)
                .ok_or("missing status")?;
            let updates = value
                .get("rho_updates")
                .and_then(Value::as_u64)
                .ok_or("missing update count")?;
            let (_, filename) = name.split_once('/').ok_or("case build level missing")?;
            let case = read_case(root().join("corpus").join(filename))?;
            let scaling = if case.settings.scaling == 0 {
                "scaling_off"
            } else {
                "scaling_on"
            };
            let penalty = if updates > 0 {
                "rho_updated"
            } else {
                "rho_unchanged"
            };
            for group in [status, scaling, penalty] {
                let count = counts.entry(group.to_owned()).or_default();
                *count = count.saturating_add(1);
            }
            statuses.insert(
                value
                    .get("status_val")
                    .and_then(Value::as_i64)
                    .ok_or("missing status code")?,
            );
        }
    }
    Ok(json!({"observed": counts,
        "statuses_reached": statuses,
        "excluded": ["time limit exit (timers disabled)", "interrupts"],
        "claim": "Observable branch groups only; source branch coverage is not measured."}))
}

fn check_branch_groups(coverage: &Value, excluded: &BTreeMap<&str, u64>) -> Result<(), TestError> {
    println!("solver_core branch groups: {coverage}");
    println!(
        "solver_core out of scope: {}",
        serde_json::to_string(excluded)?
    );
    assert!(excluded.is_empty());
    assert_eq!(
        coverage.get("statuses_reached"),
        Some(&json!([1, 2, 3, 4, 5, 6, 7, 9]))
    );
    Ok(())
}

fn level_report(
    level: &str,
    counts: (u64, u64, u64),
    deviations: &BTreeMap<String, Deviation>,
    polish_outcomes: &BTreeMap<i64, u64>,
) -> Result<BTreeMap<String, Value>, TestError> {
    let fields: BTreeMap<_, _> = deviations
        .iter()
        .map(|(field, d)| (field.clone(), d.json()))
        .collect();
    let (compared, rejections, out) = counts;
    println!(
        "solver_core {level}: {compared} cases compared, {rejections} setup rejections matched, {out} out of scope; worst deviation per field: {}",
        serde_json::to_string(&fields)?
    );
    println!(
        "solver_core {level} polish outcomes: {}",
        serde_json::to_string(polish_outcomes)?
    );
    assert_eq!(
        *polish_outcomes,
        BTreeMap::from([(-1, 2), (0, 2), (1, 18), (2, 4)])
    );
    assert_eq!(counts, (362, 33, 0));
    Ok(fields)
}

fn print_named_case(level: &str, name: &std::ffi::OsStr, actual: &Value) -> Result<(), TestError> {
    if matches!(
        name.to_str(),
        Some("analytic_update_q.txt" | "extra_calls__recover_limit.txt")
    ) {
        let second = actual.get("second").ok_or("missing named second solve")?;
        println!("solver_core {level} {}: {second}", name.to_string_lossy());
        if name == "analytic_update_q.txt" {
            let component = |field| {
                second
                    .get(field)
                    .and_then(Value::as_array)
                    .and_then(|v| v.first())
                    .and_then(Value::as_f64)
                    .ok_or("missing analytic solution")
            };
            let primal = component("x")?;
            let dual = component("y")?;
            println!("analytic_update_q: x = {primal:.4}, y = {dual:.4}");
            assert!((primal - 1.0).abs() < 1e-4 && (dual + 4.0).abs() < 1e-4);
        }
    }
    Ok(())
}

#[test]
fn solver_core() -> Result<(), TestError> {
    let tolerances = load(&root().join("tolerances.json"))?;
    let rules = tolerances
        .get("fields")
        .and_then(Value::as_object)
        .ok_or("missing field tolerances")?;
    let mut compared = 0_u64;
    let mut rejections = 0_u64;
    let out_of_scope = 0_u64;
    let mut failing_cases = Vec::new();
    let mut candidates = BTreeMap::new();
    let all_paths = paths()?;
    let mut by_level = BTreeMap::new();
    let mut total = Deviation::default();
    let mut polish_by_level = BTreeMap::new();
    let excluded: BTreeMap<&str, u64> = BTreeMap::new();
    for level in ["O0", "O2"] {
        let mut deviations: BTreeMap<String, Deviation> = BTreeMap::new();
        let mut polish_outcomes: BTreeMap<i64, u64> = BTreeMap::new();
        let (mut level_compared, mut level_rejections, level_out) = (0_u64, 0_u64, 0_u64);
        check_inventory(level, &all_paths)?;
        for path in &all_paths {
            let name = path.file_name().ok_or("case filename missing")?;
            let expected = load(
                &root()
                    .join("golden")
                    .join(level)
                    .join(name)
                    .with_extension("json"),
            )?;
            let case = read_case(path)?;
            if expected.get("setup_error").is_some() {
                let actual = setup_rejection(&case)?;
                if actual != expected {
                    failing_cases.push(json!({"case": name.to_string_lossy(), "build": level,
                        "differences": [format!("setup: Rust={actual}, C={expected}")]}));
                }
                rejections = rejections.saturating_add(1);
                level_rejections = level_rejections.saturating_add(1);
                continue;
            }
            let actual = solve(path)?;
            if case.settings.polishing == 1 && case.calls.is_none() && !case.warm_start_previous {
                let outcome = actual
                    .get("status_polish")
                    .and_then(Value::as_i64)
                    .ok_or("missing polish outcome")?;
                let count = polish_outcomes.entry(outcome).or_default();
                *count = count.saturating_add(1);
            }
            let differences = compare_fields(&actual, &expected, rules, &mut deviations)?;
            print_named_case(level, name, &actual)?;
            if !differences.is_empty() {
                failing_cases.push(json!({"case": name.to_string_lossy(), "build": level, "differences": differences}));
            }
            candidates.insert(format!("{level}/{}", name.to_string_lossy()), actual);
            compared = compared.saturating_add(1);
            level_compared = level_compared.saturating_add(1);
        }
        let fields = level_report(
            level,
            (level_compared, level_rejections, level_out),
            &deviations,
            &polish_outcomes,
        )?;
        for deviation in deviations.values() {
            total.merge(deviation);
        }
        polish_by_level.insert(level, polish_outcomes);
        by_level.insert(level, fields);
    }
    println!(
        "solver_core: {compared} cases compared, {rejections} setup rejections matched, {out_of_scope} out of scope, {} mismatches",
        failing_cases.len(),
    );
    for failure in &failing_cases {
        println!("{failure}");
    }
    let coverage = branch_groups(&candidates)?;
    check_branch_groups(&coverage, &excluded)?;
    let mut routine = total.json();
    let routine_fields = routine.as_object_mut().ok_or("missing routine object")?;
    routine_fields.insert("builds".into(), json!(2));
    routine_fields.insert("cases".into(), json!(compared));
    let report = json!({"routines": {"solver_core": routine}, "inputs_sha256": input_hashes()?,
            "cases": compared, "out_of_scope": out_of_scope,
            "setup_rejections": rejections,
            "polish_outcomes": polish_by_level,
            "excluded": excluded,
            "mismatches": failing_cases.len(), "build_levels": by_level, "failures": failing_cases,
            "branch_groups": coverage});
    save_report(&report)?;
    if let Some(path) = std::env::var_os("OSQP_SOLVER_OUTPUT") {
        fs::write(path, serde_json::to_vec(&candidates)?)?;
    }
    assert_eq!(compared, 724);
    assert_eq!(rejections, 66);
    assert_eq!(out_of_scope, 0);
    assert!(failing_cases.is_empty(), "solver parity failed");
    Ok(())
}

#[test]
fn one_and_four_threads_have_identical_solutions() -> Result<(), TestError> {
    let mut cases = Vec::new();
    for path in paths()? {
        let expected = load(
            &root()
                .join("golden/O2")
                .join(path.file_name().ok_or("missing filename")?)
                .with_extension("json"),
        )?;
        if expected.get("setup_error").is_none() {
            cases.push(path);
        }
    }
    assert_eq!(cases.len(), 362);
    let run = || -> Result<Vec<u8>, TestError> {
        let values = cases
            .iter()
            .map(|p| solve(p))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(serde_json::to_vec(&values)?)
    };
    let serial = run()?;
    if let Some(path) = std::env::var_os("OSQP_SOLVER_ONE_THREAD_OUTPUT") {
        fs::write(path, &serial)?;
    }
    std::thread::scope(|scope| -> Result<(), TestError> {
        let guards: Vec<_> = (0..4).map(|_| scope.spawn(run)).collect();
        for (index, guard) in guards.into_iter().enumerate() {
            let bytes = guard.join().map_err(|_| "solver thread panicked")??;
            assert_eq!(bytes, serial);
            if index == 0
                && let Some(path) = std::env::var_os("OSQP_SOLVER_FOUR_THREAD_OUTPUT")
            {
                fs::write(path, &bytes)?;
            }
        }
        Ok(())
    })
}

#[test]
fn parity_comparison_rejects_one_bit_and_signed_zero_errors() -> Result<(), TestError> {
    let rules = load(&root().join("tolerances.json"))?;
    let rule = rules
        .get("fields")
        .and_then(|fields| fields.get("obj_val"))
        .ok_or("missing objective rule")?;
    for (actual, expected) in [
        (f64::from_bits(1.0_f64.to_bits().saturating_add(1)), 1.0),
        (-0.0, 0.0),
    ] {
        let mut deviation = Deviation::default();
        let mut differences = Vec::new();
        compare(
            &scalar(actual),
            &scalar(expected),
            rule,
            &mut deviation,
            "obj_val",
            &mut differences,
        )?;
        assert_eq!(deviation.mismatches, 1);
        assert_eq!(deviation.ulp, 1);
        assert_eq!(differences.len(), 1);
    }
    Ok(())
}

#[test]
fn validated_settings_solve_to_golden_bits() -> Result<(), TestError> {
    for name in [
        "extra_settings__device",
        "extra_settings__direct",
        "extra_settings__no_solution_allocation",
        "extra_settings__profiler",
        "extra_settings__cold",
        "extra_settings__scaling_one",
        "extra_settings__rho_huge",
        "extra_settings__rho_scalar",
        "extra_settings__sigma",
        "extra_settings__alpha_one",
        "extra_settings__cg",
        "one_variable__adaptive_off",
        "extra_settings__adaptive_interval",
        "extra_settings__adaptive_fraction",
        "extra_settings__adaptive_tolerance",
        "extra_settings__one_iteration",
        "extra_settings__abs_zero",
        "extra_settings__rel_zero",
        "extra_settings__prim_inf_small",
        "extra_settings__dual_inf_small",
        "extra_settings__scaled_termination",
        "extra_settings__termination_zero",
        "extra_settings__dualgap_off",
        "extra_settings__time_limit",
        "extra_settings__polish_zero",
        "extra_settings__polish_five",
        "extra_settings__delta",
    ] {
        let actual = solve(&root().join("corpus").join(format!("{name}.txt")))?;
        let expected = load(&root().join("golden/O2").join(format!("{name}.json")))?;
        assert_golden_bits(&actual, &expected)?;
    }
    let case = read_case(root().join("corpus/one_variable__defaults.txt"))?;
    let mut settings = case.settings.clone();
    // These validated settings take effect only when polishing is enabled.
    settings.delta = 1e-5;
    settings.polish_refine_iter = 1;
    let mut solver = setup(case.problem()?, Settings::new(settings.clone())?)?;
    let info = solver.solve()?;
    assert_golden_bits(
        &output(&info, &solver.get_solution()?),
        &load(&root().join("golden/O2/one_variable__defaults.json"))?,
    )?;
    settings.polishing = 1;
    let mut solver = setup(case.problem()?, Settings::new(settings)?)?;
    assert_eq!(solver.solve()?.status_polish, 1);
    Ok(())
}

#[test]
fn setup_rejections_match_c_code_and_text() -> Result<(), TestError> {
    for level in ["O0", "O2"] {
        let mut count = 0_u64;
        for path in paths()? {
            let expected = load(
                &root()
                    .join("golden")
                    .join(level)
                    .join(path.file_name().ok_or("missing case name")?)
                    .with_extension("json"),
            )?;
            if expected.get("setup_error").is_some() {
                assert_eq!(
                    setup_rejection(&read_case(&path)?)?,
                    expected,
                    "{}",
                    path.display()
                );
                count = count.saturating_add(1);
            }
        }
        assert_eq!(count, 33);
    }
    Ok(())
}

#[test]
fn storage_tags_follow_the_problem_matrix_role() -> Result<(), TestError> {
    use osqp::{CscMatrix, Problem, Triangle};
    let matrix = |entries: &[(usize, usize, f64)], triangle| {
        CscMatrix::from_triplets(2, 2, entries, triangle)
    };
    let problem = |p_tag, a_tag| {
        Problem::new(
            matrix(&[(0, 0, 2.0), (0, 1, 0.25), (1, 1, 3.0)], p_tag)?,
            vec![1.0, -1.0],
            matrix(&[(0, 0, 1.0), (0, 1, 0.5), (1, 1, 1.0)], a_tag)?,
            vec![-1.0, -1.0],
            vec![1.0, 1.0],
        )
    };
    let solve = |problem| -> Result<Value, TestError> {
        let mut solver = setup(problem, Settings::default())?;
        let info = solver.solve()?;
        Ok(output(&info, &solver.get_solution()?))
    };
    let expected = solve(problem(Triangle::Upper, Triangle::Full)?)?;
    assert_eq!(solve(problem(Triangle::Full, Triangle::Upper)?)?, expected);
    Ok(())
}
