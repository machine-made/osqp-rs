// SPDX-License-Identifier: Apache-2.0
//! Check case headers, golden pairs, and output tolerances.
#![expect(
    clippy::unwrap_used,
    reason = "Tests read frozen cases and compare exact outputs"
)]
#![expect(
    clippy::indexing_slicing,
    reason = "Tests index golden arrays by known case layout"
)]
#![expect(
    clippy::panic,
    reason = "A golden scalar must use a known JSON encoding"
)]
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};

use osqp::{Settings, Solution, Status, read_case};
use serde_json::Value;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("reference")
}
fn files(folder: &Path) -> Vec<PathBuf> {
    let mut result: Vec<_> = fs::read_dir(folder)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .collect();
    result.sort();
    result
}
fn load(path: &Path) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

fn check_rules(value: &Value, path: &str, fields: &Value, seen: &mut BTreeSet<String>) {
    if let Some(object) = value.as_object() {
        for (key, child) in object {
            let next = if path.is_empty() {
                key.clone()
            } else {
                format!("{path}.{key}")
            };
            let rule = &fields[&next];
            assert!(rule.is_object(), "missing tolerance for {next}");
            assert_ne!(rule["reason"].as_str().unwrap(), "");
            assert_eq!(rule["value"], 0);
            let is_float = [
                "x",
                "y",
                "prim_inf_cert",
                "dual_inf_cert",
                "obj_val",
                "prim_res",
                "dual_res",
                "rho_estimate",
            ]
            .contains(&key.as_str());
            assert_eq!(rule["kind"], if is_float { "ulp" } else { "exact" });
            if is_float {
                assert!(
                    rule["reason"]
                        .as_str()
                        .unwrap()
                        .contains("reference/spread.json")
                );
                assert!(rule["reason"].as_str().unwrap().contains("bit-equal"));
            }
            seen.insert(next.clone());
            check_rules(child, &next, fields, seen);
        }
    } else if path == "calls" {
        for child in value.as_array().unwrap() {
            check_rules(child, "calls[]", fields, seen);
        }
    }
}

#[test]
fn tolerances_cover_every_output_field() {
    let rules = load(&root().join("tolerances.json"));
    assert!(
        rules["policy"]
            .as_str()
            .unwrap()
            .contains("only with a new measurement")
    );
    let mut seen = BTreeSet::new();
    let goldens = files(&root().join("golden/O2"));
    assert_eq!(goldens.len(), 395);
    for path in goldens {
        check_rules(&load(&path), "", &rules["fields"], &mut seen);
    }
    assert_eq!(
        seen,
        rules["fields"]
            .as_object()
            .unwrap()
            .keys()
            .cloned()
            .collect()
    );
}

#[test]
fn read_case_matches_all_headers() {
    let paths = files(&root().join("corpus"));
    assert_eq!(paths.len(), 395);
    let mut calls = 0;
    for path in paths {
        let text = fs::read_to_string(&path).unwrap();
        let mut tokens = text.split_whitespace();
        assert_eq!(tokens.next(), Some("OSQP_REFERENCE_V1"));
        let n: usize = tokens.next().unwrap().parse().unwrap();
        let m: usize = tokens.next().unwrap().parse().unwrap();
        assert_eq!(tokens.next(), Some("P"));
        let nnz_p: usize = tokens.next().unwrap().parse().unwrap();
        for _ in 0..3 * nnz_p {
            tokens.next().unwrap();
        }
        assert_eq!(tokens.next(), Some("q"));
        for _ in 0..n {
            tokens.next().unwrap();
        }
        assert_eq!(tokens.next(), Some("A"));
        let nnz_a: usize = tokens.next().unwrap().parse().unwrap();
        let case = read_case(&path).unwrap();
        assert_eq!(
            (case.p.rows(), case.p.cols(), case.p.values().len()),
            (n, n, nnz_p)
        );
        assert_eq!(
            (case.a.rows(), case.a.cols(), case.a.values().len()),
            (m, n, nnz_a)
        );
        assert_eq!((case.q.len(), case.l.len(), case.u.len()), (n, m, m));
        if let Some(parsed) = &case.calls {
            let line = text
                .lines()
                .find(|line| line.starts_with("calls "))
                .unwrap();
            let count: usize = line.split_whitespace().nth(1).unwrap().parse().unwrap();
            assert_eq!(parsed.len(), count);
            calls += parsed.len();
        }
        let output = load(
            &root()
                .join("golden/O2")
                .join(path.file_name().unwrap())
                .with_extension("json"),
        );
        if output.get("setup_error").is_some() {
            // Nonconvex setup is a later factorization check, not a data validation failure.
            if output["setup_error"] == 1 {
                assert!(case.problem().is_err());
            }
            if output["setup_error"] == 2 {
                assert!(Settings::new(case.settings.clone()).is_err());
            }
        } else {
            assert!(case.problem().is_ok(), "{}", path.display());
            assert!(
                Settings::new(case.settings.clone()).is_ok(),
                "{}",
                path.display()
            );
        }
    }
    assert_eq!(calls, 63);
}

fn scalar(value: &Value) -> f64 {
    match value.as_str() {
        Some("NaN") => f64::NAN,
        Some("Infinity") => f64::INFINITY,
        Some("-Infinity") => f64::NEG_INFINITY,
        None => value.as_f64().unwrap(),
        _ => panic!("unknown scalar encoding"),
    }
}
fn vector(value: &Value, size: usize, present: bool) -> Option<Vec<f64>> {
    if !present {
        assert!(value.is_null());
        return None;
    }
    let array = value.as_array().unwrap();
    assert_eq!(array.len(), size);
    Some(array.iter().map(scalar).collect())
}
fn check_solve(value: &Value, n: usize, m: usize) {
    assert_eq!(value.as_object().unwrap().len(), 15);
    let code = value["status_val"].as_i64().unwrap();
    let status = Status::try_from(code).unwrap();
    assert_eq!(value["status"], status.as_str());
    let previous = value["warm_start_status"].as_i64().unwrap();
    for field in ["obj_val", "prim_res", "dual_res", "rho_estimate"] {
        scalar(&value[field]);
    }
    assert!(value["iter"].as_i64().unwrap() >= 0 && value["rho_updates"].as_i64().unwrap() >= 0);
    assert!((-2..=2).contains(&value["status_polish"].as_i64().unwrap()));
    assert!([0, 1].contains(&value["warm_start_previous"].as_i64().unwrap()));
    if previous != 0 {
        Status::try_from(previous).unwrap();
    }
    let has_solution = ![3, 4, 5, 6, 9].contains(&code);
    let mut solution = Solution::default();
    solution.x = vector(&value["x"], n, has_solution);
    solution.y = vector(&value["y"], m, has_solution);
    solution.prim_inf_cert = vector(&value["prim_inf_cert"], m, [3, 4].contains(&code));
    solution.dual_inf_cert = vector(&value["dual_inf_cert"], n, [5, 6].contains(&code));
    assert_eq!(solution.x.is_some(), has_solution);
}

#[test]
fn golden_pairs_are_equal() {
    let o0 = files(&root().join("golden/O0"));
    let o2 = files(&root().join("golden/O2"));
    assert_eq!(o0.len(), 395);
    assert_eq!(o0.len(), o2.len());
    let mut call_cases = 0;
    let mut setup_errors = 0;
    for (left, right) in o0.iter().zip(&o2) {
        assert_eq!(left.file_name(), right.file_name());
        // Byte equality also checks signed zero, which numeric JSON equality can hide.
        assert_eq!(fs::read(left).unwrap(), fs::read(right).unwrap());
        let first = load(left);
        let second = load(right);
        assert_eq!(first, second);
        let case = read_case(
            root()
                .join("corpus")
                .join(left.file_name().unwrap())
                .with_extension("txt"),
        )
        .unwrap();
        let n = case.q.len();
        let m = case.l.len();
        if first.get("setup_error").is_some() {
            setup_errors += 1;
            assert_eq!(first.as_object().unwrap().len(), 2);
            assert!(first["setup_error"].as_i64().unwrap() > 0);
            assert_ne!(first["error"].as_str().unwrap(), "");
        } else if let Some(calls) = first.get("calls") {
            call_cases += 1;
            assert_eq!(first.as_object().unwrap().len(), 3);
            check_solve(&first["first"], n, m);
            check_solve(&first["second"], n, m);
            let lines = fs::read_to_string(
                root()
                    .join("corpus")
                    .join(left.file_name().unwrap())
                    .with_extension("txt"),
            )
            .unwrap();
            let expected: Vec<_> = lines
                .lines()
                .skip_while(|s| !s.starts_with("calls "))
                .skip(1)
                .collect();
            assert_eq!(calls.as_array().unwrap().len(), expected.len());
            for (call, line) in calls.as_array().unwrap().iter().zip(expected) {
                assert_eq!(call.as_object().unwrap().len(), 3);
                assert_eq!(call["call"], line);
                let code = call["return_code"].as_i64().unwrap();
                if code == 0 {
                    assert!(call["error"].is_null());
                } else {
                    assert!(code > 0);
                    assert_ne!(call["error"].as_str().unwrap(), "");
                }
            }
        } else {
            check_solve(&first, n, m);
        }
    }
    assert_eq!((call_cases, setup_errors), (57, 33));
}

#[test]
fn status_numbers_one_through_eleven_map_to_variants() {
    let expected = [
        Status::Solved,
        Status::SolvedInaccurate,
        Status::PrimalInfeasible,
        Status::PrimalInfeasibleInaccurate,
        Status::DualInfeasible,
        Status::DualInfeasibleInaccurate,
        Status::MaxIterations,
        Status::TimeLimit,
        Status::NonConvex,
        Status::Interrupted,
        Status::Unsolved,
    ];
    for (number, status) in (1..=11).zip(expected) {
        assert_eq!(Status::try_from(number).unwrap(), status);
        assert_eq!(status as i64, number);
    }
    for value in [i64::MIN, -1, 0, 12, i64::MAX] {
        assert!(
            matches!(Status::try_from(value), Err(osqp::Error::Status { value: code }) if code == value)
        );
    }
}
