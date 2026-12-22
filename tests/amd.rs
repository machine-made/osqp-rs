// SPDX-License-Identifier: Apache-2.0
//! Check AMD ordering against the frozen C outputs.
#![expect(
    clippy::unwrap_used,
    reason = "Tests read frozen cases and compare exact outputs"
)]
#![expect(
    clippy::indexing_slicing,
    reason = "Tests index golden arrays by known case layout"
)]
#![expect(
    clippy::arithmetic_side_effects,
    reason = "Tests compute case sizes from frozen integer counts"
)]
use osqp::{CscMatrix, Triangle, amd};
use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
    sync::OnceLock,
};

struct Case {
    name: String,
    n: i64,
    ap: Vec<i64>,
    ai: Vec<i64>,
    parent: Vec<i64>,
    nv: Vec<i64>,
    fsize: Vec<i64>,
    control: amd::AmdControl,
    goldens: [Value; 2],
}

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("reference/amd")
}

fn cases() -> &'static [Case] {
    static CASES: OnceLock<Vec<Case>> = OnceLock::new();
    CASES.get_or_init(|| {
        let mut files: Vec<_> = fs::read_dir(root().join("cases"))
            .unwrap()
            .map(|v| v.unwrap().path())
            .collect();
        files.sort();
        assert_eq!(files.len(), 742);
        files.iter().map(|p| read(p)).collect()
    })
}

fn read(path: &Path) -> Case {
    let text = fs::read_to_string(path).unwrap();
    let mut words = text.split_whitespace();
    let n: i64 = words.next().unwrap().parse().unwrap();
    let nz: usize = words.next().unwrap().parse().unwrap();
    let use_control: i64 = words.next().unwrap().parse().unwrap();
    let dense = words.next().unwrap().parse().unwrap();
    let aggressive: f64 = words.next().unwrap().parse().unwrap();
    let control = if use_control == 0 {
        amd::AmdControl::default()
    } else {
        amd::AmdControl::new(dense, aggressive != 0.0).unwrap()
    };
    let nn = usize::try_from(n).unwrap_or(0);
    let mut array = |len| {
        (0..len)
            .map(|_| words.next().unwrap().parse().unwrap())
            .collect()
    };
    let ap = array(nn + 1);
    let ai = array(nz);
    let parent = array(nn);
    let nv = array(nn);
    let fsize = array(nn);
    assert!(words.next().is_none());
    let goldens = ["O0", "O2"].map(|level| {
        serde_json::from_str(
            &fs::read_to_string(
                root()
                    .join("golden")
                    .join(level)
                    .join(path.file_name().unwrap()),
            )
            .unwrap(),
        )
        .unwrap()
    });
    Case {
        name: path.file_name().unwrap().to_str().unwrap().into(),
        n,
        ap,
        ai,
        parent,
        nv,
        fsize,
        control,
        goldens,
    }
}

fn floats(v: &[f64]) -> Value {
    json!(
        v.iter()
            .map(|f| format!("{:016x}", f.to_bits()))
            .collect::<Vec<_>>()
    )
}

fn sorted(a: &amd::Pattern) -> amd::Pattern {
    let r = amd::preprocess(a).unwrap();
    amd::Pattern::new(i64::try_from(a.size()).unwrap(), r.rp, r.ri).unwrap()
}

fn compare(actual: &Value, expected: &Value, name: &str) {
    // AMD has no NaNs on this corpus. This comparator also keeps the
    // declared NaN-class rule for future cases without weakening other bits.
    match (actual, expected) {
        (Value::Object(a), Value::Object(b)) => {
            assert_eq!(a.len(), b.len(), "{name}: object size");
            for (key, value) in a {
                compare(value, &b[key], &format!("{name}.{key}"));
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len(), "{name}: array size");
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                compare(x, y, &format!("{name}[{i}]"));
            }
        }
        (Value::String(a), Value::String(b)) => {
            let x = f64::from_bits(u64::from_str_radix(a, 16).unwrap());
            let y = f64::from_bits(u64::from_str_radix(b, 16).unwrap());
            assert!(a == b || (x.is_nan() && y.is_nan()), "{name}: {a} != {b}");
        }
        _ => assert_eq!(actual, expected, "{name}"),
    }
}

fn output(case: &Case, field: &str) -> Option<Value> {
    if field == "defaults" {
        return Some(floats(&amd::defaults()));
    }
    if field == "postorder" {
        let r = amd::postorder(&case.parent, &case.nv, &case.fsize).unwrap();
        return Some(json!({"order":r.order,"child":r.child,"sibling":r.sibling,"stack":r.stack}));
    }
    if field == "post_tree" {
        let (k, r) = amd::post_tree(&case.parent).unwrap();
        return Some(json!({"k":k,"order":r.order,"child":r.child,"stack":r.stack}));
    }
    let validity = amd::valid(case.n, case.n, &case.ap, &case.ai);
    if field == "valid" {
        return Some(json!(match validity {
            Ok(amd::Validity::Sorted) => 0,
            Ok(_) => 1,
            Err(_) => -2,
        }));
    }
    let pattern = amd::Pattern::new(case.n, case.ap.clone(), case.ai.clone());
    if validity.is_err() {
        assert!(matches!(pattern, Err(amd::Error::Invalid { .. })));
        // The typed constructor excludes all C invalid input paths.
        if field == "order" {
            assert_eq!(case.goldens[0]["order"]["status"], -2);
        }
        return None;
    }
    let pattern = pattern.unwrap();
    if field == "order" {
        let r = amd::order_pattern(&pattern, case.control).unwrap();
        return Some(json!({"status":r.status,"p":r.p,"info":floats(&r.info)}));
    }
    if field == "preprocess" {
        let r = amd::preprocess(&pattern).unwrap();
        return Some(json!({"rp":r.rp,"ri":r.ri,"w":r.w,"flag":r.flag}));
    }
    let pattern = if matches!(validity, Ok(amd::Validity::Jumbled)) {
        sorted(&pattern)
    } else {
        pattern
    };
    match field {
        "aat" => {
            let r = amd::aat(&pattern).unwrap();
            Some(json!({"nzaat":r.nzaat,"len":r.len,"tp":r.tp,"info":floats(&r.info)}))
        }
        "one" if case.n > 0 => {
            let r = amd::one(&pattern, case.control).unwrap();
            Some(json!({"p":r.p,"pinv":r.pinv,"len":r.len,"s":r.s,"info":floats(&r.info)}))
        }
        "two" if case.n > 0 => {
            let r = amd::two(&pattern, case.control).unwrap();
            Some(
                json!({"pe":r.pe,"iw":r.iw,"len":r.len,"nv":r.nv,"next":r.next,"last":r.last,"head":r.head,"elen":r.elen,"degree":r.degree,"w":r.w,"info":floats(&r.info)}),
            )
        }
        _ => None,
    }
}

fn values(v: &Value) -> usize {
    match v {
        Value::Object(v) => v.values().map(values).sum(),
        Value::Array(v) => v.iter().map(values).sum(),
        _ => 1,
    }
}

fn parity(field: &str, count: usize) -> Value {
    let mut checked = 0;
    let mut outputs = serde_json::Map::new();
    for case in cases() {
        if let Some(actual) = output(case, field) {
            for golden in &case.goldens {
                compare(&actual, &golden[field], &format!("{}:{field}", case.name));
            }
            let fields = actual.as_object().cloned().unwrap_or_else(|| {
                serde_json::Map::from_iter([(
                    if field == "valid" {
                        "result"
                    } else {
                        "control"
                    }
                    .into(),
                    actual.clone(),
                )])
            });
            for (key, value) in fields {
                let entry = outputs.entry(key).or_insert_with(|| json!({"values":0,"failures":0,"max_absolute_error":0,"max_relative_error":0,"max_ulp":0}));
                entry["values"] = json!(
                    entry["values"].as_u64().unwrap() + u64::try_from(values(&value) * 2).unwrap()
                );
            }
            checked += 1;
        }
    }
    assert_eq!(checked, count);
    json!({"cases":checked,"builds":2,"rejected_patterns":if field == "order" {6} else {0},"outputs":outputs,"failures":0})
}

#[test]
fn amd_l_order() {
    parity("order", 736);
}

#[test]
fn parity_report_and_tolerances() {
    let mut routines = serde_json::Map::new();
    let tolerances: Value =
        serde_json::from_str(&fs::read_to_string(root().join("../tolerances.json")).unwrap())
            .unwrap();
    for (name, field, count) in [
        ("amd_l_order", "order", 736),
        ("amd_l1", "one", 702),
        ("amd_l2", "two", 702),
        ("amd_l_aat", "aat", 736),
        ("amd_l_preprocess", "preprocess", 736),
        ("amd_l_postorder", "postorder", 742),
        ("amd_l_post_tree", "post_tree", 742),
        ("amd_l_valid", "valid", 742),
        ("amd_l_defaults", "defaults", 742),
    ] {
        let result = parity(field, count);
        let outputs = result["outputs"].as_object().unwrap();
        let rules = tolerances["amd"][name]["outputs"].as_object().unwrap();
        assert_eq!(
            outputs.keys().collect::<Vec<_>>(),
            rules.keys().collect::<Vec<_>>()
        );
        for rule in rules.values() {
            assert_eq!(rule["kind"], "exact");
            assert_eq!(rule["value"], 0);
            assert_eq!(rule["nan"], "class");
            assert_ne!(rule["reason"].as_str().unwrap(), "");
        }
        routines.insert(name.into(), result);
    }
    let report = json!({"cases":742,"routines":routines,"failures":0,"rule":"Every integer and non-NaN bit is exact. NaNs compare as a class. Six invalid patterns return typed errors before ordering."});
    let path = root().join("parity.json");
    let frozen: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
    assert_eq!(frozen["results"], report);
    if let Some(path) = std::env::var_os("OSQP_AMD_PARITY_REPORT") {
        fs::write(path, serde_json::to_string_pretty(&report).unwrap() + "\n").unwrap();
    }
}
#[test]
fn amd_l1() {
    parity("one", 702);
}
#[test]
fn amd_l2() {
    parity("two", 702);
}
#[test]
fn amd_l_aat() {
    parity("aat", 736);
}
#[test]
fn amd_l_preprocess() {
    parity("preprocess", 736);
}
#[test]
fn amd_l_postorder() {
    parity("postorder", 742);
}
#[test]
fn amd_l_post_tree() {
    parity("post_tree", 742);
}
#[test]
fn amd_l_valid() {
    parity("valid", 742);
}
#[test]
fn amd_l_defaults() {
    parity("defaults", 742);
}

#[test]
fn hand_checked_empty_singleton_and_diagonal() {
    let empty = CscMatrix::from_triplets(0, 0, &[], Triangle::Full).unwrap();
    let r = amd::order(&empty, amd::AmdControl::default()).unwrap();
    assert_eq!(r.status, 0);
    assert_eq!(r.p, [] as [i64; 0]);
    let single = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full).unwrap();
    assert_eq!(
        amd::order(&single, amd::AmdControl::default()).unwrap().p,
        [0]
    );
    // AMD_NZ counts stored entries, so the zero-entry diagonal has NZ=0.
    let diagonal = CscMatrix::from_triplets(3, 3, &[], Triangle::Full).unwrap();
    let r = amd::order(&diagonal, amd::AmdControl::default()).unwrap();
    let mut p = r.p;
    p.sort_unstable();
    assert_eq!(p, [0, 1, 2]);
    assert_eq!(r.info[2].to_bits(), 0.0_f64.to_bits());
    assert_eq!(r.info[10].to_bits(), 0.0_f64.to_bits());
}

#[test]
fn invalid_patterns_controls_and_forests_return_errors() {
    for (n, ap, ai) in [
        (1, vec![], vec![]),
        (1, vec![0, 2], vec![0]),
        (2, vec![0, 2, 1], vec![0, 1]),
        (1, vec![0, 1], vec![-1]),
    ] {
        assert!(amd::Pattern::new(n, ap, ai).is_err());
    }
    for parent in [vec![0], vec![1, 0], vec![2, -1], vec![-2]] {
        assert!(amd::post_tree(&parent).is_err());
    }
    assert!(amd::postorder(&[-1], &[], &[1]).is_err());
    assert!(amd::postorder(&[-1], &[1], &[-1]).is_err());
    assert!(amd::postorder(&[1, -1], &[1, 0], &[1, 1]).is_err());
    for dense in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(amd::AmdControl::new(dense, true).is_err());
    }
    let a = CscMatrix::from_triplets(1, 2, &[], Triangle::Full).unwrap();
    assert!(amd::order(&a, amd::AmdControl::default()).is_err());
    let jumbled = amd::Pattern::new(1, vec![0, 2], vec![0, 0]).unwrap();
    assert!(amd::aat(&jumbled).is_err());
    assert!(amd::one(&jumbled, amd::AmdControl::default()).is_err());
    assert!(amd::two(&jumbled, amd::AmdControl::default()).is_err());
}

#[test]
fn original_solver_trace_all_398_permutations() {
    let trace: Value =
        serde_json::from_str(&fs::read_to_string(root().join("trace.json")).unwrap()).unwrap();
    let calls = trace["calls"].as_array().unwrap();
    assert_eq!(calls.len(), 398);
    let mut permutations = Vec::new();
    let mut statuses = Vec::new();
    for call in calls {
        let n = usize::try_from(call["n"].as_u64().unwrap()).unwrap();
        let array = |key| {
            call[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| usize::try_from(v.as_u64().unwrap()).unwrap())
                .collect::<Vec<_>>()
        };
        let ap = array("ap");
        let ai = array("ai");
        let values = vec![0.0; ai.len()];
        let a = CscMatrix::new(n, n, ap, ai, values, Triangle::Full).unwrap();
        let actual = amd::order(&a, amd::AmdControl::default()).unwrap();
        assert_eq!(
            json!(actual.p),
            call["p"],
            "{} call {}",
            call["case"],
            call["call"]
        );
        assert_eq!(json!(actual.status), call["status"]);
        permutations.push(actual.p);
        statuses.push(actual.status);
    }
    if let Some(path) = std::env::var_os("OSQP_AMD_TRACE_CANDIDATE") {
        fs::write(
            path,
            serde_json::to_string(&json!({"p":permutations,"status":statuses})).unwrap() + "\n",
        )
        .unwrap();
    }
}

#[test]
fn pinned_c_transpose_counterexample_matches_each_orientation() {
    let report: Value = serde_json::from_str(
        &fs::read_to_string(root().join("transpose_counterexample.json")).unwrap(),
    )
    .unwrap();
    let mut permutations = Vec::new();
    for case in report["cases"].as_array().unwrap() {
        let array = |key| {
            case[key]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_i64().unwrap())
                .collect::<Vec<_>>()
        };
        let a = amd::Pattern::new(case["n"].as_i64().unwrap(), array("ap"), array("ai")).unwrap();
        let control = amd::AmdControl::new(
            case["dense"].as_f64().unwrap(),
            case["aggressive"].as_bool().unwrap(),
        )
        .unwrap();
        let r = amd::order_pattern(&a, control).unwrap();
        let actual = json!({"status":r.status,"p":r.p,"info":floats(&r.info)});
        for level in ["O0", "O2"] {
            compare(&actual, &case["outputs"][level], level);
        }
        permutations.push(actual["p"].clone());
    }
    assert_ne!(permutations[0], permutations[1]);
    assert_ne!(permutations[2], permutations[3]);
}
