// SPDX-License-Identifier: Apache-2.0
//! Check QDLDL factor and solve against the frozen C outputs.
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
#![expect(clippy::panic, reason = "A case must name a known QDLDL routine")]
use osqp::{CscMatrix, Error as MatrixError, Triangle, qdldl};
use serde_json::{Value, json};
use std::{fs, path::PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("reference/qdldl")
}

fn cases() -> Vec<PathBuf> {
    let mut paths: Vec<_> = fs::read_dir(root().join("cases"))
        .unwrap()
        .map(|p| p.unwrap().path())
        .collect();
    paths.sort();
    assert_eq!(paths.len(), 348);
    paths
}

// Python float.hex writes 13 fractional digits for nonzero doubles. Read
// their bits directly so test input conversion cannot add roundoff.
fn hex_float(text: &str) -> f64 {
    let (negative, text) = text.strip_prefix('-').map_or((false, text), |v| (true, v));
    let (mantissa, exponent) = text.strip_prefix("0x").unwrap().split_once('p').unwrap();
    let (whole, fraction) = mantissa.split_once('.').unwrap();
    let fraction = format!("{fraction:0<13}");
    let fraction = u64::from_str_radix(&fraction, 16).unwrap();
    let exponent: i64 = exponent.parse().unwrap();
    let bits = if whole == "0" {
        fraction
    } else {
        (u64::try_from(exponent + 1023).unwrap() << 52) | fraction
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

struct Case {
    n: usize,
    lp: Vec<usize>,
    li: Vec<usize>,
    values: Vec<f64>,
    rhs: Vec<Vec<f64>>,
}

impl Case {
    fn read(path: &PathBuf) -> Self {
        let text = fs::read_to_string(path).unwrap();
        let mut words = text.split_whitespace();
        let n = words.next().unwrap().parse().unwrap();
        let nz: usize = words.next().unwrap().parse().unwrap();
        let nrhs: usize = words.next().unwrap().parse().unwrap();
        let lp = (0..=n)
            .map(|_| words.next().unwrap().parse().unwrap())
            .collect();
        let li = (0..nz)
            .map(|_| words.next().unwrap().parse().unwrap())
            .collect();
        let values = (0..nz).map(|_| hex_float(words.next().unwrap())).collect();
        let rhs = (0..nrhs)
            .map(|_| (0..n).map(|_| hex_float(words.next().unwrap())).collect())
            .collect();
        assert!(words.next().is_none());
        Self {
            n,
            lp,
            li,
            values,
            rhs,
        }
    }

    fn matrix(&self) -> Result<CscMatrix, MatrixError> {
        CscMatrix::new(
            self.n,
            self.n,
            self.lp.clone(),
            self.li.clone(),
            self.values.clone(),
            Triangle::Upper,
        )
    }
}

fn golden(path: &std::path::Path, level: &str) -> Value {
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
}

fn integers(actual: &[usize], expected: &Value) -> usize {
    let expected: Vec<usize> = expected
        .as_array()
        .unwrap()
        .iter()
        .map(|v| usize::try_from(v.as_u64().unwrap()).unwrap())
        .collect();
    assert_eq!(actual, expected);
    actual.len()
}

fn floats(actual: &[f64], expected: &Value) -> usize {
    let expected = expected.as_array().unwrap();
    assert_eq!(actual.len(), expected.len());
    for (&value, bits) in actual.iter().zip(expected) {
        let bits = u64::from_str_radix(bits.as_str().unwrap(), 16).unwrap();
        if f64::from_bits(bits).is_nan() {
            assert!(value.is_nan());
        } else {
            assert_eq!(
                value.to_bits(),
                bits,
                "actual {value}, expected {}",
                f64::from_bits(bits)
            );
        }
    }
    actual.len()
}

fn tree_arrays(s: &qdldl::Symbolic, g: &Value) -> usize {
    let counts = integers(s.counts(), &g["lnz"]);
    let parents: Vec<i64> = s
        .parents()
        .iter()
        .map(|p| p.map_or(-1, |p| i64::try_from(p).unwrap()))
        .collect();
    assert_eq!(json!(parents), g["etree"]);
    counts + parents.len()
}

fn factor_arrays(f: &qdldl::Factor, g: &Value) -> usize {
    integers(&f.lp, &g["lp"])
        + integers(&f.li, &g["li"])
        + floats(&f.lx, &g["lx"])
        + floats(&f.d, &g["d"])
        + floats(&f.dinv, &g["dinv"])
}

// The raw C corpus has two duplicate patterns outside CscMatrix's contract.
// Test their rejection, and count them apart from numerical parity cases.
fn matrix_or_rejection(case: &Case, path: &std::path::Path) -> Option<CscMatrix> {
    match case.matrix() {
        Ok(a) => Some(a),
        Err(error) => {
            let name = path.file_stem().unwrap().to_str().unwrap();
            assert!(matches!(error, MatrixError::EntryOrder));
            assert!(matches!(
                name,
                "duplicate_lower_error" | "duplicate_upper_accepted"
            ));
            None
        }
    }
}

fn run_routine(name: &str) -> Value {
    let mut count = 0;
    let mut values = 0;
    let mut rejected = 0;
    for path in cases() {
        let case = Case::read(&path);
        let Some(a) = matrix_or_rejection(&case, &path) else {
            rejected += 1;
            continue;
        };
        let mut called = false;
        for level in ["O0", "O2"] {
            let g = golden(&path, level);
            if name == "QDLDL_etree" {
                called = true;
                match qdldl::etree(&a) {
                    Ok(s) => {
                        assert_eq!(json!(s.nnz()), g["sum_lnz"]);
                        values += 1 + tree_arrays(&s, &g);
                    }
                    Err(qdldl::Error::Tree { code, partial }) => {
                        assert_eq!(json!(code), g["sum_lnz"]);
                        values += 1 + tree_arrays(&partial, &g);
                        assert!(qdldl::factor(&a, &partial).is_err());
                    }
                    Err(error) => panic!("Unexpected tree error: {error}"),
                }
                continue;
            }
            let Ok(s) = qdldl::etree(&a) else { continue };
            if name == "QDLDL_factor" {
                match qdldl::factor(&a, &s) {
                    Ok(f) => {
                        called = true;
                        assert_eq!(json!(f.positive_pivots), g["factor_code"]);
                        values += 1 + factor_arrays(&f, &g);
                    }
                    Err(qdldl::Error::ZeroPivot { code, partial, .. }) => {
                        called = true;
                        assert_eq!(json!(code), g["factor_code"]);
                        values += 1 + factor_arrays(&partial, &g);
                    }
                    Err(qdldl::Error::Empty) => assert!(g["factor_code"].is_null()),
                    Err(error) => panic!("Unexpected factor error: {error}"),
                }
                continue;
            }
            let (lp, li, lx, dinv) = if case.n == 0 {
                (vec![0], vec![], vec![], vec![])
            } else {
                let Ok(f) = qdldl::factor(&a, &s) else {
                    continue;
                };
                (f.lp, f.li, f.lx, f.dinv)
            };
            let key = match name {
                "QDLDL_Lsolve" => "lsolve",
                "QDLDL_Ltsolve" => "ltsolve",
                "QDLDL_solve" => "solve",
                _ => panic!("Unknown routine"),
            };
            assert_eq!(g[key].as_array().unwrap().len(), case.rhs.len());
            for (rhs, expected) in case.rhs.iter().zip(g[key].as_array().unwrap()) {
                let mut x = rhs.clone();
                match name {
                    "QDLDL_Lsolve" => qdldl::lsolve(&lp, &li, &lx, &mut x),
                    "QDLDL_Ltsolve" => qdldl::ltsolve(&lp, &li, &lx, &mut x),
                    _ => qdldl::solve(&lp, &li, &lx, &dinv, &mut x),
                }
                .unwrap();
                values += floats(&x, expected);
            }
            called = true;
        }
        count += usize::from(called);
    }
    assert!(count >= 300, "{name}: {count} cases");
    println!(
        "{name}: {count} cases, {values} values, 2 builds, 0 mismatched; {rejected} invalid CSC cases rejected"
    );
    json!({"cases":count, "values":values, "builds":2, "rejected_patterns":rejected, "failures":0, "max_absolute_error":0, "max_relative_error":0, "max_ulp":0})
}

#[test]
fn etree_parity() {
    run_routine("QDLDL_etree");
}
#[test]
fn factor_parity() {
    run_routine("QDLDL_factor");
}
#[test]
fn lsolve_parity() {
    run_routine("QDLDL_Lsolve");
}
#[test]
fn ltsolve_parity() {
    run_routine("QDLDL_Ltsolve");
}
#[test]
fn solve_parity() {
    run_routine("QDLDL_solve");
}

#[test]
fn parity_report_and_tolerances() {
    let names = [
        "QDLDL_etree",
        "QDLDL_factor",
        "QDLDL_Lsolve",
        "QDLDL_Ltsolve",
        "QDLDL_solve",
    ];
    let tolerances: Value =
        serde_json::from_str(&fs::read_to_string(root().join("../tolerances.json")).unwrap())
            .unwrap();
    let mut routines = serde_json::Map::new();
    for name in names {
        for rule in tolerances["qdldl"][name]["outputs"]
            .as_object()
            .unwrap()
            .values()
        {
            assert_eq!(rule["kind"], "exact");
            assert_eq!(rule["value"], 0);
            assert_eq!(rule["nan"], "class");
            assert_ne!(rule["reason"].as_str().unwrap(), "");
        }
        routines.insert(name.into(), run_routine(name));
    }
    let result = json!({"routines":routines,"cases":348,"failures":0,"rule":"NaNs compare as a class; every other value and integer is exact. Two duplicate patterns are rejected before numerical calls."});
    let path = root().join("parity.json");
    if path.exists() {
        let report: Value = serde_json::from_str(&fs::read_to_string(path).unwrap()).unwrap();
        assert_eq!(report["results"], result);
    }
    if let Some(path) = std::env::var_os("OSQP_QDLDL_PARITY_REPORT") {
        fs::write(path, serde_json::to_string_pretty(&result).unwrap() + "\n").unwrap();
    }
}

#[test]
fn analytic_and_zero_pivot() {
    let a = CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 1.0), (0, 1, 1.0), (1, 1, -1.0)],
        Triangle::Upper,
    )
    .unwrap();
    let f = qdldl::factor(&a, &qdldl::etree(&a).unwrap()).unwrap();
    assert_eq!(f.lp, [0, 1, 1]);
    assert_eq!(f.li, [1]);
    assert_eq!(f.lx[0].to_bits(), 1.0_f64.to_bits());
    assert_eq!(
        f.d.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        [1.0_f64.to_bits(), (-2.0_f64).to_bits()]
    );
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 0.0)], Triangle::Upper).unwrap();
    let error = qdldl::factor(&a, &qdldl::etree(&a).unwrap()).unwrap_err();
    assert!(matches!(
        error,
        qdldl::Error::ZeroPivot {
            code: -1,
            pivot: 0,
            ..
        }
    ));
    println!("zero pivot: {error}");
}

#[test]
fn invalid_inputs_leave_solve_outputs_unchanged() {
    let bad = [
        (vec![], vec![], vec![]),
        (vec![1, 1, 1], vec![1], vec![1.0]),
        (vec![0, 2, 1], vec![1], vec![1.0]),
        (vec![0, usize::MAX, 1], vec![1], vec![1.0]),
        (vec![0, 1, 1], vec![2], vec![1.0]),
        (vec![0, 1, 1], vec![0], vec![1.0]),
        (vec![0, 1, 1], vec![1], vec![]),
        (vec![0, 2, 2], vec![1, 1], vec![1.0, 1.0]),
    ];
    for (lp, li, lx) in bad {
        let mut x = [2.0, 3.0];
        assert!(qdldl::lsolve(&lp, &li, &lx, &mut x).is_err());
        assert!(qdldl::ltsolve(&lp, &li, &lx, &mut x).is_err());
        assert!(qdldl::solve(&lp, &li, &lx, &[1.0, 1.0], &mut x).is_err());
        assert_eq!(x, [2.0, 3.0]);
    }
    let mut x = [2.0, 3.0];
    assert!(qdldl::solve(&[0, 0, 0], &[], &[], &[1.0], &mut x).is_err());
    assert_eq!(x, [2.0, 3.0]);
    let full = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full).unwrap();
    assert!(matches!(
        qdldl::etree(&full),
        Err(qdldl::Error::Shape { .. })
    ));
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper).unwrap();
    let different =
        CscMatrix::from_triplets(2, 2, &[(0, 0, 1.0), (1, 1, 1.0)], Triangle::Upper).unwrap();
    assert!(matches!(
        qdldl::factor(&different, &qdldl::etree(&a).unwrap()),
        Err(qdldl::Error::Shape { .. })
    ));
}

#[test]
fn thread_counts_keep_bits() {
    let a = Case::read(&root().join("cases/generated_335_shape6_n200.txt"))
        .matrix()
        .unwrap();
    let compute = || {
        let f = qdldl::factor(&a, &qdldl::etree(&a).unwrap()).unwrap();
        let mut x = vec![1.0; a.cols()];
        qdldl::solve(&f.lp, &f.li, &f.lx, &f.dinv, &mut x).unwrap();
        (
            f.lp,
            f.li,
            [f.lx, f.d, f.dinv, x]
                .concat()
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>(),
        )
    };
    let serial = compute();
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4).map(|_| scope.spawn(compute)).collect();
        for handle in handles {
            assert_eq!(serial, handle.join().unwrap());
        }
    });
}
