// SPDX-License-Identifier: Apache-2.0
//! Check CSC helpers and KKT assembly against the frozen C outputs.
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
use osqp::{CscMatrix, Triangle, csc_utils, kkt};
use serde_json::{Value, json};
use std::{
    fs,
    path::{Path, PathBuf},
};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("reference/kkt")
}

// Read the exact bits written by Python float.hex, without decimal conversion.
fn number(text: &str) -> f64 {
    match text {
        "nan" => return f64::NAN,
        "inf" => return f64::INFINITY,
        "-inf" => return f64::NEG_INFINITY,
        _ => (),
    }
    let (negative, text) = text.strip_prefix('-').map_or((false, text), |s| (true, s));
    let (mantissa, exponent) = text.strip_prefix("0x").unwrap().split_once('p').unwrap();
    let (whole, fraction) = mantissa.split_once('.').unwrap();
    let fraction = u64::from_str_radix(&format!("{fraction:0<13}"), 16).unwrap();
    let exponent: i64 = exponent.parse().unwrap();
    let bits = if whole == "0" {
        fraction
    } else {
        (u64::try_from(exponent + 1023).unwrap() << 52) | fraction
    };
    f64::from_bits(bits | (u64::from(negative) << 63))
}

struct Reader<'a>(std::str::SplitWhitespace<'a>);
impl Reader<'_> {
    fn integer(&mut self) -> i64 {
        self.0.next().unwrap().parse().unwrap()
    }
    fn size(&mut self) -> usize {
        usize::try_from(self.integer()).unwrap()
    }
    fn sizes(&mut self, n: usize) -> Vec<usize> {
        (0..n).map(|_| self.size()).collect()
    }
    fn numbers(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| number(self.0.next().unwrap())).collect()
    }
    fn matrix(&mut self, rows: usize, cols: usize, nz: usize, triangle: Triangle) -> CscMatrix {
        let p = self.sizes(cols + 1);
        let i = self.sizes(nz);
        let x = self.numbers(nz);
        CscMatrix::new(rows, cols, p, i, x, triangle).unwrap()
    }
}

struct Case {
    p: CscMatrix,
    a: CscMatrix,
    newp: Vec<f64>,
    newa: Vec<f64>,
    vector: bool,
    eqmode: usize,
    nullperm: bool,
    done: bool,
    pidx: Option<Vec<usize>>,
    aidx: Option<Vec<usize>>,
    sigma: f64,
    scalar: f64,
    newscalar: f64,
    tol: f64,
    rho: Vec<f64>,
    newrho: Vec<f64>,
    perm: Vec<usize>,
    mask: Vec<i64>,
    counts: Vec<usize>,
}
impl Case {
    #[expect(
        clippy::similar_names,
        clippy::many_single_char_names,
        reason = "Match the P and A fields of the C driver input"
    )]
    fn read(path: &Path) -> Self {
        let text = fs::read_to_string(path).unwrap();
        let mut r = Reader(text.split_whitespace());
        let n = r.size();
        let m = r.size();
        let pn = r.size();
        let an = r.size();
        let vector = r.size() != 0;
        let eqmode = r.size();
        let nullperm = r.size() != 0;
        let done = r.size() != 0;
        let pmode = r.integer();
        let amode = r.integer();
        let scalars = r.numbers(4);
        let p = r.matrix(n, n, pn, Triangle::Upper);
        let newp = r.numbers(pn);
        let a = r.matrix(m, n, an, Triangle::Full);
        let newa = r.numbers(an);
        let rho = r.numbers(m);
        let newrho = r.numbers(m);
        let perm = r.sizes(n);
        let mask = (0..m).map(|_| r.integer()).collect();
        let pidx = if pmode < 0 {
            None
        } else {
            Some(r.sizes(usize::try_from(pmode).unwrap()))
        };
        let aidx = if amode < 0 {
            None
        } else {
            Some(r.sizes(usize::try_from(amode).unwrap()))
        };
        let counts = r.sizes(n);
        assert!(r.0.next().is_none());
        Self {
            p,
            a,
            newp,
            newa,
            vector,
            eqmode,
            nullperm,
            done,
            pidx,
            aidx,
            sigma: scalars[0],
            scalar: scalars[1],
            newscalar: scalars[2],
            tol: scalars[3],
            rho,
            newrho,
            perm,
            mask,
            counts,
        }
    }
    fn b(&self, source: &CscMatrix, restored: bool) -> CscMatrix {
        let mut x = source.values().to_vec();
        if self.eqmode == 1 && !x.is_empty() {
            x[0] += 1.0;
        }
        let cols = source.cols() - usize::from(!restored && self.eqmode == 3);
        let rows = source.rows() + usize::from(!restored && self.eqmode == 2);
        let end = source.col_ptr()[cols];
        x.truncate(end);
        let mut pointers = source.col_ptr()[..=cols].to_vec();
        let mut indices = source.row_idx()[..end].to_vec();
        if self.eqmode == 4 {
            indices[1] = 0;
        }
        if self.eqmode == 5 {
            pointers[1] = 0;
        }
        CscMatrix::new(rows, cols, pointers, indices, x, Triangle::Full).unwrap()
    }
    fn output(&self, name: &str) -> Value {
        match name {
            "csc_is_eq" => json!(usize::from(csc_utils::csc_is_eq(
                &self.p,
                &self.b(&self.p, false),
                self.tol
            ))),
            "csc_cumsum" => {
                let mut counts = self.counts.clone();
                let mut p = vec![0; counts.len() + 1];
                let total = csc_utils::csc_cumsum(&mut p, &mut counts).unwrap();
                json!({"total":total, "p":p, "c":counts})
            }
            "csc_submatrix_byrows" => {
                matrix(&csc_utils::csc_submatrix_byrows(&self.a, &self.mask).unwrap())
            }
            "csc_extract_diag" => floats(&csc_utils::csc_extract_diag(&self.p)),
            "csc_pinv" | "csc_symperm" => {
                let pinv =
                    csc_utils::csc_pinv((!self.nullperm).then_some(&self.perm[..]), self.p.cols())
                        .unwrap();
                if name == "csc_pinv" {
                    return json!(pinv);
                }
                let source = if self.eqmode == 6 { &self.a } else { &self.p };
                let s = csc_utils::csc_symperm(source, pinv.as_deref()).unwrap();
                let map: Vec<i64> = s
                    .mapping
                    .iter()
                    .map(|i| i.map_or(-1, |i| i64::try_from(i).unwrap()))
                    .collect();
                json!({"matrix":raw_matrix(&s.pattern, &s.row_idx, &s.values), "map":map})
            }
            "csc_copy" => matrix(&self.b(&csc_utils::csc_copy(&self.p), true)),
            "csc_to_dns" => floats(&csc_utils::csc_to_dns(&self.a).unwrap()),
            "csc_done" => csc_utils::csc_done(self.p.clone(), self.done)
                .as_ref()
                .map_or(Value::Null, matrix),
            _ => {
                let rho: Vec<_> = self.rho.iter().map(|&v| 1.0 / v).collect();
                let newrho: Vec<_> = self.newrho.iter().map(|&v| 1.0 / v).collect();
                let mut k = kkt::form_kkt(
                    &self.p,
                    &self.a,
                    self.sigma,
                    self.vector.then_some(&rho[..]),
                    self.scalar,
                )
                .unwrap();
                if name == "form_KKT" {
                    return json!({"matrix":k_matrix(&k), "PtoKKT":k.p_to_kkt(), "AtoKKT":k.a_to_kkt(), "rho_diag":k.rho_diag()});
                }
                kkt::update_kkt_p(
                    &mut k,
                    &self.p,
                    &self.newp,
                    self.pidx.as_deref(),
                    self.sigma,
                )
                .unwrap();
                if name == "update_KKT_P" {
                    return k_matrix(&k);
                }
                kkt::update_kkt_a(&mut k, &self.a, &self.newa, self.aidx.as_deref()).unwrap();
                if name == "update_KKT_A" {
                    return k_matrix(&k);
                }
                assert_eq!(name, "update_KKT_param2");
                kkt::update_kkt_param2(&mut k, self.vector.then_some(&newrho[..]), self.newscalar)
                    .unwrap();
                k_matrix(&k)
            }
        }
    }
}
fn floats(x: &[f64]) -> Value {
    json!(
        x.iter()
            .map(|v| format!("{:016x}", v.to_bits()))
            .collect::<Vec<_>>()
    )
}
fn raw_matrix(a: &CscMatrix, indices: &[usize], x: &[f64]) -> Value {
    json!({"rows":a.rows(), "cols":a.cols(), "p":a.col_ptr(), "i":indices, "x":floats(x)})
}
fn matrix(a: &CscMatrix) -> Value {
    raw_matrix(a, a.row_idx(), a.values())
}
fn k_matrix(k: &kkt::Kkt) -> Value {
    raw_matrix(k.pattern(), k.pattern().row_idx(), k.values())
}

fn compare(a: &Value, b: &Value) -> usize {
    match (a, b) {
        (Value::Object(a), Value::Object(b)) => {
            assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>());
            a.iter().map(|(k, v)| compare(v, &b[k])).sum()
        }
        (Value::Array(a), Value::Array(b)) => {
            assert_eq!(a.len(), b.len());
            a.iter().zip(b).map(|(a, b)| compare(a, b)).sum()
        }
        (Value::String(a), Value::String(b)) => {
            let a = u64::from_str_radix(a, 16).unwrap();
            let b = u64::from_str_radix(b, 16).unwrap();
            if f64::from_bits(b).is_nan() {
                assert!(f64::from_bits(a).is_nan());
            } else {
                assert_eq!(a, b);
            }
            1
        }
        _ => {
            assert_eq!(a, b);
            usize::from(!a.is_null())
        }
    }
}
fn check_rules(value: &Value, prefix: &str, rules: &Value) {
    if let Value::Object(fields) = value {
        for (name, value) in fields {
            let path = if prefix.is_empty() {
                name.clone()
            } else {
                format!("{prefix}.{name}")
            };
            check_rules(value, &path, rules);
        }
    } else {
        let key = if prefix.is_empty() { "result" } else { prefix };
        assert_eq!(rules[key]["kind"], "exact");
        assert_eq!(rules[key]["value"], 0);
    }
}

fn run_routine(name: &str) -> Value {
    let tolerances: Value =
        serde_json::from_str(&fs::read_to_string(root().join("../tolerances.json")).unwrap())
            .unwrap();
    let mut paths: Vec<_> = fs::read_dir(root().join("cases"))
        .unwrap()
        .map(|p| p.unwrap().path())
        .collect();
    paths.sort();
    assert_eq!(paths.len(), 336);
    let mut values = 0;
    for path in &paths {
        let case = Case::read(path);
        let result = case.output(name);
        for level in ["O0", "O2"] {
            let golden: Value = serde_json::from_str(
                &fs::read_to_string(
                    root()
                        .join("golden")
                        .join(level)
                        .join(path.file_name().unwrap()),
                )
                .unwrap(),
            )
            .unwrap();
            check_rules(&golden[name], "", &tolerances["kkt"][name]["outputs"]);
            values += compare(&result, &golden[name]);
        }
    }
    json!({"cases":paths.len(), "values":values, "builds":2, "failures":0,
        "max_ulp":0, "max_absolute_error":0, "max_relative_error":0})
}
macro_rules! routine {
    ($test:ident, $name:literal) => {
        #[test]
        fn $test() {
            run_routine($name);
        }
    };
}
routine!(csc_is_eq, "csc_is_eq");
routine!(csc_cumsum, "csc_cumsum");
routine!(csc_submatrix_byrows, "csc_submatrix_byrows");
routine!(csc_extract_diag, "csc_extract_diag");
routine!(csc_pinv, "csc_pinv");
routine!(csc_symperm, "csc_symperm");
routine!(csc_copy, "csc_copy");
routine!(csc_to_dns, "csc_to_dns");
routine!(csc_done, "csc_done");
routine!(form_kkt, "form_KKT");
routine!(update_kkt_p, "update_KKT_P");
routine!(update_kkt_a, "update_KKT_A");
routine!(update_kkt_param2, "update_KKT_param2");

#[test]
fn parity_report() {
    let inventory: Value =
        serde_json::from_str(&fs::read_to_string(root().join("ROUTINES.json")).unwrap()).unwrap();
    let mut results = serde_json::Map::new();
    let tolerances: Value =
        serde_json::from_str(&fs::read_to_string(root().join("../tolerances.json")).unwrap())
            .unwrap();
    assert_eq!(
        tolerances["kkt"].as_object().unwrap().len(),
        inventory["routines"].as_array().unwrap().len()
    );
    for routine in inventory["routines"].as_array().unwrap() {
        let name = routine["c_function"].as_str().unwrap();
        for rule in tolerances["kkt"][name]["outputs"]
            .as_object()
            .unwrap()
            .values()
        {
            assert_eq!(rule["kind"], "exact");
            assert_eq!(rule["value"], 0);
            assert_eq!(rule["nan"], "class");
            assert_ne!(rule["reason"].as_str().unwrap(), "");
        }
        results.insert(name.into(), run_routine(name));
    }
    let report = json!({"routines":results});
    if let Some(path) = std::env::var_os("OSQP_KKT_PARITY_REPORT") {
        fs::write(path, serde_json::to_string_pretty(&report).unwrap() + "\n").unwrap();
    }
    if root().join("parity.json").exists() {
        let stored: Value =
            serde_json::from_str(&fs::read_to_string(root().join("parity.json")).unwrap()).unwrap();
        assert_eq!(report["routines"], stored["routines"]);
    }
}

#[test]
fn closed_form_and_signed_zero() {
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper).unwrap();
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full).unwrap();
    let mut k = kkt::form_kkt(&p, &a, 1.0, Some(&[1.0 / 4.0]), 0.0).unwrap();
    assert_eq!(k.pattern().col_ptr(), &[0, 1, 3]);
    assert_eq!(k.pattern().row_idx(), &[0, 0, 1]);
    assert_eq!(
        k.values().iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        [3.0_f64.to_bits(), 1.0_f64.to_bits(), (-0.25_f64).to_bits()]
    );
    assert_eq!(k.p_to_kkt(), &[0]);
    assert_eq!(k.a_to_kkt(), &[1]);
    assert_eq!(k.rho_diag(), &[2]);
    for zero in [0.0, -0.0] {
        let mut k = kkt::form_kkt(&p, &a, 1.0, None, zero).unwrap();
        assert_eq!(k.values()[2].to_bits(), 0);
        kkt::update_kkt_param2(&mut k, None, zero).unwrap();
        assert_eq!(k.values()[2].to_bits(), (-zero).to_bits());
    }
    kkt::update_kkt_p(&mut k, &p, &[f64::INFINITY], None, f64::NEG_INFINITY).unwrap();
    assert!(k.values()[0].is_nan());
    kkt::update_kkt_a(&mut k, &a, &[f64::from_bits(1)], Some(&[0, 0])).unwrap();
    assert_eq!(k.values()[1].to_bits(), 1);
}

#[test]
fn validation_is_atomic_and_empty_inputs_work() {
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper).unwrap();
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Full).unwrap();
    let mut k = kkt::form_kkt(&p, &a, 1.0, None, 1.0).unwrap();
    let before = k.values().to_vec();
    for bad in [vec![1], vec![0, usize::MAX]] {
        assert!(kkt::update_kkt_p(&mut k, &p, &[3.0], Some(&bad), 1.0).is_err());
        assert!(kkt::update_kkt_a(&mut k, &a, &[3.0], Some(&bad)).is_err());
    }
    assert!(kkt::update_kkt_p(&mut k, &p, &[], None, 1.0).is_err());
    assert!(kkt::update_kkt_a(&mut k, &a, &[], None).is_err());
    assert!(kkt::update_kkt_param2(&mut k, Some(&[]), 1.0).is_err());
    let changed = CscMatrix::from_triplets(1, 1, &[], Triangle::Upper).unwrap();
    assert!(kkt::update_kkt_p(&mut k, &changed, &[], None, 1.0).is_err());
    assert!(kkt::update_kkt_a(&mut k, &changed, &[], None).is_err());
    assert_eq!(k.values(), before);
    assert!(kkt::form_kkt(&a, &a, 1.0, None, 1.0).is_err());
    assert!(kkt::form_kkt(&p, &a, 1.0, Some(&[]), 1.0).is_err());
    let mut ptr = [7; 3];
    let mut counts = [usize::MAX, 1];
    assert!(csc_utils::csc_cumsum(&mut ptr, &mut counts).is_err());
    assert_eq!(ptr, [7; 3]);
    assert_eq!(counts, [usize::MAX, 1]);
    assert!(csc_utils::csc_cumsum(&mut [], &mut []).is_err());
    for perm in [&[1][..], &[0, 0][..], &[2, 0][..]] {
        assert!(csc_utils::csc_pinv(Some(perm), 2).is_err());
    }
    assert!(csc_utils::csc_symperm(&p, Some(&[1])).is_err());
    let rect = CscMatrix::from_triplets(2, 1, &[], Triangle::Full).unwrap();
    assert!(csc_utils::csc_symperm(&rect, None).is_err());
    assert!(csc_utils::csc_submatrix_byrows(&a, &[]).is_err());
    assert_eq!(
        csc_utils::csc_submatrix_byrows(&p, &[1]).unwrap().values(),
        p.values()
    );
    let empty_p = CscMatrix::from_triplets(0, 0, &[], Triangle::Upper).unwrap();
    let empty_a = CscMatrix::from_triplets(0, 0, &[], Triangle::Full).unwrap();
    assert_eq!(
        kkt::form_kkt(&empty_p, &empty_a, 1.0, None, 0.0)
            .unwrap()
            .values(),
        &[] as &[f64]
    );
    assert_eq!(csc_utils::csc_pinv(Some(&[]), 0).unwrap(), Some(vec![]));
    assert_eq!(
        csc_utils::csc_symperm(&empty_p, None)
            .unwrap()
            .pattern
            .col_ptr(),
        &[0]
    );
    assert_eq!(csc_utils::csc_extract_diag(&empty_p), [] as [f64; 0]);
    assert_eq!(csc_utils::csc_to_dns(&empty_p).unwrap(), [] as [f64; 0]);
    assert_eq!(csc_utils::csc_cumsum(&mut [1], &mut []).unwrap(), 0);
    let huge = CscMatrix::new(usize::MAX, 1, vec![0, 0], vec![], vec![], Triangle::Full).unwrap();
    assert!(csc_utils::csc_to_dns(&huge).is_err());
    assert!(kkt::form_kkt(&p, &huge, 1.0, None, 0.0).is_err());
}

#[test]
fn symperm_keeps_raw_order_and_skips_lower_entries() {
    let a = CscMatrix::from_triplets(
        3,
        3,
        &[
            (0, 0, -0.0),
            (1, 0, 9.0),
            (0, 1, 2.0),
            (1, 1, 3.0),
            (0, 2, 4.0),
            (2, 2, 5.0),
        ],
        Triangle::Full,
    )
    .unwrap();
    let s = csc_utils::csc_symperm(&a, Some(&[2, 1, 0])).unwrap();
    assert_eq!(s.mapping[1], None);
    assert!(s.row_idx.windows(2).any(|w| w[0] > w[1]));
    let identity = csc_utils::csc_symperm(&a, None).unwrap();
    assert_eq!(identity.row_idx, &[0, 0, 1, 0, 2]);
    assert_eq!(identity.values[0].to_bits(), (-0.0_f64).to_bits());
    assert!(csc_utils::csc_is_eq(&a, &a, f64::NAN));
    assert!(!csc_utils::csc_is_eq(&a, &a, -1.0));
}

#[test]
fn thread_counts_keep_bits() {
    let run = || {
        ["case_100.txt", "edge_00.txt", "edge_09.txt"]
            .iter()
            .map(|file| {
                let case = Case::read(&root().join("cases").join(file));
                [
                    "form_KKT",
                    "update_KKT_P",
                    "update_KKT_A",
                    "update_KKT_param2",
                    "csc_symperm",
                ]
                .iter()
                .map(|name| case.output(name))
                .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>()
    };
    let serial = run();
    for threads in [1, 2] {
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..threads).map(|_| scope.spawn(run)).collect();
            for handle in handles {
                assert_eq!(handle.join().unwrap(), serial);
            }
        });
    }
}

#[test]
fn update_rejects_each_difference_alone() {
    let full = |rows, cols, entries: &[_]| {
        CscMatrix::from_triplets(rows, cols, entries, Triangle::Full).unwrap()
    };
    let p = CscMatrix::from_triplets(2, 2, &[], Triangle::Upper).unwrap();
    let a = full(2, 2, &[(0, 0, 1.0)]);
    let mut k = kkt::form_kkt(&p, &a, 1.0, None, 1.0).unwrap();
    let before: Vec<_> = k.values().iter().map(|v| v.to_bits()).collect();
    for (what, matrix, values) in [
        ("rows", full(3, 2, &[(0, 0, 1.0)]), vec![2.0]),
        ("columns", full(2, 3, &[(0, 0, 1.0)]), vec![2.0]),
        ("column pointers", full(2, 2, &[(0, 1, 1.0)]), vec![2.0]),
        ("row index", full(2, 2, &[(1, 0, 1.0)]), vec![2.0]),
        ("value count", a.clone(), vec![2.0, 2.0]),
    ] {
        let result = kkt::update_kkt_a(&mut k, &matrix, &values, None);
        assert!(matches!(result, Err(osqp::Error::Shape { .. })), "{what}");
    }
    let after: Vec<_> = k.values().iter().map(|v| v.to_bits()).collect();
    assert_eq!(before, after);
}
