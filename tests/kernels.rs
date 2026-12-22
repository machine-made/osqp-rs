// SPDX-License-Identifier: Apache-2.0
//! Check vector and CSC kernels against the frozen C outputs.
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
#![expect(clippy::panic, reason = "A case must name a known kernel")]
use osqp::{CscMatrix, Error, Triangle, csc_math as m, vector as v};
use std::{fs, path::PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("reference/kernels")
}

#[derive(Clone)]
struct Case {
    rows: usize,
    cols: usize,
    upper: bool,
    alias: i64,
    sign: i64,
    a: Vec<f64>,
    b: Vec<f64>,
    c: Vec<f64>,
    ints: Vec<i64>,
    s: Vec<f64>,
    pointers: Vec<usize>,
    indices: Vec<usize>,
    values: Vec<f64>,
    x: Vec<f64>,
    y: Vec<f64>,
    updates: Vec<usize>,
}

fn floats(line: &str) -> Vec<f64> {
    let mut words = line.split_whitespace();
    let n: usize = words.next().unwrap().parse().unwrap();
    let values: Vec<_> = words
        .map(|w| f64::from_bits(u64::from_str_radix(w, 16).unwrap()))
        .collect();
    assert_eq!(n, values.len());
    values
}
fn integers<T: std::str::FromStr>(line: &str) -> Vec<T>
where
    T::Err: std::fmt::Debug,
{
    let mut words = line.split_whitespace();
    let n: usize = words.next().unwrap().parse().unwrap();
    let values: Vec<_> = words.map(|w| w.parse().unwrap()).collect();
    assert_eq!(n, values.len());
    values
}
impl Case {
    fn load(name: &str, index: usize) -> Self {
        let data =
            fs::read_to_string(root().join(format!("cases/{name}__{index:02}.txt"))).unwrap();
        let lines: Vec<_> = data.lines().collect();
        assert_eq!(lines[0], name);
        assert_eq!(lines.len(), 13);
        let h: Vec<i64> = lines[1]
            .split_whitespace()
            .map(|w| w.parse().unwrap())
            .collect();
        Self {
            rows: h[1].try_into().unwrap(),
            cols: h[2].try_into().unwrap(),
            upper: h[3] != 0,
            alias: h[5],
            sign: h[6],
            a: floats(lines[2]),
            b: floats(lines[3]),
            c: floats(lines[4]),
            ints: integers(lines[5]),
            s: floats(lines[6]),
            pointers: integers(lines[7]),
            indices: integers(lines[8]),
            values: floats(lines[9]),
            x: floats(lines[10]),
            y: floats(lines[11]),
            updates: integers(lines[12]),
        }
    }
    fn pattern(&self) -> CscMatrix {
        CscMatrix::new(
            self.rows,
            self.cols,
            self.pointers.clone(),
            self.indices.clone(),
            vec![0.0; self.values.len()],
            if self.upper {
                Triangle::Upper
            } else {
                Triangle::Full
            },
        )
        .unwrap()
    }
}

#[derive(Debug)]
enum Output {
    Float(Vec<f64>),
    Integer(Vec<i64>),
}
fn float(v: Vec<f64>) -> Output {
    Output::Float(v)
}
fn integer(v: Vec<i64>) -> Output {
    Output::Integer(v)
}
fn indices(v: &[usize]) -> Output {
    integer(v.iter().map(|&x| i64::try_from(x).unwrap()).collect())
}

// The driver writes two records for every call and extra records for flags and row selection.
#[expect(
    clippy::too_many_lines,
    reason = "One dispatch table mirrors all C driver calls for review"
)]
#[expect(
    clippy::many_single_char_names,
    reason = "Names match the C driver operands"
)]
fn run(name: &str, c: &Case) -> Result<Vec<Output>, Error> {
    let mut out = if c.alias != 0 {
        c.a.clone()
    } else {
        c.c.clone()
    };
    let a = if c.alias == 2 {
        None
    } else {
        Some(c.a.as_slice())
    };
    let s = &c.s;
    let mut iv = c.ints.clone();
    let mut extra = Vec::new();
    match name {
        "OSQPVectorf_copy" => v::copy(&mut out, &c.b)?,
        "OSQPVectorf_from_raw" => v::from_raw(&mut out, &c.b)?,
        "OSQPVectorf_to_raw" => v::to_raw(&mut out, &c.b)?,
        "OSQPVectori_from_raw" => {
            v::i_from_raw(&mut iv, &c.ints)?;
            return Ok(vec![float(vec![]), integer(iv)]);
        }
        "OSQPVectori_to_raw" => {
            v::i_to_raw(&mut iv, &c.ints)?;
            return Ok(vec![float(vec![]), integer(iv)]);
        }
        "OSQPVectorf_set_scalar" => v::set_scalar(&mut out, s[0]),
        "vec_set_scalar" => m::vec_set_scalar(&mut out, s[0]),
        "OSQPVectorf_set_scalar_conditional" => {
            v::set_scalar_conditional(&mut out, &iv, s[5], s[6], s[7])?;
        }
        "OSQPVectorf_round_to_zero" => v::round_to_zero(&mut out, s[3]),
        "OSQPVectorf_mult_scalar" => v::mult_scalar(&mut out, s[0]),
        "OSQPVectorf_plus" => v::plus(&mut out, a, &c.b)?,
        "OSQPVectorf_minus" => v::minus(&mut out, a, &c.b)?,
        "OSQPVectorf_add_scaled" => v::add_scaled(&mut out, s[0], a, s[1], &c.b)?,
        "OSQPVectorf_add_scaled3" => {
            v::add_scaled3(&mut out, s[0], a, s[1], &c.b, s[2], Some(&c.c))?;
        }
        "OSQPVectorf_norm_inf" => out = vec![v::norm_inf(&c.a)],
        "OSQPVectorf_scaled_norm_inf" => out = vec![v::scaled_norm_inf(&c.a, &c.b)?],
        "OSQPVectorf_norm_1" => out = vec![v::norm_1(&c.a)],
        "OSQPVectorf_dot_prod" => out = vec![v::dot_prod(&c.a, &c.b)?],
        "OSQPVectorf_dot_prod_signed" => out = vec![v::dot_prod_signed(&c.a, &c.b, c.sign)?],
        "OSQPVectorf_ew_prod" => v::ew_prod(&mut out, a, &c.b)?,
        "OSQPVectorf_all_leq" => {
            return Ok(vec![
                float(vec![]),
                integer(vec![i64::from(v::all_leq(&c.a, &c.b)?)]),
            ]);
        }
        "OSQPVectorf_ew_bound_vec" => v::ew_bound_vec(&mut out, &c.a, &c.b, &c.c)?,
        "OSQPVectorf_project_polar_reccone" => {
            v::project_polar_reccone(&mut out, &c.b, &c.c, s[4])?;
        }
        "OSQPVectorf_in_reccone" => {
            return Ok(vec![
                float(vec![]),
                integer(vec![i64::from(v::in_reccone(
                    &c.a, &c.b, &c.c, s[4], s[3],
                )?)]),
            ]);
        }
        "OSQPVectorf_ew_reciprocal" => v::ew_reciprocal(&mut out, &c.a)?,
        "OSQPVectorf_ew_sqrt" => v::ew_sqrt(&mut out),
        "OSQPVectorf_ew_max_vec" => v::ew_max_vec(&mut out, &c.a, &c.b)?,
        "OSQPVectorf_ew_bounds_type" => {
            let changed = v::ew_bounds_type(&mut iv, &c.a, &c.b, s[3], s[4])?;
            return Ok(vec![
                float(vec![]),
                integer(iv),
                integer(vec![i64::from(changed)]),
            ]);
        }
        "OSQPVectorf_set_scalar_if_lt" => v::set_scalar_if_lt(&mut out, &c.a, s[3], s[0])?,
        "OSQPVectorf_set_scalar_if_gt" => v::set_scalar_if_gt(&mut out, &c.a, s[3], s[0])?,
        _ => {
            let pattern = c.pattern();
            let mut values = c.values.clone();
            let mut y = c.y.clone();
            match name {
                "csc_update_values" | "OSQPMatrix_update_values" => {
                    let count = if c.updates.is_empty() {
                        values.len()
                    } else {
                        c.updates.len()
                    };
                    let new = if count > c.x.len() {
                        vec![s[0]; count]
                    } else {
                        c.x[..count].to_vec()
                    };
                    let idx = if c.updates.is_empty() {
                        None
                    } else {
                        Some(c.updates.as_slice())
                    };
                    let f = if name == "csc_update_values" {
                        m::csc_update_values
                    } else {
                        m::matrix_update_values
                    };
                    f(&pattern, &mut values, &new, idx)?;
                    out = values;
                }
                "csc_scale" | "OSQPMatrix_mult_scalar" => {
                    let f = if name == "csc_scale" {
                        m::csc_scale
                    } else {
                        m::matrix_mult_scalar
                    };
                    f(&pattern, &mut values, s[0])?;
                    out = values;
                }
                "csc_lmult_diag" | "OSQPMatrix_lmult_diag" => {
                    let f = if name == "csc_lmult_diag" {
                        m::csc_lmult_diag
                    } else {
                        m::matrix_lmult_diag
                    };
                    f(&pattern, &mut values, &c.x[..c.rows])?;
                    out = values;
                }
                "csc_rmult_diag" | "OSQPMatrix_rmult_diag" => {
                    let f = if name == "csc_rmult_diag" {
                        m::csc_rmult_diag
                    } else {
                        m::matrix_rmult_diag
                    };
                    f(&pattern, &mut values, &c.x[..c.cols])?;
                    out = values;
                }
                "csc_Axpy" | "csc_Axpy_sym_triu" | "OSQPMatrix_Axpy" => {
                    let f = match name {
                        "csc_Axpy" => m::csc_axpy,
                        "csc_Axpy_sym_triu" => m::csc_axpy_sym_triu,
                        _ => m::matrix_axpy,
                    };
                    f(
                        &pattern,
                        &values,
                        &c.x[..c.cols],
                        &mut y[..c.rows],
                        s[0],
                        s[1],
                    )?;
                    out = y[..c.rows].to_vec();
                }
                "csc_Atxpy" | "OSQPMatrix_Atxpy" => {
                    let f = if name == "csc_Atxpy" {
                        m::csc_atxpy
                    } else {
                        m::matrix_atxpy
                    };
                    f(
                        &pattern,
                        &values,
                        &c.x[..c.rows],
                        &mut y[..c.cols],
                        s[0],
                        s[1],
                    )?;
                    out = y[..c.cols].to_vec();
                }
                "csc_col_norm_inf" | "OSQPMatrix_col_norm_inf" => {
                    let f = if name == "csc_col_norm_inf" {
                        m::csc_col_norm_inf
                    } else {
                        m::matrix_col_norm_inf
                    };
                    f(&pattern, &values, &mut y[..c.cols])?;
                    out = y[..c.cols].to_vec();
                }
                "csc_row_norm_inf" | "OSQPMatrix_row_norm_inf" => {
                    let f = if name == "csc_row_norm_inf" {
                        m::csc_row_norm_inf
                    } else {
                        m::matrix_row_norm_inf
                    };
                    f(&pattern, &values, &mut y[..c.rows])?;
                    out = y[..c.rows].to_vec();
                }
                "OSQPMatrix_submatrix_byrows" => {
                    let mask: Vec<_> = (0..c.rows)
                        .map(|i| {
                            i64::try_from((i + usize::try_from(c.alias).unwrap()) % 2).unwrap()
                        })
                        .collect();
                    let (selected, values) = m::matrix_submatrix_byrows(&pattern, &values, &mask)?;
                    extra = vec![
                        indices(&[selected.rows(), selected.cols()]),
                        indices(selected.col_ptr()),
                        indices(selected.row_idx()),
                    ];
                    out = values;
                }
                _ => panic!("Unmapped kernel {name}"),
            }
        }
    }
    let mut result = vec![float(out), integer(vec![])];
    result.extend(extra);
    Ok(result)
}

fn check(name: &str, case: usize, result: &[Output], level: &str) -> (usize, usize) {
    let data =
        fs::read_to_string(root().join(format!("golden/{level}/{name}__{case:02}.txt"))).unwrap();
    let lines: Vec<_> = data.lines().collect();
    assert_eq!(lines.len(), result.len());
    let mut nf = 0;
    let mut ni = 0;
    for (line, output) in lines.iter().zip(result) {
        match output {
            Output::Float(actual) => {
                assert!(line.starts_with("f "));
                let expected = floats(&line[2..]);
                assert_eq!(actual.len(), expected.len());
                for (i, (&a, &e)) in actual.iter().zip(&expected).enumerate() {
                    assert!(
                        if e.is_nan() {
                            a.is_nan()
                        } else {
                            a.to_bits() == e.to_bits()
                        },
                        "{name}__{case:02} {level} f[{i}]: actual {:016x}, expected {:016x}",
                        a.to_bits(),
                        e.to_bits()
                    );
                }
                nf += actual.len();
            }
            Output::Integer(actual) => {
                assert!(line.starts_with("i "));
                let expected: Vec<i64> = integers(&line[2..]);
                assert_eq!(actual, &expected, "{name}__{case:02} {level}");
                ni += actual.len();
            }
        }
    }
    (nf, ni)
}

fn case_count(name: &str) -> usize {
    fs::read_dir(root().join("cases"))
        .unwrap()
        .filter(|entry| {
            entry
                .as_ref()
                .unwrap()
                .file_name()
                .to_str()
                .unwrap()
                .starts_with(&format!("{name}__"))
        })
        .count()
}

fn parity(name: &str) {
    let count = case_count(name);
    for case in 0..count {
        let result = run(name, &Case::load(name, case)).unwrap();
        for level in ["O0", "O2"] {
            check(name, case, &result, level);
        }
    }
    println!("{name}: {count} cases, 2 builds, 0 mismatched bit patterns");
}

macro_rules! kernels { ($($test:ident => $name:literal),* $(,)?) => { $(#[test] fn $test() { parity($name); })* }; }
kernels! {
    csc_atxpy => "csc_Atxpy", csc_axpy => "csc_Axpy", csc_axpy_sym_triu => "csc_Axpy_sym_triu",
    csc_col_norm_inf => "csc_col_norm_inf", csc_lmult_diag => "csc_lmult_diag", csc_rmult_diag => "csc_rmult_diag",
    csc_row_norm_inf => "csc_row_norm_inf", csc_scale => "csc_scale", csc_update_values => "csc_update_values", vec_set_scalar => "vec_set_scalar",
    matrix_atxpy => "OSQPMatrix_Atxpy", matrix_axpy => "OSQPMatrix_Axpy", matrix_col_norm_inf => "OSQPMatrix_col_norm_inf",
    matrix_lmult_diag => "OSQPMatrix_lmult_diag", matrix_mult_scalar => "OSQPMatrix_mult_scalar", matrix_rmult_diag => "OSQPMatrix_rmult_diag",
    matrix_row_norm_inf => "OSQPMatrix_row_norm_inf", matrix_submatrix_byrows => "OSQPMatrix_submatrix_byrows", matrix_update_values => "OSQPMatrix_update_values",
    add_scaled => "OSQPVectorf_add_scaled", add_scaled3 => "OSQPVectorf_add_scaled3", all_leq => "OSQPVectorf_all_leq", copy => "OSQPVectorf_copy",
    dot_prod => "OSQPVectorf_dot_prod", dot_prod_signed => "OSQPVectorf_dot_prod_signed", ew_bound_vec => "OSQPVectorf_ew_bound_vec",
    ew_bounds_type => "OSQPVectorf_ew_bounds_type", ew_max_vec => "OSQPVectorf_ew_max_vec", ew_prod => "OSQPVectorf_ew_prod",
    ew_reciprocal => "OSQPVectorf_ew_reciprocal", ew_sqrt => "OSQPVectorf_ew_sqrt", from_raw => "OSQPVectorf_from_raw",
    in_reccone => "OSQPVectorf_in_reccone", minus => "OSQPVectorf_minus", mult_scalar => "OSQPVectorf_mult_scalar",
    norm_1 => "OSQPVectorf_norm_1", norm_inf => "OSQPVectorf_norm_inf", plus => "OSQPVectorf_plus",
    project_polar_reccone => "OSQPVectorf_project_polar_reccone", round_to_zero => "OSQPVectorf_round_to_zero",
    scaled_norm_inf => "OSQPVectorf_scaled_norm_inf", set_scalar => "OSQPVectorf_set_scalar", set_scalar_conditional => "OSQPVectorf_set_scalar_conditional",
    set_scalar_if_gt => "OSQPVectorf_set_scalar_if_gt", set_scalar_if_lt => "OSQPVectorf_set_scalar_if_lt", to_raw => "OSQPVectorf_to_raw",
    i_from_raw => "OSQPVectori_from_raw", i_to_raw => "OSQPVectori_to_raw",
}

#[test]
fn inventory_and_parity_report() {
    let listing: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(root().join("KERNELS.json")).unwrap()).unwrap();
    let mut report = serde_json::Map::new();
    let mut total_cases = 0;
    let tolerances: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(root().join("../tolerances.json")).unwrap())
            .unwrap();
    assert_eq!(
        tolerances["kernels"].as_object().unwrap().len(),
        listing["kernels"].as_array().unwrap().len()
    );
    for entry in listing["kernels"].as_array().unwrap() {
        let name = entry["c_function"].as_str().unwrap();
        let rule = &tolerances["kernels"][name]["outputs"]["all"];
        assert_eq!(rule["kind"], "exact");
        assert_eq!(rule["value"], 0);
        assert_eq!(rule["nan"], "class");
        assert_ne!(rule["reason"].as_str().unwrap(), "");
        let mut floats = 0;
        let mut integers = 0;
        let count = case_count(name);
        total_cases += count;
        for case in 0..count {
            let result = run(name, &Case::load(name, case)).unwrap();
            for level in ["O0", "O2"] {
                let (nf, ni) = check(name, case, &result, level);
                floats += nf;
                integers += ni;
            }
        }
        report.insert(name.into(), serde_json::json!({"cases":count,"builds":2,"float_values":floats,"integer_values":integers,"failures":0,"max_absolute_error":0,"max_relative_error":0,"max_ulp":0,"tolerance":"exact bits and integers; NaNs compare as a class"}));
    }
    assert_eq!(report.len(), 48);
    if root().join("parity.json").is_file() {
        let committed: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(root().join("parity.json")).unwrap()).unwrap();
        assert_eq!(
            committed["kernels"],
            serde_json::Value::Object(report.clone())
        );
        assert_eq!(committed["cases"], total_cases);
        assert_eq!(committed["failures"], 0);
    }
    if let Some(path) = std::env::var_os("OSQP_KERNEL_PARITY_REPORT") {
        fs::write(path, serde_json::to_string_pretty(&serde_json::json!({"kernels":report,"cases":total_cases,"failures":0,"rule":"NaNs compare as a class; every other value has exact bits."})).unwrap() + "\n").unwrap();
    }
    println!("48 kernels, {total_cases} cases, 2 builds, 0 mismatched bit patterns");
}

#[test]
fn thread_counts_keep_bits() {
    let names = [
        "OSQPVectorf_dot_prod",
        "OSQPVectorf_add_scaled3",
        "csc_Axpy",
        "csc_Atxpy",
        "OSQPMatrix_row_norm_inf",
    ];
    for name in names {
        let c = Case::load(name, 13);
        let serial = run(name, &c).unwrap();
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..4)
                .map(|_| scope.spawn(|| run(name, &c).unwrap()))
                .collect();
            for h in handles {
                let parallel = h.join().unwrap();
                for (a, b) in serial.iter().zip(&parallel) {
                    match (a, b) {
                        (Output::Float(a), Output::Float(b)) => assert_eq!(
                            a.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                            b.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
                        ),
                        (Output::Integer(a), Output::Integer(b)) => assert_eq!(a, b),
                        _ => panic!("Output kinds differ"),
                    }
                }
            }
        });
    }
}

#[test]
fn invalid_lengths_and_indices_leave_outputs_unchanged() {
    let mut out = [7.0];
    for error in [
        v::copy(&mut out, &[]),
        v::from_raw(&mut out, &[]),
        v::to_raw(&mut out, &[]),
        v::plus(&mut out, Some(&[]), &[1.0]),
        v::minus(&mut out, None, &[]),
        v::add_scaled(&mut out, 1.0, Some(&[]), 1.0, &[1.0]),
        v::add_scaled3(&mut out, 1.0, None, 1.0, &[1.0], 1.0, Some(&[])),
        v::ew_prod(&mut out, Some(&[]), &[1.0]),
        v::ew_bound_vec(&mut out, &[1.0], &[1.0], &[]),
        v::project_polar_reccone(&mut out, &[], &[1.0], 1e20),
        v::ew_reciprocal(&mut out, &[]),
        v::ew_max_vec(&mut out, &[], &[1.0]),
        v::set_scalar_if_lt(&mut out, &[], 0.0, 1.0),
        v::set_scalar_if_gt(&mut out, &[], 0.0, 1.0),
        v::set_scalar_conditional(&mut out, &[], -1.0, 0.0, 1.0),
    ] {
        assert!(matches!(error, Err(Error::Shape { .. })));
    }
    assert_eq!(out, [7.0]);
    assert!(v::scaled_norm_inf(&[], &[1.0]).is_err());
    assert!(v::dot_prod(&[], &[1.0]).is_err());
    assert!(v::dot_prod_signed(&[], &[1.0], 1).is_err());
    assert!(v::all_leq(&[], &[1.0]).is_err());
    assert!(v::in_reccone(&[1.0], &[1.0], &[], 1e20, 1e-8).is_err());
    let mut flags = [7];
    assert!(v::i_from_raw(&mut flags, &[]).is_err());
    assert!(v::i_to_raw(&mut flags, &[]).is_err());
    assert!(v::ew_bounds_type(&mut flags, &[1.0], &[], 1e-8, 1e20).is_err());
    assert_eq!(flags, [7]);
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full).unwrap();
    for error in [
        m::csc_scale(&a, &mut [], 1.0),
        m::csc_lmult_diag(&a, &mut out, &[]),
        m::csc_rmult_diag(&a, &mut out, &[]),
        m::csc_axpy(&a, &[1.0], &[], &mut out, 1.0, 0.0),
        m::csc_atxpy(&a, &[], &[1.0], &mut out, 1.0, 0.0),
        m::csc_axpy_sym_triu(&a, &[1.0], &[1.0], &mut out, 1.0, 0.0),
        m::csc_col_norm_inf(&a, &[], &mut out),
        m::csc_row_norm_inf(&a, &[], &mut out),
        m::matrix_row_norm_inf(&a, &[], &mut out),
        m::csc_update_values(&a, &mut out, &[], None),
        m::csc_update_values(&a, &mut out, &[1.0], Some(&[])),
    ] {
        assert!(matches!(error, Err(Error::Shape { .. })));
    }
    assert_eq!(out, [7.0]);
    assert!(matches!(
        m::csc_update_values(&a, &mut out, &[1.0, 2.0], Some(&[0, 1])),
        Err(Error::IndexRange)
    ));
    assert_eq!(out, [7.0]);
    assert!(m::matrix_submatrix_byrows(&a, &[1.0], &[]).is_err());
    let upper = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper).unwrap();
    assert!(m::matrix_submatrix_byrows(&upper, &[1.0], &[1]).is_err());
    assert!(m::matrix_row_norm_inf(&upper, &[1.0], &mut []).is_err());
}
