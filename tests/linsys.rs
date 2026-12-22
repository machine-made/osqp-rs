// SPDX-License-Identifier: Apache-2.0
//! Parity tests for the QDLDL linear-system wrapper.
//! Each routine compares both C builds. The trace test replays recorded hashes.

use osqp::linsys::{Error as LinError, LinSys, MatrixUpdate};
use osqp::{CscMatrix, Triangle};
use serde_json::Value;
use std::collections::BTreeMap;
use std::str::SplitWhitespace;
use std::sync::OnceLock;
use std::{fs, path::PathBuf};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("reference/linsys")
}

fn take<'a>(words: &mut SplitWhitespace<'a>) -> Result<&'a str, String> {
    words
        .next()
        .ok_or_else(|| "The case ended early.".to_string())
}

fn integer(words: &mut SplitWhitespace<'_>) -> Result<i64, String> {
    let text = take(words)?;
    text.parse()
        .map_err(|_| format!("Bad integer in a case: {text}"))
}

fn size(words: &mut SplitWhitespace<'_>) -> Result<usize, String> {
    usize::try_from(integer(words)?).map_err(|_| "A case size does not fit.".to_string())
}

fn sizes(words: &mut SplitWhitespace<'_>, count: usize) -> Result<Vec<usize>, String> {
    let mut values = Vec::new();
    for _ in 0..count {
        values.push(size(words)?);
    }
    Ok(values)
}

// Python float.hex stores the exact bits. Decimal text would round them.
fn number(text: &str) -> Result<f64, String> {
    match text {
        "nan" => return Ok(f64::NAN),
        "inf" => return Ok(f64::INFINITY),
        "-inf" => return Ok(f64::NEG_INFINITY),
        _ => {}
    }
    let (negative, text) = text
        .strip_prefix('-')
        .map_or((false, text), |rest| (true, rest));
    let rest = text
        .strip_prefix("0x")
        .ok_or_else(|| format!("Bad float in a case: {text}"))?;
    let (mantissa, exponent) = rest
        .split_once('p')
        .ok_or_else(|| format!("Bad float in a case: {text}"))?;
    let (whole, fraction) = mantissa
        .split_once('.')
        .ok_or_else(|| format!("Bad float in a case: {text}"))?;
    let fraction = format!("{fraction:0<13}");
    let fraction =
        u64::from_str_radix(&fraction, 16).map_err(|_| format!("Bad float in a case: {text}"))?;
    let exponent: i64 = exponent
        .parse()
        .map_err(|_| format!("Bad float in a case: {text}"))?;
    let bits = if whole == "0" {
        fraction
    } else if whole == "1" {
        let biased = exponent
            .checked_add(1023)
            .ok_or_else(|| "A float exponent does not fit.".to_string())?;
        let biased =
            u64::try_from(biased).map_err(|_| "A float exponent does not fit.".to_string())?;
        let shifted = biased
            .checked_shl(52)
            .ok_or_else(|| "A float exponent does not fit.".to_string())?;
        shifted | fraction
    } else {
        return Err(format!("Bad float in a case: {text}"));
    };
    let sign = u64::from(negative)
        .checked_shl(63)
        .ok_or_else(|| "A float sign does not fit.".to_string())?;
    Ok(f64::from_bits(bits | sign))
}

fn numbers(words: &mut SplitWhitespace<'_>, count: usize) -> Result<Vec<f64>, String> {
    let mut values = Vec::new();
    for _ in 0..count {
        values.push(number(take(words)?)?);
    }
    Ok(values)
}

fn matrix(
    words: &mut SplitWhitespace<'_>,
    rows: usize,
    cols: usize,
    nnz: usize,
    triangle: Triangle,
) -> Result<CscMatrix, String> {
    let pointers = cols
        .checked_add(1)
        .ok_or_else(|| "A matrix size does not fit.".to_string())?;
    let col_ptr = sizes(words, pointers)?;
    let row_idx = sizes(words, nnz)?;
    let values = numbers(words, nnz)?;
    CscMatrix::new(rows, cols, col_ptr, row_idx, values, triangle).map_err(|err| err.to_string())
}

enum Step {
    Solve {
        admm: i64,
        rhs: Vec<f64>,
    },
    Rho {
        values: Option<Vec<f64>>,
        scalar: f64,
    },
    Matrices {
        p_count: usize,
        p_index: Option<Vec<usize>>,
        p_values: Vec<f64>,
        a_count: usize,
        a_index: Option<Vec<usize>>,
        a_values: Vec<f64>,
    },
    Warm {
        values: Vec<f64>,
    },
    Settings {
        sigma: f64,
        rho: f64,
    },
}

fn mode(
    words: &mut SplitWhitespace<'_>,
    nnz: usize,
) -> Result<(usize, Option<Vec<usize>>), String> {
    match take(words)? {
        "none" => Ok((0, None)),
        "all" => Ok((nnz, None)),
        "subset" => {
            let count = size(words)?;
            if count == 0 || count > nnz {
                return Err("A subset count is outside the stored pattern.".to_string());
            }
            Ok((count, Some(sizes(words, count)?)))
        }
        other => Err(format!("Unknown matrix update mode: {other}")),
    }
}

fn read_step(
    words: &mut SplitWhitespace<'_>,
    n: usize,
    m: usize,
    nnz_p: usize,
    nnz_a: usize,
    rho_flag: bool,
) -> Result<Step, String> {
    let wide = n
        .checked_add(m)
        .ok_or_else(|| "KKT size does not fit.".to_string())?;
    match take(words)? {
        "solve" => Ok(Step::Solve {
            admm: integer(words)?,
            rhs: numbers(words, wide)?,
        }),
        "update_rho" => Ok(Step::Rho {
            values: if rho_flag {
                Some(numbers(words, m)?)
            } else {
                None
            },
            scalar: number(take(words)?)?,
        }),
        "update_matrices" => {
            let (p_count, p_index) = mode(words, nnz_p)?;
            let (a_count, a_index) = mode(words, nnz_a)?;
            let p_values = if p_count > 0 {
                numbers(words, nnz_p)?
            } else {
                Vec::new()
            };
            let a_values = if a_count > 0 {
                numbers(words, nnz_a)?
            } else {
                Vec::new()
            };
            Ok(Step::Matrices {
                p_count,
                p_index,
                p_values,
                a_count,
                a_index,
                a_values,
            })
        }
        "warm_start" => Ok(Step::Warm {
            values: numbers(words, n)?,
        }),
        "update_settings" => Ok(Step::Settings {
            sigma: number(take(words)?)?,
            rho: number(take(words)?)?,
        }),
        other => Err(format!("Unknown step name: {other}")),
    }
}

struct Case {
    sigma: f64,
    rho: f64,
    polishing: bool,
    rho_vec: Option<Vec<f64>>,
    p: CscMatrix,
    a: CscMatrix,
    steps: Vec<Step>,
}

fn read_case(path: &PathBuf) -> Result<Case, String> {
    let text = fs::read_to_string(path).map_err(|err| err.to_string())?;
    let mut words = text.split_whitespace();
    let n = size(&mut words)?;
    let m = size(&mut words)?;
    let sigma = number(take(&mut words)?)?;
    let rho = number(take(&mut words)?)?;
    let polishing = size(&mut words)? == 1;
    let rho_flag = size(&mut words)? == 1;
    let nnz_p = size(&mut words)?;
    let nnz_a = size(&mut words)?;
    let p = matrix(&mut words, n, n, nnz_p, Triangle::Upper)?;
    let a = matrix(&mut words, m, n, nnz_a, Triangle::Full)?;
    let rho_vec = if rho_flag {
        Some(numbers(&mut words, m)?)
    } else {
        None
    };
    let nsteps = size(&mut words)?;
    let mut steps = Vec::new();
    for _ in 0..nsteps {
        steps.push(read_step(&mut words, n, m, nnz_p, nnz_a, rho_flag)?);
    }
    if words.next().is_some() {
        return Err(format!("Extra tokens in {}", path.display()));
    }
    Ok(Case {
        sigma,
        rho,
        polishing,
        rho_vec,
        p,
        a,
        steps,
    })
}

fn comma(out: &mut String, first: &mut bool) {
    if *first {
        *first = false;
    } else {
        out.push(',');
    }
}

fn push_name(out: &mut String, name: &str, first: &mut bool) {
    comma(out, first);
    out.push('"');
    out.push_str(name);
    out.push_str("\":");
}

fn push_i64(out: &mut String, name: &str, values: Option<&[i64]>, first: &mut bool) {
    push_name(out, name, first);
    let Some(values) = values else {
        out.push_str("null");
        return;
    };
    out.push('[');
    for (index, value) in values.iter().enumerate() {
        if index != 0 {
            out.push(',');
        }
        out.push_str(&value.to_string());
    }
    out.push(']');
}

fn push_usize(
    out: &mut String,
    name: &str,
    values: Option<&[usize]>,
    first: &mut bool,
) -> Result<(), String> {
    let Some(values) = values else {
        push_i64(out, name, None, first);
        return Ok(());
    };
    let mut signed = Vec::new();
    for value in values {
        signed.push(
            i64::try_from(*value).map_err(|_| "An index does not fit an integer.".to_string())?,
        );
    }
    push_i64(out, name, Some(&signed), first);
    Ok(())
}

fn push_nibble(out: &mut String, value: u8) {
    const HEX: [u8; 16] = *b"0123456789abcdef";
    if let Some(digit) = HEX.get(usize::from(value)) {
        out.push(char::from(*digit));
    }
}

fn push_u64_hex(out: &mut String, bits: u64) {
    for byte in bits.to_be_bytes() {
        push_nibble(out, byte >> 4);
        push_nibble(out, byte & 0x0f);
    }
}

fn push_f64(out: &mut String, name: &str, values: Option<&[f64]>, first: &mut bool) {
    push_name(out, name, first);
    let Some(values) = values else {
        out.push_str("null");
        return;
    };
    out.push('[');
    for (index, value) in values.iter().enumerate() {
        if index != 0 {
            out.push(',');
        }
        out.push('"');
        push_u64_hex(out, value.to_bits());
        out.push('"');
    }
    out.push(']');
}

fn push_hex(out: &mut String, name: &str, value: f64, first: &mut bool) {
    push_name(out, name, first);
    out.push('"');
    push_u64_hex(out, value.to_bits());
    out.push('"');
}

fn push_bytes(out: &mut String, name: &str, values: &[u8], first: &mut bool) {
    push_name(out, name, first);
    out.push('[');
    for (index, value) in values.iter().enumerate() {
        if index != 0 {
            out.push(',');
        }
        out.push_str(&u32::from(*value).to_string());
    }
    out.push(']');
}

#[derive(Clone, Copy)]
struct Stored<'a> {
    rows: usize,
    cols: usize,
    col_ptr: &'a [usize],
    row_idx: &'a [usize],
    values: &'a [f64],
}

fn push_csc(
    out: &mut String,
    name: &str,
    matrix: Stored<'_>,
    first: &mut bool,
) -> Result<(), String> {
    push_name(out, name, first);
    let stored = *matrix
        .col_ptr
        .get(matrix.cols)
        .ok_or_else(|| "A column pointer is missing.".to_string())?;
    if matrix.row_idx.len() != stored || matrix.values.len() != stored {
        return Err(format!("Stored count {stored} does not match the arrays."));
    }
    out.push_str("{\"m\":");
    out.push_str(&matrix.rows.to_string());
    out.push_str(",\"n\":");
    out.push_str(&matrix.cols.to_string());
    let mut inner = false;
    push_usize(out, "p", Some(matrix.col_ptr), &mut inner)?;
    push_usize(out, "i", Some(matrix.row_idx), &mut inner)?;
    push_f64(out, "x", Some(matrix.values), &mut inner);
    out.push('}');
    Ok(())
}

fn null_dump(call: &str, code: i64) -> String {
    format!("{{\"call\":\"{call}\",\"return_code\":{code},\"solver\":null}}")
}

fn dump(
    call: &str,
    code: i64,
    solver: &LinSys,
    scratch: bool,
    solution: Option<&[f64]>,
) -> Result<String, String> {
    let state = solver.state();
    let mut out = format!(
        "{{\"call\":\"{call}\",\"return_code\":{code},\"n\":{},\"m\":{}",
        state.n, state.m
    );
    let mut first = false;
    push_hex(&mut out, "sigma", state.sigma, &mut first);
    push_hex(&mut out, "rho_inv", state.rho_inv, &mut first);
    if let Some(kkt) = state.kkt {
        push_csc(
            &mut out,
            "KKT",
            Stored {
                rows: kkt.rows,
                cols: kkt.cols,
                col_ptr: kkt.col_ptr,
                row_idx: kkt.row_idx,
                values: kkt.values,
            },
            &mut first,
        )?;
    } else {
        push_name(&mut out, "KKT", &mut first);
        out.push_str("null");
    }
    push_usize(&mut out, "PtoKKT", state.p_to_kkt, &mut first)?;
    push_usize(&mut out, "AtoKKT", state.a_to_kkt, &mut first)?;
    push_usize(&mut out, "rhotoKKT", state.rho_to_kkt, &mut first)?;
    push_csc(
        &mut out,
        "L",
        Stored {
            rows: state.l_rows,
            cols: state.l_cols,
            col_ptr: state.l_col_ptr,
            row_idx: state.l_row_idx,
            values: state.l_values,
        },
        &mut first,
    )?;
    push_f64(&mut out, "D", Some(state.d), &mut first);
    push_f64(&mut out, "Dinv", Some(state.dinv), &mut first);
    push_usize(&mut out, "P", Some(state.perm), &mut first)?;
    push_i64(&mut out, "etree", Some(state.etree), &mut first);
    push_i64(&mut out, "Lnz", Some(state.lnz), &mut first);
    push_f64(&mut out, "rho_inv_vec", state.rho_inv_vec, &mut first);
    if let Some(solution) = solution {
        push_f64(&mut out, "solution", Some(solution), &mut first);
    }
    if scratch {
        comma(&mut out, &mut first);
        out.push_str("\"scratch\":{");
        let mut inner = true;
        push_f64(&mut out, "bp", Some(state.bp), &mut inner);
        push_f64(&mut out, "sol", Some(state.sol), &mut inner);
        push_i64(&mut out, "iwork", Some(state.iwork), &mut inner);
        push_bytes(&mut out, "bwork", state.bwork, &mut inner);
        push_f64(&mut out, "fwork", Some(state.fwork), &mut inner);
        out.push('}');
    }
    out.push('}');
    Ok(out)
}

fn init_code(err: &LinError) -> Result<i64, String> {
    match err {
        LinError::ZeroPivot { .. } | LinError::Nonconvex { .. } | LinError::Tree { .. } => Ok(4),
        other => Err(other.to_string()),
    }
}

fn call_of(step: &Step) -> &'static str {
    match step {
        Step::Solve { .. } => "solve_linsys_qdldl",
        Step::Rho { .. } => "update_linsys_solver_rho_vec_qdldl",
        Step::Matrices { .. } => "update_linsys_solver_matrices_qdldl",
        Step::Warm { .. } => "warm_start_linsys_solver_qdldl",
        Step::Settings { .. } => "update_settings_linsys_solver_qdldl",
    }
}

fn apply(solver: &mut LinSys, step: &Step) -> Result<(i64, Option<Vec<f64>>), String> {
    match step {
        Step::Solve { admm, rhs } => {
            let mut rhs = rhs.clone();
            let code = solver
                .solve(&mut rhs, *admm)
                .map_err(|err| err.to_string())?;
            Ok((code, Some(rhs)))
        }
        Step::Rho { values, scalar } => {
            let code = solver
                .update_rho_vec(values.as_deref(), *scalar)
                .map_err(|err| err.to_string())?;
            Ok((code, None))
        }
        Step::Matrices {
            p_count,
            p_index,
            p_values,
            a_count,
            a_index,
            a_values,
        } => {
            let code = solver
                .update_matrices(
                    MatrixUpdate::new(p_values, p_index.as_deref(), *p_count),
                    MatrixUpdate::new(a_values, a_index.as_deref(), *a_count),
                )
                .map_err(|err| err.to_string())?;
            Ok((code, None))
        }
        Step::Warm { values } => {
            solver.warm_start(values);
            Ok((0, None))
        }
        Step::Settings { sigma, rho } => {
            solver.update_settings(*sigma, *rho);
            Ok((0, None))
        }
    }
}

fn run_case(case: &Case) -> Result<Vec<String>, String> {
    match LinSys::new(
        &case.p,
        &case.a,
        case.rho_vec.as_deref(),
        case.sigma,
        case.rho,
        case.polishing,
    ) {
        Ok(mut solver) => {
            let mut dumps = vec![dump("init_linsys_solver_qdldl", 0, &solver, true, None)?];
            for step in &case.steps {
                let (code, solution) = apply(&mut solver, step)?;
                dumps.push(dump(
                    call_of(step),
                    code,
                    &solver,
                    false,
                    solution.as_deref(),
                )?);
            }
            Ok(dumps)
        }
        Err(err) => {
            if !case.steps.is_empty() {
                return Err(err.to_string());
            }
            Ok(vec![null_dump(
                "init_linsys_solver_qdldl",
                init_code(&err)?,
            )])
        }
    }
}

fn nan_pair(left: &str, right: &str) -> bool {
    let Ok(left) = u64::from_str_radix(left, 16) else {
        return false;
    };
    let Ok(right) = u64::from_str_radix(right, 16) else {
        return false;
    };
    f64::from_bits(left).is_nan() && f64::from_bits(right).is_nan()
}

fn is_hex(text: &str) -> bool {
    text.len() == 16 && text.bytes().all(|byte| byte.is_ascii_hexdigit())
}

fn compare(path: &str, got: &Value, expected: &Value) -> Result<usize, String> {
    match (got, expected) {
        (Value::Null, Value::Null) => Ok(0),
        (Value::String(left), Value::String(right)) if left == right || nan_pair(left, right) => {
            Ok(usize::from(is_hex(left)))
        }
        (Value::Number(left), Value::Number(right))
            if left.as_i64().is_some() && left.as_i64() == right.as_i64() =>
        {
            Ok(0)
        }
        (Value::Array(left), Value::Array(right)) => {
            if left.len() != right.len() {
                return Err(format!("{path} length {} != {}", left.len(), right.len()));
            }
            let mut count: usize = 0;
            for (index, (item, other)) in left.iter().zip(right).enumerate() {
                count = count
                    .checked_add(compare(&format!("{path}[{index}]"), item, other)?)
                    .ok_or_else(|| "Value count does not fit.".to_string())?;
            }
            Ok(count)
        }
        (Value::Object(left), Value::Object(right)) => {
            if left.len() != right.len() {
                return Err(format!("{path} fields {} != {}", left.len(), right.len()));
            }
            let mut count: usize = 0;
            for (key, other) in right {
                let Some(item) = left.get(key) else {
                    return Err(format!("{path}.{key} is missing"));
                };
                count = count
                    .checked_add(compare(&format!("{path}.{key}"), item, other)?)
                    .ok_or_else(|| "Value count does not fit.".to_string())?;
            }
            Ok(count)
        }
        _ => {
            let got = got.to_string();
            let expected = expected.to_string();
            let got = got.get(..got.len().min(48)).unwrap_or(&got);
            let expected = expected.get(..expected.len().min(48)).unwrap_or(&expected);
            Err(format!("{path}: {got} != {expected}"))
        }
    }
}

fn routines(call: &str) -> &'static [&'static str] {
    match call {
        "init_linsys_solver_qdldl" => &["new", "ldl_factor", "permute_kkt"],
        "solve_linsys_qdldl" => &["solve", "ldl_solve"],
        "update_linsys_solver_matrices_qdldl" => &["update_matrices"],
        "update_linsys_solver_rho_vec_qdldl" => &["update_rho_vec"],
        "update_settings_linsys_solver_qdldl" => &["update_settings"],
        "warm_start_linsys_solver_qdldl" => &["warm_start"],
        _ => &[],
    }
}

struct Stat {
    cases: usize,
    values: usize,
}

struct Parity {
    stats: BTreeMap<&'static str, Stat>,
}

fn add_values(
    stats: &mut BTreeMap<&'static str, Stat>,
    name: &'static str,
    count: usize,
) -> Result<(), String> {
    let stat = stats.entry(name).or_insert(Stat {
        cases: 0,
        values: 0,
    });
    stat.values = stat
        .values
        .checked_add(count)
        .ok_or_else(|| "Value count does not fit.".to_string())?;
    Ok(())
}

fn check_file(path: &PathBuf, stats: &mut BTreeMap<&'static str, Stat>) -> Result<(), String> {
    let case = read_case(path)?;
    let dumps = run_case(&case)?;
    let mut hit = Vec::new();
    for level in ["O0", "O2"] {
        let name = path
            .file_name()
            .ok_or_else(|| "Missing case name.".to_string())?;
        let golden = fs::read_to_string(root().join(format!("golden/{level}")).join(name))
            .map_err(|err| err.to_string())?;
        let golden: Value = serde_json::from_str(&golden).map_err(|err| err.to_string())?;
        let steps = golden
            .get("steps")
            .and_then(Value::as_array)
            .ok_or_else(|| format!("Missing steps in {}", path.display()))?;
        if steps.len() != dumps.len() {
            return Err(format!(
                "{} {level} steps {} != {}",
                path.display(),
                steps.len(),
                dumps.len()
            ));
        }
        for (index, (dump_text, expected)) in dumps.iter().zip(steps).enumerate() {
            let got: Value = serde_json::from_str(dump_text).map_err(|err| err.to_string())?;
            let count = compare(
                &format!("{} {level} step {index}", path.display()),
                &got,
                expected,
            )?;
            let call = expected
                .get("call")
                .and_then(Value::as_str)
                .ok_or_else(|| "A golden step has no call.".to_string())?;
            for name in routines(call) {
                add_values(stats, name, count)?;
                if level == "O0" && !hit.contains(name) {
                    hit.push(*name);
                }
            }
        }
    }
    for name in hit {
        let stat = stats.entry(name).or_insert(Stat {
            cases: 0,
            values: 0,
        });
        let next = stat
            .cases
            .checked_add(1)
            .ok_or_else(|| "Case count does not fit.".to_string())?;
        stat.cases = next;
    }
    Ok(())
}

fn run_parity() -> Result<Parity, String> {
    let mut paths: Vec<_> = fs::read_dir(root().join("cases"))
        .map_err(|err| err.to_string())?
        .map(|entry| {
            entry
                .map(|entry| entry.path())
                .map_err(|err| err.to_string())
        })
        .collect::<Result<_, _>>()?;
    paths.sort();
    if paths.len() != 486 {
        return Err(format!("Expected 486 cases, found {}", paths.len()));
    }
    let mut stats = BTreeMap::new();
    for path in &paths {
        check_file(path, &mut stats)?;
    }
    Ok(Parity { stats })
}

fn parity() -> Result<&'static Parity, String> {
    static CELL: OnceLock<Result<Parity, String>> = OnceLock::new();
    match CELL.get_or_init(run_parity) {
        Ok(value) => Ok(value),
        Err(err) => Err(err.clone()),
    }
}

fn show(name: &str, cases: usize) -> Result<(), String> {
    let stat = parity()?
        .stats
        .get(name)
        .ok_or_else(|| format!("Missing routine {name}"))?;
    assert_eq!(stat.cases, cases, "{name}");
    println!(
        "{name}: {} cases, {} values, 2 builds, 0 mismatched",
        stat.cases, stat.values
    );
    Ok(())
}

#[test]
fn new_matches_both_builds() -> Result<(), String> {
    show("new", 486)
}

#[test]
fn solve_matches_both_builds() -> Result<(), String> {
    show("solve", 484)
}

#[test]
fn update_matrices_matches_both_builds() -> Result<(), String> {
    show("update_matrices", 193)
}

#[test]
fn update_rho_vec_matches_both_builds() -> Result<(), String> {
    show("update_rho_vec", 145)
}

#[test]
fn update_settings_matches_both_builds() -> Result<(), String> {
    show("update_settings", 480)
}

#[test]
fn warm_start_matches_both_builds() -> Result<(), String> {
    show("warm_start", 480)
}

#[test]
fn ldl_factor_matches_both_builds() -> Result<(), String> {
    show("ldl_factor", 486)
}

#[test]
fn permute_kkt_matches_both_builds() -> Result<(), String> {
    show("permute_kkt", 486)
}

#[test]
fn ldl_solve_matches_both_builds() -> Result<(), String> {
    show("ldl_solve", 484)
}

fn bit(text: &str) -> Result<f64, String> {
    let bits = u64::from_str_radix(text, 16).map_err(|_| format!("Bad hex {text}"))?;
    Ok(f64::from_bits(bits))
}

fn json_usize(value: &Value) -> Result<usize, String> {
    usize::try_from(
        value
            .as_u64()
            .ok_or_else(|| "Bad JSON integer".to_string())?,
    )
    .map_err(|_| "A JSON integer does not fit.".to_string())
}

fn json_matrix(value: &Value, triangle: Triangle) -> Result<CscMatrix, String> {
    let rows = json_usize(value.get("m").ok_or_else(|| "Missing m".to_string())?)?;
    let cols = json_usize(value.get("n").ok_or_else(|| "Missing n".to_string())?)?;
    let pointers = value
        .get("p")
        .and_then(Value::as_array)
        .ok_or_else(|| "Missing p".to_string())?;
    let stored_rows = value
        .get("i")
        .and_then(Value::as_array)
        .ok_or_else(|| "Missing i".to_string())?;
    let values = value
        .get("x")
        .and_then(Value::as_array)
        .ok_or_else(|| "Missing x".to_string())?;
    let mut col_ptr = Vec::new();
    for item in pointers {
        col_ptr.push(json_usize(item)?);
    }
    let mut row_idx = Vec::new();
    for item in stored_rows {
        row_idx.push(json_usize(item)?);
    }
    let mut numbers = Vec::new();
    for item in values {
        numbers.push(bit(item
            .as_str()
            .ok_or_else(|| "Missing hex".to_string())?)?);
    }
    CscMatrix::new(rows, cols, col_ptr, row_idx, numbers, triangle).map_err(|err| err.to_string())
}

fn rotr(value: u32, bits: u32) -> u32 {
    value.rotate_right(bits)
}

fn sha_word(bytes: &[u8], start: usize) -> Result<u32, String> {
    let mut raw = [0_u8; 4];
    for (offset, slot) in raw.iter_mut().enumerate() {
        let pos = start
            .checked_add(offset)
            .ok_or_else(|| "SHA-256 index does not fit.".to_string())?;
        *slot = *bytes
            .get(pos)
            .ok_or_else(|| "SHA-256 block is short.".to_string())?;
    }
    Ok(u32::from_be_bytes(raw))
}

fn sha_at(words: &[u32], index: usize) -> Result<u32, String> {
    words
        .get(index)
        .copied()
        .ok_or_else(|| "SHA-256 word is missing.".to_string())
}

fn sha_set(words: &mut [u32], index: usize, value: u32) -> Result<(), String> {
    *words
        .get_mut(index)
        .ok_or_else(|| "SHA-256 word is missing.".to_string())? = value;
    Ok(())
}

fn sha_k(index: usize) -> Result<u32, String> {
    const K: [u32; 64] = [
        0x428a_2f98,
        0x7137_4491,
        0xb5c0_fbcf,
        0xe9b5_dba5,
        0x3956_c25b,
        0x59f1_11f1,
        0x923f_82a4,
        0xab1c_5ed5,
        0xd807_aa98,
        0x1283_5b01,
        0x2431_85be,
        0x550c_7dc3,
        0x72be_5d74,
        0x80de_b1fe,
        0x9bdc_06a7,
        0xc19b_f174,
        0xe49b_69c1,
        0xefbe_4786,
        0x0fc1_9dc6,
        0x240c_a1cc,
        0x2de9_2c6f,
        0x4a74_84aa,
        0x5cb0_a9dc,
        0x76f9_88da,
        0x983e_5152,
        0xa831_c66d,
        0xb003_27c8,
        0xbf59_7fc7,
        0xc6e0_0bf3,
        0xd5a7_9147,
        0x06ca_6351,
        0x1429_2967,
        0x27b7_0a85,
        0x2e1b_2138,
        0x4d2c_6dfc,
        0x5338_0d13,
        0x650a_7354,
        0x766a_0abb,
        0x81c2_c92e,
        0x9272_2c85,
        0xa2bf_e8a1,
        0xa81a_664b,
        0xc24b_8b70,
        0xc76c_51a3,
        0xd192_e819,
        0xd699_0624,
        0xf40e_3585,
        0x106a_a070,
        0x19a4_c116,
        0x1e37_6c08,
        0x2748_774c,
        0x34b0_bcb5,
        0x391c_0cb3,
        0x4ed8_aa4a,
        0x5b9c_ca4f,
        0x682e_6ff3,
        0x748f_82ee,
        0x78a5_636f,
        0x84c8_7814,
        0x8cc7_0208,
        0x90be_fffa,
        0xa450_6ceb,
        0xbef9_a3f7,
        0xc671_78f2,
    ];
    K.get(index)
        .copied()
        .ok_or_else(|| "SHA-256 constant".to_string())
}

fn sha_compress(hash: &mut [u32; 8], words: &[u32]) -> Result<(), String> {
    let mut acc = *hash;
    for index in 0..64 {
        let s1 =
            rotr(sha_at(&acc, 4)?, 6) ^ rotr(sha_at(&acc, 4)?, 11) ^ rotr(sha_at(&acc, 4)?, 25);
        let choose = (sha_at(&acc, 4)? & sha_at(&acc, 5)?) ^ (!sha_at(&acc, 4)? & sha_at(&acc, 6)?);
        let temp1 = sha_at(&acc, 7)?
            .wrapping_add(s1)
            .wrapping_add(choose)
            .wrapping_add(sha_k(index)?)
            .wrapping_add(sha_at(words, index)?);
        let s0 =
            rotr(sha_at(&acc, 0)?, 2) ^ rotr(sha_at(&acc, 0)?, 13) ^ rotr(sha_at(&acc, 0)?, 22);
        let majority = (sha_at(&acc, 0)? & sha_at(&acc, 1)?)
            ^ (sha_at(&acc, 0)? & sha_at(&acc, 2)?)
            ^ (sha_at(&acc, 1)? & sha_at(&acc, 2)?);
        let temp2 = s0.wrapping_add(majority);
        acc = [
            temp1.wrapping_add(temp2),
            sha_at(&acc, 0)?,
            sha_at(&acc, 1)?,
            sha_at(&acc, 2)?,
            sha_at(&acc, 3)?.wrapping_add(temp1),
            sha_at(&acc, 4)?,
            sha_at(&acc, 5)?,
            sha_at(&acc, 6)?,
        ];
    }
    let mut next = [0_u32; 8];
    for index in 0..8 {
        sha_set(
            &mut next,
            index,
            sha_at(hash, index)?.wrapping_add(sha_at(&acc, index)?),
        )?;
    }
    *hash = next;
    Ok(())
}

fn sha256(data: &[u8]) -> Result<[u8; 32], String> {
    let bit_len = u64::try_from(data.len())
        .map_err(|_| "SHA-256 input does not fit.".to_string())?
        .checked_mul(8)
        .ok_or_else(|| "SHA-256 length does not fit.".to_string())?;
    let mut message = data.to_vec();
    message.push(0x80);
    while message
        .len()
        .checked_rem(64)
        .ok_or_else(|| "SHA-256 length".to_string())?
        != 56
    {
        message.push(0);
    }
    message.extend(bit_len.to_be_bytes());
    let mut hash = [
        0x6a09_e667_u32,
        0xbb67_ae85,
        0x3c6e_f372,
        0xa54f_f53a,
        0x510e_527f,
        0x9b05_688c,
        0x1f83_d9ab,
        0x5be0_cd19,
    ];
    let mut offset = 0_usize;
    while offset < message.len() {
        let mut words = [0_u32; 64];
        for index in 0_usize..16 {
            let pos = offset
                .checked_add(
                    index
                        .checked_mul(4)
                        .ok_or_else(|| "SHA-256 index".to_string())?,
                )
                .ok_or_else(|| "SHA-256 index".to_string())?;
            sha_set(&mut words, index, sha_word(&message, pos)?)?;
        }
        for index in 16_usize..64 {
            let im2 = index
                .checked_sub(2)
                .ok_or_else(|| "SHA-256 index".to_string())?;
            let im7 = index
                .checked_sub(7)
                .ok_or_else(|| "SHA-256 index".to_string())?;
            let im15 = index
                .checked_sub(15)
                .ok_or_else(|| "SHA-256 index".to_string())?;
            let im16 = index
                .checked_sub(16)
                .ok_or_else(|| "SHA-256 index".to_string())?;
            let low = sha_at(&words, im15)?;
            let high = sha_at(&words, im2)?;
            let s0 = rotr(low, 7) ^ rotr(low, 18) ^ low.wrapping_shr(3);
            let s1 = rotr(high, 17) ^ rotr(high, 19) ^ high.wrapping_shr(10);
            let value = sha_at(&words, im16)?
                .wrapping_add(s0)
                .wrapping_add(sha_at(&words, im7)?)
                .wrapping_add(s1);
            sha_set(&mut words, index, value)?;
        }
        sha_compress(&mut hash, &words)?;
        offset = offset
            .checked_add(64)
            .ok_or_else(|| "SHA-256 offset does not fit.".to_string())?;
    }
    let mut out = [0_u8; 32];
    for (index, value) in hash.iter().enumerate() {
        let start = index
            .checked_mul(4)
            .ok_or_else(|| "SHA-256 index does not fit.".to_string())?;
        for (byte_index, byte) in value.to_be_bytes().into_iter().enumerate() {
            let pos = start
                .checked_add(byte_index)
                .ok_or_else(|| "SHA-256 index does not fit.".to_string())?;
            *out.get_mut(pos)
                .ok_or_else(|| "SHA-256 output is short.".to_string())? = byte;
        }
    }
    Ok(out)
}

fn sha_hex(data: &[u8]) -> Result<String, String> {
    let bytes = sha256(data)?;
    let mut text = String::new();
    for byte in bytes {
        push_nibble(&mut text, byte >> 4);
        push_nibble(&mut text, byte & 0x0f);
    }
    Ok(text)
}

fn trace_matrix(value: &Value, triangle: Triangle) -> Result<CscMatrix, String> {
    json_matrix(value, triangle)
}

fn replay_init(side: &Value) -> Result<(Result<LinSys, LinError>, usize, usize), String> {
    let polishing = json_usize(
        side.get("polishing")
            .ok_or_else(|| "Missing polishing".to_string())?,
    )? == 1;
    let sigma = bit(side
        .get("sigma")
        .and_then(Value::as_str)
        .ok_or_else(|| "Missing sigma".to_string())?)?;
    let rho = bit(side
        .get("rho")
        .and_then(Value::as_str)
        .ok_or_else(|| "Missing rho".to_string())?)?;
    let p = trace_matrix(
        side.get("P").ok_or_else(|| "Missing P".to_string())?,
        Triangle::Upper,
    )?;
    let a = trace_matrix(
        side.get("A").ok_or_else(|| "Missing A".to_string())?,
        Triangle::Full,
    )?;
    let rho_vec = match side
        .get("rho_vec")
        .ok_or_else(|| "Missing rho_vec".to_string())?
    {
        Value::Null => None,
        Value::Array(items) => {
            let mut values = Vec::new();
            for item in items {
                values.push(bit(item
                    .as_str()
                    .ok_or_else(|| "Missing rho hex".to_string())?)?);
            }
            Some(values)
        }
        _ => return Err("rho_vec is not an array".to_string()),
    };
    // A length-zero rho vector has a null value pointer, so the side file stores null.
    // Pass an empty slice. Polishing passes a null pointer.
    let rho_vec = if rho_vec.is_none() && !polishing && a.rows() == 0 {
        Some(Vec::new())
    } else {
        rho_vec
    };
    let nnz_p = p.values().len();
    let nnz_a = a.values().len();
    let built = LinSys::new(&p, &a, rho_vec.as_deref(), sigma, rho, polishing);
    Ok((built, nnz_p, nnz_a))
}

fn json_f64s(value: &Value) -> Result<Vec<f64>, String> {
    let items = value
        .as_array()
        .ok_or_else(|| "Expected a hex array".to_string())?;
    let mut values = Vec::new();
    for item in items {
        values.push(bit(item
            .as_str()
            .ok_or_else(|| "Missing hex".to_string())?)?);
    }
    Ok(values)
}

fn json_usizes(value: Option<&Value>) -> Result<Option<Vec<usize>>, String> {
    match value {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Array(items)) => {
            let mut values = Vec::new();
            for item in items {
                values.push(json_usize(item)?);
            }
            Ok(Some(values))
        }
        _ => Err("Expected an index array".to_string()),
    }
}

fn replay_call(
    solver: &mut LinSys,
    call: &str,
    side: &Value,
    admm: i64,
) -> Result<(i64, Option<Vec<f64>>), String> {
    match call {
        "solve_linsys_qdldl" => {
            let mut rhs = json_f64s(side.get("rhs").ok_or_else(|| "Missing rhs".to_string())?)?;
            let code = solver
                .solve(&mut rhs, admm)
                .map_err(|err| err.to_string())?;
            Ok((code, Some(rhs)))
        }
        "update_settings_linsys_solver_qdldl" => {
            let sigma = bit(side
                .get("sigma")
                .and_then(Value::as_str)
                .ok_or("Missing sigma")?)?;
            let rho = bit(side
                .get("rho")
                .and_then(Value::as_str)
                .ok_or("Missing rho")?)?;
            solver.update_settings(sigma, rho);
            Ok((0, None))
        }
        "warm_start_linsys_solver_qdldl" => {
            let values = json_f64s(
                side.get("x")
                    .ok_or_else(|| "Missing warm start".to_string())?,
            )?;
            solver.warm_start(&values);
            Ok((0, None))
        }
        "update_linsys_solver_rho_vec_qdldl" => {
            let scalar = bit(side
                .get("rho_sc")
                .and_then(Value::as_str)
                .ok_or("Missing rho_sc")?)?;
            let mut values = match side.get("rho_vec").ok_or("Missing rho_vec")? {
                Value::Null => None,
                other => Some(json_f64s(other)?),
            };
            // The same null value pointer is an empty vector when the reciprocal exists.
            if values.is_none() && solver.state().m == 0 && solver.state().rho_inv_vec.is_some() {
                values = Some(Vec::new());
            }
            let code = solver
                .update_rho_vec(values.as_deref(), scalar)
                .map_err(|err| err.to_string())?;
            Ok((code, None))
        }
        "update_linsys_solver_matrices_qdldl" => {
            let p_count = json_usize(side.get("P_n").ok_or("Missing P_n")?)?;
            let a_count = json_usize(side.get("A_n").ok_or("Missing A_n")?)?;
            let p_index = json_usizes(side.get("P_idx"))?;
            let a_index = json_usizes(side.get("A_idx"))?;
            let p_values = match side.get("P_x").ok_or("Missing P_x")? {
                Value::Null => Vec::new(),
                other => json_f64s(other)?,
            };
            let a_values = match side.get("A_x").ok_or("Missing A_x")? {
                Value::Null => Vec::new(),
                other => json_f64s(other)?,
            };
            let code = solver
                .update_matrices(
                    MatrixUpdate::new(&p_values, p_index.as_deref(), p_count),
                    MatrixUpdate::new(&a_values, a_index.as_deref(), a_count),
                )
                .map_err(|err| err.to_string())?;
            Ok((code, None))
        }
        other => Err(format!("Unknown trace call {other}")),
    }
}

fn hash_state(
    call: &str,
    code: i64,
    solver: Option<&LinSys>,
    scratch: bool,
    solution: Option<&[f64]>,
) -> Result<String, String> {
    let text = if let Some(solver) = solver {
        dump(call, code, solver, scratch, solution)?
    } else {
        null_dump(call, code)
    };
    sha_hex(text.as_bytes())
}

fn expect_trace_counts(counts: &BTreeMap<String, usize>) {
    let count = |name: &str| counts.get(name).copied().unwrap_or(0);
    assert_eq!(count("init_linsys_solver_qdldl"), 398);
    assert_eq!(count("solve_linsys_qdldl"), 23513);
    assert_eq!(count("update_linsys_solver_matrices_qdldl"), 13);
    assert_eq!(count("update_linsys_solver_rho_vec_qdldl"), 62);
    assert_eq!(count("update_settings_linsys_solver_qdldl"), 5);
    assert_eq!(count("warm_start_linsys_solver_qdldl"), 594);
}

fn replay_trace_call(
    solver: &mut Option<LinSys>,
    case_name: &mut String,
    counts: &mut BTreeMap<String, usize>,
    call: &Value,
    index: usize,
) -> Result<(), String> {
    let name = call
        .get("case")
        .and_then(Value::as_str)
        .ok_or("Missing case")?;
    if name != case_name {
        *solver = None;
        *case_name = name.to_string();
    }
    let verb = call
        .get("call")
        .and_then(Value::as_str)
        .ok_or("Missing call")?;
    let expected_code = call
        .get("return_code")
        .and_then(Value::as_i64)
        .ok_or("Missing code")?;
    let expected_hash = call
        .get("sha256")
        .and_then(Value::as_str)
        .ok_or("Missing hash")?;
    let input = call
        .get("input")
        .and_then(Value::as_str)
        .ok_or("Missing input")?;
    let side_text =
        fs::read_to_string(root().join("sides").join(input)).map_err(|err| err.to_string())?;
    let side: Value = serde_json::from_str(&side_text).map_err(|err| err.to_string())?;
    let admm = call.get("admm_iter").and_then(Value::as_i64).unwrap_or(0);
    let (code, scratch, solution, active) = if verb == "init_linsys_solver_qdldl" {
        let (built, _nnz_p, _nnz_a) = replay_init(&side)?;
        match built {
            Ok(next) => {
                *solver = Some(next);
                (0_i64, true, None, true)
            }
            Err(err) => {
                *solver = None;
                (init_code(&err)?, false, None, false)
            }
        }
    } else {
        let active = solver
            .as_mut()
            .ok_or_else(|| format!("{name} {index} has no solver"))?;
        let (code, solution) = replay_call(active, verb, &side, admm)?;
        (code, false, solution, true)
    };
    if code != expected_code {
        return Err(format!(
            "{name} {index} {verb} code {code} != {expected_code}"
        ));
    }
    let got = if active {
        hash_state(verb, code, solver.as_ref(), scratch, solution.as_deref())?
    } else {
        hash_state(verb, code, None, false, None)?
    };
    if got != expected_hash {
        return Err(format!(
            "{name} {index} {verb} hash {got} != {expected_hash}"
        ));
    }
    let seen = counts.get(verb).copied().unwrap_or(0);
    counts.insert(verb.to_string(), seen.checked_add(1).ok_or("count")?);
    Ok(())
}

#[test]
fn trace_hashes_match_the_corpus() -> Result<(), String> {
    let digest = sha_hex(b"abc")?;
    assert_eq!(
        digest,
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    let text = fs::read_to_string(root().join("trace.json")).map_err(|err| err.to_string())?;
    let report: Value = serde_json::from_str(&text).map_err(|err| err.to_string())?;
    let calls = report
        .get("calls")
        .and_then(Value::as_array)
        .ok_or_else(|| "Missing trace calls".to_string())?;
    let mut counts = BTreeMap::<String, usize>::new();
    let mut solver: Option<LinSys> = None;
    let mut case_name = String::new();
    for (index, call) in calls.iter().enumerate() {
        replay_trace_call(&mut solver, &mut case_name, &mut counts, call, index)?;
    }
    expect_trace_counts(&counts);
    println!(
        "trace: 24585 calls, 398 inits, 23513 solves, 13 matrix updates, 62 rho updates, 0 mismatched"
    );
    Ok(())
}

fn upper_product(
    col_ptr: &[usize],
    row_idx: &[usize],
    values: &[f64],
    x: &[f64],
) -> Result<Vec<f64>, String> {
    let mut y = vec![0.0; x.len()];
    for col in 0..x.len() {
        let start = *col_ptr.get(col).ok_or("column")?;
        let end = *col_ptr
            .get(col.checked_add(1).ok_or("column")?)
            .ok_or("column")?;
        for index in start..end {
            let row = *row_idx.get(index).ok_or("row")?;
            let value = *values.get(index).ok_or("value")?;
            let xcol = *x.get(col).ok_or("x")?;
            let slot = y.get_mut(row).ok_or("y")?;
            *slot += value * xcol;
            if row != col {
                let xrow = *x.get(row).ok_or("x")?;
                let slot = y.get_mut(col).ok_or("y")?;
                *slot += value * xrow;
            }
        }
    }
    Ok(y)
}

#[test]
fn hand_case_matches_the_c_order() -> Result<(), String> {
    let objective = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)
        .map_err(|err| err.to_string())?;
    let constraint = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)
        .map_err(|err| err.to_string())?;
    let rho = [4.0];
    let mut solver = LinSys::new(&objective, &constraint, Some(&rho), 1.0, 4.0, false)
        .map_err(|err| err.to_string())?;
    let state = solver.state();
    let third: f64 = 1.0 / 3.0;
    let lx: f64 = 1.0 * third;
    let d1: f64 = -0.25 - (1.0 * lx);
    assert_eq!(lx.to_bits(), 0x3fd5_5555_5555_5555);
    assert_eq!(d1.to_bits(), 0xbfe2_aaaa_aaaa_aaaa);
    assert_eq!(state.d.first().ok_or("D")?.to_bits(), 3.0_f64.to_bits());
    assert_eq!(state.d.get(1).ok_or("D")?.to_bits(), d1.to_bits());
    assert_eq!(state.l_values.first().ok_or("L")?.to_bits(), lx.to_bits());
    assert_eq!(state.perm.first().copied(), Some(0));
    assert_eq!(state.perm.get(1).copied(), Some(1));
    let kkt = state.kkt.ok_or("KKT")?;
    assert_eq!(kkt.values.first().ok_or("K")?.to_bits(), 3.0_f64.to_bits());
    assert_eq!(kkt.values.get(1).ok_or("K")?.to_bits(), 1.0_f64.to_bits());
    assert_eq!(
        kkt.values.get(2).ok_or("K")?.to_bits(),
        (-0.25_f64).to_bits()
    );
    let col_ptr = kkt.col_ptr.to_vec();
    let row_idx = kkt.row_idx.to_vec();
    let kkt_values = kkt.values.to_vec();
    let original = [3.0, 1.0];
    let mut rhs = original;
    assert_eq!(solver.solve(&mut rhs, 0).map_err(|err| err.to_string())?, 0);
    assert_eq!(rhs.first().ok_or("sol")?.to_bits(), 1.0_f64.to_bits());
    assert_eq!(rhs.get(1).ok_or("sol")?.to_bits(), 1.0_f64.to_bits());
    let x = solver.state().sol.to_vec();
    assert_eq!(x.first().ok_or("x")?.to_bits(), 1.0_f64.to_bits());
    // The triangular solve writes negative zero in the constraint entry.
    assert_eq!(x.get(1).ok_or("x")?.to_bits(), (-0.0_f64).to_bits());
    let y = upper_product(&col_ptr, &row_idx, &kkt_values, &x)?;
    for (got, expected) in y.iter().zip(original) {
        assert_eq!(got.to_bits(), expected.to_bits());
    }
    let case = read_case(&root().join("cases/hand_1x1.txt"))?;
    let dumps = run_case(&case)?;
    let golden =
        fs::read_to_string(root().join("golden/O2/hand_1x1.txt")).map_err(|err| err.to_string())?;
    let raw = golden
        .trim_end()
        .strip_prefix("{\"steps\":[")
        .ok_or("golden prefix")?
        .strip_suffix("]}")
        .ok_or("golden suffix")?;
    let mut depth = 0_i32;
    let mut start = None;
    let mut objects = Vec::new();
    for (index, ch) in raw.char_indices() {
        if ch == '{' {
            if depth == 0 {
                start = Some(index);
            }
            depth = depth.checked_add(1).ok_or("brace")?;
        } else if ch == '}' {
            depth = depth.checked_sub(1).ok_or("brace")?;
            if depth == 0 {
                let from = start.ok_or("object")?;
                objects.push(raw.get(from..=index).ok_or("object")?.to_string());
            }
        }
    }
    assert_eq!(objects.len(), dumps.len());
    for (got, expected) in dumps.iter().zip(&objects) {
        if got != expected {
            let pos = got
                .bytes()
                .zip(expected.bytes())
                .position(|(left, right)| left != right)
                .unwrap_or(got.len().min(expected.len()));
            let sample = got
                .get(pos.saturating_sub(24)..pos.saturating_add(24))
                .unwrap_or("");
            return Err(format!("hand dump differs at {pos}: {sample}"));
        }
    }
    Ok(())
}

#[test]
fn zero_pivot_and_nonconvex_keep_the_c_codes() -> Result<(), String> {
    let zero = read_case(&root().join("cases/zero_pivot.txt"))?;
    let err = LinSys::new(
        &zero.p,
        &zero.a,
        zero.rho_vec.as_deref(),
        zero.sigma,
        zero.rho,
        zero.polishing,
    );
    match err {
        Err(LinError::ZeroPivot { code: -1, .. }) => {}
        other => return Err(format!("zero pivot returned {other:?}")),
    }
    let bad = read_case(&root().join("cases/nonconvex_diag.txt"))?;
    let err = LinSys::new(
        &bad.p,
        &bad.a,
        bad.rho_vec.as_deref(),
        bad.sigma,
        bad.rho,
        bad.polishing,
    );
    match err {
        Err(LinError::Nonconvex {
            code: -2,
            positive_pivots: 0,
        }) => {}
        other => return Err(format!("nonconvex returned {other:?}")),
    }
    Ok(())
}

#[test]
fn invalid_shapes_return_errors() -> Result<(), String> {
    let objective = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)
        .map_err(|err| err.to_string())?;
    let wide = CscMatrix::from_triplets(1, 2, &[(0, 0, 1.0)], Triangle::Full)
        .map_err(|err| err.to_string())?;
    assert!(matches!(
        LinSys::new(&objective, &wide, None, 1.0, 1.0, false),
        Err(LinError::Shape { .. })
    ));
    let constraint = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)
        .map_err(|err| err.to_string())?;
    assert!(matches!(
        LinSys::new(&objective, &constraint, Some(&[1.0, 2.0]), 1.0, 1.0, false),
        Err(LinError::Shape { .. })
    ));
    assert!(matches!(
        LinSys::new(&objective, &constraint, Some(&[1.0]), 1.0, 1.0, true),
        Err(LinError::Shape { .. })
    ));
    let mut solver = LinSys::new(&objective, &constraint, None, 1.0, 1.0, false)
        .map_err(|err| err.to_string())?;
    let mut rhs = [1.0];
    assert!(matches!(
        solver.solve(&mut rhs, 0),
        Err(LinError::Shape { .. })
    ));
    Ok(())
}

#[test]
fn a_rejected_matrix_update_changes_nothing() -> Result<(), String> {
    let objective = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper)
        .map_err(|err| err.to_string())?;
    let constraint = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)
        .map_err(|err| err.to_string())?;
    let mut solver = LinSys::new(&objective, &constraint, None, 1.0, 1.0, false)
        .map_err(|err| err.to_string())?;
    let values = |solver: &LinSys| solver.state().kkt.map(|kkt| kkt.values.to_vec());
    let before = values(&solver);
    assert!(before.is_some());
    // The P update is valid. The A update names an entry that does not exist.
    assert!(matches!(
        solver.update_matrices(
            MatrixUpdate::new(&[5.0], None, 1),
            MatrixUpdate::new(&[3.0], Some(&[1]), 1),
        ),
        Err(LinError::Index)
    ));
    assert_eq!(values(&solver), before);
    Ok(())
}
