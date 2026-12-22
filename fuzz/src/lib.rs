// SPDX-License-Identifier: Apache-2.0
// Hand-decoded bytes keep this crate free of a second parser crate.

use osqp::{CscMatrix, Triangle, Triplet};

pub struct Parts {
    pub rows: usize,
    pub cols: usize,
    pub col_ptr: Vec<usize>,
    pub row_idx: Vec<usize>,
    pub values: Vec<f64>,
    pub triangle: Triangle,
    pub entries: Vec<Triplet>,
}

struct Cursor<'a> {
    rest: &'a [u8],
}

impl<'a> Cursor<'a> {
    fn new(data: &'a [u8]) -> Self {
        Self { rest: data }
    }

    fn byte(&mut self) -> Option<u8> {
        let (&value, rest) = self.rest.split_first()?;
        self.rest = rest;
        Some(value)
    }

    // A dimension above 16 can ask for an allocation that aborts the process.
    fn dim(&mut self) -> Option<usize> {
        Some(usize::from(self.byte()?) % 17)
    }

    fn float(&mut self) -> Option<f64> {
        let mut bytes = [0; 8];
        for slot in &mut bytes {
            *slot = self.byte()?;
        }
        Some(f64::from_le_bytes(bytes))
    }
}

pub fn parts(data: &[u8]) -> Option<Parts> {
    let mut cur = Cursor::new(data);
    let rows = cur.dim()?;
    let cols = cur.dim()?;
    let triangle = if cur.byte()? & 1 == 0 {
        Triangle::Full
    } else {
        Triangle::Upper
    };
    let nnz = cur.dim()?;
    let width = cols.checked_add(1)?;
    let mut col_ptr = Vec::new();
    col_ptr.try_reserve_exact(width).ok()?;
    for _ in 0..width {
        col_ptr.push(usize::from(cur.byte()?));
    }
    let mut row_idx = Vec::new();
    let mut values = Vec::new();
    let mut entries = Vec::new();
    row_idx.try_reserve_exact(nnz).ok()?;
    values.try_reserve_exact(nnz).ok()?;
    entries.try_reserve_exact(nnz).ok()?;
    for _ in 0..nnz {
        let row = usize::from(cur.byte()?);
        let col = cur.dim()?;
        let value = cur.float()?;
        row_idx.push(row);
        values.push(value);
        entries.push((row, col, value));
    }
    Some(Parts {
        rows,
        cols,
        col_ptr,
        row_idx,
        values,
        triangle,
        entries,
    })
}

pub fn rebuild(matrix: &CscMatrix) {
    let entries = matrix.to_triplets();
    let _ = CscMatrix::from_triplets(matrix.rows(), matrix.cols(), &entries, matrix.triangle());
    let _ = CscMatrix::new(
        matrix.rows(),
        matrix.cols(),
        matrix.col_ptr().to_vec(),
        matrix.row_idx().to_vec(),
        matrix.values().to_vec(),
        matrix.triangle(),
    );
}

pub fn call_both(parts: &Parts) {
    let _ = CscMatrix::new(
        parts.rows,
        parts.cols,
        parts.col_ptr.clone(),
        parts.row_idx.clone(),
        parts.values.clone(),
        parts.triangle,
    );
    let _ = CscMatrix::from_triplets(parts.rows, parts.cols, &parts.entries, parts.triangle);
}

pub struct Prepared {
    pub problem: osqp::Problem,
    pub settings: osqp::Settings,
    pub calls: Vec<u8>,
}

fn tape_byte(data: &[u8], index: &mut usize) -> u8 {
    let value = data.get(*index).copied().unwrap_or(0);
    *index = index.saturating_add(1);
    value
}

fn sample(data: &[u8], index: &mut usize) -> f64 {
    f64::from(i16::from(tape_byte(data, index)) - 128) / 32.0
}

fn clamp_case(case: &osqp::Case) -> Option<osqp::Settings> {
    let mut values = case.settings.clone();
    // One fuzz input keeps the iteration cap at 50.
    if values.max_iter > 50 {
        values.max_iter = 50;
    }
    osqp::Settings::new(values).ok()
}

fn settings_from(data: &[u8], index: &mut usize) -> Option<osqp::Settings> {
    let mut values = osqp::SettingsValues::default();
    values.max_iter = i64::from(tape_byte(data, index) % 50) + 1;
    values.scaling = i64::from(tape_byte(data, index) % 11);
    values.rho_is_vec = i64::from(tape_byte(data, index) & 1);
    values.allocate_solution = i64::from(tape_byte(data, index) & 1);
    values.polishing = i64::from(tape_byte(data, index) & 1);
    values.adaptive_rho = match tape_byte(data, index) % 3 {
        0 => 0,
        1 => 1,
        _ => 3,
    };
    values.verbose = 0;
    values.warm_starting = i64::from(tape_byte(data, index) & 1);
    values.scaled_termination = i64::from(tape_byte(data, index) & 1);
    values.check_termination = i64::from(tape_byte(data, index) % 26);
    values.rho = 1e-4 + f64::from(tape_byte(data, index));
    values.sigma = 1e-6 * (1.0 + f64::from(tape_byte(data, index)));
    values.alpha = 0.05 + f64::from(tape_byte(data, index)) / 255.0 * 1.9;
    values.eps_abs = 1e-8 + f64::from(tape_byte(data, index)) * 1e-4;
    values.eps_rel = 1e-8 + f64::from(tape_byte(data, index)) * 1e-4;
    osqp::Settings::new(values).ok()
}

fn add_abs(diagonal: &mut [f64], slot: usize, value: f64) {
    if let Some(entry) = diagonal.get_mut(slot) {
        *entry += value.abs();
    }
}

fn byte_problem(data: &[u8], index: &mut usize) -> Option<osqp::Problem> {
    // The matrix decoder uses the same 0 to 16 dimension range.
    let n = usize::from(tape_byte(data, index) % 17);
    let m = usize::from(tape_byte(data, index) % 17);
    if n == 0 {
        return None;
    }
    let mut diagonal = vec![1.0; n];
    let mut upper = Vec::new();
    for col in 1..n {
        for row in 0..col {
            let value = sample(data, index) / 16.0;
            upper.push((row, col, value));
            add_abs(&mut diagonal, row, value);
            add_abs(&mut diagonal, col, value);
        }
    }
    for (slot, value) in diagonal.into_iter().enumerate() {
        upper.push((slot, slot, value));
    }
    upper.sort_by_key(|&(row, col, _)| (col, row));
    let linear: Vec<_> = (0..n).map(|_| sample(data, index) / 8.0).collect();
    let center: Vec<_> = (0..n).map(|_| sample(data, index) / 16.0).collect();
    let mut constraints = Vec::new();
    let boxed = n.min(m);
    for slot in 0..boxed {
        constraints.push((slot, slot, 1.0));
    }
    for row in boxed..m {
        for col in 0..n {
            let value = sample(data, index) / 16.0;
            if value.abs() <= 0.125 {
                constraints.push((row, col, value));
            }
        }
    }
    constraints.sort_by_key(|&(row, col, _)| (col, row));
    let mut product = vec![0.0; m];
    for &(row, col, value) in &constraints {
        if let (Some(entry), Some(&point)) = (product.get_mut(row), center.get(col)) {
            *entry += value * point;
        }
    }
    let mut lower = Vec::new();
    let mut upper_bounds = Vec::new();
    for value in product {
        let margin = sample(data, index).abs() / 16.0 + 0.0625;
        lower.push(value - margin);
        upper_bounds.push(value + margin);
    }
    let quadratic = CscMatrix::from_triplets(n, n, &upper, Triangle::Upper).ok()?;
    let rows = CscMatrix::from_triplets(m, n, &constraints, Triangle::Full).ok()?;
    osqp::Problem::new(quadratic, linear, rows, lower, upper_bounds).ok()
}

/// Decode a reference case of at most 16 rows, or a raw byte problem.
pub fn prepared(data: &[u8]) -> Option<Prepared> {
    if let Ok(text) = std::str::from_utf8(data)
        && let Ok(case) = text.parse::<osqp::Case>()
        && case.q.len() <= 16
        && case.l.len() <= 16
        && let Some(settings) = clamp_case(&case)
        && let Ok(problem) = case.problem()
    {
        return Some(Prepared {
            problem,
            settings,
            calls: Vec::new(),
        });
    }
    let mut index = 0;
    let settings = settings_from(data, &mut index)?;
    let problem = byte_problem(data, &mut index)?;
    let calls = data.get(index..).unwrap_or(&[]).to_vec();
    Some(Prepared {
        problem,
        settings,
        calls,
    })
}

/// Stop when a solved status stores a nonfinite vector.
pub fn check_solved(solver: &mut osqp::Solver, status: osqp::Status) {
    if !matches!(
        status,
        osqp::Status::Solved | osqp::Status::SolvedInaccurate
    ) {
        return;
    }
    let Ok(solution) = solver.get_solution() else {
        panic!("solved status returns a solution");
    };
    let Some(primal) = solution.x else {
        panic!("solved status stores x");
    };
    let Some(dual) = solution.y else {
        panic!("solved status stores y");
    };
    assert!(
        primal.iter().all(|value| value.is_finite()),
        "solved x has a nonfinite value"
    );
    assert!(
        dual.iter().all(|value| value.is_finite()),
        "solved y has a nonfinite value"
    );
}
