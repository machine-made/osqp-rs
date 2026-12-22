// SPDX-License-Identifier: Apache-2.0
//! Independent checks of public solver outputs in original problem units.
#![expect(
    clippy::indexing_slicing,
    reason = "Generated dimensions and public vector lengths bound test indices"
)]
#![expect(
    clippy::arithmetic_side_effects,
    reason = "Generated dimensions are at most 30 and sample integers are bounded"
)]

use std::cell::{Cell, RefCell};

use osqp::{
    CscMatrix, Info, Problem, Settings, SettingsValues, Solution, Solver, Status, Triangle,
};
use proptest::{
    prelude::*,
    test_runner::{Config, RngSeed, TestCaseError, TestRunner},
};

type TestError = Box<dyn std::error::Error + Send + Sync>;
const INFINITY: f64 = 1e30;
// auxil.c uses OSQP_INFTY * OSQP_MIN_SCALING for recession-cone checks.
const FINITE_BOUND: f64 = 1e26;

#[derive(Clone, Debug)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "Each flag varies an independent public solver setting"
)]
struct Input {
    n: usize,
    raw: Vec<i32>,
    scaled: bool,
    vector_rho: bool,
    allocate: bool,
    polish: bool,
}

fn inputs() -> impl Strategy<Value = Input> {
    (1_usize..=30).prop_flat_map(|n| {
        (
            prop::collection::vec(-16_i32..=16, n * n + 6 * n),
            any::<bool>(),
            any::<bool>(),
            any::<bool>(),
            any::<bool>(),
        )
            .prop_map(move |(raw, scaled, vector_rho, allocate, polish)| Input {
                n,
                raw,
                scaled,
                vector_rho,
                allocate,
                polish,
            })
    })
}

impl Input {
    fn settings(&self) -> Result<Settings, TestError> {
        let mut values = SettingsValues::default();
        values.scaling = if self.scaled { 10 } else { 0 };
        values.rho_is_vec = i64::from(self.vector_rho);
        values.allocate_solution = i64::from(self.allocate);
        values.polishing = i64::from(self.polish);
        values.adaptive_rho = 0;
        values.eps_abs = 1e-6;
        values.eps_rel = 1e-6;
        Ok(Settings::new(values)?)
    }

    fn problem(&self) -> Result<Problem, TestError> {
        let mut raw = self.raw.iter();
        let mut next = || -> Result<f64, TestError> {
            Ok(f64::from(
                *raw.next().ok_or("generator exhausted its samples")?,
            ))
        };
        let mut diagonal = vec![1.0; self.n];
        let mut quadratic = Vec::new();
        // gen_corpus.py: strict diagonal dominance proves positive definiteness.
        for col in 0..self.n {
            for row in 0..col {
                let sample = next()?;
                if sample.abs() <= 4.0 {
                    let value = sample / 64.0;
                    quadratic.push((row, col, value));
                    diagonal[row] += value.abs();
                    diagonal[col] += value.abs();
                }
            }
        }
        quadratic.extend(diagonal.into_iter().enumerate().map(|(i, v)| (i, i, v)));
        let linear = (0..self.n)
            .map(|_| next().map(|v| v / 8.0))
            .collect::<Result<Vec<_>, _>>()?;
        let center = (0..self.n)
            .map(|_| next().map(|v| v / 16.0))
            .collect::<Result<Vec<_>, _>>()?;
        let rows = self.n + self.n / 2;
        let mut constraints: Vec<_> = (0..self.n).map(|i| (i, i, 1.0)).collect();
        for row in self.n..rows {
            for col in 0..self.n {
                let sample = next()?;
                if sample.abs() <= 4.0 {
                    constraints.push((row, col, sample / 16.0));
                }
            }
        }
        let mut product = vec![0.0; rows];
        for &(row, col, value) in &constraints {
            product[row] += value * center[col];
        }
        let mut lower = Vec::new();
        let mut upper = Vec::new();
        for value in product {
            lower.push(value - (next()?.abs() + 1.0) / 16.0);
            upper.push(value + (next()?.abs() + 1.0) / 16.0);
        }
        quadratic.sort_by_key(|&(row, col, _)| (col, row));
        constraints.sort_by_key(|&(row, col, _)| (col, row));
        Ok(Problem::new(
            CscMatrix::from_triplets(self.n, self.n, &quadratic, Triangle::Upper)?,
            linear,
            CscMatrix::from_triplets(rows, self.n, &constraints, Triangle::Full)?,
            lower,
            upper,
        )?)
    }

    fn primal_infeasible(&self) -> Result<Problem, TestError> {
        let base = self.problem()?;
        let rows = base.m();
        let mut constraints = base.a().to_triplets();
        constraints.extend([(rows, 0, 1.0), (rows + 1, 0, 1.0)]);
        let mut lower = base.l().to_vec();
        let mut upper = base.u().to_vec();
        lower.extend([-INFINITY, 1.0]);
        upper.extend([-1.0, INFINITY]);
        constraints.sort_by_key(|&(row, col, _)| (col, row));
        Ok(Problem::new(
            base.p().clone(),
            base.q().to_vec(),
            CscMatrix::from_triplets(rows + 2, self.n, &constraints, Triangle::Full)?,
            lower,
            upper,
        )?)
    }

    fn dual_infeasible(&self) -> Result<Problem, TestError> {
        let base = self.problem()?;
        // The first variable is an unbounded descent ray. Other columns retain
        // the generated sparse structure and a positive definite cost block.
        let quadratic: Vec<_> = base
            .p()
            .to_triplets()
            .into_iter()
            .filter(|&(row, _, _)| row != 0)
            .collect();
        let mut linear = base.q().to_vec();
        linear[0] = -1.0;
        let mut constraints: Vec<_> = base
            .a()
            .to_triplets()
            .into_iter()
            .filter(|&(_, col, _)| col != 0)
            .collect();
        let rows = base.m();
        constraints.extend([
            (0, 0, 1.0),
            (rows, 0, -1.0),
            (rows + 1, 0, 2.0),
            (rows + 2, 0, 0.5),
        ]);
        let mut lower = vec![-1.0; rows];
        let mut upper = vec![1.0; rows];
        lower[0] = 0.0;
        upper[0] = INFINITY;
        lower.extend([-INFINITY, 0.0, -INFINITY, 0.0]);
        upper.extend([0.0, INFINITY, INFINITY, 0.0]);
        constraints.sort_by_key(|&(row, col, _)| (col, row));
        Ok(Problem::new(
            CscMatrix::from_triplets(self.n, self.n, &quadratic, Triangle::Upper)?,
            linear,
            CscMatrix::from_triplets(rows + 4, self.n, &constraints, Triangle::Full)?,
            lower,
            upper,
        )?)
    }
}

fn norm(values: &[f64]) -> f64 {
    values
        .iter()
        .fold(0.0, |largest, value| largest.max(value.abs()))
}

// Reconstruct directly from immutable input data, without the solver's kernels.
fn multiply(matrix: &CscMatrix, vector: &[f64], transpose: bool) -> Vec<f64> {
    let mut result = vec![
        0.0;
        if transpose {
            matrix.cols()
        } else {
            matrix.rows()
        }
    ];
    for (row, col, value) in matrix.to_triplets() {
        if transpose {
            result[col] += value * vector[row];
        } else {
            result[row] += value * vector[col];
            if matches!(matrix.triangle(), Triangle::Upper) && row != col {
                result[col] += value * vector[row];
            }
        }
    }
    result
}

fn eight_ulp(largest: f64) -> f64 {
    8.0 * (largest.next_up() - largest)
}

fn solve(problem: &Problem, settings: Settings) -> Result<(Info, Solution), TestError> {
    let mut solver = osqp::setup(problem.clone(), settings)?;
    Ok((solver.solve()?, solver.get_solution()?))
}

fn note_unsolved(statuses: &RefCell<Vec<(Status, u32)>>, status: Status) {
    let mut rows = statuses.borrow_mut();
    if let Some(row) = rows.iter_mut().find(|row| row.0 == status) {
        row.1 += 1;
    } else {
        rows.push((status, 1));
    }
}

fn check_residuals(
    input: &Input,
    solved: &Cell<u32>,
    unsolved: &Cell<u32>,
    statuses: &RefCell<Vec<(Status, u32)>>,
) -> Result<(), TestError> {
    let problem = input.problem()?;
    let (info, solution) = solve(&problem, input.settings()?)?;
    if !matches!(info.status_val, Status::Solved | Status::SolvedInaccurate) {
        unsolved.set(unsolved.get() + 1);
        note_unsolved(statuses, info.status_val);
        return Ok(());
    }
    solved.set(solved.get() + 1);
    let primal = solution.x.ok_or("solved output has no x")?;
    let dual = solution.y.ok_or("solved output has no y")?;
    let ax = multiply(problem.a(), &primal, false);
    let px = multiply(problem.p(), &primal, false);
    let aty = multiply(problem.a(), &dual, true);
    let violation = ax
        .iter()
        .zip(problem.l())
        .zip(problem.u())
        .fold(0.0_f64, |largest, ((value, lower), upper)| {
            largest.max(lower - value).max(value - upper)
        });
    let stationarity: Vec<_> = px
        .iter()
        .zip(problem.q())
        .zip(&aty)
        .map(|((p, q), a)| (p + q) + a)
        .collect();
    let primal_slack = eight_ulp(norm(&ax).max(norm(problem.l())).max(norm(problem.u())));
    let dual_slack = eight_ulp(norm(&px).max(norm(problem.q())).max(norm(&aty)));
    // C -O2 -ffp-contract=off: 256 generated QPs, scaling on/off, gave at
    // most 3.01 ULP of the largest term. auxil.c reports ||Ax-z||, which
    // bounds box violation, and ||Px+q+A'y||. Scaled termination is off.
    // Eight ULP is an absolute reconstruction slack, not a solve tolerance.
    // The same C driver stops at iteration 4000 on one shrunk input.
    // That input has dimension 28, scaling off and vector rho on.
    // C reports status 7, the same status as this solver.
    assert!(
        violation <= info.prim_res + primal_slack,
        "box violation {violation:e}, reported {:e}, slack {primal_slack:e}",
        info.prim_res
    );
    let residual = norm(&stationarity);
    assert!(
        (residual - info.dual_res).abs() <= dual_slack,
        "dual residual {residual:e}, reported {:e}, slack {dual_slack:e}",
        info.dual_res
    );
    Ok(())
}

fn check_primal_certificate(input: &Input) -> Result<(), TestError> {
    let problem = input.primal_infeasible()?;
    let settings = input.settings()?;
    let epsilon = settings.values().eps_prim_inf;
    let (info, solution) = solve(&problem, settings)?;
    assert_eq!(info.status_val, Status::PrimalInfeasible, "{info:?}");
    let certificate = solution.prim_inf_cert.ok_or("missing primal certificate")?;
    assert!(certificate.iter().all(|v| v.is_finite()) && norm(&certificate) > 0.0);
    let product = multiply(problem.a(), &certificate, true);
    let mut support = 0.0;
    // auxil.c:is_primal_infeasible checks strict negative support, not
    // support < -eps*norm. Its polar projection removes infinite endpoints.
    for ((&value, &lower), &upper) in certificate.iter().zip(problem.l()).zip(problem.u()) {
        if value > 0.0 {
            assert!(
                upper < FINITE_BOUND,
                "certificate points at an infinite upper bound"
            );
            support += upper * value;
        } else if value < 0.0 {
            assert!(
                lower > -FINITE_BOUND,
                "certificate points at an infinite lower bound"
            );
            support += lower * value;
        }
    }
    assert!(support < 0.0, "primal certificate support {support:e}");
    assert!(
        norm(&product) < epsilon * norm(&certificate),
        "primal certificate A'v norm {:e}, bound {:e}",
        norm(&product),
        epsilon * norm(&certificate)
    );
    Ok(())
}

fn check_dual_certificate(input: &Input) -> Result<(), TestError> {
    let problem = input.dual_infeasible()?;
    let settings = input.settings()?;
    let epsilon = settings.values().eps_dual_inf;
    let (info, solution) = solve(&problem, settings)?;
    assert_eq!(info.status_val, Status::DualInfeasible, "{info:?}");
    let certificate = solution.dual_inf_cert.ok_or("missing dual certificate")?;
    assert!(certificate.iter().all(|v| v.is_finite()) && norm(&certificate) > 0.0);
    let cost: f64 = problem
        .q()
        .iter()
        .zip(&certificate)
        .map(|(q, v)| q * v)
        .sum();
    let limit = epsilon * norm(&certificate);
    let quadratic = multiply(problem.p(), &certificate, false);
    assert!(cost < 0.0, "dual certificate cost {cost:e}");
    assert!(
        norm(&quadratic) < limit,
        "dual certificate P*s norm {:e}, bound {limit:e}",
        norm(&quadratic)
    );
    // auxil.c:is_dual_infeasible and OSQPVectorf_in_reccone apply each
    // finite endpoint separately; free rows put no restriction on A*s.
    let product = multiply(problem.a(), &certificate, false);
    for ((&value, &lower), &upper) in product.iter().zip(problem.l()).zip(problem.u()) {
        if lower > -FINITE_BOUND {
            assert!(
                value >= -limit,
                "dual certificate recession lower {value:e}, bound {limit:e}"
            );
        }
        if upper < FINITE_BOUND {
            assert!(
                value <= limit,
                "dual certificate recession upper {value:e}, bound {limit:e}"
            );
        }
    }
    Ok(())
}

#[derive(Debug, PartialEq, Eq)]
struct Snapshot {
    status: Status,
    text: String,
    integers: [i64; 3],
    warm: (bool, Option<Status>),
    floats: Vec<u64>,
    vectors: Vec<Option<Vec<u64>>>,
}

fn snapshot(solver: &mut Solver) -> Result<Snapshot, TestError> {
    let info = solver.solve()?;
    let solution = solver.get_solution()?;
    Ok(Snapshot {
        status: info.status_val,
        text: info.status,
        integers: [info.iter, info.status_polish, info.rho_updates],
        warm: (info.warm_start_previous, info.warm_start_status),
        floats: [
            info.obj_val,
            info.prim_res,
            info.dual_res,
            info.rho_estimate,
        ]
        .map(f64::to_bits)
        .to_vec(),
        vectors: [
            solution.x,
            solution.y,
            solution.prim_inf_cert,
            solution.dual_inf_cert,
        ]
        .into_iter()
        .map(|v| v.map(|v| v.into_iter().map(f64::to_bits).collect()))
        .collect(),
    })
}

fn check_repeat(input: &Input) -> Result<(), TestError> {
    let problem = input.problem()?;
    let mut first = osqp::setup(problem.clone(), input.settings()?)?;
    let mut second = osqp::setup(problem, input.settings()?)?;
    assert_eq!(
        snapshot(&mut first)?,
        snapshot(&mut second)?,
        "fresh solve bits differ"
    );
    Ok(())
}

fn check_empty_updates(input: &Input) -> Result<(), TestError> {
    let problem = input.problem()?;
    let settings = input.settings()?;
    let rho = settings.values().rho;
    let mut baseline = osqp::setup(problem.clone(), settings.clone())?;
    snapshot(&mut baseline)?;
    let expected = snapshot(&mut baseline)?;
    // C driver: all 768 comparisons on 256 generated QPs were bit-equal.
    // Empty vector updates reset status; same-rho updates refactor the KKT.
    // Adaptation is off, so settings.rho is still the current rho after solve.
    for mode in 0..3 {
        let mut candidate = osqp::setup(problem.clone(), settings.clone())?;
        snapshot(&mut candidate)?;
        if mode != 1 {
            candidate.update_data_vec(None, None, None)?;
        }
        if mode != 0 {
            candidate.update_rho(rho)?;
        }
        assert_eq!(
            snapshot(&mut candidate)?,
            expected,
            "empty update mode {mode} changed next-solve bits"
        );
    }
    Ok(())
}

fn run_property(name: &str, check: fn(&Input) -> Result<(), TestError>) -> Result<(), TestError> {
    // Default: 256. Keep PROPTEST_CASES available for Miri's 16-case run.
    let config = Config {
        rng_seed: RngSeed::Fixed(0x00C0_FFF7),
        failure_persistence: None,
        ..Config::default()
    };
    let count = Cell::new(0_u32);
    let mut runner = TestRunner::new(config);
    runner.run(&inputs(), |input| {
        check(&input).map_err(|error| TestCaseError::fail(error.to_string()))?;
        count.set(count.get() + 1);
        Ok(())
    })?;
    eprintln!("{name}: {} generated problems", count.get());
    Ok(())
}

fn run_solved_residuals() -> Result<(), TestError> {
    let config = Config {
        rng_seed: RngSeed::Fixed(0x00C0_FFF7),
        failure_persistence: None,
        ..Config::default()
    };
    // Half of the generated problems must end solved.
    // The default count of 256 requires 128.
    let required = config.cases / 2;
    let solved = Cell::new(0_u32);
    let unsolved = Cell::new(0_u32);
    let statuses = RefCell::new(Vec::new());
    let generated = Cell::new(0_u32);
    let mut runner = TestRunner::new(config);
    runner.run(&inputs(), |input| {
        check_residuals(&input, &solved, &unsolved, &statuses)
            .map_err(|error| TestCaseError::fail(error.to_string()))?;
        generated.set(generated.get() + 1);
        Ok(())
    })?;
    let generated_count = generated.get();
    let solved_count = solved.get();
    let unsolved_count = unsolved.get();
    let shown = statuses.borrow();
    eprintln!(
        "solved_residuals: {generated_count} generated problems, {solved_count} solved, {unsolved_count} unsolved, statuses {shown:?}"
    );
    if solved_count < required {
        return Err(format!(
            "{solved_count} solved of {generated_count} generated problems, need {required}"
        )
        .into());
    }
    Ok(())
}

#[test]
fn solved_residuals_256_problems() -> Result<(), TestError> {
    run_solved_residuals()
}

#[test]
fn primal_certificate_256_problems() -> Result<(), TestError> {
    run_property("primal_certificate", check_primal_certificate)
}

#[test]
fn dual_certificate_256_problems() -> Result<(), TestError> {
    run_property("dual_certificate", check_dual_certificate)
}

#[test]
fn repeated_solve_bits_256_problems() -> Result<(), TestError> {
    run_property("repeated_solve_bits", check_repeat)
}

#[test]
fn empty_updates_bits_256_problems() -> Result<(), TestError> {
    run_property("empty_updates_bits", check_empty_updates)
}
