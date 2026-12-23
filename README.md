![osqp-rs banner](assets/readme-banner-v3.jpg)

[![Rust: 1.99.1 or later](https://img.shields.io/badge/rust-1.99.1%2B-orange.svg)](Cargo.toml)
[![Licence: Apache-2.0](https://img.shields.io/badge/licence-Apache--2.0-blue.svg)](LICENSE)

`osqp-rs` is an independent, pure Rust port of [OSQP](https://github.com/osqp/osqp) 1.0.0, a
solver for convex quadratic programs. OSQP is the work of Bartolomeo Stellato, Goran
Banjac, Paul Goulart and Stephen Boyd. This port is not affiliated with the OSQP
project and not endorsed by it. For the original solver and its official
interfaces, go to [osqp.org](https://osqp.org).

**Live demo:** [Live racing line](https://live-racing-line.vercel.app). A race car plans its
own line on real circuits, and this solver runs in your browser to compute it.

The library has no C code, no unsafe code and no
optional solver feature. The `internals` feature exposes parity hooks for tests and
benchmarks; it is off by default.

The port follows the original algorithm and its floating-point operation order.
On 395 saved cases, every output of the Rust solver has the same bits as the
output of the original C program, built at two optimization levels. See
[docs/PARITY.md](docs/PARITY.md). The cases are generated problems. The checks
below do not prove a match on every input.

Two results differ from C on purpose:

1. **An overflowed answer is never "solved".** If x or y holds a NaN or an infinity
   at the end of a solve, the port reports `problem non convex`, or an
   infeasibility status when it has a finite certificate. C can report `solved`
   with x = NaN.
2. **A second solve does not repeat the old status.** If a repeated solve stops at
   the iteration limit, the port reports that. C can return the status of the
   solve before it, which can be `solved`.

[docs/PARITY.md](docs/PARITY.md#differences-from-c) gives the exact conditions.

> **Status.** Version 0.0.1. The solver, the update calls, warm and cold starts
> and polishing are ported. This crate is not on crates.io: the `osqp` crate there is
> the official binding to the C solver. The API of this port can still change.

## What it solves

```text
minimize     0.5 x' P x + q' x
subject to   l <= A x <= u
```

P is positive semidefinite and stored as its upper triangle. A bound of 1e30 or
-1e30 means no bound, and a row with l = u is an equality. The method is the one
OSQP uses with its direct linear solver: Ruiz scaling, ADMM with adaptive rho,
a sparse LDL' factorization (QDLDL) with AMD ordering, and optional polishing.
The solver has 11 status codes:

| Code | Status | Meaning |
| --- | --- | --- |
| 1 | solved | The requested tolerances are met |
| 2 | solved inaccurate | The tolerances are met within a factor of ten |
| 3 | primal infeasible | A certificate of primal infeasibility was found |
| 4 | primal infeasible inaccurate | The same, with relaxed tolerances |
| 5 | dual infeasible | A certificate of dual infeasibility was found |
| 6 | dual infeasible inaccurate | The same, with relaxed tolerances |
| 7 | maximum iterations reached | The iteration limit stopped the solve |
| 8 | run time limit reached | Only when the monitor of `solve_with` asks for it |
| 9 | problem non convex | A nonconvex problem was detected |
| 10 | interrupted | Only when the monitor of `solve_with` asks for it |
| 11 | unsolved | The state after setup and before the first solve |

## Use it

Depend on it from Git:

```toml
[dependencies]
osqp-rs = { git = "https://github.com/machine-made/osqp-rs" }
```

Solve two small problems and check the known answers
([examples/quickstart.rs](examples/quickstart.rs)):

```rust
//! Solve two small quadratic programs and check their known answers.
use osqp::{CscMatrix, Problem, Settings, SettingsValues, Status, Triangle, setup};

/// OSQP reads this value as "no bound".
const NO_BOUND: f64 = 1e30;

/// Solve with tight tolerances. Return x and y, the multipliers of l <= A x <= u.
fn solve(problem: Problem) -> Result<(Vec<f64>, Vec<f64>), Box<dyn std::error::Error>> {
    let mut values = SettingsValues::default();
    values.eps_abs = 1e-8;
    values.eps_rel = 1e-8;
    let mut solver = setup(problem, Settings::new(values)?)?;
    let info = solver.solve()?;
    assert_eq!(info.status_val, Status::Solved);
    let solution = solver.get_solution()?;
    let (Some(x), Some(y)) = (solution.x, solution.y) else {
        return Err("a solved problem has x and y".into());
    };
    Ok((x, y))
}

/// True when every entry of `got` is within 1e-4 of `want`.
fn near(got: &[f64], want: &[f64]) -> bool {
    got.len() == want.len() && got.iter().zip(want).all(|(g, w)| (g - w).abs() <= 1e-4)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Minimize 0.5 x^2 + x subject to x >= 1. The answer is x = 1 and y = -2.
    // P keeps its upper triangle only. Entries are (row, column, value).
    let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    let (x, y) = solve(Problem::new(p, vec![1.0], a, vec![1.0], vec![NO_BOUND])?)?;
    println!("analytic: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[1.0]) && near(&y, &[-2.0]));

    // Minimize 0.5 x'Px + q'x with P = [[4, 1], [1, 2]] and q = (1, 1),
    // subject to x0 + x1 = 1, 0 <= x0 <= 0.7 and 0 <= x1 <= 0.7.
    // The C reference (OSQP 1.0.0, driver built with gcc -O0 and -O2, same
    // settings) gives x = (0.29999999989974502, 0.70000000010024332) and
    // y = (-2.899999999135277, -1.3859012727587406e-18, 0.19999999903519308).
    // The assertions below use those values to 1e-4.
    let p = CscMatrix::from_triplets(
        2,
        2,
        &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
        Triangle::Upper,
    )?;
    let a = CscMatrix::from_triplets(
        3,
        2,
        &[(0, 0, 1.0), (1, 0, 1.0), (0, 1, 1.0), (2, 1, 1.0)],
        Triangle::Full,
    )?;
    let problem = Problem::new(
        p,
        vec![1.0, 1.0],
        a,
        vec![1.0, 0.0, 0.0],
        vec![1.0, 0.7, 0.7],
    )?;
    let (x, y) = solve(problem)?;
    println!("two variables: x = {x:?}, y = {y:?}");
    assert!(near(&x, &[0.3, 0.7]) && near(&y, &[-2.9, 0.0, 0.2]));
    Ok(())
}
```

Things to know:

- A matrix is built from triplets `(row, column, value)` in column-then-row
  order. P keeps its upper triangle only.
- `SettingsValues::default()` holds the OSQP defaults. Change a field of that
  value, then pass it to `Settings::new`, which checks the limits.
- `Solver::solve` returns `Info`: the status, the iteration count, the
  residuals and the objective. `Solver::get_solution` returns x and y, or the
  certificate for an infeasibility status.
- `Solver::solve_with` calls a monitor after each iteration, so a caller can show
  progress or stop at a deadline. The C library has no such call.
- `update_data_vec`, `update_data_mat`, `update_rho`, `update_settings`,
  `warm_start` and `cold_start` change a solver in place.
- The library never prints. Results are the same on every run and every thread
  count on one CPU type. The library uses no threads.
- The seven modules `vector`, `csc_math`, `csc_utils`, `qdldl`, `kkt`, `amd`
  and `linsys` hold the routines that the parity tests call one by one. They
  are public only with the `internals` feature and carry no stability promise.

Two more examples:

```sh
cargo run --locked --example infeasible
cargo run --locked --example update_and_warm_start
```

[CONTRACT.md](CONTRACT.md) lists the units, shapes, error rules and every call.

## How the match is checked

1. **Frozen reference.** `vendor/osqp/` holds the unchanged OSQP 1.0.0 and
   QDLDL 0.1.8 source. `reference/` holds 395 input cases and the output of
   the C program for each case, 790 output files in all, built with the
   system gcc at `-O0` and `-O2` ([reference/BUILD.md](reference/BUILD.md)). The two
   builds agree exactly on every measured field
   ([reference/spread.json](reference/spread.json)).
2. **Exact comparison.** The tests require equal bits for every integer and
   every floating-point output. NaNs compare as a class.
   [reference/tolerances.json](reference/tolerances.json) states the rule for
   each output field. The solver run makes 724 solve comparisons (362
   cases at each of two levels) and 66 setup-rejection comparisons (33 cases
   at each of two levels), with 0 mismatches and a worst deviation of
   0 ULP.
3. **Every part, on its own.** The routines under the solver are checked
   against the C functions one by one:

   | Group | Routines | Cases per level |
   | --- | --- | --- |
   | Vector and sparse kernels | 48 | 1,576 |
   | QDLDL | 5 | 348 |
   | CSC and KKT assembly | 13 | 336 |
   | AMD ordering | 9 | 742 |
   | Linear system | 9 | 486 |
   | Whole solver | all | 395 |

   [docs/PARITY.md](docs/PARITY.md) gives the cases per routine, the
   tolerance and the command that repeats each row.
4. **Edge cases.** Cases include empty constraint matrices, signed zero,
   subnormal values, open bounds, duplicate rows, nonconvex data, both
   infeasibility certificates, and setting limits. The analytic problem
   `min 0.5 x^2 + x` with `x >= 1` gives x = 1 and y = -2 in both builds, and
   changing q to 3 gives y = -4, each to an absolute error of at most 1e-4.
5. **Source coverage.** The C reference build runs 2,801 of
   3,799 source lines and 180 of 255 functions. Each of the
   75 functions that the driver cannot reach has a recorded reason
   ([reference/coverage_gcov.json](reference/coverage_gcov.json)). Line coverage
   does not prove value coverage or a match.
6. **Self-tests.** Each checker script has a self-test. A changed golden byte,
   a missing case or a missing coverage reason must make it fail.

### What is not proven

- Bit equality holds on the 395 saved cases. They are generated problems of up
  to 300 variables.
- On the public Maros-Meszaros set, 105 problems inside the size limits were run
  with three settings each. The bits match in 314 of 315 runs. In the last one
  (`VALUES` with polishing) both programs stop in the polish step with the same
  error code, 4, and keep the solution found before it. Larger problems were not run
  ([Real problems](docs/PARITY.md#real-problems)).
- Status 8 (time limit) and status 10 (interrupt) are outside the frozen build,
  and so are the polish linear-system error, the derivative and code
  generation paths, the indirect solver and GPU algebra. See "Outside the
  frozen build" in [docs/PARITY.md](docs/PARITY.md).
- Setup does not check convexity. Convergence is not proven for any problem.
- Speed and memory against the C library are measured on one machine, with
  the C solve at -O2 as the base. The Rust build takes about 1.2 times the C
  solve time (median over 246 pairs; the largest ratio is 1.47), on an Intel
  Xeon E5-2620 v3 with rustc 1.99.1 and gcc 15.2.0. The solver has changed since
  then. After the change that shares the matrix patterns, the peak memory was at
  most 1.2 times the C peak on the 315 real runs, with one reading each on
  another machine.
  See [docs/PERFORMANCE.md](docs/PERFORMANCE.md).
- The tests run on Linux only, and the C reference is built with gcc only
  (13.3.0, glibc 2.39). Another compiler or C library can give other bits.

## Build and test

Use the stable Rust toolchain, version 1.99.1 or later. Edition 2024.

```sh
cargo test --locked --all-features
bash scripts/check.sh
```

The first command needs only Rust. The second is the full gate: format, lints,
tests, licences, documentation, the oldest supported Rust version and a rebuild
of the C routines. No hosted runner is used, so a pull request shows no check
marks; [CONTRIBUTING.md](CONTRIBUTING.md) says how the gate is run.

Fuzz targets, proof harnesses, Miri and mutation runs are started by hand; see
[docs/HEAVY_CHECKS.md](docs/HEAVY_CHECKS.md).

### Check the reference

The frozen solver inputs and outputs have not changed. To check the saved
reference against its source, set `REPO` to the absolute path of this
checkout and run:

```sh
sh "$REPO/scripts/freeze_reference.sh"
python3 "$REPO/scripts/check_reference.py"
python3 "$REPO/scripts/check_reference.py" --self-test
python3 "$REPO/scripts/coverage_report.py"
python3 "$REPO/scripts/coverage_report.py" --self-test
sh "$REPO/scripts/freeze_kernels.sh" --build-only
python3 "$REPO/scripts/check_kernels.py"
python3 "$REPO/scripts/check_kernels.py" --self-test
sh "$REPO/scripts/freeze_qdldl.sh" --build-only
python3 "$REPO/scripts/check_kkt.py" --check-qdldl
python3 "$REPO/scripts/check_kkt.py" --check-qdldl --self-test
sh "$REPO/scripts/freeze_kkt.sh" --build-only
python3 "$REPO/scripts/check_kkt.py"
python3 "$REPO/scripts/check_kkt.py" --self-test
sh "$REPO/scripts/freeze_amd.sh" --build-only
python3 "$REPO/scripts/check_amd.py"
python3 "$REPO/scripts/check_amd.py" --self-test
python3 "$REPO/scripts/check_amd.py" --check-trace
sh "$REPO/scripts/freeze_linsys.sh" --build-only
python3 "$REPO/scripts/check_linsys.py"
python3 "$REPO/scripts/check_linsys.py" --self-test
```

The build needs gcc, g++, CMake 3.19 or later, make and Python 3.12 or later.
Source coverage also needs gcov from the system gcc. The build uses the source
in this repo and needs no network access. Set `OSQP_REFERENCE_BUILD_ROOT` to an
absolute path to change the build folder. The default is
`$HOME/.cache/osqp-rs/reference-builds`.

The first command builds the two C drivers and writes the proof files again,
including `reference/BUILD.md` with the machine it ran on; run `git status`
afterwards. The other freeze commands only build. The check commands read the
proof files and run the driver in a temporary folder. `python3 -I scripts/check_public_text.py` scans the tracked
text for words that must not reach a reader of this repo.

More records: [source versions and hashes](vendor/osqp/PROVENANCE.md),
[case and output format](reference/README.md),
[solver branch counts and gaps](reference/coverage.json),
[kernel inventory](reference/kernels/README.md),
[QDLDL cases and limits](reference/qdldl/README.md),
[CSC and KKT routines](reference/kkt/README.md),
[AMD routines and limits](reference/amd/README.md).

## Contributing and security

Send changes as pull requests; [CONTRIBUTING.md](CONTRIBUTING.md) lists the
gates. Report a vulnerability privately, as described in
[SECURITY.md](SECURITY.md).

## Other Rust ports

[`minuit2-rs`](https://github.com/machine-made/minuit2-rs) (function minimization), [`libsvm-rs`](https://github.com/machine-made/libsvm-rs) (support vector machines), [`liblinear-rs`](https://github.com/machine-made/liblinear-rs) (large linear classifiers).

## Licence

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE). This port is a derived
work of OSQP (Apache-2.0, © 2019 Bartolomeo Stellato, Goran Banjac, Paul Goulart,
Stephen Boyd), of QDLDL (Apache-2.0, © 2018 Paul Goulart, Bartolomeo Stellato,
Goran Banjac) and of AMD (BSD 3-clause, © 1996-2015 Timothy A. Davis, Patrick R.
Amestoy, Iain S. Duff). Their source is copied unchanged into `vendor/osqp/`. The
upstream licence and notice files are in `vendor/osqp/` and in
[THIRD-PARTY-NOTICES](THIRD-PARTY-NOTICES).

© Ricardo Frantz
