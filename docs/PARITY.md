# Parity with the C reference

The Rust code is compared with a C program built from the unchanged OSQP 1.0.0
source in `vendor/osqp/`. This page lists what is compared, how many cases, and the
command that repeats each comparison. The counts come from the committed parity
files named in the tables.

## Rule

Every integer and every non-NaN floating-point value must have the same bits as the C
output. NaNs compare as a class, so a NaN with any sign or payload matches. The
tolerance is 0 ULP for every output; `reference/tolerances.json` states the rule for
each output field with its reason. The C program is built twice with gcc 13.3.0, at
`-O0` and at `-O2`, both with `-ffp-contract=off`, on Linux x86_64 with glibc 2.39
(see `reference/BUILD.md`). The two builds agree on every measured field, and the Rust
result is compared with both. Every group below has 0 failures.

## Differences from C

Two rules differ from C on purpose. No saved case and no real problem below reaches
either of them. [CONTRACT.md](../CONTRACT.md) gives the same rules next to the calls.

**An overflowed iterate is never reported as solved.** The C norms skip NaN, so an
iterate full of NaN has zero residuals and C can report status 1 (solved) with x = NaN.
In the port, when x or y holds a NaN or an infinity after the last iteration:

| At the end of the solve | C | Port |
| --- | --- | --- |
| A finite infeasibility certificate, at the strict or the relaxed tolerance | infeasible, or infeasible inaccurate | the same, unless C stops earlier with a NaN answer |
| The exit tests pass because the norms skip NaN | solved, with NaN in the answer | problem non convex, no solution |
| The certificate holds NaN | infeasible, with NaN in the certificate | problem non convex, no certificate |
| No exit test passes | maximum iterations reached, with NaN in the answer | problem non convex, no solution |

In random tests this occurred only with `check_termination = 0`.

**A repeated solve starts from the unsolved status.** C resets the status only in
`osqp_update_data_vec` and `osqp_update_data_mat`. When a solver solves again without
one of these calls and reaches `max_iter` with no exit test passed, C repeats the status
of the solve before it, which can be 1 (solved), and then polishes the unfinished iterate
if polishing is on. The port reports status 7 (maximum iterations reached), or an
inaccurate status when the relaxed test passes, and does not polish. `status_polish`
also starts at 0 in each solve; C keeps the old value. A first solve is not affected.

## Groups

A level is one of the two C builds. Each case is compared at both levels.

| Group | Cases per level | Builds | Tolerance | Rust command | C-side commands |
| --- | --- | --- | --- | --- | --- |
| Kernels | 1,576 | 2 | 0 ULP; NaN as a class | `cargo nextest run --locked --features internals --test kernels` | `sh scripts/freeze_kernels.sh --build-only`, then `python3 scripts/check_kernels.py` |
| QDLDL | 348 | 2 | 0 ULP; NaN as a class | `cargo nextest run --locked --features internals --test qdldl` | `sh scripts/freeze_qdldl.sh --build-only`, then `python3 scripts/check_kkt.py --check-qdldl` |
| CSC and KKT | 336 | 2 | 0 ULP; NaN as a class | `cargo nextest run --locked --features internals --test kkt` | `sh scripts/freeze_kkt.sh --build-only`, then `python3 scripts/check_kkt.py` |
| AMD ordering | 742 | 2 | 0 ULP; NaN as a class | `cargo nextest run --locked --features internals --test amd` | `sh scripts/freeze_amd.sh --build-only`, then `python3 scripts/check_amd.py` |
| Linear system | 486 | 2 | 0 ULP; NaN as a class | `cargo nextest run --locked --features internals --test linsys` | `sh scripts/freeze_linsys.sh --build-only`, then `python3 scripts/check_linsys.py` |
| Solver | 395 | 2 | 0 ULP; nulls and nonfinite values match exactly | `cargo nextest run --locked --test solver_core` | `sh scripts/freeze_reference.sh`, then `python3 scripts/check_reference.py` |

The routines of each group and the cases per routine:

| Group | Routines | Cases per routine | Counts from |
| --- | --- | --- | --- |
| Kernels | 48 vector and sparse kernels | 32 to 40 | `reference/kernels/parity.json` |
| QDLDL | 5 routines | 303 to 346 | `reference/qdldl/parity.json` |
| CSC and KKT | 13 routines | 336 for each | `reference/kkt/parity.json` |
| AMD ordering | 9 routines | 702 to 742 | `reference/amd/parity.json` |
| Linear system | 9 routines of the QDLDL wrapper | 145 to 486 | `reference/linsys/spread.json` |
| Solver | the whole solve path | 362 solve cases and 33 setup rejections | `reference/solver/parity.json` |

Notes on the counts:

- Kernels: 1,576 is the sum of the cases of the 48 kernels.
- QDLDL: the corpus has 348 cases. 2 duplicate patterns among them are
  rejected before numerical use; Rust returns a typed error. Empty C factor calls have no
  safe contract and are skipped.
- AMD ordering: 742 cases are 736 accepted orderings and 6 typed input
  rejections. The 398 orderings that the original solver run made also match C;
  `python3 scripts/check_amd.py --check-trace` repeats the trace on the C side.
- Linear system: `reference/linsys/` has no `parity.json`. The 486 cases and the
  per-routine counts come from `spread.json`, which compares the two C builds with each
  other. The Rust test compares each routine with both builds. The recorded solver trace
  has 24,585 calls: 398 initializations, 23,513 solves,
  13 matrix updates, 62 rho updates, 5 settings updates and
  594 warm starts. The Rust test replays them against the recorded hashes.
- Solver: `reference/solver/parity.json` counts each case once per build. It holds
  724 solve comparisons (362 cases times 2 builds) and
  66 setup rejections (33 cases times 2 builds), with
  0 mismatches and 0 cases out of scope. 362 + 33 = 395 cases per level,
  which are all the cases of `reference/corpus/`. The report compares 37,048 values.
  The cases reach statuses 1 (solved), 2 (solved inaccurate), 3 (primal infeasible), 4 (primal infeasible inaccurate), 5 (dual infeasible), 6 (dual infeasible inaccurate), 7 (maximum iterations reached), 9 (problem non convex).
  At each level, 26 cases have polishing on, no calls and no previous-solution start. Their polish
  statuses are 1 (success) in 18, 2 (no active constraints) in 4, -1 (failure) in 2 and
  0 (not performed) in 2.

## Reproduce

Rust side, all groups:

```sh
cargo nextest run --locked --all-features
```

Plain `cargo nextest run --locked` skips the feature-gated parity tests; use
`--all-features` to run the full suite.

The kernel, QDLDL, KKT, AMD and solver tests write their `parity.json` file again. On
the committed inputs the new bytes equal the committed bytes.

C side, one group at a time: the commands in the table above. The build needs gcc, g++,
CMake 3.19 or later, make and Python 3.12 or later; the AMD and linear-system checks
also need gcov. "Check the reference" in `README.md` lists every command in order, with
the `--self-test` runs. The freeze scripts write build folders under
`$HOME/.cache/osqp-rs/`; the variable named in each script changes that folder.

## Outside the frozen build

These parts of OSQP are not exercised by the reference build and driver, so the Rust code
has no C result to match for them. The reasons are copied from
`reference/coverage.json` and `reference/coverage_gcov.json`, except the reason for GPU
algebra, which follows from the build command.

| Part | Reason |
| --- | --- |
| Status 8, run time limit reached | Timing is off to keep output bytes fixed. A wall clock exit is not part of this build. |
| Status 10, interrupted | Interrupts are off. An external signal cannot give a fixed iteration count. |
| Status 11, unsolved | The driver always calls solve. This status is set before a solve. |
| Polish error -2, linear system | Valid convex data use a regularized direct factorization. No simple case causes this error. |
| Derivative path | OSQP_ENABLE_DERIVATIVES is OFF. |
| Code generation path | OSQP_CODEGEN is OFF. |
| Indirect solver | The builtin QDLDL build uses the full KKT system; reduced KKT is for an indirect solver. |
| GPU algebra | The reference is built with the builtin algebra backend only (`OSQP_ALGEBRA_BACKEND=builtin` in `scripts/freeze_reference.sh`). |

The Rust solver has no timer and no interrupt. It returns status 8 or 10 only when the
monitor of `Solver::solve_with`, which is not in C, stops the solve.
Status 11 is the state before the first solve.

Line coverage of the C source in this build is 2,801 of 3,799 lines and 180 of 255 functions. A reason is recorded for each of the 75 functions the build and driver cannot reach. Line coverage is not value coverage and does not prove parity.

## Real problems

Maros-Meszaros problems come from the qpbenchmark data folder.
Source: https://github.com/qpsolvers/maros_meszaros_qpbenchmark/tree/afa738d9a66aca7f5ae223034c72f2e9c6866aff/data
The repository licence is Apache-2.0. The data README gives the file origin and states no separate data licence.
The manifest lists 105 problems inside the size limits.
The result file lists 315 pairs.
A full run of the manifest has 315 pairs.
314 pairs match.
1 pairs differ.
0 pairs reached the C time limit.

A problem is included when n + m is at most 20000 and nnz(P) + nnz(A) is at most 200000.
The case reader also skips n outside 1 to 10000 and m above 10000.
The C time limit is 60 s. A solve past that limit is marked timeout_c.
The manifest keeps that problem.

Skipped problems:

- n_plus_m: 31
- nnz: 1
- reader_n: 0
- reader_m: 1
- data: 0

Each pair uses defaults, eps_abs and eps_rel of 1e-6, or polishing 1.
The comparison is status, iteration count, x, y and the objective, at 0 ULP.
Seconds in the result file are information only.
The solvers do not add r. The objective is 0.5 x'Px + q'x.

The pairs are in `reference/parity/real_data.json`.

| Problem | Variant | n | m | nnz | C status | C iter | Rust status | Rust iter | Equal | ULP |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AUG3D | defaults | 3873 | 4873 | 13092 | 1 | 25 | 1 | 25 | true | 0 |
| AUG3D | tolerances | 3873 | 4873 | 13092 | 1 | 50 | 1 | 50 | true | 0 |
| AUG3D | polish | 3873 | 4873 | 13092 | 1 | 25 | 1 | 25 | true | 0 |
| AUG3DC | defaults | 3873 | 4873 | 14292 | 1 | 25 | 1 | 25 | true | 0 |
| AUG3DC | tolerances | 3873 | 4873 | 14292 | 1 | 50 | 1 | 50 | true | 0 |
| AUG3DC | polish | 3873 | 4873 | 14292 | 1 | 25 | 1 | 25 | true | 0 |
| AUG3DCQP | defaults | 3873 | 4873 | 14292 | 1 | 75 | 1 | 75 | true | 0 |
| AUG3DCQP | tolerances | 3873 | 4873 | 14292 | 1 | 100 | 1 | 100 | true | 0 |
| AUG3DCQP | polish | 3873 | 4873 | 14292 | 1 | 75 | 1 | 75 | true | 0 |
| AUG3DQP | defaults | 3873 | 4873 | 13092 | 1 | 75 | 1 | 75 | true | 0 |
| AUG3DQP | tolerances | 3873 | 4873 | 13092 | 1 | 100 | 1 | 100 | true | 0 |
| AUG3DQP | polish | 3873 | 4873 | 13092 | 1 | 75 | 1 | 75 | true | 0 |
| CONT-050 | defaults | 2597 | 4998 | 17199 | 1 | 25 | 1 | 25 | true | 0 |
| CONT-050 | tolerances | 2597 | 4998 | 17199 | 1 | 1775 | 1 | 1775 | true | 0 |
| CONT-050 | polish | 2597 | 4998 | 17199 | 1 | 25 | 1 | 25 | true | 0 |
| CVXQP1_M | defaults | 1000 | 1500 | 6482 | 1 | 350 | 1 | 350 | true | 0 |
| CVXQP1_M | tolerances | 1000 | 1500 | 6482 | 1 | 625 | 1 | 625 | true | 0 |
| CVXQP1_M | polish | 1000 | 1500 | 6482 | 1 | 350 | 1 | 350 | true | 0 |
| CVXQP1_S | defaults | 100 | 150 | 634 | 1 | 225 | 1 | 225 | true | 0 |
| CVXQP1_S | tolerances | 100 | 150 | 634 | 1 | 425 | 1 | 425 | true | 0 |
| CVXQP1_S | polish | 100 | 150 | 634 | 1 | 225 | 1 | 225 | true | 0 |
| CVXQP2_M | defaults | 1000 | 1250 | 5733 | 1 | 125 | 1 | 125 | true | 0 |
| CVXQP2_M | tolerances | 1000 | 1250 | 5733 | 1 | 175 | 1 | 175 | true | 0 |
| CVXQP2_M | polish | 1000 | 1250 | 5733 | 1 | 125 | 1 | 125 | true | 0 |
| CVXQP2_S | defaults | 100 | 125 | 560 | 1 | 75 | 1 | 75 | true | 0 |
| CVXQP2_S | tolerances | 100 | 125 | 560 | 1 | 75 | 1 | 75 | true | 0 |
| CVXQP2_S | polish | 100 | 125 | 560 | 1 | 75 | 1 | 75 | true | 0 |
| CVXQP3_M | defaults | 1000 | 1750 | 7231 | 1 | 700 | 1 | 700 | true | 0 |
| CVXQP3_M | tolerances | 1000 | 1750 | 7231 | 1 | 3000 | 1 | 3000 | true | 0 |
| CVXQP3_M | polish | 1000 | 1750 | 7231 | 1 | 700 | 1 | 700 | true | 0 |
| CVXQP3_S | defaults | 100 | 175 | 708 | 1 | 75 | 1 | 75 | true | 0 |
| CVXQP3_S | tolerances | 100 | 175 | 708 | 1 | 100 | 1 | 100 | true | 0 |
| CVXQP3_S | polish | 100 | 175 | 708 | 1 | 75 | 1 | 75 | true | 0 |
| DPKLO1 | defaults | 133 | 210 | 1785 | 1 | 50 | 1 | 50 | true | 0 |
| DPKLO1 | tolerances | 133 | 210 | 1785 | 1 | 50 | 1 | 50 | true | 0 |
| DPKLO1 | polish | 133 | 210 | 1785 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL1 | defaults | 85 | 86 | 3728 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL1 | tolerances | 85 | 86 | 3728 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL1 | polish | 85 | 86 | 3728 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL2 | defaults | 96 | 97 | 4700 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL2 | tolerances | 96 | 97 | 4700 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL2 | polish | 96 | 97 | 4700 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL3 | defaults | 111 | 112 | 6330 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL3 | tolerances | 111 | 112 | 6330 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL3 | polish | 111 | 112 | 6330 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL4 | defaults | 75 | 76 | 2949 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL4 | tolerances | 75 | 76 | 2949 | 1 | 50 | 1 | 50 | true | 0 |
| DUAL4 | polish | 75 | 76 | 2949 | 1 | 50 | 1 | 50 | true | 0 |
| DUALC1 | defaults | 9 | 224 | 1989 | 1 | 400 | 1 | 400 | true | 0 |
| DUALC1 | tolerances | 9 | 224 | 1989 | 1 | 700 | 1 | 700 | true | 0 |
| DUALC1 | polish | 9 | 224 | 1989 | 1 | 400 | 1 | 400 | true | 0 |
| DUALC2 | defaults | 7 | 236 | 1638 | 1 | 200 | 1 | 200 | true | 0 |
| DUALC2 | tolerances | 7 | 236 | 1638 | 1 | 275 | 1 | 275 | true | 0 |
| DUALC2 | polish | 7 | 236 | 1638 | 1 | 200 | 1 | 200 | true | 0 |
| DUALC5 | defaults | 8 | 286 | 2268 | 1 | 50 | 1 | 50 | true | 0 |
| DUALC5 | tolerances | 8 | 286 | 2268 | 1 | 75 | 1 | 75 | true | 0 |
| DUALC5 | polish | 8 | 286 | 2268 | 1 | 50 | 1 | 50 | true | 0 |
| DUALC8 | defaults | 8 | 511 | 4068 | 1 | 75 | 1 | 75 | true | 0 |
| DUALC8 | tolerances | 8 | 511 | 4068 | 1 | 75 | 1 | 75 | true | 0 |
| DUALC8 | polish | 8 | 511 | 4068 | 1 | 75 | 1 | 75 | true | 0 |
| GENHS28 | defaults | 10 | 18 | 53 | 1 | 25 | 1 | 25 | true | 0 |
| GENHS28 | tolerances | 10 | 18 | 53 | 1 | 50 | 1 | 50 | true | 0 |
| GENHS28 | polish | 10 | 18 | 53 | 1 | 25 | 1 | 25 | true | 0 |
| GOULDQP2 | defaults | 699 | 1048 | 2443 | 1 | 25 | 1 | 25 | true | 0 |
| GOULDQP2 | tolerances | 699 | 1048 | 2443 | 1 | 2175 | 1 | 2175 | true | 0 |
| GOULDQP2 | polish | 699 | 1048 | 2443 | 1 | 25 | 1 | 25 | true | 0 |
| GOULDQP3 | defaults | 699 | 1048 | 3141 | 1 | 25 | 1 | 25 | true | 0 |
| GOULDQP3 | tolerances | 699 | 1048 | 3141 | 1 | 50 | 1 | 50 | true | 0 |
| GOULDQP3 | polish | 699 | 1048 | 3141 | 1 | 25 | 1 | 25 | true | 0 |
| HS118 | defaults | 15 | 32 | 69 | 1 | 100 | 1 | 100 | true | 0 |
| HS118 | tolerances | 15 | 32 | 69 | 1 | 675 | 1 | 675 | true | 0 |
| HS118 | polish | 15 | 32 | 69 | 1 | 100 | 1 | 100 | true | 0 |
| HS21 | defaults | 2 | 3 | 6 | 1 | 50 | 1 | 50 | true | 0 |
| HS21 | tolerances | 2 | 3 | 6 | 1 | 75 | 1 | 75 | true | 0 |
| HS21 | polish | 2 | 3 | 6 | 1 | 50 | 1 | 50 | true | 0 |
| HS268 | defaults | 5 | 10 | 45 | 1 | 75 | 1 | 75 | true | 0 |
| HS268 | tolerances | 5 | 10 | 45 | 1 | 250 | 1 | 250 | true | 0 |
| HS268 | polish | 5 | 10 | 45 | 1 | 75 | 1 | 75 | true | 0 |
| HS35 | defaults | 3 | 4 | 11 | 1 | 25 | 1 | 25 | true | 0 |
| HS35 | tolerances | 3 | 4 | 11 | 1 | 50 | 1 | 50 | true | 0 |
| HS35 | polish | 3 | 4 | 11 | 1 | 25 | 1 | 25 | true | 0 |
| HS35MOD | defaults | 3 | 4 | 11 | 1 | 25 | 1 | 25 | true | 0 |
| HS35MOD | tolerances | 3 | 4 | 11 | 1 | 50 | 1 | 50 | true | 0 |
| HS35MOD | polish | 3 | 4 | 11 | 1 | 25 | 1 | 25 | true | 0 |
| HS51 | defaults | 5 | 8 | 19 | 1 | 50 | 1 | 50 | true | 0 |
| HS51 | tolerances | 5 | 8 | 19 | 1 | 50 | 1 | 50 | true | 0 |
| HS51 | polish | 5 | 8 | 19 | 1 | 50 | 1 | 50 | true | 0 |
| HS52 | defaults | 5 | 8 | 19 | 1 | 25 | 1 | 25 | true | 0 |
| HS52 | tolerances | 5 | 8 | 19 | 1 | 50 | 1 | 50 | true | 0 |
| HS52 | polish | 5 | 8 | 19 | 1 | 25 | 1 | 25 | true | 0 |
| HS53 | defaults | 5 | 8 | 19 | 1 | 25 | 1 | 25 | true | 0 |
| HS53 | tolerances | 5 | 8 | 19 | 1 | 25 | 1 | 25 | true | 0 |
| HS53 | polish | 5 | 8 | 19 | 1 | 25 | 1 | 25 | true | 0 |
| HS76 | defaults | 4 | 7 | 20 | 1 | 25 | 1 | 25 | true | 0 |
| HS76 | tolerances | 4 | 7 | 20 | 1 | 50 | 1 | 50 | true | 0 |
| HS76 | polish | 4 | 7 | 20 | 1 | 25 | 1 | 25 | true | 0 |
| KSIP | defaults | 20 | 1021 | 19938 | 1 | 75 | 1 | 75 | true | 0 |
| KSIP | tolerances | 20 | 1021 | 19938 | 7 | 4000 | 7 | 4000 | true | 0 |
| KSIP | polish | 20 | 1021 | 19938 | 1 | 75 | 1 | 75 | true | 0 |
| LASER | defaults | 1002 | 2002 | 7233 | 1 | 75 | 1 | 75 | true | 0 |
| LASER | tolerances | 1002 | 2002 | 7233 | 1 | 125 | 1 | 125 | true | 0 |
| LASER | polish | 1002 | 2002 | 7233 | 1 | 75 | 1 | 75 | true | 0 |
| LOTSCHD | defaults | 12 | 19 | 72 | 1 | 75 | 1 | 75 | true | 0 |
| LOTSCHD | tolerances | 12 | 19 | 72 | 1 | 175 | 1 | 175 | true | 0 |
| LOTSCHD | polish | 12 | 19 | 72 | 1 | 75 | 1 | 75 | true | 0 |
| MOSARQP1 | defaults | 2500 | 3200 | 8467 | 1 | 125 | 1 | 125 | true | 0 |
| MOSARQP1 | tolerances | 2500 | 3200 | 8467 | 1 | 575 | 1 | 575 | true | 0 |
| MOSARQP1 | polish | 2500 | 3200 | 8467 | 1 | 125 | 1 | 125 | true | 0 |
| MOSARQP2 | defaults | 900 | 1500 | 4775 | 1 | 75 | 1 | 75 | true | 0 |
| MOSARQP2 | tolerances | 900 | 1500 | 4775 | 1 | 225 | 1 | 225 | true | 0 |
| MOSARQP2 | polish | 900 | 1500 | 4775 | 1 | 75 | 1 | 75 | true | 0 |
| PRIMAL1 | defaults | 325 | 410 | 6464 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL1 | tolerances | 325 | 410 | 6464 | 1 | 75 | 1 | 75 | true | 0 |
| PRIMAL1 | polish | 325 | 410 | 6464 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL2 | defaults | 649 | 745 | 9339 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL2 | tolerances | 649 | 745 | 9339 | 1 | 50 | 1 | 50 | true | 0 |
| PRIMAL2 | polish | 649 | 745 | 9339 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL3 | defaults | 745 | 856 | 23036 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL3 | tolerances | 745 | 856 | 23036 | 1 | 75 | 1 | 75 | true | 0 |
| PRIMAL3 | polish | 745 | 856 | 23036 | 1 | 25 | 1 | 25 | true | 0 |
| PRIMAL4 | defaults | 1489 | 1564 | 19008 | 1 | 50 | 1 | 50 | true | 0 |
| PRIMAL4 | tolerances | 1489 | 1564 | 19008 | 1 | 125 | 1 | 125 | true | 0 |
| PRIMAL4 | polish | 1489 | 1564 | 19008 | 1 | 50 | 1 | 50 | true | 0 |
| PRIMALC1 | defaults | 230 | 239 | 2529 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC1 | tolerances | 230 | 239 | 2529 | 5 | 525 | 5 | 525 | true | 0 |
| PRIMALC1 | polish | 230 | 239 | 2529 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC2 | defaults | 231 | 238 | 2078 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC2 | tolerances | 231 | 238 | 2078 | 5 | 450 | 5 | 450 | true | 0 |
| PRIMALC2 | polish | 231 | 238 | 2078 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC5 | defaults | 287 | 295 | 2869 | 5 | 75 | 5 | 75 | true | 0 |
| PRIMALC5 | tolerances | 287 | 295 | 2869 | 5 | 75 | 5 | 75 | true | 0 |
| PRIMALC5 | polish | 287 | 295 | 2869 | 5 | 75 | 5 | 75 | true | 0 |
| PRIMALC8 | defaults | 520 | 528 | 5199 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC8 | tolerances | 520 | 528 | 5199 | 7 | 4000 | 7 | 4000 | true | 0 |
| PRIMALC8 | polish | 520 | 528 | 5199 | 7 | 4000 | 7 | 4000 | true | 0 |
| Q25FV47 | defaults | 1571 | 2391 | 71470 | 1 | 2500 | 1 | 2500 | true | 0 |
| Q25FV47 | tolerances | 1571 | 2391 | 71470 | 7 | 4000 | 7 | 4000 | true | 0 |
| Q25FV47 | polish | 1571 | 2391 | 71470 | 1 | 2500 | 1 | 2500 | true | 0 |
| QADLITTL | defaults | 97 | 153 | 567 | 1 | 1150 | 1 | 1150 | true | 0 |
| QADLITTL | tolerances | 97 | 153 | 567 | 1 | 2300 | 1 | 2300 | true | 0 |
| QADLITTL | polish | 97 | 153 | 567 | 1 | 1150 | 1 | 1150 | true | 0 |
| QAFIRO | defaults | 32 | 59 | 121 | 1 | 150 | 1 | 150 | true | 0 |
| QAFIRO | tolerances | 32 | 59 | 121 | 1 | 200 | 1 | 200 | true | 0 |
| QAFIRO | polish | 32 | 59 | 121 | 1 | 150 | 1 | 150 | true | 0 |
| QBANDM | defaults | 472 | 777 | 3007 | 1 | 600 | 1 | 600 | true | 0 |
| QBANDM | tolerances | 472 | 777 | 3007 | 7 | 4000 | 7 | 4000 | true | 0 |
| QBANDM | polish | 472 | 777 | 3007 | 1 | 600 | 1 | 600 | true | 0 |
| QBEACONF | defaults | 262 | 435 | 3664 | 1 | 325 | 1 | 325 | true | 0 |
| QBEACONF | tolerances | 262 | 435 | 3664 | 1 | 3450 | 1 | 3450 | true | 0 |
| QBEACONF | polish | 262 | 435 | 3664 | 1 | 325 | 1 | 325 | true | 0 |
| QBORE3D | defaults | 315 | 548 | 1822 | 7 | 4000 | 7 | 4000 | true | 0 |
| QBORE3D | tolerances | 315 | 548 | 1822 | 7 | 4000 | 7 | 4000 | true | 0 |
| QBORE3D | polish | 315 | 548 | 1822 | 7 | 4000 | 7 | 4000 | true | 0 |
| QBRANDY | defaults | 249 | 469 | 2462 | 1 | 1100 | 1 | 1100 | true | 0 |
| QBRANDY | tolerances | 249 | 469 | 2462 | 7 | 4000 | 7 | 4000 | true | 0 |
| QBRANDY | polish | 249 | 469 | 2462 | 1 | 1100 | 1 | 1100 | true | 0 |
| QCAPRI | defaults | 353 | 624 | 3014 | 7 | 4000 | 7 | 4000 | true | 0 |
| QCAPRI | tolerances | 353 | 624 | 3014 | 7 | 4000 | 7 | 4000 | true | 0 |
| QCAPRI | polish | 353 | 624 | 3014 | 7 | 4000 | 7 | 4000 | true | 0 |
| QE226 | defaults | 282 | 505 | 3824 | 1 | 3000 | 1 | 3000 | true | 0 |
| QE226 | tolerances | 282 | 505 | 3824 | 7 | 4000 | 7 | 4000 | true | 0 |
| QE226 | polish | 282 | 505 | 3824 | 1 | 3000 | 1 | 3000 | true | 0 |
| QETAMACR | defaults | 688 | 1088 | 7544 | 1 | 1825 | 1 | 1825 | true | 0 |
| QETAMACR | tolerances | 688 | 1088 | 7544 | 7 | 4000 | 7 | 4000 | true | 0 |
| QETAMACR | polish | 688 | 1088 | 7544 | 1 | 1825 | 1 | 1825 | true | 0 |
| QFFFFF80 | defaults | 854 | 1378 | 8997 | 7 | 4000 | 7 | 4000 | true | 0 |
| QFFFFF80 | tolerances | 854 | 1378 | 8997 | 7 | 4000 | 7 | 4000 | true | 0 |
| QFFFFF80 | polish | 854 | 1378 | 8997 | 7 | 4000 | 7 | 4000 | true | 0 |
| QFORPLAN | defaults | 421 | 582 | 5566 | 1 | 150 | 1 | 150 | true | 0 |
| QFORPLAN | tolerances | 421 | 582 | 5566 | 7 | 4000 | 7 | 4000 | true | 0 |
| QFORPLAN | polish | 421 | 582 | 5566 | 1 | 150 | 1 | 150 | true | 0 |
| QGFRDXPN | defaults | 1092 | 1708 | 3631 | 2 | 4000 | 2 | 4000 | true | 0 |
| QGFRDXPN | tolerances | 1092 | 1708 | 3631 | 7 | 4000 | 7 | 4000 | true | 0 |
| QGFRDXPN | polish | 1092 | 1708 | 3631 | 2 | 4000 | 2 | 4000 | true | 0 |
| QGROW15 | defaults | 645 | 945 | 6765 | 1 | 1350 | 1 | 1350 | true | 0 |
| QGROW15 | tolerances | 645 | 945 | 6765 | 7 | 4000 | 7 | 4000 | true | 0 |
| QGROW15 | polish | 645 | 945 | 6765 | 1 | 1350 | 1 | 1350 | true | 0 |
| QGROW22 | defaults | 946 | 1386 | 10050 | 1 | 575 | 1 | 575 | true | 0 |
| QGROW22 | tolerances | 946 | 1386 | 10050 | 7 | 4000 | 7 | 4000 | true | 0 |
| QGROW22 | polish | 946 | 1386 | 10050 | 1 | 575 | 1 | 575 | true | 0 |
| QGROW7 | defaults | 301 | 441 | 3270 | 1 | 675 | 1 | 675 | true | 0 |
| QGROW7 | tolerances | 301 | 441 | 3270 | 7 | 4000 | 7 | 4000 | true | 0 |
| QGROW7 | polish | 301 | 441 | 3270 | 1 | 675 | 1 | 675 | true | 0 |
| QISRAEL | defaults | 142 | 316 | 3109 | 1 | 725 | 1 | 725 | true | 0 |
| QISRAEL | tolerances | 142 | 316 | 3109 | 7 | 4000 | 7 | 4000 | true | 0 |
| QISRAEL | polish | 142 | 316 | 3109 | 1 | 725 | 1 | 725 | true | 0 |
| QPCBLEND | defaults | 83 | 157 | 657 | 1 | 100 | 1 | 100 | true | 0 |
| QPCBLEND | tolerances | 83 | 157 | 657 | 1 | 1950 | 1 | 1950 | true | 0 |
| QPCBLEND | polish | 83 | 157 | 657 | 1 | 100 | 1 | 100 | true | 0 |
| QPCBOEI1 | defaults | 384 | 735 | 4253 | 1 | 1775 | 1 | 1775 | true | 0 |
| QPCBOEI1 | tolerances | 384 | 735 | 4253 | 7 | 4000 | 7 | 4000 | true | 0 |
| QPCBOEI1 | polish | 384 | 735 | 4253 | 1 | 1775 | 1 | 1775 | true | 0 |
| QPCBOEI2 | defaults | 143 | 309 | 1482 | 1 | 775 | 1 | 775 | true | 0 |
| QPCBOEI2 | tolerances | 143 | 309 | 1482 | 7 | 4000 | 7 | 4000 | true | 0 |
| QPCBOEI2 | polish | 143 | 309 | 1482 | 1 | 775 | 1 | 775 | true | 0 |
| QPCSTAIR | defaults | 467 | 823 | 4790 | 1 | 2675 | 1 | 2675 | true | 0 |
| QPCSTAIR | tolerances | 467 | 823 | 4790 | 2 | 4000 | 2 | 4000 | true | 0 |
| QPCSTAIR | polish | 467 | 823 | 4790 | 1 | 2675 | 1 | 2675 | true | 0 |
| QPILOTNO | defaults | 2172 | 3147 | 15714 | 1 | 1550 | 1 | 1550 | true | 0 |
| QPILOTNO | tolerances | 2172 | 3147 | 15714 | 7 | 4000 | 7 | 4000 | true | 0 |
| QPILOTNO | polish | 2172 | 3147 | 15714 | 1 | 1550 | 1 | 1550 | true | 0 |
| QPTEST | defaults | 2 | 4 | 9 | 1 | 50 | 1 | 50 | true | 0 |
| QPTEST | tolerances | 2 | 4 | 9 | 1 | 75 | 1 | 75 | true | 0 |
| QPTEST | polish | 2 | 4 | 9 | 1 | 50 | 1 | 50 | true | 0 |
| QRECIPE | defaults | 180 | 271 | 893 | 1 | 75 | 1 | 75 | true | 0 |
| QRECIPE | tolerances | 180 | 271 | 893 | 1 | 300 | 1 | 300 | true | 0 |
| QRECIPE | polish | 180 | 271 | 893 | 1 | 75 | 1 | 75 | true | 0 |
| QSC205 | defaults | 203 | 408 | 775 | 1 | 100 | 1 | 100 | true | 0 |
| QSC205 | tolerances | 203 | 408 | 775 | 1 | 200 | 1 | 200 | true | 0 |
| QSC205 | polish | 203 | 408 | 775 | 1 | 100 | 1 | 100 | true | 0 |
| QSCAGR25 | defaults | 500 | 971 | 2182 | 1 | 1525 | 1 | 1525 | true | 0 |
| QSCAGR25 | tolerances | 500 | 971 | 2182 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCAGR25 | polish | 500 | 971 | 2182 | 1 | 1525 | 1 | 1525 | true | 0 |
| QSCAGR7 | defaults | 140 | 269 | 585 | 1 | 525 | 1 | 525 | true | 0 |
| QSCAGR7 | tolerances | 140 | 269 | 585 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCAGR7 | polish | 140 | 269 | 585 | 1 | 525 | 1 | 525 | true | 0 |
| QSCFXM1 | defaults | 457 | 787 | 3779 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM1 | tolerances | 457 | 787 | 3779 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM1 | polish | 457 | 787 | 3779 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM2 | defaults | 914 | 1574 | 7228 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM2 | tolerances | 914 | 1574 | 7228 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM2 | polish | 914 | 1574 | 7228 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM3 | defaults | 1371 | 2361 | 10369 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM3 | tolerances | 1371 | 2361 | 10369 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCFXM3 | polish | 1371 | 2361 | 10369 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCORPIO | defaults | 358 | 746 | 1824 | 1 | 600 | 1 | 600 | true | 0 |
| QSCORPIO | tolerances | 358 | 746 | 1824 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCORPIO | polish | 358 | 746 | 1824 | 1 | 600 | 1 | 600 | true | 0 |
| QSCRS8 | defaults | 1169 | 1659 | 4472 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCRS8 | tolerances | 1169 | 1659 | 4472 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCRS8 | polish | 1169 | 1659 | 4472 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCSD1 | defaults | 760 | 837 | 3893 | 1 | 1025 | 1 | 1025 | true | 0 |
| QSCSD1 | tolerances | 760 | 837 | 3893 | 1 | 1575 | 1 | 1575 | true | 0 |
| QSCSD1 | polish | 760 | 837 | 3893 | 1 | 1025 | 1 | 1025 | true | 0 |
| QSCSD6 | defaults | 1350 | 1497 | 7070 | 1 | 775 | 1 | 775 | true | 0 |
| QSCSD6 | tolerances | 1350 | 1497 | 7070 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCSD6 | polish | 1350 | 1497 | 7070 | 1 | 775 | 1 | 775 | true | 0 |
| QSCSD8 | defaults | 2750 | 3147 | 13844 | 1 | 375 | 1 | 375 | true | 0 |
| QSCSD8 | tolerances | 2750 | 3147 | 13844 | 1 | 1550 | 1 | 1550 | true | 0 |
| QSCSD8 | polish | 2750 | 3147 | 13844 | 1 | 375 | 1 | 375 | true | 0 |
| QSCTAP1 | defaults | 480 | 780 | 2325 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSCTAP1 | tolerances | 480 | 780 | 2325 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCTAP1 | polish | 480 | 780 | 2325 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSCTAP2 | defaults | 1880 | 2970 | 9371 | 1 | 1050 | 1 | 1050 | true | 0 |
| QSCTAP2 | tolerances | 1880 | 2970 | 9371 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCTAP2 | polish | 1880 | 2970 | 9371 | 1 | 1050 | 1 | 1050 | true | 0 |
| QSCTAP3 | defaults | 2480 | 3960 | 12401 | 1 | 325 | 1 | 325 | true | 0 |
| QSCTAP3 | tolerances | 2480 | 3960 | 12401 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSCTAP3 | polish | 2480 | 3960 | 12401 | 1 | 325 | 1 | 325 | true | 0 |
| QSEBA | defaults | 1028 | 1543 | 6026 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSEBA | tolerances | 1028 | 1543 | 6026 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSEBA | polish | 1028 | 1543 | 6026 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHARE1B | defaults | 225 | 342 | 1415 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHARE1B | tolerances | 225 | 342 | 1415 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHARE1B | polish | 225 | 342 | 1415 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHARE2B | defaults | 79 | 175 | 828 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSHARE2B | tolerances | 79 | 175 | 828 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHARE2B | polish | 79 | 175 | 828 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSHELL | defaults | 1775 | 2311 | 40121 | 1 | 100 | 1 | 100 | true | 0 |
| QSHELL | tolerances | 1775 | 2311 | 40121 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSHELL | polish | 1775 | 2311 | 40121 | 1 | 100 | 1 | 100 | true | 0 |
| QSHIP04L | defaults | 2118 | 2520 | 8506 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP04L | tolerances | 2118 | 2520 | 8506 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHIP04L | polish | 2118 | 2520 | 8506 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP04S | defaults | 1458 | 1860 | 5866 | 1 | 150 | 1 | 150 | true | 0 |
| QSHIP04S | tolerances | 1458 | 1860 | 5866 | 1 | 2550 | 1 | 2550 | true | 0 |
| QSHIP04S | polish | 1458 | 1860 | 5866 | 1 | 150 | 1 | 150 | true | 0 |
| QSHIP08L | defaults | 4283 | 5061 | 52050 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP08L | tolerances | 4283 | 5061 | 52050 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSHIP08L | polish | 4283 | 5061 | 52050 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP08S | defaults | 2387 | 3165 | 21178 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP08S | tolerances | 2387 | 3165 | 21178 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSHIP08S | polish | 2387 | 3165 | 21178 | 1 | 125 | 1 | 125 | true | 0 |
| QSHIP12L | defaults | 5427 | 6578 | 83825 | 1 | 575 | 1 | 575 | true | 0 |
| QSHIP12L | tolerances | 5427 | 6578 | 83825 | 1 | 2725 | 1 | 2725 | true | 0 |
| QSHIP12L | polish | 5427 | 6578 | 83825 | 1 | 575 | 1 | 575 | true | 0 |
| QSHIP12S | defaults | 2763 | 3914 | 28344 | 1 | 600 | 1 | 600 | true | 0 |
| QSHIP12S | tolerances | 2763 | 3914 | 28344 | 1 | 2050 | 1 | 2050 | true | 0 |
| QSHIP12S | polish | 2763 | 3914 | 28344 | 1 | 600 | 1 | 600 | true | 0 |
| QSIERRA | defaults | 2036 | 3263 | 9521 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSIERRA | tolerances | 2036 | 3263 | 9521 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSIERRA | polish | 2036 | 3263 | 9521 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSTAIR | defaults | 467 | 823 | 5341 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSTAIR | tolerances | 467 | 823 | 5341 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSTAIR | polish | 467 | 823 | 5341 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSTANDAT | defaults | 1075 | 1434 | 4910 | 2 | 4000 | 2 | 4000 | true | 0 |
| QSTANDAT | tolerances | 1075 | 1434 | 4910 | 7 | 4000 | 7 | 4000 | true | 0 |
| QSTANDAT | polish | 1075 | 1434 | 4910 | 2 | 4000 | 2 | 4000 | true | 0 |
| S268 | defaults | 5 | 10 | 45 | 1 | 75 | 1 | 75 | true | 0 |
| S268 | tolerances | 5 | 10 | 45 | 1 | 250 | 1 | 250 | true | 0 |
| S268 | polish | 5 | 10 | 45 | 1 | 75 | 1 | 75 | true | 0 |
| STADAT1 | defaults | 2001 | 6000 | 13998 | 2 | 4000 | 2 | 4000 | true | 0 |
| STADAT1 | tolerances | 2001 | 6000 | 13998 | 7 | 4000 | 7 | 4000 | true | 0 |
| STADAT1 | polish | 2001 | 6000 | 13998 | 2 | 4000 | 2 | 4000 | true | 0 |
| STADAT2 | defaults | 2001 | 6000 | 13998 | 7 | 4000 | 7 | 4000 | true | 0 |
| STADAT2 | tolerances | 2001 | 6000 | 13998 | 7 | 4000 | 7 | 4000 | true | 0 |
| STADAT2 | polish | 2001 | 6000 | 13998 | 7 | 4000 | 7 | 4000 | true | 0 |
| STCQP1 | defaults | 4097 | 6149 | 44038 | 1 | 50 | 1 | 50 | true | 0 |
| STCQP1 | tolerances | 4097 | 6149 | 44038 | 1 | 75 | 1 | 75 | true | 0 |
| STCQP1 | polish | 4097 | 6149 | 44038 | 1 | 50 | 1 | 50 | true | 0 |
| STCQP2 | defaults | 4097 | 6149 | 44038 | 1 | 50 | 1 | 50 | true | 0 |
| STCQP2 | tolerances | 4097 | 6149 | 44038 | 1 | 75 | 1 | 75 | true | 0 |
| STCQP2 | polish | 4097 | 6149 | 44038 | 1 | 50 | 1 | 50 | true | 0 |
| TAME | defaults | 2 | 3 | 7 | 1 | 25 | 1 | 25 | true | 0 |
| TAME | tolerances | 2 | 3 | 7 | 1 | 50 | 1 | 50 | true | 0 |
| TAME | polish | 2 | 3 | 7 | 1 | 25 | 1 | 25 | true | 0 |
| VALUES | defaults | 202 | 203 | 4226 | 1 | 75 | 1 | 75 | true | 0 |
| VALUES | tolerances | 202 | 203 | 4226 | 1 | 975 | 1 | 975 | true | 0 |
| VALUES | polish | 202 | 203 | 4226 | none | none | none | none | false | 0 |
| YAO | defaults | 2002 | 4002 | 10004 | 2 | 4000 | 2 | 4000 | true | 0 |
| YAO | tolerances | 2002 | 4002 | 10004 | 7 | 4000 | 7 | 4000 | true | 0 |
| YAO | polish | 2002 | 4002 | 10004 | 2 | 4000 | 2 | 4000 | true | 0 |
| ZECEVIC2 | defaults | 2 | 4 | 7 | 1 | 50 | 1 | 50 | true | 0 |
| ZECEVIC2 | tolerances | 2 | 4 | 7 | 1 | 100 | 1 | 100 | true | 0 |
| ZECEVIC2 | polish | 2 | 4 | 7 | 1 | 50 | 1 | 50 | true | 0 |

Differing pairs:

- VALUES polish: first field driver. The C driver exits with status 1 and prints "Solver run failed.", so it writes no output. Rust stops in the polish step with "Polish linear system returned C code 4" after a factorization with 198 positive pivots and C code -2. The same data solves with polishing off in the defaults and tolerances variants, and both programs agree bit for bit there. The 395 generated cases never reach this error path. The frozen C build prints no message, so the C code is not recorded.
