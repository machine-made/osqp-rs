# Port contract

## AMD ordering

AMD 2.4.6 uses signed 64-bit indices. All counts have no units. Matrix
values are ignored. `amd::order(&CscMatrix, AmdControl)` requires a square
matrix and returns the permutation and all 20 C Info entries. Empty input
returns status 0 and an empty permutation. `Pattern::new` also accepts
unsorted columns and duplicate entries for the raw pattern routines.

`valid` checks dimensions, pointer bounds, and row ranges; its success code
is 0 for sorted columns or 1 for jumbled columns. C code -2 becomes a typed
invalid-input error. Size overflow (C code -1) becomes a typed size error.
Allocator exhaustion has no Rust counterpart. Nonfinite controls are
rejected because the C float-to-integer conversion has no defined result.
For finite controls whose derived threshold exceeds the signed index
range, Rust saturates that conversion before the clamp to n. C has no
defined result there; no C parity is claimed for that extension.

`preprocess` returns the sorted transpose with duplicates removed, plus
the C W and Flag arrays. Its row array retains the zero-filled spare tail.
`aat` takes a sorted pattern and returns Len, Tp, the symmetric off-diagonal
entry count, and Info. `one` builds the symmetric lists in C insertion
order and calls `two`; it returns P, Pinv, Len, S, and Info. `two` starts
with sorted symmetric lists and returns all ten integer work arrays and
Info. Both require a nonempty sorted pattern and checked workspace sizes.
An index outside a checked array returns an invalid-input error.
A count that does not fit returns a size error.
The private `clear_flag` helper is tested through `two` and at its limit.

`postorder` takes a forest with parent -1 for a root, nonnegative pivot
counts, and front sizes. Active nodes must have active parents. It returns
the node-to-rank map, child and sibling lists, and stack. `post_tree` takes
a validated forest and visits each root in input order; it returns the
same arrays and the final rank. Invalid indices, cycles, array sizes, and
negative front sizes return typed errors before traversal.

`defaults` returns five controls: dense threshold 10 at index 0,
aggressive absorption 1 at index 1, and reserved zeros at indices 2 to 4.
`AmdControl` carries the threshold and the absorption switch.

Info indices follow `amd.h`: status 0, n 1, stored entries 2, symmetry 3,
diagonal entries 4, entries in A+A' 5, dense nodes 6, C memory bytes 7,
garbage collections 8, L entries 9, divisions 10, LDL multiply/subtract
pairs 11, LU multiply/subtract pairs 12, and largest front 13. Indices
14 to 19 keep -1. C memory statistics describe the C workspace layout.
Every integer is exact. Every double has the C bits at -O0 and -O2;
NaNs compare as a class. The measured compiler spread is zero. The
per-output rules are in `reference/tolerances.json`. No timing or solver
convergence claim follows from these leaf routines.

The pinned C implementation does not guarantee the same permutation for
A and A'. Its insertion order can change a tie break. The frozen
`reference/amd/transpose_counterexample.json` proves this at both build
levels, including the default controls. The AMD properties therefore do
not claim that A and A' give the same permutation; the port matches C in
both orientations.

This contract follows OSQP 1.0.0 in `vendor/osqp`. The oracle uses double
precision, 64-bit signed indices, and the builtin algebra with the direct
linear system solver. The Rust storage uses `f64`, `i64` for setting and
status codes, and checked `usize` offsets for owned arrays.

The problem is `min 0.5 x' P x + q' x`, subject to `l <= A x <= u`.
The caller selects physical units. P and q have cost units divided by the
appropriate powers of x; A x, l and u have constraint units. y has cost
units divided by constraint units. Residuals use the corresponding primal
and dual units. Counts, flags, alpha, and relative tolerances have no units.
Bounds use +/-1e30 for open limits. Stored zeros, signed zero, and finite
subnormal values are kept. Nonfinite input is rejected, as in the driver.

Results must be bit-equal to the frozen goldens: the same operations in the
same order. `reference/spread.json` measures zero spread between -O0 and -O2
for 395 cases. The direct solve path, polishing, updates, and starts match
724 cases at both build levels and 66 setup rejections. Each level compares
362 cases and 33 setup rejections. Calls include both solves and every call
record. Every compared floating field has zero ULP deviation. No frozen
case is out of scope. `reference/solver/parity.json` records the results and
input hashes. The per-field rules are in
`reference/tolerances.json`. A rule changes only with a new measurement.
Codegen, derivatives, GPU backends, timing, and interrupts are out of scope.

## Data and errors

`CscMatrix::new(rows, cols, col_ptr, row_idx, values, triangle)` owns a
compressed sparse column matrix. There are cols+1 pointers, starting at
zero and ending at the stored entry count. Pointers are monotone. Row
indices are in range and strictly increasing within each column. P is
square and upper triangular. Triplet conversion preserves the value bits
and stored zeros. Empty A and empty columns are valid; n must be positive.

`Problem::new(p, q, a, l, u)` checks P shape n by n, A shape m by n,
q length n, bounds length m, and l <= u. It does not prove convexity.

`Problem::from_entries(p, q, a, l, u)` is not in C. It builds the same problem
from plain data. Entries can have any order, and entries at one place are added
in the given order. P can hold either triangle or both; two unequal values for
one pair are rejected. A lower bound of minus infinity and an upper bound of plus
infinity are stored as -1e30 and 1e30. `CscMatrix::from_entries` builds one
matrix by the same rules, and `Solver::update_bounds` reads infinite bounds the
same way. `Problem::new` and `update_data_vec` still reject infinite values.

`Problem::measure(x, y) -> Result<Accuracy, Error>` is not in C. It measures an
answer from any solver on the original problem and shares no code with the solve.
`primal` is the largest distance of an entry of Ax to its bounds, `dual` is the
largest entry of |Px + q + A'y|, `gap` is |x'Px + q'x + u'max(y, 0) + l'min(y, 0)|,
and `stray` is the largest multiplier of a missing bound. A bound of 1e26 or more
in size counts as missing, as in the solver. `Accuracy::within(eps_abs, eps_rel)`
compares each one with eps_abs + eps_rel times the largest term in its sum. It is
false when any of these numbers is NaN or infinite. On the frozen cases it is true
for all 252 answers that C calls solved, with the tolerances of the case, and false
for all 14 that stop at the iteration limit. It does not test convexity, and it does
not read infeasibility certificates.

`read_case(path) -> Result<Case, Error>` reads the driver format, including
call lines, and keeps raw settings and bounds for rejected reference cases.
`Case::problem()` and `Settings::new(case.settings.clone())` validate those
inputs separately. The loader checks labels, finite values, entry order,
counts, complete call lines, and unchanged matrix update patterns.

Typed errors distinguish I/O, format, size, column pointers, index-count
overflow, row range, entry order, lower triangle, asymmetry, bounds, nonfinite values,
settings, and status.
Each error states the fault and a corrective action. The bounds error
includes the original diagnostic stem, `Lower bound at index ... is greater
than upper bound`, and the library text `Problem data validation.`.
Original diagnostics below retain their upstream spelling.

Setup, solve, information, solution access, updates, and starts are implemented below.
`Solver` means an initialized workspace. Safe references exclude
missing C pointers. Every slice length and update index must be checked
before the solver reads it. Local matrix/rho return codes must not
be confused with global OSQP error numbers.

## setup

`fn setup(problem: Problem, settings: Settings) -> Result<Solver, SolverError>`

Inputs are owned validated data and settings. Output is a workspace with
status 11, plus allocated solution storage when allocate_solution is 1.
The driver sets verbose to 0; library defaults set it to 1.
Both values are accepted without printing. Every validated setting reaches
setup, including polishing 1. Scaling accepts any nonnegative
pass count. Rho is clamped to [1e-6, 1e6]. Vector rho classifies constraints
after scaling. Scalar rho uses the original input reciprocal for the ADMM
workspace at setup, while the KKT factor uses the clamped value, as in C.
Data and kernel faults are wrapped in `SolverError::Data`; direct solver
faults are wrapped in `SolverError::LinearSystem`. A failed adaptive rho
refactor returns `SolverError::RhoUpdate` with its local backend code.
The initialized information has status 11, iteration 0, and residual and
objective sentinels of 1e30. Matrix roles select upper symmetric P and
full A regardless of the input storage tags, as in the C setup.
`Error::setup_error()` and `SolverError::setup_error()` return the global
C code and text for a setup rejection. Factorization failures map to code 4;
their local backend codes remain available in the typed error.

Source: `osqp_api.c:osqp_setup`, `auxil.c:validate_data`, and
`error.c:OSQP_ERROR_MESSAGE`. C rejects missing P, A or q, n <= 0 or m < 0,
P with the wrong shape, a P entry below the diagonal, A with the wrong
shape, or l > u with code 1, `Problem data validation.`. Diagnostics are:

- `Missing quadratic cost matrix P`
- `Missing constraint matrix A`
- `Missing linear cost vector q`
- `n must be positive and m nonnegative; n = %i, m = %i`
- `P does not have dimension n x n with n = %i`
- `P is not square`
- `P is not upper triangular`
- `A does not have dimension %i x %i`
- `Lower bound at index %d is greater than upper bound: %.4e > %.4e`

Settings faults return code 2, `Solver settings validation.`. Missing
settings print `Missing settings!`. Initialization can return code 3,
`Linear system solver initialization.`, code 4,
`KKT matrix factorization.\nThe problem seems to be non-convex.`, code 5,
`Memory allocation.`, or code 7, `Algebra libraries not loaded.`.
Rust structural errors give more detail than the C pointer interface.

### Settings

`Settings::new(values: SettingsValues) -> Result<Settings, Error>` validates
all fields at setup. The returned settings cannot be changed in place.
`SettingsValues::default()` contains all fields of OSQPSettings.
Source: `osqp_set_default_settings`, `osqp_api_constants.h`, and
`auxil.c:validate_settings`. Integers use i64. Floating fields use f64.
All floating fields must be finite, as required by the reference driver.

| Field | Type | Default | Setup range |
| --- | --- | --- | --- |
| device | i64 | 0 | Not checked by upstream |
| linsys_solver | i64 | 1 | 1 for builtin algebra |
| allocate_solution | i64 | 1 | 0 or 1 |
| verbose | i64 | 1 | 0 or 1 |
| profiler_level | i64 | 0 | 0, 1, or 2 |
| warm_starting | i64 | 1 | 0 or 1 |
| scaling | i64 | 10 | >= 0 |
| polishing | i64 | 0 | 0 or 1 |
| rho | f64 | 0.1 | > 0; later clamped to [1e-6, 1e6] |
| rho_is_vec | i64 | 1 | 0 or 1 |
| sigma | f64 | 1e-6 | > 0 |
| alpha | f64 | 1.6 | 0 < alpha < 2 |
| cg_max_iter | i64 | 20 | > 0 |
| cg_tol_reduction | i64 | 10 | > 0 |
| cg_tol_fraction | f64 | 0.15 | 0 < fraction < 1 |
| cg_precond | i64 | 1 | Not checked by upstream |
| adaptive_rho | i64 | 1 | 0, 1, or 3; 2 needs profiling |
| adaptive_rho_interval | i64 | 50 | >= 0 |
| adaptive_rho_fraction | f64 | 0.4 | > 0 |
| adaptive_rho_tolerance | f64 | 5 | >= 1 |
| max_iter | i64 | 4000 | > 0 |
| eps_abs | f64 | 1e-3 | >= 0 |
| eps_rel | f64 | 1e-3 | >= 0; eps_abs and eps_rel cannot both be 0 |
| eps_prim_inf | f64 | 1e-4 | > 0 |
| eps_dual_inf | f64 | 1e-4 | > 0 |
| scaled_termination | i64 | 0 | 0 or 1 |
| check_termination | i64 | 25 | >= 0; 0 disables checks |
| check_dualgap | i64 | 1 | 0 or 1 |
| time_limit | f64 | 1e10 | > 0; unused with timing off |
| delta | f64 | 1e-6 | > 0 |
| polish_refine_iter | i64 | 3 | >= 0 |

`SolverOptions` is not in C. It holds the settings that change a solve, with Rust
types and the same defaults. `SolverOptions::settings()` applies the checks of
`Settings::new`. `SettingsValues::from(&options)` gives the C form, also for
`update_settings`. It has no field for device, linsys_solver, verbose,
profiler_level, the cg fields, and time_limit, because they do not change a
result of this port. `AdaptiveRho::Off`, `Iterations`, and `KktError` are the
values 0, 1, and 3 of adaptive_rho. `None` as an interval is the value 0.

The matching `Error::Setting { field, reason }` uses these C diagnostics:
`linsys_solver not recognized`; `<field> must be either 0 or 1` for flags
(warm_starting uses `warm_start`); `profiler_level must be either 0, 1 or 2`;
`<field> must be nonnegative` for scaling, adaptive_rho_interval, eps_abs,
eps_rel, check_termination, and polish_refine_iter; `<field> must be positive`
for rho, sigma, cg_max_iter, cg_tol_reduction, adaptive_rho_fraction,
max_iter, eps_prim_inf, eps_dual_inf, time_limit, and delta;
`alpha must be strictly between 0 and 2`;
`cg_tol_fraction must be strictly between 0 and 1`;
`adaptive_rho not a valid choice`;
`adaptive_rho time-based adaptation requires profiling to be enabled`;
`adaptive_rho_tolerance must be >= 1`;
`at least one of eps_abs and eps_rel must be positive`.
The time_limit diagnostic ends with a newline in C.

Adaptive rho codes mean disabled (0), iteration interval (1), time (2),
or KKT error decrease (3). cg_precond codes are none (0) and diagonal (1).
The source checks neither cg_precond nor device. This contract preserves
that behavior. For iteration adaptation, a zero interval selects four times
check_termination, or 100 when periodic termination checks are disabled.
For KKT adaptation, a zero interval selects 1.

The frozen builtin build gives these effects:

| Setting | Effect after validation |
| --- | --- |
| device | Ignored by builtin algebra initialization |
| cg_max_iter | Ignored by the direct solver |
| cg_tol_reduction | Ignored by the direct solver |
| cg_tol_fraction | Ignored by the direct solver |
| cg_precond | Ignored by the direct solver; not validated by C |
| linsys_solver | Only 1 is accepted; selects QDLDL |
| profiler_level | No effect with profiler annotations disabled |
| verbose | No effect with printing disabled; no extra residual evaluations |
| time_limit | No effect with profiling timers disabled |

Delta and polish_refine_iter have no effect when polishing is disabled.

## solve

`fn solve(&mut self) -> Result<Info, SolverError>`

Input is the current workspace. Outputs are Info and the stored solution.
Implemented: Ruiz equilibration and cost normalization, scalar rho and vector rho with
free/equality/inequality constraint types, the direct ADMM loop, residuals,
optional duality gap checks, interval and KKT-error adaptive rho, exact and relaxed termination,
divergence detection, normalized infeasibility certificates, and solution polishing.
`Solver::info()` borrows the current information. Repeated solves retain
the C warm iterates when warm_starting is 1. When it is 0, each solve starts
with x, y, and z zero. The update, warm start, and cold start calls are
specified in the sections below.
The C return code is 0 even when a solver status reports infeasibility,
iteration limit, or nonconvexity. Missing workspace returns code 6,
`Solver workspace not initialized.`. A failed rho update gives local code
1 and prints `Failed rho update`. A polish error returns the polish code
and prints `Failed polishing`. These are not convergence statuses. No
allocation size or residual tolerance is implicit in this call.

Periodic termination checks run only at a nonzero check_termination interval.
At the iteration limit, C still checks exact termination if that iteration
was not checked, then tries tolerances multiplied by 10 before reporting
status 7. Scaled termination uses scaled residuals and certificate tests;
the objective remains in original cost units. KKT adaptation uses the
maximum of the two reported residuals and the signed unscaled duality gap.
It attempts an update only when that value is at most adaptive_rho_fraction
times the KKT error at the last actual rho update. The rho change must
also pass adaptive_rho_tolerance.
A repeated solve differs from C on purpose. Each solve starts from status 11
(unsolved) and status_polish 0. C keeps the previous status_polish, and it keeps
the previous status unless osqp_update_data_vec or osqp_update_data_mat ran in
between. If no exit test is then met before max_iter, C repeats the previous
status, which can be 1 (solved), and polishes the iterate if polishing is on.

`Solver::solve_with` is not in C. It calls a monitor after each iteration except
one in which an exit test ends the solve. A stop gives the same iterate, residuals and
certificates as max_iter set to that iteration. If no strict or relaxed exit test
is met, the status is 8 (time limit) or 10 (interrupted) in place of 7.

The nonconvex exit preserves the C objective sentinel 2143289344. The
upstream OSQP_NAN macro casts an integer to double rather than producing
an IEEE NaN.

One rule differs from C on purpose. When x or y holds a NaN or an infinity after
the last iteration, and neither the strict nor the relaxed tolerance gives a
finite infeasibility certificate, the status is 9 (problem non convex) and no
solution is returned. The C norms skip NaN, so C can report status 1 (solved)
with x = NaN. This was seen only when check_termination is 0.

| Number | Status | Meaning |
| --- | --- | --- |
| 1 | Solved | Meets the requested tolerances |
| 2 | SolvedInaccurate | Meets tolerances multiplied by 10 |
| 3 | PrimalInfeasible | Primal infeasibility certificate |
| 4 | PrimalInfeasibleInaccurate | Certificate with relaxed tolerance |
| 5 | DualInfeasible | Dual infeasibility certificate |
| 6 | DualInfeasibleInaccurate | Certificate with relaxed tolerance |
| 7 | MaxIterations | Iteration limit reached |
| 8 | TimeLimit | Run time limit reached; only through `solve_with` |
| 9 | NonConvex | Nonconvex problem detected |
| 10 | Interrupted | Interrupt exit; only through `solve_with` |
| 11 | Unsolved | Setup only, before a solve |

Info contains status_val, status, iter, obj_val, prim_res, dual_res,
rho_estimate, status_polish, and rho_updates. The driver also emits
warm_start_previous and warm_start_status. Polish codes are -2 (linear
system error), -1 (failed), 0 (not run), 1 (success), and 2 (no active set).
Unused upstream timing and quality fields are not in the golden schema.

## polish

When polishing is 1, `solve` polishes only status 1 (solved), after computing
the rho estimate and before storing the solution. Other statuses leave
status_polish at 0. The active set uses scaled ADMM z and
y: a row is lower active when z-l < -y or l equals u, otherwise upper active
when u-z < y. Equalities are lower active. Rows keep their original order.
No active row gives status_polish 2 and keeps the ADMM solution.

The reduced right-hand side is -q followed by each active bound. The
existing linear-system wrapper factors the reduced KKT matrix with its
polishing flag. The pinned `qdldl_interface.c` uses sigma on both diagonal
blocks; delta is validated but is not read by this backend. Refinement runs
polish_refine_iter times, solving the regularized system for b-K*x in C
operation order. Zero refinements is valid. The full dual has zero in each
inactive row. Projection puts z within the bounds and y in its normal cone.
The existing residual and objective kernels evaluate the polished iterate.

Polishing succeeds when both residuals decrease, or one decreases and the
other ADMM residual is already below 1e-10. Success sets status_polish 1 and
copies polished x, z, y, objective, and reported residuals into the solver.
Failure sets status_polish -1 and keeps the ADMM iterate and reported values.
Both outcomes keep the scratch effects of the polished residual evaluation.
Linear-system initialization failure sets status_polish -2 and returns
`Error::PolishLinearSystem` through `SolverError::Data`, with the global C
code 4 and the backend error. `get_solution` then returns the ADMM solution
found before polishing, as `osqp_get_solution` does in C. No frozen golden
reaches the polish linear-system error (-2). One unit test compares that path
with values from the C library.

At each of -O0 and -O2, all 362 solver cases and 33 setup rejections are
compared, including 57 cases with calls and 13 previous-solution starts.
The 26 polishing cases have outcomes 1 in 18 cases, 2 in four, 0 in two,
and -1 in two. All 15 output fields use the unchanged rules in
`reference/tolerances.json`: exact integers and flags, and 0 ULP for floating
outputs. The analytic lower-bound problem checks x=1 and y=-2 to absolute
error below 1e-9 independently of the goldens. This corpus does not prove
convexity, convergence for all inputs, or behavior on allocation failure.

## get_solution

`fn get_solution(&mut self) -> Result<Solution, SolverError>`

Returns owned x of length n, y of length m, primal certificate of length m,
and dual certificate of length n, each optional. The reference emits x and
y as null for statuses 3, 4, 5, 6, and 9. The primal certificate is present
only for 3 and 4; the dual certificate only for 5 and 6. Empty vectors are
distinct from null. Scalar nonfinite outputs use `NaN`, `Infinity`, and
`-Infinity` strings in JSON. C returns code 6 for a missing workspace or
solution pointer. Rust owns output arrays, so the caller supplies no raw
buffer. With allocate_solution = 0, setup omits stored solution arrays and
get_solution copies the current workspace into owned output arrays, as
the frozen driver does with osqp_get_solution.
Retrieval borrows the solver mutably because C normalizes certificates and
cold-starts the iterates after infeasibility or divergence. With allocated
storage, those effects occur at the end of solve instead.

## update_data_vec

Implemented on `Solver`.

`fn update_data_vec(&mut self, q: Option<&[f64]>, l: Option<&[f64]>, u: Option<&[f64]>) -> Result<(), Error>`

Each present vector replaces q (n entries), l (m), or u (m), in original
units. None keeps the old vector. Shapes do not change. Missing workspace
returns code 6. Inconsistent updated bounds return code 1,
`Problem data validation.`. Bounds are checked against each other or the
unchanged bound before replacement. With vector rho, a constraint type
change can return a backend update error. Bounds are scaled before comparison.
Accepted bounds are installed before rho is refreshed, then q is copied and
scaled. Data are kept on a backend failure. Even an empty update resets
the status to unsolved and clears rho_updates. Other Info fields are kept.
Length and finite-value checks precede every state change. Rejected bounds
leave problem data unchanged; C's scratch buffers may have changed.

## update_data_mat

Implemented on `Solver`.

`fn update_data_mat(&mut self, p: Option<(&[f64], Option<&[usize]>)>, a: Option<(&[f64], Option<&[usize]>)>) -> Result<(), Error>`

Values replace stored P or A entries in original units. None keeps the
matrix. Indices select offsets in the existing CSC value array; without
indices, the full value array is required. No shape or pattern changes.
C also accepts a count of 0 for a full update. Rust derives counts from
slices. It rejects mismatched lengths or out-of-range offsets before use.
The driver accepts full updates only and checks every row and column.
Indexed partial updates have no frozen golden. Unit tests check lengths,
offsets past the end, repeated and unordered offsets, and agreement with
full replacements when retained entries survive unscaling exactly. All
offsets for both matrices are checked before any replacement value is read.
An empty indexed slice replaces no entries. An empty full slice is valid
only for a matrix with no stored entries; Rust does not infer C's legacy
zero-count full update from an empty slice.

With scaling, the call first unscales all problem data in C order, replaces
selected entries, and recomputes scaling. Both matrices are then passed in
full to `LinSys::update_matrices`. Without scaling, the backend receives
the selected offsets and the complete current value arrays. An absent
matrix still receives C's full backend refresh. Iterates and constraint
types are kept. Retained nonzero entries may round during unscale/rescale;
they are not replaced with their original input values.

Missing workspace gives code 6. P count errors give local code 1; A count
errors give local code 2. Original diagnostics are
`new number of elements (%i) out of bounds for P (%i max)` (or A), and
`index vector is required for partial updates of P` (or A).
Refactor failure prints `new KKT matrix is not quasidefinite` and returns
the backend code. C has already changed the data at that point; rollback
is not promised. Info is reset even on refactor failure.

## update_rho

Implemented on `Solver`, alongside internal interval-based adaptation.

`fn update_rho(&mut self, rho: f64) -> Result<(), Error>`

rho must be finite and positive. Nonpositive rho gives local code 1,
`rho must be positive`. Missing workspace gives code 6. The accepted value
is clamped to [1e-6, 1e6]. Equality penalties use a factor of 1e3 and free
constraints use 1e-6 in vector mode. The backend update code is returned.
This call does not reset all Info fields.
Settings and workspace penalties change before `LinSys::update_rho_vec`.
A backend failure keeps those changes. A generated two-variable C driver
probe at -O2 confirmed that updating to the current rho gives an identical
second solve to a run without that call. Unit tests also check this with
scalar and vector rho, with scaling on and off.

## update_settings

Implemented on `Solver`.

`fn update_settings(&mut self, values: &SettingsValues) -> Result<(), Error>`

Returns no data. Missing workspace gives code 6. Invalid checked fields
give code 2, `Solver settings validation.`, with the diagnostics above.
Update validation skips linsys_solver, allocate_solution, scaling, rho,
rho_is_vec, sigma, adaptive_rho_interval, adaptive_rho_fraction, and
adaptive_rho_tolerance. These fields and adaptive_rho are not copied.
All other settings are copied, including cg_precond and profiler_level.
device is also not copied. Due to C operator precedence, adaptive_rho >= 4
is still rejected on update, but negative values are ignored. Mode 2 is
rejected only at setup. This source detail takes precedence over a broad
claim that all setup validation also runs on updates.
Unit tests pin all nine skipped fields, every copied field, ignored device,
and the adaptive_rho precedence rule. Nonfinite checked fields are rejected
before settings change. Ignored fields are neither validated nor copied.
The direct linear solver settings hook leaves the factor unchanged.

## warm_start

Implemented on `Solver`.

`fn warm_start(&mut self, x: Option<&[f64]>, y: Option<&[f64]>) -> Result<(), Error>`

Present x has n entries, present y has m entries, both in original units.
None leaves that iterate unchanged. The C API allows both to be absent;
the driver requires x, y, or xy. Warm starting is enabled, values are
scaled internally, and z is computed as A x when x is supplied. Missing
workspace gives code 6. Rust must check lengths and finite values.
Both checks complete before changing the warm-start flag or any iterate.
With scaling, x is multiplied by Dinv, and y by Einv then c, in separate
passes. Supplying only y keeps x and z. The direct solver warm-start hook
leaves its factor unchanged. Neither start call resets Info.

## cold_start

Implemented on `Solver`.

`fn cold_start(&mut self)`

Sets x, y, and z to zero and resets the linear solver warm start. The C
call has no return value and assumes a valid workspace. Rust's workspace
type enforces this precondition. The driver records return code 0.

## Determinism and proof limits

The core has no unsafe code, threads, random state, features, or C linkage.
Parsing and CSC conversion keep input order and f64 bits across runs and
thread counts on one CPU type. Tests check all corpus headers, both golden
sets, per-field rules, statuses 1 through 11, validation errors, and CSC
round trips. Property tests cover empty matrices and columns. The default
solve scope has exact parity for all solve fields and call records on 724 cases,
plus 66 exact setup rejections.
One serial and four concurrent runs produce identical solution bytes.
This evidence does not prove all inputs, general convergence, convexity,
or performance. The corpus in this scope reaches statuses 1, 2, 3, 4, 5,
6, 7, and 9. Polishing, calls, and previous-solution starts are included.

## Kernels

The list in `reference/kernels/KERNELS.json` maps 48 reached C functions
to Rust functions. The 17 other reached functions allocate, free, borrow,
or read storage. The kernel inputs can contain NaN, infinity, signed zero,
and subnormal values. This rule differs from problem input validation.
Every slice length is checked before the output changes. A length fault
returns `Error::Shape`; an update index fault returns `Error::IndexRange`.
An entry total or a selected row count that does not fit returns
`Error::IndexCount`.
Empty vectors and zero-size matrices are valid. Empty reductions return
positive zero; empty comparisons return true; empty bound typing reports
no change. Flags and indices compare exactly.

Matrix functions take a validated `CscMatrix` for its pattern and triangle
rule, and a separate value slice with one value per stored entry. This
keeps nonfinite intermediate results outside the finite problem data type.
Row selection returns a validated pattern with zero placeholder values
and a separate value vector. It rejects upper triangle storage. Symmetric
products require upper triangle storage. All other CSC functions operate
on the stored entries. In particular, matrix column norms use only stored
entries even for upper storage; matrix row norms include the mirror entries.

| Rust vector function | Inputs | Output |
| --- | --- | --- |
| copy, from_raw, to_raw | Equal length output and source | Exact source bits |
| i_from_raw, i_to_raw | Equal length integer slices | Exact integers |
| set_scalar | Output, scalar | Scalar in each slot |
| set_scalar_conditional | Output, integer tests, three scalars | Scalar for negative, zero, or positive test |
| round_to_zero | Output, tolerance | Positive zero where C absolute value is below tolerance |
| mult_scalar | Output, scalar | Output times scalar |
| plus, minus | Output, optional a, b | a plus or minus b |
| add_scaled | Output, two scalars, optional a, b | sca*a + scb*b |
| add_scaled3 | Output, three scalars, optional a, b, optional c | sca*a + scb*b + scc*c |
| norm_inf, norm_1 | Vector | Infinity norm or sum of C absolute values |
| scaled_norm_inf | Scale vector, vector | Infinity norm of entry products |
| dot_prod, dot_prod_signed | a, b; sign for signed call | Sum of products, with positive or negative part of b for sign 1 or -1 |
| ew_prod | Output, optional a, b | Entry products |
| all_leq | Lower and upper vectors | False only when a lower entry is greater |
| ew_bound_vec | Output, z, lower, upper | C min(C max(z, lower), upper) |
| project_polar_reccone | Output, lower, upper, infinity threshold | Projection selected by strict bound tests |
| in_reccone | y, lower, upper, infinity threshold, tolerance | False when a finite bound excludes a direction |
| ew_reciprocal | Output, source | 1/source |
| ew_sqrt | Output | Square root in place |
| ew_max_vec | Output, a, b | C maximum of each pair |
| ew_bounds_type | Integer output, lower, upper, tolerance, infinity threshold | -1 loose, 1 equality, 0 inequality; changed flag |
| set_scalar_if_lt, set_scalar_if_gt | Output, z, threshold, new scalar | New scalar where strict comparison succeeds; z elsewhere |

An absent a means that a is the old output. An absent c means that c is
the old output. These choices encode C alias branches with safe borrows.
With a aliased and sca equal to 1, add_scaled3 groups the last two terms
before it adds them to the output, as C does.
The C branch tests vector object identity, not value pointer identity.
The first 1,536 driver cases share value buffers through separate objects.
Forty extra cases use the same object for a and output in five kernels.

| Rust matrix function | Inputs | Output |
| --- | --- | --- |
| vec_set_scalar | Vector, scalar | Scalar in each slot |
| csc_update_values, matrix_update_values | Pattern, output values, new values, optional indices | Updated values in input order; no indices means full replacement |
| csc_scale, matrix_mult_scalar | Pattern, output values, scalar | Scaled stored values |
| csc_lmult_diag, matrix_lmult_diag | Pattern, output values, row diagonal | Stored values times their row scale |
| csc_rmult_diag, matrix_rmult_diag | Pattern, output values, column diagonal | Stored values times their column scale |
| csc_axpy, csc_axpy_sym_triu, matrix_axpy | Pattern, values, x, y, alpha, beta | alpha*A*x + beta*y |
| csc_atxpy, matrix_atxpy | Pattern, values, x, y, alpha, beta | alpha*A'*x + beta*y |
| csc_col_norm_inf, matrix_col_norm_inf | Pattern, values, output | Stored column infinity norms |
| csc_row_norm_inf, matrix_row_norm_inf | Pattern, values, output | Row infinity norms; matrix wrapper includes symmetry |
| matrix_submatrix_byrows | Pattern, values, integer row mask | Selected pattern and value vector, in stored order |

No BLAS call is replaced. Loops keep C entry and reduction order. Products
keep the alpha branches for 0, 1, -1, and other values, and the beta
branches for 0, 1, -1, and other values. Beta 0 writes positive zero
without reading y. Alpha 0 returns after beta scaling. Infinity follows
IEEE arithmetic in every arithmetic branch. Square root uses `f64::sqrt`
where C uses libm sqrt; a negative input gives NaN.

The C macros are `a > b ? a : b`, `a < b ? a : b`, and
`x < 0 ? -x : x`. Thus min and max select the second operand on equality
or an unordered comparison. C absolute value keeps negative zero. Rust
uses those comparisons, not `f64::max`, `min`, or `abs`. Infinity norms
ignore a NaN term because its comparison is false. Sum reductions carry
NaN. all_leq and in_reccone reject only on true comparisons, so a NaN can
leave them true. Projection leaves an entry unchanged unless its strict
bound tests select a branch. Bound typing tests loose bounds first, then
u-l < tolerance; an unordered difference takes the inequality branch.

Decision measured on 7 November: `csc_Atxpy__13` has 35 NaN outputs with
different signs at -O0 and -O2. NaNs compare as a class; every other value,
including infinity and signed zero, must have equal bits. The per-kernel
counts and zero non-NaN spread are in `reference/kernels/spread.json`.
This rule applies to every kernel output and does not prove all inputs.
Tests use both frozen builds and special values. These leaf tests do not
prove solver parity or performance; default solver evidence is stated above.

## QDLDL

The five routines follow QDLDL 0.1.8 in the pinned source. Inputs have no
fixed physical units. A factor has the units of A in D; L has no units.
The caller supplies a square `CscMatrix` with `Triangle::Upper`, sorted
unique rows and finite values. Stored zeros stay in the pattern. The
functions use the C operations and entry order without fused operations.
Every integer is exact. Every floating output has exact bits against both
C builds, except that NaNs compare as a class. These rules are fixed before
the Rust implementation; `reference/qdldl/spread.json` measures the spread.

| Routine | Rust inputs | Outputs | C work arrays |
| --- | --- | --- | --- |
| etree | Validated upper A | Symbolic column counts, parents, total L entries | n integers |
| factor | A and symbolic data from the same pattern | Lp (n+1), Li and Lx (total L entries), D and Dinv (n), positive pivot count | n byte flags, 3n integers, n doubles |
| lsolve | Lp, Li, Lx, mutable x of length n | x for (I+L)x = b | None |
| ltsolve | Lp, Li, Lx, mutable x of length n | x for (I+L)'x = b | None |
| solve | Lp, Li, Lx, Dinv, mutable x of length n | x for Ax = b | None |

Symbolic data is immutable and keeps its source pattern. Factor checks that
pattern before use. Factor allocates its work arrays once before its loops.
The three solves take slices and allocate no work. They check all lengths,
pointers, and strict lower rows before changing x. Intermediate NaN and
infinity values are allowed, as in C. No BLAS or external library is used.

Typed QDLDL errors report invalid shape or pattern, an empty factor input,
the C etree code (-1 for an empty column or a lower entry, -2 for count
overflow), or the C factor code (-1 for a zero pivot). An index outside a
checked array returns a shape error. A count that does not fit returns a
shape error or etree code -2. A negative pivot
is valid. Zero positive pivots is a valid return, not an error. Tree and
zero-pivot errors keep partial output arrays for comparison and diagnosis.
The C driver zeroes all output storage before a call, so partial outputs
have fixed bytes. Rust uses the same initialization. A shape error has no
C return code; it rejects a use for which C has no safe contract.

For n=0, C etree and the three solves are valid and are tested. C factor
reads Ax[0] and D[0] even at n=0. The driver skips that call, emits a null
factor code, and Rust returns an empty-input error. Duplicate upper entries
alone do not make C etree fail: a separate case records that fact. The
duplicate error case also has a lower entry, which gives C code -1.
Rust rejects both duplicate patterns when building its validated matrix.
This is a deliberate safety boundary, not numerical parity on invalid CSC.

The generated corpus covers sizes 0, 1, 2, 3, 5, 10, 50, and 200; six
matrix patterns and the unpermuted quasi-definite OSQP block shape; four rho
values; three right-hand sides per valid factor; signed zero, subnormals,
overflow, and nonfinite intermediate values. It does not prove the later
permutation, KKT assembly, wrapper, or solver. Count overflow needs more
storage than the corpus can hold and remains untested against C.

## KKT assembly

The CSC helpers and KKT routines follow `csc_utils.c` and `kkt.c` in the
pinned C source. Each routine has 336 frozen cases at both optimization
levels. Integers and all non-NaN value bits are exact. NaNs compare as a
class. `reference/kkt/ROUTINES.json` lists the routines, static helpers,
first-corpus call counts, and excluded paths. Three added helpers
were not called by the first solver corpus. Allocation failures have no
numerical Rust counterpart. CSR assembly, AMD ordering, and the solver
wrapper are outside this group.

Inputs use validated `CscMatrix` patterns. Stored zeros are retained.
Lengths, permutation indices, and update patterns are checked before
output changes. Errors use the existing typed shape, pointer, index, and
entry-order variants. An index outside a checked array returns one of
those errors. A count that does not fit returns one of those errors.
Empty matrices, empty row masks, and empty indexed
updates are valid. Size arithmetic is checked. KKT values are separate
from the finite pattern, so overflow, infinities, and NaNs in intermediate
results do not weaken matrix validation.

| Rust routine | Inputs | Outputs |
| --- | --- | --- |
| `csc_is_eq` | Two matrices, absolute tolerance | C equality flag; C compares column counts, pointers, rows and value differences, but ignores the row dimension |
| `csc_cumsum` | Output pointer slice, mutable nonnegative column counts | Total count, column pointers, counts replaced by start offsets |
| `csc_submatrix_byrows` | Matrix and integer row mask | Selected rows in original column order; every nonzero mask entry selects a row |
| `csc_extract_diag` | Matrix | One value per column; positive zero for a missing diagonal |
| `csc_pinv` | Optional permutation and size | Optional inverse; a missing permutation denotes identity |
| `csc_symperm` | Square matrix and optional inverse permutation | Raw C column order, value bits, and source-to-output map; lower entries are skipped |
| `csc_copy` | Matrix | Independent copy of its dimensions and arrays |
| `csc_to_dns` | Matrix | Dense column-major values; positive zero in unstored positions |
| `csc_done` | Owned matrix and success flag | Matrix on success, otherwise none; Rust drops owned work without C free calls |
| `form_kkt` | Upper P, A, sigma, optional param2 vector and scalar fallback | Upper CSC KKT pattern, values, P and A maps, and lower diagonal positions |
| `update_kkt_p` | KKT, same P pattern, new values, optional indices, sigma | P entries replaced, with sigma added only to updated diagonals |
| `update_kkt_a` | KKT, same A pattern, new values and optional indices | A entries replaced in the stored map order |
| `update_kkt_param2` | KKT, optional vector and scalar fallback | Lower diagonal assigned the negated parameter |

The full matrix is `[[P + sigma I, A^T], [A, -diag(param2)]]`.
With `param2[i] = 1 / rho_vec[i]`, the lower block is `-diag(1/rho_vec)`.
The library accepts the already inverted parameter, as C does. The driver
records rho and performs the division. A missing vector selects the
scalar parameter. Assembly first inserts positive structural zeros, adds
sigma to every upper block diagonal, then subtracts param2 from the lower
block diagonal. Parameter updates assign `-param2` directly. This preserves
the difference between positive and negative zero. P and A updates change
only the requested entries; a missing index slice updates every entry.

`csc_symperm` can emit unsorted rows within a column. Its result therefore
keeps raw row indices and values beside a sorted, zero-valued `CscMatrix`
pattern. Both layouts have the same column pointers. The mapping refers
to the raw layout and uses none for skipped lower entries. Sorting the raw
output would change the later factorization order. The pattern validates
the output structure without changing those raw arrays. No claim about
AMD permutations or full solver parity follows from these tests.

## Linear-system wrapper

The wrapper follows `qdldl_interface.c` in the pinned C source. It builds
the KKT matrix, orders it with AMD, and factors it with QDLDL. Integers
and all non-NaN value bits are exact. NaNs compare as a class.
`reference/linsys/ROUTINES.json` lists the routines and the excluded paths.
Allocation failure has no Rust counterpart. The adjoint derivative is not
in this group.

`new` is init. `solve`, `update_matrices`, and `update_rho_vec` follow the
C calls. `update_settings` and `warm_start` return without changing stored
sigma, rho, or the factor. `LDL_factor`, `permute_KKT`, and `LDLSolve` run
inside those calls. Rust `Drop` frees the owned arrays.

Inputs are a validated upper `P`, a validated `A`, optional rho values,
sigma, rho, and the polishing flag. Polishing uses sigma on the lower
diagonal and keeps no KKT matrix. A rho vector with polishing is a shape
error. The scalar reciprocal rho is `1/rho` in C's order.
A zero-length rho slice allocates an empty reciprocal vector.
No slice leaves that vector null.

| Rust routine | Inputs | Outputs |
| --- | --- | --- |
| `new` | P, A, optional rho vector, sigma, rho, polishing | Factor, permutation, maps, and work arrays, or a typed error and no `LinSys` value |
| `solve` | Right-hand side and unused iteration | C return 0 and C's updated right-hand side |
| `update_matrices` | Full P and A values with a count and optional indices | C return 0 when the positive-pivot count equals n, otherwise 1; the solver stays |
| `update_rho_vec` | Optional rho vector and scalar rho | C return 0, or 1 when the factor code is negative; the solver stays |
| `update_settings` | sigma and rho | No change to the stored factor |
| `warm_start` | Primal vector | No change to the stored factor |

The state fields are `n`, `m`, `sigma`, `rho_inv`, the permuted KKT, `PtoKKT`,
`AtoKKT`, `rhotoKKT`, `L`, `D`, `Dinv`, `P`, `etree`, `Lnz`, `rho_inv_vec`,
and the work arrays `bp`, `sol`, `iwork`, `bwork`, and `fwork`. A solve also
exposes the updated right-hand side. Polishing stores no KKT matrix and no
maps. An empty non-polishing map is an empty array.

C init returns 4 when the factor fails, and it frees the solver. Rust
returns `ZeroPivot` with code -1, `Nonconvex` with code -2, or `Tree` with
the elimination-tree code. It does not return a solver. A matrix update
returns 1 when the positive-pivot count is not `n`, including a zero pivot.
A rho update returns 1 only when the factor code is negative. Both updates
keep the solver.

C ignores a negative AMD status from `permute_KKT`. No frozen case has one.
Rust returns `Amd` with code -1 or -2 and does not form a solver.

A symmetric permutation can leave a column unsorted. Sorting it changes
the factor bits. The public QDLDL factor rejects that column, so the
wrapper factors the raw column order and keeps the C work arrays. The
triangular solve uses the public QDLDL solve because L columns are sorted.

These tests do not prove a quadratic-program solve.

## Hand-run checks

Run the heavy checks by hand. Fuzzing feeds bytes to five targets: the case reader, CSC construction, AMD ordering, one solve, and a sequence of solver updates. Each solve target has a seed corpus from five small reference cases. Proofs check the AMD workspace size, the AMD index bound, CSC pointer order, and the partial-update offset check. An offset at or past the end of the value array returns an error. The check reads no replacement value before that error. Miri runs the property tests, the solver property tests, and the determinism test. The solver property run uses 16 generated problems. Mutation checks that the tests reject a changed kernel. Mutation testing is written and not run. These checks do not run on every change.
