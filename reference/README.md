# C reference

## Source and build

OSQP 1.0.0 is the oracle. QDLDL 0.1.8 supplies the direct solver.
`vendor/osqp/PROVENANCE.md` lists the commits and each copied file hash.
`BUILD.md` gives the machine and the real compile commands from the verbose
build logs. The CMake project hook removes the upstream default `-O3` flags
at build generation time. Each build uses only its stated optimization
flag and turns floating point contraction off.

Timing and interrupts are off to keep the runs fixed. The driver does not
write time values. The default adaptive rho method uses iteration counts.
The build uses double precision, 64-bit indices, and the builtin algebra.

## Input format

`scripts/gen_corpus.py` uses `random.Random(0xC0FFEE)`. A case starts with
`OSQP_REFERENCE_V1` and then `n m`. It has these blocks in order:

1. `P count`, then `count` lines of `row column value`.
2. `q`, then `n` values.
3. `A count`, then `count` lines of `row column value`.
4. `l`, then `m` lower bounds.
5. `u`, then `m` upper bounds.
6. `settings count`, then `count` lines of `name value`.
7. Optional `calls count`, then `count` call lines.

Indices start at zero. Entries are sorted by column and then row. P holds
only its upper triangle. Empty blocks have count zero. The bounds use
`-1e30` and `1e30` as the OSQP infinity values. Each value has 17 significant
digits. The driver rejects nonfinite input values. Unlisted settings keep
the OSQP defaults, except that verbose output is off.

`warm_start_previous 1` requests a first solve. The driver saves its x and y,
creates a new workspace with the same data and settings, calls
`osqp_warm_start`, and solves again. The output is from the second solve.
Infeasible cases cannot use a previous solution, so they omit this variant.

A `calls` block runs after the first solve. The driver solves again after
all calls. Each call uses one line and one of these forms:

```text
update_data_vec q|l|u VALUES
update_data_mat P|A COUNT ROW COL VALUE ...
update_rho VALUE
update_settings COUNT NAME VALUE ...
warm_start x|y|xy VALUES
cold_start
```

Vector updates give n values for q or m values for a bound. A matrix update
gives all entries in the same column and row order as the input matrix.
It must keep the pattern, including stored zero entries. A warm start
gives n values for x, m values for y, or x then y for xy. A case can have
m = 0. A call cannot change n or m. Settings may be negative when the
purpose is to test a library error.

## Cases

The corpus includes sparse positive definite QPs with n of 5, 20, and 100
and off-diagonal sampling density of 5 and 30 percent. P is symmetric and
strictly diagonally dominant. A has identity rows and sparse random rows.
Bounds are built from a feasible point. The stated density is the sampling
rate; diagonal and identity entries are also stored.

Other cases include LPs, equalities, both types of infeasibility, redundant
constraints, a single variable, open bounds, empty constraint matrices,
zero values, signed zero, subnormal linear terms, and mixed scales.
Each main problem has 17 setting variants, except the two infeasible
problems, which omit warm start. Separate fixed cases reach the inaccurate
statuses and the nonconvex exit. The nonconvex case uses a large sigma so
setup succeeds before the iteration finds divergence.

The status probes use fixed iteration budgets. No tolerance is changed by
the checker. The analytic problem is `min 0.5*x*x + x`, with `x >= 1`.
Its exact result is `x = 1`, `y = -2`. Both builds must have absolute error
at most `1e-4` and return solved. Its solver tolerances are both `1e-8`.

The second stream uses `random.Random(0xC0FFEE + 1)`. Its 135 cases add
setting limits, a zero diagonal, a dense row, free variables, box and
equality constraints, duplicate rows, n = 300 with 30 percent sampling,
and all supported calls. Calls run after solved and infeasible problems,
with scaling on and off and with scalar and vector rho. Error cases use
the `error__` prefix. They test rejected setup and update calls. The new
analytic case changes q from 1 to 3; its second solve must give x = 1 and
y = -4 with absolute error at most `1e-4`.

## Outputs and proof

Each JSON file has the status value and text, iteration count, x, y,
objective, primal and dual residuals, rho estimate, both certificate fields,
polish status, rho update count, and warm start fields. Doubles use `%.17g`.
Nonfinite scalars use the strings `NaN`, `Infinity`, and `-Infinity`.

A case with calls writes `first`, `calls`, and `second`. Each solve has the
same fields as an old case. Each call gives its full input line, raw return
code, and library error text for a nonzero code, or null on success.
Rho and matrix updates use local return codes. Their error text comes from
the matching library error path; other calls use `osqp_error_message`.
A rejected setup writes `setup_error` and the library error text. The old
case format and all first-freeze bytes stay unchanged.

For an infeasible or nonconvex result, x and y are null. A certificate is
present only for its matching infeasibility status, including inaccurate
statuses. This rule avoids the upstream sentinel values in unused arrays.
`status_polish` is zero when no polish step ran. A warm start status of zero
means that no first solve was requested.

`MANIFEST.sha256` hashes all corpus files and both golden sets. The checker
checks the file list as well as the hashes. It loads both output sets,
checks vector sizes and field types, checks the analytic case, recomputes
the spread and coverage files, and runs the `-O2` driver twice per case.
Each run must match the golden bytes. The self-test runs the same checker
as a child process on a temporary copy with one changed byte, then with one
missing case. Each fault must give exit 1.

`spread.json` gives the largest absolute and relative difference per field.
The relative difference is `abs(a-b) / max(abs(a), abs(b))`, or zero when
both values are zero. Strings and nulls are checked for equality. Vector
elements share their field's maximum. No port tolerance is set here.

`coverage.json` counts status values, polish outcomes, rho updates,
iteration limits, certificates, and warm starts from the `-O2` output.
It also lists groups that are not reached. These counts describe observable
branch groups; they do not claim full source line coverage.

`coverage_gcov.json` comes from a separate `-O0 --coverage` build under the
reference cache. It is never used for goldens. Each compiled library file
has the executed and missed line numbers, calls per function, uncalled
functions, and branch counts from `gcov -b -j`. The report lists excluded
files and gives a reason for each function the driver and build cannot
reach. It fails if a reason is missing. These limits describe this build
and driver; they do not claim that the functions can never run in OSQP.
The report stores case, source, and driver hashes to reject stale measurements.
`coverage.json` also holds the gcov totals and counts cases per call verb.
Status counts include both solves of a case with calls; setup errors are
counted separately. Line coverage is not value coverage or Rust parity.
