# QDLDL reference

QDLDL 0.1.8 from the pinned OSQP 1.0.0 source is the oracle. The driver
compiles that source directly, with the types used by the full OSQP build:
`long long`, `double`, and `unsigned char`. `BUILD.json` records the compiler,
flags, types, and source hashes. Both compile command lists must have exactly
one optimization flag and `-ffp-contract=off`. There is no source patch.

The generator uses `random.Random(0xC0FFEE + 3)`. There are 348 cases: 336
generated matrices and 12 boundary cases. Sizes are 0, 1, 2, 3, 5, 10, 50,
and 200. Patterns are diagonal, tridiagonal, arrow, dense, block diagonal,
random sparse, and the unpermuted quasi-definite block shape. The last has
a positive definite P block plus sigma=1e-6, a cross block A, and a negative
diagonal block with rho=1e-6, 0.1, 1, or 1e6. Each case has seeded, zero,
and unit right-hand sides. Boundary cases cover zero and negative pivots,
a missing diagonal entry, an empty column, duplicate entries, signed zero,
subnormals, extreme finite values, and nonfinite intermediate values.

The input is whitespace text. The first line holds n, stored entry count,
and right-hand side count. Next are n+1 column pointers, row indices,
hexadecimal floating values, and three right-hand sides of length n.
Outputs are JSON text with decimal integers and 16-digit hexadecimal
double bit strings. All output storage is zeroed before C runs. A failed
factor emits its partial arrays. Solves run only after a successful factor,
or on empty arrays. The manifest binds every case, both goldens, the driver,
the build record, and the compiler spread report.

The five C call counts are 348 for etree, 304 for factor, and 343 for each
solve. Empty factor calls are skipped: C reads element zero even at n=0.
The empty Rust factor returns a typed error. Duplicate upper entries alone
do not trigger C's etree error; the duplicate error case has a lower entry
too. Rust's CSC type rejects both duplicate patterns before numerical use.
They are counted as rejected patterns rather than numerical parity cases.
For etree's empty-column error, Rust also checks every partial array.

Rust parity covers 346 etree cases (46,292 values), 303 factor cases
(1,938,712 values), and 342 cases per solve (68,364 values each), counting
values across both builds. Every routine has zero failures, zero worst
absolute and relative error, and zero ULP distance under exact comparison;
NaNs compare as a class. The measured C compiler spread is zero, including
NaN bits, on this corpus. `parity.json` binds the Rust results to the hashes
of the manifest, spread, and tolerances. It is checked by Rust tests and the
reference checker. This does not prove untested values or a full solver.

The original solver corpus covered 120 of 126 QDLDL source lines. A separate
coverage build now reaches 124 of 126 lines and 56 of 58 branches across
all five routines. This corpus adds empty-column and lower-entry errors and
zero-pivot failures at the first and later pivots. The -2 count-overflow
branch requires more storage than these tests can supply. The other missing
branch tests a root marker inside a factor path; valid input edges make
that path stop at the current column or a later ancestor first.
`coverage.json` gives per-routine counts and the reasons for both gaps.
These generated matrices do not test AMD permutation or KKT assembly.

Set `REPO` to the absolute checkout path. To freeze, build, or check:

```sh
sh "$REPO/scripts/freeze_qdldl.sh"
sh "$REPO/scripts/freeze_qdldl.sh" --build-only
python3 "$REPO/scripts/check_qdldl.py"
python3 "$REPO/scripts/check_qdldl.py" --self-test
python3 "$REPO/scripts/check_qdldl.py" --coverage
```

Builds use `$HOME/.cache/osqp-rs/qdldl-builds`, or the absolute path in
`OSQP_QDLDL_BUILD_ROOT`. They run in order under jobscope when present,
with two jobs. The checker reruns both builds twice for every case and
requires the original golden bytes. The self-test runs two child checks:
one changed golden byte and one missing case each must cause exit 1.
The parent self-test exits 0 when both faults are detected.

To write a Rust parity candidate, set `OSQP_QDLDL_PARITY_REPORT` to a scratch
file and run the `parity_report_and_tolerances` test in `tests/qdldl.rs`.
Bind it with `check_qdldl.py --parity-report "$CANDIDATE"`. Freeze and
report steps must not replace a golden to make a failing test pass.

Three temporary source mutations each flip one output bit in factor,
etree, or solve. Their focused parity tests must fail before the mutation
is removed. `mutation_checks.json` records the results. No mutation stays
in the port. Reconstruction properties use a stated residual bound;
diagonal quotient properties use power-of-two pivots because C's stored
reciprocal multiply can differ from division for general pivots.
