<!-- SPDX-License-Identifier: Apache-2.0 -->
# Kernel reference

The coverage list has 48 reached kernels and 17 allocation, free, view,
or getter functions. The generator uses seed `0xC0FFEE + 2`. It makes 32
calls per kernel and eight extra calls for each of five vector functions
with alias branches. There are 1,576 cases and 3,152 golden files. The
first 1,536 cases and their outputs keep their original bytes.

The C driver calls the unchanged OSQP 1.0.0 source. Compiler, platform,
and build settings are those in `../BUILD.md`. Both builds use gcc with
`-ffp-contract=off`; one uses `-O0`, the other `-O2`. Each compile command
has exactly one optimization flag. QDLDL is supplied from the local source.

NaNs compare as a class. All other values, including infinity and signed
zero, compare by their bits. This rule follows the measured difference
in `csc_Atxpy__13`: 35 of its 100 outputs have a different NaN sign at the
two optimization levels. No non-NaN output differs. `spread.json` gives
the value counts and NaN-only difference counts for every kernel.

The inputs include zero, one, two, three, seven, and 100 entries, random
values, NaN, both infinities, negative zero, subnormals, and the smallest
and largest normal. Sparse patterns have empty rows and columns, a dense
row, sorted rows with no duplicates, full and upper storage, and empty
matrices. Each case has the kernel name, shape, triangle flag, alias flag,
sign, three vectors, integer tests, eight scalars, CSC pointers and rows,
stored values, x and y, and update offsets. Arrays start with their count.
Float tokens are 16 hex digits for the binary64 bits. Integers are decimal.
Output records start with f or i, followed by a count and the values.

Alias flags 0 and 1 select separate output objects whose values share c
or a. They do not select C's object alias branch. Flag 2 uses the a object
as the output and selects that branch. The extra cases prove this branch,
including the different grouping in three-term addition when sca is one.

Set `REPO` to the absolute checkout path. Run
`sh "$REPO/scripts/freeze_kernels.sh"` to build both C drivers and check
the freeze. Builds use two jobs, under jobscope where it is installed,
in the user cache. No network is needed. The freeze refuses to replace
an existing case or golden. Run `python3 "$REPO/scripts/check_kernels.py"`
to verify hashes, measure spread, and repeat each O2 call twice.
CI passes `--build-only` to the shell script. It builds the drivers and
checks the committed reference without writing new cases or goldens.
`--self-test` changes one golden byte and removes one case in a temporary
copy. Each faulty copy must exit 1. The self-test itself exits 0 on success.

Rust tests compare every output with both builds. They print
`0 mismatched bit patterns` on success. `parity.json` gives counts and
zero worst errors for each kernel. To write that report again, set
`OSQP_KERNEL_PARITY_REPORT` to an absolute output path and run
`cargo test --test kernels inventory_and_parity_report -- --nocapture`.
Then run `python3 "$REPO/scripts/check_kernels.py" --parity-report PATH`,
where PATH is that output path, to add hashes of the inventory, manifest,
and tolerance file to `parity.json`.
Use `--offline` to keep the Rust check local. Algebraic properties check
dot products, zero-alpha products, and transpose products. None of these
checks proves all possible inputs or solver parity. No speed claim is made.

## Per-kernel results

Every row has zero failures, zero worst absolute and relative error, and
zero ULP distance against exact bits. Each count covers both C builds.
NaNs compare as a class. All rows include the edge classes above.

| C function | Cases | Float values | Integer values | Worst ULP |
| --- | ---: | ---: | ---: | ---: |
| OSQPMatrix_Atxpy | 32 | 1760 | 0 | 0 |
| OSQPMatrix_Axpy | 32 | 1776 | 0 | 0 |
| OSQPMatrix_col_norm_inf | 32 | 1760 | 0 | 0 |
| OSQPMatrix_lmult_diag | 32 | 17690 | 0 | 0 |
| OSQPMatrix_mult_scalar | 32 | 17696 | 0 | 0 |
| OSQPMatrix_rmult_diag | 32 | 17600 | 0 | 0 |
| OSQPMatrix_row_norm_inf | 32 | 1776 | 0 | 0 |
| OSQPMatrix_submatrix_byrows | 32 | 17358 | 19310 | 0 |
| OSQPMatrix_update_values | 32 | 17868 | 0 | 0 |
| OSQPVectorf_add_scaled | 40 | 2374 | 0 | 0 |
| OSQPVectorf_add_scaled3 | 40 | 2374 | 0 | 0 |
| OSQPVectorf_all_leq | 32 | 0 | 64 | 0 |
| OSQPVectorf_copy | 32 | 1760 | 0 | 0 |
| OSQPVectorf_dot_prod | 32 | 64 | 0 | 0 |
| OSQPVectorf_dot_prod_signed | 32 | 64 | 0 | 0 |
| OSQPVectorf_ew_bound_vec | 32 | 1760 | 0 | 0 |
| OSQPVectorf_ew_bounds_type | 32 | 0 | 1824 | 0 |
| OSQPVectorf_ew_max_vec | 32 | 1760 | 0 | 0 |
| OSQPVectorf_ew_prod | 40 | 2374 | 0 | 0 |
| OSQPVectorf_ew_reciprocal | 32 | 1760 | 0 | 0 |
| OSQPVectorf_ew_sqrt | 32 | 1760 | 0 | 0 |
| OSQPVectorf_from_raw | 32 | 1760 | 0 | 0 |
| OSQPVectorf_in_reccone | 32 | 0 | 64 | 0 |
| OSQPVectorf_minus | 40 | 2374 | 0 | 0 |
| OSQPVectorf_mult_scalar | 32 | 1760 | 0 | 0 |
| OSQPVectorf_norm_1 | 32 | 64 | 0 | 0 |
| OSQPVectorf_norm_inf | 32 | 64 | 0 | 0 |
| OSQPVectorf_plus | 40 | 2374 | 0 | 0 |
| OSQPVectorf_project_polar_reccone | 32 | 1760 | 0 | 0 |
| OSQPVectorf_round_to_zero | 32 | 1760 | 0 | 0 |
| OSQPVectorf_scaled_norm_inf | 32 | 64 | 0 | 0 |
| OSQPVectorf_set_scalar | 32 | 1760 | 0 | 0 |
| OSQPVectorf_set_scalar_conditional | 32 | 1760 | 0 | 0 |
| OSQPVectorf_set_scalar_if_gt | 32 | 1760 | 0 | 0 |
| OSQPVectorf_set_scalar_if_lt | 32 | 1760 | 0 | 0 |
| OSQPVectorf_to_raw | 32 | 1760 | 0 | 0 |
| OSQPVectori_from_raw | 32 | 0 | 1760 | 0 |
| OSQPVectori_to_raw | 32 | 0 | 1760 | 0 |
| csc_Atxpy | 32 | 1760 | 0 | 0 |
| csc_Axpy | 32 | 1776 | 0 | 0 |
| csc_Axpy_sym_triu | 32 | 1760 | 0 | 0 |
| csc_col_norm_inf | 32 | 1760 | 0 | 0 |
| csc_lmult_diag | 32 | 32734 | 0 | 0 |
| csc_rmult_diag | 32 | 32726 | 0 | 0 |
| csc_row_norm_inf | 32 | 1776 | 0 | 0 |
| csc_scale | 32 | 33022 | 0 | 0 |
| csc_update_values | 32 | 32730 | 0 | 0 |
| vec_set_scalar | 32 | 1760 | 0 | 0 |
