<!-- SPDX-License-Identifier: Apache-2.0 -->
# CSC helpers and KKT reference

OSQP 1.0.0 supplies the oracle. The driver links the unchanged vendored
library with the same builtin direct solver build as `reference/BUILD.md`:
double precision, 64-bit indices, no timing, printing, interrupts,
derivatives, or code output. The two builds use system gcc with `-O0` or
`-O2`, both with `-ffp-contract=off`. FetchContent uses vendored QDLDL and
has no network access. The CMake hook removes the upstream `-O3` flag.
The checker checks every compile command and the configured types.
`BUILD.json` records the compiler, flags, and source hashes.

There are 13 routines and 336 cases per routine. The first 324 cases use
`random.Random(0xC0FFEE + 4)`. Sizes cover n = 1, 2, 5, 20, 50, 100 and
m = 0, 1, 2, 7, 20, 60. P includes diagonal, dense upper, empty, missing
diagonal, and empty-column patterns. A includes empty rows and a dense
row, with no duplicate entries. Rho is constant, spans 1e-6 to 1e6, or
mixes rho and 1000*rho. Sigma is 1 or 1e-6; scalar param2 is 0 or 1.
Updates use new values on the same pattern, with full, indexed, and empty
updates. Permutations include identity, reverse, and seeded shuffles.
Masks select all, no rows, or a seeded subset with nonboolean entries.
Twelve added cases test different equality patterns, lower entries skipped
by permutation, finite extremes, overflow, infinity, NaN, and signed zero.
The original 324 inputs and their goldens keep their bytes.

`ROUTINES.json` lists each public routine and the 16 static helpers tested
through those calls. It records the first solver corpus call counts.
The list also holds equality, diagonal extraction, and dense conversion,
which that corpus did not call. CSR assembly, triplet conversions, symmetric
expansion, stacking, allocation, and free are outside this Rust group.
The driver still uses C allocation and free for its owned work.

Each input is whitespace-separated. The header holds n, m, nnz(P), nnz(A),
vector-parameter flag, equality mode, null-permutation flag, cleanup flag,
and P/A update counts. A count of -1 means a full update with a null C
index pointer; zero means an empty indexed update. Next come sigma, scalar
param2, new scalar param2, and equality tolerance. P and A each have column
pointers, row indices, values, and new values. The rest holds rho, new rho,
permutation, row mask, P update indices, A update indices, and cumsum counts.
Every float is a Python hex value or an explicit infinity or NaN token.
The driver divides rho into reciprocal parameters before calling C.
Equality modes 0, 1, 2, 3 compare a copy, a changed value, a changed row
count, and a changed column count. Modes 4 and 5 change an index and a
pointer in the extra 2 by 2 cases. Mode 6 uses square A for permutation,
so the lower-entry skip is tested. All other permutations use upper P.

Outputs are JSON with one entry per routine. All doubles are 16-digit hex
bit strings. Integers are decimal. Matrices include rows, cols, p, i, x.
Assembly also returns PtoKKT, AtoKKT, and rho_diag. Update outputs are the
full KKT after P, then A, then parameter updates. Permutation includes the
raw matrix and source map; skipped lower entries have map value -1.
Missing permutations and failed cleanup return null. C permutation rows
can be unsorted. Rust keeps those raw arrays beside a sorted zero-valued
validated pattern. The raw mapping always refers to C's order.

The tolerance is exact for every integer and every non-NaN value bit.
NaNs compare as a class. `spread.json` records the measured compiler
spread, including NaN-only differences. `parity.json` records 4,316,010
Rust comparisons, zero failures, and zero maximum absolute, relative, and
ULP error, plus hashes of the manifest, spread, and KKT tolerance rules.
Counts include both optimization levels. `mutation_checks.json` records
three temporary source bit flips. Each makes its named parity test fail.
The defects were restored before the final gates.

`coverage.json` comes from a separate gcc coverage build, never from the
golden build. It reaches 269 of 272 lines and 167 of 184 branches across
the 13 routines and 16 static helpers. All 29 functions are called. The
three missing lines handle allocation failure. Other unhit branches test
null C inputs, null optional maps, absent value storage, allocation failure,
and CSR format. Safe Rust references, complete value arrays, and owned maps
exclude those null paths; allocation failure has no numerical counterpart.
CSR and the uncalled conversion functions remain listed in ROUTINES.json.
The full files include excluded routines: 182 of 260 branches in all.
Coverage is not proof of untested values or full solver parity.

Set REPO to the absolute checkout path. Run:

```sh
sh "$REPO/scripts/freeze_kkt.sh"
python3 "$REPO/scripts/check_kkt.py"
python3 "$REPO/scripts/check_kkt.py" --self-test
python3 "$REPO/scripts/check_kkt.py" --coverage
```

The default build folder is `$HOME/.cache/osqp-rs/kkt-builds`.
`OSQP_KKT_BUILD_ROOT` can select another absolute folder outside the repo.
Use `--build-only` on the freeze script to rebuild without writing references.
The checker validates hashes and source flags, measures spread again, and
runs each driver twice per case, requiring exact output bytes. Its self-test
changes one golden byte and removes one case in temporary copies. Each
child check must exit 1; the self-test itself exits 0 when both are detected.
The freeze script rejects any change to an existing case or golden.

For the Rust report, set OSQP_KKT_PARITY_REPORT to an absolute temporary
output path, run the `parity_report` test in tests/kkt.rs, then pass the
output to `check_kkt.py --parity-report`. This checks the observed counts
and stores hashes. No reference tool is needed by the ordinary Rust tests.

The earlier QDLDL receipt hashes the whole pre-KKT tolerance file. Run
`check_kkt.py --check-qdldl` or `--check-qdldl --self-test` to invoke the
unchanged QDLDL checker against a temporary copy with that exact tolerance
snapshot. Its original hash must match before the checker runs. The new
KKT section is the only removed field. No old receipt or tolerance rule
is changed. CI uses these commands after rebuilding the QDLDL drivers.
