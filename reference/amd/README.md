<!-- SPDX-License-Identifier: Apache-2.0 -->
# AMD reference

The oracle is AMD 2.4.6 from the unchanged OSQP 1.0.0 source. Nine matrix
routines have 742 input cases and outputs from two GCC builds. Indices are
64-bit signed integers and values are doubles. The flags are `-O0` or `-O2`
with `-ffp-contract=off`. No network access or new dependency is needed.

Run `sh scripts/freeze_amd.sh` to build and record the reference. Existing
case and golden bytes cannot be changed by this command. Use `--build-only`
to build without recording outputs. Build folders are outside the source
tree. Run `python3 scripts/check_amd.py` to check hashes, compare both builds,
and repeat each C call. Use `--self-test` to check detection of a changed
golden byte, a missing case, and a removed coverage reason.

Each text case starts with n, the stored entry count, the control-presence
flag, the dense threshold, and the aggressive-absorption flag. The next
arrays are column pointers, row indices, tree parents, pivot counts, and
front sizes. Their lengths follow n and the entry count. Negative n has
one pointer and empty arrays. Every input is stored; no seed is needed to
run a frozen case. The generator uses seed `0xC0FFEE + 5`.

The JSON goldens keep all integer outputs in decimal and all doubles as
16-digit hex bit patterns. Scratch storage starts at zero in the C driver.
The `one` object records all arrays after `amd_l1`, which calls `amd_l2`.
The `two` object records a separate `amd_l2` call on symmetric sorted row
lists. The tree objects include the written work arrays. The preprocess
row-index array keeps its zero-filled tail after duplicate removal.

The generated patterns cover empty, diagonal, path, star, arrow, grid,
block, random symmetric, dense, upper KKT, unsymmetric, jumbled, and invalid
inputs. Sizes include 0 through 1000. Controls include the C defaults,
zero and two dense thresholds, a negative dense threshold, and disabled
aggressive absorption. All 395 original case files also supply a rebuilt
upper KKT pattern. These are patterns from the input problems, not a trace
of all 398 solver calls. Active-row subsets selected during polishing are
not reconstructed. No claim about those extra calls follows from this set.

The two builds have zero integer or non-NaN bit differences. NaNs compare
as a class. The separate coverage build reaches 630 of 648 lines and 345
of 388 branches. All 18 unreached lines have allocation or size-overflow
reasons. Coverage does not prove all inputs. See `coverage.json` and
`coverage_reasons.json` for exact lines and branch counts.

## Rust parity

The Rust port follows all nine routines and the private `clear_flag`
helper. Tests compare all returned integer work arrays and every Info
slot against both C builds. NaNs compare as a class; other values have
exact bits. `parity.json` records every output count, zero failures, and
zero maximum absolute, relative, and ULP error. Its input hashes bind the
frozen manifest, the real-call trace, and the canonical AMD tolerance
section. Six invalid patterns return typed errors before ordering.
There are 736 accepted order and count cases, 702 cases per elimination
routine, and 742 cases per validation, defaults, and tree routine.

Run `cargo test --test amd` to repeat the leaf and real-call checks.
Set `OSQP_AMD_PARITY_REPORT` to a file path to export the measured counts.
The tests require the saved report; the C checker verifies its input
hashes. Three temporary one-bit defects in
the degree update, postorder front size, and A+A' count each cause exit
101 from their focused parity test. All edits are removed; the results
are in `mutation_checks.json`. Size and flag-counter limit tests do not
allocate large arrays. Seeded properties check permutations, zero fill
for diagonal input, and child ranks before parent ranks.

## Real solver calls

`trace.json` captures the actual 398 calls to `amd_l_order`, including
polishing. The unchanged C reference driver is linked with `driver/trace.c`
and `--wrap=amd_l_order`; every input pattern and returned permutation is
recorded. The vendored source and original solver goldens are unchanged.
Run `python3 scripts/check_amd.py --check-trace` after building the original
O2 reference to compare all calls again. `--record-trace` creates a trace
only if an existing trace has the same contents. The trace build uses
`jobscope` and the original O2 object and static library.

The first generator rebuilt 395 patterns, including 32 inputs that setup
rejects before ordering. The actual driver has 363 cases with an ordering
call. Thirteen repeated full setups and 22 polishing calls add 35 calls:
395 - 32 + 35 = 398. Rust matches all 398 captured permutations.

The port skill's `parity.py` also checks this trace: 14,299 permutation
indices and 398 status codes, zero failures, and zero worst error or ULP
distance. The report is `trace_parity.json`. To repeat that check, project
`trace.json` to an object with arrays `p` and `status` in call order. Set
`OSQP_AMD_TRACE_CANDIDATE` to export the same object from the Rust trace
test. Compare them with zero rtol, atol, and ULP bounds. Report paths use
file names only; hashes bind the actual input bytes.

## Transpose counterexample

The property that A and A' have the same permutation is false
for the pinned C implementation. `transpose_counterexample.json` holds a
22-node input and its transpose, with both C build outputs. They differ
with default controls and with aggressive absorption disabled. AMD_1
inserts upper and lower entries in different orders; this can change a
tie break even though A+A' is the same pattern. Rust matches C separately
in both orientations. A unit test preserves that evidence.

The property test checks that the output is a permutation; it does not
compare A with A'. No tolerance or parity test is weakened: the removed
comparison measured a property the C code does not have.
