<!-- SPDX-License-Identifier: Apache-2.0 -->
# Heavy checks

No hosted runner starts these checks. Run the commands by hand from the repository root:

```sh
bash scripts/heavy_checks.sh fuzz 300
bash scripts/heavy_checks.sh mutants
```

Fuzzing runs `read_case`, `csc_new`, `amd_order`, `solve`, and `solve_calls`, one after another.
Each target starts from its saved corpus and runs for 300 seconds by default.
The log ends with `RESULT: OK` only when all targets pass and `fuzz/artifacts/` has no files.
A failure ends with `RESULT: FAIL` and lists any artifact paths.

Mutation checks run all eight shards, one after another, with a 300-second timeout for each mutant.
Each shard prints counts for caught, missed, unviable, and timed-out mutants, followed by the missed mutant names.
`RESULT: DONE` means the shards finished; missed mutants and timeouts remain findings that need review.
Tool or baseline failures end with `RESULT: FAIL`.
The final shard's files remain in `mutants.out/`; each shard's summary and missed names remain in the log.

Use `mutants 0` through `mutants 7` for one shard, or `all` for fuzzing followed by all shards.
Add `--dry-run` to print the planned commands and tool checks without installing tools or running checks.

Logs appear in the terminal and in `$HOME/osqp-heavy-run/`.
Names start with `fuzz-` or `mutants-`, followed by the UTC date, time, and process number.

The script uses stable Rust for mutation checks and tool installs.
The fuzz nightly is `FUZZ_TOOLCHAIN` at the top of the script.
It installs that nightly through `rustup` when missing.
When fuzzing ends, also after a failure, the script removes the nightly and `cargo-fuzz` it installed, and keeps any that were there before.
It installs missing `cargo-fuzz`, `cargo-nextest`, and `cargo-mutants` through `cargo install --locked`.
Each cargo command runs under `nice -n 19`, with `RAYON_NUM_THREADS=2` and `CARGO_BUILD_JOBS=2`.

## Kani

Kani 0.68.0 builds with nightly-2026-08-21 (rustc 1.100.0-nightly), which meets the `rust-version` of the crate.

```sh
cargo install --locked kani-verifier --version 0.68.0
cargo kani setup
cargo kani --output-format=terse
```

## Miri

proptest reads its saved-failures file at start, which needs the working directory.
Miri blocks host access unless isolation is off.
Miri looks for undefined behaviour, so it uses 16 cases per property; the normal test run keeps the full count.

```sh
rustup toolchain install nightly-2026-11-09 --profile minimal --component miri
export MIRIFLAGS=-Zmiri-disable-isolation PROPTEST_CASES=16
cargo +nightly-2026-11-09 miri setup
cargo +nightly-2026-11-09 miri test --locked --features internals --test properties --test determinism --test solver_properties
```
