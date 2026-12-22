# Contributing

## Pull requests

Send all changes as pull requests. Do not push to `main`.

## Gates

Each pull request must pass `bash scripts/check.sh`. No hosted runner starts
it, so run it on your machine and put its last lines in the pull request. A
maintainer runs it again before a merge, with `scripts/check.sh semver` and
`scripts/secret_scan.sh`, which scans the new commits.

`check.sh` needs Rust stable and 1.99.1, `cargo-nextest`, `cargo-deny`, `pipx`,
gcc, g++, CMake 3.19 or later, make and Python 3.12 or later.

## Port code

This project is a Rust port of OSQP. Before you add or change port code:

1. Freeze a reference from the original C code. The reference holds the
   inputs and the outputs of the original.
2. Show that the Rust code gives the same outputs as the original, with the
   tolerance stated for each output.

A pull request that has no frozen reference and no parity result is not
accepted.

## Licence

Your contribution is licensed under Apache-2.0, the licence of this project.
