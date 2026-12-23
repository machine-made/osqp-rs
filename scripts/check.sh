#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Run the gate of this repository on your own machine. No hosted runner is used.
# From any folder: bash scripts/check.sh [lint|rust|msrv|reference|semver BASE|all]
# "all" is the default. It runs every part except semver, which needs a base revision.
# `mise run check` runs the rust part, which needs no C build.
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
export RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2 PYTHONDONTWRITEBYTECODE=1
# Tests keep debug assertions and overflow checks, but run optimized: one
# corpus test needs minutes without this.
export CARGO_PROFILE_TEST_OPT_LEVEL=2
MSRV=1.99.1

lint() {
    pipx run ruff==0.17.3 check scripts
    pipx run ruff==0.17.3 format --check scripts
    local script
    for script in scripts/freeze_*.sh; do sh -n "$script"; done
    for script in scripts/check.sh scripts/heavy_checks.sh scripts/secret_scan.sh scripts/speed_run.sh; do
        bash -n "$script"
    done
    python3 -I scripts/check_public_text.py --self-test
}

rust() {
    cargo fmt --all -- --check
    cargo clippy --locked --workspace --all-targets --all-features -- -D warnings
    cargo nextest run --locked --workspace --all-features
    cargo test --locked --doc --workspace --all-features
    cargo nextest run --locked --workspace --no-default-features
    cargo deny check
    RUSTDOCFLAGS="-D warnings -D rustdoc::broken_intra_doc_links" \
        cargo doc --locked --workspace --no-deps --all-features
    python3 scripts/test_check_rules.py
    python3 -I scripts/check_rules.py .
    python3 -I scripts/check_public_text.py
    python3 -I scripts/test_real_data_scripts.py
    local example
    for example in quickstart infeasible update_and_warm_start; do
        cargo run --locked --example "$example"
    done
}

msrv() {
    cargo +"$MSRV" test --locked --all-features
}

# Build the C routines again and compare them with the saved outputs. Nothing is recorded.
# The whole-solver reference has its own script, freeze_reference.sh, which records its machine.
reference() {
    local name
    for name in kernels qdldl kkt amd linsys; do
        sh "scripts/freeze_$name.sh" --build-only
    done
    python3 scripts/check_kernels.py
    python3 scripts/check_kernels.py --self-test
    python3 scripts/check_kkt.py --check-qdldl
    python3 scripts/check_kkt.py --check-qdldl --self-test
    python3 scripts/check_kkt.py
    python3 scripts/check_kkt.py --self-test
    python3 scripts/check_amd.py
    python3 scripts/check_amd.py --self-test
    python3 scripts/check_linsys.py
    python3 scripts/check_linsys.py --self-test
}

# Without --release-type, an unchanged 0.0.x version means "major" and every check is skipped.
semver() {
    cargo semver-checks --all-features --baseline-rev "$1" --release-type minor
}

case "${1:-all}" in
    lint | rust | msrv | reference) "$1" ;;
    semver) semver "${2:?Give the base revision, for example origin/main.}" ;;
    all)
        lint
        rust
        msrv
        reference
        ;;
    *)
        echo 'Usage: bash scripts/check.sh [lint|rust|msrv|reference|semver BASE|all]' >&2
        exit 2
        ;;
esac
echo 'RESULT: OK'
