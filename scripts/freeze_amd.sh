#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
set -eu
case "${1:-}" in ''|--build-only) ;; *) echo 'Use no argument or --build-only.' >&2; exit 1 ;; esac
export RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2 LC_ALL=C PYTHONDONTWRITEBYTECODE=1
REPO=$(realpath "$(dirname "$0")/..")
BUILD_ROOT=${OSQP_AMD_BUILD_ROOT:-$HOME/.cache/osqp-rs/amd-builds}
case "$BUILD_ROOT" in /*) ;; *) echo 'Use an absolute build path.' >&2; exit 1 ;; esac
case "$BUILD_ROOT/" in "$REPO/"*) echo 'Build outside the repo.' >&2; exit 1 ;; esac
mkdir -p "$BUILD_ROOT"
run_build() {
    if command -v jobscope >/dev/null 2>&1; then jobscope "$@"; else "$@"; fi
}
if [ "${1:-}" != --build-only ]; then python3 "$REPO/scripts/gen_amd_cases.py"; fi
for LEVEL in O0 O2 coverage; do
    FLAGS="-$LEVEL -ffp-contract=off"
    if [ "$LEVEL" = coverage ]; then FLAGS='-O0 -ffp-contract=off --coverage'; fi
    run_build cmake -S "$REPO/reference/amd/driver" -B "$BUILD_ROOT/$LEVEL" \
        -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_BUILD_TYPE=None \
        -DCMAKE_C_FLAGS="$FLAGS" -DCMAKE_EXPORT_COMPILE_COMMANDS=ON > "$BUILD_ROOT/configure-$LEVEL.log" 2>&1
    if ! run_build cmake --build "$BUILD_ROOT/$LEVEL" --clean-first -j2 -v > "$BUILD_ROOT/build-$LEVEL.log" 2>&1; then
        tail -n 50 "$BUILD_ROOT/build-$LEVEL.log" >&2
        exit 1
    fi
done
if [ "${1:-}" != --build-only ]; then python3 "$REPO/scripts/check_amd.py" --record --build-root "$BUILD_ROOT"; fi
