#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
set -eu
case "${1:-}" in
    ''|--build-only) ;;
    *) echo 'Use no argument or --build-only.' >&2; exit 1 ;;
esac
export RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2 LC_ALL=C PYTHONDONTWRITEBYTECODE=1
REPO=$(realpath "$(dirname "$0")/..")
BUILD_ROOT=${OSQP_LINSYS_BUILD_ROOT:-$HOME/.cache/osqp-rs/linsys-builds}
case "$BUILD_ROOT" in /*) ;; *) echo 'Use an absolute build path.' >&2; exit 1 ;; esac
case "$BUILD_ROOT/" in "$REPO/"*) echo 'Build outside the repo.' >&2; exit 1 ;; esac
mkdir -p "$BUILD_ROOT"
run_build() {
    if command -v jobscope >/dev/null 2>&1; then jobscope "$@"; else "$@"; fi
}
if [ "${1:-}" != --build-only ]; then
    python3 "$REPO/scripts/gen_linsys_cases.py"
fi
for LEVEL in O0 O2 coverage; do
    FLAGS="-$LEVEL -ffp-contract=off"
    if [ "$LEVEL" = coverage ]; then FLAGS='-O0 -ffp-contract=off --coverage'; fi
    echo "Configure $LEVEL"
    if ! run_build cmake -S "$REPO/reference/linsys/driver" -B "$BUILD_ROOT/$LEVEL" \
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
        -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
        -DCMAKE_BUILD_TYPE=None -DCMAKE_C_FLAGS="$FLAGS" \
        -DREFERENCE_C_FLAGS="$FLAGS" \
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
        -DFETCHCONTENT_SOURCE_DIR_QDLDL="$REPO/vendor/osqp/qdldl" \
        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
        -DOSQP_BUILD_SHARED_LIB=OFF -DOSQP_BUILD_STATIC_LIB=ON \
        -DOSQP_BUILD_DEMO_EXE=OFF -DOSQP_BUILD_UNITTESTS=OFF \
        -DOSQP_ALGEBRA_BACKEND=builtin -DOSQP_USE_FLOAT=OFF -DOSQP_USE_LONG=ON \
        -DOSQP_ENABLE_PRINTING=OFF -DOSQP_ENABLE_PROFILING=OFF \
        -DOSQP_ENABLE_INTERRUPT=OFF -DOSQP_CODEGEN=OFF -DOSQP_ENABLE_DERIVATIVES=OFF \
        > "$BUILD_ROOT/configure-$LEVEL.log" 2>&1; then
        tail -n 50 "$BUILD_ROOT/configure-$LEVEL.log" >&2
        exit 1
    fi
    echo "Build $LEVEL"
    if ! run_build cmake --build "$BUILD_ROOT/$LEVEL" --clean-first -j2 -v > "$BUILD_ROOT/build-$LEVEL.log" 2>&1; then
        tail -n 50 "$BUILD_ROOT/build-$LEVEL.log" >&2
        exit 1
    fi
done
if [ "${1:-}" != --build-only ]; then
    echo "Record"
    run_build python3 "$REPO/scripts/check_linsys.py" --record --build-root "$BUILD_ROOT"
fi
