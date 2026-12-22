#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
set -eu
export RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2 LC_ALL=C
REPO=$(realpath "$(dirname "$0")/..")
BUILD_ROOT=${OSQP_REFERENCE_BUILD_ROOT:-$HOME/.cache/osqp-rs/reference-builds}
case "$BUILD_ROOT" in /*) ;; *) echo 'Use an absolute build path.' >&2; exit 1 ;; esac
mkdir -p "$BUILD_ROOT"
python3 "$REPO/scripts/gen_corpus.py"
for LEVEL in O0 O2; do
    BUILD="$BUILD_ROOT/$LEVEL"
    cmake -S "$REPO/reference/driver" -B "$BUILD" \
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
        -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
        -DCMAKE_BUILD_TYPE=None -DCMAKE_C_FLAGS="-$LEVEL -ffp-contract=off" \
        -DREFERENCE_C_FLAGS="-$LEVEL -ffp-contract=off" \
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
        -DFETCHCONTENT_SOURCE_DIR_QDLDL="$REPO/vendor/osqp/qdldl" \
        -DFETCHCONTENT_FULLY_DISCONNECTED=ON \
        -DOSQP_BUILD_SHARED_LIB=OFF -DOSQP_BUILD_STATIC_LIB=ON \
        -DOSQP_BUILD_DEMO_EXE=OFF -DOSQP_BUILD_UNITTESTS=OFF \
        -DOSQP_ALGEBRA_BACKEND=builtin -DOSQP_USE_FLOAT=OFF -DOSQP_USE_LONG=ON \
        -DOSQP_ENABLE_PRINTING=OFF -DOSQP_ENABLE_PROFILING=OFF \
        -DOSQP_ENABLE_INTERRUPT=OFF -DOSQP_CODEGEN=OFF -DOSQP_ENABLE_DERIVATIVES=OFF \
        > "$BUILD_ROOT/configure-$LEVEL.log" 2>&1
    # A clean build makes the verbose log complete on each run.
    if ! cmake --build "$BUILD" --clean-first -j2 -v > "$BUILD_ROOT/build-$LEVEL.log" 2>&1; then
        cat "$BUILD_ROOT/build-$LEVEL.log" >&2
        exit 1
    fi
done
python3 "$REPO/scripts/check_reference.py" --record --build-root "$BUILD_ROOT"
python3 "$REPO/scripts/coverage_report.py"
python3 "$REPO/scripts/check_reference.py" --build-root "$BUILD_ROOT"
