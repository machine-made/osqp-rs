#!/bin/sh
# SPDX-License-Identifier: Apache-2.0
# Build the speed driver at -O2 and at -O3. The output folder is outside the repo.
set -eu
export LC_ALL=C
REPO=$(realpath "$(dirname "$0")/..")
BUILD_ROOT=${OSQP_SPEED_BUILD_ROOT:?Set OSQP_SPEED_BUILD_ROOT to an absolute folder.}
case "$BUILD_ROOT" in
    /*) ;;
    *) echo "Use an absolute build path." >&2; exit 1 ;;
esac
case "$BUILD_ROOT" in
    "$REPO" | "$REPO"/*) echo "The build folder is inside the repository." >&2; exit 1 ;;
esac
gcc --version
mkdir -p "$BUILD_ROOT"
for LEVEL in O2 O3; do
    BUILD="$BUILD_ROOT/$LEVEL"
    mkdir -p "$BUILD"
    cat > "$BUILD/CMakeLists.txt" <<EOF
cmake_minimum_required(VERSION 3.19)
project(osqp_speed C)
if(NOT REFERENCE_C_FLAGS MATCHES "^(-O2 -ffp-contract=off|-O3 -ffp-contract=off)\$")
  message(FATAL_ERROR "Set the speed C flags.")
endif()
set(CMAKE_PROJECT_INCLUDE "$REPO/reference/driver/flags.cmake")
add_subdirectory("$REPO/vendor/osqp" osqp)
add_executable(speed_driver "$REPO/reference/perf/speed_driver.c")
target_compile_options(speed_driver PRIVATE -Wall -Wextra -Werror -pedantic)
target_link_libraries(speed_driver PRIVATE osqpstatic m)
EOF
    if ! cmake -S "$BUILD" -B "$BUILD" \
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
        > "$BUILD_ROOT/configure-$LEVEL.log" 2>&1; then
        cat "$BUILD_ROOT/configure-$LEVEL.log" >&2
        exit 1
    fi
    if ! cmake --build "$BUILD" --clean-first -j2 -v > "$BUILD_ROOT/build-$LEVEL.log" 2>&1; then
        cat "$BUILD_ROOT/build-$LEVEL.log" >&2
        exit 1
    fi
    python3 - "$BUILD_ROOT/build-$LEVEL.log" "-$LEVEL" <<'PY'
import sys
path, flag = sys.argv[1], sys.argv[2]
bad = 0
seen = 0
for line in open(path, encoding="utf-8", errors="replace"):
    words = line.split()
    if "/usr/bin/gcc" not in words or "-c" not in words:
        continue
    seen += 1
    levels = [word for word in words if word.startswith("-O")]
    if levels != [flag] or "-ffp-contract=off" not in words:
        print(line.rstrip())
        bad += 1
if bad or seen == 0:
    sys.exit(f"flag check failed: bad={bad} lines={seen}")
print(f"flag_check {flag} lines {seen}")
PY
    echo "built $BUILD/speed_driver"
done
