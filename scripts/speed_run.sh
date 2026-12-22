#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
set -euo pipefail

if [[ $# != 2 ]]; then
    echo 'Usage: bash scripts/speed_run.sh OUTPUT_DIR WORK_DIR' >&2
    echo 'WORK_DIR must be outside the repository. Python needs scipy.' >&2
    exit 2
fi
repo=$(realpath "$(dirname "${BASH_SOURCE[0]}")/..")
out=$(realpath -m "$1")
work=$(realpath -m "$2")
case "$work" in
    "$repo"|"$repo"/*) echo 'WORK_DIR must be outside the repository.' >&2; exit 2 ;;
esac
# Take the lock before the check, so two calls cannot both pass it.
exec 9>"$HOME/.heavy.lock"
flock 9
if [[ -e "$out/run1.json" || -e "$out/run2.json" ]]; then
    echo 'Use a new output directory to preserve previous measurements.' >&2
    exit 2
fi
export OMP_NUM_THREADS=1 RAYON_NUM_THREADS=2 CARGO_BUILD_JOBS=2
export OSQP_SPEED_BUILD_ROOT="$work/build" OSQP_REAL_DATA_CACHE="$work/cache"
export LC_ALL=C
# Use the memory-limiting wrapper where it is installed, as the freeze scripts do.
limited() {
    if command -v jobscope >/dev/null 2>&1; then jobscope "$@"; else "$@"; fi
}
mkdir -p "$out" "$OSQP_REAL_DATA_CACHE"
cd "$repo"
python3 -c 'import scipy'
# A checkout with edited files is recorded as "<commit>-dirty".
revision=${OSQP_SPEED_COMMIT:-$(git describe --always --abbrev=40 --dirty --exclude='*')}
printf '%s\n' "$revision" > "$out/commit.txt"
lscpu > "$out/cpu.txt"
limited bash scripts/build_speed_drivers.sh > "$out/build-c.log" 2>&1
limited cargo build --release --locked --example speed_vs_c > "$out/build-rust.log" 2>&1
limited python3 scripts/real_data_parity.py fetch > "$out/fetch.log" 2>&1
limited python3 - "$repo" "$work" <<'PY'
import json
import sys
from pathlib import Path

repo, work = map(Path, sys.argv[1:])
sys.path.insert(0, str(repo / "scripts"))
import mat_to_case
import real_data_parity

manifest = json.loads((repo / "reference/real_data_manifest.json").read_text())
recorded = json.loads((repo / "reference/parity/real_data.json").read_text())
cases = work / "cases"
cases.mkdir(exist_ok=True)
pairs, short = [], []
for item in recorded["pairs"]:
    name = f'{item["problem"]}__{item["variant"]}'
    entry = {"name": name, "filter_seconds": item["c_seconds"]}
    (short if item["c_seconds"] < 0.001 else pairs).append(entry)
selected = {item["name"] for item in pairs}
for problem in manifest["problems"]:
    name = problem["name"]
    variants = [v for v in manifest["variants"] if f'{name}__{v["name"]}' in selected]
    if not variants:
        continue
    data = mat_to_case.load_mat(work / "cache/mats" / f"{name}.mat")
    for variant in variants:
        text = mat_to_case.render_case(
            data.n, data.m, data.p, data.q, data.a, data.l, data.u,
            real_data_parity.settings_of(variant),
        )
        (cases / f'{name}__{variant["name"]}.txt').write_text(text)
(work / "candidates.json").write_text(json.dumps({"pairs": pairs, "recorded_short": short}))
PY
limited python3 scripts/gen_scaling_cases.py --out "$work/generated" > "$out/generated.sha256"
args=(--candidates "$work/candidates.json" --cases "$work/cases"
    --generated "$work/generated" --rust "$repo/target/release/examples/speed_vs_c"
    --c-o2 "$work/build/O2/speed_driver" --c-o3 "$work/build/O3/speed_driver"
    --rustc-version "$(rustc --version)" --gcc-version "$(gcc --version | head -n 1)"
    --commit "$revision")
limited python3 scripts/speed_vs_c.py --self-test "${args[@]}" > "$out/self-test.log" 2>&1
for run in 1 2; do
    limited python3 scripts/speed_vs_c.py "${args[@]}" --out "$out/run$run.json" > "$out/run$run.log" 2>&1
done
python3 scripts/speed_vs_c.py --first "$out/run1.json" --second "$out/run2.json" \
    --out "$out/speed_vs_c.json" --markdown "$out/PERFORMANCE.md"
