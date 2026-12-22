#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check AMD source, case, output, coverage, and repeat-run evidence."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from check_qdldl import compare, digest, run
from gen_amd_cases import ROUTINES, SOURCE

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "reference/amd"
# Use the memory-limiting wrapper where it is installed, as the freeze scripts do.
JOBSCOPE = ["jobscope"] if shutil.which("jobscope") else []
BUILD_ROOT = Path.home() / ".cache/osqp-rs/amd-builds"


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def values(value):
    if isinstance(value, dict):
        return sum(values(v) for v in value.values())
    if isinstance(value, list):
        return sum(values(v) for v in value)
    return 1


def files(root):
    return {
        p.relative_to(root).as_posix()
        for folder in ("cases", "golden/O0", "golden/O2")
        for p in (root / folder).glob("*.txt")
    } | {
        "driver/CMakeLists.txt",
        "driver/amd_driver.c",
        "ROUTINES.json",
        "CORPUS.json",
        "BUILD.json",
        "spread.json",
        "coverage.json",
        "coverage_reasons.json",
    }


def spread(root):
    stats = {
        name: {
            "cases": 0,
            "values": 0,
            "nan_only_differences": 0,
            "failures": 0,
            "max_ulp": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
        }
        for name in ROUTINES
    }
    cases = sorted((root / "cases").glob("*.txt"))
    for case in cases:
        a, b = [
            json.loads((root / f"golden/{level}" / case.name).read_text())
            for level in ("O0", "O2")
        ]
        compare(a, b)
        for name, (_, field) in ROUTINES.items():
            if field in a:
                stats[name]["cases"] += 1
                stats[name]["values"] += values(a[field])
                stats[name]["nan_only_differences"] += compare(a[field], b[field])
    if len(cases) < 300 or any(s["cases"] < 300 for s in stats.values()):
        raise ValueError("Need at least 300 cases per routine")
    return {
        "cases": len(cases),
        "routines": stats,
        "rule": "Every integer and double bit is exact; NaNs compare as a class.",
    }


def check_builds(build):
    for level in ("O0", "O2"):
        commands = json.loads((build / level / "compile_commands.json").read_text())
        if len(commands) != 11:
            raise ValueError(
                "Expected nine AMD sources, SuiteSparse config, and the driver"
            )
        for item in commands:
            if (
                re.findall(r"(?<!\S)-O\S+", item["command"]) != [f"-{level}"]
                or "-ffp-contract=off" not in item["command"]
            ):
                raise ValueError("Invalid AMD reference flags")
        config = (build / level / "osqp_configure.h").read_text()
        if (
            "#define OSQP_USE_LONG\n" not in config
            or "#define OSQP_USE_FLOAT" in config
        ):
            raise ValueError("AMD reference types differ")


def coverage(root, build):
    for path in (build / "coverage").rglob("*.gcda"):
        path.unlink()
    for case in sorted((root / "cases").glob("*.txt")):
        run(build / "coverage/amd_driver", case, build / "coverage/output.txt")
    sources = {}
    for stem, _ in ROUTINES.values():
        source = SOURCE + f"amd_{stem}.c"
        gcno = next((build / "coverage").rglob(f"amd_{stem}.c.gcno"))
        data = json.loads(
            subprocess.check_output(
                [
                    "gcov",
                    "--json-format",
                    "--branch-probabilities",
                    "--stdout",
                    str(gcno),
                ],
                text=True,
            )
        )
        entry = next(f for f in data["files"] if f["file"].endswith(f"/amd_{stem}.c"))
        lines = entry["lines"]
        branches = [b for line in lines for b in line.get("branches", [])]
        # Reasons are reviewed against the exact pinned source line.
        reasons_path = root / "coverage_reasons.json"
        reasons = (
            json.loads(reasons_path.read_text()).get(f"amd_{stem}.c", {})
            if reasons_path.exists()
            else {}
        )
        gaps = [
            {
                "line": line["line_number"],
                "reason": reasons.get(str(line["line_number"]), ""),
            }
            for line in lines
            if line["count"] == 0
        ]
        functions = [
            {"function": f["name"], "calls": f["execution_count"]}
            for f in entry["functions"]
        ]
        sources[source] = {
            "sha256": digest(REPO / source),
            "lines": len(lines),
            "lines_reached": sum(v["count"] > 0 for v in lines),
            "branches": len(branches),
            "branches_reached": sum(v["count"] > 0 for v in branches),
            "functions": functions,
            "unreached_lines": gaps,
            "branch_counts": [
                {
                    "line": line["line_number"],
                    "counts": [b["count"] for b in line["branches"]],
                }
                for line in lines
                if line.get("branches")
            ],
        }
    report = {
        "flags": "-O0 -ffp-contract=off --coverage",
        "files": sources,
        "unexplained": sum(
            not gap["reason"]
            for data in sources.values()
            for gap in data["unreached_lines"]
        ),
    }
    save(root / "coverage.json", report)
    return report


def validate_coverage(root):
    report = json.loads((root / "coverage.json").read_text())
    expected = {SOURCE + f"amd_{stem}.c" for stem, _ in ROUTINES.values()}
    if set(report["files"]) != expected:
        raise ValueError("Coverage source set differs")
    for name, data in report["files"].items():
        if data["sha256"] != digest(REPO / name):
            raise ValueError("Coverage source hash differs")
        for gap in data["unreached_lines"]:
            if not gap.get("reason", "").strip():
                raise ValueError("Missing coverage reason")
        if any(f["calls"] == 0 for f in data["functions"]):
            raise ValueError("Unexplained uncalled AMD function")
    if report["unexplained"] != 0:
        raise ValueError("Unexplained coverage lines")


def record(root, build):
    check_builds(build)
    for level in ("O0", "O2"):
        (root / f"golden/{level}").mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="amd-freeze-") as folder:
            for case in sorted((root / "cases").glob("*.txt")):
                data = run(build / level / "amd_driver", case, Path(folder) / "output")
                target = root / f"golden/{level}" / case.name
                if target.exists() and target.read_bytes() != data:
                    raise ValueError(f"Existing golden differs: {case.name}")
                if not target.exists():
                    target.write_bytes(data)
    save(root / "spread.json", spread(root))
    sources = sorted(
        {SOURCE + f"amd_{stem}.c" for stem, _ in ROUTINES.values()}
        | {SOURCE + "SuiteSparse_config.c"}
    )
    sources += [
        str(p.relative_to(REPO))
        for p in (REPO / SOURCE).parent.joinpath("include").glob("*.h")
    ]
    sources += ["scripts/gen_amd_cases.py", "scripts/check_qdldl.py"]
    save(
        root / "BUILD.json",
        {
            "version": "AMD 2.4.6 in OSQP 1.0.0",
            "compiler": subprocess.check_output(
                ["gcc", "--version"], text=True
            ).splitlines()[0],
            "flags": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
            "types": ["long long", "double"],
            "source_sha256": {name: digest(REPO / name) for name in sources},
        },
    )
    result = coverage(root, build)
    print(f"AMD coverage: {result['unexplained']} unexplained lines")
    (root / "MANIFEST.sha256").write_text(
        "".join(f"{digest(root / name)}  {name}\n" for name in sorted(files(root)))
    )
    check(root, build)


def check(root, build):
    # Check reasons before hashes so the corruption self-test identifies the
    # semantic failure even though coverage is also bound by the manifest.
    validate_coverage(root)
    records = [
        line.split("  ", 1)
        for line in (root / "MANIFEST.sha256").read_text().splitlines()
    ]
    if any(len(r) != 2 or not re.fullmatch(r"[0-9a-f]{64}", r[0]) for r in records):
        raise ValueError("Invalid manifest")
    names = [n for _, n in records]
    if len(names) != len(set(names)) or any(
        Path(n).is_absolute() or ".." in Path(n).parts for n in names
    ):
        raise ValueError("Invalid manifest paths")
    missing = sum(not (root / n).is_file() for n in names)
    mismatches = sum(
        (root / n).is_file() and digest(root / n) != sha for sha, n in records
    )
    if missing or mismatches:
        raise ValueError(f"{missing} missing, {mismatches} hash mismatches")
    if set(names) != files(root):
        raise ValueError("Manifest file set differs")
    report = spread(root)
    if report != json.loads((root / "spread.json").read_text()):
        raise ValueError("Spread report differs")
    registry = json.loads((root / "ROUTINES.json").read_text())
    if {r["c_function"] for r in registry["routines"]} != set(ROUTINES):
        raise ValueError("Routine registry differs")
    for name, sha in json.loads((root / "BUILD.json").read_text())[
        "source_sha256"
    ].items():
        if digest(REPO / name) != sha:
            raise ValueError("Pinned source hash differs")
    proof = json.loads((root / "parity.json").read_text())
    tolerance = json.loads((REPO / "reference/tolerances.json").read_text())["amd"]
    expected = {
        "MANIFEST.sha256": digest(root / "MANIFEST.sha256"),
        "trace.json": digest(root / "trace.json"),
        "../tolerances.json:amd": hashlib.sha256(
            json.dumps(tolerance, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
    }
    if proof["inputs_sha256"] != expected:
        raise ValueError("Rust parity report input hashes differ")
    check_builds(build)
    with tempfile.TemporaryDirectory(prefix="amd-check-") as folder:
        for level in ("O0", "O2"):
            for case in sorted((root / "cases").glob("*.txt")):
                a = run(build / level / "amd_driver", case, Path(folder) / "a")
                b = run(build / level / "amd_driver", case, Path(folder) / "b")
                if a != b or a != (root / f"golden/{level}" / case.name).read_bytes():
                    raise ValueError(f"Rerun differs: {level}/{case.name}")
    print(
        f"{len(ROUTINES)} routines, {report['cases']} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )
    for name, stat in report["routines"].items():
        print(f"{name}: {stat['cases']} cases, {stat['values']} values, 0 mismatched")


def self_test(root, build):
    check(root, build)
    with tempfile.TemporaryDirectory(prefix="amd-self-test-") as folder:
        copy = Path(folder) / "copy"
        shutil.copytree(root, copy)
        golden = next((copy / "golden/O2").glob("*.txt"))
        original = golden.read_bytes()
        golden.write_bytes(bytes([original[0] ^ 1]) + original[1:])
        for fault, expected in (
            ("changed golden byte", "1 hash mismatches"),
            ("missing case", "1 missing"),
            ("removed coverage reason", "Missing coverage reason"),
        ):
            if fault == "missing case":
                golden.write_bytes(original)
                removed = next((copy / "cases").glob("*.txt"))
                data = removed.read_bytes()
                removed.unlink()
            elif fault == "removed coverage reason":
                removed.write_bytes(data)
                report = json.loads((copy / "coverage.json").read_text())
                gap = next(
                    g for f in report["files"].values() for g in f["unreached_lines"]
                )
                del gap["reason"]
                save(copy / "coverage.json", report)
            result = subprocess.run(
                [
                    sys.executable,
                    str(Path(__file__).resolve()),
                    "--root",
                    str(copy),
                    "--build-root",
                    str(build),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if result.returncode != 1 or expected not in result.stderr:
                raise ValueError(f"Self-test failed: {fault}")
            print(f"self-test {fault}: exit 1 ({result.stderr.strip()})")
    print("self-test passed: 3 faults detected")


def trace(root, build, reference_build, record_trace):
    """Capture real solver calls without changes to any pinned source."""
    build.mkdir(parents=True, exist_ok=True)
    oracle = reference_build / "O2"
    source = root / "driver/trace.c"
    driver = build / "trace_driver"
    subprocess.run(
        [
            *JOBSCOPE,
            "/usr/bin/gcc",
            "-O2",
            "-ffp-contract=off",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-pedantic",
            "-I" + str(REPO / SOURCE / "../include"),
            "-I" + str(REPO / "vendor/osqp/include/public"),
            "-I" + str(oracle / "osqp/include/public"),
            str(source),
            str(oracle / "CMakeFiles/ref_driver.dir/ref_driver.c.o"),
            str(oracle / "osqp/out/libosqpstatic.a"),
            "-Wl,--wrap=amd_l_order",
            "-lm",
            "-o",
            str(driver),
        ],
        check=True,
        env=dict(os.environ, CARGO_BUILD_JOBS="2", RAYON_NUM_THREADS="2"),
    )
    calls = []
    with tempfile.TemporaryDirectory(prefix="amd-trace-") as folder:
        folder = Path(folder)
        for case in sorted((REPO / "reference/corpus").glob("*.txt")):
            log = folder / "calls.jsonl"
            log.write_text("")
            subprocess.run(
                [str(driver), str(case), str(folder / "output")],
                env=dict(os.environ, OSQP_AMD_TRACE=str(log)),
                check=True,
                capture_output=True,
            )
            for index, line in enumerate(log.read_text().splitlines()):
                calls.append(dict(case=case.name, call=index, **json.loads(line)))
    if len(calls) != 398:
        raise ValueError(
            f"Expected 398 original solver ordering calls, got {len(calls)}"
        )
    report = {
        "calls": calls,
        "source_sha256": {
            str(p.relative_to(REPO)): digest(p)
            for p in [source, REPO / "reference/driver/ref_driver.c"]
        },
        "corpus_manifest_sha256": digest(REPO / "reference/MANIFEST.sha256"),
        "flags": "-O2 -ffp-contract=off -Wl,--wrap=amd_l_order",
        "note": "Real setup and polishing calls; NULL controls; vendor source unchanged.",
    }
    path = root / "trace.json"
    if record_trace:
        if path.exists() and json.loads(path.read_text()) != report:
            raise ValueError("Existing trace differs; do not overwrite the oracle")
        save(path, report)
    elif report != json.loads(path.read_text()):
        raise ValueError("Original solver ordering trace differs")
    print(f"AMD solver trace: {len(calls)} calls, rerun identical")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_AMD_BUILD_ROOT", BUILD_ROOT)),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--check-trace", action="store_true")
    mode.add_argument("--record-trace", action="store_true")
    parser.add_argument(
        "--reference-build-root",
        type=Path,
        default=Path(
            os.environ.get(
                "OSQP_REFERENCE_BUILD_ROOT",
                Path.home() / ".cache/osqp-rs/reference-builds",
            )
        ),
    )
    args = parser.parse_args()
    try:
        if args.check_trace or args.record_trace:
            trace(
                args.root.resolve(),
                args.build_root.resolve(),
                args.reference_build_root.resolve(),
                args.record_trace,
            )
        else:
            action = record if args.record else self_test if args.self_test else check
            action(args.root.resolve(), args.build_root.resolve())
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        subprocess.SubprocessError,
    ) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
