#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check QDLDL hashes, compiler spread, and repeat runs."""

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

REPO = Path(__file__).resolve().parents[1]
BUILD_ROOT = Path.home() / ".cache/osqp-rs/qdldl-builds"
FIELDS = {
    "QDLDL_etree": ("sum_lnz", "lnz", "etree"),
    "QDLDL_factor": ("factor_code", "lp", "li", "lx", "d", "dinv"),
    "QDLDL_Lsolve": ("lsolve",),
    "QDLDL_Ltsolve": ("ltsolve",),
    "QDLDL_solve": ("solve",),
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def files(root):
    return {
        p.relative_to(root).as_posix()
        for folder in ("cases", "golden/O0", "golden/O2")
        for p in (root / folder).glob("*.txt")
    } | {"driver/CMakeLists.txt", "driver/qdldl_driver.c", "spread.json", "BUILD.json"}


def compare(a, b):
    if type(a) is not type(b):
        raise ValueError("Output types differ")
    if isinstance(a, dict):
        if a.keys() != b.keys():
            raise ValueError("Output fields differ")
        return sum(compare(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            raise ValueError("Output lengths differ")
        return sum(compare(x, y) for x, y in zip(a, b))
    if a == b:
        return 0
    if isinstance(a, str) and all(
        re.fullmatch(r"[0-9a-f]{16}", s)
        and int(s, 16) & 0x7FF0000000000000 == 0x7FF0000000000000
        and int(s, 16) & 0x000FFFFFFFFFFFFF
        for s in (a, b)
    ):
        return 1
    raise ValueError(f"Output differs: {a}, {b}")


def count(value):
    if isinstance(value, list):
        return sum(count(v) for v in value)
    return int(value is not None)


def spread(root):
    routines = {
        name: {
            "cases": 0,
            "values": 0,
            "nan_only_differences": 0,
            "failures": 0,
            "max_ulp": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
        }
        for name in FIELDS
    }
    cases = sorted((root / "cases").glob("*.txt"))
    for case in cases:
        a, b = [
            json.loads((root / f"golden/{level}" / case.name).read_text())
            for level in ("O0", "O2")
        ]
        if set(a) != {k for keys in FIELDS.values() for k in keys}:
            raise ValueError(f"Unexpected output fields: {case.name}")
        for name, keys in FIELDS.items():
            differences = sum(compare(a[k], b[k]) for k in keys)
            called = name == "QDLDL_etree" or (
                a["factor_code"] is not None
                if name == "QDLDL_factor"
                else bool(a[keys[0]])
            )
            if called:
                routines[name]["cases"] += 1
                routines[name]["values"] += sum(count(a[k]) for k in keys)
                routines[name]["nan_only_differences"] += differences
    if len(cases) < 300 or any(v["cases"] < 300 for v in routines.values()):
        raise ValueError("Need at least 300 cases for every routine")
    return {
        "cases": len(cases),
        "builds": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
        "rule": "NaNs compare as a class; every other bit and integer is exact.",
        "routines": routines,
    }


def check_builds(build_root):
    for level in ("O0", "O2"):
        commands = json.loads(
            (build_root / level / "compile_commands.json").read_text()
        )
        if len(commands) != 2:
            raise ValueError("Expected the driver and the pinned C routine")
        for entry in commands:
            if (
                re.findall(r"(?<!\S)-O\S+", entry["command"]) != [f"-{level}"]
                or "-ffp-contract=off" not in entry["command"]
            ):
                raise ValueError("Invalid reference flags")
        types = (build_root / level / "include/qdldl_types.h").read_text()
        for declaration in (
            "long long    QDLDL_int",
            "double  QDLDL_float",
            "unsigned char   QDLDL_bool",
        ):
            if declaration not in types:
                raise ValueError("Reference types differ from the OSQP build")


def run(driver, case, output):
    subprocess.run(
        [str(driver), str(case), str(output)], check=True, capture_output=True
    )
    return output.read_bytes()


def record(root, build_root):
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="qdldl-freeze-") as folder:
        stage = Path(folder)
        shutil.copytree(root / "cases", stage / "cases")
        for level in ("O0", "O2"):
            (stage / f"golden/{level}").mkdir(parents=True)
            for case in sorted((root / "cases").glob("*.txt")):
                run(
                    build_root / level / "qdldl_driver",
                    case,
                    stage / f"golden/{level}" / case.name,
                )
        report = spread(stage)
        for path in stage.glob("golden/*/*.txt"):
            dest = root / path.relative_to(stage)
            if dest.exists() and dest.read_bytes() != path.read_bytes():
                raise ValueError(f"Existing golden differs: {dest.name}")
        for path in stage.glob("golden/*/*.txt"):
            dest = root / path.relative_to(stage)
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists():
                shutil.copyfile(path, dest)
    sources = [
        "vendor/osqp/qdldl/src/qdldl.c",
        "vendor/osqp/qdldl/include/qdldl.h",
        "vendor/osqp/qdldl/configure/qdldl_types.h.in",
        "vendor/osqp/qdldl/configure/qdldl_version.h.in",
    ]
    (root / "BUILD.json").write_text(
        json.dumps(
            {
                "version": "QDLDL 0.1.8 in OSQP 1.0.0",
                "compiler": subprocess.check_output(
                    ["/usr/bin/gcc", "--version"], text=True
                ).splitlines()[0],
                "flags": report["builds"],
                "types": ["long long", "double", "unsigned char"],
                "source_sha256": {s: digest(REPO / s) for s in sources},
            },
            indent=2,
        )
        + "\n"
    )
    (root / "spread.json").write_text(json.dumps(report, indent=2) + "\n")
    (root / "MANIFEST.sha256").write_text(
        "".join(f"{digest(root / name)}  {name}\n" for name in sorted(files(root)))
    )
    check(root, build_root)


def check(root, build_root):
    records = [
        line.split("  ", 1)
        for line in (root / "MANIFEST.sha256").read_text().splitlines()
    ]
    if any(len(r) != 2 or not re.fullmatch(r"[0-9a-f]{64}", r[0]) for r in records):
        raise ValueError("Invalid manifest")
    names = [name for _, name in records]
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
    cases = sorted((root / "cases").glob("*.txt"))
    if any(
        {p.name for p in (root / f"golden/{level}").glob("*.txt")}
        != {p.name for p in cases}
        for level in ("O0", "O2")
    ):
        raise ValueError("Case and golden names differ")
    report = spread(root)
    if report != json.loads((root / "spread.json").read_text()):
        raise ValueError("Spread differs")
    for name, sha in json.loads((root / "BUILD.json").read_text())[
        "source_sha256"
    ].items():
        if digest(REPO / name) != sha:
            raise ValueError("Pinned source hash differs")
    if (root / "parity.json").exists():
        check_parity(root, json.loads((root / "parity.json").read_text()))
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="qdldl-check-") as folder:
        for level in ("O0", "O2"):
            for case in cases:
                a = run(
                    build_root / level / "qdldl_driver",
                    case,
                    Path(folder) / "first.txt",
                )
                b = run(
                    build_root / level / "qdldl_driver",
                    case,
                    Path(folder) / "second.txt",
                )
                if a != b or a != (root / f"golden/{level}" / case.name).read_bytes():
                    raise ValueError(f"Rerun differs: {level}/{case.name}")
    print(
        f"5 routines, {len(cases)} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )
    for name, result in report["routines"].items():
        print(
            f"{name}: {result['cases']} cases, {result['values']} values, 0 mismatched"
        )


def self_test(root, build_root):
    check(root, build_root)
    with tempfile.TemporaryDirectory(prefix="qdldl-self-test-") as folder:
        copy = Path(folder) / "copy"
        shutil.copytree(root, copy)
        golden = next((copy / "golden/O2").glob("*.txt"))
        original = golden.read_bytes()
        golden.write_bytes(bytes([original[0] ^ 1]) + original[1:])
        for fault, expected in (
            ("changed golden byte", "1 hash mismatches"),
            ("missing case", "1 missing"),
        ):
            if fault == "missing case":
                golden.write_bytes(original)
                next((copy / "cases").glob("*.txt")).unlink()
            result = subprocess.run(
                [
                    sys.executable,
                    str(Path(__file__).resolve()),
                    "--root",
                    str(copy),
                    "--build-root",
                    str(build_root),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if result.returncode != 1 or expected not in result.stderr:
                raise ValueError(f"Self-test failed: {fault}")
            print(f"self-test {fault}: exit 1 ({result.stderr.strip()})")
    print("self-test passed: 2 faults detected")


def parity_counts(root):
    results = {
        name: {
            "cases": 0,
            "values": 0,
            "builds": 2,
            "rejected_patterns": 2,
            "failures": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
            "max_ulp": 0,
        }
        for name in FIELDS
    }
    for case in sorted((root / "cases").glob("*.txt")):
        if case.stem in ("duplicate_lower_error", "duplicate_upper_accepted"):
            continue
        g = json.loads((root / "golden/O2" / case.name).read_text())
        for name, keys in FIELDS.items():
            called = name == "QDLDL_etree" or (
                g["factor_code"] is not None
                if name == "QDLDL_factor"
                else bool(g[keys[0]])
            )
            if called:
                results[name]["cases"] += 1
                results[name]["values"] += 2 * sum(count(g[k]) for k in keys)
    return results


# The receipt binds the tolerance sections that existed when QDLDL was frozen.
# Later cards add sections to the same file, so hash only these.
FROZEN_TOLERANCE_SECTIONS = ("policy", "fields", "kernels", "qdldl")


def tolerance_digest(path):
    sections = json.loads(path.read_text())
    frozen = {key: sections[key] for key in FROZEN_TOLERANCE_SECTIONS}
    return hashlib.sha256((json.dumps(frozen, indent=2) + "\n").encode()).hexdigest()


def parity_hashes(root):
    hashes = {name: digest(root / name) for name in ("MANIFEST.sha256", "spread.json")}
    hashes["../tolerances.json"] = tolerance_digest(root / "../tolerances.json")
    return hashes


def check_parity(root, report):
    if (
        report["results"]["routines"] != parity_counts(root)
        or report["results"]["failures"] != 0
        or report["results"]["cases"] != 348
    ):
        raise ValueError("Rust parity counts differ")
    if report["inputs_sha256"] != parity_hashes(root):
        raise ValueError("Rust parity input hashes differ")


def record_parity(root, candidate):
    report = {
        "results": json.loads(candidate.read_text()),
        "inputs_sha256": parity_hashes(root),
    }
    check_parity(root, report)
    (root / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Rust parity report: 5 routines, 0 failures, 3 input hashes")


def coverage(root, build_root):
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="coverage-", dir=build_root) as folder:
        build = Path(folder)
        command = [
            "/usr/bin/gcc",
            "-O0",
            "-ffp-contract=off",
            "--coverage",
            f"-I{REPO / 'vendor/osqp/qdldl/include'}",
            f"-I{build_root / 'O0/include'}",
            str(root / "driver/qdldl_driver.c"),
            str(REPO / "vendor/osqp/qdldl/src/qdldl.c"),
            "-o",
            str(build / "coverage_driver"),
        ]
        if shutil.which("jobscope"):
            command.insert(0, "jobscope")
        env = {**os.environ, "RAYON_NUM_THREADS": "2", "CARGO_BUILD_JOBS": "2"}
        subprocess.run(command, check=True, capture_output=True, env=env)
        cases = sorted((root / "cases").glob("*.txt"))
        for case in cases:
            run(build / "coverage_driver", case, build / "output.txt")
        data = json.loads(
            subprocess.check_output(
                [
                    "/usr/bin/gcov",
                    "--json-format",
                    "--branch-probabilities",
                    "--stdout",
                    str(build / "coverage_driver-qdldl.gcno"),
                ],
                text=True,
            )
        )
    source = next(f for f in data["files"] if f["file"].endswith("/qdldl.c"))
    groups = {}
    for function in source["functions"]:
        lines = [v for v in source["lines"] if v["function_name"] == function["name"]]
        branches = [b for line in lines for b in line.get("branches", [])]
        groups[function["name"]] = {
            "lines": len(lines),
            "lines_reached": sum(v["count"] > 0 for v in lines),
            "branches": len(branches),
            "branches_reached": sum(b["count"] > 0 for b in branches),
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
        "source_sha256": digest(REPO / "vendor/osqp/qdldl/src/qdldl.c"),
        "manifest_sha256": digest(root / "MANIFEST.sha256"),
        "compiler": data["gcc_version"],
        "flags": "-O0 -ffp-contract=off --coverage",
        "cases": len(cases),
        "routines": groups,
        "gaps": [
            {
                "line": 82,
                "reason": "The -2 count-overflow exit needs more storage than this corpus can hold. Lines 83 and 84 are not reached.",
            },
            {
                "line": 195,
                "reason": "A valid off-diagonal input edge makes the parent path reach the current column or an ancestor first. It stops at nextIdx >= k before it can test a -1 root.",
            },
        ],
        "note": "A separate build, never used for golden outputs. Coverage is not proof of all values.",
    }
    (root / "coverage.json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        f"QDLDL coverage: {sum(v['lines_reached'] for v in groups.values())} of {sum(v['lines'] for v in groups.values())} lines, {sum(v['branches_reached'] for v in groups.values())} of {sum(v['branches'] for v in groups.values())} branches, {len(groups)} routines"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=REPO / "reference/qdldl")
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_QDLDL_BUILD_ROOT", BUILD_ROOT)),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--parity-report", type=Path)
    mode.add_argument("--coverage", action="store_true")
    args = parser.parse_args()
    try:
        if args.parity_report:
            record_parity(args.root.resolve(), args.parity_report.resolve())
        elif args.coverage:
            coverage(args.root.resolve(), args.build_root.resolve())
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
