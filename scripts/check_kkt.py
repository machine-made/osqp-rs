#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check CSC and KKT source hashes, exact outputs, and repeat runs."""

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
BUILD_ROOT = Path.home() / ".cache/osqp-rs/kkt-builds"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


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


def count(v):
    if isinstance(v, dict):
        return sum(count(x) for x in v.values())
    if isinstance(v, list):
        return sum(count(x) for x in v)
    return int(v is not None)


def files(root):
    return {
        p.relative_to(root).as_posix()
        for folder in ("cases", "golden/O0", "golden/O2")
        for p in (root / folder).glob("*.txt")
    } | {
        "driver/CMakeLists.txt",
        "driver/kkt_driver.c",
        "BUILD.json",
        "ROUTINES.json",
        "spread.json",
    }


def spread(root):
    names = [
        r["c_function"]
        for r in json.loads((root / "ROUTINES.json").read_text())["routines"]
    ]
    results = {
        name: {
            "cases": 0,
            "values": 0,
            "nan_only_differences": 0,
            "failures": 0,
            "max_ulp": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
        }
        for name in names
    }
    cases = sorted((root / "cases").glob("*.txt"))
    if len(cases) < 300:
        raise ValueError("Need at least 300 cases")
    for case in cases:
        a, b = [
            json.loads((root / f"golden/{level}" / case.name).read_text())
            for level in ("O0", "O2")
        ]
        if set(a) != set(names) or set(b) != set(names):
            raise ValueError("Unexpected routines")
        for name in names:
            results[name]["nan_only_differences"] += compare(a[name], b[name])
            results[name]["cases"] += 1
            results[name]["values"] += count(a[name])
    return {
        "cases": len(cases),
        "builds": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
        "rule": "NaNs compare as a class; every other value and integer is exact.",
        "routines": results,
    }


def check_builds(build_root):
    for level in ("O0", "O2"):
        commands = json.loads(
            (build_root / level / "compile_commands.json").read_text()
        )
        if not any(c["file"].endswith("/csc_utils.c") for c in commands) or not any(
            c["file"].endswith("/kkt.c") for c in commands
        ):
            raise ValueError("Missing reference source")
        for c in commands:
            if (
                re.findall(r"(?<!\S)-O\S+", c["command"]) != [f"-{level}"]
                or "-ffp-contract=off" not in c["command"]
            ):
                raise ValueError("Invalid reference flags")
        config = (
            build_root / level / "osqp/include/public/osqp_configure.h"
        ).read_text()
        if "#define OSQP_USE_LONG" not in config or "#define OSQP_USE_FLOAT" in config:
            raise ValueError("Use double and 64-bit indices")


def run(driver, case, output):
    subprocess.run(
        [str(driver), str(case), str(output)], check=True, capture_output=True
    )
    return output.read_bytes()


def record(root, build_root):
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="kkt-freeze-") as folder:
        stage = Path(folder)
        shutil.copytree(root / "cases", stage / "cases")
        shutil.copyfile(root / "ROUTINES.json", stage / "ROUTINES.json")
        for level in ("O0", "O2"):
            (stage / f"golden/{level}").mkdir(parents=True)
            for case in sorted((root / "cases").glob("*.txt")):
                run(
                    build_root / level / "kkt_driver",
                    case,
                    stage / f"golden/{level}" / case.name,
                )
        report = spread(stage)
        for p in stage.glob("golden/*/*.txt"):
            dest = root / p.relative_to(stage)
            if dest.exists() and dest.read_bytes() != p.read_bytes():
                raise ValueError(f"Existing golden differs: {dest.name}")
        for p in stage.glob("golden/*/*.txt"):
            dest = root / p.relative_to(stage)
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists():
                shutil.copyfile(p, dest)
    sources = [
        p.relative_to(REPO).as_posix()
        for p in sorted((REPO / "vendor/osqp").rglob("*"))
        if p.is_file()
    ]
    sources += ["reference/driver/flags.cmake", "scripts/gen_kkt_cases.py"]
    (root / "BUILD.json").write_text(
        json.dumps(
            {
                "version": "OSQP 1.0.0; builtin direct solver; QDLDL 0.1.8",
                "compiler": subprocess.check_output(
                    ["/usr/bin/gcc", "--version"], text=True
                ).splitlines()[0],
                "flags": report["builds"],
                "types": ["double", "64-bit signed indices"],
                "source_sha256": {s: digest(REPO / s) for s in sources},
            },
            indent=2,
        )
        + "\n"
    )
    (root / "spread.json").write_text(json.dumps(report, indent=2) + "\n")
    (root / "MANIFEST.sha256").write_text(
        "".join(f"{digest(root / n)}  {n}\n" for n in sorted(files(root)))
    )
    check(root, build_root)


def parity_counts(root):
    return {
        k: {
            "cases": v["cases"],
            "values": 2 * v["values"],
            "builds": 2,
            "failures": 0,
            "max_ulp": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
        }
        for k, v in spread(root)["routines"].items()
    }


def parity_hashes(root):
    # Hash this group's tolerances so unrelated, already frozen reports keep their inputs.
    fields = json.loads((REPO / "reference/tolerances.json").read_text())["kkt"]
    return {
        "manifest": digest(root / "MANIFEST.sha256"),
        "spread": digest(root / "spread.json"),
        "tolerances": hashlib.sha256(
            json.dumps(fields, sort_keys=True).encode()
        ).hexdigest(),
    }


def check_parity(root, report):
    if report["routines"] != parity_counts(root) or report[
        "inputs_sha256"
    ] != parity_hashes(root):
        raise ValueError("Rust parity counts or hashes differ")


def check(root, build_root):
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
    cases = sorted((root / "cases").glob("*.txt"))
    for level in ("O0", "O2"):
        if {p.name for p in (root / f"golden/{level}").glob("*.txt")} != {
            p.name for p in cases
        }:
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
    with tempfile.TemporaryDirectory(prefix="kkt-check-") as folder:
        for level in ("O0", "O2"):
            for case in cases:
                first = run(
                    build_root / level / "kkt_driver", case, Path(folder) / "first.txt"
                )
                second = run(
                    build_root / level / "kkt_driver", case, Path(folder) / "second.txt"
                )
                if (
                    first != second
                    or first != (root / f"golden/{level}" / case.name).read_bytes()
                ):
                    raise ValueError(f"Rerun differs: {level}/{case.name}")
    print(
        f"{len(report['routines'])} routines, {len(cases)} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )
    for name, r in report["routines"].items():
        print(f"{name}: {r['cases']} cases, {r['values']} values, 0 mismatched")


def self_test(root, build_root):
    check(root, build_root)
    with tempfile.TemporaryDirectory(prefix="kkt-self-test-") as folder:
        copy = Path(folder) / "copy"
        shutil.copytree(root, copy)
        golden = next((copy / "golden/O2").glob("*.txt"))
        original = golden.read_bytes()
        golden.write_bytes(bytes([original[0] ^ 1]) + original[1:])
        for fault, expected in [
            ("changed golden byte", "1 hash mismatches"),
            ("missing case", "1 missing"),
        ]:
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


def coverage(root, build_root):
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="kkt-coverage-", dir=build_root) as folder:
        build = Path(folder)
        sources = [root / "driver/kkt_driver.c"] + [
            REPO / f"vendor/osqp/algebra/_common/{name}.c"
            for name in ("csc_utils", "kkt")
        ]
        include = [
            REPO / "vendor/osqp/include/public",
            REPO / "vendor/osqp/include/private",
            REPO / "vendor/osqp/algebra/_common",
            build_root / "O0/osqp/include/public",
        ]
        command = ["/usr/bin/gcc", "-O0", "-ffp-contract=off", "--coverage"]
        command += [f"-I{p}" for p in include] + [str(p) for p in sources]
        command += ["-lm", "-o", str(build / "coverage_driver")]
        if shutil.which("jobscope"):
            command.insert(0, "jobscope")
        env = {**os.environ, "RAYON_NUM_THREADS": "2", "CARGO_BUILD_JOBS": "2"}
        subprocess.run(command, check=True, capture_output=True, env=env)
        cases = sorted((root / "cases").glob("*.txt"))
        for case in cases:
            run(build / "coverage_driver", case, build / "output.txt")
        routines = {}
        for name in ("csc_utils", "kkt"):
            data = json.loads(
                subprocess.check_output(
                    [
                        "/usr/bin/gcov",
                        "--json-format",
                        "--branch-probabilities",
                        "--stdout",
                        str(build / f"coverage_driver-{name}.gcno"),
                    ],
                    text=True,
                )
            )
            source = next(f for f in data["files"] if f["file"].endswith(f"/{name}.c"))
            for function in source["functions"]:
                lines = [
                    v for v in source["lines"] if v["function_name"] == function["name"]
                ]
                branches = [b for line in lines for b in line.get("branches", [])]
                routines[function["name"]] = {
                    "calls": function["execution_count"],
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
        "cases": len(cases),
        "flags": "-O0 -ffp-contract=off --coverage",
        "routines": routines,
        "manifest_sha256": digest(root / "MANIFEST.sha256"),
        "note": "A separate build, never used for goldens. Unreached paths are listed in README.md and ROUTINES.json.",
    }
    (root / "coverage.json").write_text(json.dumps(report, indent=2) + "\n")
    reached = sum(v["branches_reached"] for v in routines.values())
    total = sum(v["branches"] for v in routines.values())
    print(
        f"CSC and KKT coverage: {reached} of {total} branches; {len(routines)} functions"
    )


def check_qdldl(self_test_requested):
    # The frozen receipt hashes the whole pre-KKT tolerance file. Check that
    # exact snapshot in temporary storage; never change the old proof files.
    tolerances = json.loads((REPO / "reference/tolerances.json").read_text())
    # Later work adds sections; the receipt covers only these four.
    tolerances = {
        key: value
        for key, value in tolerances.items()
        if key in ("policy", "fields", "kernels", "qdldl")
    }
    snapshot = (json.dumps(tolerances, indent=2) + "\n").encode()
    receipt = json.loads((REPO / "reference/qdldl/parity.json").read_text())
    expected = receipt["inputs_sha256"]["../tolerances.json"]
    if hashlib.sha256(snapshot).hexdigest() != expected:
        raise ValueError("Existing QDLDL tolerances changed")
    with tempfile.TemporaryDirectory(prefix="kkt-qdldl-check-") as folder:
        stage = Path(folder)
        shutil.copytree(REPO / "reference/qdldl", stage / "qdldl")
        (stage / "tolerances.json").write_bytes(snapshot)
        command = [
            sys.executable,
            str(REPO / "scripts/check_qdldl.py"),
            "--root",
            str(stage / "qdldl"),
        ]
        if self_test_requested:
            command.append("--self-test")
        subprocess.run(command, check=True)
    print("Existing QDLDL tolerance snapshot: original hash verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=REPO / "reference/kkt")
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_KKT_BUILD_ROOT", BUILD_ROOT)),
    )
    parser.add_argument(
        "--check-qdldl",
        action="store_true",
        help="Check the unchanged QDLDL receipt against its original tolerance scope",
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--parity-report", type=Path)
    mode.add_argument("--coverage", action="store_true")
    args = parser.parse_args()
    try:
        if args.check_qdldl:
            check_qdldl(args.self_test)
        elif args.coverage:
            coverage(args.root.resolve(), args.build_root.resolve())
        elif args.parity_report:
            report = json.loads(args.parity_report.read_text())
            report["inputs_sha256"] = parity_hashes(args.root)
            check_parity(args.root, report)
            (args.root / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
            print("Rust parity report: 13 routines, 0 failures, 3 input hashes")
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
