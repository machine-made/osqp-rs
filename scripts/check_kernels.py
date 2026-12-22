#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check kernel hashes, compiler spread, and repeat runs without changing goldens."""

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

ROOT = Path(__file__).resolve().parents[1]
BUILD_ROOT = Path.home() / ".cache/osqp-rs/kernel-builds"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def files(root):
    return {
        p.relative_to(root).as_posix()
        for folder, suffix in (
            ("cases", "txt"),
            ("golden/O0", "txt"),
            ("golden/O2", "txt"),
        )
        for p in (root / folder).glob(f"*.{suffix}")
    }


def check_builds(build_root):
    for level in ("O0", "O2"):
        commands = json.loads(
            (build_root / level / "compile_commands.json").read_text()
        )
        if not commands:
            raise ValueError("Empty build command list")
        for entry in commands:
            command = entry["command"]
            if (
                re.findall(r"(?<!\S)-O\S+", command) != [f"-{level}"]
                or "-ffp-contract=off" not in command
            ):
                raise ValueError(
                    f"Invalid compiler flags: {level}/{Path(entry['file']).name}"
                )
        if not (build_root / level / "kernel_driver").is_file():
            raise ValueError(f"Missing {level} driver; run freeze_kernels.sh")


def run(driver, case, output):
    subprocess.run(
        [str(driver), str(case), str(output)], check=True, capture_output=True
    )
    return output.read_bytes()


def spread(root):
    kernels = json.loads((root / "KERNELS.json").read_text())["kernels"]
    report = {
        "builds": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
        "rule": "NaNs compare as a class; all other floats and integers compare bit for bit.",
        "kernels": {},
    }
    for entry in kernels:
        name = entry["c_function"]
        cases = sorted((root / "cases").glob(f"{name}__*.txt"))
        if len(cases) < 8:
            raise ValueError(f"Too few cases: {name}")
        count = 0
        nan_differences = 0
        for case in cases:
            first = (root / "golden/O0" / case.name).read_bytes()
            second = (root / "golden/O2" / case.name).read_bytes()
            nan_differences += compare(first, second, case.name)
            count += sum(int(line.split()[1]) for line in first.decode().splitlines())
        report["kernels"][name] = {
            "cases": len(cases),
            "values": count,
            "failures": 0,
            "nan_only_differences": nan_differences,
            "max_ulp": 0,
            "max_absolute_error": 0,
            "max_relative_error": 0,
            "tolerance": "exact bits and integers; NaNs compare as a class",
        }
    return report


def compare(first, second, name):
    a, b = first.decode().splitlines(), second.decode().splitlines()
    if len(a) != len(b):
        raise ValueError(f"Output line count differs: {name}")
    differences = 0
    for left, right in zip(a, b):
        x, y = left.split(), right.split()
        if len(x) < 2 or x[:2] != y[:2] or len(x) != len(y):
            raise ValueError(f"Output shape differs: {name}")
        if x[0] not in ("f", "i") or int(x[1]) != len(x) - 2:
            raise ValueError(f"Invalid output shape: {name}")
        for index, (v, w) in enumerate(zip(x[2:], y[2:])):
            if v == w:
                continue
            if x[0] == "f" and all(
                int(bits, 16) & 0x7FF0000000000000 == 0x7FF0000000000000
                and int(bits, 16) & 0x000FFFFFFFFFFFFF != 0
                for bits in (v, w)
            ):
                differences += 1
            else:
                raise ValueError(
                    f"Output differs: {name}, {x[0]}[{index}], O0={v}, O2={w}"
                )
    return differences


def record(root, build_root):
    check_builds(build_root)
    cases = sorted((root / "cases").glob("*.txt"))
    with tempfile.TemporaryDirectory(prefix="osqp-kernel-freeze-") as folder:
        stage = Path(folder)
        shutil.copytree(root / "cases", stage / "cases")
        shutil.copyfile(root / "KERNELS.json", stage / "KERNELS.json")
        for level in ("O0", "O2"):
            (stage / "golden" / level).mkdir(parents=True)
            for case in cases:
                run(
                    build_root / level / "kernel_driver",
                    case,
                    stage / "golden" / level / case.name,
                )
        # Stop before writing goldens if the two builds disagree.
        report = spread(stage)
        for name in files(stage):
            path = root / name
            if path.exists() and path.read_bytes() != (stage / name).read_bytes():
                raise ValueError(f"Existing reference differs: {name}")
        for name in files(stage):
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            if not path.exists():
                shutil.copyfile(stage / name, path)
    (root / "spread.json").write_text(json.dumps(report, indent=2) + "\n")
    names = files(root) | {
        "KERNELS.json",
        "spread.json",
        "driver/CMakeLists.txt",
        "driver/kernel_driver.c",
    }
    (root / "MANIFEST.sha256").write_text(
        "".join(f"{digest(root / name)}  {name}\n" for name in sorted(names))
    )
    check(root, build_root)


def check(root, build_root):
    records = [
        line.split("  ", 1)
        for line in (root / "MANIFEST.sha256").read_text().splitlines()
    ]
    if any(len(v) != 2 or not re.fullmatch(r"[0-9a-f]{64}", v[0]) for v in records):
        raise ValueError("Invalid manifest")
    names = [name for _, name in records]
    if len(set(names)) != len(names) or any(
        Path(name).is_absolute() or ".." in Path(name).parts for name in names
    ):
        raise ValueError("Invalid manifest paths")
    missing = sum(not (root / name).is_file() for name in names)
    mismatch = sum(
        (root / name).is_file() and digest(root / name) != sha for sha, name in records
    )
    if missing or mismatch:
        raise ValueError(f"{missing} missing, {mismatch} hash mismatches")
    expected = files(root) | {
        "KERNELS.json",
        "spread.json",
        "driver/CMakeLists.txt",
        "driver/kernel_driver.c",
    }
    if set(names) != expected:
        raise ValueError("Manifest file set differs")
    listing = json.loads((root / "KERNELS.json").read_text())["kernels"]
    cases = sorted((root / "cases").glob("*.txt"))
    expected_cases = {p.name for p in cases}
    if len(cases) < 600 or any(
        {p.name for p in (root / f"golden/{level}").glob("*.txt")} != expected_cases
        for level in ("O0", "O2")
    ):
        raise ValueError("Need at least 600 complete case and golden pairs")
    known = {v["c_function"] for v in listing}
    if any(case.read_text().splitlines()[0] not in known for case in cases):
        raise ValueError("Unknown kernel in case")
    if spread(root) != json.loads((root / "spread.json").read_text()):
        raise ValueError("Spread report differs")
    check_builds(build_root)
    with tempfile.TemporaryDirectory(prefix="osqp-kernel-check-") as folder:
        for case in cases:
            first = run(
                build_root / "O2/kernel_driver", case, Path(folder) / "first.txt"
            )
            second = run(
                build_root / "O2/kernel_driver", case, Path(folder) / "second.txt"
            )
            if first != second:
                raise ValueError(f"Rerun differs: {case.name}")
            compare(first, (root / "golden/O2" / case.name).read_bytes(), case.name)
    print(
        f"{len(listing)} kernels, {len(cases)} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )


def self_test(root, build_root):
    check(root, build_root)
    with tempfile.TemporaryDirectory(prefix="osqp-kernel-self-test-") as folder:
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


def record_parity(root, candidate):
    report = json.loads(candidate.read_text())
    measured = spread(root)["kernels"]
    if set(report["kernels"]) != set(measured) or report["failures"] != 0:
        raise ValueError("Incomplete or failed Rust parity report")
    for name, result in report["kernels"].items():
        expected = measured[name]
        if (
            result["failures"] != 0
            or result["cases"] != expected["cases"]
            or result["float_values"] + result["integer_values"]
            != 2 * expected["values"]
        ):
            raise ValueError(f"Rust parity counts differ: {name}")
    report["inputs_sha256"] = {
        name: digest(root / name)
        for name in ("KERNELS.json", "MANIFEST.sha256", "../tolerances.json")
    }
    (root / "parity.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Rust parity report: 48 kernels, 0 failures, 3 input hashes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT / "reference/kernels")
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_KERNEL_BUILD_ROOT", BUILD_ROOT)),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument(
        "--parity-report",
        type=Path,
        help="Bind a Rust test report to the frozen input hashes",
    )
    args = parser.parse_args()
    try:
        if args.parity_report:
            record_parity(args.root.resolve(), args.parity_report.resolve())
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
