# SPDX-License-Identifier: Apache-2.0
"""Check the source hashes, frozen outputs, build flags, and repeat runs."""

import argparse
import hashlib
import json
import math
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD_ROOT = Path.home() / ".cache/osqp-rs/reference-builds"
STATUSES = {
    1: "solved",
    2: "solved inaccurate",
    3: "primal infeasible",
    4: "primal infeasible inaccurate",
    5: "dual infeasible",
    6: "dual infeasible inaccurate",
    7: "maximum iterations reached",
    8: "run time limit reached",
    9: "problem non convex",
    10: "interrupted",
    11: "unsolved",
}
FIELDS = {
    "status_val",
    "status",
    "iter",
    "x",
    "y",
    "obj_val",
    "prim_res",
    "dual_res",
    "rho_estimate",
    "prim_inf_cert",
    "dual_inf_cert",
    "status_polish",
    "rho_updates",
    "warm_start_previous",
    "warm_start_status",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def validate_solve(data, n, m, name):
    if set(data) != FIELDS or data["status_val"] not in STATUSES:
        raise ValueError(f"Invalid output fields: {name}")
    if data["status"] != STATUSES[data["status_val"]]:
        raise ValueError(f"Invalid status name: {name}")
    for field in (
        "status_val",
        "iter",
        "rho_updates",
        "status_polish",
        "warm_start_previous",
        "warm_start_status",
    ):
        if type(data[field]) is not int:
            raise ValueError(f"Invalid integer output: {field}")
    status = data["status_val"]
    expected = {
        "x": None if status in (3, 4, 5, 6, 9) else n,
        "y": None if status in (3, 4, 5, 6, 9) else m,
        "prim_inf_cert": m if status in (3, 4) else None,
        "dual_inf_cert": n if status in (5, 6) else None,
    }
    for field, size in expected.items():
        value = data[field]
        if size is None:
            if value is not None:
                raise ValueError(f"Output must be null: {field}")
        elif (
            not isinstance(value, list)
            or len(value) != size
            or any(type(v) not in (float, int) or not math.isfinite(v) for v in value)
        ):
            raise ValueError(f"Invalid vector output: {field}")
    for field in ("obj_val", "prim_res", "dual_res", "rho_estimate"):
        value = data[field]
        if not (
            (type(value) in (float, int) and math.isfinite(value))
            or value in ("NaN", "Infinity", "-Infinity")
        ):
            raise ValueError(f"Invalid scalar output: {field}")
    return data


def load_output(path, n, m):
    def invalid_constant(value):
        raise ValueError(f"Invalid JSON number: {value}")

    data = json.loads(path.read_text(), parse_constant=invalid_constant)
    if "setup_error" in data:
        if (
            set(data) != {"setup_error", "error"}
            or type(data["setup_error"]) is not int
            or data["setup_error"] <= 0
            or not isinstance(data["error"], str)
            or not data["error"]
        ):
            raise ValueError(f"Invalid setup error: {path.name}")
    elif "calls" in data:
        if set(data) != {"first", "calls", "second"} or not isinstance(
            data["calls"], list
        ):
            raise ValueError(f"Invalid call output: {path.name}")
        validate_solve(data["first"], n, m, path.name)
        validate_solve(data["second"], n, m, path.name)
        for call in data["calls"]:
            if (
                set(call) != {"call", "return_code", "error"}
                or not isinstance(call["call"], str)
                or type(call["return_code"]) is not int
                or call["return_code"] < 0
                or (call["return_code"] == 0 and call["error"] is not None)
                or (
                    call["return_code"] != 0
                    and (not isinstance(call["error"], str) or not call["error"])
                )
            ):
                raise ValueError(f"Invalid call result: {path.name}")
    else:
        validate_solve(data, n, m, path.name)
    return data


def check_case_output(case, value):
    lines = case.read_text().splitlines()
    markers = [i for i, line in enumerate(lines) if line.startswith("calls ")]
    if markers:
        i = markers[0]
        expected = lines[i + 1 :]
        if (
            len(markers) != 1
            or int(lines[i].split()[1]) != len(expected)
            or [c["call"] for c in value.get("calls", [])] != expected
        ):
            raise ValueError(f"Call list differs from the case: {case.name}")
    elif "calls" in value:
        raise ValueError(f"Unexpected call results: {case.name}")
    rejected = "setup_error" in value or any(
        c["return_code"] for c in value.get("calls", [])
    )
    if rejected != case.name.startswith("error__"):
        raise ValueError(f"Error case does not match its result: {case.name}")


def dimensions(case):
    with case.open() as stream:
        if stream.readline().strip() != "OSQP_REFERENCE_V1":
            raise ValueError(f"Invalid case header: {case.name}")
        return tuple(map(int, stream.readline().split()))


def run_driver(driver, case, output):
    env = dict(os.environ, RAYON_NUM_THREADS="2", CARGO_BUILD_JOBS="2", LC_ALL="C")
    result = subprocess.run(
        [str(driver), str(case), str(output)],
        env=env,
        check=False,
        capture_output=True,
        text=True,
        timeout=60,
    )
    if result.returncode:
        raise ValueError(f"Driver failed for {case.name}: {result.stderr.strip()}")


def measure_spread(outputs):
    """Compare each output field. Relative error uses max(abs(a), abs(b))."""
    report = {}

    def fields(value, prefix=""):
        result = {}
        for key, item in value.items():
            name = prefix + key
            if isinstance(item, dict):
                result.update(fields(item, name + "."))
            elif key == "calls":
                for i, call in enumerate(item):
                    result.update(fields(call, f"{name}[{i}]."))
            else:
                result[name] = item
        return result

    for name in sorted(outputs["O0"]):
        first, second = outputs["O0"][name], outputs["O2"][name]
        first, second = fields(first), fields(second)
        if first.keys() != second.keys():
            raise ValueError("Output fields differ between builds.")
        for field in sorted(first):
            entry = report.setdefault(
                field,
                {
                    "max_absolute": 0.0,
                    "max_relative": 0.0,
                    "numeric_pairs": 0,
                    "value_mismatches": 0,
                    "max_absolute_case": None,
                    "max_relative_case": None,
                },
            )
            a, b = first[field], second[field]
            if isinstance(a, list) and isinstance(b, list):
                if len(a) != len(b):
                    raise ValueError("Output vector sizes differ between builds.")
                pairs = zip(a, b)
            else:
                pairs = [(a, b)]
            for left, right in pairs:
                if (
                    type(left) in (int, float)
                    and type(right) in (int, float)
                    and math.isfinite(left)
                    and math.isfinite(right)
                ):
                    absolute = abs(left - right)
                    scale = max(abs(left), abs(right))
                    relative = absolute / scale if scale else 0.0
                    entry["numeric_pairs"] += 1
                    if absolute > entry["max_absolute"]:
                        entry["max_absolute"] = absolute
                        entry["max_absolute_case"] = name
                    if relative > entry["max_relative"]:
                        entry["max_relative"] = relative
                        entry["max_relative_case"] = name
                elif left != right:
                    entry["value_mismatches"] += 1
    return {
        "builds": ["O0", "O2"],
        "cases": len(outputs["O0"]),
        "relative_difference": "abs(a-b) / max(abs(a), abs(b)); zero when both are zero",
        "fields": report,
    }


def coverage(outputs):
    cases = list(outputs["O2"].values())
    values = [
        solve
        for value in cases
        if "setup_error" not in value
        for solve in (
            [value["first"], value["second"]] if "calls" in value else [value]
        )
    ]
    counts = Counter(value["status_val"] for value in values)
    polish = Counter(value["status_polish"] for value in values)
    missed = []
    reasons = {
        8: "Timing is off to keep output bytes fixed. A wall clock exit is not part of this build.",
        10: "Interrupts are off. An external signal cannot give a fixed iteration count.",
        11: "The driver always calls solve. This status is set before a solve.",
    }
    for code, name in STATUSES.items():
        if not counts[code]:
            missed.append(
                {
                    "group": f"status {code}: {name}",
                    "reason": reasons.get(code, "No case reaches this status."),
                }
            )
    if not polish[-2]:
        missed.append(
            {
                "group": "polish linear system error (-2)",
                "reason": "Valid convex data use a regularized direct factorization. No simple case causes this error.",
            }
        )
    return {
        "build": "O2",
        "cases": len(cases),
        "solves": len(values),
        "setup_errors": dict(
            sorted(
                Counter(
                    str(v["setup_error"]) for v in cases if "setup_error" in v
                ).items()
            )
        ),
        "update_errors": sum(
            c["return_code"] != 0 for v in cases for c in v.get("calls", [])
        ),
        "cases_per_call": dict(
            sorted(
                Counter(
                    verb
                    for v in cases
                    for verb in {c["call"].split()[0] for c in v.get("calls", [])}
                ).items()
            )
        ),
        "statuses": {
            str(code): {"name": name, "cases": counts[code]}
            for code, name in STATUSES.items()
        },
        "polish": {
            "success": polish[1],
            "failure": polish[-1],
            "linear_system_error": polish[-2],
            "not_performed": polish[0],
            "no_active_set": polish[2],
        },
        "adaptive_rho": {
            "cases_with_updates": sum(v["rho_updates"] > 0 for v in values),
            "total_updates": sum(v["rho_updates"] for v in values),
        },
        "iteration_limit_exit": counts[7],
        "infeasibility_certificates": {
            "primal": sum(v["prim_inf_cert"] is not None for v in values),
            "dual": sum(v["dual_inf_cert"] is not None for v in values),
        },
        "warm_start_from_solution": sum(v["warm_start_previous"] for v in values),
        "missed_groups": missed,
    }


def add_gcov(root, report, required=True):
    from coverage_report import validate

    path = root / "reference/coverage_gcov.json"
    if path.exists():
        gcov = json.loads(path.read_text())
        corpus = {p.name: digest(p) for p in (root / "reference/corpus").glob("*.txt")}
        sources = gcov.get("source_sha256", {})
        if (
            gcov.get("corpus_sha256") == corpus
            and sources
            and all(digest(root / name) == value for name, value in sources.items())
        ):
            validate(gcov)
            report["gcov"] = gcov["totals"]
            return
    if required:
        raise ValueError("Run coverage_report.py for the current corpus first.")


def check_coverage(report):
    # The required statuses and both polish outcomes are gates, not targets.
    required = (1, 2, 3, 4, 5, 6, 7, 9)
    missing = [
        STATUSES[code]
        for code in required
        if not report["statuses"][str(code)]["cases"]
    ]
    for field in ("success", "failure", "no_active_set"):
        if not report["polish"][field]:
            missing.append(f"polish {field}")
    if not report["adaptive_rho"]["cases_with_updates"]:
        missing.append("adaptive rho updates")
    if missing:
        raise ValueError("Coverage gaps: " + ", ".join(missing))


def check_sources(root):
    vendor = root / "vendor/osqp"
    text = (vendor / "PROVENANCE.md").read_text()
    records = re.findall(r"^([0-9a-f]{64})  (.+)$", text, re.MULTILINE)
    expected = {name for _, name in records}
    actual = {
        p.relative_to(vendor).as_posix()
        for p in vendor.rglob("*")
        if p.is_file() and p.name != "PROVENANCE.md"
    }
    if not records or len(expected) != len(records) or expected != actual:
        raise ValueError("Source list differs from the source record.")
    for value, name in records:
        if digest(vendor / name) != value:
            raise ValueError(f"Source hash mismatch: {name}")
    notices = b"".join(
        (vendor / name).read_bytes()
        for name in (
            "LICENSE",
            "NOTICE",
            "qdldl/LICENSE",
            "algebra/_common/lin_sys/qdldl/amd/LICENSE",
        )
    )
    if (root / "THIRD-PARTY-NOTICES").read_bytes() != notices:
        raise ValueError("Third party notices differ from the source texts.")


def compile_commands(build_root, level):
    entries = json.loads((build_root / level / "compile_commands.json").read_text())
    if not entries:
        raise ValueError("No compile commands found.")
    for entry in entries:
        args = shlex.split(entry["command"])
        if Path(args[0]).resolve() != Path("/usr/bin/gcc").resolve():
            raise ValueError("The C compiler must be the system gcc.")
        opts = [arg for arg in args if arg.startswith("-O")]
        if (
            opts != [f"-{level}"]
            or "-ffp-contract=off" not in args
            or any(
                arg.startswith(("-ffast-math", "-march", "-ffp-contract=fast"))
                for arg in args
            )
        ):
            raise ValueError(f"Invalid compiler flags for {level}.")
    return entries


def build_document(root, build_root):
    lines = [
        "# Reference builds",
        "",
        "OSQP 1.0.0; builtin algebra; QDLDL 0.1.8.",
        "Double precision; 64-bit indices. Builds run in order with two jobs.",
        "Timing, interrupts, printing, code output, and derivatives are off.",
        "No time values are in the golden files.",
        "Source coverage uses a third build with -O0 -ffp-contract=off --coverage.",
        "Run python3 scripts/coverage_report.py. This build is never used for goldens.",
        "",
        "Both upstream CMake files add -O3. The unchanged source is built with",
        "a CMake project hook in reference/driver/flags.cmake. The hook resets",
        "CMAKE_C_FLAGS at each project directory end, before build rules are written.",
        "Each compile command is checked for one -O flag and -ffp-contract=off.",
        "CMAKE_BUILD_TYPE=None. No default optimization flag remains.",
        "QDLDL uses FETCHCONTENT_SOURCE_DIR_QDLDL. FetchContent is disconnected.",
        "CMAKE_POLICY_VERSION_MINIMUM=3.5 lets CMake 4 read QDLDL's old policy level.",
        "",
        "Run from any folder:",
        "",
        "```sh",
        'sh "$REPO/scripts/freeze_reference.sh"',
        "```",
        "",
        "Environment:",
        "",
        "```text",
    ]
    for command in (
        ["/usr/bin/gcc", "--version"],
        ["getconf", "GNU_LIBC_VERSION"],
        ["cmake", "--version"],
    ):
        lines.append(subprocess.check_output(command, text=True).splitlines()[0])
    uname = platform.uname()
    lines += [
        f"Machine: {uname.system} {uname.release} {uname.machine}",
        "```",
        "",
        "The commands below come from cmake --build -v. Paths use shell variables",
        "to omit local account paths. REPO is the absolute checkout path.",
        "BUILD_ROOT is OSQP_REFERENCE_BUILD_ROOT, or the cache path used by the script.",
        "Each work folder comment gives the folder used by the verbose build log.",
        "The driver is BUILD_ROOT/O2/ref_driver. The build uses the system gcc.",
        "",
    ]
    for level in ("O0", "O2"):
        entries = compile_commands(build_root, level)
        log = (build_root / f"build-{level}.log").read_text()
        commands = []
        compile_count = 0
        last_directory = None
        for line in log.splitlines():
            match = re.search(r"/usr/bin/gcc\s+.*", line)
            if match:
                prefix = line[: match.start()].strip()
                directory = (
                    shlex.split(prefix)[1]
                    if prefix.startswith("cd ")
                    else str(build_root / level)
                )
                if directory != last_directory:
                    folder = directory.replace(str(build_root), '"$BUILD_ROOT"')
                    commands.append(f"# Work folder: {folder}")
                    last_directory = directory
                command = match.group(0)
                command = command.replace(str(build_root), '"$BUILD_ROOT"')
                command = command.replace(str(root), '"$REPO"')
                commands.append(command)
                compile_count += 1
        if compile_count != len(entries) + 1:
            raise ValueError(
                f"The verbose log does not hold all compile and driver link commands: {level}"
            )
        lines += [f"## -{level}", "", "```sh", *commands, "```", ""]
    return "\n".join(lines)


def read_goldens(root, cases):
    result = {"O0": {}, "O2": {}}
    for level, values in result.items():
        for case in cases:
            values[case.stem] = load_output(
                root / f"reference/golden/{level}/{case.stem}.json", *dimensions(case)
            )
    return result


def analytic_check(outputs):
    for level in ("O0", "O2"):
        value = outputs[level]["analytic_lower"]
        x, y = value["x"][0], value["y"][0]
        if abs(x - 1) > 1e-4 or abs(y + 2) > 1e-4 or value["status_val"] != 1:
            raise ValueError(
                f"Analytic case failed in {level}: x={x:.17g}, y={y:.17g}. "
                "Call: ref_driver analytic_lower.txt OUTPUT"
            )
        updated = outputs[level]["analytic_update_q"]["second"]
        ux, uy = updated["x"][0], updated["y"][0]
        if abs(ux - 1) > 1e-4 or abs(uy + 4) > 1e-4 or updated["status_val"] != 1:
            raise ValueError(
                f"Analytic update failed in {level}: x={ux:.17g}, y={uy:.17g}."
            )
    message = f"analytic x = {x:.4f} y = {y:.4f}"
    message += f"\nanalytic update q: x = {ux:.4f} y = {uy:.4f}"
    return message


def manifest_files(root):
    files = set()
    for folder, suffix in (
        ("corpus", ".txt"),
        ("golden/O0", ".json"),
        ("golden/O2", ".json"),
    ):
        files.update(
            p.relative_to(root).as_posix()
            for p in (root / "reference" / folder).glob(f"*{suffix}")
        )
    return files


def record(root, build_root):
    check_sources(root)
    document = build_document(root, build_root)
    cases = sorted((root / "reference/corpus").glob("*.txt"))
    expected_names = {case.stem for case in cases}
    for level in ("O0", "O2"):
        if any(
            path.stem not in expected_names
            for path in (root / f"reference/golden/{level}").glob("*.json")
        ):
            raise ValueError("Golden folder has unlisted output files.")
    with tempfile.TemporaryDirectory(prefix="osqp-record-") as temp:
        temp = Path(temp)
        staged = {"O0": {}, "O2": {}}
        for level, values in staged.items():
            for case in cases:
                output = temp / f"{level}-{case.stem}.json"
                run_driver(build_root / level / "ref_driver", case, output)
                values[case.stem] = load_output(output, *dimensions(case))
                check_case_output(case, values[case.stem])
        # Check both closed forms before any golden file is written.
        analytic_check(staged)
        report = coverage(staged)
        check_coverage(report)
        add_gcov(root, report, required=False)
        # Compare every existing file before writing any new golden.
        for level, values in staged.items():
            for name in values:
                golden = root / f"reference/golden/{level}/{name}.json"
                if (
                    golden.exists()
                    and golden.read_bytes()
                    != (temp / f"{level}-{name}.json").read_bytes()
                ):
                    raise ValueError(f"Existing golden differs: {level}/{name}.json")
        for level, values in staged.items():
            folder = root / f"reference/golden/{level}"
            folder.mkdir(parents=True, exist_ok=True)
            for name in values:
                if not (folder / f"{name}.json").exists():
                    shutil.copyfile(
                        temp / f"{level}-{name}.json", folder / f"{name}.json"
                    )
    write_json(root / "reference/spread.json", measure_spread(staged))
    write_json(root / "reference/coverage.json", report)
    (root / "reference/BUILD.md").write_text(document)
    paths = manifest_files(root)
    (root / "reference/MANIFEST.sha256").write_text(
        "".join(f"{digest(root / name)}  {name}\n" for name in sorted(paths))
    )
    print(f"Recorded {len(cases)} cases in 2 builds")


def check(root, build_root):
    check_sources(root)
    manifest = root / "reference/MANIFEST.sha256"
    records = [line.split("  ", 1) for line in manifest.read_text().splitlines()]
    if any(
        len(parts) != 2 or not re.fullmatch(r"[0-9a-f]{64}", parts[0])
        for parts in records
    ):
        raise ValueError("Invalid hash manifest.")
    names = [name for _, name in records]
    if len(names) != len(set(names)) or any(
        Path(name).is_absolute() or ".." in Path(name).parts for name in names
    ):
        raise ValueError("Invalid manifest path or duplicate entry.")
    missing = sum(not (root / name).is_file() for name in names)
    mismatches = sum(
        (root / name).is_file() and digest(root / name) != expected
        for expected, name in records
    )
    extra = manifest_files(root) - set(names)
    if missing or mismatches or extra:
        raise ValueError(
            f"{missing} missing, {mismatches} hash mismatches, {len(extra)} extra files"
        )
    cases = sorted((root / "reference/corpus").glob("*.txt"))
    if len(cases) < 330:
        raise ValueError("The corpus needs at least 330 cases.")
    expected_paths = {
        f"reference/{folder}/{case.stem}{suffix}"
        for case in cases
        for folder, suffix in (
            ("corpus", ".txt"),
            ("golden/O0", ".json"),
            ("golden/O2", ".json"),
        )
    }
    if set(names) != expected_paths:
        raise ValueError("The manifest does not cover both builds and each case.")
    outputs = read_goldens(root, cases)
    for level in ("O0", "O2"):
        for case in cases:
            check_case_output(case, outputs[level][case.stem])
    analytic = analytic_check(outputs)
    report = coverage(outputs)
    check_coverage(report)
    add_gcov(root, report)
    if report != json.loads((root / "reference/coverage.json").read_text()):
        raise ValueError("Coverage differs from the golden outputs.")
    if measure_spread(outputs) != json.loads(
        (root / "reference/spread.json").read_text()
    ):
        raise ValueError("Spread differs from the golden outputs.")
    for level in ("O0", "O2"):
        compile_commands(build_root, level)
        if not (build_root / level / "ref_driver").is_file():
            raise ValueError(
                f"Build the {level} driver with freeze_reference.sh first."
            )
    with tempfile.TemporaryDirectory(prefix="osqp-check-") as temp:
        for case in cases:
            first, second = Path(temp) / "first.json", Path(temp) / "second.json"
            driver = build_root / "O2/ref_driver"
            run_driver(driver, case, first)
            run_driver(driver, case, second)
            golden = root / f"reference/golden/O2/{case.stem}.json"
            if (
                first.read_bytes() != second.read_bytes()
                or first.read_bytes() != golden.read_bytes()
            ):
                raise ValueError(f"Rerun differs from the golden bytes: {case.name}")
    print(
        f"{len(cases)} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )
    print(analytic)
    for code, value in report["statuses"].items():
        print(f"status {code} ({value['name']}): {value['cases']}")


def self_test(root, build_root):
    # First prove that the normal check passes. Each fault then uses a new copy.
    check(root, build_root)
    with tempfile.TemporaryDirectory(prefix="osqp-self-test-") as temp:
        copy = Path(temp) / "copy"
        shutil.copytree(root / "reference", copy / "reference")
        shutil.copytree(root / "vendor", copy / "vendor")
        shutil.copyfile(root / "THIRD-PARTY-NOTICES", copy / "THIRD-PARTY-NOTICES")
        golden = copy / "reference/golden/O2/analytic_lower.json"
        original = golden.read_bytes()
        golden.write_bytes(b"[" + original[1:])
        for name, restore in (("changed golden byte", True), ("missing case", False)):
            if not restore:
                golden.write_bytes(original)
                (copy / "reference/corpus/analytic_lower.txt").unlink()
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
            expected = "1 hash mismatches" if restore else "1 missing"
            if result.returncode != 1 or expected not in result.stderr:
                raise ValueError(f"Self-test did not detect the fault: {name}")
            print(f"self-test {name}: exit 1 ({result.stderr.strip()})")
    print("self-test passed: 2 faults detected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_REFERENCE_BUILD_ROOT", BUILD_ROOT)),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        action = record if args.record else self_test if args.self_test else check
        action(args.root.resolve(), args.build_root.resolve())
    except (
        ValueError,
        OSError,
        subprocess.SubprocessError,
        KeyError,
        TypeError,
    ) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
