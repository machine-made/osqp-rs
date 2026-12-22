#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check the QDLDL linear-system reference outputs."""

import argparse
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "reference/linsys"
# Use the memory-limiting wrapper where it is installed, as the freeze scripts do.
JOBSCOPE = ["jobscope"] if shutil.which("jobscope") else []
BUILD_ROOT = Path.home() / ".cache/osqp-rs/linsys-builds"
SOURCE = "vendor/osqp/algebra/_common/lin_sys/qdldl/qdldl_interface.c"
ADJOINT = {
    "adjoint_derivative_qdldl",
    "_colcount_diag",
    "_colcount_block",
    "_colcount_to_colptr",
    "_fill_block",
    "_fill_diag_values",
    "_backshift_colptrs",
    "_adj_perturb",
    "_adj_assemble_csc",
}
# A null KKT returns code 3 before the factor. Code 4 means the factor ran.
PARENT = {
    "LDL_factor": "init_linsys_solver_qdldl",
    "permute_KKT": "init_linsys_solver_qdldl",
    "LDLSolve": "solve_linsys_qdldl",
}
PARENT_CODES = {"LDL_factor": {0, 4}, "permute_KKT": {0, 4}, "LDLSolve": None}
TRACE_COUNTS = {
    "init_linsys_solver_qdldl": 398,
    "solve_linsys_qdldl": 23513,
    "update_linsys_solver_matrices_qdldl": 13,
    "update_linsys_solver_rho_vec_qdldl": 62,
    "update_settings_linsys_solver_qdldl": 5,
    "warm_start_linsys_solver_qdldl": 594,
}
FIXED = {
    "driver/CMakeLists.txt",
    "driver/linsys_driver.c",
    "driver/state_dump.h",
    "driver/trace.c",
    "ROUTINES.json",
    "BUILD.json",
    "spread.json",
    "coverage.json",
    "trace.json",
    "mutation_checks.json",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def preview(value):
    return json.dumps(value)[:60]


def compare(left, right, path="$"):
    if type(left) is not type(right):
        raise ValueError(f"Output types differ at {path}")
    if isinstance(left, dict):
        if left.keys() != right.keys():
            raise ValueError(f"Output fields differ at {path}")
        return sum(compare(left[key], right[key], f"{path}.{key}") for key in left)
    if isinstance(left, list):
        if len(left) != len(right):
            raise ValueError(f"Output lengths differ at {path}")
        return sum(
            compare(a, b, f"{path}[{i}]") for i, (a, b) in enumerate(zip(left, right))
        )
    if left == right:
        return 0
    if isinstance(left, str) and all(
        re.fullmatch(r"[0-9a-f]{16}", item)
        and int(item, 16) & 0x7FF0000000000000 == 0x7FF0000000000000
        and int(item, 16) & 0x000FFFFFFFFFFFFF
        for item in (left, right)
    ):
        return 1
    raise ValueError(f"Output differs at {path}: {preview(left)} {preview(right)}")


def leaves(value):
    if isinstance(value, dict):
        return sum(leaves(item) for item in value.values())
    if isinstance(value, list):
        return sum(leaves(item) for item in value)
    return 1


def save(path, value):
    text = json.dumps(value, indent=2) + "\n"
    if path.exists() and path.read_text() != text:
        raise ValueError(f"Existing reference differs: {path.name}")
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)


def command(args, cwd=None):
    result = subprocess.run(args, cwd=cwd, capture_output=True, check=False)
    if result.returncode != 0:
        err = result.stderr.decode(errors="replace")[-800:]
        raise ValueError(f"Command failed ({result.returncode}): {err}")
    return result


def run(driver, case, output):
    result = subprocess.run(
        [str(driver), str(case), str(output)], capture_output=True, check=False
    )
    if result.returncode != 0:
        err = result.stderr.decode(errors="replace")[-400:]
        raise ValueError(f"Driver failed on {case.name}: {err}")
    return output.read_bytes()


def files(root):
    found = set(FIXED)
    for folder in ("cases", "golden/O0", "golden/O2"):
        for path in (root / folder).glob("*.txt"):
            found.add(path.relative_to(root).as_posix())
    side_dir = root / "sides"
    if side_dir.is_dir():
        for path in side_dir.iterdir():
            if path.is_file():
                found.add(path.relative_to(root).as_posix())
    return found


def routine_names(root):
    return [
        item["c_function"]
        for item in json.loads((root / "ROUTINES.json").read_text())["routines"]
    ]


def attributed(name, steps):
    if name in PARENT:
        parent = PARENT[name]
        codes = PARENT_CODES[name]
        chosen = [step for step in steps if step["call"] == parent]
        if codes is not None:
            chosen = [step for step in chosen if step["return_code"] in codes]
        return chosen
    return [step for step in steps if step["call"] == name]


def spread(root):
    names = routine_names(root)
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
        for name in names
    }
    cases = sorted((root / "cases").glob("*.txt"))
    for case in cases:
        pair = [
            json.loads((root / f"golden/{level}" / case.name).read_text())
            for level in ("O0", "O2")
        ]
        compare(pair[0], pair[1])
        for name in names:
            steps = [attributed(name, item["steps"]) for item in pair]
            if not steps[0]:
                continue
            stats[name]["cases"] += 1
            stats[name]["values"] += leaves(steps[0])
            stats[name]["nan_only_differences"] += compare(steps[0], steps[1], name)
    if len(cases) < 300 or any(item["cases"] < 1 for item in stats.values()):
        raise ValueError("Need at least 300 cases and one case per routine")
    return {
        "cases": len(cases),
        "builds": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
        "rule": "NaNs compare as a class; every other value and integer is exact.",
        "routines": stats,
    }


def check_builds(build):
    for level in ("O0", "O2"):
        commands = json.loads((build / level / "compile_commands.json").read_text())
        if not any(item["file"].endswith("/qdldl_interface.c") for item in commands):
            raise ValueError("Missing reference source")
        for item in commands:
            if (
                re.findall(r"(?<!\S)-O\S+", item["command"]) != [f"-{level}"]
                or "-ffp-contract=off" not in item["command"]
            ):
                raise ValueError("Invalid reference flags")
        config = (build / level / "osqp/include/public/osqp_configure.h").read_text()
        if "#define OSQP_USE_LONG" not in config or "#define OSQP_USE_FLOAT" in config:
            raise ValueError("Use double and 64-bit indices")


def hand_check(root):
    # C computes D as -0.25 minus (1 * (1/3)). That bit pattern is not Python's -7/12.
    data = json.loads((root / "golden/O2/hand_1x1.txt").read_text())
    init, solve = data["steps"][0], data["steps"][1]
    kkt = init["KKT"]["x"]
    dee = init["D"]
    ell = init["L"]["x"]
    perm = init["P"]
    sol = solve["solution"]
    ok = (
        perm == [0, 1]
        and kkt == ["4008000000000000", "3ff0000000000000", "bfd0000000000000"]
        and dee[0] == "4008000000000000"
        and dee[1] == "bfe2aaaaaaaaaaaa"
        and "3fd5555555555555" in ell
        and sol == ["3ff0000000000000", "3ff0000000000000"]
    )
    if not ok:
        print("KKT x", kkt, file=sys.stderr)
        print("D", dee, file=sys.stderr)
        print("L x", ell, file=sys.stderr)
        print("P", perm, file=sys.stderr)
        print("solution", sol, file=sys.stderr)
        raise ValueError("Hand case bits differ")


def error_init(root, name):
    step = json.loads((root / "golden/O2" / name).read_text())["steps"][0]
    if step["return_code"] != 4 or step.get("solver") is not None:
        raise ValueError(f"{name} did not return the nonconvex code")


def factor_same(root, name, call, label):
    steps = json.loads((root / "golden/O2" / name).read_text())["steps"]
    init = steps[0]
    later = next(step for step in steps if step["call"] == call)
    for key in ("L", "D", "Dinv"):
        if init[key] != later[key]:
            raise ValueError(f"{label} changed the factor: {key}")


def known_answers(root):
    hand_check(root)
    error_init(root, "zero_pivot.txt")
    error_init(root, "nonconvex_diag.txt")
    factor_same(
        root, "repeat_rho.txt", "update_linsys_solver_rho_vec_qdldl", "repeat rho"
    )
    factor_same(
        root,
        "repeat_matrices.txt",
        "update_linsys_solver_matrices_qdldl",
        "repeat matrices",
    )


def line_reason(line, functions, source_lines):
    owner = ""
    for function in functions:
        if function["start_line"] <= line <= function["end_line"]:
            owner = function["name"]
            break
    if owner == "name_qdldl":
        return "The solver name is never called. Rust keeps no name string."
    if owner in ADJOINT or line >= 530:
        return "The adjoint derivative is never called. Rust has no adjoint derivative."
    fixed = {
        106: "form_KKT writes an upper matrix. A negative count does not occur.",
        163: "AMD returns an error only for an invalid pattern.",
        164: "AMD returns an error only for an invalid pattern.",
        358: "KKT is null only when allocation fails. The driver does not force it.",
        359: "KKT is null only when allocation fails. The driver does not force it.",
        360: "KKT is null only when allocation fails. The driver does not force it.",
    }
    if line in fixed:
        return fixed[line]
    text = source_lines[line - 1].strip()
    print(f"Unexplained line {line}: {text}", file=sys.stderr)
    raise ValueError(f"Unexplained line {line}: {text}")


def function_spans(functions):
    ordered = sorted(functions, key=lambda item: item.get("start_line") or 0)
    spans = []
    for index, function in enumerate(ordered):
        start = function.get("start_line") or 0
        end = function.get("end_line") or 0
        if end < start:
            end = (
                (ordered[index + 1]["start_line"] - 1)
                if index + 1 < len(ordered)
                else start
            )
        spans.append(
            {
                "name": function["name"],
                "start_line": start,
                "end_line": end,
                "calls": function.get("execution_count", 0),
            }
        )
    return spans


def coverage(root, build):
    for path in (build / "coverage").rglob("*.gcda"):
        path.unlink()
    driver = build / "coverage" / "linsys_driver"
    cases = sorted((root / "cases").glob("*.txt"))
    with tempfile.TemporaryDirectory(prefix="linsys-coverage-") as folder:
        folder = Path(folder)
        for index, case in enumerate(cases):
            run(driver, case, folder / "output.txt")
            if index % 100 == 0:
                print(f"coverage cases {index}", flush=True)
        corpus = folder / "corpus_driver"
        command(
            [
                *JOBSCOPE,
                "/usr/bin/gcc",
                "-O0",
                "-ffp-contract=off",
                "--coverage",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-pedantic",
                "-I",
                str(REPO / "vendor/osqp/include/public"),
                "-I",
                str(build / "coverage/osqp/include/public"),
                str(REPO / "reference/driver/ref_driver.c"),
                str(build / "coverage/osqp/out/libosqpstatic.a"),
                "-lm",
                "-o",
                str(corpus),
            ]
        )
        corpus_cases = sorted((REPO / "reference/corpus").glob("*.txt"))
        for index, case in enumerate(corpus_cases):
            run(corpus, case, folder / "output.txt")
            if index % 50 == 0:
                print(f"coverage corpus {index}", flush=True)
        gcno = next((build / "coverage").rglob("qdldl_interface.c.gcno"))
        result = subprocess.run(
            ["gcov", "--json-format", "--branch-probabilities", "--stdout", str(gcno)],
            cwd=gcno.parent,
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode != 0:
            raise ValueError(f"gcov failed: {result.stderr[-400:]}")
        data = json.loads(result.stdout)
    entry = next(
        item for item in data["files"] if item["file"].endswith("/qdldl_interface.c")
    )
    spans = function_spans(entry["functions"])
    source_lines = (REPO / SOURCE).read_text().splitlines()
    lines = entry["lines"]
    gaps = []
    for line in lines:
        if line["count"] == 0:
            number = line["line_number"]
            gaps.append(
                {"line": number, "reason": line_reason(number, spans, source_lines)}
            )
    branches = [item for line in lines for item in line.get("branches", [])]
    report = {
        "flags": "-O0 -ffp-contract=off --coverage",
        "files": {
            SOURCE: {
                "sha256": digest(REPO / SOURCE),
                "lines": len(lines),
                "lines_reached": sum(line["count"] > 0 for line in lines),
                "branches": len(branches),
                "branches_reached": sum(item["count"] > 0 for item in branches),
                "functions": [
                    {"function": item["name"], "calls": item["calls"]} for item in spans
                ],
                "unreached_lines": gaps,
            }
        },
        "unexplained": 0,
    }
    save(root / "coverage.json", report)
    print(f"coverage unexplained {report['unexplained']}", flush=True)
    return report


def validate_coverage(root):
    report = json.loads((root / "coverage.json").read_text())
    if set(report["files"]) != {SOURCE}:
        raise ValueError("Coverage source set differs")
    data = report["files"][SOURCE]
    if data["sha256"] != digest(REPO / SOURCE):
        raise ValueError("Coverage source hash differs")
    for gap in data["unreached_lines"]:
        if not str(gap.get("reason", "")).strip():
            raise ValueError("Missing coverage reason")
    if report["unexplained"] != 0:
        raise ValueError("Unexplained coverage lines")


def includes(build):
    vendor = REPO / "vendor/osqp"
    return [
        "-I",
        str(vendor / "include/public"),
        "-I",
        str(vendor / "include/private"),
        "-I",
        str(vendor / "algebra/_common"),
        "-I",
        str(vendor / "algebra/builtin"),
        "-I",
        str(vendor / "algebra/_common/lin_sys/qdldl"),
        "-I",
        str(REPO / "reference/linsys/driver"),
        "-I",
        str(build / "osqp/include/public"),
        "-I",
        str(build / "osqp/include/private"),
        "-I",
        str(build / "_deps/qdldl-build/include"),
    ]


def record_trace(root, build):
    driver = build / "trace_driver"
    command(
        [
            *JOBSCOPE,
            "/usr/bin/gcc",
            "-O2",
            "-ffp-contract=off",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-pedantic",
            *includes(build / "O2"),
            str(REPO / "reference/linsys/driver/trace.c"),
            str(REPO / "reference/linsys/driver/zero_malloc.c"),
            str(REPO / "reference/driver/ref_driver.c"),
            str(build / "O2/osqp/out/libosqpstatic.a"),
            "-Wl,--wrap=init_linsys_solver_qdldl",
            "-Wl,--wrap=malloc",
            "-lm",
            "-o",
            str(driver),
        ]
    )
    calls = []
    quiet = []
    (root / "sides").mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="linsys-trace-") as folder:
        folder = Path(folder)
        for index, case in enumerate(sorted((REPO / "reference/corpus").glob("*.txt"))):
            log = folder / "calls.jsonl"
            if log.exists():
                log.unlink()
            env = os.environ.copy()
            env["OSQP_LINSYS_TRACE"] = str(log)
            env["OSQP_LINSYS_SIDES"] = str(root / "sides")
            env["OSQP_LINSYS_CASE"] = case.name
            result = subprocess.run(
                [str(driver), str(case), str(folder / "output")],
                env=env,
                capture_output=True,
                check=False,
            )
            if result.returncode != 0:
                err = result.stderr.decode(errors="replace")[-400:]
                raise ValueError(f"Trace failed on {case.name}: {err}")
            # Setup can fail before the solver exists. That run writes no trace.
            if not log.is_file():
                quiet.append(case.name)
                continue
            for call_index, line in enumerate(log.read_text().splitlines()):
                item = json.loads(line)
                if item["call_index"] != call_index or item["case"] != case.name:
                    raise ValueError("Trace record is out of order")
                calls.append(item)
            if index % 50 == 0:
                print(f"trace corpus {index}", flush=True)
        if quiet:
            print(f"trace without calls {len(quiet)} first {quiet[0]}", flush=True)
    got = {name: 0 for name in TRACE_COUNTS}
    for item in calls:
        got[item["call"]] = got.get(item["call"], 0) + 1
    if got != TRACE_COUNTS:
        raise ValueError(f"Trace counts differ: {got}")
    report = {
        "init": got["init_linsys_solver_qdldl"],
        "solve": got["solve_linsys_qdldl"],
        "update_matrices": got["update_linsys_solver_matrices_qdldl"],
        "update_rho_vec": got["update_linsys_solver_rho_vec_qdldl"],
        "update_settings": got["update_settings_linsys_solver_qdldl"],
        "warm_start": got["warm_start_linsys_solver_qdldl"],
        "calls": calls,
    }
    save(root / "trace.json", report)
    side_bytes = sum(
        path.stat().st_size for path in (root / "sides").iterdir() if path.is_file()
    )
    print(f"trace calls {len(calls)} side_bytes {side_bytes}", flush=True)


def check_trace(root):
    report = json.loads((root / "trace.json").read_text())
    got = {name: 0 for name in TRACE_COUNTS}
    for item in report["calls"]:
        got[item["call"]] += 1
        if digest(root / "sides" / item["input"]) != item["input"]:
            raise ValueError("Side file hash differs")
        if not re.fullmatch(r"[0-9a-f]{64}", item["sha256"]):
            raise ValueError("Trace hash is invalid")
    if got != TRACE_COUNTS:
        raise ValueError(f"Trace counts differ: {got}")
    summary = {
        "init": got["init_linsys_solver_qdldl"],
        "solve": got["solve_linsys_qdldl"],
        "update_matrices": got["update_linsys_solver_matrices_qdldl"],
        "update_rho_vec": got["update_linsys_solver_rho_vec_qdldl"],
    }
    for key, value in summary.items():
        if report[key] != value:
            raise ValueError("Trace summary differs")


def permuted_case(root):
    for path in sorted((root / "golden/O2").glob("*.txt")):
        init = json.loads(path.read_text())["steps"][0]
        perm = init.get("P")
        if isinstance(perm, list) and perm != list(range(len(perm))):
            return path.name
    raise ValueError("No permuted factor")


def retarget(command_text, source, obj):
    out = []
    skip = False
    saw_output = False
    saw_source = False
    for token in shlex.split(command_text):
        if skip:
            out.append(str(obj))
            skip = False
            saw_output = True
            continue
        if token == "-o":
            out.append(token)
            skip = True
            continue
        if token.endswith("/qdldl_interface.c"):
            out.append(str(source))
            saw_source = True
            continue
        out.append(token)
    if not saw_output or not saw_source:
        raise ValueError("Cannot retarget the compile command")
    return out


def bit_flips(root, build):
    commands = json.loads((build / "O2/compile_commands.json").read_text())
    item = next(
        entry for entry in commands if entry["file"].endswith("/qdldl_interface.c")
    )
    archive = build / "O2/osqp/out/libosqpstatic.a"
    driver_obj = next((build / "O2").rglob("linsys_driver.c.o"))
    zero_obj = next((build / "O2").rglob("zero_malloc.c.o"))
    source_text = (REPO / SOURCE).read_text()
    # The one-by-one map entry equals its index, so that edit changes nothing.
    patches = [
        (
            "permute_KKT_map",
            "case_144.txt",
            "PtoKKT[i] = KtoPKPt[PtoKKT[i]];",
            "PtoKKT[i] = KtoPKPt[i];",
        ),
        (
            "LDLSolve_permute",
            permuted_case(root),
            "bp[j] = b[P[j]];",
            "bp[j] = b[j];",
        ),
        (
            "rho_inv_scale",
            "repeat_rho.txt",
            "    // Update internal rho_inv_vec\n    if (s->rho_inv_vec) {\n      rhov = rho_vec->values;\n      for (i = 0; i < m; i++){\n          s->rho_inv_vec[i] = 1. / rhov[i];",
            "    // Update internal rho_inv_vec\n    if (s->rho_inv_vec) {\n      rhov = rho_vec->values;\n      for (i = 0; i < m; i++){\n          s->rho_inv_vec[i] = 2. / rhov[i];",
        ),
    ]
    report = {}
    with tempfile.TemporaryDirectory(prefix="linsys-mutation-", dir=build) as folder:
        folder = Path(folder)
        for name, case, old, new in patches:
            if source_text.count(old) != 1:
                raise ValueError(f"Patch does not match once: {name}")
            mutated = folder / f"{name}.c"
            mutated.write_text(source_text.replace(old, new, 1))
            obj = folder / "qdldl_interface.c.o"
            command(
                [*JOBSCOPE, *retarget(item["command"], mutated, obj)],
                cwd=item["directory"],
            )
            library = folder / f"{name}.a"
            shutil.copy(archive, library)
            command(["ar", "r", str(library), str(obj)])
            binary = folder / name
            command(
                [
                    *JOBSCOPE,
                    "/usr/bin/gcc",
                    "-O2",
                    "-ffp-contract=off",
                    str(driver_obj),
                    str(zero_obj),
                    str(library),
                    "-Wl,--wrap=malloc",
                    "-lm",
                    "-o",
                    str(binary),
                ]
            )
            output = folder / "output.txt"
            if output.exists():
                output.unlink()
            result = subprocess.run(
                [str(binary), str(root / "cases" / case), str(output)],
                capture_output=True,
                check=False,
            )
            golden = (root / "golden/O2" / case).read_bytes()
            differs = (
                result.returncode != 0
                or not output.is_file()
                or output.read_bytes() != golden
            )
            if not differs:
                raise ValueError(f"Bit flip had no effect: {name}")
            report[name] = {
                "case": case,
                "result": "process exits non-zero"
                if result.returncode != 0
                else "bytes differ",
            }
            print(f"bit flip {name}: {report[name]['result']}", flush=True)
    save(root / "mutation_checks.json", report)


def write_build(root):
    sources = [
        path.relative_to(REPO).as_posix()
        for path in sorted((REPO / "vendor/osqp").rglob("*"))
        if path.is_file()
    ]
    sources += ["reference/driver/flags.cmake", "scripts/gen_linsys_cases.py"]
    save(
        root / "BUILD.json",
        {
            "version": "OSQP 1.0.0; builtin direct solver; QDLDL 0.1.8",
            "compiler": subprocess.check_output(
                ["/usr/bin/gcc", "--version"], text=True
            ).splitlines()[0],
            "flags": ["-O0 -ffp-contract=off", "-O2 -ffp-contract=off"],
            "types": ["double", "64-bit signed indices"],
            "source_sha256": {name: digest(REPO / name) for name in sources},
        },
    )


def manifest(root):
    text = "".join(f"{digest(root / name)}  {name}\n" for name in sorted(files(root)))
    path = root / "MANIFEST.sha256"
    if path.exists() and path.read_text() != text:
        raise ValueError("Existing manifest differs")
    if not path.exists():
        path.write_text(text)


def check_manifest(root):
    records = [
        line.split("  ", 1)
        for line in (root / "MANIFEST.sha256").read_text().splitlines()
    ]
    if any(
        len(item) != 2 or not re.fullmatch(r"[0-9a-f]{64}", item[0]) for item in records
    ):
        raise ValueError("Invalid manifest")
    names = [name for _sha, name in records]
    if len(names) != len(set(names)) or any(
        Path(name).is_absolute() or ".." in Path(name).parts for name in names
    ):
        raise ValueError("Invalid manifest paths")
    missing = sum(not (root / name).is_file() for name in names)
    mismatches = sum(
        (root / name).is_file() and digest(root / name) != sha for sha, name in records
    )
    if missing or mismatches:
        raise ValueError(f"{missing} missing, {mismatches} hash mismatches")
    if set(names) != files(root):
        raise ValueError("Manifest file set differs")


def check(root, build):
    # Reasons before hashes, so a removed reason fails before the manifest does.
    validate_coverage(root)
    check_manifest(root)
    check_trace(root)
    report = spread(root)
    if report != json.loads((root / "spread.json").read_text()):
        raise ValueError("Spread report differs")
    for name, sha in json.loads((root / "BUILD.json").read_text())[
        "source_sha256"
    ].items():
        if digest(REPO / name) != sha:
            raise ValueError("Pinned source hash differs")
    known_answers(root)
    check_builds(build)
    cases = sorted((root / "cases").glob("*.txt"))
    with tempfile.TemporaryDirectory(prefix="linsys-check-") as folder:
        folder = Path(folder)
        for level in ("O0", "O2"):
            for case in cases:
                first = run(build / level / "linsys_driver", case, folder / "first.txt")
                second = run(
                    build / level / "linsys_driver", case, folder / "second.txt"
                )
                if (
                    first != second
                    or first != (root / f"golden/{level}" / case.name).read_bytes()
                ):
                    raise ValueError(f"Rerun differs: {level}/{case.name}")
    print(
        f"{len(report['routines'])} routines, {report['cases']} cases, 0 missing, 0 hash mismatches, 2 builds, rerun identical"
    )
    for name, stat in report["routines"].items():
        print(f"{name}: {stat['cases']} cases, {stat['values']} values, 0 mismatched")


def record(root, build):
    check_builds(build)
    cases = sorted((root / "cases").glob("*.txt"))
    with tempfile.TemporaryDirectory(prefix="linsys-freeze-") as folder:
        stage = Path(folder)
        for level in ("O0", "O2"):
            (stage / "golden" / level).mkdir(parents=True)
            for index, case in enumerate(cases):
                run(
                    build / level / "linsys_driver",
                    case,
                    stage / "golden" / level / case.name,
                )
                if index % 100 == 0:
                    print(f"golden {level} {index}", flush=True)
        known_answers(stage)
        for level in ("O0", "O2"):
            for path in (stage / "golden" / level).glob("*.txt"):
                dest = root / "golden" / level / path.name
                if dest.exists() and dest.read_bytes() != path.read_bytes():
                    raise ValueError(f"Existing golden differs: {path.name}")
                dest.parent.mkdir(parents=True, exist_ok=True)
                if not dest.exists():
                    shutil.copyfile(path, dest)
    save(root / "spread.json", spread(root))
    write_build(root)
    coverage(root, build)
    record_trace(root, build)
    bit_flips(root, build)
    manifest(root)
    check(root, build)


def self_test(root, build):
    check(root, build)
    with tempfile.TemporaryDirectory(prefix="linsys-self-test-") as folder:
        copy = Path(folder) / "copy"
        shutil.copytree(root, copy)
        golden = next((copy / "golden/O2").glob("*.txt"))
        original = golden.read_bytes()
        golden.write_bytes(bytes([original[0] ^ 1]) + original[1:])
        removed = None
        data = b""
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
                if removed is None:
                    raise ValueError("Self-test lost the case")
                removed.write_bytes(data)
                report = json.loads((copy / "coverage.json").read_text())
                gap = next(
                    item
                    for info in report["files"].values()
                    for item in info["unreached_lines"]
                )
                del gap["reason"]
                (copy / "coverage.json").write_text(json.dumps(report) + "\n")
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
                raise ValueError(
                    f"Self-test failed: {fault}: {result.stderr.strip()[:300]}"
                )
            print(f"self-test {fault}: exit 1 ({expected})")
    print("self-test passed: 3 faults detected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument(
        "--build-root",
        type=Path,
        default=Path(os.environ.get("OSQP_LINSYS_BUILD_ROOT", BUILD_ROOT)),
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        action = record if args.record else self_test if args.self_test else check
        action(args.root.resolve(), args.build_root.resolve())
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        subprocess.SubprocessError,
        json.JSONDecodeError,
    ) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
