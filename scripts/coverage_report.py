# SPDX-License-Identifier: Apache-2.0
"""Measure the C reference with gcov. Coverage is not a parity proof."""

import argparse
import gzip
import json
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

from check_reference import ROOT, check_sources, digest, run_driver, write_json

BUILD = Path.home() / ".cache/osqp-rs/coverage-build"
ENV = dict(os.environ, RAYON_NUM_THREADS="2", CARGO_BUILD_JOBS="2", LC_ALL="C")
# Each entry must name a limit of this build or of the case format.
REASON_GROUPS = [
    (
        "OSQP_ENABLE_DERIVATIVES is OFF, so the driver cannot call the derivative path.",
        (
            "_adj_assemble_csc _adj_perturb _backshift_colptrs _colcount_block "
            "_colcount_diag _colcount_to_colptr _fill_block _fill_diag_values "
            "adjoint_derivative_qdldl adjoint_derivative_linsys_solver "
            "osqp_adjoint_derivative_compute osqp_adjoint_derivative_get_mat "
            "osqp_adjoint_derivative_get_vec OSQPMatrix_copy_new OSQPMatrix_triu_to_symm "
            "OSQPMatrix_vstack OSQPVectorf_concat OSQPVectorf_ew_min_vec "
            "OSQPVectorf_norm_2 OSQPVectorf_subvector_assign "
            "OSQPVectorf_subvector_assign_scalar OSQPVectorf_subvector_byrows "
            "OSQPVectori_new triu_to_csc vstack triplet_to_csc vec_negate"
        ),
    ),
    (
        "OSQP_CODEGEN is OFF, and the case format has no code generation call.",
        (
            "OSQPCodegenDefines_free OSQPCodegenDefines_new "
            "osqp_codegen osqp_set_default_codegen_defines "
            "OSQPMatrix_get_csc OSQPMatrix_get_i OSQPMatrix_get_p OSQPMatrix_get_x"
        ),
    ),
    (
        "OSQP_ENABLE_PRINTING is OFF, so no solver banner or solver name is requested.",
        "name_qdldl osqp_algebra_device_name osqp_algebra_name amd_l_control amd_l_info",
    ),
    (
        "The builtin QDLDL build has no indirect solver or diagonal preconditioner path.",
        (
            "csc_AtDA_extract_diag csc_extract_diag float_vec_set_scalar "
            "OSQPMatrix_AtDA_extract_diag OSQPMatrix_extract_diag"
        ),
    ),
    (
        "The driver supplies CSC matrices, so the CSR KKT path cannot run.",
        "_kkt_assemble_csr triplet_to_csr",
    ),
    (
        "The driver supplies matrices and vectors, with no internal equality-test call.",
        "csc_is_eq OSQPMatrix_is_eq OSQPVectorf_is_eq",
    ),
    (
        "The case format has no internal vector or matrix accessor call.",
        "OSQPVectori_length OSQPMatrix_get_n",
    ),
    (
        "The driver uses OSQPCscMatrix_new for every input and cannot select another matrix constructor.",
        (
            "OSQPCscMatrix_diag_scalar OSQPCscMatrix_diag_vec "
            "OSQPCscMatrix_identity OSQPCscMatrix_zeros"
        ),
    ),
    (
        "The driver keeps settings on the stack and cannot select heap settings allocation.",
        "OSQPSettings_free OSQPSettings_new",
    ),
    (
        "The case format has no version, capabilities or dimensions query.",
        "osqp_version osqp_capabilities osqp_get_dimensions SuiteSparse_version",
    ),
    (
        "Timing is disabled by OSQP_ENABLE_PROFILING=OFF and no timing call is in the case format.",
        "SuiteSparse_tic SuiteSparse_toc SuiteSparse_time",
    ),
    (
        "The builtin QDLDL build uses real matrices and does not request complex arithmetic.",
        "SuiteSparse_divcomplex SuiteSparse_hypot",
    ),
    (
        "The QDLDL AMD wrapper allocates fixed work arrays and cannot request reallocation from a case.",
        "SuiteSparse_realloc",
    ),
    (
        "The QDLDL AMD wrapper passes a NULL Control pointer and does not call the defaults helper.",
        "amd_l_defaults",
    ),
    (
        "The driver rejects unsorted or duplicate matrix entries, so AMD cannot receive a jumbled matrix.",
        "amd_l_preprocess",
    ),
    (
        "The driver supplies a general A and upper-triangle P; scaling requests row norms only for A.",
        "csc_row_norm_inf_sym_triu",
    ),
    (
        "The solve and update paths use matrix-vector beta values of zero or one; the driver cannot set beta.",
        "vec_mult_scalar",
    ),
    (
        "The case format has no sparse-to-dense conversion call.",
        "csc_to_dns",
    ),
    (
        "The builtin QDLDL build has no caller of the vector difference norm and the case format cannot request it.",
        "OSQPVectorf_norm_inf_diff",
    ),
    (
        "The osqp_error macro in this build calls _osqp_error and the driver cannot select the file-and-line variant.",
        "_osqp_error_line",
    ),
]
REASONS = {
    function: reason
    for reason, functions in REASON_GROUPS
    for function in functions.split()
}


def command(args, cwd, log):
    result = subprocess.run(
        args, cwd=cwd, env=ENV, capture_output=True, text=True, check=False
    )
    with log.open("a") as stream:
        stream.write(shlex.join(map(str, args)) + "\n" + result.stdout + result.stderr)
    if result.returncode:
        raise ValueError(f"Command failed; see {log.name}.")


def measure(root, build):
    check_sources(root)
    build.mkdir(parents=True, exist_ok=True)
    log = build / "coverage.log"
    log.write_text("")
    options = {
        "CMAKE_POLICY_VERSION_MINIMUM": "3.5",
        "CMAKE_C_COMPILER": "/usr/bin/gcc",
        "CMAKE_CXX_COMPILER": "/usr/bin/g++",
        "CMAKE_BUILD_TYPE": "None",
        "CMAKE_C_FLAGS": "-O0 -ffp-contract=off --coverage",
        "REFERENCE_C_FLAGS": "-O0 -ffp-contract=off --coverage",
        "CMAKE_EXPORT_COMPILE_COMMANDS": "ON",
        "FETCHCONTENT_SOURCE_DIR_QDLDL": str(root / "vendor/osqp/qdldl"),
        "FETCHCONTENT_FULLY_DISCONNECTED": "ON",
        "OSQP_BUILD_SHARED_LIB": "OFF",
        "OSQP_BUILD_STATIC_LIB": "ON",
        "OSQP_BUILD_DEMO_EXE": "OFF",
        "OSQP_BUILD_UNITTESTS": "OFF",
        "OSQP_ALGEBRA_BACKEND": "builtin",
        "OSQP_USE_FLOAT": "OFF",
        "OSQP_USE_LONG": "ON",
        "OSQP_ENABLE_PRINTING": "OFF",
        "OSQP_ENABLE_PROFILING": "OFF",
        "OSQP_ENABLE_INTERRUPT": "OFF",
        "OSQP_CODEGEN": "OFF",
        "OSQP_ENABLE_DERIVATIVES": "OFF",
    }
    command(
        ["cmake", "-S", str(root / "reference/driver"), "-B", str(build)]
        + [f"-D{key}={value}" for key, value in options.items()],
        build,
        log,
    )
    command(["cmake", "--build", str(build), "-j2"], build, log)
    # Counters describe this run only, including when the build is reused.
    for path in build.rglob("*.gcda"):
        path.unlink()
    cases = sorted((root / "reference/corpus").glob("*.txt"))
    for case in cases:
        run_driver(build / "ref_driver", case, build / "output.json")
    files = {}
    entries = json.loads((build / "compile_commands.json").read_text())
    for entry in entries:
        source = Path(entry["file"])
        if not source.is_relative_to(root / "vendor/osqp"):
            continue
        args = shlex.split(entry["command"])
        if (
            Path(args[0]).resolve() != Path("/usr/bin/gcc").resolve()
            or [arg for arg in args if arg.startswith("-O")] != ["-O0"]
            or "--coverage" not in args
            or "-ffp-contract=off" not in args
            or any(arg.startswith(("-ffast-math", "-march")) for arg in args)
        ):
            raise ValueError("Invalid coverage compiler or flags.")
        obj = Path(entry["directory"]) / args[args.index("-o") + 1]
        with tempfile.TemporaryDirectory(dir=build, prefix="gcov-") as temp:
            command(["gcov", "-b", "-j", str(obj)], Path(temp), log)
            reports = list(Path(temp).glob("*.gcov.json.gz"))
            if len(reports) != 1:
                raise ValueError("Expected one gcov report per object.")
            with gzip.open(reports[0], "rt") as stream:
                data = json.load(stream)
        for item in data["files"]:
            if Path(item["file"]).resolve() != source.resolve():
                continue
            lines = item["lines"]
            functions = item["functions"]
            branches = [b for line in lines for b in line.get("branches", [])]
            name = source.relative_to(root).as_posix()
            files[name] = {
                "lines_executed": sorted(v["line_number"] for v in lines if v["count"]),
                "lines_not_executed": sorted(
                    v["line_number"] for v in lines if not v["count"]
                ),
                "functions": {
                    f["name"]: {"calls": f["execution_count"], "line": f["start_line"]}
                    for f in functions
                },
                "functions_never_called": sorted(
                    f["name"] for f in functions if not f["execution_count"]
                ),
                "branches": {
                    "total": len(branches),
                    "executed": sum(b["count"] > 0 for b in branches),
                    "counts": [
                        {"line": line["line_number"], "branches": line["branches"]}
                        for line in lines
                        if line.get("branches")
                    ],
                },
            }
    if not files or len(files) != len(entries) - 1:
        raise ValueError("The report must cover each compiled library source.")
    unreachable = [
        {"file": name, "function": function, "reason": REASONS.get(function, "")}
        for name, item in sorted(files.items())
        for function in item["functions_never_called"]
    ]
    excluded = []
    for source in sorted((root / "vendor/osqp").rglob("*.c")):
        name = source.relative_to(root).as_posix()
        if name not in files:
            if source.name == "codegen.c":
                reason = "OSQP_CODEGEN is OFF."
            elif source.name == "derivative.c":
                reason = "OSQP_ENABLE_DERIVATIVES is OFF."
            elif source.name.startswith("interrupt_"):
                reason = "OSQP_ENABLE_INTERRUPT is OFF; no platform interrupt file is compiled."
            elif source.name.startswith(("profilers", "timing_")):
                reason = "OSQP_ENABLE_PROFILING is OFF; no profiler or platform timing file is compiled."
            elif source.name == "reduced_kkt.c":
                reason = "The builtin QDLDL build uses the full KKT system; reduced KKT is for an indirect solver."
            else:
                raise ValueError(f"Excluded source needs a reason: {name}")
            excluded.append({"file": name, "reason": reason})
    report = {
        "build": "-O0 -ffp-contract=off --coverage; system gcc; builtin; QDLDL; long; double",
        "note": "Line coverage is not value coverage or proof of Rust parity; branch counts include compiler branches.",
        "cases": len(cases),
        "corpus_sha256": {p.name: digest(p) for p in cases},
        "source_sha256": {
            name: digest(root / name)
            for name in sorted(
                files.keys()
                | {
                    "reference/driver/ref_driver.c",
                    "reference/driver/CMakeLists.txt",
                    "reference/driver/flags.cmake",
                }
            )
        },
        "files": files,
        "excluded": excluded,
        "unreachable": unreachable,
    }
    report["totals"] = totals(report)
    write_json(root / "reference/coverage_gcov.json", report)
    return report


def totals(report):
    files = list(report["files"].values())
    functions = sum(len(item["functions"]) for item in files)
    hit = sum(f["calls"] > 0 for item in files for f in item["functions"].values())
    explained = sum(
        bool(item.get("reason", "").strip()) for item in report["unreachable"]
    )
    return {
        "functions": functions,
        "functions_hit": hit,
        "explained_unreachable": explained,
        "unexplained": functions - hit - explained,
        "lines_executed": sum(len(item["lines_executed"]) for item in files),
        "lines_total": sum(
            len(item["lines_executed"]) + len(item["lines_not_executed"])
            for item in files
        ),
        "branches_executed": sum(item["branches"]["executed"] for item in files),
        "branches_total": sum(item["branches"]["total"] for item in files),
    }


def validate(report):
    expected = {
        (name, function)
        for name, item in report["files"].items()
        for function, f in item["functions"].items()
        if not f["calls"]
    }
    actual = [(item["file"], item["function"]) for item in report["unreachable"]]
    if len(actual) != len(set(actual)) or set(actual) != expected:
        raise ValueError("Unreachable entries differ from the uncalled functions.")
    unexplained = [
        item["function"]
        for item in report["unreachable"]
        if not item.get("reason", "").strip()
    ]
    if unexplained:
        raise ValueError("Functions without a reason: " + ", ".join(unexplained))
    if report["totals"] != totals(report):
        raise ValueError("Coverage totals differ from the file counts.")


def show(report):
    t = totals(report)
    print(
        f"functions in scope {t['functions']}, hit {t['functions_hit']}, explained unreachable {t['explained_unreachable']}, unexplained {t['unexplained']}"
    )
    for name, item in sorted(report["files"].items()):
        hit = len(item["lines_executed"])
        print(f"{name}: {hit}/{hit + len(item['lines_not_executed'])} lines")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-root", type=Path, default=BUILD)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        if args.self_test or args.report:
            path = args.report or ROOT / "reference/coverage_gcov.json"
            report = json.loads(path.read_text())
        else:
            build = args.build_root.resolve()
            if not build.is_relative_to(Path.home() / ".cache/osqp-rs"):
                raise ValueError("Use a coverage build folder in the reference cache.")
            golden_root = Path(
                os.environ.get(
                    "OSQP_REFERENCE_BUILD_ROOT",
                    Path.home() / ".cache/osqp-rs/reference-builds",
                )
            ).resolve()
            for level in ("O0", "O2"):
                golden = (golden_root / level).resolve()
                if build.is_relative_to(golden) or golden.is_relative_to(build):
                    raise ValueError(
                        "The coverage folder must not overlap a golden build folder."
                    )
            report = measure(ROOT, build)
        validate(report)
        if args.self_test:
            if not report["unreachable"]:
                raise ValueError("The self-test needs an unreachable function.")
            with tempfile.TemporaryDirectory(prefix="osqp-gcov-test-") as temp:
                del report["unreachable"][0]["reason"]
                copy = Path(temp) / "coverage.json"
                write_json(copy, report)
                result = subprocess.run(
                    [
                        sys.executable,
                        str(Path(__file__).resolve()),
                        "--report",
                        str(copy),
                    ],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if result.returncode != 1 or "without a reason" not in result.stderr:
                    raise ValueError("Self-test did not detect the missing reason.")
                print(f"self-test removed reason: exit 1 ({result.stderr.strip()})")
            print("self-test passed: 1 fault detected")
        else:
            show(report)
            if not args.report:
                path = ROOT / "reference/coverage.json"
                summary = json.loads(path.read_text())
                summary["gcov"] = report["totals"]
                write_json(path, summary)
    except (
        ValueError,
        OSError,
        KeyError,
        TypeError,
        subprocess.SubprocessError,
    ) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
