#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Fetch pinned problems and compare one subset with the C driver."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

import mat_to_case

REPO = Path(__file__).resolve().parent.parent
COMMIT = "afa738d9a66aca7f5ae223034c72f2e9c6866aff"
SOURCE = f"https://github.com/qpsolvers/maros_meszaros_qpbenchmark/tree/{COMMIT}/data"
ORIGIN = (
    "https://github.com/osqp/osqp_benchmarks/tree/"
    "5c79e870c4bd697383f66f5dff26aea29dc1ebfa/"
    "problem_classes/maros_meszaros_data"
)
N_PLUS_M_LIMIT = 20_000
NNZ_LIMIT = 200_000
READER_N = 10_000
READER_M = 10_000
LIMIT_TEXT = {
    "n_plus_m": "n + m is above 20000.",
    "nnz": "nnz(P) + nnz(A) is above 200000.",
    "reader_n": "n is outside 1 to 10000.",
    "reader_m": "m is above 10000.",
    "data": "The MAT file cannot be converted.",
}
VARIANTS = [
    {"name": "defaults", "settings": []},
    {"name": "tolerances", "settings": [["eps_abs", 1e-6], ["eps_rel", 1e-6]]},
    {"name": "polish", "settings": [["polishing", 1]]},
]
MANIFEST = REPO / "reference" / "real_data_manifest.json"
RESULT = REPO / "reference" / "parity" / "real_data.json"
PARITY = REPO / "docs" / "PARITY.md"


def require_cache() -> Path:
    """Return the cache folder, or stop when it is inside the repository."""
    raw = os.environ.get("OSQP_REAL_DATA_CACHE")
    if raw is None or raw == "":
        raise SystemExit("OSQP_REAL_DATA_CACHE is unset.")
    resolved = Path(raw).resolve()
    repo = REPO.resolve()
    if resolved == repo or repo in resolved.parents:
        raise SystemExit("The cache folder resolves inside the repository.")
    if not resolved.is_dir():
        raise SystemExit("OSQP_REAL_DATA_CACHE is not a folder.")
    return resolved


def place_pinned(dest: Path, payload: bytes, pin: str) -> None:
    """Write a payload only when its SHA-256 is the pin."""
    digest = hashlib.sha256(payload).hexdigest()
    if digest != pin:
        raise SystemExit("The payload hash differs from the pin.")
    if dest.is_file() and hashlib.sha256(dest.read_bytes()).hexdigest() == pin:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(payload)


def file_sha256(path: Path) -> str:
    """Return the SHA-256 of one file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def file_url(name: str) -> str:
    """Return the pinned URL of one problem file."""
    return (
        "https://raw.githubusercontent.com/qpsolvers/"
        f"maros_meszaros_qpbenchmark/{COMMIT}/data/{name}.mat"
    )


def download(url: str) -> bytes:
    """Read one URL. Retry once after a pause."""
    request = urllib.request.Request(url, headers={"User-Agent": "osqp-rs"})
    message = ""
    for attempt in (1, 2):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except urllib.error.URLError as error:
            message = str(error)
        except TimeoutError as error:
            message = str(error)
        if attempt == 1:
            time.sleep(5)
    print(message, file=sys.stderr)
    raise SystemExit("The download failed after one retry.")


def safe_name(name: str) -> str:
    """Reject a name that can leave the cache folder."""
    if name == "" or "/" in name or "\\" in name or ".." in name:
        raise SystemExit("A problem name is not safe.")
    return name


def read_json(path: Path) -> dict:
    """Read one JSON object."""
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise SystemExit("The JSON file is not an object.")
    return value


def write_json(path: Path, value: dict) -> None:
    """Write one JSON object."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def entries(manifest: dict) -> list[dict]:
    """Return included and skipped manifest rows."""
    return list(manifest["problems"]) + list(manifest["skipped"])


def fetch(manifest_path: Path) -> None:
    """Download each pinned file whose cache copy does not match."""
    cache = require_cache()
    manifest = read_json(manifest_path)
    folder = cache / "mats"
    folder.mkdir(parents=True, exist_ok=True)
    kept = 0
    downloaded = 0
    for item in entries(manifest):
        name = safe_name(str(item["name"]))
        pin = str(item["sha256"])
        dest = folder / f"{name}.mat"
        if dest.is_file() and file_sha256(dest) == pin:
            kept += 1
            continue
        place_pinned(dest, download(str(item["url"])), pin)
        downloaded += 1
    print(f"kept {kept}")
    print(f"downloaded {downloaded}")


def previous_pins(path: Path) -> dict[str, str]:
    """Return pins already written, if a manifest exists."""
    if not path.is_file():
        return {}
    pins = {}
    for item in entries(read_json(path)):
        name = item.get("name")
        digest = item.get("sha256")
        if isinstance(name, str) and isinstance(digest, str):
            pins[name] = digest
    return pins


def limit_of(data: mat_to_case.ProblemData) -> str | None:
    """Return the first size limit a problem fails, if any."""
    nnz = len(data.p) + len(data.a)
    if data.n + data.m > N_PLUS_M_LIMIT:
        return "n_plus_m"
    if nnz > NNZ_LIMIT:
        return "nnz"
    if data.n < 1 or data.n > READER_N:
        return "reader_n"
    if data.m > READER_M:
        return "reader_m"
    return None


def pin(manifest_path: Path) -> None:
    """Scan the cache and write the manifest."""
    cache = require_cache()
    folder = cache / "mats"
    if not folder.is_dir():
        raise SystemExit("The cache has no mats folder.")
    pins = previous_pins(manifest_path)
    problems = []
    skipped = []
    r_nonzero = 0
    lower_conflict = 0
    lower_copied = 0
    a_sentinel = 0
    paths = [path for path in folder.iterdir() if path.suffix == ".mat"]
    for path in sorted(paths, key=lambda item: item.name):
        name = safe_name(path.stem)
        digest = file_sha256(path)
        old = pins.get(name)
        if old is not None and old != digest:
            raise SystemExit("The pinned hash differs from the file.")
        url = file_url(name)
        try:
            scan = mat_to_case.scan_mat(path)
        except ValueError as error:
            skipped.append(
                {
                    "name": name,
                    "reason": f"{LIMIT_TEXT['data']} {error}",
                    "limit": "data",
                    "n": None,
                    "m": None,
                    "nnz_p": None,
                    "nnz_a": None,
                    "sha256": digest,
                    "url": url,
                }
            )
            continue
        data = scan.data
        if data.r != 0.0:
            r_nonzero += 1
        if scan.lower_conflict:
            lower_conflict += 1
        if scan.lower_copied:
            lower_copied += 1
        a_sentinel += scan.a_sentinel
        row = {
            "name": name,
            "url": url,
            "sha256": digest,
            "n": data.n,
            "m": data.m,
            "nnz_p": len(data.p),
            "nnz_a": len(data.a),
            "nnz": len(data.p) + len(data.a),
            "bytes": path.stat().st_size,
        }
        limit = limit_of(data)
        if limit is None:
            problems.append(row)
            continue
        row["reason"] = LIMIT_TEXT[limit]
        row["limit"] = limit
        skipped.append(row)
    problems.sort(key=lambda item: item["name"])
    skipped.sort(key=lambda item: item["name"])
    manifest = {
        "source": SOURCE,
        "commit": COMMIT,
        "origin": ORIGIN,
        "licence": (
            "The repository licence is Apache-2.0. The data README gives "
            "the file origin and states no separate data licence."
        ),
        "provenance": (
            "The files come from osqp_benchmarks commit "
            "5c79e870c4bd697383f66f5dff26aea29dc1ebfa. They were converted "
            "from Maros and Meszaros SIF files."
        ),
        "infinity": (
            "A source bound at or beyond 1e20 becomes +1e30 or -1e30 in the case."
        ),
        "objective": ("The solvers do not add r. The objective is 0.5 x'Px + q'x."),
        "rule": (
            "Include a problem when n + m is at most 20000 and "
            "nnz(P) + nnz(A) is at most 200000. nnz(P) counts the stored "
            "upper triangle. A lower entry fills a missing upper entry. "
            "When both exist, the upper value is kept. Skip a problem "
            "the case reader cannot load."
        ),
        "c_seconds_limit": 60,
        "variants": VARIANTS,
        "r_nonzero_count": r_nonzero,
        "p_lower_conflict_count": lower_conflict,
        "p_lower_copied_count": lower_copied,
        "a_sentinel_count": a_sentinel,
        "problems": problems,
        "skipped": skipped,
    }
    write_json(manifest_path, manifest)
    print(f"included {len(problems)}")
    print(f"skipped {len(skipped)}")
    for limit, count in skip_counts(skipped):
        print(f"skipped {limit} {count}")
    print(f"r_nonzero {r_nonzero}")
    print(f"p_lower_conflict {lower_conflict}")
    print(f"p_lower_copied {lower_copied}")
    print(f"a_sentinel {a_sentinel}")


def select(problems: list[dict], limit: int | None, names: list[str]) -> list[dict]:
    """Choose a subset by name, or the smallest problems."""
    if names:
        wanted = {safe_name(name) for name in names}
        chosen = [item for item in problems if item["name"] in wanted]
        found = {item["name"] for item in chosen}
        missing = wanted - found
        if missing:
            raise SystemExit("A requested problem is not in the manifest.")
        return chosen
    ordered = sorted(
        problems, key=lambda item: (item["n"] + item["m"], item["nnz"], item["name"])
    )
    if limit is None:
        return ordered
    return ordered[:limit]


def driver_path() -> Path:
    """Return the -O2 reference driver. Build nothing here."""
    root = os.environ.get("OSQP_REFERENCE_BUILD_ROOT")
    if root:
        base = Path(root)
    else:
        base = Path.home() / ".cache" / "osqp-rs" / "reference-builds"
    path = base / "O2" / "ref_driver"
    if not path.is_file():
        raise SystemExit("The -O2 driver is missing.")
    return path


def settings_of(variant: dict) -> list[tuple[str, float]]:
    """Return one variant as name and value pairs."""
    settings = []
    for name, value in variant["settings"]:
        settings.append((str(name), float(value)))
    return settings


def run_driver(driver: Path, case: Path, output: Path, limit: int) -> dict:
    """Run one C solve. A kill at the time limit is a timeout."""
    if output.exists():
        output.unlink()
    started = time.perf_counter()
    try:
        completed = subprocess.run(
            [str(driver), str(case), str(output)],
            check=False,
            capture_output=True,
            timeout=limit,
        )
    except subprocess.TimeoutExpired:
        if output.exists():
            output.unlink()
        write_json(output, {"timeout_c": True})
        return {"seconds": None, "timeout": True}
    seconds = round(time.perf_counter() - started, 6)
    if completed.returncode != 0:
        if output.exists():
            output.unlink()
        message = completed.stderr.decode("utf-8", errors="replace").strip()
        write_json(
            output,
            {"driver_error": message, "return_code": completed.returncode},
        )
        return {"seconds": seconds, "timeout": False}
    if not output.is_file():
        raise SystemExit("The driver wrote no output.")
    return {"seconds": seconds, "timeout": False}


def run(manifest_path: Path, limit: int | None, names: list[str]) -> None:
    """Convert the chosen problems and run the C driver on each variant."""
    cache = require_cache()
    manifest = read_json(manifest_path)
    chosen = select(manifest["problems"], limit, names)
    driver = driver_path()
    seconds_limit = int(manifest["c_seconds_limit"])
    cases = cache / "cases"
    outputs = cache / "c_output"
    cases.mkdir(parents=True, exist_ok=True)
    outputs.mkdir(parents=True, exist_ok=True)
    times = {}
    for item in chosen:
        name = safe_name(str(item["name"]))
        data = mat_to_case.load_mat(cache / "mats" / f"{name}.mat")
        for variant in manifest["variants"]:
            variant_name = safe_name(str(variant["name"]))
            stem = f"{name}__{variant_name}"
            case = cases / f"{stem}.txt"
            case.write_text(
                mat_to_case.render_case(
                    data.n,
                    data.m,
                    data.p,
                    data.q,
                    data.a,
                    data.l,
                    data.u,
                    settings_of(variant),
                ),
                encoding="utf-8",
            )
            timing = run_driver(driver, case, outputs / f"{stem}.json", seconds_limit)
            times[stem] = timing
            if timing["timeout"]:
                print(f"{stem} timeout_c")
            else:
                print(f"{stem} {timing['seconds']:.3f} s")
    write_json(cache / "c_times.json", times)
    subset = dict(manifest)
    subset["problems"] = chosen
    write_json(cache / "run_manifest.json", subset)
    print(f"pairs {len(chosen) * len(manifest['variants'])}")


def skip_counts(skipped: list[dict]) -> list[tuple[str, int]]:
    """Count skipped problems by limit, including a zero."""
    counts = {}
    for item in skipped:
        limit = str(item["limit"])
        counts[limit] = counts.get(limit, 0) + 1
    ordered = []
    for limit in ("n_plus_m", "nnz", "reader_n", "reader_m", "data"):
        ordered.append((limit, counts.pop(limit, 0)))
    for limit in sorted(counts):
        ordered.append((limit, counts[limit]))
    return ordered


def status_cell(pair: dict, side: str) -> str:
    """Format a status or a setup code for the parity section."""
    code = pair.get(f"{side}_setup_error")
    if code is not None:
        return f"setup {code}"
    status = pair.get(f"{side}_status")
    if status is None:
        return "none"
    return str(status)


def render_section(manifest: dict, result: dict) -> str:
    """Build the Real problems section from the manifest and the result."""
    included = len(manifest["problems"])
    pair_count = result["pair_count"]
    equal_count = result["equal_count"]
    differ = 0
    timeouts = 0
    for pair in result["pairs"]:
        if pair.get("skipped") == "timeout_c":
            timeouts += 1
        elif pair["equal"] is False:
            differ += 1
    full_pairs = included * len(manifest["variants"])
    lines = [
        "## Real problems",
        "",
        "Maros-Meszaros problems come from the qpbenchmark data folder.",
        f"Source: {manifest['source']}",
        manifest["licence"],
        f"The manifest lists {included} problems inside the size limits.",
        f"The result file lists {pair_count} pairs.",
        f"A full run of the manifest has {full_pairs} pairs.",
        f"{equal_count} pairs match.",
        f"{differ} pairs differ.",
        f"{timeouts} pairs reached the C time limit.",
        "",
        "A problem is included when n + m is at most 20000 and nnz(P) + nnz(A) is at most 200000.",
        "The case reader also skips n outside 1 to 10000 and m above 10000.",
        "The C time limit is 60 s. A solve past that limit is marked timeout_c.",
        "The manifest keeps that problem.",
        "",
        "Skipped problems:",
        "",
    ]
    for limit, count in skip_counts(manifest["skipped"]):
        lines.append(f"- {limit}: {count}")
    lines.extend(
        [
            "",
            "Each pair uses defaults, eps_abs and eps_rel of 1e-6, or polishing 1.",
            "The comparison is status, iteration count, x, y and the objective, at 0 ULP.",
            "Seconds in the result file are information only.",
            manifest["objective"],
            "",
            "The pairs are in `reference/parity/real_data.json`.",
            "",
            "| Problem | Variant | n | m | nnz | C status | C iter | Rust status | Rust iter | Equal | ULP |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for pair in result["pairs"]:
        equal = pair["skipped"] if pair.get("skipped") else str(pair["equal"]).lower()
        c_iter = "none" if pair["c_iter"] is None else str(pair["c_iter"])
        rust_iter = "none" if pair["rust_iter"] is None else str(pair["rust_iter"])
        lines.append(
            f"| {pair['problem']} | {pair['variant']} | {pair['n']} | {pair['m']} | "
            f"{pair['nnz']} | {status_cell(pair, 'c')} | {c_iter} | "
            f"{status_cell(pair, 'rust')} | {rust_iter} | {equal} | {pair['worst_ulp']} |"
        )
    diffs = [pair for pair in result["pairs"] if pair.get("first_field")]
    if diffs:
        lines.extend(["", "Differing pairs:", ""])
        for pair in diffs:
            cause = pair.get("cause") or "No cause is recorded."
            lines.append(
                f"- {pair['problem']} {pair['variant']}: "
                f"first field {pair['first_field']}. {cause}"
            )
    lines.append("")
    return "\n".join(lines)


def replace_section(text: str, section: str) -> str:
    """Replace the Real problems section, or append it."""
    heading = "## Real problems"
    start = text.find(heading)
    if start < 0:
        if not text.endswith("\n"):
            text += "\n"
        return text + "\n" + section
    rest = text[start + len(heading) :]
    next_heading = rest.find("\n## ")
    if next_heading < 0:
        return text[:start] + section
    return text[:start] + section + rest[next_heading + 1 :]


def assemble(
    manifest_path: Path,
    report_path: Path,
    times_path: Path,
    output_path: Path,
    parity_path: Path,
) -> None:
    """Merge the Rust report with sizes and C times."""
    require_cache()
    manifest = read_json(manifest_path)
    report = read_json(report_path)
    times = read_json(times_path)
    by_name = {item["name"]: item for item in manifest["problems"]}
    pairs = []
    for pair in report["pairs"]:
        name = pair["problem"]
        problem = by_name.get(name)
        if problem is None:
            raise SystemExit("A pair is not in the manifest.")
        timing = times.get(f"{name}__{pair['variant']}")
        if timing is None:
            raise SystemExit("A pair has no C time.")
        row = {
            "problem": name,
            "variant": pair["variant"],
            "n": problem["n"],
            "m": problem["m"],
            "nnz": problem["nnz"],
            "c_status": pair["c_status"],
            "c_iter": pair["c_iter"],
            "rust_status": pair["rust_status"],
            "rust_iter": pair["rust_iter"],
            "c_seconds": timing["seconds"],
            "rust_seconds": None
            if pair["rust_seconds"] is None
            else round(float(pair["rust_seconds"]), 6),
            "worst_ulp": pair["worst_ulp"],
            "equal": pair["equal"],
        }
        for key in (
            "skipped",
            "first_field",
            "cause",
            "c_setup_error",
            "rust_setup_error",
        ):
            if pair.get(key) is not None:
                row[key] = pair[key]
        pairs.append(row)
    result = {
        "pair_count": len(pairs),
        "equal_count": sum(1 for row in pairs if row["equal"] is True),
        "pairs": pairs,
    }
    rendered = json.dumps(result, indent=2) + "\n"
    section = replace_section(
        parity_path.read_text(encoding="utf-8"), render_section(manifest, result)
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(rendered, encoding="utf-8")
    parity_path.write_text(section, encoding="utf-8")
    print(f"equal {result['equal_count']} of {result['pair_count']}")


def parse_names(text: str | None) -> list[str]:
    """Split a comma-separated problem list."""
    if text is None or text == "":
        return []
    return [item for item in text.split(",") if item]


def main() -> None:
    """Run fetch, pin, run or assemble."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    fetch_parser = sub.add_parser("fetch")
    fetch_parser.add_argument("--manifest", type=Path, default=MANIFEST)
    pin_parser = sub.add_parser("pin")
    pin_parser.add_argument("--manifest", type=Path, default=MANIFEST)
    run_parser = sub.add_parser("run")
    run_parser.add_argument("--manifest", type=Path, default=MANIFEST)
    run_parser.add_argument("--limit", type=int)
    run_parser.add_argument("--problems")
    assemble_parser = sub.add_parser("assemble")
    assemble_parser.add_argument("--manifest", type=Path, default=MANIFEST)
    assemble_parser.add_argument("--report", type=Path)
    assemble_parser.add_argument("--times", type=Path)
    assemble_parser.add_argument("--output", type=Path, default=RESULT)
    assemble_parser.add_argument("--parity", type=Path, default=PARITY)
    args = parser.parse_args()
    if args.command == "fetch":
        fetch(args.manifest)
        return
    if args.command == "pin":
        pin(args.manifest)
        return
    if args.command == "run":
        run(args.manifest, args.limit, parse_names(args.problems))
        return
    cache = require_cache()
    report = args.report or cache / "rust_report.json"
    times = args.times or cache / "c_times.json"
    assemble(args.manifest, report, times, args.output, args.parity)


if __name__ == "__main__":
    main()
