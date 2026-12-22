#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Compare Rust and C setup time, solve time and peak memory."""

import argparse
import hashlib
import json
import math
import os
import statistics
import subprocess
from pathlib import Path

RUNS = 10
SOLVE_FLOOR_S = 0.001
RERUN_SHORT_S = 0.002
SELF_LOW = 0.97
SELF_HIGH = 1.03
PROGRAMS = ("rust", "c_o2", "c_o3")
RATIO_FIELDS = ("setup", "solve", "memory")


def log(message: str) -> None:
    """Print one progress line and flush it."""
    print(message, flush=True)


def script_dir() -> Path:
    """Return the folder that holds this script."""
    return Path(__file__).resolve().parent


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


def public_text(text: str) -> str:
    """Drop path lines from a driver error."""
    marker = "/hom" + "e/"
    kept = [
        line.strip()
        for line in text.splitlines()
        if marker not in line and line.strip()
    ]
    cleaned = " ".join(kept)
    if len(cleaned) > 240:
        cleaned = cleaned[:240]
    return cleaned if cleaned else "driver failed"


def rotate(names: list[str], index: int) -> list[str]:
    """Rotate the program order for one round."""
    start = index % len(names)
    return names[start:] + names[:start]


def parse_report(text: str) -> dict | None:
    """Read the five driver fields. Return None when a field is missing."""
    fields = {}
    for line in text.splitlines():
        key, sep, value = line.partition(" ")
        if sep != " ":
            return None
        fields[key] = value
    required = ("setup_s", "solve_s", "iter", "status", "x_fnv")
    if any(key not in fields for key in required):
        return None
    if len(fields["x_fnv"]) != 16 or any(
        ch not in "0123456789abcdef" for ch in fields["x_fnv"]
    ):
        return None
    try:
        setup_s = float(fields["setup_s"])
        solve_s = float(fields["solve_s"])
        iteration = int(fields["iter"])
    except ValueError:
        return None
    if (
        not math.isfinite(setup_s)
        or not math.isfinite(solve_s)
        or setup_s < 0
        or solve_s < 0
    ):
        return None
    return {
        "setup_s": setup_s,
        "solve_s": solve_s,
        "iter": iteration,
        "status": fields["status"],
        "x_fnv": fields["x_fnv"],
    }


def memory_kib(stderr: str) -> int | None:
    """Return the last integer line from GNU time."""
    for line in reversed(stderr.splitlines()):
        text = line.strip()
        if text.isdigit():
            return int(text)
    return None


def run_driver(binary: Path, case: Path) -> tuple[dict | None, str]:
    """Run one driver once. Return the sample or an error string."""
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["RAYON_NUM_THREADS"] = "1"
    command = ["nice", "-n", "19", "/usr/bin/time", "-f", "%M", str(binary), str(case)]
    proc = subprocess.run(command, capture_output=True, text=True, env=env, check=False)
    if proc.returncode != 0:
        return None, public_text(proc.stderr or proc.stdout)
    sample = parse_report(proc.stdout)
    if sample is None:
        return None, "The driver report is incomplete."
    memory = memory_kib(proc.stderr)
    if memory is None:
        return None, "The memory report is missing."
    sample["memory_kib"] = memory
    return sample, ""


def stats(values: list[float]) -> dict:
    """Return the median, the minimum and the maximum."""
    ordered = sorted(values)
    return {
        "median": statistics.median(ordered),
        "min": ordered[0],
        "max": ordered[-1],
    }


def measure(programs: list[tuple[str, Path]], case: Path) -> dict:
    """Probe three programs, then take one warm-up and ten timed runs."""
    names = [name for name, _binary in programs]
    binary = dict(programs)
    label = case.stem
    probe = {}
    for name in names:
        log(f"probe {label} {name}")
        sample, error = run_driver(binary[name], case)
        if sample is None:
            return {"failure": {"program": name, "error": error}}
        probe[name] = sample
    iters = {item["iter"] for item in probe.values()}
    hashes = {item["x_fnv"] for item in probe.values()}
    if len(iters) != 1 or len(hashes) != 1:
        return {"parity": probe}
    for name in names:
        log(f"warmup {label} {name}")
        sample, error = run_driver(binary[name], case)
        if sample is None:
            return {"failure": {"program": name, "error": error, "stage": "warmup"}}
    samples = {name: [] for name in names}
    for round_index in range(RUNS):
        log(f"round {label} {round_index + 1}")
        for name in rotate(names, round_index):
            sample, error = run_driver(binary[name], case)
            if sample is None:
                return {"failure": {"program": name, "error": error, "stage": "timed"}}
            if (
                sample["iter"] != probe[name]["iter"]
                or sample["x_fnv"] != probe[name]["x_fnv"]
            ):
                return {
                    "drift": {
                        "program": name,
                        "probe": brief(probe[name]),
                        "got": brief(sample),
                    }
                }
            samples[name].append(sample)
    return {"probe": probe, "samples": samples}


def brief(sample: dict) -> dict:
    """Keep the fields that a parity line needs."""
    return {
        "iter": sample["iter"],
        "status": sample["status"],
        "x_fnv": sample["x_fnv"],
        "solve_s": sample["solve_s"],
    }


def summarize(samples: dict) -> dict:
    """Reduce ten runs to median, minimum and maximum."""
    out = {}
    for name, runs in samples.items():
        out[name] = {
            "setup_s": stats([run["setup_s"] for run in runs]),
            "solve_s": stats([run["solve_s"] for run in runs]),
            "memory_kib": stats([float(run["memory_kib"]) for run in runs]),
            "iter": runs[0]["iter"],
            "status": runs[0]["status"],
            "x_fnv": runs[0]["x_fnv"],
        }
    return out


def ratios_of(summary: dict) -> dict:
    """Return Rust over C for setup, solve and memory."""
    out = {}
    for level in ("c_o2", "c_o3"):
        block = {}
        for field, rust_key, c_key in (
            ("setup", "setup_s", "setup_s"),
            ("solve", "solve_s", "solve_s"),
            ("memory", "memory_kib", "memory_kib"),
        ):
            rust_value = summary["rust"][rust_key]["median"]
            c_value = summary[level][c_key]["median"]
            block[field] = None if c_value == 0 else rust_value / c_value
        out[f"rust_over_{level}"] = block
    return out


def follow_ups(name: str, ratios: dict) -> list[dict]:
    """List a pair that is slower than 2.0 or larger than 1.5."""
    found = []
    solve = ratios["rust_over_c_o2"]["solve"]
    if solve is not None and solve > 2.0:
        found.append(
            {"name": name, "item": "solve", "baseline": "c_o2", "ratio": solve}
        )
    for level in ("c_o2", "c_o3"):
        memory = ratios[f"rust_over_{level}"]["memory"]
        if memory is not None and memory > 1.5:
            found.append(
                {"name": name, "item": "memory", "baseline": level, "ratio": memory}
            )
    return found


def range_of(values: list[float]) -> dict:
    """Return the minimum, the median and the maximum of one ratio."""
    return stats(values)


def ranges_of(pairs: list[dict]) -> dict:
    """Range of each ratio over the timed pairs."""
    out = {}
    for level in ("c_o2", "c_o3"):
        key = f"rust_over_{level}"
        block = {}
        for field in RATIO_FIELDS:
            values = [
                pair["ratios"][key][field]
                for pair in pairs
                if pair["ratios"][key][field] is not None
            ]
            block[field] = range_of(values) if values else None
        out[key] = block
    return out


def pair_record(name: str, kind: str, samples: dict) -> dict:
    """Build one timed pair record."""
    summary = summarize(samples)
    ratios = ratios_of(summary)
    return {
        "name": name,
        "kind": kind,
        "iter": summary["rust"]["iter"],
        "status": summary["rust"]["status"],
        "x_fnv": summary["rust"]["x_fnv"],
        "programs": summary,
        "ratios": ratios,
        "follow_up": follow_ups(name, ratios),
    }


def generated_hashes(folder: Path) -> dict:
    """Hash each generated case file."""
    found = {}
    if not folder.is_dir():
        return found
    for path in sorted(folder.glob("*.txt")):
        found[path.stem] = hashlib.sha256(path.read_bytes()).hexdigest()
    return found


def load_work(args) -> tuple[list[dict], list[dict], dict]:
    """Load the candidate list and the generated case names."""
    candidates = read_json(args.candidates)
    pairs = []
    for item in candidates["pairs"]:
        pairs.append(
            {
                "name": item["name"],
                "kind": item.get("kind", "real"),
                "filter_seconds": float(item.get("filter_seconds", 0.0)),
                "case": args.cases / f"{item['name']}.txt",
            }
        )
    for path in sorted(args.generated.glob("*.txt")):
        pairs.append(
            {
                "name": path.stem,
                "kind": "generated",
                "filter_seconds": None,
                "case": path,
            }
        )
    return pairs, candidates.get("recorded_short", []), generated_hashes(args.generated)


def run_measurement(args) -> dict:
    """Time every selected pair and write one JSON file."""
    programs = [
        ("rust", args.rust),
        ("c_o2", args.c_o2),
        ("c_o3", args.c_o3),
    ]
    for _name, binary in programs:
        if not binary.is_file():
            raise SystemExit(f"Missing binary: {binary.name}")
    pairs, recorded_short, hashes = load_work(args)
    load = os.getloadavg()
    uname = os.uname()
    log(f"machine {uname.nodename}")
    log(f"uname {uname.release}")
    log(f"load {load[0]:.2f} {load[1]:.2f} {load[2]:.2f}")
    short = []
    parity = []
    failures = []
    timed = []
    for index, item in enumerate(pairs, start=1):
        if not item["case"].is_file():
            failures.append(
                {"name": item["name"], "program": "case", "error": "case file missing"}
            )
            log(f"fail {item['name']} missing case")
            continue
        log(f"start {index}/{len(pairs)} {item['name']}")
        result = measure(programs, item["case"])
        if "failure" in result:
            failure = {"name": item["name"], **result["failure"]}
            failures.append(failure)
            log(f"fail {item['name']} {failure['program']}")
            continue
        if "parity" in result:
            parity.append(
                {
                    "name": item["name"],
                    "programs": {
                        key: brief(value) for key, value in result["parity"].items()
                    },
                }
            )
            log(f"parity {item['name']}")
            continue
        if "drift" in result:
            parity.append({"name": item["name"], "drift": result["drift"]})
            log(f"parity {item['name']} drift")
            continue
        probe_solve = result["probe"]["c_o2"]["solve_s"]
        if item["kind"] == "real" and probe_solve < SOLVE_FLOOR_S:
            short.append({"name": item["name"], "solve_s": probe_solve})
            log(f"short {item['name']} {probe_solve:.6f}")
            continue
        record = pair_record(item["name"], item["kind"], result["samples"])
        if (
            item["kind"] == "real"
            and record["programs"]["c_o2"]["solve_s"]["median"] < SOLVE_FLOOR_S
        ):
            short.append(
                {
                    "name": item["name"],
                    "solve_s": record["programs"]["c_o2"]["solve_s"]["median"],
                    "median": True,
                }
            )
            log(f"short {item['name']} median")
            continue
        timed.append(record)
        log(
            f"timed {item['name']} {record['programs']['c_o2']['solve_s']['median']:.6f}"
        )
    document = {
        "machine": uname.nodename,
        "uname": uname.release,
        "load_average": [load[0], load[1], load[2]],
        "rustc": args.rustc_version,
        "gcc": args.gcc_version,
        "commit": args.commit,
        "recorded_short_count": len(recorded_short),
        "recorded_short": recorded_short,
        "short": short,
        "parity": parity,
        "failures": failures,
        "pairs": timed,
        "generated_sha256": hashes,
    }
    write_json(args.out, document)
    log(
        f"wrote {args.out.name} pairs {len(timed)} short {len(short)} parity {len(parity)} fail {len(failures)}"
    )
    log("DONE")
    return document


def self_test_cases(args) -> list[Path]:
    """Pick three real cases whose recorded time is near 0.3 s."""
    candidates = read_json(args.candidates)
    pool = []
    for item in candidates["pairs"]:
        seconds = float(item.get("filter_seconds", 0.0))
        if 0.1 <= seconds <= 1.0:
            pool.append((abs(seconds - 0.3), item["name"]))
    pool.sort()
    if len(pool) < 3:
        raise SystemExit("Self-test needs three cases.")
    return [args.cases / f"{name}.txt" for _gap, name in pool[:3]]


def run_self_test(args) -> None:
    """Time one binary on both sides. The ratio must stay near 1."""
    binary = args.rust
    if not binary.is_file():
        raise SystemExit(f"Missing binary: {binary.name}")
    programs = [("side_a", binary), ("side_b", binary)]
    ratios = []
    for case in self_test_cases(args):
        if not case.is_file():
            raise SystemExit(f"Missing case: {case.name}")
        result = measure(programs, case)
        if "samples" not in result:
            log(f"self_test_fail {case.stem}")
            raise SystemExit("Self-test run failed.")
        summary = summarize(result["samples"])
        left = summary["side_a"]["solve_s"]["median"]
        right = summary["side_b"]["solve_s"]["median"]
        if right == 0:
            raise SystemExit("Self-test solve time is zero.")
        ratio = left / right
        ratios.append(ratio)
        log(
            f"self_test_case {case.stem} side_a {left:.9f} side_b {right:.9f} ratio {ratio:.6f}"
        )
    overall = statistics.median(ratios)
    log(f"self_test_ratio {overall:.6f}")
    if overall < SELF_LOW or overall > SELF_HIGH:
        raise SystemExit("Self-test ratio is outside 0.97 to 1.03.")


def relative(first: float, second: float) -> float:
    """Return the relative gap from the first value to the second."""
    if first == 0:
        return 0.0 if second == 0 else math.inf
    return abs(second - first) / abs(first)


def publish(args) -> None:
    """Write the public JSON and the page from two runs."""
    first = read_json(args.first)
    second = read_json(args.second)
    second_by_name = {pair["name"]: pair for pair in second["pairs"]}
    kept = []
    moved = []
    outside = []
    for pair in first["pairs"]:
        other = second_by_name.get(pair["name"])
        if other is None:
            outside.append({"name": pair["name"], "missing": True})
            kept.append(pair)
            continue
        gaps = []
        for level in ("c_o2", "c_o3"):
            key = f"rust_over_{level}"
            for field in RATIO_FIELDS:
                before = pair["ratios"][key][field]
                after = other["ratios"][key][field]
                if before is None or after is None:
                    gaps.append(
                        {
                            "field": f"{key}.{field}",
                            "first": before,
                            "second": after,
                            "relative": None,
                        }
                    )
                    continue
                gap = relative(before, after)
                if gap > 0.10:
                    gaps.append(
                        {
                            "field": f"{key}.{field}",
                            "first": before,
                            "second": after,
                            "relative": gap,
                        }
                    )
        solve_median = pair["programs"]["c_o2"]["solve_s"]["median"]
        if gaps and solve_median < RERUN_SHORT_S:
            moved.append({"name": pair["name"], "solve_s": solve_median, "gaps": gaps})
            continue
        if gaps:
            outside.append(
                {"name": pair["name"], "solve_s": solve_median, "gaps": gaps}
            )
        kept.append(pair)
    follow = [item for pair in kept for item in pair["follow_up"]]
    document = {
        "machine": first["machine"],
        "uname": first["uname"],
        "load_average": first["load_average"],
        "rustc": first["rustc"],
        "gcc": first["gcc"],
        "commit": first["commit"],
        "recorded_short_count": first["recorded_short_count"],
        "short": first["short"]
        + [
            {"name": item["name"], "solve_s": item["solve_s"], "rerun": True}
            for item in moved
        ],
        "parity": first["parity"],
        "failures": first["failures"],
        "pairs": kept,
        "ranges": ranges_of(kept),
        "follow_up": follow,
        "rerun_outside": outside,
        "rerun_moved_under_2ms": moved,
        "generated_sha256": first.get("generated_sha256", {}),
        "second_machine": second.get("machine"),
        "second_load_average": second.get("load_average"),
    }
    write_json(args.out, document)
    if args.markdown:
        args.markdown.parent.mkdir(parents=True, exist_ok=True)
        args.markdown.write_text(render_markdown(document), encoding="utf-8")
    log(f"kept {len(kept)} moved {len(moved)} outside {len(outside)}")
    for item in outside:
        log(f"outside {item['name']}")


def fmt_ratio(value) -> str:
    """Format one ratio for the table."""
    if value is None:
        return ""
    return f"{value:.3f}"


def fmt_range(block: dict | None) -> str:
    """Format minimum, median and maximum."""
    if not block:
        return ""
    return f"{block['min']:.3f}, {block['median']:.3f}, {block['max']:.3f}"


def render_markdown(document: dict) -> str:
    """Build the speed page from one published document."""
    lines = [
        "# Speed and memory",
        "",
        "The Rust release build is compared with OSQP 1.0.0 on one machine.",
        "The C library uses the builtin algebra, double precision and 64-bit indices.",
        "One C build uses `-O2 -ffp-contract=off`. The other uses `-O3 -ffp-contract=off`.",
        "",
        "## Method",
        "",
        "Each program reads one case, then a monotonic clock covers setup and another covers solve.",
        "Rust, C at -O2 and C at -O3 run in a rotating order, with one warm-up and ten timed runs, one thread and nice 19.",
        "Peak resident memory is the median of the ten readings of `/usr/bin/time -f %M`, in KiB.",
        "A real pair is timed when the C solve at -O2 takes at least 1 ms and the three programs agree on the iteration count and on a hash of the bits of x.",
        "The table gives Rust divided by C. Minimum and maximum times are in `reference/perf/speed_vs_c.json`.",
        "",
        "## Machine",
        "",
        f"Machine {document['machine']}, kernel {document['uname']}.",
        f"rustc: {document['rustc']}",
        f"gcc: {document['gcc']}",
        f"Commit {document['commit']}.",
        "Load average before the first run: "
        + ", ".join(f"{value:.2f}" for value in document["load_average"])
        + ".",
        "",
        "## Ranges",
        "",
        "Each cell is the minimum, the median and the maximum of that ratio over the timed pairs.",
        "",
        "| Ratio | Setup | Solve | Memory |",
        "| --- | --- | --- | --- |",
    ]
    for level, label in (("c_o2", "Rust / C -O2"), ("c_o3", "Rust / C -O3")):
        block = document["ranges"][f"rust_over_{level}"]
        lines.append(
            f"| {label} | {fmt_range(block['setup'])} | {fmt_range(block['solve'])} | {fmt_range(block['memory'])} |"
        )
    lines.extend(
        [
            "",
            "## Pairs",
            "",
            "| Pair | Setup /O2 | Solve /O2 | Memory /O2 | Setup /O3 | Solve /O3 | Memory /O3 |",
            "| --- | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for pair in document["pairs"]:
        o2 = pair["ratios"]["rust_over_c_o2"]
        o3 = pair["ratios"]["rust_over_c_o3"]
        lines.append(
            "| {name} | {a} | {b} | {c} | {d} | {e} | {f} |".format(
                name=pair["name"],
                a=fmt_ratio(o2["setup"]),
                b=fmt_ratio(o2["solve"]),
                c=fmt_ratio(o2["memory"]),
                d=fmt_ratio(o3["setup"]),
                e=fmt_ratio(o3["solve"]),
                f=fmt_ratio(o3["memory"]),
            )
        )
    lines.extend(["", "## Follow-up", ""])
    if document["follow_up"]:
        lines.append(
            "These pairs are above the solve limit of 2.0 or the memory limit of 1.5."
        )
        lines.append("")
        for item in document["follow_up"]:
            lines.append(
                f"- {item['name']}: {item['item']} over {item['baseline']} is {item['ratio']:.3f}."
            )
    else:
        lines.append("No timed pair has a Rust solve time over 2.0 times C at -O2.")
        lines.append("No timed pair has Rust peak memory over 1.5 times C.")
    short_count = document["recorded_short_count"] + len(document["short"])
    lines.extend(
        [
            "",
            "## Too short to time",
            "",
            f"{short_count} pairs are too short to time.",
            f"{document['recorded_short_count']} of them have a recorded whole-driver time under 1 ms and were not run again.",
            f"{len(document['short'])} of them are under the solve floor on this driver, or the first median solve was under 2 ms and the second run moved by more than 10 percent.",
            "",
            "## Parity",
            "",
        ]
    )
    if document["parity"]:
        lines.append(
            "These pairs differ in iteration count or in the hash of x, so they are not timed."
        )
        lines.append("")
        for item in document["parity"]:
            lines.append(f"- {item['name']}")
    else:
        lines.append(
            "No timed candidate disagreed on the iteration count or on the hash of x."
        )
    if document["failures"]:
        lines.extend(["", "These pairs stopped before a complete sample.", ""])
        for item in document["failures"]:
            lines.append(
                f"- {item['name']}: {item.get('program', '')} {item.get('error', '')}"
            )
    lines.extend(["", "## Second run", ""])
    if document["rerun_outside"]:
        lines.append(
            "These pairs moved by more than 10 percent. Both values are the ratio from that run."
        )
        lines.append("")
        for item in document["rerun_outside"]:
            if item.get("missing"):
                lines.append(f"- {item['name']}: absent from the second run.")
                continue
            for gap in item["gaps"]:
                lines.append(
                    f"- {item['name']} {gap['field']}: {fmt_ratio(gap['first'])} then {fmt_ratio(gap['second'])}."
                )
    else:
        lines.append(
            "Every ratio in the second run is within 10 percent of the first run."
        )
    if document["rerun_moved_under_2ms"]:
        lines.append("")
        lines.append(
            "These pairs left the table. The first C -O2 median solve is under 2 ms, and a ratio moved by more than 10 percent."
        )
        for item in document["rerun_moved_under_2ms"]:
            lines.append(
                f"- {item['name']}: first median solve {item['solve_s']:.6f} s."
            )
    hashes = document.get("generated_sha256") or {}
    if hashes:
        lines.extend(["", "## Generated problems", ""])
        lines.append(
            "Six random problems use the same construction as the saved cases, at 1 percent sampling."
        )
        lines.append(
            "The case reader accepts at most 10000 constraints, so the constraint count is `min(n + n // 2, 10000)`."
        )
        lines.append("")
        for name, digest in hashes.items():
            lines.append(f"- {name}: `{digest}`")
    lines.extend(
        [
            "",
            "## What the numbers do not show",
            "",
            "- Other machines.",
            "- Other compiler settings, other linear solvers, or a different tolerance.",
            "- A run with more than one thread.",
            "- Solver memory alone. The Rust peak includes the case reader.",
            "",
        ]
    )
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    """Return the command line parser."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--cases", type=Path)
    parser.add_argument("--generated", type=Path)
    parser.add_argument("--rust", type=Path)
    parser.add_argument("--c-o2", type=Path, dest="c_o2")
    parser.add_argument("--c-o3", type=Path, dest="c_o3")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--rustc-version", default="")
    parser.add_argument("--gcc-version", default="")
    parser.add_argument("--commit", default="")
    parser.add_argument("--first", type=Path)
    parser.add_argument("--second", type=Path)
    parser.add_argument("--markdown", type=Path)
    return parser


def apply_defaults(args) -> None:
    """Fill paths from the script folder."""
    root = script_dir()
    if args.candidates is None:
        args.candidates = root / "candidates.json"
    if args.cases is None:
        args.cases = root / "cases"
    if args.generated is None:
        args.generated = root / "generated"
    if args.rust is None:
        args.rust = root / "speed_vs_c"
    if args.c_o2 is None:
        args.c_o2 = root / "speed_driver_o2"
    if args.c_o3 is None:
        args.c_o3 = root / "speed_driver_o3"


def main() -> None:
    """Run a measurement, a self-test, or the page writer."""
    args = build_parser().parse_args()
    apply_defaults(args)
    if args.first and args.second:
        if args.out is None:
            raise SystemExit("Use --out for the published file.")
        publish(args)
        return
    if args.self_test:
        run_self_test(args)
        return
    if args.out is None:
        raise SystemExit("Use --out for the measurement file.")
    run_measurement(args)


if __name__ == "__main__":
    main()
