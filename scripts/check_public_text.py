#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check the tracked text of this repo before it is read by the public.

Run from any folder:

    python3 -I scripts/check_public_text.py
    python3 -I scripts/check_public_text.py --self-test

The check reads every tracked or new text file, except `vendor/` and the machine
data folders (corpus, golden, cases, sides, trace). It reports internal process
words, agent folders, absolute home paths, email addresses and AI tool names.
It also checks the first line of README.md and its headings. Two pinned files
may keep their hits; each is printed with its reason.

Each deny pattern holds one character in a class, so this file does not match
itself. The check ends with `N findings` and exits 1 when N is above zero.
The self-test copies the scanned files, checks that the copy gives the same
result as the tree, then plants three hits one at a time and requires that
the check finds each of them.
"""

import argparse
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent

# Folders of machine data and the vendored upstream source are not scanned.
SKIPPED_FOLDERS = {"corpus", "golden", "cases", "sides", "trace"}
VENDOR = "vendor"

RULES = (
    ("task-word", re.compile(r"\bcar[d]s?\b", re.IGNORECASE)),
    ("agent-folder", re.compile(r"\.ja[c]\b")),
    ("tool-folder", re.compile(r"\.m[m]/")),
    ("home-path", re.compile(r"/hom[e]/")),
    (
        "email",
        re.compile(
            r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(?:\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}"
        ),
    ),
    (
        "ai-name",
        re.compile(
            r"\b(?:clau[d]e|anthropi[c]|code[x]|openA[I]|chatgp[t]|gemin[i]|gro[k]"
            r"|copilo[t]|antigravit[y]|openroute[r]|oh my p[i]|pi-goa[l]|ag[y]|om[p])\b",
            re.IGNORECASE,
        ),
    ),
    ("process-name", re.compile(r"night[- ]shif[t]|punch-?car[d]", re.IGNORECASE)),
)

# Whole lines that a file may keep. The two ignore rules link a private folder.
ALLOWED_LINES = {".gitignore": {".ja" + "c", "/AGENTS.md"}}

PINNED = {
    "reference/tolerances.json": (
        "its policy sentence is bound by check_qdldl.py and check_kkt.py "
        "through FROZEN_TOLERANCE_SECTIONS"
    ),
    "reference/kkt/ROUTINES.json": "it is hashed in reference/kkt/MANIFEST.sha256",
    "scripts/gen_kkt_cases.py": "its sha256 is pinned in reference/kkt/BUILD.json",
    "scripts/check_qdldl.py": "its sha256 is pinned in reference/amd/BUILD.json",
}

BADGE_LINE = re.compile(r"^\[!\[")
BANNER_LINE = re.compile(r"^!\[[^\]]* banner\]\(")


def listed_files(root):
    """Return the relative paths to scan: tracked, new and not ignored."""
    if shutil.which("git") and (root / ".git").exists():
        out = subprocess.run(
            [
                "git",
                "-C",
                str(root),
                "ls-files",
                "-z",
                "--cached",
                "--others",
                "--exclude-standard",
            ],
            capture_output=True,
            check=True,
        ).stdout
        names = sorted({n for n in out.decode().split("\0") if n})
    else:
        names = sorted(
            p.relative_to(root).as_posix()
            for p in root.rglob("*")
            if ".git" not in p.parts
        )
    return [n for n in names if scanned(root, n)]


def scanned(root, name):
    parts = Path(name).parts
    if parts[0] == VENDOR or SKIPPED_FOLDERS.intersection(parts[:-1]):
        return False
    path = root / name
    return path.is_file() and not path.is_symlink()


def read_text(path):
    data = path.read_bytes()
    if b"\0" in data:
        return None
    return data.decode("utf-8", errors="replace")


def scan_lines(name, text):
    hits = []
    allowed = ALLOWED_LINES.get(name, set())
    for number, line in enumerate(text.splitlines(), start=1):
        if line.strip() in allowed:
            continue
        for rule, pattern in RULES:
            for match in pattern.finditer(line):
                hits.append((number, rule, match.group(0)))
    return hits


def scan_readme(text):
    hits = []
    lines = text.splitlines()
    if not lines or not (BADGE_LINE.match(lines[0]) or BANNER_LINE.match(lines[0])):
        hits.append((1, "readme-line-1", "line 1 is not a badge line or a banner line"))
    in_fence = False
    for number, line in enumerate(lines, start=1):
        if line.lstrip().startswith(("```", "~~~")):
            in_fence = not in_fence
        elif not in_fence and line.startswith("# "):
            hits.append((number, "readme-title", line[:60]))
    return hits


def check(root):
    findings = []
    pinned_hits = {name: 0 for name in PINNED}
    for name in listed_files(root):
        text = read_text(root / name)
        if text is None:
            continue
        hits = scan_lines(name, text)
        if name == "README.md":
            hits += scan_readme(text)
        if name in PINNED:
            pinned_hits[name] = len(hits)
            continue
        findings += [(name, *hit) for hit in hits]
    return findings, pinned_hits


def report(root):
    findings, pinned_hits = check(root)
    for name, number, rule, found in findings:
        print(f"{name}:{number}: {rule}: {found}")
    for name, reason in PINNED.items():
        print(f"pinned {name}: {pinned_hits[name]} hits not counted; {reason}")
    print(f"{len(findings)} findings")
    return len(findings)


def run_child(root):
    result = subprocess.run(
        [sys.executable, "-I", str(Path(__file__).resolve()), "--root", str(root)],
        capture_output=True,
        text=True,
        check=False,
    )
    last = result.stdout.strip().splitlines()[-1:] or ["no output"]
    return result.returncode, last[0]


def plants():
    """Return (label, file, function that plants a hit in the text of that file)."""
    home = "/ho" + "me/someone/notes"
    return (
        ("home path in a source file", "src/lib.rs", lambda t: t + f"// see {home}\n"),
        (
            "heading in README.md",
            "README.md",
            lambda t: t + "\n# A title outside a code fence\n",
        ),
        (
            "README.md line 1 without badge or banner",
            "README.md",
            lambda t: "Plain first line.\n" + t,
        ),
    )


def self_test():
    expected = len(check(REPO)[0])
    with tempfile.TemporaryDirectory(prefix="public-text-") as temp:
        copy = Path(temp) / "tree"
        for name in listed_files(REPO):
            target = copy / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(REPO / name, target)
        code, last = run_child(copy)
        print(f"self-test clean copy: exit {code} ({last})")
        failed = code != (1 if expected else 0) or last != f"{expected} findings"
        for label, name, plant in plants():
            path = copy / name
            original = path.read_text()
            path.write_text(plant(original))
            code, last = run_child(copy)
            path.write_text(original)
            print(f"self-test {label}: exit {code} ({last})")
            failed = failed or code != 1 or last != f"{expected + 1} findings"
    if failed:
        print("self-test FAILED")
        return 1
    print(f"self-test passed: {len(plants())} planted hits detected")
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--root", type=Path, default=REPO)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        return self_test()
    return 1 if report(args.root.resolve()) else 0


if __name__ == "__main__":
    sys.exit(main())
