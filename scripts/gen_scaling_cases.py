#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Write six random quadratic programs outside the repository."""

import argparse
import hashlib
import random
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
# The case reader rejects m above 10000.
READER_M = 10_000


def outside_repo(path: Path) -> Path:
    """Return an absolute folder that is not inside the repository."""
    resolved = path.resolve()
    if resolved == REPO or REPO in resolved.parents:
        raise SystemExit("The output folder is inside the repository.")
    return resolved


def random_qp(rng: random.Random, n: int, density: float, equality: bool):
    """Make P positive definite and choose bounds from a feasible point."""
    diagonal = [0.5 + rng.random() for _ in range(n)]
    p = []
    for col in range(n):
        for row in range(col):
            if rng.random() < density:
                value = rng.uniform(-0.3, 0.3)
                p.append((row, col, value))
                diagonal[row] += abs(value)
                diagonal[col] += abs(value)
    p += [(i, i, value_i) for i, value_i in enumerate(diagonal)]
    m = min(n + n // 2, READER_M)
    a = [(i, i, 1.0) for i in range(n)]
    for row in range(n, m):
        for col in range(n):
            if rng.random() < density:
                a.append((row, col, rng.uniform(-1.0, 1.0)))
    center = [rng.uniform(-1.0, 1.0) for _ in range(n)]
    ax = [0.0] * m
    for row, col, value in a:
        ax[row] += value * center[col]
    if equality:
        lower = ax[:]
        upper = ax[:]
    else:
        lower = [value - rng.uniform(0.1, 1.5) for value in ax]
        upper = [value + rng.uniform(0.1, 1.5) for value in ax]
    q = [rng.uniform(-2.0, 2.0) for _ in range(n)]
    return n, m, p, q, a, lower, upper


def case_text(problem) -> str:
    """Return one case file with default settings."""
    _n, _m, p, q, a, lower, upper = problem
    lines = ["OSQP_REFERENCE_V1", f"{_n} {_m}"]
    for label, entries, values in (("P", p, q), ("A", a, lower)):
        ordered = sorted(entries, key=lambda item: (item[1], item[0]))
        lines.append(f"{label} {len(ordered)}")
        lines.extend(f"{row} {col} {value:.17g}" for row, col, value in ordered)
        head = "q" if label == "P" else "l"
        lines.append(head + " " + " ".join(f"{value:.17g}" for value in values))
    lines.append("u " + " ".join(f"{value:.17g}" for value in upper))
    lines.append("settings 0")
    return "\n".join(lines) + "\n"


def main() -> None:
    """Write qp and equality cases at three sizes. Print each SHA-256."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    folder = outside_repo(args.out)
    folder.mkdir(parents=True, exist_ok=True)
    rng = random.Random(0xC0FFEE + 7)
    specs = (
        ("qp_n1000", 1000, False),
        ("qp_n3000", 3000, False),
        ("qp_n10000", 10000, False),
        ("equality_n1000", 1000, True),
        ("equality_n3000", 3000, True),
        ("equality_n10000", 10000, True),
    )
    for name, n, equality in specs:
        text = case_text(random_qp(rng, n, 0.01, equality))
        path = folder / f"{name}.txt"
        path.write_text(text, encoding="utf-8")
        digest = hashlib.sha256(text.encode()).hexdigest()
        print(f"{digest}  {name}")


if __name__ == "__main__":
    main()
