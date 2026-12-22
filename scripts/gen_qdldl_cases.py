#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Generate fixed QDLDL matrices without changing existing cases."""

import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "reference/qdldl"


def write_case(name, n, entries, rng):
    entries.sort(key=lambda e: (e[1], e[0]))
    pointers = [0]
    for col in range(n):
        pointers.append(pointers[-1] + sum(c == col for _, c, _ in entries))
    rhs = [[rng.uniform(-2, 2) for _ in range(n)], [0.0] * n, [0.0] * n]
    if n:
        rhs[2][0] = 1.0
    lines = [f"{n} {len(entries)} {len(rhs)}"]
    lines.append(" ".join(map(str, pointers)))
    lines.append(" ".join(str(r) for r, _, _ in entries))
    lines.append(" ".join(float(v).hex() for _, _, v in entries))
    lines.extend(" ".join(v.hex() for v in row) for row in rhs)
    content = "\n".join(lines) + "\n"
    path = ROOT / "cases" / f"{name}.txt"
    if path.exists() and path.read_text() != content:
        raise ValueError(f"Existing case differs: {name}")
    path.write_text(content)


def main():
    rng = random.Random(0xC0FFEE + 3)
    (ROOT / "cases").mkdir(parents=True, exist_ok=True)
    for case in range(336):
        n = (0, 1, 2, 3, 5, 10, 50, 200)[case % 8]
        shape = (case // 8) % 7
        entries = []
        # Positive diagonal dominance keeps P positive definite. The lower
        # block is negative diagonal, as in the unpermuted OSQP KKT matrix.
        split = (n + 1) // 2
        rho = (1e-6, 0.1, 1.0, 1e6)[(case // 56) % 4]
        for col in range(n):
            for row in range(col):
                keep = (
                    shape == 1
                    and row == col - 1
                    or shape == 2
                    and row == 0
                    or shape == 3
                    or shape == 4
                    and row // 3 == col // 3
                    or shape == 5
                    and rng.random() < 0.08
                    or shape == 6
                    and (col < split or row < split)
                    and rng.random() < 0.12
                )
                if keep:
                    entries.append((row, col, rng.uniform(-0.25, 0.25)))
            diagonal = n + 1.0 + rng.random() + 1e-6
            if shape == 6 and col >= split:
                diagonal = -1.0 / rho
            entries.append((col, col, diagonal))
        write_case(f"generated_{case:03d}_shape{shape}_n{n}", n, entries, rng)
    special = {
        "analytic": (2, [(0, 0, 1.0), (0, 1, 1.0), (1, 1, -1.0)]),
        "zero_first_pivot": (1, [(0, 0, 0.0)]),
        "zero_later_pivot": (2, [(0, 0, 1.0), (0, 1, 1.0), (1, 1, 1.0)]),
        "negative_pivot": (1, [(0, 0, -1.0)]),
        "structural_zero_diagonal": (2, [(0, 0, 1.0), (0, 1, 1.0)]),
        "empty_column": (2, [(1, 1, 1.0)]),
        "duplicate_lower_error": (
            2,
            [(0, 0, 1.0), (1, 0, 1.0), (1, 0, 2.0), (1, 1, 1.0)],
        ),
        "duplicate_upper_accepted": (1, [(0, 0, 1.0), (0, 0, 2.0)]),
        "negative_zero": (1, [(0, 0, -0.0)]),
        "subnormal": (
            2,
            [
                (0, 0, float.fromhex("0x0.0000000000001p-1022")),
                (0, 1, 1.0),
                (1, 1, -1.0),
            ],
        ),
        "extreme": (2, [(0, 0, 1e308), (0, 1, 1e308), (1, 1, -1e308)]),
        "nan_intermediate": (
            3,
            [
                (0, 0, 5e-324),
                (0, 1, 1.0),
                (1, 1, -1.0),
                (0, 2, 0.0),
                (1, 2, 1.0),
                (2, 2, -1.0),
            ],
        ),
    }
    for name, (n, entries) in special.items():
        write_case(name, n, entries, rng)
    print(f"{336 + len(special)} QDLDL cases generated")


if __name__ == "__main__":
    main()
