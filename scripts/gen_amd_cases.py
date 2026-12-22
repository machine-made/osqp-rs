#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Generate AMD patterns and assembly forests with fixed input bytes."""

import json
import random
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "reference/amd"
SOURCE = "vendor/osqp/algebra/_common/lin_sys/qdldl/amd/src/"
SEED = 0xC0FFEE + 5
ROUTINES = {
    "amd_l_order": ("order", "order"),
    "amd_l1": ("1", "one"),
    "amd_l2": ("2", "two"),
    "amd_l_aat": ("aat", "aat"),
    "amd_l_postorder": ("postorder", "postorder"),
    "amd_l_post_tree": ("post_tree", "post_tree"),
    "amd_l_valid": ("valid", "valid"),
    "amd_l_preprocess": ("preprocess", "preprocess"),
    "amd_l_defaults": ("defaults", "defaults"),
}


def write_once(path, text):
    if path.exists() and path.read_text() != text:
        raise ValueError(f"Existing reference differs: {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_text(text)


def case(name, n, columns, rng, control=None, pointers=None):
    indices, ptr = [], [0]
    for rows in columns:
        indices.extend(rows)
        ptr.append(len(indices))
    if pointers is not None:
        ptr = pointers
    nn = max(n, 0)
    parent = [
        rng.randrange(i + 1, nn) if i + 1 < nn and rng.random() < 0.8 else -1
        for i in range(nn)
    ]
    lines = [
        f"{n} {len(indices)} {int(control is not None)} "
        + " ".join(map(str, control or [10, 1]))
    ]
    lines += [
        " ".join(map(str, v))
        for v in (
            ptr,
            indices,
            parent,
            [1] * nn,
            [rng.randrange(1, nn + 2) for _ in range(nn)],
        )
    ]
    write_once(ROOT / "cases" / f"{name}.txt", "\n".join(lines) + "\n")


def main():
    rng = random.Random(SEED)
    coverage = json.loads((REPO / "reference/coverage_gcov.json").read_text())
    routines, excluded = [], []
    for name, (stem, rust) in ROUTINES.items():
        source = SOURCE + f"amd_{stem}.c"
        routines.append(
            {
                "c_function": name,
                "rust_name": rust,
                "c_file": source,
                "rust_file": f"src/amd/{stem}.rs",
                "first_corpus_calls": coverage["files"][source]["functions"][name][
                    "calls"
                ],
            }
        )
    for source, data in coverage["files"].items():
        if "/amd/" not in source:
            continue
        for name, info in data["functions"].items():
            if name not in ROUTINES and name != "clear_flag":
                excluded.append(
                    {
                        "c_function": name,
                        "c_file": source,
                        "first_corpus_calls": info["calls"],
                        "reason": "C allocation, clock, complex arithmetic, version, and print helpers have no ordering output in Rust.",
                    }
                )
    excluded.append(
        {
            "c_function": "amd_l_order allocation failure exits",
            "reason": "Only a failed C allocation reaches these exits. Checked size overflow has a typed Rust error; allocator exhaustion has no Rust counterpart.",
        }
    )
    write_once(
        ROOT / "ROUTINES.json",
        json.dumps(
            {
                "routines": routines,
                "static_helpers": [
                    {
                        "c_function": "clear_flag",
                        "rust_name": "clear_flag",
                        "c_file": SOURCE + "amd_2.c",
                        "rust_file": "src/amd/2.rs",
                        "tested_through": "amd_l2",
                    }
                ],
                "out_of_scope": excluded,
            },
            indent=2,
        )
        + "\n",
    )
    sizes = [0, 1, 2, 3, 5, 20, 50, 100, 300, 1000]
    kinds = [
        "empty",
        "diagonal",
        "path",
        "arrow_first",
        "arrow_last",
        "grid",
        "block",
        "random01",
        "random05",
        "random30",
        "dense",
        "kkt_diag",
        "kkt_dense",
        "kkt_empty_rows",
        "kkt_dense_row",
        "jumbled",
        "unsymmetric",
    ]
    for repeat in range(2):
        for n in sizes:
            for kind in kinds:
                columns = [[] for _ in range(n)]
                density = {"random01": 0.01, "random05": 0.05, "random30": 0.3}.get(
                    kind, 0
                )
                edges = set()
                if density:
                    for col in range(n):
                        for row in range(col + 1):
                            if rng.random() < density:
                                edges.add((row, col))
                                edges.add((col, row))
                elif kind in ("path", "jumbled"):
                    edges = {
                        (i, j) for i in range(n) for j in (i - 1, i + 1) if 0 <= j < n
                    }
                elif kind.startswith("arrow"):
                    center = 0 if kind.endswith("first") else n - 1
                    edges = {(center, i) for i in range(n)} | {
                        (i, center) for i in range(n)
                    }
                elif kind == "grid":
                    width = max(1, int(n**0.5))
                    edges = {
                        (i, j)
                        for i in range(n)
                        for j in (i - width, i - 1, i, i + 1, i + width)
                        if 0 <= j < n and (abs(i - j) != 1 or i // width == j // width)
                    }
                elif kind == "block":
                    edges = {
                        (i, j)
                        for i in range(n)
                        for j in range(i // 5 * 5, min(n, i // 5 * 5 + 5))
                    }
                elif kind == "dense":
                    # Large dense cases are covered once to keep the corpus small.
                    edges = (
                        {(i, j) for j in range(n) for i in range(n)}
                        if n <= 100 or repeat == 0
                        else {(i, i) for i in range(n)}
                    )
                elif kind == "diagonal":
                    edges = {(i, i) for i in range(n)}
                elif kind.startswith("kkt"):
                    split = n // 2
                    edges = {(i, i) for i in range(n)}
                    if kind == "kkt_dense":
                        edges |= {(i, j) for j in range(split) for i in range(j)}
                    for j in range(split, n):
                        if kind == "kkt_empty_rows" and j % 3 == 0:
                            continue
                        edges |= {
                            (i, j)
                            for i in range(split)
                            if (kind == "kkt_dense_row" and j == split)
                            or rng.random() < 0.05
                        }
                elif kind == "unsymmetric":
                    edges = {
                        (i, j) for j in range(n) for i in (j, (j + 1) % n, (j + 3) % n)
                    }
                for row, col in edges:
                    columns[col].append(row)
                columns = [sorted(c) for c in columns]
                if kind == "jumbled":
                    for col in columns:
                        if col:
                            col.append(col[0])
                            rng.shuffle(col)
                control = (
                    None
                    if repeat == 0
                    else ([0, 1] if kind in ("dense", "arrow_first") else [2, 0])
                )
                case(f"generated_{repeat}_{n:04}_{kind}", n, columns, rng, control)
    for name, n, columns, ptr in [
        ("negative_n", -1, [], [0]),
        ("pointer_start", 2, [[0], [1]], [1, 1, 2]),
        ("decreasing", 2, [[0], [1]], [0, 2, 1]),
        ("negative_nz", 2, [[], []], [0, 0, -1]),
        ("negative_row", 1, [[-1]], None),
        ("large_row", 1, [[1]], None),
    ]:
        case(name, n, columns, rng, pointers=ptr)
    # Each input problem contributes its upper KKT pattern. Rejected inputs
    # have no ordering call and remain named, but are not passed through C.
    corpus = []
    for path in sorted((REPO / "reference/corpus").glob("*.txt")):
        lines = path.read_text().splitlines()
        n, m = map(int, lines[1].split())
        if n <= 0 or m < 0:
            continue
        columns = [set() for _ in range(n + m)]
        pos = 2
        valid = True
        for label, rows, cols in (("P", n, n), ("A", m, n)):
            if label == "A":
                pos = next(i for i, line in enumerate(lines) if line.startswith("A "))
            count = int(lines[pos].split()[1])
            for line in lines[pos + 1 : pos + 1 + count]:
                row, col = map(int, line.split()[:2])
                if (
                    not 0 <= row < rows
                    or not 0 <= col < cols
                    or (label == "P" and row > col)
                ):
                    valid = False
                    break
                if label == "P":
                    columns[col].add(row)
                else:
                    columns[n + row].add(col)
        if not valid:
            continue
        for i in range(n + m):
            columns[i].add(i)
        name = "corpus__" + path.stem
        case(name, n + m, [sorted(c) for c in columns], rng)
        corpus.append(path.name)
    write_once(
        ROOT / "CORPUS.json",
        json.dumps(
            {
                "seed": SEED,
                "source_cases": corpus,
                "note": "Upper KKT patterns reconstructed from P, A, and the added diagonal; values do not affect AMD. Polishing can call AMD on an active-row subset; those subsets are not inferred here.",
            },
            indent=2,
        )
        + "\n",
    )
    case(
        "negative_dense_control",
        50,
        [[i for i in range(50) if i != j] for j in range(50)],
        rng,
        [-1, 1],
    )
    print(
        f"AMD generator: {len(list((ROOT / 'cases').glob('*.txt')))} cases; {len(corpus)} source KKT patterns"
    )


if __name__ == "__main__":
    main()
