#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Generate linear-system cases for the QDLDL wrapper."""

import json
import math
import random
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "reference/linsys"
SEED = 0xC0FFEE + 6
SOURCE = "vendor/osqp/algebra/_common/lin_sys/qdldl/qdldl_interface.c"

# The driver reads this text with fscanf. One token stream, whitespace between tokens.
# n m
# sigma rho
# polishing rho_flag
# nnzP nnzA
# P column pointers, then row indices and values when nnzP is positive
# A column pointers, then row indices and values when nnzA is positive
# rho_vec values when rho_flag is 1
# nsteps, then steps: solve, update_rho, update_matrices, warm_start, update_settings
# Floats are Python float.hex(). A failed init has no later step.

IN_SCOPE = (
    ("init_linsys_solver_qdldl", "new"),
    ("solve_linsys_qdldl", "solve"),
    ("update_linsys_solver_matrices_qdldl", "update_matrices"),
    ("update_linsys_solver_rho_vec_qdldl", "update_rho_vec"),
    ("update_settings_linsys_solver_qdldl", "update_settings"),
    ("warm_start_linsys_solver_qdldl", "warm_start"),
    ("LDL_factor", "ldl_factor"),
    ("permute_KKT", "permute_kkt"),
    ("LDLSolve", "ldl_solve"),
)
ADJOINT = (
    "adjoint_derivative_qdldl",
    "_colcount_diag",
    "_colcount_block",
    "_colcount_to_colptr",
    "_fill_block",
    "_fill_diag_values",
    "_backshift_colptrs",
    "_adj_perturb",
    "_adj_assemble_csc",
)
REASONS = {
    "free_linsys_solver_qdldl": "Rust drops the solver. The C function only releases memory.",
    "name_qdldl": "The solver name is never called. Rust keeps no name string.",
}


def write_once(path, text):
    if path.exists() and path.read_text() != text:
        raise ValueError(f"Existing reference differs: {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_text(text)


def hx(value):
    return float(value).hex()


def log_uniform(rng, low, high):
    return math.exp(rng.uniform(math.log(low), math.log(high)))


def matrix_lines(columns, rows, values):
    lines = [" ".join(str(item) for item in columns)]
    if rows:
        lines.append(" ".join(str(item) for item in rows))
        lines.append(" ".join(hx(item) for item in values))
    return lines


def pattern_p(n, kind, rng):
    if kind == "diagonal":
        return (
            list(range(n + 1)),
            list(range(n)),
            [rng.uniform(1.0, 5.0) for _ in range(n)],
        )
    if kind == "dense":
        columns, rows, values = [0], [], []
        for col in range(n):
            for row in range(col + 1):
                rows.append(row)
                if row == col:
                    values.append(rng.uniform(float(n), float(n) + 5.0))
                else:
                    values.append(rng.uniform(-0.01, 0.01))
            columns.append(len(rows))
        return columns, rows, values
    if kind == "empty":
        return [0] * (n + 1), [], []
    if kind == "missing_diagonal":
        columns, rows, values = [0], [], []
        for col in range(n):
            for row in range(col):
                rows.append(row)
                values.append(rng.uniform(-1e-8, 1e-8))
            columns.append(len(rows))
        return columns, rows, values
    columns, rows, values = [0], [], []
    for col in range(n):
        if col:
            rows.append(col)
            values.append(rng.uniform(1.0, 5.0))
        columns.append(len(rows))
    return columns, rows, values


def pattern_a(m, n, kind, rng):
    if m == 0 or kind == "empty":
        return [0] * (n + 1), [], []
    if kind == "dense_row":
        columns, rows, values = [0], [], []
        for _col in range(n):
            rows.append(0)
            values.append(rng.uniform(-0.5, 0.5))
            columns.append(len(rows))
        return columns, rows, values
    if kind == "diag":
        columns, rows, values = [0], [], []
        for col in range(n):
            if col < m:
                rows.append(col)
                values.append(rng.uniform(-0.5, 0.5))
            columns.append(len(rows))
        return columns, rows, values
    columns, rows, values = [0], [], []
    for col in range(n):
        if col == 0:
            rows.append(m - 1)
            values.append(rng.uniform(-0.5, 0.5))
        columns.append(len(rows))
    return columns, rows, values


def column_of(columns, index):
    for col in range(len(columns) - 1):
        if columns[col] <= index < columns[col + 1]:
            return col
    raise ValueError("Index is outside the matrix.")


def fresh_p(columns, rows, pattern, rng):
    off = 1e-8 if pattern == "missing_diagonal" else 0.01
    values = []
    for index, row in enumerate(rows):
        if row == column_of(columns, index):
            values.append(
                rng.uniform(float(len(columns) - 1), float(len(columns) - 1) + 5.0)
            )
        else:
            values.append(rng.uniform(-off, off))
    return values


def fresh_a(count, rng):
    return [rng.uniform(-0.5, 0.5) for _ in range(count)]


def subset_indices(count, rng):
    chosen = 1 + rng.randrange(count - 1)
    return sorted(rng.sample(range(count), chosen))


def rhs(width, kind, rng):
    if kind == 0:
        return [rng.uniform(-2.0, 2.0) for _ in range(width)]
    if kind == 1:
        return [0.0] * width
    if kind == 2:
        return [1e-300] * width
    return [1e300] * width


def solve_step(admm, values):
    return ["solve", str(admm), " ".join(hx(item) for item in values)]


def warm_step(values):
    return ["warm_start", " ".join(hx(item) for item in values)]


def settings_step():
    return ["update_settings", f"{hx(1e-6)} {hx(1.0)}"]


def rho_step(flag, count, values, scalar):
    lines = ["update_rho"]
    if flag:
        lines.append(" ".join(hx(item) for item in values))
    lines.append(hx(scalar))
    return lines


def matrix_step(p_mode, a_mode, p_count, a_count, p_index, a_index, p_values, a_values):
    def tokens(mode, count, index):
        if count == 0 or mode == "none":
            return "none"
        if mode == "all":
            return "all"
        return "subset " + str(len(index)) + " " + " ".join(str(item) for item in index)

    lines = [
        "update_matrices",
        tokens(p_mode, p_count, p_index),
        tokens(a_mode, a_count, a_index),
    ]
    if p_mode != "none" and p_count:
        lines.append(" ".join(hx(item) for item in p_values))
    if a_mode != "none" and a_count:
        lines.append(" ".join(hx(item) for item in a_values))
    return lines


def case_text(n, m, sigma, rho, polishing, rho_flag, p, a, rho_values, groups):
    lines = [
        f"{n} {m}",
        f"{hx(sigma)} {hx(rho)}",
        f"{polishing} {rho_flag}",
        f"{len(p[1])} {len(a[1])}",
    ]
    lines.extend(matrix_lines(*p))
    lines.extend(matrix_lines(*a))
    if rho_flag:
        lines.append(" ".join(hx(item) for item in rho_values))
    lines.append(str(len(groups)))
    for group in groups:
        lines.extend(group)
    return "\n".join(lines) + "\n"


def grid_case(index, n, pattern, m, sigma, polishing, rng, forced):
    p = pattern_p(n, pattern, rng)
    a_kind = ("empty", "dense_row", "diag", "corner")[index % 4]
    a = pattern_a(m, n, a_kind, rng)
    rho_flag = int(polishing == 0 and m > 0)
    rho_values = []
    if rho_flag:
        mode = ("equal", "wide", "equality")[index % 3]
        if mode == "equal":
            rho_values = [1.0] * m
        elif mode == "equality":
            rho_values = [1000.0] * m
        else:
            rho_values = [log_uniform(rng, 1e-6, 1e6) for _ in range(m)]
            if m >= 2 and not forced["done"]:
                rho_values[0] = 1e-6
                rho_values[-1] = 1e6
                forced["done"] = True
    width = n + m
    groups = [solve_step(index % 7, rhs(width, index % 4, rng))]
    if polishing:
        groups.append(warm_step([rng.uniform(-1.0, 1.0) for _ in range(n)]))
        groups.append(settings_step())
        return case_text(
            n, m, sigma, 1.0, polishing, rho_flag, p, a, rho_values, groups
        )
    kind = index % 5
    p_count = len(p[1])
    a_count = len(a[1])
    if kind in (0, 1, 3):
        if rho_flag:
            if kind == 3:
                groups.append(rho_step(1, m, rho_values, 1.0))
            else:
                groups.append(
                    rho_step(1, m, [log_uniform(rng, 1e-3, 1e3) for _ in range(m)], 1.0)
                )
        else:
            groups.append(rho_step(0, 0, [], 1.0 if kind == 3 else 2.0))
    if kind == 0:
        groups.append(
            matrix_step(
                "all",
                "all",
                p_count,
                a_count,
                [],
                [],
                fresh_p(p[0], p[1], pattern, rng),
                fresh_a(a_count, rng),
            )
        )
    elif kind == 1:
        p_mode, a_mode = "all", "all"
        p_index, a_index = [], []
        if p_count > 1:
            p_mode = "subset"
            p_index = subset_indices(p_count, rng)
        elif a_count > 1:
            a_mode = "subset"
            a_index = subset_indices(a_count, rng)
        groups.append(
            matrix_step(
                p_mode,
                a_mode,
                p_count,
                a_count,
                p_index,
                a_index,
                fresh_p(p[0], p[1], pattern, rng) if p_mode != "none" else [],
                fresh_a(a_count, rng) if a_mode != "none" else [],
            )
        )
    elif kind == 2:
        groups.append(
            matrix_step(
                "all",
                "none",
                p_count,
                a_count,
                [],
                [],
                fresh_p(p[0], p[1], pattern, rng),
                [],
            )
        )
        groups.append(
            matrix_step(
                "none", "all", p_count, a_count, [], [], [], fresh_a(a_count, rng)
            )
        )
    elif kind == 3:
        groups.append(matrix_step("all", "all", p_count, a_count, [], [], p[2], a[2]))
    groups.append(warm_step([rng.uniform(-1.0, 1.0) for _ in range(n)]))
    groups.append(settings_step())
    return case_text(n, m, sigma, 1.0, polishing, rho_flag, p, a, rho_values, groups)


def arrow_pattern():
    # A diagonal pattern keeps the natural order. This star moves one index.
    columns = [0]
    rows = []
    values = []
    for col in range(6):
        if col:
            rows.append(0)
            values.append(0.1)
        rows.append(col)
        values.append(10.0)
        columns.append(len(rows))
    return columns, rows, values


def named_cases():
    hand_p = ([0, 1], [0], [2.0])
    hand_a = ([0, 1], [0], [1.0])
    zero_p = ([0, 1], [0], [0.0])
    zero_a = ([0, 0], [], [])
    convex_p = ([0, 1], [0], [-2.0])
    repeat_p = ([0, 1, 2], [0, 1], [2.0, 2.0])
    repeat_a = ([0, 1, 2], [0, 1], [1.0, 1.0])
    matrix_p = ([0, 1, 2], [0, 1], [2.0, 3.0])
    matrix_a = ([0, 1, 1], [0], [1.0])
    return {
        "hand_1x1.txt": case_text(
            1, 1, 1.0, 4.0, 0, 1, hand_p, hand_a, [4.0], [solve_step(0, [3.0, 1.0])]
        ),
        "zero_pivot.txt": case_text(1, 0, 0.0, 1.0, 0, 0, zero_p, zero_a, [], []),
        "nonconvex_diag.txt": case_text(1, 0, 1.0, 1.0, 0, 0, convex_p, zero_a, [], []),
        "repeat_rho.txt": case_text(
            2,
            2,
            1.0,
            1.0,
            0,
            1,
            repeat_p,
            repeat_a,
            [1.0, 2.0],
            [solve_step(0, [1.0, 0.0, 0.0, 0.0]), rho_step(1, 2, [1.0, 2.0], 1.0)],
        ),
        "arrow_6.txt": case_text(
            6,
            0,
            1.0,
            1.0,
            0,
            0,
            arrow_pattern(),
            ([0] * 7, [], []),
            [],
            [solve_step(0, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0])],
        ),
        "repeat_matrices.txt": case_text(
            2,
            1,
            1.0,
            1.0,
            0,
            1,
            matrix_p,
            matrix_a,
            [4.0],
            [
                solve_step(0, [1.0, 0.0, 0.0]),
                matrix_step("all", "all", 2, 1, [], [], [2.0, 3.0], [1.0]),
            ],
        ),
    }


def routines(coverage):
    found = coverage["files"][SOURCE]["functions"]
    listed = []
    for name, rust in IN_SCOPE:
        if name not in found:
            raise ValueError(f"Missing function: {name}")
        listed.append(
            {
                "c_function": name,
                "rust_name": rust,
                "rust_file": "src/linsys.rs",
                "c_file": SOURCE,
                "first_corpus_calls": found[name]["calls"],
            }
        )
    excluded = []
    known = {name for name, _rust in IN_SCOPE} | set(REASONS) | set(ADJOINT)
    for name, info in found.items():
        if name in {item for item, _rust in IN_SCOPE}:
            continue
        if name not in known:
            raise ValueError(f"Unclassified function: {name}")
        reason = REASONS.get(
            name,
            "The adjoint derivative is never called. Rust has no adjoint derivative.",
        )
        entry = {
            "c_function": name,
            "c_file": SOURCE,
            "first_corpus_calls": info["calls"],
            "reason": reason,
        }
        if name == "free_linsys_solver_qdldl":
            entry["rust_name"] = "Drop"
        excluded.append(entry)
    excluded.append(
        {
            "c_function": "allocation_failure",
            "reason": "A failed allocation has no Rust counterpart. Rust returns a typed error before the call.",
        }
    )
    return {"routines": listed, "out_of_scope": excluded}


def main():
    rng = random.Random(SEED)
    forced = {"done": False}
    cases = {}
    index = 0
    for n in (1, 2, 5, 20, 50, 100):
        for pattern in (
            "diagonal",
            "dense",
            "empty",
            "missing_diagonal",
            "empty_column",
        ):
            for m in (0, 1, 8, 60):
                for sigma in (1e-6, 1.0):
                    for polishing in (0, 1):
                        cases[f"case_{index:03d}.txt"] = grid_case(
                            index, n, pattern, m, sigma, polishing, rng, forced
                        )
                        index += 1
    cases.update(named_cases())
    if not forced["done"]:
        raise ValueError("The wide rho vector is missing.")
    for name, text in cases.items():
        write_once(ROOT / "cases" / name, text)
    coverage = json.loads((REPO / "reference/coverage_gcov.json").read_text())
    write_once(ROOT / "ROUTINES.json", json.dumps(routines(coverage), indent=2) + "\n")
    print(len(cases))


if __name__ == "__main__":
    main()
