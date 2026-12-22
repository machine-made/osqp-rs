#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Convert one MAT problem to reference case text."""

import math
from pathlib import Path
from typing import NamedTuple

# MAT files mark an infinite bound with 1e20.
INFINITY_MARK = 9e19
CASE_INFINITY = 1e30


class ProblemData(NamedTuple):
    """One quadratic program in coordinate form."""

    n: int
    m: int
    p: list[tuple[int, int, float]]
    q: list[float]
    a: list[tuple[int, int, float]]
    l: list[float]
    u: list[float]
    r: float


def bound(value: float) -> float:
    """Map a source bound to the case infinity values."""
    if math.isnan(value):
        raise ValueError("A bound is NaN.")
    if not math.isfinite(value) or abs(value) >= INFINITY_MARK:
        if value < 0.0:
            return -CASE_INFINITY
        return CASE_INFINITY
    return value


def upper_triangle(
    entries: list[tuple[int, int, float]], n: int
) -> list[tuple[int, int, float]]:
    """Keep the upper triangle of P, including a stored zero."""
    stored, _conflict, _copied = _upper_triangle(entries, n)
    return stored


def _upper_triangle(
    entries: list[tuple[int, int, float]], n: int
) -> tuple[list[tuple[int, int, float]], int, int]:
    upper: dict[tuple[int, int], float] = {}
    lower: dict[tuple[int, int], float] = {}
    for row, col, value in entries:
        _check_index(row, col, n, n)
        if not math.isfinite(value):
            raise ValueError("P holds a nonfinite value.")
        if row <= col:
            upper[(row, col)] = value
        elif value != 0.0:
            lower[(row, col)] = value
    conflicts = 0
    copied = 0
    for (row, col), value in lower.items():
        key = (col, row)
        if key not in upper:
            upper[key] = value
            copied += 1
        elif upper[key] != value:
            conflicts += 1
    return _sorted_entries(upper), conflicts, copied


def coordinate_entries(
    entries: list[tuple[int, int, float]], rows: int, cols: int
) -> list[tuple[int, int, float]]:
    """Keep every stored entry of A, including a stored zero."""
    stored: dict[tuple[int, int], float] = {}
    for row, col, value in entries:
        _check_index(row, col, rows, cols)
        if not math.isfinite(value):
            raise ValueError("A holds a nonfinite value.")
        stored[(row, col)] = value
    return _sorted_entries(stored)


def render_case(
    n: int,
    m: int,
    p: list[tuple[int, int, float]],
    q: list[float],
    a: list[tuple[int, int, float]],
    lower: list[float],
    upper: list[float],
    settings: list[tuple[str, float]],
) -> str:
    """Write one case with one settings block."""
    if len(q) != n or len(lower) != m or len(upper) != m:
        raise ValueError("A vector length does not match n or m.")
    lines = ["OSQP_REFERENCE_V1", f"{n} {m}", f"P {len(p)}"]
    lines.extend(_entry_line(row, col, value) for row, col, value in p)
    lines.append("q " + " ".join(_number(value) for value in q))
    lines.append(f"A {len(a)}")
    lines.extend(_entry_line(row, col, value) for row, col, value in a)
    lines.append("l " + " ".join(_number(value) for value in lower))
    lines.append("u " + " ".join(_number(value) for value in upper))
    lines.append(f"settings {len(settings)}")
    lines.extend(f"{name} {_number(value)}" for name, value in settings)
    return "\n".join(lines) + "\n"


def parse_case(
    text: str,
) -> tuple[
    int,
    int,
    list[tuple[int, int, float]],
    list[float],
    list[tuple[int, int, float]],
    list[float],
    list[float],
    list[tuple[str, float]],
]:
    """Read one case back to the same doubles."""
    tokens = text.split()
    pos = 0

    def take(expected: str | None = None) -> str:
        nonlocal pos
        if pos >= len(tokens):
            raise ValueError("The case text ended early.")
        token = tokens[pos]
        pos += 1
        if expected is not None and token != expected:
            raise ValueError(f"The case text expected {expected}.")
        return token

    def integer() -> int:
        token = take()
        if not token.isdigit():
            raise ValueError("The case text has a bad count.")
        return int(token)

    def number() -> float:
        return float(take())

    take("OSQP_REFERENCE_V1")
    n = integer()
    m = integer()
    take("P")
    p = [_entry(integer, number) for _ in range(integer())]
    take("q")
    q = [number() for _ in range(n)]
    take("A")
    a = [_entry(integer, number) for _ in range(integer())]
    take("l")
    lower = [number() for _ in range(m)]
    take("u")
    upper = [number() for _ in range(m)]
    take("settings")
    settings = [(take(), number()) for _ in range(integer())]
    if pos != len(tokens):
        raise ValueError("The case text has extra tokens.")
    return n, m, p, q, a, lower, upper, settings


class MatScan(NamedTuple):
    """Loaded problem and triangle notes."""

    data: ProblemData
    lower_conflict: int
    lower_copied: int
    a_sentinel: int


def load_mat(path: Path) -> ProblemData:
    """Read P, q, A, l, u and r from one MAT file."""
    return scan_mat(path).data


def scan_mat(path: Path) -> MatScan:
    """Read one MAT file and count triangle and sentinel entries."""
    import warnings

    import scipy.io

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=r"The default value of `spmatrix`.*",
            category=DeprecationWarning,
        )
        raw = scipy.io.loadmat(path)
    for key in ("P", "q", "A", "l", "u", "n", "m"):
        if key not in raw:
            raise ValueError(f"The MAT file has no {key}.")
    n = int(raw["n"].reshape(-1)[0])
    m = int(raw["m"].reshape(-1)[0])
    p_matrix = raw["P"].astype(float).tocsc()
    a_matrix = raw["A"].astype(float).tocsc()
    if p_matrix.shape != (n, n) or a_matrix.shape != (m, n):
        raise ValueError("n or m does not match the matrix shape.")
    q = [float(value) for value in raw["q"].astype(float).reshape(-1)]
    lower = [bound(float(value)) for value in raw["l"].astype(float).reshape(-1)]
    upper = [bound(float(value)) for value in raw["u"].astype(float).reshape(-1)]
    if len(q) != n or len(lower) != m or len(upper) != m:
        raise ValueError("A vector length does not match n or m.")
    if any(not math.isfinite(value) for value in q):
        raise ValueError("q holds a nonfinite value.")
    r_value = 0.0
    if "r" in raw:
        r_value = float(raw["r"].astype(float).reshape(-1)[0])
    p_entries = _matrix_entries(p_matrix)
    a_entries = _matrix_entries(a_matrix)
    p, conflicts, copied = _upper_triangle(p_entries, n)
    a = coordinate_entries(a_entries, m, n)
    data = ProblemData(n, m, p, q, a, lower, upper, r_value)
    return MatScan(data, conflicts, copied, _sentinel_count(a_entries))


def _sentinel_count(entries: list[tuple[int, int, float]]) -> int:
    count = 0
    for _row, _col, value in entries:
        if math.isfinite(value) and abs(value) >= INFINITY_MARK:
            count += 1
    return count


def _matrix_entries(matrix) -> list[tuple[int, int, float]]:
    entries = []
    for col in range(matrix.shape[1]):
        start = int(matrix.indptr[col])
        stop = int(matrix.indptr[col + 1])
        for index in range(start, stop):
            row = int(matrix.indices[index])
            entries.append((row, col, float(matrix.data[index])))
    return entries


def _check_index(row: int, col: int, rows: int, cols: int) -> None:
    if row < 0 or col < 0 or row >= rows or col >= cols:
        raise ValueError("A matrix index is out of range.")


def _sorted_entries(
    stored: dict[tuple[int, int], float],
) -> list[tuple[int, int, float]]:
    ordered = sorted(stored.items(), key=lambda item: (item[0][1], item[0][0]))
    return [(row, col, value) for (row, col), value in ordered]


def _number(value: float) -> str:
    return format(value, ".17g")


def _entry_line(row: int, col: int, value: float) -> str:
    return f"{row} {col} {_number(value)}"


def _entry(integer, number) -> tuple[int, int, float]:
    row = integer()
    col = integer()
    value = number()
    return row, col, value
