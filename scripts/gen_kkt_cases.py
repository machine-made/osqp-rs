#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Generate fixed CSC and KKT inputs without changing existing cases."""

import json
import random
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ROOT = REPO / "reference/kkt"
SEED = 0xC0FFEE + 4
NAMES = [
    "csc_is_eq",
    "csc_cumsum",
    "csc_submatrix_byrows",
    "csc_extract_diag",
    "csc_pinv",
    "csc_symperm",
    "csc_copy",
    "csc_to_dns",
    "csc_done",
    "form_KKT",
    "update_KKT_P",
    "update_KKT_A",
    "update_KKT_param2",
]


def write_once(path, text):
    if path.exists() and path.read_text() != text:
        raise ValueError(f"Existing reference differs: {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_text(text)


def matrix(rows, cols, entries):
    p, i, x = [0], [], []
    for col in range(cols):
        for row, value in sorted(entries.get(col, {}).items()):
            assert row < rows
            i.append(row)
            x.append(value)
        p.append(len(i))
    return p, i, x


def main():
    rng = random.Random(SEED)
    coverage = json.loads((REPO / "reference/coverage_gcov.json").read_text())
    routines = []
    for name in NAMES:
        file = "kkt.c" if "KKT" in name else "csc_utils.c"
        source = f"vendor/osqp/algebra/_common/{file}"
        routines.append(
            {
                "c_function": name,
                "rust_name": name.lower(),
                "rust_file": "src/kkt.rs" if "KKT" in name else "src/csc_utils.rs",
                "c_file": source,
                "first_corpus_calls": coverage["files"][source]["functions"][name][
                    "calls"
                ],
            }
        )
    helpers, excluded = [], []
    for source, source_info in coverage["files"].items():
        if not source.endswith(("/csc_utils.c", "/kkt.c")):
            continue
        for name, info in source_info["functions"].items():
            if name in NAMES:
                continue
            entry = {
                "c_function": name,
                "c_file": source,
                "first_corpus_calls": info["calls"],
            }
            if name in ("csc_malloc", "csc_calloc", "csc_spalloc", "csc_spfree"):
                entry["reason"] = (
                    "C allocation and free have no numerical Rust counterpart."
                )
                excluded.append(entry)
            elif info["calls"] or name == "float_vec_set_scalar":
                entry["tested_through"] = (
                    "csc_extract_diag"
                    if name == "float_vec_set_scalar"
                    else "form_KKT"
                    if source.endswith("/kkt.c")
                    else "csc_copy, csc_submatrix_byrows, csc_symperm"
                )
                helpers.append(entry)
            else:
                entry["reason"] = (
                    "The frozen builtin CSC build does not reach this path."
                )
                excluded.append(entry)
    write_once(
        ROOT / "ROUTINES.json",
        json.dumps(
            {
                "routines": routines,
                "static_helpers": helpers,
                "out_of_scope": excluded,
                "note": "The card also requests equality, diagonal extraction, and dense conversion, which the first corpus did not call.",
            },
            indent=2,
        )
        + "\n",
    )
    for case in range(324):
        n = [1, 2, 5, 20, 50, 100][case % 6]
        m = [0, 1, 2, 7, 20, 60][(case // 6) % 6]
        kind = (case // 36) % 5
        p, a = {}, {}

        def value():
            return rng.choice(
                [0.0, -0.0, 5e-324, -5e-324, 1e-200, 1e200, rng.uniform(-20, 20)]
            )

        for col in range(n):
            p[col] = {}
            for row in range(col + 1):
                keep = (
                    (kind == 0 and row == col)
                    or kind == 1
                    or (kind == 3 and row < col and rng.random() < 0.2)
                    or (kind == 4 and col != n // 2 and rng.random() < 0.15)
                )
                if keep:
                    p[col][row] = value()
            a[col] = {
                row: value()
                for row in range(m)
                if row != m // 2 and (row == 0 or rng.random() < 0.08)
            }
        if case == 0:
            n, m, p, a = 1, 1, {0: {0: 2.0}}, {0: {0: 1.0}}
        pp, pi, px = matrix(n, n, p)
        ap, ai, ax = matrix(m, n, a)
        rho = [
            rng.choice([1e-6, 1e-3, 1.0, 1e3, 1e6])
            if case % 3 == 1
            else (0.1 if case % 3 == 0 else rng.choice([0.1, 100.0]))
            for _ in range(m)
        ]
        if case == 0:
            rho = [4.0]
        newrho = [rng.choice([1e-6, 1.0, 1e6]) for _ in range(m)]
        perm = list(range(n))
        if case % 3 == 1:
            perm.reverse()
        elif case % 3 == 2:
            rng.shuffle(perm)
        mask = [
            0 if case % 4 == 0 else 1 if case % 4 == 1 else rng.choice([-1, 0, 2])
            for _ in range(m)
        ]
        pidx = list(range(len(px)))[::2] if case % 3 else []
        aidx = list(range(len(ax)))[::-2] if case % 3 else []
        # -1 denotes a null C pointer and a full update; zero is an empty indexed update.
        pmode = -1 if case % 3 == 0 else len(pidx)
        amode = -1 if case % 3 == 0 else len(aidx)
        sigma = 1.0 if case % 2 == 0 else 1e-6
        scalar = float(case % 2)
        vector = int(case % 2 == 0)
        lines = []

        def ints(v, lines=lines):
            lines.append(" ".join(map(str, v)))

        def floats(v, lines=lines):
            lines.append(" ".join(float(vv).hex() for vv in v))

        ints(
            [
                n,
                m,
                len(px),
                len(ax),
                vector,
                case % 4,
                int(case % 5 == 0),
                case % 4,
                pmode,
                amode,
            ]
        )
        floats([sigma, scalar, 1.0 - scalar, 0.0 if case % 2 else 1e-12])
        for ptr, idx, x in ((pp, pi, px), (ap, ai, ax)):
            ints(ptr)
            ints(idx)
            floats(x)
            floats([value() for _ in x])
        floats(rho)
        floats(newrho)
        ints(perm)
        ints(mask)
        ints(pidx)
        ints(aidx)
        ints([rng.randrange(6) for _ in range(n)])
        write_once(ROOT / "cases" / f"case_{case:03}.txt", "\n".join(lines) + "\n")
    # Add branch and numerical edges without changing any generated base input.
    for case in range(12):
        mode = [4, 5, 6, 0][case % 4]
        sigma = [
            1.0,
            float.fromhex("0x1.fffffffffffffp+1023"),
            float("inf"),
            float("nan"),
        ][case // 3]
        scalar = [0.0, -0.0, float("inf"), float("-inf"), float("nan"), 1.0][case % 6]
        lines = [
            f"2 2 2 3 0 {mode} 0 {case % 2} -1 -1",
            " ".join(v.hex() for v in (sigma, scalar, -scalar, 0.0)),
            "0 1 2",
            "0 1",
            "0x1.fffffffffffffp+1023 -0x0.0p+0",
            "-0x1.fffffffffffffp+1023 0x0.0000000000001p-1022",
            "0 2 3",
            "0 1 0",
            "-0x0.0p+0 0x1.0p+0 0x1.0p+1",
            "0x0.0000000000001p-1022 -0x0.0p+0 0x1.0p+0",
            "0x1.0p+2 0x1.0p+2",
            "0x1.0p+0 0x1.0p+0",
            "1 0",
            "0 0" if case % 2 else "1 -1",
            "",
            "",
            "0 2",
        ]
        write_once(ROOT / "cases" / f"edge_{case:02}.txt", "\n".join(lines) + "\n")
    print("336 KKT cases, seed 0xC0FFEE + 4, 13 routines")


if __name__ == "__main__":
    main()
