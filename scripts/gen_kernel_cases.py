#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Make fixed kernel calls without changing any existing reference bytes."""

import json
import random
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT / "reference/kernels"


def keep(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() != data:
        raise ValueError(f"Existing reference differs: {path.name}")
    path.write_bytes(data)


def bits(value):
    return struct.pack(">d", value).hex()


def inventory():
    coverage = json.loads((ROOT / "reference/coverage_gcov.json").read_text())
    kernels, excluded = [], []
    for file, entry in coverage["files"].items():
        if file not in (
            "vendor/osqp/algebra/builtin/vector.c",
            "vendor/osqp/algebra/builtin/matrix.c",
            "vendor/osqp/algebra/_common/csc_math.c",
        ):
            continue
        for name, count in entry["functions"].items():
            if not count["calls"]:
                continue
            reason = None
            if any(word in name for word in ("malloc", "calloc", "new", "free")):
                reason = "Allocation or free function; Rust owns its storage."
            elif "view" in name:
                reason = "View function; Rust borrows slices."
            elif "get_" in name or name.endswith(("_data", "_length")):
                reason = "Getter function; the typed core provides access."
            rust = name.replace("OSQPVectorf_", "").replace("OSQPVectori_", "i_")
            rust = (
                rust.replace("OSQPMatrix_", "matrix_")
                .replace("Axpy", "axpy")
                .replace("Atxpy", "atxpy")
            )
            item = {"c_function": name, "c_file": file}
            if reason:
                item["reason"] = reason
                excluded.append(item)
            else:
                item.update(
                    rust_name=rust,
                    rust_file="src/vector.rs"
                    if file.endswith("vector.c")
                    else "src/csc_math.rs",
                )
                kernels.append(item)
    return {"kernels": kernels, "not_kernels": excluded}


def generate():
    rng = random.Random(0xC0FFEE + 2)
    listing = inventory()
    keep(REF / "KERNELS.json", (json.dumps(listing, indent=2) + "\n").encode())
    special = [
        float("nan"),
        float("inf"),
        -float("inf"),
        -0.0,
        float.fromhex("0x0.0000000000001p-1022"),
        float.fromhex("0x1p-1022"),
        float.fromhex("0x1.fffffffffffffp1023"),
    ]
    total = 0
    for entry in listing["kernels"]:
        kernel = entry["c_function"]
        for case in range(32):
            n = [0, 1, 2, 3, 7, 100, 7, 100][case % 8]
            a, b, c = [[rng.uniform(-10, 10) for _ in range(n)] for _ in range(3)]
            if case >= 8:
                for k in range(n):
                    a[k] = special[(k + case) % len(special)]
                    b[k] = special[(k + case + 2) % len(special)]
                    c[k] = special[(k + case + 4) % len(special)]
            ints = [(-1, 0, 1)[(k + case) % 3] for k in range(n)]
            alpha = [0.0, 1.0, -1.0, 0.25][case % 4]
            beta = [0.0, 1.0, -1.0, 0.5][(case // 4) % 4]
            scalars = [alpha, beta, 0.75, 1e-8, 1e20, -2.0, 0.0, 2.0]
            triu = kernel == "csc_Axpy_sym_triu" or (
                kernel.startswith("OSQPMatrix_") and case % 2 == 1
            )
            if kernel == "OSQPMatrix_submatrix_byrows":
                triu = False
            rows = cols = n
            if not triu and case % 8 == 6:
                rows = n + 2
            pointers, indices, values = [0], [], []
            for col in range(cols):
                for row in range(rows):
                    # Keep an empty column and row and a dense first row.
                    if col == 1 or row == rows - 1 or (triu and row > col):
                        continue
                    if row == 0 or rng.random() < 0.2:
                        indices.append(row)
                        values.append(rng.uniform(-10, 10))
                pointers.append(len(indices))
            if case >= 16:
                values = [
                    special[(k + case) % len(special)] for k in range(len(values))
                ]
            x = [rng.uniform(-10, 10) for _ in range(max(rows, cols))]
            y = x[::-1]
            if case >= 8:
                x = [special[(k + case) % len(special)] for k in range(len(x))]
                y = x[::-1]
            # An empty index list means a full update; other cases update a subset.
            updates = list(range(0, len(values), 2)) if case % 2 else []
            lines = [
                kernel,
                f"{n} {rows} {cols} {int(triu)} {len(values)} {case % 2} {[-1, 0, 1][case % 3]}",
            ]
            for array, floating in (
                (a, True),
                (b, True),
                (c, True),
                (ints, False),
                (scalars, True),
                (pointers, False),
                (indices, False),
                (values, True),
                (x, True),
                (y, True),
                (updates, False),
            ):
                lines.append(
                    str(len(array))
                    + " "
                    + " ".join(bits(v) if floating else str(v) for v in array)
                )
            keep(
                REF / "cases" / f"{kernel}__{case:02}.txt",
                ("\n".join(lines) + "\n").encode(),
            )
            total += 1
    # Preserve the first cases. Add true vector-object aliases, not just shared values.
    for kernel in (
        "OSQPVectorf_plus",
        "OSQPVectorf_minus",
        "OSQPVectorf_add_scaled",
        "OSQPVectorf_add_scaled3",
        "OSQPVectorf_ew_prod",
    ):
        for index, source in enumerate((0, 1, 2, 3, 5, 9, 13, 29), start=32):
            lines = (
                (REF / "cases" / f"{kernel}__{source:02}.txt").read_text().splitlines()
            )
            header = lines[1].split()
            header[5] = "2"
            lines[1] = " ".join(header)
            keep(
                REF / "cases" / f"{kernel}__{index:02}.txt",
                ("\n".join(lines) + "\n").encode(),
            )
            total += 1
    print(
        f"{len(listing['kernels'])} kernels, {len(listing['not_kernels'])} not_kernels, {total} cases"
    )


if __name__ == "__main__":
    generate()
