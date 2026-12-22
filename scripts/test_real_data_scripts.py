#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check the case converter, the hash pin and the cache folder."""

import hashlib
import importlib
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
mat_to_case = importlib.import_module("mat_to_case")
real_data_parity = importlib.import_module("real_data_parity")

REPO = Path(__file__).resolve().parent.parent


def check(condition: bool, message: str) -> None:
    """Stop when a script check fails."""
    if not condition:
        raise SystemExit(message)


def check_converter() -> None:
    """Write a 3 by 2 problem and read the same doubles back."""
    p = mat_to_case.upper_triangle(
        [
            (1, 0, 0.5),
            (0, 0, 2.0),
            (0, 0, 0.0),
            (2, 2, 4.0),
            (1, 1, 3.0),
            (2, 0, 0.0),
        ],
        3,
    )
    check(
        p == [(0, 0, 0.0), (0, 1, 0.5), (1, 1, 3.0), (2, 2, 4.0)],
        "The upper triangle did not keep the expected entries.",
    )
    check(
        mat_to_case.upper_triangle([(0, 1, 7.0), (1, 0, 5.0)], 2) == [(0, 1, 7.0)],
        "A stored upper entry did not win over the lower entry.",
    )
    q = [0.25, -1.5, 0.0]
    a = [(0, 0, 1.0), (0, 2, -2.0), (1, 1, 1.0)]
    lower = [mat_to_case.bound(float("-inf")), 0.0]
    upper = [1.0, mat_to_case.bound(1e20)]
    check(lower[0] == -1e30 and upper[1] == 1e30, "A bound was not mapped.")
    text = mat_to_case.render_case(3, 2, p, q, a, lower, upper, [])
    check(text.count("settings") == 1 and text.endswith("settings 0\n"), "settings")
    parsed = mat_to_case.parse_case(text)
    check(parsed[0] == 3 and parsed[1] == 2, "n or m changed.")
    check(parsed[2] == p and parsed[3] == q and parsed[4] == a, "A matrix changed.")
    check(parsed[5] == lower and parsed[6] == upper and parsed[7] == [], "bounds")
    tight = [("eps_abs", 1e-6), ("eps_rel", 1e-6)]
    tight_text = mat_to_case.render_case(3, 2, p, q, a, lower, upper, tight)
    check(
        tight_text.count("settings") == 1, "The case has more than one settings block."
    )
    check(mat_to_case.parse_case(tight_text)[7] == tight, "The settings did not match.")


def check_hash() -> None:
    """Refuse a payload whose hash is not the pin."""
    with tempfile.TemporaryDirectory() as folder:
        dest = Path(folder) / "problem.mat"
        original = b"alpha"
        dest.write_bytes(original)
        pin = hashlib.sha256(original).hexdigest()
        try:
            real_data_parity.place_pinned(dest, b"beta", pin)
        except SystemExit as error:
            check("differs" in str(error), str(error))
        else:
            raise SystemExit("A changed hash was accepted.")
        check(dest.read_bytes() == original, "The pinned file was replaced.")


def check_symlink() -> None:
    """Refuse a cache folder that resolves inside the repository."""
    previous = os.environ.get("OSQP_REAL_DATA_CACHE")
    with tempfile.TemporaryDirectory() as folder:
        link = Path(folder) / "cache"
        link.symlink_to(REPO / "reference")
        os.environ["OSQP_REAL_DATA_CACHE"] = str(link)
        try:
            real_data_parity.require_cache()
        except SystemExit as error:
            check("repository" in str(error), str(error))
        else:
            raise SystemExit("A cache symlink into the repository was accepted.")
        finally:
            if previous is None:
                os.environ.pop("OSQP_REAL_DATA_CACHE", None)
            else:
                os.environ["OSQP_REAL_DATA_CACHE"] = previous


def check_missing_cache() -> None:
    """Refuse to run when the cache variable is unset."""
    previous = os.environ.pop("OSQP_REAL_DATA_CACHE", None)
    try:
        real_data_parity.require_cache()
    except SystemExit as error:
        check("OSQP_REAL_DATA_CACHE" in str(error), str(error))
    else:
        raise SystemExit("A missing cache variable was accepted.")
    finally:
        if previous is not None:
            os.environ["OSQP_REAL_DATA_CACHE"] = previous


def main() -> None:
    """Run the script checks."""
    check_converter()
    check_hash()
    check_symlink()
    check_missing_cache()
    print("all script checks passed")


if __name__ == "__main__":
    main()
