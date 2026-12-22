# SPDX-License-Identifier: Apache-2.0
"""Write the fixed OSQP reference cases. Use only the Python standard library."""

import argparse
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INF = 1e30


def simple(p, q, a, lower, upper):
    return len(q), len(lower), p, q, a, lower, upper


def random_qp(rng, n, density, lp=False, equality=False):
    """Make P positive definite and choose bounds from a feasible point."""
    p = []
    diagonal = [0.5 + rng.random() for _ in range(n)]
    for col in range(n):
        for row in range(col):
            if rng.random() < density:
                value = rng.uniform(-0.3, 0.3)
                p.append((row, col, value))
                diagonal[row] += abs(value)
                diagonal[col] += abs(value)
    p += [(i, i, value) for i, value in enumerate(diagonal)]
    m = n + n // 2
    a = [(i, i, 1.0) for i in range(n)]
    for row in range(n, m):
        for col in range(n):
            if rng.random() < density:
                a.append((row, col, rng.uniform(-1.0, 1.0)))
    center = [rng.uniform(-1.0, 1.0) for _ in range(n)]
    ax = [0.0] * m
    for row, col, value in a:
        ax[row] += value * center[col]
    lower = [v - rng.uniform(0.1, 1.5) for v in ax]
    upper = [v + rng.uniform(0.1, 1.5) for v in ax]
    if equality:
        lower = ax[:]
        upper = ax[:]
    return simple(
        [] if lp else p, [rng.uniform(-2, 2) for _ in range(n)], a, lower, upper
    )


def write_case(folder, name, problem, settings, calls=None):
    n, m, p, q, a, lower, upper = problem
    lines = ["OSQP_REFERENCE_V1", f"{n} {m}"]
    for label, entries, values in [("P", p, q), ("A", a, lower)]:
        lines.append(f"{label} {len(entries)}")
        for row, col, value in sorted(entries, key=lambda item: (item[1], item[0])):
            lines.append(f"{row} {col} {value:.17g}")
        lines.append(
            ("q" if label == "P" else "l") + " " + " ".join(f"{v:.17g}" for v in values)
        )
    lines.append("u " + " ".join(f"{v:.17g}" for v in upper))
    lines.append(f"settings {len(settings)}")
    lines += [f"{key} {value:.17g}" for key, value in sorted(settings.items())]
    if calls is not None:
        lines.append(f"calls {len(calls)}")
        lines.extend(calls)
    path = folder / f"{name}.txt"
    content = "\n".join(lines) + "\n"
    if path.exists():
        if path.read_bytes() != content.encode():
            raise ValueError(f"Existing case differs: {path.name}")
    else:
        path.write_text(content)


def extra_cases(emit, analytic, problems):
    """Use a separate stream so the first freeze keeps its exact inputs."""
    rng = random.Random(0xC0FFEE + 1)
    variants = {
        "scaling_zero": {"scaling": 0},
        "scaling_one": {"scaling": 1},
        "scaling_twenty": {"scaling": 20},
        "scaled_termination": {"scaled_termination": 1},
        "termination_zero": {"check_termination": 0, "max_iter": 150},
        "termination_one": {"check_termination": 1},
        "termination_seven": {"check_termination": 7},
        "polish_zero": {"polishing": 1, "polish_refine_iter": 0},
        "polish_five": {"polishing": 1, "polish_refine_iter": 5},
        "sigma": {"sigma": 0.01},
        "alpha_one": {"alpha": 1.0},
        "alpha_high": {"alpha": 1.9},
        "rho_tiny": {"rho": 1e-9},
        "rho_huge": {"rho": 1e9},
        "rho_scalar": {"rho_is_vec": 0},
        "adaptive_interval": {"adaptive_rho_interval": 7},
        "adaptive_auto_interval": {"adaptive_rho_interval": 0},
        "adaptive_tolerance": {"adaptive_rho_tolerance": 1.0},
        "adaptive_fraction": {"adaptive_rho_fraction": 0.1},
        "adaptive_kkt": {"adaptive_rho": 3, "adaptive_rho_interval": 7},
        "prim_inf_small": {"eps_prim_inf": 1e-12},
        "prim_inf_large": {"eps_prim_inf": 0.1},
        "dual_inf_small": {"eps_dual_inf": 1e-12},
        "dual_inf_large": {"eps_dual_inf": 0.1},
        "delta": {"polishing": 1, "delta": 1e-3},
        "one_iteration": {"max_iter": 1},
        "cold": {"warm_starting": 0},
        "dualgap_off": {"check_dualgap": 0},
        "no_solution_allocation": {"allocate_solution": 0},
        "verbose": {"verbose": 1},
        "profiler": {"profiler_level": 2},
        "cg": {
            "cg_max_iter": 7,
            "cg_tol_reduction": 2,
            "cg_tol_fraction": 0.2,
            "cg_precond": 0,
        },
        "time_limit": {"time_limit": 1.0},
        "device": {"device": 1},
        "direct": {"linsys_solver": 1},
        "abs_zero": {"eps_abs": 0.0},
        "rel_zero": {"eps_rel": 0.0},
    }
    for name, settings in variants.items():
        problem = random_qp(rng, 5, 0.3)
        if name.startswith("prim_inf"):
            problem = problems["primal_infeasible"]
        if name.startswith("dual_inf"):
            problem = problems["dual_infeasible"]
        emit(f"extra_settings__{name}", problem, settings)
    shapes = {
        "zero_diagonal": simple(
            [(0, 0, 0.0), (1, 1, 1.0)],
            [1.0, -1.0],
            [(0, 0, 1.0), (1, 1, 1.0)],
            [0.0, -1.0],
            [1.0, 1.0],
        ),
        "diagonal_box": simple(
            [(i, i, i + 1.0) for i in range(8)],
            [1.0] * 8,
            [(i, i, 1.0) for i in range(8)],
            [-1.0] * 8,
            [1.0] * 8,
        ),
        "dense_row": simple(
            [(i, i, 1.0) for i in range(8)],
            [-1.0] * 8,
            [(0, i, 1.0) for i in range(8)],
            [1.0],
            [1.0],
        ),
        "free_variable": simple([(0, 0, 1.0)], [-1.0], [(0, 0, 1.0)], [-INF], [INF]),
        "empty_A": simple([(0, 0, 1.0)], [-1.0], [], [], []),
        "equality": random_qp(rng, 10, 0.3, equality=True),
        "duplicate_rows": simple(
            [(0, 0, 1.0)], [1.0], [(0, 0, 1.0), (1, 0, 1.0)], [1.0, 1.0], [INF, INF]
        ),
        "n300_d30": random_qp(rng, 300, 0.3),
    }
    for name, problem in shapes.items():
        emit(f"extra_shape__{name}", problem, {"polishing": 1})
    emit(
        "analytic_update_q",
        analytic,
        {"eps_abs": 1e-8, "eps_rel": 1e-8},
        ["update_data_vec q 3"],
    )
    # Each API is used after a solved problem and an infeasible problem.
    for family in ("one_variable", "primal_infeasible"):
        problem = problems[family]
        m = problem[1]
        calls = {
            "q": ["update_data_vec q 3"],
            "l": ["update_data_vec l " + ("1" if m == 1 else "0 -1")],
            "u": ["update_data_vec u " + " ".join(["2"] * m)],
            "P": ["update_data_mat P 1 0 0 2"],
            "A": [
                "update_data_mat A "
                + str(m)
                + " "
                + " ".join(f"{i} 0 2" for i in range(m))
            ],
            "rho": ["update_rho 0.7"],
            "settings": [
                "update_settings 4 alpha 1.9 polishing 1 polish_refine_iter 5 check_termination 7"
            ],
            "warm_x": ["warm_start x 1"],
            "warm_y": ["warm_start y " + " ".join(["-2"] * m)],
            "warm_xy": ["warm_start xy 1 " + " ".join(["-2"] * m)],
            "cold": ["cold_start"],
        }
        for scaling, rho_is_vec in ((0, 0), (10, 1)):
            for name, sequence in calls.items():
                emit(
                    f"extra_calls__{family}_{scaling}_{name}",
                    problem,
                    {"scaling": scaling, "rho_is_vec": rho_is_vec, "warm_starting": 0},
                    sequence,
                )
    emit(
        "extra_calls__empty_A",
        shapes["empty_A"],
        {},
        ["update_data_mat A 0", "update_data_vec l", "warm_start xy 1", "cold_start"],
    )
    emit(
        "extra_calls__recover_limit",
        analytic,
        {"max_iter": 1},
        ["update_settings 2 max_iter 4000 eps_abs 1e-8", "cold_start"],
    )
    bad_settings = {
        "linsys_solver": 0,
        "allocate_solution": 2,
        "verbose": 2,
        "profiler_level": 3,
        "warm_starting": 2,
        "scaling": -1,
        "polishing": 2,
        "rho": 0,
        "rho_is_vec": 2,
        "sigma": 0,
        "alpha": 2,
        "cg_max_iter": 0,
        "cg_tol_reduction": 0,
        "cg_tol_fraction": 1,
        "adaptive_rho": 4,
        "adaptive_rho_interval": -1,
        "adaptive_rho_fraction": 0,
        "adaptive_rho_tolerance": 0.9,
        "max_iter": 0,
        "eps_abs": -1,
        "eps_rel": -1,
        "eps_prim_inf": 0,
        "eps_dual_inf": 0,
        "scaled_termination": 2,
        "check_termination": -1,
        "check_dualgap": 2,
        "time_limit": 0,
        "delta": 0,
        "polish_refine_iter": -1,
    }
    for name, value in bad_settings.items():
        emit(f"error__setting_{name}", analytic, {name: value})
    emit("error__zero_tolerances", analytic, {"eps_abs": 0, "eps_rel": 0})
    emit("error__adaptive_time", analytic, {"adaptive_rho": 2})
    emit(
        "error__bad_bounds",
        simple([(0, 0, 1.0)], [1.0], [(0, 0, 1.0)], [2.0], [1.0]),
        {},
    )
    emit(
        "error__nonconvex_setup",
        simple([(0, 0, -1.0)], [1.0], [], [], []),
        {"scaling": 0},
    )
    for family in ("one_variable", "primal_infeasible"):
        problem = problems[family]
        m = problem[1]
        for name, sequence in {
            "matrix": [
                "update_data_mat P 1 0 0 -1",
                "update_data_mat P 1 0 0 1",
            ],
            "rho": ["update_rho 0"],
            "settings": ["update_settings 1 alpha 2"],
            "lower": ["update_data_vec l " + " ".join([f"{2 * INF:.17g}"] * m)],
            "upper": ["update_data_vec u " + " ".join(["0"] * m)],
        }.items():
            emit(f"error__update_{family}_{name}", problem, {}, sequence)


def generate(folder):
    rng = random.Random(0xC0FFEE)
    folder.mkdir(parents=True, exist_ok=True)
    problems = {}
    for n in (5, 20, 100):
        for density in (0.05, 0.30):
            problems[f"sparse_n{n}_d{int(density * 100):02d}"] = random_qp(
                rng, n, density
            )
    problems["lp"] = random_qp(rng, 5, 0.30, lp=True)
    problems["equality"] = random_qp(rng, 5, 0.30, equality=True)
    problems["primal_infeasible"] = simple(
        [(0, 0, 1.0)], [0.0], [(0, 0, 1.0), (1, 0, 1.0)], [1.0, -INF], [INF, 0.0]
    )
    problems["dual_infeasible"] = simple([], [-1.0], [(0, 0, 1.0)], [0.0], [INF])
    problems["redundant"] = simple(
        [(0, 0, 1.0)],
        [1.0],
        [(0, 0, 1.0), (1, 0, 2.0), (2, 0, 1.0)],
        [1.0, 2.0, 1.0],
        [INF, INF, INF],
    )
    analytic = simple([(0, 0, 1.0)], [1.0], [(0, 0, 1.0)], [1.0], [INF])
    problems["one_variable"] = analytic
    problems["infinite_bounds"] = simple(
        [(0, 0, 1.0), (1, 1, 2.0)],
        [-1.0, 2.0],
        [(0, 0, 1.0), (1, 1, 1.0)],
        [-INF, -INF],
        [INF, 0.0],
    )
    problems["zero_equality"] = simple(
        [(0, 0, 1.0)], [-0.0], [(0, 0, 1.0)], [0.0], [0.0]
    )
    problems["unconstrained"] = simple([(0, 0, 1.0)], [-1.0], [], [], [])
    variants = {
        "defaults": {},
        "rho_small": {"rho": 0.01},
        "rho_large": {"rho": 10.0},
        "sigma": {"sigma": 1e-4},
        "alpha_one": {"alpha": 1.0},
        "alpha_high": {"alpha": 1.8},
        "adaptive_off": {"adaptive_rho": 0},
        "adaptive_on": {"adaptive_rho": 1},
        "scaling_off": {"scaling": 0},
        "scaling_on": {"scaling": 10},
        "polish": {"polishing": 1},
        "eps_loose": {"eps_abs": 1e-3, "eps_rel": 1e-3},
        "eps_tight": {"eps_abs": 1e-8, "eps_rel": 1e-8},
        "iter_limit": {"max_iter": 5},
        "warm": {"warm_start_previous": 1},
        "check_one": {"check_termination": 1},
        "check_25": {"check_termination": 25},
    }
    pending = {}

    def emit(name, problem, settings, calls=None):
        pending[name] = problem, settings, calls

    for family, problem in problems.items():
        for variant, settings in variants.items():
            if variant == "warm" and family in ("primal_infeasible", "dual_infeasible"):
                continue
            emit(f"{family}__{variant}", problem, settings)
    emit("analytic_lower", analytic, {"eps_abs": 1e-8, "eps_rel": 1e-8})
    # Branch probes use fixed data. The checker requires the stated statuses.
    emit(
        "nonconvex",
        simple([(0, 0, -0.01)], [1.0], [], [], []),
        {"sigma": 1.0, "scaling": 0, "max_iter": 10000},
    )
    probe_settings = {
        "check_termination": 0,
        "adaptive_rho": 0,
        "eps_abs": 1e-8,
        "eps_rel": 1e-8,
        "eps_prim_inf": 1e-8,
        "eps_dual_inf": 1e-8,
    }
    emit("solved_inaccurate", analytic, dict(probe_settings, max_iter=105))
    emit(
        "primal_infeasible_inaccurate",
        problems["primal_infeasible"],
        dict(probe_settings, max_iter=55),
    )
    emit(
        "dual_infeasible_inaccurate",
        simple(
            [(0, 0, 1.0)],
            [-1.0, -1.0],
            [(0, 0, 1.0), (1, 1, 1.0)],
            [0.0, 0.0],
            [1.0, INF],
        ),
        dict(probe_settings, max_iter=55),
    )
    emit(
        "subnormal_linear_term",
        simple([(0, 0, 1.0), (1, 1, 1.0)], [5e-324, -5e-324], [], [], []),
        {},
    )
    emit(
        "mixed_scales",
        simple(
            [(0, 0, 1e-12), (1, 1, 1e12)],
            [1e-12, -1e12],
            [(0, 0, 1.0), (1, 1, 1.0)],
            [-2.0, -2.0],
            [2.0, 2.0],
        ),
        {},
    )
    extra_cases(emit, analytic, problems)
    # Refuse unknown files before any case is written.
    if any(path.stem not in pending for path in folder.glob("*.txt")):
        raise SystemExit("Output folder has unlisted case files.")
    for name, (problem, settings, calls) in pending.items():
        write_case(folder, name, problem, settings, calls)
    return len(pending)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "reference/corpus")
    args = parser.parse_args()
    print(f"Wrote {generate(args.output.resolve())} cases")


if __name__ == "__main__":
    main()
