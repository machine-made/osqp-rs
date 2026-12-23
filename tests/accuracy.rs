// SPDX-License-Identifier: Apache-2.0
//! Measure the answers of the C library, right and wrong ones, on the original problems.
#![expect(
    clippy::indexing_slicing,
    clippy::unwrap_used,
    reason = "Tests use known-valid cases and fixed places"
)]
use osqp::{Accuracy, Error, Problem, read_case};
use serde_json::Value;
use std::{fs, path::Path};

const NONE: f64 = f64::INFINITY;

fn numbers(value: &Value) -> Vec<f64> {
    let entries = value.as_array().unwrap();
    entries
        .iter()
        .map(|entry| entry.as_f64().unwrap())
        .collect()
}

/// True when two results of the same sum differ by rounding only.
fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * a.abs().max(1.0)
}

#[test]
fn every_solved_answer_of_c_is_within_its_tolerances_and_no_unfinished_one() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("reference");
    let (mut solved, mut unfinished) = (0, 0);
    for entry in fs::read_dir(root.join("corpus")).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_stem().unwrap().to_str().unwrap();
        let golden = fs::read_to_string(root.join(format!("golden/O2/{name}.json"))).unwrap();
        let golden: Value = serde_json::from_str(&golden).unwrap();
        // Cases with updates and rejected cases have no status at the top.
        let expected = match golden["status"].as_str() {
            Some("solved") => true,
            Some("maximum iterations reached") => false,
            _ => continue,
        };
        let case = read_case(&path).unwrap();
        let settings = &case.settings;
        let problem = case.problem().unwrap();
        let accuracy = problem
            .measure(&numbers(&golden["x"]), &numbers(&golden["y"]))
            .unwrap();
        assert_eq!(
            accuracy.within(settings.eps_abs, settings.eps_rel),
            expected,
            "{name}: {accuracy:?}"
        );
        // C measures in the units of the problem too, unless it checks the scaled problem.
        let reported = |field: &str| golden[field].as_f64().unwrap();
        assert!(near(accuracy.objective, reported("obj_val")), "{name}");
        if settings.scaled_termination == 0 {
            assert!(near(accuracy.dual, reported("dual_res")), "{name}");
            // The distance to the bounds is at most the distance to the iterate z in them.
            assert!(accuracy.primal <= reported("prim_res") + 1e-9, "{name}");
        }
        solved += usize::from(expected);
        unfinished += usize::from(!expected);
    }
    assert_eq!((solved, unfinished), (252, 14));
}

#[test]
fn both_wrong_solved_results_of_c_are_flagged() {
    // OSQP 1.0.0 in C reports "solved" for each of these answers. In the first, x overflowed.
    let overflow = Problem::from_entries(&[(0, 0, -0.5)], vec![1.0], &[], vec![-1.0], vec![1.0]);
    let answer = overflow.unwrap().measure(&[f64::NAN], &[0.0]).unwrap();
    assert!(!answer.within(1e-3, 1e-3), "{answer:?}");

    // In the second, ten iterations are too few, and C repeats the status of the solve before.
    let repeated = Problem::from_entries(
        &[(0, 0, 4.0), (1, 1, 2.0)],
        vec![1.0, 1.0],
        &[(0, 0, 1.0), (0, 1, 1.0)],
        vec![1.0],
        vec![1.0],
    )
    .unwrap();
    let x = [0.411_090_815_937_081_3, 0.822_181_631_874_162_3];
    let answer = repeated.measure(&x, &[-0.625_508_133_300_393_8]).unwrap();
    assert!(!answer.within(1e-3, 1e-3), "{answer:?}");
    assert!(near(answer.primal, 0.233_272_447_811_243_6));
    assert!(near(answer.dual, 2.018_855_130_447_931_4));
}

/// Two variables and three constraints. The numbers are small, so every sum is exact.
fn small() -> Problem {
    Problem::from_entries(
        &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
        vec![1.0, -3.0],
        &[(0, 0, 1.0), (0, 1, 1.0), (1, 0, 2.0), (2, 1, -1.0)],
        vec![-1.0, -NONE, 2.0],
        vec![4.0, 5.0, NONE],
    )
    .unwrap()
}

fn shown(accuracy: Accuracy) -> [f64; 5] {
    let Accuracy {
        objective,
        primal,
        dual,
        gap,
        stray,
        ..
    } = accuracy;
    [objective, primal, dual, gap, stray]
}

#[test]
fn each_error_is_the_one_from_the_formulas() {
    let x = [1.0, 3.0];
    let zero = [0.0; 3];
    let bits = |values: [f64; 5]| values.map(f64::to_bits);
    // Px = (7, 7), so x'Px = 28. Row 2 is 5 below its bound, and Px + q = (8, 4).
    let got = small().measure(&x, &zero).unwrap();
    assert_eq!(bits(shown(got)), bits([6.0, 5.0, 8.0, 20.0, 0.0]));
    // A'y = (2, 0.5 - 2). The missing bounds of rows 1 and 2 belong to -7 and 2.
    let got = small().measure(&x, &[0.5, -7.0, 2.0]).unwrap();
    assert_eq!(bits(shown(got)), bits([6.0, 5.0, 5.5, 22.0, 7.0]));
    // With the other signs, the bounds are -1, 5 and 2: support 0.5 + 35 - 4.
    let got = small().measure(&x, &[-0.5, 7.0, -2.0]).unwrap();
    assert_eq!(bits(shown(got)), bits([6.0, 5.0, 21.5, 51.5, 0.0]));
    // Row 1 is 16, and its upper bound is 5.
    let got = small().measure(&[8.0, -2.0], &zero).unwrap();
    assert_eq!(got.primal.to_bits(), 11.0_f64.to_bits());
}

#[test]
fn each_error_has_its_own_limit() {
    // Minimize 0.5 x^2 + q x with bounds on x. One error is not zero in each case, and
    // `size` is the largest term in its sum.
    let one = |q, lower, upper, x, y| {
        Problem::from_entries(
            &[(0, 0, 1.0)],
            vec![q],
            &[(0, 0, 1.0)],
            vec![lower],
            vec![upper],
        )
        .unwrap()
        .measure(&[x], &[y])
        .unwrap()
    };
    for (accuracy, errors, size) in [
        // Primal: x = 1 is 3 above the bound -2.
        (one(-1.0, -NONE, -2.0, 1.0, 0.0), [3.0, 0.0, 0.0, 0.0], 2.0),
        // Primal: the point is larger than the bound.
        (one(-4.0, -NONE, 1.0, 4.0, 0.0), [3.0, 0.0, 0.0, 0.0], 4.0),
        // Dual: x = 0 leaves the slope q, and then a slope of y too.
        (one(5.0, -NONE, NONE, 0.0, 0.0), [0.0, 5.0, 0.0, 0.0], 5.0),
        (one(1.0, -1.0, 0.0, 0.0, 6.0), [0.0, 7.0, 0.0, 0.0], 6.0),
        // Gap: y = -2 holds x at a lower bound of 0, but x is 1.
        (one(1.0, 0.0, NONE, 1.0, -2.0), [0.0, 0.0, 2.0, 0.0], 1.0),
        // Stray: y = 2 pushes against a missing upper bound.
        (one(-2.0, 0.0, NONE, 0.0, 2.0), [0.0, 0.0, 0.0, 2.0], 2.0),
    ] {
        let [_, found @ ..] = shown(accuracy);
        assert_eq!(found.map(f64::to_bits), errors.map(f64::to_bits));
        let error: f64 = errors.iter().sum();
        assert!(accuracy.within(error, 0.0));
        assert!(!accuracy.within(error.next_down(), 0.0));
        let relative = error / size;
        assert!(accuracy.within(0.0, relative), "{accuracy:?}");
        assert!(!accuracy.within(0.0, relative.next_down()), "{accuracy:?}");
        for bad in [f64::NAN, -1.0] {
            assert!(!accuracy.within(bad, 0.0) && !accuracy.within(0.0, bad));
        }
    }
}

#[test]
fn an_answer_that_is_not_finite_is_never_within() {
    // Variable 2 and row 1 have no entries, so a bad value there meets no matrix.
    let problem = Problem::from_entries(
        &[(0, 0, 1.0)],
        vec![0.0; 3],
        &[(0, 0, 1.0), (0, 1, 1.0)],
        vec![0.0, 0.0],
        vec![0.0, NONE],
    )
    .unwrap();
    let within = |x: &[f64], y: &[f64]| problem.measure(x, y).unwrap().within(f64::MAX, 1.0);
    assert!(within(&[0.0; 3], &[0.0; 2]));
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for place in 0..3 {
            let mut x = [0.0; 3];
            x[place] = bad;
            assert!(!within(&x, &[0.0; 2]), "x{place} {bad}");
        }
        for place in 0..2 {
            let mut y = [0.0; 2];
            y[place] = bad;
            assert!(!within(&[0.0; 3], &y), "y{place} {bad}");
        }
    }
    // Finite, but its square is not.
    assert!(!within(&[1e200, -1e200, 0.0], &[0.0; 2]));
}

#[test]
fn an_answer_of_a_wrong_length_is_rejected() {
    for (x, y) in [(1, 3), (3, 3), (2, 2), (2, 4)] {
        let measured = small().measure(&vec![0.0; x], &vec![0.0; y]);
        assert!(matches!(measured, Err(Error::Shape { .. })));
    }
}

#[test]
fn a_bound_counts_as_missing_from_the_size_the_solver_uses() {
    for (upper, stray) in [(1e26, 1.0), (1e26_f64.next_down(), 0.0)] {
        let problem =
            Problem::from_entries(&[], vec![0.0], &[(0, 0, 1.0)], vec![0.0], vec![upper]).unwrap();
        let accuracy = problem.measure(&[0.0], &[1.0]).unwrap();
        assert_eq!(accuracy.stray.to_bits(), f64::to_bits(stray), "{upper}");
    }
}
