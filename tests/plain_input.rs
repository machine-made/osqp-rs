// SPDX-License-Identifier: Apache-2.0
//! Compare the plain input with the strict input and check what it rejects.
#![expect(clippy::unwrap_used, reason = "Tests build known-valid problems")]
use osqp::{CscMatrix, Error, Problem, Settings, Status, Triangle, Triplet, read_case, setup};
use std::{fs, path::Path};

type Shown = (Vec<usize>, Vec<usize>, Vec<u64>);

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|value| value.to_bits()).collect()
}

fn matrix(a: &CscMatrix) -> Shown {
    (a.col_ptr().to_vec(), a.row_idx().to_vec(), bits(a.values()))
}

fn all_bits(problem: &Problem) -> (Shown, Shown, [Vec<u64>; 3]) {
    (
        matrix(problem.p()),
        matrix(problem.a()),
        [bits(problem.q()), bits(problem.l()), bits(problem.u())],
    )
}

/// Move the entries out of order. `turn` changes the order between cases.
fn mixed(entries: &[Triplet], turn: usize) -> Vec<Triplet> {
    let mut out: Vec<_> = entries.iter().rev().copied().collect();
    let length = out.len().max(1);
    out.rotate_left(turn.checked_rem(length).unwrap());
    let (odd, even): (Vec<_>, Vec<_>) = out.into_iter().partition(|entry| entry.0 % 2 == 1);
    odd.into_iter().chain(even).collect()
}

fn opened(bounds: &[f64], limit: f64) -> Vec<f64> {
    let open = f64::INFINITY.copysign(limit);
    let same = |bound: &f64| bound.to_bits() == limit.to_bits();
    bounds
        .iter()
        .map(|bound| if same(bound) { open } else { *bound })
        .collect()
}

#[test]
fn plain_input_gives_every_frozen_problem_bit_for_bit() {
    let corpus = Path::new(env!("CARGO_MANIFEST_DIR")).join("reference/corpus");
    let (mut read, mut built, mut open) = (0_usize, 0_usize, 0_usize);
    for (turn, entry) in fs::read_dir(corpus).unwrap().enumerate() {
        read += 1;
        let case = read_case(entry.unwrap().path()).unwrap();
        let lower = opened(&case.l, -1e30);
        let upper = opened(&case.u, 1e30);
        let infinite = |bounds: &[f64]| bounds.iter().any(|bound| bound.is_infinite());
        open += usize::from(infinite(&lower) || infinite(&upper));
        let p = case.p.to_triplets();
        let mirrored: Vec<_> = p.iter().map(|&(row, col, v)| (col, row, v)).collect();
        let below = mirrored.iter().filter(|entry| entry.0 != entry.1);
        let both: Vec<_> = p.iter().chain(below).copied().collect();
        let a = mixed(&case.a.to_triplets(), turn);
        for shape in [&p, &mirrored, &both] {
            let shape = mixed(shape, turn);
            let plain =
                Problem::from_entries(&shape, case.q.clone(), &a, lower.clone(), upper.clone());
            built += usize::from(plain.is_ok());
            // Rejected data gives the same error in both forms.
            let show = |problem: Result<Problem, Error>| {
                problem
                    .map(|problem| all_bits(&problem))
                    .map_err(|error| error.to_string())
            };
            assert_eq!(show(case.problem()), show(plain));
        }
    }
    println!("{read} cases, {built} equal problems, {open} cases with an open bound");
    assert!(built > 0 && open > 0);
}

#[test]
fn entries_at_one_place_add_in_the_given_order() {
    // 1e16 + 1 - 1e16 is 0 in this order and 1 in another.
    for (values, sum) in [([1e16, 1.0, -1e16], 0.0), ([1e16, -1e16, 1.0], 1.0)] {
        let [first, second, third] = values.map(|value| (1, 0, value));
        let entries = [first, (0, 1, 5.0), second, third];
        let a = CscMatrix::from_entries(2, 2, &entries, Triangle::Full).unwrap();
        assert_eq!(a.to_triplets(), [(1, 0, sum), (0, 1, 5.0)]);
    }
}

#[test]
fn one_signed_zero_keeps_its_sign() {
    for entries in [vec![(0, 1, -0.0)], vec![(1, 0, 0.0), (0, 1, -0.0)]] {
        let p = CscMatrix::from_entries(2, 2, &entries, Triangle::Upper).unwrap();
        assert_eq!(bits(p.values()), [(-0.0_f64).to_bits()]);
    }
}

#[test]
fn unclear_input_is_rejected() {
    let build = |entries: &[Triplet], triangle| CscMatrix::from_entries(2, 2, entries, triangle);
    let next = 1.0_f64.next_up();
    assert!(matches!(
        build(&[(1, 0, 1.0), (0, 1, next)], Triangle::Upper),
        Err(Error::Asymmetric { row: 0, col: 1 })
    ));
    // A matrix that is not symmetric is fine for A.
    assert!(build(&[(1, 0, 1.0), (0, 1, next)], Triangle::Full).is_ok());
    for outside in [(2, 0, 1.0), (0, 2, 1.0)] {
        for triangle in [Triangle::Full, Triangle::Upper] {
            assert!(matches!(
                build(&[outside], triangle),
                Err(Error::IndexRange)
            ));
        }
    }
    for entries in [
        vec![(0, 0, f64::NAN)],
        vec![(0, 0, f64::INFINITY)],
        vec![(0, 0, f64::MAX), (0, 0, f64::MAX)],
    ] {
        assert!(matches!(
            build(&entries, Triangle::Upper),
            Err(Error::NonFinite { .. })
        ));
    }
    // A finite partner in the other triangle must not hide a bad value.
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for entries in [[(0, 1, 1.0), (1, 0, bad)], [(0, 1, bad), (1, 0, 1.0)]] {
            assert!(matches!(
                build(&entries, Triangle::Upper),
                Err(Error::NonFinite { .. })
            ));
            assert!(matches!(
                Problem::from_entries(&entries, vec![0.0; 2], &[], vec![], vec![]),
                Err(Error::NonFinite { .. })
            ));
        }
    }
    assert!(matches!(
        CscMatrix::from_entries(1, 2, &[], Triangle::Upper),
        Err(Error::Shape { .. })
    ));
    let bounds = |lower, upper| {
        Problem::from_entries(&[], vec![1.0], &[(0, 0, 1.0)], vec![lower], vec![upper])
    };
    let infinity = f64::INFINITY;
    assert!(bounds(-infinity, infinity).is_ok());
    for (lower, upper) in [
        (infinity, infinity),
        (-infinity, -infinity),
        (f64::NAN, 1.0),
        (1.0, f64::NAN),
    ] {
        assert!(matches!(bounds(lower, upper), Err(Error::NonFinite { .. })));
    }
    assert!(matches!(bounds(2.0, 1.0), Err(Error::Bounds { .. })));
}

#[test]
fn bounds_can_open_and_close_between_solves() {
    // Minimize 0.5 x^2 + x. The free answer is x = -1.
    let infinity = f64::INFINITY;
    let mut problem = Problem::from_entries(
        &[(0, 0, 1.0)],
        vec![1.0],
        &[(0, 0, 1.0)],
        vec![1.0],
        vec![infinity],
    )
    .map(|problem| setup(problem, Settings::default()).unwrap())
    .unwrap();
    for (lower, upper, answer) in [
        (1.0, infinity, 1.0),
        (-infinity, infinity, -1.0),
        (-infinity, -3.0, -3.0),
    ] {
        problem.update_bounds(&[lower], &[upper]).unwrap();
        assert_eq!(problem.solve().unwrap().status_val, Status::Solved);
        let x = problem.get_solution().unwrap().x.unwrap();
        assert!(x.iter().all(|x| (x - answer).abs() < 1e-2), "{x:?}");
    }
    for (lower, upper) in [(infinity, infinity), (-infinity, -infinity), (2.0, 1.0)] {
        assert!(problem.update_bounds(&[lower], &[upper]).is_err());
    }
}
