// SPDX-License-Identifier: Apache-2.0
//! Check algebraic properties of the kernels.
#![expect(
    clippy::unwrap_used,
    reason = "Tests construct valid matrices and compare exact outputs"
)]
#![expect(
    clippy::indexing_slicing,
    reason = "Tests index generated matrices by known sizes"
)]
#![expect(
    clippy::arithmetic_side_effects,
    reason = "Tests form integer index patterns for generated matrices"
)]
use osqp::qdldl;
use osqp::{CscMatrix, Error, Triangle};
use osqp::{csc_math, vector};
use proptest::prelude::*;

proptest! {
    #![proptest_config(ProptestConfig {
        rng_seed: proptest::test_runner::RngSeed::Fixed(0x00C0_FFEE + 5),
        failure_persistence: None,
        .. ProptestConfig::default()
    })]

    #[test]
    fn amd_output_is_a_permutation(
        n in 0_usize..40,
        edges in prop::collection::btree_set((0_usize..40, 0_usize..40), 0..400),
        dense in prop_oneof![Just(-1.0),Just(0.0),Just(2.0),Just(10.0)],
        aggressive in any::<bool>(),
    ) {
        let mut entries: Vec<_> = edges.into_iter().filter(|&(i,j)| i < n && j < n).map(|(i,j)| (i,j,1.0)).collect();
        entries.sort_by_key(|&(i,j,_)| (j,i));
        let a = CscMatrix::from_triplets(n,n,&entries,Triangle::Full).unwrap();
        let control = osqp::amd::AmdControl::new(dense,aggressive).unwrap();
        let r = osqp::amd::order(&a,control).unwrap();
        let mut sorted = r.p.clone(); sorted.sort_unstable();
        prop_assert_eq!(sorted,(0..i64::try_from(n).unwrap()).collect::<Vec<_>>());
    }

    #[test]
    fn amd_diagonal_has_zero_fill(n in 0_usize..100) {
        let entries: Vec<_> = (0..n).map(|i| (i,i,1.0)).collect();
        let a = CscMatrix::from_triplets(n,n,&entries,Triangle::Full).unwrap();
        let r = osqp::amd::order(&a,osqp::amd::AmdControl::default()).unwrap();
        let mut p = r.p; p.sort_unstable();
        prop_assert_eq!(p,(0..i64::try_from(n).unwrap()).collect::<Vec<_>>());
        if n > 0 {
            prop_assert_eq!(r.info[9].to_bits(),0.0_f64.to_bits());
            prop_assert_eq!(r.info[10].to_bits(),0.0_f64.to_bits());
        }
    }

    #[test]
    fn amd_postorder_children_precede_parents(
        n in 0_usize..100,
        keys in prop::collection::vec(any::<usize>(),100),
        sizes in prop::collection::vec(0_i64..1000,100),
    ) {
        // Each edge points to a larger node, so every generated input is
        // a forest. Several roots and equal front sizes exercise ties.
        let parent: Vec<_> = (0..n).map(|i| {
            let offset = keys[i] % (n-i);
            if offset == 0 { -1 } else { i64::try_from(i+offset).unwrap() }
        }).collect();
        let r = osqp::amd::postorder(&parent,&vec![1;n],&sizes[..n]).unwrap();
        let mut sorted = r.order.clone(); sorted.sort_unstable();
        prop_assert_eq!(sorted,(0..i64::try_from(n).unwrap()).collect::<Vec<_>>());
        for (i,&p) in parent.iter().enumerate() {
            if p >= 0 { prop_assert!(r.order[i] < r.order[usize::try_from(p).unwrap()]); }
        }
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        rng_seed: proptest::test_runner::RngSeed::Fixed(0x00C0_FFEE + 3),
        .. ProptestConfig::default()
    })]
    #[test]
    fn qdldl_reconstruction(
        n in 1_usize..13,
        raw in prop::collection::vec(-16_i32..17, 144),
    ) {
        let mut entries = Vec::new();
        let mut dense = vec![vec![0.0; n]; n];
        for col in 0..n {
            for row in 0..=col {
                // Strict diagonal dominance limits element growth. Each
                // signed diagonal block is definite; the cross block is free.
                let value = if row == col {
                    let diagonal = f64::from(u32::try_from(n + 1).unwrap());
                    if col < n.div_ceil(2) { diagonal } else { -diagonal }
                } else { f64::from(raw[row * 12 + col]) / 32.0 };
                entries.push((row, col, value));
                dense[row][col] = value;
                dense[col][row] = value;
            }
        }
        let a = CscMatrix::from_triplets(n, n, &entries, Triangle::Upper).unwrap();
        let f = qdldl::factor(&a, &qdldl::etree(&a).unwrap()).unwrap();
        let mut lower = vec![vec![0.0; n]; n];
        for (col, pointers) in f.lp.windows(2).enumerate() {
            lower[col][col] = 1.0;
            for p in pointers[0]..pointers[1] { lower[f.li[p]][col] = f.lx[p]; }
        }
        for row in 0..n {
            for col in 0..n {
                let mut reconstructed = 0.0;
                let mut magnitude = 0.0;
                for (k, &pivot) in f.d.iter().enumerate() {
                    let term = (lower[row][k] * pivot) * lower[col][k];
                    reconstructed += term;
                    magnitude += term.abs();
                }
                // O(n) rounding in factor and reconstruction is scaled by
                // |L||D||L'|. 64 leaves room for both operations on this
                // bounded-growth family; this is a residual, not a parity rule.
                let bound = 64.0 * f64::from(u32::try_from(n).unwrap()) * f64::EPSILON
                    * (1.0 + dense[row][col].abs() + magnitude);
                prop_assert!((reconstructed - dense[row][col]).abs() <= bound);
            }
        }
    }

    #[test]
    fn qdldl_diagonal_quotient_bits(
        exponents in prop::collection::vec(-20_i32..21, 0..30),
        rhs in prop::collection::vec(-100_i32..101, 30),
    ) {
        let n = exponents.len();
        // A reciprocal multiply and a quotient agree bit for bit on these
        // powers of two, with no overflow or subnormal rounding. General
        // divisors need not agree: C uses a stored reciprocal multiply.
        let diagonal: Vec<_> = exponents.iter().enumerate().map(|(i, &e)| {
            // powi is not guaranteed exact (Miri adds an error on purpose), so
            // build 2^e from its bits: biased exponent, zero mantissa.
            let biased = u64::try_from(1023 + e).unwrap();
            let value = f64::from_bits(biased << 52);
            if i % 2 == 0 { value } else { -value }
        }).collect();
        let entries: Vec<_> = diagonal.iter().enumerate().map(|(i, &d)| (i, i, d)).collect();
        let a = CscMatrix::from_triplets(n, n, &entries, Triangle::Upper).unwrap();
        if n > 0 {
            let f = qdldl::factor(&a, &qdldl::etree(&a).unwrap()).unwrap();
            let mut x: Vec<_> = rhs[..n].iter().map(|&v| f64::from(v) / 16.0).collect();
            let original = x.clone();
            qdldl::solve(&f.lp, &f.li, &f.lx, &f.dinv, &mut x).unwrap();
            for i in 0..n { prop_assert_eq!(x[i].to_bits(), (original[i] / diagonal[i]).to_bits()); }
        } else {
            qdldl::solve(&[0], &[], &[], &[], &mut []).unwrap();
        }
    }

    #[test]
    fn qdldl_parents_point_forward(
        n in 0_usize..40,
        raw in prop::collection::btree_map((0_usize..40, 0_usize..40), -10_i32..11, 0..200),
    ) {
        let mut entries: Vec<_> = raw.into_iter().filter_map(|((col,row), v)| {
            (row < col && col < n).then_some((row,col,f64::from(v)))
        }).collect();
        entries.extend((0..n).map(|i| (i,i,100.0)));
        entries.sort_by_key(|&(row,col,_)| (col,row));
        let a = CscMatrix::from_triplets(n, n, &entries, Triangle::Upper).unwrap();
        let s = qdldl::etree(&a).unwrap();
        for (i, parent) in s.parents().iter().enumerate() {
            prop_assert!(parent.is_none_or(|parent| parent > i && parent < n));
        }
    }
}

proptest! {
    #[test]
    fn dot_self_equals_squared_norm(a in prop::collection::vec(-1000_i32..1000, 0..100)) {
        let a: Vec<_> = a.into_iter().map(f64::from).collect();
        let dot = vector::dot_prod(&a, &a).unwrap();
        let mut square_sum: f64 = 0.0;
        for &v in &a { square_sum += v * v; }
        let norm = square_sum.sqrt();
        let squared_norm = norm * norm;
        prop_assert!(dot.to_bits().abs_diff(squared_norm.to_bits()) <= 1);
    }

    #[test]
    fn sparse_zero_alpha_and_transpose(
        rows in 0_usize..12, cols in 0_usize..12,
        raw in prop::collection::btree_map((0_usize..12, 0_usize..12), -100_f64..100.0, 0..70),
        x in prop::collection::vec(-100_f64..100.0, 12),
        initial in prop::collection::vec(-100_f64..100.0, 12),
        alpha in -2_f64..2.0, beta in -2_f64..2.0,
    ) {
        let entries: Vec<_> = raw.into_iter().filter_map(|((col,row), v)| (row < rows && col < cols).then_some((row,col,v))).collect();
        let a = CscMatrix::from_triplets(rows, cols, &entries, Triangle::Full).unwrap();
        let mut y = initial[..rows].to_vec();
        csc_math::csc_axpy(&a, a.values(), &x[..cols], &mut y, 0.0, 1.0).unwrap();
        prop_assert_eq!(y.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), initial[..rows].iter().map(|v| v.to_bits()).collect::<Vec<_>>());
        let mut transposed: Vec<_> = entries.iter().map(|&(r,c,v)| (c,r,v)).collect();
        transposed.sort_by_key(|&(r,c,_)| (c,r));
        let at = CscMatrix::from_triplets(cols, rows, &transposed, Triangle::Full).unwrap();
        let mut y1 = initial[..cols].to_vec(); let mut y2 = y1.clone();
        csc_math::csc_atxpy(&a, a.values(), &x[..rows], &mut y1, alpha, beta).unwrap();
        csc_math::csc_axpy(&at, at.values(), &x[..rows], &mut y2, alpha, beta).unwrap();
        prop_assert_eq!(y1.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), y2.iter().map(|v| v.to_bits()).collect::<Vec<_>>());
    }

    #[test]
    fn csc_round_trip_preserves_triplets(
        rows in 0_usize..25, cols in 0_usize..25,
        raw in prop::collection::btree_map((0_usize..25, 0_usize..25), any::<u64>(), 0..120),
        upper in any::<bool>(),
    ) {
        let rows = if upper { cols } else { rows };
        let entries: Vec<_> = raw.into_iter().filter_map(|((col, row), bits)| {
            let value = f64::from_bits(bits);
            (row < rows && col < cols && (!upper || row <= col) && value.is_finite()).then_some((row, col, value))
        }).collect();
        let triangle = if upper { Triangle::Upper } else { Triangle::Full };
        let matrix = CscMatrix::from_triplets(rows, cols, &entries, triangle).unwrap();
        let round_trip = matrix.to_triplets();
        prop_assert_eq!(entries.len(), round_trip.len());
        for (a, b) in entries.iter().zip(&round_trip) {
            prop_assert_eq!((a.0, a.1, a.2.to_bits()), (b.0, b.1, b.2.to_bits()));
        }
        let again = CscMatrix::from_triplets(rows, cols, &round_trip, triangle).unwrap();
        prop_assert_eq!(matrix.col_ptr(), again.col_ptr());
        prop_assert_eq!(matrix.row_idx(), again.row_idx());
    }

    #[test]
    fn invalid_csc_matrices_return_matching_errors(n in 2_usize..50, value in -1e20_f64..1e20) {
        for pointers in [vec![0], vec![1, 1, 2], vec![0, 2, 1], vec![0, 0, 0], vec![0, usize::MAX, 1]] {
            prop_assert!(matches!(CscMatrix::new(n, 2, pointers, vec![0], vec![value], Triangle::Full), Err(Error::ColumnPointers)));
        }
        prop_assert!(matches!(CscMatrix::new(n, 1, vec![0, 1], vec![n], vec![value], Triangle::Full), Err(Error::IndexRange)));
        for indices in [vec![1, 0], vec![0, 0]] {
            prop_assert!(matches!(CscMatrix::new(n, 1, vec![0, 2], indices, vec![value; 2], Triangle::Full), Err(Error::EntryOrder)));
        }
        prop_assert!(matches!(CscMatrix::from_triplets(n, n, &[(1, 0, value)], Triangle::Upper), Err(Error::LowerTriangle)));
        prop_assert!(matches!(CscMatrix::from_triplets(n, n, &[(0, 1, value), (0, 0, value)], Triangle::Full), Err(Error::EntryOrder)));
    }
}

#[test]
fn csc_numeric_edges_and_size_limits() {
    for value in [
        -0.0,
        0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        f64::MAX,
        -f64::MAX,
    ] {
        let matrix = CscMatrix::from_triplets(1, 1, &[(0, 0, value)], Triangle::Upper).unwrap();
        assert_eq!(matrix.to_triplets()[0].2.to_bits(), value.to_bits());
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(matches!(
            CscMatrix::from_triplets(1, 1, &[(0, 0, value)], Triangle::Full),
            Err(Error::NonFinite { .. })
        ));
    }
    assert!(matches!(
        CscMatrix::new(1, 1, vec![0, 0], vec![0], vec![], Triangle::Full),
        Err(Error::Shape { .. })
    ));
    assert!(matches!(
        CscMatrix::from_triplets(1, 2, &[], Triangle::Upper),
        Err(Error::Shape { .. })
    ));
    assert!(matches!(
        CscMatrix::from_triplets(0, usize::MAX, &[], Triangle::Full),
        Err(Error::ColumnPointers)
    ));
    assert!(matches!(
        CscMatrix::from_triplets(1, 1, &[(0, 1, 0.0)], Triangle::Full),
        Err(Error::IndexRange)
    ));
    assert_eq!(
        CscMatrix::from_triplets(0, 0, &[], Triangle::Full)
            .unwrap()
            .col_ptr(),
        &[0]
    );
}

proptest! {
    #![proptest_config(ProptestConfig {
        rng_seed: proptest::test_runner::RngSeed::Fixed(0x00C0_FFEE + 4),
        .. ProptestConfig::default()
    })]

    #[test]
    fn kkt_upper_sorted_and_maps_hold_source_values(
        n in 0_usize..20, m in 0_usize..20,
        raw in prop::collection::btree_map((0_usize..20, 0_usize..20), -1e100_f64..1e100, 0..120),
        sigma in -1e100_f64..1e100,
    ) {
        let p_entries: Vec<_> = raw.iter().filter_map(|(&(col,row),&v)|
            (row <= col && col < n).then_some((row,col,v))).collect();
        let a_entries: Vec<_> = raw.iter().filter_map(|(&(col,row),&v)|
            (row < m && col < n).then_some((row,col,v))).collect();
        let p = CscMatrix::from_triplets(n,n,&p_entries,Triangle::Upper).unwrap();
        let a = CscMatrix::from_triplets(m,n,&a_entries,Triangle::Full).unwrap();
        let k = osqp::kkt::form_kkt(&p,&a,sigma,None,1.0).unwrap();
        for (col, offsets) in k.pattern().col_ptr().windows(2).enumerate() {
            let rows = &k.pattern().row_idx()[offsets[0]..offsets[1]];
            prop_assert!(rows.iter().all(|&row| row <= col));
            prop_assert!(rows.windows(2).all(|w| w[0] < w[1]));
            prop_assert_eq!(rows.last(), Some(&col));
        }
        for ((&(row,col,value),&dest), kvalue) in p_entries.iter().zip(k.p_to_kkt()).zip(k.p_to_kkt().iter().map(|&d| k.values()[d])) {
            let expected = if row == col { value + sigma } else { value };
            prop_assert_eq!(kvalue.to_bits(),expected.to_bits());
            prop_assert_eq!(k.pattern().row_idx()[dest], row);
            prop_assert!((k.pattern().col_ptr()[col]..k.pattern().col_ptr()[col+1]).contains(&dest));
        }
        for (&(row,col,value),&dest) in a_entries.iter().zip(k.a_to_kkt()) {
            prop_assert_eq!(k.values()[dest].to_bits(),value.to_bits());
            prop_assert_eq!(k.pattern().row_idx()[dest],col);
            prop_assert!((k.pattern().col_ptr()[n+row]..k.pattern().col_ptr()[n+row+1]).contains(&dest));
        }
    }

    #[test]
    fn symperm_identity_is_upper_triangle_and_inverse_composes_to_identity(
        n in 0_usize..20,
        raw in prop::collection::btree_map((0_usize..20, 0_usize..20), -100_f64..100.0, 0..120),
        keys in prop::collection::vec(any::<u64>(),20),
    ) {
        let entries: Vec<_> = raw.into_iter().filter_map(|((col,row),v)|
            (row < n && col < n).then_some((row,col,v))).collect();
        let a = CscMatrix::from_triplets(n,n,&entries,Triangle::Full).unwrap();
        let s = osqp::csc_utils::csc_symperm(&a,None).unwrap();
        let upper: Vec<_> = entries.iter().filter(|&&(row,col,_)| row <= col).collect();
        prop_assert_eq!(&s.row_idx, &upper.iter().map(|v|v.0).collect::<Vec<_>>());
        prop_assert_eq!(s.values.iter().map(|v|v.to_bits()).collect::<Vec<_>>(),upper.iter().map(|v|v.2.to_bits()).collect::<Vec<_>>());
        let mut permutation: Vec<_> = (0..n).collect();
        permutation.sort_by_key(|&i| (keys[i],i));
        let inverse = osqp::csc_utils::csc_pinv(Some(&permutation),n).unwrap().unwrap();
        for j in 0..n {
            prop_assert_eq!(inverse[permutation[j]],j);
            prop_assert_eq!(permutation[inverse[j]],j);
        }
        prop_assert_eq!(osqp::csc_utils::csc_pinv(Some(&inverse),n).unwrap(),Some(permutation));
    }
}

#[derive(Clone, Debug, PartialEq)]
struct FactorBits {
    l_values: Vec<u64>,
    d: Vec<u64>,
    dinv: Vec<u64>,
    l_col_ptr: Vec<usize>,
    l_row_idx: Vec<usize>,
}

fn linsys_factor_bits(solver: &osqp::linsys::LinSys) -> FactorBits {
    let state = solver.state();
    FactorBits {
        l_values: state.l_values.iter().map(|value| value.to_bits()).collect(),
        d: state.d.iter().map(|value| value.to_bits()).collect(),
        dinv: state.dinv.iter().map(|value| value.to_bits()).collect(),
        l_col_ptr: state.l_col_ptr.to_vec(),
        l_row_idx: state.l_row_idx.to_vec(),
    }
}

proptest! {
    #![proptest_config(ProptestConfig {
        rng_seed: proptest::test_runner::RngSeed::Fixed(0x00C0_FFEE + 6),
        failure_persistence: None,
        .. ProptestConfig::default()
    })]

    #[test]
    fn same_rho_and_same_matrix_leave_the_factor_unchanged(
        n in 1_usize..5,
        m in 0_usize..4,
        diag in prop::collection::vec(0.25_f64..4.0, 4),
        entries in prop::collection::vec(-1.0_f64..1.0, 4),
        sigma in 0.01_f64..2.0,
        rho in 0.1_f64..8.0,
    ) {
        let objective: Vec<_> = (0..n).map(|index| (index, index, diag[index])).collect();
        let constraint: Vec<_> = (0..n).filter(|_| m > 0).map(|col| (0, col, entries[col])).collect();
        let p = CscMatrix::from_triplets(n, n, &objective, Triangle::Upper).unwrap();
        let a = CscMatrix::from_triplets(m, n, &constraint, Triangle::Full).unwrap();
        let mut solver = osqp::linsys::LinSys::new(&p, &a, None, sigma, rho, false).unwrap();
        let before = linsys_factor_bits(&solver);
        prop_assert_eq!(solver.update_rho_vec(None, rho).unwrap(), 0);
        prop_assert_eq!(linsys_factor_bits(&solver), before.clone());
        let p_values = p.values().to_vec();
        let a_values = a.values().to_vec();
        prop_assert_eq!(solver.update_matrices(
            osqp::linsys::MatrixUpdate::new(&p_values, None, p_values.len()),
            osqp::linsys::MatrixUpdate::new(&a_values, None, a_values.len()),
        ).unwrap(), 0);
        prop_assert_eq!(linsys_factor_bits(&solver), before);
    }
}

#[test]
fn hand_solution_residual_matches_the_right_hand_side() {
    let objective = CscMatrix::from_triplets(1, 1, &[(0, 0, 2.0)], Triangle::Upper).unwrap();
    let constraint = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full).unwrap();
    let mut solver =
        osqp::linsys::LinSys::new(&objective, &constraint, Some(&[4.0]), 1.0, 4.0, false).unwrap();
    let kkt = osqp::kkt::form_kkt(&objective, &constraint, 1.0, Some(&[0.25]), 0.25).unwrap();
    let mut rhs = [3.0, 1.0];
    assert_eq!(solver.solve(&mut rhs, 0).unwrap(), 0);
    let x = solver.state().sol.to_vec();
    let mut y = vec![0.0; x.len()];
    let pattern = kkt.pattern();
    for col in 0..x.len() {
        for index in pattern.col_ptr()[col]..pattern.col_ptr()[col + 1] {
            let row = pattern.row_idx()[index];
            y[row] += kkt.values()[index] * x[col];
            if row != col {
                y[col] += kkt.values()[index] * x[row];
            }
        }
    }
    for index in 0..y.len() {
        y[index] -= [3.0, 1.0][index];
    }
    assert_eq!(
        y.iter().map(|value| value.to_bits()).collect::<Vec<_>>(),
        vec![0.0_f64.to_bits(), 0.0_f64.to_bits()]
    );
    let third: f64 = 1.0 / 3.0;
    let pivot: f64 = -0.25 - (1.0 * (1.0 * third));
    assert_eq!(solver.state().d[1].to_bits(), pivot.to_bits());
}
