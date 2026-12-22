// SPDX-License-Identifier: Apache-2.0
use crate::{CscMatrix, Error, Solver, SolverError, csc_math, linsys::LinSys, vector};
use crate::{admm::Work, scaling::Data};

struct ActiveSet {
    flags: Vec<i64>,
    matrix: CscMatrix,
    values: Vec<f64>,
}

fn form_ared(data: &Data, work: &Work) -> Result<ActiveSet, SolverError> {
    let mut flags = vec![0; data.lower.len()];
    for ((((flag, &z), &y), &lower), &upper) in flags
        .iter_mut()
        .zip(&work.z)
        .zip(&work.y)
        .zip(&data.lower)
        .zip(&data.upper)
    {
        // polish.c treats an equality as lower active, even when its dual is zero.
        *flag = if z - lower < -y || lower.partial_cmp(&upper) == Some(std::cmp::Ordering::Equal) {
            -1
        } else {
            i64::from(upper - z < y)
        };
    }
    let (matrix, values) = csc_math::matrix_submatrix_byrows(&data.a, &data.a_values, &flags)?;
    Ok(ActiveSet {
        flags,
        matrix,
        values,
    })
}

fn form_rhs_red(data: &Data, active: &ActiveSet) -> Vec<f64> {
    let mut rhs: Vec<_> = data.q.iter().map(|q| -q).collect();
    for ((&flag, &lower), &upper) in active.flags.iter().zip(&data.lower).zip(&data.upper) {
        if flag == -1 {
            rhs.push(lower);
        } else if flag == 1 {
            rhs.push(upper);
        }
    }
    rhs
}

fn iterative_refinement(
    data: &Data,
    active: &ActiveSet,
    linsys: &mut LinSys,
    solution: &mut [f64],
    rhs: &[f64],
    iterations: i64,
) -> Result<(), SolverError> {
    if iterations > 0 {
        let mut correction = vec![0.0; rhs.len()];
        for _ in 0..iterations {
            vector::copy(&mut correction, rhs)?;
            let (top, bottom) = correction
                .split_at_mut_checked(data.q.len())
                .ok_or(Error::IndexRange)?;
            let (x, y) = solution
                .split_at_checked(data.q.len())
                .ok_or(Error::IndexRange)?;
            csc_math::matrix_axpy(&data.p, &data.p_values, x, top, -1.0, 1.0)?;
            csc_math::matrix_atxpy(&active.matrix, &active.values, y, top, -1.0, 1.0)?;
            csc_math::matrix_axpy(&active.matrix, &active.values, x, bottom, -1.0, 1.0)?;
            linsys.solve(&mut correction, 1)?;
            vector::plus(solution, None, &correction)?;
        }
    }
    Ok(())
}

fn get_ypol_from_yred(flags: &[i64], reduced: &[f64]) -> Result<Vec<f64>, SolverError> {
    let mut reduced = reduced.iter();
    flags
        .iter()
        .map(|&flag| {
            if flag == 0 {
                Ok(0.0)
            } else {
                reduced
                    .next()
                    .copied()
                    .ok_or_else(|| Error::IndexRange.into())
            }
        })
        .collect()
}

pub(crate) fn polish(solver: &mut Solver) -> Result<(), SolverError> {
    solver.info.status_polish = -1;
    let active = form_ared(&solver.data, &solver.work)?;
    if active.matrix.rows() == 0 {
        solver.info.status_polish = 2;
        return Ok(());
    }
    crate::csc::check_finite(&solver.data.p_values)?;
    crate::csc::check_finite(&active.values)?;
    // The pinned qdldl_interface.c uses sigma in both diagonal blocks, not delta.
    let mut linsys = LinSys::from_parts(
        (&solver.data.p, &solver.data.p_values),
        (&active.matrix, &active.values),
        None,
        solver.settings.sigma,
        solver.settings.rho,
        true,
    )
    .map_err(|source| {
        solver.info.status_polish = -2;
        Error::PolishLinearSystem { code: 4, source }
    })?;
    let rhs = form_rhs_red(&solver.data, &active);
    let mut solution = rhs.clone();
    linsys.warm_start(&solver.work.x);
    linsys.solve(&mut solution, 1)?;
    iterative_refinement(
        &solver.data,
        &active,
        &mut linsys,
        &mut solution,
        &rhs,
        solver.settings.polish_refine_iter,
    )?;
    let (primal, dual) = solution
        .split_at_checked(solver.data.q.len())
        .ok_or(Error::IndexRange)?;
    let mut x = primal.to_vec();
    let mut z = vec![0.0; solver.data.lower.len()];
    csc_math::matrix_axpy(&solver.data.a, &solver.data.a_values, &x, &mut z, 1.0, 0.0)?;
    let mut y = get_ypol_from_yred(&active.flags, dual)?;
    vector::plus(&mut y, None, &z)?;
    vector::ew_bound_vec(&mut z, &y, &solver.data.lower, &solver.data.upper)?;
    vector::minus(&mut y, None, &z)?;

    // Evaluate through the same kernels and scratch arrays as auxil.c:update_info.
    // Restore the ADMM iterate even when a checked kernel returns an error.
    let previous = solver.info.clone();
    std::mem::swap(&mut solver.work.x, &mut x);
    std::mem::swap(&mut solver.work.z, &mut z);
    std::mem::swap(&mut solver.work.y, &mut y);
    let evaluated = solver.update_info(previous.iter);
    std::mem::swap(&mut solver.work.x, &mut x);
    std::mem::swap(&mut solver.work.z, &mut z);
    std::mem::swap(&mut solver.work.y, &mut y);
    let polished = std::mem::replace(&mut solver.info, previous);
    evaluated?;
    let both_improved =
        polished.prim_res < solver.info.prim_res && polished.dual_res < solver.info.dual_res;
    let dual_already_small =
        polished.prim_res < solver.info.prim_res && solver.info.dual_res < 1e-10;
    let primal_already_small =
        polished.dual_res < solver.info.dual_res && solver.info.prim_res < 1e-10;
    if both_improved || dual_already_small || primal_already_small {
        solver.info.obj_val = polished.obj_val;
        solver.info.prim_res = polished.prim_res;
        solver.info.dual_res = polished.dual_res;
        solver.info.status_polish = 1;
        solver.work.x = x;
        solver.work.z = z;
        solver.work.y = y;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Problem, Settings, SettingsValues, Triangle, setup};

    #[test]
    fn active_rows_preserve_order_and_bound_side() -> Result<(), SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![1.0],
            CscMatrix::from_triplets(
                4,
                1,
                &[(0, 0, 1.0), (1, 0, 2.0), (2, 0, 3.0), (3, 0, 4.0)],
                Triangle::Full,
            )?,
            vec![1.0, -5.0, -5.0, 2.0],
            vec![5.0, 1.0, 5.0, 2.0],
        )?;
        let data = Data::new(&problem)?;
        let mut work = Work::new(&data, 0.1, true)?;
        work.z = vec![1.0, 1.0, 0.0, 2.0];
        work.y = vec![-2.0, 2.0, 0.0, 0.0];
        let active = form_ared(&data, &work)?;
        assert_eq!(active.flags, [-1, 1, 0, -1]);
        assert_eq!(active.matrix.rows(), 3);
        assert_eq!(active.matrix.col_ptr(), [0, 3]);
        assert_eq!(active.matrix.row_idx(), [0, 1, 2]);
        assert_eq!(active.values, [1.0, 2.0, 4.0]);
        assert_eq!(form_rhs_red(&data, &active), [-1.0, 1.0, 1.0, 2.0]);
        assert_eq!(
            get_ypol_from_yred(&active.flags, &[-2.0, 3.0, 4.0])?,
            [-2.0, 3.0, 0.0, 4.0]
        );
        Ok(())
    }

    #[test]
    fn no_active_constraint_returns_two() -> Result<(), SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![0.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![-1.0],
            vec![1.0],
        )?;
        let mut solver = setup(
            problem,
            Settings::new(SettingsValues {
                polishing: 1,
                ..SettingsValues::default()
            })?,
        )?;
        assert_eq!(solver.solve()?.status_polish, 2);
        Ok(())
    }

    #[test]
    fn failed_polish_keeps_the_solution_found_before_it() -> Result<(), SolverError> {
        // x0 has negative curvature and no active row, so the reduced KKT matrix has
        // one positive pivot instead of two. The C library (OSQP 1.0.0, gcc 13.3 -O2)
        // returns code 4 from osqp_solve, and osqp_get_solution then gives
        // x = (0, 0.99920764945091733) and y = (0, -1.9992077286856427).
        for allocate_solution in [0, 1] {
            let problem = Problem::new(
                CscMatrix::from_triplets(2, 2, &[(0, 0, -0.01), (1, 1, 1.0)], Triangle::Upper)?,
                vec![0.0, 1.0],
                CscMatrix::from_triplets(2, 2, &[(0, 0, 1.0), (1, 1, 1.0)], Triangle::Full)?,
                vec![-5.0, 1.0],
                vec![5.0, 1e30],
            )?;
            let mut solver = setup(
                problem,
                Settings::new(SettingsValues {
                    allocate_solution,
                    polishing: 1,
                    scaling: 0,
                    sigma: 1e-3,
                    ..SettingsValues::default()
                })?,
            )?;
            assert!(matches!(
                solver.solve(),
                Err(SolverError::Data(Error::PolishLinearSystem { code: 4, .. }))
            ));
            assert_eq!(solver.info().status_val, crate::Status::Solved);
            assert_eq!(solver.info().status_polish, -2);
            let solution = solver.get_solution()?;
            let bits = |values: Option<Vec<f64>>| {
                values.map(|values| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
            };
            let expected = |values: [f64; 2]| Some(values.map(f64::to_bits).to_vec());
            assert_eq!(bits(solution.x), expected([0.0, 0.999_207_649_450_917_3]));
            assert_eq!(bits(solution.y), expected([0.0, -1.999_207_728_685_642_7]));
        }
        Ok(())
    }

    #[test]
    fn analytic_polish_matches_closed_form() -> Result<(), Box<dyn std::error::Error>> {
        // minimize 0.5 x^2 + x subject to x >= 1: x = 1, y = -2
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![1.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![1.0],
            vec![1e30],
        )?;
        let settings = SettingsValues {
            eps_abs: 1e-8,
            eps_rel: 1e-8,
            polishing: 1,
            verbose: 0,
            ..SettingsValues::default()
        };
        let mut solver = setup(problem, Settings::new(settings)?)?;
        assert_eq!(solver.solve()?.status_polish, 1);
        let solution = solver.get_solution()?;
        let x = solution
            .x
            .as_ref()
            .and_then(|x| x.first())
            .ok_or("missing primal")?;
        let y = solution
            .y
            .as_ref()
            .and_then(|y| y.first())
            .ok_or("missing dual")?;
        assert!((x - 1.0).abs() < 1e-9);
        assert!((y + 2.0).abs() < 1e-9);
        Ok(())
    }
}
