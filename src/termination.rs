// SPDX-License-Identifier: Apache-2.0
use crate::{Info, SettingsValues, Status, csc_math, vector};
use crate::{
    admm::{DIVISION_TOLERANCE, Work},
    scaling::{Data, INFINITY, MIN_SCALING, Scaling, c_abs, c_max},
    solver::SolverError,
};

fn tolerance(absolute: f64, relative: f64, norm: f64) -> f64 {
    absolute + relative * norm
}

// osqp_api_constants.h casts the integer OSQP_NAN macro to double.
pub(crate) const NAN_SENTINEL: f64 = 2_143_289_344.0;

fn primal_tolerance(
    work: &Work,
    scaling: &Scaling,
    unscale: bool,
    absolute: f64,
    relative: f64,
) -> Result<f64, SolverError> {
    let norm = if unscale {
        c_max(
            vector::scaled_norm_inf(&scaling.constraints_inv, &work.z)?,
            vector::scaled_norm_inf(&scaling.constraints_inv, &work.ax)?,
        )
    } else {
        c_max(vector::norm_inf(&work.z), vector::norm_inf(&work.ax))
    };
    Ok(tolerance(absolute, relative, norm))
}

fn dual_tolerance(
    work: &Work,
    data: &Data,
    scaling: &Scaling,
    unscale: bool,
    absolute: f64,
    relative: f64,
) -> Result<f64, SolverError> {
    let norm = if unscale {
        let norm = c_max(
            vector::scaled_norm_inf(&scaling.diagonal_inv, &data.q)?,
            vector::scaled_norm_inf(&scaling.diagonal_inv, &work.aty)?,
        );
        c_max(
            norm,
            vector::scaled_norm_inf(&scaling.diagonal_inv, &work.px)?,
        ) * scaling.cost_inv
    } else {
        c_max(
            c_max(vector::norm_inf(&data.q), vector::norm_inf(&work.aty)),
            vector::norm_inf(&work.px),
        )
    };
    Ok(tolerance(absolute, relative, norm))
}

fn primal_infeasible(
    work: &mut Work,
    data: &Data,
    scaling: &Scaling,
    unscale: bool,
    epsilon: f64,
) -> Result<bool, SolverError> {
    vector::project_polar_reccone(
        &mut work.delta_y,
        &data.lower,
        &data.upper,
        INFINITY * MIN_SCALING,
    )?;
    let norm = if unscale {
        vector::ew_prod(
            &mut work.a_delta_x,
            Some(&scaling.constraints),
            &work.delta_y,
        )?;
        vector::norm_inf(&work.a_delta_x)
    } else {
        vector::norm_inf(&work.delta_y)
    };
    if norm > DIVISION_TOLERANCE {
        let mut support = vector::dot_prod_signed(&data.upper, &work.delta_y, 1)?;
        support += vector::dot_prod_signed(&data.lower, &work.delta_y, -1)?;
        if support < 0.0 {
            csc_math::matrix_atxpy(
                &data.a,
                &data.a_values,
                &work.delta_y,
                &mut work.at_delta_y,
                1.0,
                0.0,
            )?;
            if unscale {
                vector::ew_prod(&mut work.at_delta_y, None, &scaling.diagonal_inv)?;
            }
            return Ok(vector::norm_inf(&work.at_delta_y) < epsilon * norm);
        }
    }
    Ok(false)
}

fn dual_infeasible(
    work: &mut Work,
    data: &Data,
    scaling: &Scaling,
    unscale: bool,
    epsilon: f64,
) -> Result<bool, SolverError> {
    let (norm, cost) = if unscale {
        (
            vector::scaled_norm_inf(&scaling.diagonal, &work.delta_x)?,
            scaling.cost,
        )
    } else {
        (vector::norm_inf(&work.delta_x), 1.0)
    };
    if norm > DIVISION_TOLERANCE && vector::dot_prod(&data.q, &work.delta_x)? < 0.0 {
        csc_math::matrix_axpy(
            &data.p,
            &data.p_values,
            &work.delta_x,
            &mut work.p_delta_x,
            1.0,
            0.0,
        )?;
        if unscale {
            vector::ew_prod(&mut work.p_delta_x, None, &scaling.diagonal_inv)?;
        }
        if vector::norm_inf(&work.p_delta_x) < cost * epsilon * norm {
            csc_math::matrix_axpy(
                &data.a,
                &data.a_values,
                &work.delta_x,
                &mut work.a_delta_x,
                1.0,
                0.0,
            )?;
            if unscale {
                vector::ew_prod(&mut work.a_delta_x, None, &scaling.constraints_inv)?;
            }
            return Ok(vector::in_reccone(
                &work.a_delta_x,
                &data.lower,
                &data.upper,
                INFINITY * MIN_SCALING,
                epsilon * norm,
            )?);
        }
    }
    Ok(false)
}

pub(crate) fn check(
    work: &mut Work,
    data: &Data,
    scaling: &Scaling,
    settings: &SettingsValues,
    info: &mut Info,
    approximate: bool,
) -> Result<bool, SolverError> {
    if info.prim_res > INFINITY || info.dual_res > INFINITY {
        set_diverged(info);
        return Ok(true);
    }
    // Not in C: norms skip NaN, so C can report zero residuals and status solved for
    // an iterate that overflowed between checks. Finite certificates stay valid.
    let finite = |values: &[f64]| values.iter().all(|value| value.is_finite());
    let finite_iterate = finite(&work.x) && finite(&work.y);
    let factor = if approximate { 10.0 } else { 1.0 };
    let absolute = settings.eps_abs * factor;
    let relative = settings.eps_rel * factor;
    let unscale = settings.scaling != 0 && settings.scaled_termination == 0;
    let primal_ok = data.lower.is_empty()
        || info.prim_res < primal_tolerance(work, scaling, unscale, absolute, relative)?;
    let primal_inf = !primal_ok
        && primal_infeasible(work, data, scaling, unscale, settings.eps_prim_inf * factor)?;
    let dual_ok = info.dual_res < dual_tolerance(work, data, scaling, unscale, absolute, relative)?;
    let dual_inf =
        !dual_ok && dual_infeasible(work, data, scaling, unscale, settings.eps_dual_inf * factor)?;
    let mut cost_norm = c_max(
        c_max(c_abs(work.quadratic), c_abs(work.linear)),
        c_abs(work.support),
    );
    if unscale {
        cost_norm *= scaling.cost_inv;
    }
    let gap = if unscale {
        scaling.cost_inv * work.scaled_dual_gap
    } else {
        work.scaled_dual_gap
    };
    let gap_ok =
        settings.check_dualgap == 0 || c_abs(gap) < tolerance(absolute, relative, cost_norm);
    if primal_ok && dual_ok && gap_ok && finite_iterate {
        set_status(
            info,
            if approximate {
                Status::SolvedInaccurate
            } else {
                Status::Solved
            },
        );
    } else if primal_inf && finite(&work.delta_y) {
        set_status(
            info,
            if approximate {
                Status::PrimalInfeasibleInaccurate
            } else {
                Status::PrimalInfeasible
            },
        );
        if unscale {
            vector::ew_prod(&mut work.delta_y, None, &scaling.constraints)?;
        }
        info.obj_val = INFINITY;
    } else if dual_inf && finite(&work.delta_x) {
        set_status(
            info,
            if approximate {
                Status::DualInfeasibleInaccurate
            } else {
                Status::DualInfeasible
            },
        );
        if unscale {
            vector::ew_prod(&mut work.delta_x, None, &scaling.diagonal)?;
        }
        info.obj_val = -INFINITY;
    } else if approximate && !finite_iterate {
        // Only the last pass reports divergence, so the relaxed certificates come first.
        set_diverged(info);
    } else {
        return Ok(false);
    }
    Ok(true)
}

fn set_diverged(info: &mut Info) {
    set_status(info, Status::NonConvex);
    // Preserve C's finite sentinel on the divergence exit.
    info.obj_val = NAN_SENTINEL;
}

pub(crate) fn set_status(info: &mut Info, status: Status) {
    info.status_val = status;
    status.as_str().clone_into(&mut info.status);
}

pub(crate) fn has_solution(status: Status) -> bool {
    !matches!(
        status,
        Status::PrimalInfeasible
            | Status::PrimalInfeasibleInaccurate
            | Status::DualInfeasible
            | Status::DualInfeasibleInaccurate
            | Status::NonConvex
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CscMatrix, Problem, Settings, Triangle, setup};

    #[test]
    fn disabled_periodic_checks_run_to_the_iteration_limit() -> Result<(), SolverError> {
        // A convex problem with 5 variables and 7 constraints.
        let p = [
            (0, 0, 0.748_630_791_402_469_8),
            (0, 1, -0.091_243_208_424_622_05),
            (1, 1, 1.025_221_348_053_857_2),
            (2, 2, 0.931_397_879_485_957),
            (3, 3, 0.539_979_781_225_526_4),
            (1, 4, 0.184_090_809_183_704_02),
            (4, 4, 1.281_216_670_244_436),
        ];
        let a = [
            (0, 0, 1.0),
            (5, 0, 0.271_881_076_757_838_35),
            (1, 1, 1.0),
            (6, 1, -0.767_259_842_247_795_9),
            (2, 2, 1.0),
            (6, 2, 0.524_669_533_029_935_6),
            (3, 3, 1.0),
            (4, 4, 1.0),
        ];
        let problem = Problem::new(
            CscMatrix::from_triplets(5, 5, &p, Triangle::Upper)?,
            vec![
                -0.664_882_139_031_312_2,
                -0.984_795_058_235_221_2,
                1.372_248_714_202_203,
                -0.061_453_275_747_578_306,
                1.836_066_351_834_526_2,
            ],
            CscMatrix::from_triplets(7, 5, &a, Triangle::Full)?,
            vec![
                -1.651_874_845_531_644_8,
                -0.737_478_279_871_079_2,
                -1.002_741_336_227_708,
                -1.224_176_531_790_56,
                -0.471_917_628_530_347_24,
                -1.174_663_743_521_701_8,
                -0.588_844_555_026_981_4,
            ],
            vec![
                0.421_244_855_782_361_5,
                0.818_390_506_732_771_5,
                0.835_924_928_239_330_8,
                -0.192_522_966_297_334_56,
                1.305_011_288_591_448,
                1.016_533_290_574_235_5,
                1.242_176_808_967_840_9,
            ],
        )?;
        let settings = Settings::new(crate::SettingsValues {
            check_termination: 0,
            max_iter: 150,
            verbose: 0,
            ..crate::SettingsValues::default()
        })?;
        let max_iter = settings.values().max_iter;
        let mut solver = setup(problem, settings)?;
        let info = solver.solve()?;
        assert_eq!(info.iter, max_iter);
        // C still performs its final termination check when periodic checks are disabled.
        assert_eq!(info.status_val, Status::Solved);
        Ok(())
    }

    #[test]
    fn overflowed_iterates_are_not_a_solution() -> Result<(), SolverError> {
        // P is negative, and no periodic check stops the growth of x.
        // C OSQP 1.0.0 reports status 1 (solved) with x = NaN here.
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, -0.5)], Triangle::Upper)?,
            vec![1.0],
            CscMatrix::from_triplets(1, 1, &[], Triangle::Full)?,
            vec![-1.0],
            vec![1.0],
        )?;
        let settings = Settings::new(crate::SettingsValues {
            check_termination: 0,
            check_dualgap: 0,
            scaling: 0,
            sigma: 1.0,
            ..crate::SettingsValues::default()
        })?;
        let mut solver = setup(problem, settings)?;
        let info = solver.solve()?;
        assert_eq!(info.status_val, Status::NonConvex);
        assert_eq!(info.obj_val.to_bits(), NAN_SENTINEL.to_bits());
        assert_eq!(solver.get_solution()?, crate::Solution::default());
        Ok(())
    }

    #[test]
    fn overflowed_iterates_keep_a_finite_relaxed_certificate() -> Result<(), SolverError> {
        // x overflows, but the relaxed pass finds a finite certificate, as in C.
        let problem = Problem::new(
            CscMatrix::from_triplets(
                3,
                3,
                &[
                    (0, 0, -0.000_660_982_629_090_399_5),
                    (1, 1, 1.000_589_923_017_071_8),
                    (1, 2, 0.151_403_390_917_663_3),
                    (2, 2, 1.000_256_944_361_383_6),
                ],
                Triangle::Upper,
            )?,
            vec![
                0.000_322_301_318_771_131_44,
                0.000_188_708_185_788_339_27,
                -0.000_185_123_051_858_591_35,
            ],
            CscMatrix::from_triplets(
                1,
                3,
                &[(0, 2, -0.000_475_741_801_152_215_87)],
                Triangle::Full,
            )?,
            vec![1.903_017_882_191_143_4],
            vec![1e30],
        )?;
        let settings = Settings::new(crate::SettingsValues {
            check_termination: 0,
            check_dualgap: 0,
            scaling: 0,
            sigma: 0.001,
            rho: 1.0,
            alpha: 1.6,
            polishing: 1,
            max_iter: 4000,
            adaptive_rho: 0,
            ..crate::SettingsValues::default()
        })?;
        let mut solver = setup(problem, settings)?;
        let info = solver.solve()?;
        assert_eq!(info.status_val, Status::PrimalInfeasibleInaccurate);
        let certificate = solver.get_solution()?.prim_inf_cert;
        assert_eq!(certificate, Some(vec![-1.0]));
        Ok(())
    }

    #[test]
    fn duality_gap_strict_boundary() -> Result<(), SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![0.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![-1.0],
            vec![1.0],
        )?;
        let settings = Settings::new(crate::SettingsValues {
            scaling: 0,
            ..crate::SettingsValues::default()
        })?;
        let mut solver = setup(problem, settings)?;
        // All cost terms are zero, so the tolerance is eps_abs.
        let limit = solver.settings.eps_abs;
        for (gap, solved) in [
            (limit.next_down(), true),
            (limit, false),
            (limit.next_up(), false),
        ] {
            for gap in [gap, -gap] {
                set_status(&mut solver.info, Status::Unsolved);
                solver.info.prim_res = 0.0;
                solver.info.dual_res = 0.0;
                solver.work.scaled_dual_gap = gap;
                let stop = check(
                    &mut solver.work,
                    &solver.data,
                    &solver.scaling,
                    &solver.settings,
                    &mut solver.info,
                    false,
                )?;
                assert_eq!(stop, solved, "gap {gap:e}");
            }
        }
        Ok(())
    }

    #[test]
    fn residual_strict_boundary() -> Result<(), SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![0.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![-1.0],
            vec![1.0],
        )?;
        let mut solver = setup(problem, Settings::default())?;
        let epsilon = solver.settings.eps_abs;
        for (residual, solved) in [
            (
                f64::from_bits(
                    epsilon
                        .to_bits()
                        .checked_sub(1)
                        .ok_or(crate::Error::IndexCount)?,
                ),
                true,
            ),
            (epsilon, false),
            (
                f64::from_bits(
                    epsilon
                        .to_bits()
                        .checked_add(1)
                        .ok_or(crate::Error::IndexCount)?,
                ),
                false,
            ),
        ] {
            for primal in [true, false] {
                set_status(&mut solver.info, Status::Unsolved);
                solver.info.prim_res = if primal { residual } else { 0.0 };
                solver.info.dual_res = if primal { 0.0 } else { residual };
                assert_eq!(
                    check(
                        &mut solver.work,
                        &solver.data,
                        &solver.scaling,
                        &solver.settings,
                        &mut solver.info,
                        false
                    )?,
                    solved
                );
            }
        }
        Ok(())
    }

    #[test]
    fn one_residual_above_infinity_means_divergence() -> Result<(), SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?,
            vec![0.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![-1.0],
            vec![1.0],
        )?;
        let mut solver = setup(problem, Settings::default())?;
        for (residual, expected) in [
            (INFINITY, Status::Unsolved),
            (INFINITY.next_up(), Status::NonConvex),
            (f64::INFINITY, Status::NonConvex),
        ] {
            for primal in [true, false] {
                set_status(&mut solver.info, Status::Unsolved);
                solver.info.prim_res = if primal { residual } else { 0.0 };
                solver.info.dual_res = if primal { 0.0 } else { residual };
                let stop = check(
                    &mut solver.work,
                    &solver.data,
                    &solver.scaling,
                    &solver.settings,
                    &mut solver.info,
                    false,
                )?;
                assert_eq!(solver.info.status_val, expected);
                assert_eq!(stop, expected == Status::NonConvex);
            }
        }
        Ok(())
    }
}
