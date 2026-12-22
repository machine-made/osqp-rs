// SPDX-License-Identifier: Apache-2.0
use crate::{SettingsValues, csc_math, linsys::LinSys, vector};

use crate::{
    scaling::{Data, INFINITY, MIN_SCALING, Scaling, c_max, c_min},
    solver::SolverError,
};

// auxil.c and osqp_api_constants.h, builtin double precision path.
pub(crate) const RHO_MIN: f64 = 1e-6;
pub(crate) const RHO_MAX: f64 = 1e6;
const RHO_EQUALITY_RATIO: f64 = 1e3;
const RHO_TOLERANCE: f64 = 1e-4;
pub(crate) const DIVISION_TOLERANCE: f64 = 1.0 / INFINITY;
const ZERO_DEADZONE: f64 = 1e-15;

pub(crate) struct Work {
    pub(crate) x: Vec<f64>,
    pub(crate) y: Vec<f64>,
    pub(crate) z: Vec<f64>,
    pub(crate) x_prev: Vec<f64>,
    pub(crate) z_prev: Vec<f64>,
    pub(crate) delta_x: Vec<f64>,
    pub(crate) delta_y: Vec<f64>,
    pub(crate) ax: Vec<f64>,
    pub(crate) px: Vec<f64>,
    pub(crate) aty: Vec<f64>,
    pub(crate) p_delta_x: Vec<f64>,
    pub(crate) a_delta_x: Vec<f64>,
    pub(crate) at_delta_y: Vec<f64>,
    pub(crate) scaled_prim_res: f64,
    pub(crate) scaled_dual_res: f64,
    pub(crate) scaled_dual_gap: f64,
    pub(crate) quadratic: f64,
    pub(crate) linear: f64,
    pub(crate) support: f64,
    rhs: Vec<f64>,
    rho: Vec<f64>,
    rho_inv: Vec<f64>,
    scalar_inv: f64,
    constraint_types: Vec<i64>,
}

impl Work {
    pub(crate) fn new(data: &Data, penalty: f64, vector_rho: bool) -> Result<Self, SolverError> {
        let variables = data.q.len();
        let constraints = data.lower.len();
        let wide = variables
            .checked_add(constraints)
            .ok_or(crate::Error::IndexCount)?;
        let mut work = Self {
            x: vec![0.0; variables],
            y: vec![0.0; constraints],
            z: vec![0.0; constraints],
            x_prev: vec![0.0; variables],
            z_prev: vec![0.0; constraints],
            delta_x: vec![0.0; variables],
            delta_y: vec![0.0; constraints],
            ax: vec![0.0; constraints],
            px: vec![0.0; variables],
            aty: vec![0.0; variables],
            p_delta_x: vec![0.0; variables],
            a_delta_x: vec![0.0; constraints],
            at_delta_y: vec![0.0; variables],
            scaled_prim_res: 0.0,
            scaled_dual_res: 0.0,
            scaled_dual_gap: 0.0,
            quadratic: 0.0,
            linear: 0.0,
            support: 0.0,
            rhs: vec![0.0; wide],
            rho: vec![0.0; constraints],
            rho_inv: vec![0.0; constraints],
            // osqp_setup uses the original input here, before clamping settings->rho.
            scalar_inv: 1.0 / penalty,
            constraint_types: vec![0; constraints],
        };
        vector::ew_bounds_type(
            &mut work.constraint_types,
            &data.lower,
            &data.upper,
            RHO_TOLERANCE,
            INFINITY * MIN_SCALING,
        )?;
        if vector_rho {
            work.set_penalty(c_min(c_max(penalty, RHO_MIN), RHO_MAX))?;
        }
        Ok(work)
    }

    pub(crate) fn rho(&self) -> &[f64] {
        &self.rho
    }

    fn set_penalty(&mut self, penalty: f64) -> Result<(), SolverError> {
        vector::set_scalar_conditional(
            &mut self.rho,
            &self.constraint_types,
            RHO_MIN,
            penalty,
            RHO_EQUALITY_RATIO * penalty,
        )?;
        vector::ew_reciprocal(&mut self.rho_inv, &self.rho)?;
        Ok(())
    }

    pub(crate) fn step(
        &mut self,
        data: &Data,
        settings: &SettingsValues,
        linsys: &mut LinSys,
        iteration: i64,
    ) -> Result<(), SolverError> {
        std::mem::swap(&mut self.x, &mut self.x_prev);
        std::mem::swap(&mut self.z, &mut self.z_prev);
        let variables = data.q.len();
        {
            let (primal, dual) = self
                .rhs
                .split_at_mut_checked(variables)
                .ok_or(crate::Error::IndexRange)?;
            vector::add_scaled(primal, settings.sigma, Some(&self.x_prev), -1.0, &data.q)?;
            if settings.rho_is_vec != 0 {
                vector::ew_prod(dual, Some(&self.rho_inv), &self.y)?;
                vector::add_scaled(dual, -1.0, None, 1.0, &self.z_prev)?;
            } else {
                vector::add_scaled(dual, 1.0, Some(&self.z_prev), -self.scalar_inv, &self.y)?;
            }
        }
        linsys.solve(&mut self.rhs, iteration)?;
        let (primal, dual) = self
            .rhs
            .split_at_checked(variables)
            .ok_or(crate::Error::IndexRange)?;
        vector::add_scaled(
            &mut self.x,
            settings.alpha,
            Some(primal),
            1.0 - settings.alpha,
            &self.x_prev,
        )?;
        vector::minus(&mut self.delta_x, Some(&self.x), &self.x_prev)?;
        if settings.rho_is_vec != 0 {
            vector::ew_prod(&mut self.z, Some(&self.rho_inv), &self.y)?;
            vector::add_scaled3(
                &mut self.z,
                1.0,
                None,
                settings.alpha,
                dual,
                1.0 - settings.alpha,
                Some(&self.z_prev),
            )?;
        } else {
            // auxil.c:update_z adds the scalar dual term last.
            vector::add_scaled3(
                &mut self.z,
                settings.alpha,
                Some(dual),
                1.0 - settings.alpha,
                &self.z_prev,
                self.scalar_inv,
                Some(&self.y),
            )?;
        }
        vector::ew_bound_vec(&mut self.a_delta_x, &self.z, &data.lower, &data.upper)?;
        std::mem::swap(&mut self.z, &mut self.a_delta_x);
        vector::add_scaled3(
            &mut self.delta_y,
            settings.alpha,
            Some(dual),
            1.0 - settings.alpha,
            &self.z_prev,
            -1.0,
            Some(&self.z),
        )?;
        if settings.rho_is_vec != 0 {
            vector::ew_prod(&mut self.delta_y, None, &self.rho)?;
        } else {
            vector::mult_scalar(&mut self.delta_y, settings.rho);
        }
        vector::plus(&mut self.y, None, &self.delta_y)?;
        Ok(())
    }

    pub(crate) fn residuals(
        &mut self,
        data: &Data,
        scaling: &Scaling,
        scaled: bool,
    ) -> Result<(f64, f64), SolverError> {
        let primal = if data.lower.is_empty() {
            0.0
        } else {
            csc_math::matrix_axpy(&data.a, &data.a_values, &self.x, &mut self.ax, 1.0, 0.0)?;
            vector::minus(&mut self.z_prev, Some(&self.ax), &self.z)?;
            self.scaled_prim_res = vector::norm_inf(&self.z_prev);
            if scaled {
                vector::scaled_norm_inf(&scaling.constraints_inv, &self.z_prev)?
            } else {
                self.scaled_prim_res
            }
        };
        vector::copy(&mut self.x_prev, &data.q)?;
        csc_math::matrix_axpy(&data.p, &data.p_values, &self.x, &mut self.px, 1.0, 0.0)?;
        vector::plus(&mut self.x_prev, None, &self.px)?;
        if !data.lower.is_empty() {
            csc_math::matrix_atxpy(&data.a, &data.a_values, &self.y, &mut self.aty, 1.0, 0.0)?;
            vector::plus(&mut self.x_prev, None, &self.aty)?;
        }
        self.scaled_dual_res = vector::norm_inf(&self.x_prev);
        let dual = if scaled {
            scaling.cost_inv * vector::scaled_norm_inf(&scaling.diagonal_inv, &self.x_prev)?
        } else {
            self.scaled_dual_res
        };
        Ok((primal, dual))
    }

    pub(crate) fn objective(
        &mut self,
        data: &Data,
        scaling: &Scaling,
        scaled: bool,
    ) -> Result<f64, SolverError> {
        self.quadratic = vector::dot_prod(&self.px, &self.x)?;
        self.linear = vector::dot_prod(&data.q, &self.x)?;
        vector::copy(&mut self.z_prev, &self.y)?;
        vector::project_polar_reccone(
            &mut self.z_prev,
            &data.lower,
            &data.upper,
            INFINITY * MIN_SCALING,
        )?;
        vector::round_to_zero(&mut self.z_prev, ZERO_DEADZONE);
        self.support = vector::dot_prod_signed(&data.upper, &self.z_prev, 1)?;
        self.support += vector::dot_prod_signed(&data.lower, &self.z_prev, -1)?;
        self.scaled_dual_gap = self.quadratic + self.linear + self.support;
        let mut objective = 0.5 * self.quadratic + self.linear;
        if scaled {
            objective *= scaling.cost_inv;
        }
        Ok(objective)
    }

    pub(crate) fn rho_estimate(&self, data: &Data, penalty: f64) -> f64 {
        let primal_norm = c_max(vector::norm_inf(&self.z), vector::norm_inf(&self.ax));
        let dual_norm = c_max(
            c_max(vector::norm_inf(&data.q), vector::norm_inf(&self.aty)),
            vector::norm_inf(&self.px),
        );
        let primal = self.scaled_prim_res / (primal_norm + DIVISION_TOLERANCE);
        let dual = self.scaled_dual_res / (dual_norm + DIVISION_TOLERANCE);
        c_min(c_max(penalty * (primal / dual).sqrt(), RHO_MIN), RHO_MAX)
    }

    pub(crate) fn adapt_rho(
        &mut self,
        penalty: f64,
        vector_rho: bool,
        linsys: &mut LinSys,
    ) -> Result<(), SolverError> {
        if vector_rho {
            self.set_penalty(penalty)?;
        } else {
            self.scalar_inv = 1.0 / penalty;
        }
        let code = linsys.update_rho_vec(vector_rho.then_some(self.rho.as_slice()), penalty)?;
        if code != 0 {
            return Err(SolverError::RhoUpdate { code });
        }
        Ok(())
    }

    pub(crate) fn cold_start(&mut self) {
        self.x.fill(0.0);
        self.y.fill(0.0);
        self.z.fill(0.0);
    }
}
