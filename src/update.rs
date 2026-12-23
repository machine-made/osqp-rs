// SPDX-License-Identifier: Apache-2.0
use crate::{
    Error, Settings, SettingsValues, Solver, SolverError, csc_math, problem::open_bounds, vector,
};
use crate::{
    admm::{RHO_MAX, RHO_MIN, Work},
    linsys::MatrixUpdate,
    scaling::{Data, INFINITY, MIN_SCALING, Scaling, c_max, c_min},
};

// auxil.c:set_rho_vec, double precision builtin algebra.
const RHO_TOLERANCE: f64 = 1e-4;

pub(crate) fn constraint_types(data: &Data) -> Result<Vec<i64>, Error> {
    let mut types = vec![0; data.lower.len()];
    vector::ew_bounds_type(
        &mut types,
        &data.lower,
        &data.upper,
        RHO_TOLERANCE,
        INFINITY * MIN_SCALING,
    )?;
    Ok(types)
}

fn update_error(error: SolverError) -> Error {
    match error {
        SolverError::Data(error) => error,
        SolverError::LinearSystem(source) => Error::UpdateLinearSystem { source },
        SolverError::RhoUpdate { code } => Error::Update {
            code,
            text: "Problem data validation.",
        },
    }
}

fn check_vector(values: Option<&[f64]>, length: usize, field: &'static str) -> Result<(), Error> {
    if let Some(values) = values {
        if values.len() != length {
            return Err(Error::Shape {
                detail: "update vector length must equal its problem dimension",
            });
        }
        if values.iter().any(|value| !value.is_finite()) {
            return Err(Error::NonFinite { field });
        }
    }
    Ok(())
}

fn check_matrix(
    update: Option<(&[f64], Option<&[usize]>)>,
    length: usize,
    code: i64,
) -> Result<(), Error> {
    if let Some((values, indices)) = update {
        if values.len() > length {
            return Err(Error::Update {
                code,
                text: "new number of elements out of bounds",
            });
        }
        if let Some(indices) = indices {
            if indices.len() != values.len() {
                return Err(Error::Shape {
                    detail: "matrix update needs one offset per replacement value",
                });
            }
            // Validate every offset before inspecting any replacement value.
            if indices.iter().any(|&index| index >= length) {
                return Err(Error::IndexRange);
            }
        } else if values.len() != length {
            return Err(Error::Update {
                code,
                text: if code == 1 {
                    "index vector is required for partial updates of P"
                } else {
                    "index vector is required for partial updates of A"
                },
            });
        }
    }
    Ok(())
}

fn replace_matrix(
    destination: &mut [f64],
    update: Option<(&[f64], Option<&[usize]>)>,
) -> Result<(), Error> {
    if let Some((values, indices)) = update {
        if let Some(indices) = indices {
            for (&index, &value) in indices.iter().zip(values) {
                *destination.get_mut(index).ok_or(Error::IndexRange)? = value;
            }
        } else {
            vector::copy(destination, values)?;
        }
    }
    Ok(())
}

fn matrix_selection<'a>(
    update: Option<(&[f64], Option<&'a [usize]>)>,
    length: usize,
    scaled: bool,
) -> (Option<&'a [usize]>, usize) {
    if scaled {
        (None, length)
    } else {
        update.map_or((None, length), |(values, indices)| (indices, values.len()))
    }
}

impl Solver {
    /// Replace q, l, or u in original units, preserving absent vectors.
    ///
    /// # Errors
    /// Rejects lengths, nonfinite input, and crossing bounds before replacing data.
    /// A failed rho refactor keeps accepted data, as in C.
    ///
    /// ```
    /// # use osqp::{CscMatrix, Problem, Triangle};
    /// # let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// # let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// # let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// solver.update_data_vec(Some(&[3.0]), None, None)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn update_data_vec(
        &mut self,
        linear: Option<&[f64]>,
        lower: Option<&[f64]>,
        upper: Option<&[f64]>,
    ) -> Result<(), Error> {
        check_vector(linear, self.data.q.len(), "q")?;
        check_vector(lower, self.data.lower.len(), "l")?;
        check_vector(upper, self.data.upper.len(), "u")?;
        let mut penalty_result = Ok(());
        if lower.is_some() || upper.is_some() {
            if let Some(lower) = lower {
                vector::copy(&mut self.work.z_prev, lower)?;
                if self.settings.scaling != 0 {
                    vector::ew_prod(&mut self.work.z_prev, None, &self.scaling.constraints)?;
                }
            }
            if let Some(upper) = upper {
                vector::copy(&mut self.work.delta_y, upper)?;
                if self.settings.scaling != 0 {
                    vector::ew_prod(&mut self.work.delta_y, None, &self.scaling.constraints)?;
                }
            }
            let candidate_lower = lower.map_or(self.data.lower.as_slice(), |_| &self.work.z_prev);
            let candidate_upper = upper.map_or(self.data.upper.as_slice(), |_| &self.work.delta_y);
            for (index, (&lower, &upper)) in candidate_lower.iter().zip(candidate_upper).enumerate()
            {
                if lower > upper {
                    return Err(Error::Bounds {
                        index,
                        lower,
                        upper,
                    });
                }
            }
            if lower.is_some() {
                std::mem::swap(&mut self.work.z_prev, &mut self.data.lower);
            }
            if upper.is_some() {
                std::mem::swap(&mut self.work.delta_y, &mut self.data.upper);
            }
            if self.settings.rho_is_vec != 0 {
                penalty_result = self.refresh_constraint_penalties();
            }
        }
        if let Some(linear) = linear {
            vector::copy(&mut self.data.q, linear)?;
            if self.settings.scaling != 0 {
                vector::ew_prod(&mut self.data.q, None, &self.scaling.diagonal)?;
                vector::mult_scalar(&mut self.data.q, self.scaling.cost);
            }
        }
        self.reset_update_info();
        penalty_result
    }

    /// Replace both bounds in original units. An infinite bound means no bound.
    ///
    /// # Errors
    /// The same as [`Solver::update_data_vec`]. A lower bound of plus infinity or an
    /// upper bound of minus infinity is rejected.
    ///
    /// ```
    /// # use osqp::Problem;
    /// # let problem = Problem::from_entries(
    /// #     &[(0, 0, 1.0)], vec![1.0], &[(0, 0, 1.0)], vec![1.0], vec![f64::INFINITY])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// solver.update_bounds(&[f64::NEG_INFINITY], &[-3.0])?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn update_bounds(&mut self, lower: &[f64], upper: &[f64]) -> Result<(), Error> {
        let lower = open_bounds(lower.to_vec(), f64::NEG_INFINITY);
        let upper = open_bounds(upper.to_vec(), f64::INFINITY);
        self.update_data_vec(None, Some(&lower), Some(&upper))
    }

    fn refresh_constraint_penalties(&mut self) -> Result<(), Error> {
        let types = constraint_types(&self.data)?;
        if types == self.constraint_types {
            return Ok(());
        }
        // Work owns its private penalty arrays. Rebuild those through its constructor,
        // retaining all iterates and residuals; the private RHS is overwritten by step.
        let mut refreshed = Work::new(&self.data, self.settings.rho, true).map_err(update_error)?;
        macro_rules! retain {
            ($($field:ident),* $(,)?) => { $(std::mem::swap(&mut refreshed.$field, &mut self.work.$field);)* };
        }
        retain!(
            x,
            y,
            z,
            x_prev,
            z_prev,
            delta_x,
            delta_y,
            ax,
            px,
            aty,
            p_delta_x,
            a_delta_x,
            at_delta_y,
            scaled_prim_res,
            scaled_dual_res,
            scaled_dual_gap,
            quadratic,
            linear,
            support
        );
        self.work = refreshed;
        self.constraint_types = types;
        let code = self
            .linsys
            .update_rho_vec(Some(self.work.rho()), self.settings.rho)
            .map_err(|source| Error::UpdateLinearSystem { source })?;
        if code != 0 {
            return Err(Error::Update {
                code,
                text: "Problem data validation.",
            });
        }
        Ok(())
    }

    /// Replace stored P or A values in original units without changing their pattern.
    ///
    /// An index list selects CSC offsets. Without one, supply all stored values.
    ///
    /// # Errors
    /// Rejects counts, offsets, and nonfinite values before changing data.
    /// A failed refactor keeps the new data and resets the solve status.
    ///
    /// ```
    /// # use osqp::{CscMatrix, Problem, Triangle};
    /// # let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// # let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// # let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// solver.update_data_mat(Some((&[2.0], Some(&[0]))), None)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn update_data_mat(
        &mut self,
        quadratic: Option<(&[f64], Option<&[usize]>)>,
        constraints: Option<(&[f64], Option<&[usize]>)>,
    ) -> Result<(), Error> {
        check_matrix(quadratic, self.data.p_values.len(), 1)?;
        check_matrix(constraints, self.data.a_values.len(), 2)?;
        for (field, update) in [("P", quadratic), ("A", constraints)] {
            if let Some((values, _)) = update
                && values.iter().any(|value| !value.is_finite())
            {
                return Err(Error::NonFinite { field });
            }
        }
        if self.settings.scaling != 0 {
            self.unscale_update_data()?;
        }
        replace_matrix(&mut self.data.p_values, quadratic)?;
        replace_matrix(&mut self.data.a_values, constraints)?;
        if self.settings.scaling != 0 {
            self.scaling = Scaling::new(&mut self.data, self.settings.scaling)?;
        }
        // Full values are already in CSC order; the backend selects indexed values
        // from this array, including on the path that has no scaling.
        let (p_indices, p_count) = matrix_selection(
            quadratic,
            self.data.p_values.len(),
            self.settings.scaling != 0,
        );
        let (a_indices, a_count) = matrix_selection(
            constraints,
            self.data.a_values.len(),
            self.settings.scaling != 0,
        );
        let result = self.linsys.update_matrices(
            MatrixUpdate::new(&self.data.p_values, p_indices, p_count),
            MatrixUpdate::new(&self.data.a_values, a_indices, a_count),
        );
        self.reset_update_info();
        let code = result.map_err(|source| Error::UpdateLinearSystem { source })?;
        if code != 0 {
            return Err(Error::Update {
                code,
                text: "new KKT matrix is not quasidefinite",
            });
        }
        Ok(())
    }

    fn unscale_update_data(&mut self) -> Result<(), Error> {
        csc_math::matrix_mult_scalar(&self.data.p, &mut self.data.p_values, self.scaling.cost_inv)?;
        csc_math::matrix_lmult_diag(
            &self.data.p,
            &mut self.data.p_values,
            &self.scaling.diagonal_inv,
        )?;
        csc_math::matrix_rmult_diag(
            &self.data.p,
            &mut self.data.p_values,
            &self.scaling.diagonal_inv,
        )?;
        vector::mult_scalar(&mut self.data.q, self.scaling.cost_inv);
        vector::ew_prod(&mut self.data.q, None, &self.scaling.diagonal_inv)?;
        csc_math::matrix_lmult_diag(
            &self.data.a,
            &mut self.data.a_values,
            &self.scaling.constraints_inv,
        )?;
        csc_math::matrix_rmult_diag(
            &self.data.a,
            &mut self.data.a_values,
            &self.scaling.diagonal_inv,
        )?;
        vector::ew_prod(&mut self.data.lower, None, &self.scaling.constraints_inv)?;
        vector::ew_prod(&mut self.data.upper, None, &self.scaling.constraints_inv)?;
        Ok(())
    }

    fn reset_update_info(&mut self) {
        crate::termination::set_status(&mut self.info, crate::Status::Unsolved);
        self.info.rho_updates = 0;
    }

    /// Update the positive penalty, clamped to the C interval [1e-6, 1e6].
    ///
    /// # Errors
    /// Rejects nonfinite or nonpositive rho. A failed refactor retains the new rho.
    ///
    /// ```
    /// # use osqp::{CscMatrix, Problem, Triangle};
    /// # let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// # let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// # let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// solver.update_rho(0.2)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn update_rho(&mut self, penalty: f64) -> Result<(), Error> {
        if !penalty.is_finite() {
            return Err(Error::NonFinite { field: "rho" });
        }
        if penalty <= 0.0 {
            return Err(Error::Update {
                code: 1,
                text: "rho must be positive",
            });
        }
        self.settings.rho = c_min(c_max(penalty, RHO_MIN), RHO_MAX);
        self.work
            .adapt_rho(
                self.settings.rho,
                self.settings.rho_is_vec != 0,
                &mut self.linsys,
            )
            .map_err(update_error)
    }

    /// Validate and copy the settings that C permits changing after setup.
    ///
    /// Setup-only fields, device, and adaptive rho controls retain their current values.
    ///
    /// # Errors
    /// Returns settings validation code 2 without changing settings.
    ///
    /// ```
    /// # use osqp::{CscMatrix, Problem, Triangle};
    /// # let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// # let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// # let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// let mut values = osqp::SettingsValues::default();
    /// values.max_iter = 100;
    /// solver.update_settings(&values)?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn update_settings(&mut self, values: &SettingsValues) -> Result<(), Error> {
        let mut candidate = values.clone();
        let defaults = SettingsValues::default();
        macro_rules! retain {
            ($($field:ident),* $(,)?) => {
                $(candidate.$field = defaults.$field;)*
                // C parses (from_setup && adaptive_rho < 0) || adaptive_rho >= 4.
                candidate.adaptive_rho = if values.adaptive_rho >= 4 { values.adaptive_rho } else { 0 };
                Settings::new(candidate.clone())?;
                $(candidate.$field = self.settings.$field;)*
            };
        }
        retain!(
            linsys_solver,
            allocate_solution,
            scaling,
            rho,
            rho_is_vec,
            sigma,
            adaptive_rho_interval,
            adaptive_rho_fraction,
            adaptive_rho_tolerance
        );
        candidate.device = self.settings.device;
        candidate.adaptive_rho = self.settings.adaptive_rho;
        self.settings = candidate;
        self.linsys
            .update_settings(self.settings.sigma, self.settings.rho);
        Ok(())
    }

    /// Set optional primal and dual iterates in original units and enable warm starts.
    ///
    /// When x is supplied, z becomes the scaled matrix product A x.
    ///
    /// # Errors
    /// Rejects wrong lengths and nonfinite values before changing any iterate.
    ///
    /// ```
    /// # use osqp::{CscMatrix, Problem, Triangle};
    /// # let p = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Upper)?;
    /// # let a = CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?;
    /// # let problem = Problem::new(p, vec![1.0], a, vec![1.0], vec![1e30])?;
    /// let mut solver = osqp::setup(problem, osqp::Settings::default())?;
    /// solver.warm_start(Some(&[1.0]), Some(&[-2.0]))?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn warm_start(
        &mut self,
        primal: Option<&[f64]>,
        dual: Option<&[f64]>,
    ) -> Result<(), Error> {
        check_vector(primal, self.data.q.len(), "x")?;
        check_vector(dual, self.data.lower.len(), "y")?;
        self.settings.warm_starting = 1;
        if let Some(primal) = primal {
            vector::copy(&mut self.work.x, primal)?;
        }
        if let Some(dual) = dual {
            vector::copy(&mut self.work.y, dual)?;
        }
        if self.settings.scaling != 0 {
            if primal.is_some() {
                vector::ew_prod(&mut self.work.x, None, &self.scaling.diagonal_inv)?;
            }
            if dual.is_some() {
                vector::ew_prod(&mut self.work.y, None, &self.scaling.constraints_inv)?;
                vector::mult_scalar(&mut self.work.y, self.scaling.cost);
            }
        }
        if primal.is_some() {
            csc_math::matrix_axpy(
                &self.data.a,
                &self.data.a_values,
                &self.work.x,
                &mut self.work.z,
                1.0,
                0.0,
            )?;
        }
        self.linsys.warm_start(&self.work.x);
        Ok(())
    }

    /// Zero the primal, dual, and constraint iterates and cold start the direct solver.
    ///
    /// ```
    /// const RESET: fn(&mut osqp::Solver) = osqp::Solver::cold_start;
    /// let _ = RESET;
    /// ```
    pub fn cold_start(&mut self) {
        self.work.cold_start();
        self.linsys.warm_start(&self.work.x);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CscMatrix, Problem, Triangle, setup};

    fn solver(scaling: i64, vector_rho: i64) -> Result<Solver, SolverError> {
        let problem = Problem::new(
            CscMatrix::from_triplets(
                2,
                2,
                &[(0, 0, 4.0), (0, 1, 1.0), (1, 1, 2.0)],
                Triangle::Upper,
            )?,
            vec![1.0, -3.0],
            CscMatrix::from_triplets(2, 2, &[(0, 0, 1.0), (1, 1, 1.0)], Triangle::Full)?,
            vec![-1.0, -2.0],
            vec![2.0, 3.0],
        )?;
        setup(
            problem,
            Settings::new(SettingsValues {
                scaling,
                rho_is_vec: vector_rho,
                adaptive_rho: 0,
                ..SettingsValues::default()
            })?,
        )
    }

    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|value| value.to_bits()).collect()
    }

    fn state(solver: &Solver) -> Vec<Vec<u64>> {
        [
            &solver.data.p_values,
            &solver.data.a_values,
            &solver.data.q,
            &solver.data.lower,
            &solver.data.upper,
            &solver.work.x,
            &solver.work.y,
            &solver.work.z,
            &solver.work.x_prev,
            &solver.work.z_prev,
            &solver.work.delta_x,
            &solver.work.delta_y,
        ]
        .into_iter()
        .map(|values| bits(values))
        .collect()
    }

    fn solve_state(solver: &mut Solver) -> Result<(crate::Info, Vec<Vec<u64>>), SolverError> {
        let info = solver.solve()?;
        let solution = solver.get_solution()?;
        let mut output = vec![bits(&[
            info.obj_val,
            info.prim_res,
            info.dual_res,
            info.rho_estimate,
        ])];
        for values in [
            solution.x,
            solution.y,
            solution.prim_inf_cert,
            solution.dual_inf_cert,
        ] {
            let mut entry = vec![u64::from(values.is_some())];
            if let Some(values) = values {
                entry.extend(bits(&values));
            }
            output.push(entry);
        }
        Ok((info, output))
    }

    #[test]
    fn crossed_bounds_keep_data_and_reject_the_linear_update() -> Result<(), SolverError> {
        for scaling in [0, 10] {
            for (lower, upper) in [
                (Some([4.0, 4.0]), None),
                (None, Some([-4.0, -4.0])),
                (Some([2.0, 2.0]), Some([1.0, 1.0])),
            ] {
                let mut solver = solver(scaling, 1)?;
                let original = [
                    bits(&solver.data.q),
                    bits(&solver.data.lower),
                    bits(&solver.data.upper),
                ];
                let error = solver
                    .update_data_vec(
                        Some(&[5.0, 5.0]),
                        lower.as_ref().map(<[f64; 2]>::as_slice),
                        upper.as_ref().map(<[f64; 2]>::as_slice),
                    )
                    .err()
                    .ok_or(Error::IndexRange)?;
                assert_eq!(error.call_error(), Some((1, "Problem data validation.")));
                assert_eq!(
                    original,
                    [
                        bits(&solver.data.q),
                        bits(&solver.data.lower),
                        bits(&solver.data.upper)
                    ]
                );
            }
        }
        Ok(())
    }

    #[test]
    fn invalid_lengths_and_nonfinite_inputs_do_not_change_state() -> Result<(), SolverError> {
        let mut solver = solver(10, 1)?;
        solver.warm_start(Some(&[0.25, -0.5]), Some(&[0.1, 0.2]))?;
        let before = state(&solver);
        let settings = solver.settings.clone();
        for result in [
            solver.update_data_vec(Some(&[1.0]), None, None),
            solver.update_data_vec(None, Some(&[f64::NAN, 0.0]), None),
            solver.update_data_vec(None, None, Some(&[f64::INFINITY, 0.0])),
            solver.warm_start(Some(&[1.0]), None),
            solver.warm_start(Some(&[1.0, 2.0]), Some(&[0.0])),
            solver.warm_start(Some(&[1.0, f64::NEG_INFINITY]), None),
            solver.warm_start(None, Some(&[0.0, f64::NAN])),
            solver.update_rho(f64::NAN),
            solver.update_rho(f64::INFINITY),
        ] {
            assert!(result.is_err());
        }
        assert_eq!(state(&solver), before);
        assert_eq!(solver.settings, settings);
        Ok(())
    }

    #[test]
    fn matrix_offsets_are_checked_before_values_and_either_matrix_changes()
    -> Result<(), SolverError> {
        let mut solver = solver(10, 1)?;
        let before = state(&solver);
        for offset in [3, usize::MAX] {
            assert!(matches!(
                solver.update_data_mat(Some((&[f64::NAN], Some(&[offset]))), None),
                Err(Error::IndexRange)
            ));
        }
        assert!(matches!(
            solver.update_data_mat(
                Some((&[f64::NAN], Some(&[0]))),
                Some((&[1.0], Some(&[usize::MAX])))
            ),
            Err(Error::IndexRange)
        ));
        assert!(matches!(
            solver.update_data_mat(Some((&[5.0], Some(&[0]))), Some((&[2.0], Some(&[2])))),
            Err(Error::IndexRange)
        ));
        assert!(matches!(
            solver.update_data_mat(Some((&[5.0], Some(&[]))), None),
            Err(Error::Shape { .. })
        ));
        assert!(matches!(
            solver.update_data_mat(None, Some((&[f64::NAN], Some(&[0])))),
            Err(Error::NonFinite { .. })
        ));
        for (update, code) in [(vec![1.0], 1), (vec![1.0; 4], 1)] {
            let error = solver
                .update_data_mat(Some((&update, None)), None)
                .err()
                .ok_or(Error::IndexRange)?;
            assert_eq!(error.call_error().map(|v| v.0), Some(code));
        }
        let error = solver
            .update_data_mat(None, Some((&[1.0], None)))
            .err()
            .ok_or(Error::IndexRange)?;
        assert_eq!(error.call_error().map(|v| v.0), Some(2));
        assert_eq!(state(&solver), before);
        Ok(())
    }

    #[test]
    fn indexed_updates_match_full_updates_including_repeated_offsets() -> Result<(), SolverError> {
        for scaling in [0, 10] {
            // Retained zeros survive unscale/rescale exactly. Replacing a retained
            // nonzero with its original input would erase C's unscale rounding.
            let make = || {
                let problem = Problem::new(
                    CscMatrix::from_triplets(
                        2,
                        2,
                        &[(0, 0, 4.0), (0, 1, 0.0), (1, 1, 16.0)],
                        Triangle::Upper,
                    )?,
                    vec![0.0, 0.0],
                    CscMatrix::from_triplets(2, 2, &[(0, 0, 0.0), (1, 1, 4.0)], Triangle::Full)?,
                    vec![-1.0, -1.0],
                    vec![1.0, 1.0],
                )?;
                setup(
                    problem,
                    Settings::new(SettingsValues {
                        scaling,
                        adaptive_rho: 0,
                        ..SettingsValues::default()
                    })?,
                )
            };
            let mut indexed = make()?;
            let mut full = make()?;
            indexed.update_data_mat(
                Some((&[3.0, 5.0, 4.0], Some(&[2, 0, 2]))),
                Some((&[2.0], Some(&[1]))),
            )?;
            full.update_data_mat(Some((&[5.0, 0.0, 4.0], None)), Some((&[0.0, 2.0], None)))?;
            assert_eq!(state(&indexed), state(&full));
            assert_eq!(solve_state(&mut indexed)?, solve_state(&mut full)?);
        }
        Ok(())
    }

    #[test]
    fn same_rho_preserves_the_second_solve_as_in_the_c_probe() -> Result<(), SolverError> {
        // A generated two-variable C driver probe at -O2 gives identical second
        // solve fields for calls 0 and calls 1 / update_rho 0.1.
        for scaling in [0, 10] {
            for vector_rho in [0, 1] {
                let mut control = solver(scaling, vector_rho)?;
                let mut updated = solver(scaling, vector_rho)?;
                assert_eq!(solve_state(&mut control)?, solve_state(&mut updated)?);
                updated.update_rho(updated.settings.rho)?;
                assert_eq!(solve_state(&mut control)?, solve_state(&mut updated)?);
            }
        }
        Ok(())
    }

    #[test]
    fn bound_type_changes_refresh_penalties_and_keep_iterates() -> Result<(), SolverError> {
        let mut solver = solver(0, 1)?;
        solver.warm_start(Some(&[0.2, -0.5]), Some(&[0.1, 0.3]))?;
        let iterates = [
            bits(&solver.work.x),
            bits(&solver.work.y),
            bits(&solver.work.z),
        ];
        solver.update_data_vec(None, Some(&[1.0, -INFINITY]), Some(&[1.0, INFINITY]))?;
        assert_eq!(solver.constraint_types, [1, -1]);
        assert_eq!(bits(solver.work.rho()), bits(&[100.0, RHO_MIN]));
        assert_eq!(
            [
                bits(&solver.work.x),
                bits(&solver.work.y),
                bits(&solver.work.z)
            ],
            iterates
        );
        solver.update_rho(0.2)?;
        assert_eq!(bits(solver.work.rho()), bits(&[200.0, RHO_MIN]));
        solver.update_data_vec(None, Some(&[-1.0, -2.0]), Some(&[2.0, 3.0]))?;
        assert_eq!(bits(solver.work.rho()), bits(&[0.2, 0.2]));
        Ok(())
    }

    #[test]
    fn settings_update_ignores_setup_fields_and_copies_all_other_fields() -> Result<(), SolverError>
    {
        let mut solver = solver(10, 1)?;
        let original = solver.settings.clone();
        let mut values = SettingsValues {
            device: -10,
            linsys_solver: -1,
            allocate_solution: -1,
            scaling: -1,
            rho: f64::NAN,
            rho_is_vec: -1,
            sigma: f64::INFINITY,
            adaptive_rho: -1,
            adaptive_rho_interval: -1,
            adaptive_rho_fraction: f64::NAN,
            adaptive_rho_tolerance: -1.0,
            verbose: 0,
            profiler_level: 2,
            warm_starting: 0,
            polishing: 1,
            alpha: 1.0,
            cg_max_iter: 12,
            cg_tol_reduction: 4,
            cg_tol_fraction: 0.2,
            cg_precond: -8,
            max_iter: 200,
            eps_abs: 1e-8,
            eps_rel: 1e-7,
            eps_prim_inf: 1e-6,
            eps_dual_inf: 1e-5,
            scaled_termination: 1,
            check_termination: 1,
            check_dualgap: 0,
            time_limit: 10.0,
            delta: 1e-5,
            polish_refine_iter: 4,
        };
        solver.update_settings(&values)?;
        macro_rules! restore {
            ($($field:ident),*) => { $(values.$field = original.$field;)* };
        }
        restore!(
            device,
            linsys_solver,
            allocate_solution,
            scaling,
            rho,
            rho_is_vec,
            sigma,
            adaptive_rho,
            adaptive_rho_interval,
            adaptive_rho_fraction,
            adaptive_rho_tolerance
        );
        assert_eq!(solver.settings, values);
        Ok(())
    }

    #[test]
    fn adaptive_rho_validation_keeps_c_operator_precedence() -> Result<(), SolverError> {
        let mut solver = solver(10, 1)?;
        let original = solver.settings.clone();
        for mode in [i64::MIN, -1, 0, 1, 2, 3] {
            let mut values = original.clone();
            values.adaptive_rho = mode;
            solver.update_settings(&values)?;
            assert_eq!(solver.settings, original);
        }
        for mode in [4, i64::MAX] {
            let mut values = original.clone();
            values.adaptive_rho = mode;
            let error = solver
                .update_settings(&values)
                .err()
                .ok_or(Error::IndexRange)?;
            assert_eq!(error.call_error(), Some((2, "Solver settings validation.")));
            assert_eq!(solver.settings, original);
        }
        let mut values = original.clone();
        values.alpha = 2.0;
        assert!(solver.update_settings(&values).is_err());
        values.alpha = f64::NAN;
        assert!(solver.update_settings(&values).is_err());
        assert_eq!(solver.settings, original);
        Ok(())
    }

    #[test]
    fn warm_and_cold_starts_use_scaled_iterates() -> Result<(), SolverError> {
        let mut solver = solver(10, 1)?;
        solver.settings.warm_starting = 0;
        solver.warm_start(Some(&[1.0, -2.0]), Some(&[0.5, -0.2]))?;
        let mut expected = vec![1.0, -2.0];
        vector::ew_prod(&mut expected, None, &solver.scaling.diagonal_inv)?;
        assert_eq!(bits(&solver.work.x), bits(&expected));
        let primal = solver.work.x.clone();
        let projected = solver.work.z.clone();
        solver.warm_start(None, Some(&[0.0, 0.0]))?;
        assert_eq!(bits(&solver.work.x), bits(&primal));
        assert_eq!(bits(&solver.work.z), bits(&projected));
        assert_eq!(solver.settings.warm_starting, 1);
        solver.cold_start();
        assert!(
            solver
                .work
                .x
                .iter()
                .chain(&solver.work.y)
                .chain(&solver.work.z)
                .all(|value| value.to_bits() == 0)
        );
        Ok(())
    }
}

#[cfg(kani)]
mod kani_proofs {
    // The value count stays in 0 to 4. The offset scan stays inside the unwind bound.
    #[kani::proof]
    #[kani::unwind(8)]
    fn prove_partial_update_rejects_offsets_past_the_end() {
        let length_byte: u8 = kani::any();
        let count_byte: u8 = kani::any();
        let length = usize::from(length_byte % 5);
        let count = usize::from(count_byte % 5);
        let mut raw = [0_u8; 4];
        let mut bits = [0_u64; 4];
        for slot in 0..4 {
            raw[slot] = kani::any();
            bits[slot] = kani::any();
        }
        let indices = [
            usize::from(raw[0]),
            usize::from(raw[1]),
            usize::from(raw[2]),
            usize::from(raw[3]),
        ];
        let values = [
            f64::from_bits(bits[0]),
            f64::from_bits(bits[1]),
            f64::from_bits(bits[2]),
            f64::from_bits(bits[3]),
        ];
        let Some(indices) = indices.get(..count) else {
            return;
        };
        let Some(values) = values.get(..count) else {
            return;
        };
        // A NaN payload still returns the offset error, so the check reads no value.
        let poisoned = [f64::NAN; 4];
        let Some(poisoned) = poisoned.get(..count) else {
            return;
        };
        let got = super::check_matrix(Some((values, Some(indices))), length, 1);
        let again = super::check_matrix(Some((poisoned, Some(indices))), length, 1);
        let past = indices.iter().any(|&index| index >= length);
        if count > length || past {
            assert!(got.is_err());
            assert_eq!(got.is_err(), again.is_err());
        }
        if count <= length && past {
            assert!(matches!(got, Err(crate::Error::IndexRange)));
            assert!(matches!(again, Err(crate::Error::IndexRange)));
        }
    }
}
