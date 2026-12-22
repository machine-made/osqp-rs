// SPDX-License-Identifier: Apache-2.0
pub(crate) use crate::vector::{c_abs, c_max};
use crate::{CscMatrix, Error, Problem, Triangle, csc_math, vector};

// osqp_api_constants.h, double precision builtin algebra.
pub(crate) const INFINITY: f64 = 1e30;
pub(crate) const MIN_SCALING: f64 = 1e-4;
const MAX_SCALING: f64 = 1e4;

// `p` and `a` hold patterns only. The scaled values are in `p_values` and `a_values`.
pub(crate) struct Data {
    pub(crate) p: CscMatrix,
    pub(crate) p_values: Vec<f64>,
    pub(crate) a: CscMatrix,
    pub(crate) a_values: Vec<f64>,
    pub(crate) q: Vec<f64>,
    pub(crate) lower: Vec<f64>,
    pub(crate) upper: Vec<f64>,
}

impl Data {
    pub(crate) fn new(problem: &Problem) -> Result<Self, Error> {
        // osqp_setup selects symmetry by the role of each matrix, not its input storage tag.
        Ok(Self {
            p: problem.p().pattern_only(Triangle::Upper)?,
            p_values: problem.p().values().to_vec(),
            a: problem.a().pattern_only(Triangle::Full)?,
            a_values: problem.a().values().to_vec(),
            q: problem.q().to_vec(),
            lower: problem.l().to_vec(),
            upper: problem.u().to_vec(),
        })
    }
}

pub(crate) struct Scaling {
    pub(crate) cost: f64,
    pub(crate) cost_inv: f64,
    pub(crate) diagonal: Vec<f64>,
    pub(crate) diagonal_inv: Vec<f64>,
    pub(crate) constraints: Vec<f64>,
    pub(crate) constraints_inv: Vec<f64>,
}

// C ternaries choose the second argument on an unordered comparison.
pub(crate) fn c_min(left: f64, right: f64) -> f64 {
    if left < right { left } else { right }
}

fn limit(mut value: f64) -> f64 {
    if value < MIN_SCALING {
        value = 1.0;
    }
    if value > MAX_SCALING {
        value = MAX_SCALING;
    }
    value
}

fn limit_sqrt(values: &mut [f64]) {
    for value in values.iter_mut() {
        *value = limit(*value);
    }
    vector::ew_sqrt(values);
}

impl Scaling {
    pub(crate) fn new(data: &mut Data, passes: i64) -> Result<Self, Error> {
        let variables = data.q.len();
        let constraints = data.lower.len();
        let mut result = Self {
            cost: 1.0,
            cost_inv: 1.0,
            diagonal: vec![1.0; variables],
            diagonal_inv: vec![1.0; variables],
            constraints: vec![1.0; constraints],
            constraints_inv: vec![1.0; constraints],
        };
        if passes == 0 {
            return Ok(result);
        }
        let mut diagonal = vec![0.0; variables];
        let mut p_norm = vec![0.0; variables];
        let mut a_norm = vec![0.0; variables];
        let mut rows = vec![0.0; constraints];
        let mut rows_inv = vec![0.0; constraints];
        // scaling.c:scale_data. Each matrix multiplication remains a separate pass.
        for _ in 0..passes {
            csc_math::matrix_col_norm_inf(&data.p, &data.p_values, &mut p_norm)?;
            csc_math::matrix_col_norm_inf(&data.a, &data.a_values, &mut a_norm)?;
            vector::ew_max_vec(&mut diagonal, &a_norm, &p_norm)?;
            csc_math::matrix_row_norm_inf(&data.a, &data.a_values, &mut rows)?;
            limit_sqrt(&mut diagonal);
            limit_sqrt(&mut rows);
            vector::ew_reciprocal(&mut p_norm, &diagonal)?;
            vector::ew_reciprocal(&mut rows_inv, &rows)?;
            std::mem::swap(&mut diagonal, &mut p_norm);
            std::mem::swap(&mut rows, &mut rows_inv);
            csc_math::matrix_lmult_diag(&data.p, &mut data.p_values, &diagonal)?;
            csc_math::matrix_rmult_diag(&data.p, &mut data.p_values, &diagonal)?;
            csc_math::matrix_lmult_diag(&data.a, &mut data.a_values, &rows)?;
            csc_math::matrix_rmult_diag(&data.a, &mut data.a_values, &diagonal)?;
            vector::ew_prod(&mut data.q, None, &diagonal)?;
            vector::ew_prod(&mut result.diagonal, None, &diagonal)?;
            vector::ew_prod(&mut result.constraints, None, &rows)?;
            csc_math::matrix_col_norm_inf(&data.p, &data.p_values, &mut diagonal)?;
            // Validated matrix sizes fit i64; conversion is the same as C's division by n.
            let count = i64::try_from(variables).map_err(|_| Error::IndexCount)?;
            #[expect(
                clippy::cast_precision_loss,
                reason = "C converts the validated dimension to double for cost scaling"
            )]
            let average = vector::norm_1(&diagonal) / count as f64;
            let cost = 1.0 / limit(c_max(average, limit(vector::norm_inf(&data.q))));
            csc_math::matrix_mult_scalar(&data.p, &mut data.p_values, cost)?;
            vector::mult_scalar(&mut data.q, cost);
            result.cost *= cost;
        }
        result.cost_inv = 1.0 / result.cost;
        vector::ew_reciprocal(&mut result.diagonal_inv, &result.diagonal)?;
        vector::ew_reciprocal(&mut result.constraints_inv, &result.constraints)?;
        vector::ew_prod(&mut data.lower, None, &result.constraints)?;
        vector::ew_prod(&mut data.upper, None, &result.constraints)?;
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Triangle;

    #[test]
    fn diagonal_scaling_and_cost() -> Result<(), Error> {
        let problem = Problem::new(
            CscMatrix::from_triplets(1, 1, &[(0, 0, 4.0)], Triangle::Upper)?,
            vec![8.0],
            CscMatrix::from_triplets(1, 1, &[(0, 0, 1.0)], Triangle::Full)?,
            vec![2.0],
            vec![6.0],
        )?;
        let mut data = Data::new(&problem)?;
        let scale = Scaling::new(&mut data, 1)?;
        for (actual, expected) in [(scale.cost, 0.25_f64), (scale.cost_inv, 4.0)] {
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
        assert_eq!(scale.diagonal, [0.5]);
        assert_eq!(scale.diagonal_inv, [2.0]);
        assert_eq!(scale.constraints, [1.0]);
        assert_eq!(data.p_values, [0.25]);
        assert_eq!(data.a_values, [0.5]);
        assert_eq!(data.q, [1.0]);
        assert_eq!(data.lower, [2.0]);
        assert_eq!(data.upper, [6.0]);
        Ok(())
    }

    #[test]
    fn one_and_twenty_ruiz_passes_on_an_equilibrated_diagonal() -> Result<(), Error> {
        let problem = Problem::new(
            CscMatrix::from_triplets(2, 2, &[(0, 0, 4.0), (1, 1, 16.0)], Triangle::Upper)?,
            vec![0.0; 2],
            CscMatrix::from_triplets(2, 2, &[(0, 0, 2.0), (1, 1, 4.0)], Triangle::Full)?,
            vec![-1.0; 2],
            vec![1.0; 2],
        )?;
        for passes in [1, 20] {
            let mut data = Data::new(&problem)?;
            let scale = Scaling::new(&mut data, passes)?;
            assert_eq!(scale.cost.to_bits(), 1.0_f64.to_bits());
            assert_eq!(data.p_values, [1.0, 1.0]);
            assert_eq!(data.q, [0.0, 0.0]);
            assert_eq!(scale.diagonal, [0.5, 0.25]);
            assert_eq!(scale.diagonal_inv, [2.0, 4.0]);
        }
        Ok(())
    }
}
