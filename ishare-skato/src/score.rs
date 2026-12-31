//! What SKAT-O needs from the data: the score of each variant and the
//! covariance of the scores. Both are computed from the carriers alone, so that
//! no matrix of individuals by variants is built.

use crate::{make_mat_x1, run_logistic_regression_b};
use ndarray::{Array1, Array2, Axis};
use ndarray_linalg::Inverse;

/// Individuals with a non-zero genotype at one variant, and their genotypes.
pub type Carriers = Vec<(u32, f64)>;

/// Logistic regression of the trait on the covariates (Lee 2012, Equation 3).
pub struct NullModel {
    pub x1: Array2<f64>,
    pub mu: Array1<f64>,
    pub residuals: Array1<f64>,
    /// mu * (1 - mu), the diagonal of D in Lee 2012
    pub variance: Array1<f64>,
    /// inverse of X' D X
    pub xdx_inv: Array2<f64>,
}

impl NullModel {
    pub fn fit(x: &Array2<f64>, y: &Array1<f64>) -> Self {
        let mu = run_logistic_regression_b(x, y);
        let x1 = make_mat_x1(x);
        let variance = mu.mapv(|m| m * (1.0 - m));
        let mut dx = x1.clone();
        for (mut row, v) in dx.rows_mut().into_iter().zip(&variance) {
            row *= *v;
        }
        let xdx_inv = x1.t().dot(&dx).inv().expect("covariates are collinear");
        let residuals = y - &mu;
        Self {
            x1,
            mu,
            residuals,
            variance,
            xdx_inv,
        }
    }

    pub fn n(&self) -> usize {
        self.mu.len()
    }
}

/// Carriers of the minor allele of each column. A missing genotype (NaN) is
/// replaced by the mean of its variant.
pub fn carriers_from_dense(z: &Array2<f64>) -> Vec<Carriers> {
    z.axis_iter(Axis(1))
        .map(|col| {
            let known = col.iter().filter(|g| !g.is_nan());
            let (sum, count) = known.fold((0.0, 0.0), |(s, c), g| (s + g, c + 1.0));
            let mean = if count > 0.0 { sum / count } else { 0.0 };
            let flip = mean > 1.0;
            col.iter()
                .map(|g| if g.is_nan() { mean } else { *g })
                .map(|g| if flip { 2.0 - g } else { g })
                .enumerate()
                .filter(|(_, g)| *g != 0.0)
                .map(|(i, g)| (i as u32, g))
                .collect()
        })
        .collect()
}

pub fn maf_from_carriers(carriers: &[(u32, f64)], n: usize) -> f64 {
    carriers.iter().map(|(_, g)| g).sum::<f64>() / (2 * n) as f64
}

/// Weighted variant scores and their covariance.
pub struct ScoreStatistics {
    /// w_j * S_j (Equation 6)
    pub score: Array1<f64>,
    /// W G' P G W
    pub covariance: Array2<f64>,
}

impl ScoreStatistics {
    /// Each individual may occur once per variant.
    pub fn new(null: &NullModel, variants: &[Carriers], weights: &[f64]) -> Self {
        let (m, k) = (variants.len(), null.x1.ncols());
        assert_eq!(m, weights.len());

        let mut score = Array1::<f64>::zeros(m);
        let mut xdg = Array2::<f64>::zeros((k, m));
        let mut entries = Vec::with_capacity(variants.iter().map(Vec::len).sum());
        for (j, (carriers, w)) in variants.iter().zip(weights).enumerate() {
            for &(i, g) in carriers {
                let (row, wg) = (i as usize, w * g);
                score[j] += wg * null.residuals[row];
                for c in 0..k {
                    xdg[[c, j]] += null.variance[row] * null.x1[[row, c]] * wg;
                }
                entries.push((i, j as u32, wg));
            }
        }

        // two variants have a non-zero product only if they share a carrier
        entries.sort_unstable_by_key(|&(i, j, _)| (i, j));
        let mut covariance = Array2::<f64>::zeros((m, m));
        for of_one_individual in entries.chunk_by(|a, b| a.0 == b.0) {
            let v = null.variance[of_one_individual[0].0 as usize];
            for (a, &(_, j, gj)) in of_one_individual.iter().enumerate() {
                for &(_, l, gl) in &of_one_individual[a..] {
                    covariance[[j as usize, l as usize]] += v * gj * gl;
                }
            }
        }
        for j in 0..m {
            for l in 0..j {
                covariance[[j, l]] = covariance[[l, j]];
            }
        }
        covariance -= &xdg.t().dot(&null.xdx_inv).dot(&xdg);
        Self { score, covariance }
    }
}
