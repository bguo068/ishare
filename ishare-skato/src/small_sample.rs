//! SKAT-O for a binary trait in a small sample (Lee et al. 2012, Equations 10
//! and 11 and Appendix B). The large-sample variance of the statistic is too
//! large when few people carry the variants, so the variance and the kurtosis
//! are computed for the sample at hand.

use crate::distribution::{positive_eigenvalues, MatchedChi2};
use crate::optimal::{bound_p_value, cap_rho, integrate_upper_tail, q_rho, Decomposition, SkatO};
use crate::score::{Carriers, NullModel, ScoreStatistics};
use ndarray::{Array1, Array2, Axis};
use ndarray_linalg::{Eigh, UPLO};
use rand::Rng;

/// The package applies the correction below this number of individuals.
pub const SMALL_SAMPLE: usize = 2000;
/// Number of simulated traits used for the kurtosis in the paper.
pub const BOOTSTRAPS: usize = 10_000;

/// Residuals of traits simulated under the null model, each with the observed
/// number of cases. They serve for all variant sets.
pub struct BootstrapResiduals {
    /// one row per simulated trait
    residuals: Array2<f64>,
}

impl BootstrapResiduals {
    pub fn new(null: &NullModel, bootstraps: usize, rng: &mut impl Rng) -> Self {
        let n_cases = (&null.residuals + &null.mu).sum().round() as usize;
        let mut residuals = Array2::zeros((bootstraps, null.n()));
        for mut row in residuals.rows_mut() {
            for case in draw_cases(null.mu.as_slice().unwrap(), n_cases, rng) {
                row[case] = 1.0;
            }
            row -= &null.mu;
        }
        Self { residuals }
    }
}

/// Draw a fixed number of cases as the package does: people drawn in two rounds
/// come first, then those drawn in one, then others by their risk.
fn draw_cases(mu: &[f64], n_cases: usize, rng: &mut impl Rng) -> Vec<usize> {
    let mut order: Vec<(u8, f64, usize)> = mu
        .iter()
        .enumerate()
        .map(|(i, &risk)| {
            let rounds = rng.random_bool(risk) as u8 + rng.random_bool(risk) as u8;
            let u: f64 = rng.random_range(f64::MIN_POSITIVE..1.0);
            let key = if rounds == 0 { -u.ln() / risk } else { u };
            (2 - rounds, key, i)
        })
        .collect();
    order.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    order.truncate(n_cases);
    order.into_iter().map(|(_, _, i)| i).collect()
}

/// D^(-1/2) P G W / sqrt(2): individuals by variants.
fn projected_genotypes(null: &NullModel, variants: &[Carriers], weights: &[f64]) -> Array2<f64> {
    let mut g = Array2::<f64>::zeros((null.n(), variants.len()));
    for (j, (carriers, w)) in variants.iter().zip(weights).enumerate() {
        for &(i, copies) in carriers {
            g[[i as usize, j]] = copies * w;
        }
    }
    let scale_rows = |mut a: Array2<f64>, by: &Array1<f64>| {
        for (mut row, v) in a.rows_mut().into_iter().zip(by) {
            row *= *v;
        }
        a
    };
    let sd = null.variance.mapv(f64::sqrt);
    let g = scale_rows(g, &sd);
    let x = scale_rows(null.x1.clone(), &sd);
    let fitted = x.dot(&null.xdx_inv.dot(&x.t().dot(&g)));
    (g - fitted) / 2f64.sqrt()
}

/// Mean and variance of the quadratic form y' K y with K = Z Z', for residuals
/// of a binary trait, and the df that matches its kurtosis (Equations 10, 11).
/// The rows of `z` are the individuals.
///
/// The paper prints lambda* = lambda c / sqrt(2). The variance matches only with
/// the square root of c, which is also what the package computes.
fn matched_small_sample(z: &Array2<f64>, mu: &Array1<f64>, kurtosis: Option<f64>) -> MatchedChi2 {
    let (values, vectors) = z.t().dot(z).eigh(UPLO::Lower).expect("eigenvalues");
    let kept = positive_eigenvalues(&z.t().dot(z)).len();
    let first = values.len() - kept;
    let lambda: Vec<f64> = values.iter().skip(first).copied().collect();
    let mut u = z.dot(&vectors.slice(ndarray::s![.., first..]));
    for (mut column, l) in u.columns_mut().into_iter().zip(&lambda) {
        column /= l.sqrt();
    }

    // Equation 10. The columns of u are orthogonal with length 1, which gives
    // the sums over pairs of individuals.
    let squares = u.mapv(|x| x * x);
    let fourth_moment = mu.mapv(|p| (3.0 * p * p - 3.0 * p + 1.0) / (p * (1.0 - p)));
    let mut weighted = squares.clone();
    for (mut row, m4) in weighted.rows_mut().into_iter().zip(&fourth_moment) {
        row *= *m4 - 3.0;
    }
    let mut c = squares.t().dot(&weighted);
    c.diag_mut().mapv_inplace(|x| x + 2.0);

    let mut variance = 0.0;
    for (j, lj) in lambda.iter().enumerate() {
        for (k, lk) in lambda.iter().enumerate() {
            variance += lj * lk * c[[j, k]];
        }
    }
    let df = match kurtosis {
        Some(kurtosis) if kurtosis > 0.0 => 12.0 / kurtosis,
        Some(_) => 100_000.0,
        None => {
            let fitted: Vec<f64> = lambda
                .iter()
                .zip(c.diag())
                .map(|(l, c)| l * (c / 2.0).max(0.0).sqrt())
                .collect();
            MatchedChi2::from_eigenvalues(&fitted).df
        }
    };
    MatchedChi2 {
        mean: lambda.iter().sum(),
        variance,
        df,
    }
}

fn excess_kurtosis(values: impl Iterator<Item = f64>) -> f64 {
    let values: Vec<f64> = values.collect();
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let moment = |p: i32| values.iter().map(|x| (x - mean).powi(p)).sum::<f64>() / n;
    let variance = moment(2) * n / (n - 1.0);
    moment(4) / (variance * variance) - 3.0
}

/// SKAT-O with the small-sample correction. Without `bootstrap` the kurtosis is
/// computed from the eigenvalues; the paper recommends the bootstrap.
pub fn skato_small_sample(
    null: &NullModel,
    variants: &[Carriers],
    weights: &[f64],
    rho: &[f64],
    bootstrap: Option<&BootstrapResiduals>,
) -> SkatO {
    let capped = cap_rho(rho);
    let statistics = ScoreStatistics::new(null, variants, weights);
    let half_covariance = &statistics.covariance / 2.0;
    let m = variants.len();
    if half_covariance.diag().iter().all(|v| *v <= 0.0) {
        return SkatO {
            p_value: 1.0,
            rho: rho.to_vec(),
            p_each_rho: vec![1.0; rho.len()],
        };
    }
    let z = projected_genotypes(null, variants, weights);
    let z_mean = z.mean_axis(Axis(1)).unwrap();
    let z_sum = z.sum_axis(Axis(1));

    // scores of the simulated traits, one row per trait
    let simulated = bootstrap.map(|b| {
        let mut scores = Array2::<f64>::zeros((b.residuals.nrows(), m));
        for (mut row, residuals) in scores.rows_mut().into_iter().zip(b.residuals.rows()) {
            for ((s, carriers), w) in row.iter_mut().zip(variants).zip(weights) {
                *s = w * carriers
                    .iter()
                    .map(|&(i, g)| g * residuals[i as usize])
                    .sum::<f64>();
            }
        }
        scores
    });

    let parts = Decomposition::new(&half_covariance, &capped);
    let along_mean = z.t().dot(&z_mean) / z_mean.dot(&z_mean);
    let mut z_remainder = z.clone();
    for (mut column, cof) in z_remainder.columns_mut().into_iter().zip(&along_mean) {
        column.scaled_add(-cof, &z_mean);
    }
    let kappa_kurtosis = bootstrap.map(|b| {
        let scores = b.residuals.dot(&z_remainder);
        excess_kurtosis(scores.rows().into_iter().map(|row| row.dot(&row)))
    });
    let mut kappa = matched_small_sample(&z_remainder, &null.mu, kappa_kurtosis);
    kappa.variance += parts.variance_zeta;

    let (mut means, mut p_each_rho) = (vec![], vec![]);
    for r in &capped {
        // Z times the known root of the correlation matrix of the effects
        let diagonal = (1.0 - r).sqrt();
        let constant = ((1.0 - r + m as f64 * r).sqrt() - diagonal) / m as f64;
        let mut z_rho = &z * diagonal;
        for mut column in z_rho.columns_mut() {
            column.scaled_add(constant, &z_sum);
        }
        let kurtosis = simulated.as_ref().map(|scores| {
            excess_kurtosis(
                scores
                    .rows()
                    .into_iter()
                    .map(|s| q_rho(s.iter().copied(), *r)),
            )
        });
        let matched = matched_small_sample(&z_rho, &null.mu, kurtosis);
        p_each_rho.push(matched.upper(q_rho(statistics.score.iter().copied(), *r)));
        means.push(matched.mean);
    }

    let p_min = p_each_rho.iter().copied().fold(f64::INFINITY, f64::min);
    let quantiles: Vec<f64> = capped
        .iter()
        .zip(&parts.tau)
        .zip(&means)
        .map(|((r, tau), mean)| mixture(&kappa, 1.0 - r, *tau, *mean).upper_quantile(p_min))
        .collect();
    let p = integrate_upper_tail(&quantiles, &parts.tau, &capped, |limit| kappa.upper(limit));
    SkatO {
        p_value: bound_p_value(p, &p_each_rho),
        rho: rho.to_vec(),
        p_each_rho,
    }
}

/// Distribution of a * kappa + b * chi-square_1.
fn mixture(kappa: &MatchedChi2, a: f64, b: f64, mean: f64) -> MatchedChi2 {
    let (v1, v2) = (a * a * kappa.variance, b * b * 2.0);
    let fourth = (12.0 / kappa.df + 3.0) * v1 * v1 + 15.0 * v2 * v2 + 6.0 * v1 * v2;
    let variance = v1 + v2;
    let kurtosis = (fourth / (variance * variance) - 3.0).max(1e-4);
    MatchedChi2 {
        mean,
        variance,
        df: 12.0 / kurtosis,
    }
}
