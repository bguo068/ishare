//! SKAT-O p-value (Lee et al. 2012 AJHG 91:224), from the variant scores and
//! their covariance. It follows version 2.2.5 of the SKAT package.

use crate::distribution::{chi2_upper, davies_upper, positive_eigenvalues, MatchedChi2};
use crate::score::ScoreStatistics;
use ndarray::{Array2, Axis};
use peroxide::numerical::integral::{integrate, Integral};

/// Grid of the paper: 11 values at equal distances from SKAT (0) to burden (1).
pub const RHO_PAPER: [f64; 11] = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
/// Default grid of the SKAT package for its method "SKATO".
pub const RHO_PACKAGE: [f64; 7] = [0.0, 0.01, 0.04, 0.09, 0.25, 0.5, 1.0];
/// The conditional distribution is not defined at 1; the package uses 0.999.
const RHO_MAX: f64 = 0.999;
/// Upper limit of the integral, as in the package.
const CHI2_MAX: f64 = 40.0;

/// How the p-value at each rho is computed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EachRho {
    /// "optimal" in the SKAT package
    MomentMatching,
    /// "optimal.adj" or "SKATO" in the SKAT package
    Davies,
}

#[derive(Clone, Debug)]
pub struct SkatO {
    pub p_value: f64,
    pub rho: Vec<f64>,
    pub p_each_rho: Vec<f64>,
}

impl SkatO {
    /// The rho with the smallest p-value.
    pub fn best_rho(&self) -> f64 {
        let best = |a: &(&f64, &f64), b: &(&f64, &f64)| a.1.total_cmp(b.1);
        *self
            .rho
            .iter()
            .zip(&self.p_each_rho)
            .min_by(best)
            .unwrap()
            .0
    }
}

pub fn cap_rho(rho: &[f64]) -> Vec<f64> {
    assert!(rho.iter().all(|r| (0.0..=1.0).contains(r)));
    rho.iter().map(|r| r.min(RHO_MAX)).collect()
}

/// (1 - rho) * Q_SKAT + rho * Q_burden, halved as in the package (Equation 7).
pub fn q_rho(score: impl IntoIterator<Item = f64> + Clone, rho: f64) -> f64 {
    let skat: f64 = score.clone().into_iter().map(|s| s * s).sum();
    let burden = score.into_iter().sum::<f64>().powi(2);
    ((1.0 - rho) * skat + rho * burden) / 2.0
}

/// Q_rho = (1 - rho) * kappa + tau(rho) * chi-square_1 (Appendix B).
pub struct Decomposition {
    /// covariance of the variants without the part along their mean
    pub remainder: Array2<f64>,
    /// variance of zeta
    pub variance_zeta: f64,
    /// tau, called psi in the paper, for each rho
    pub tau: Vec<f64>,
}

impl Decomposition {
    pub fn new(half_covariance: &Array2<f64>, rho: &[f64]) -> Self {
        let sums = half_covariance.sum_axis(Axis(0));
        let total = sums.sum();
        let m = sums.len();
        let along_mean = Array2::from_shape_fn((m, m), |(j, l)| sums[j] * sums[l] / total);
        let remainder = half_covariance - &along_mean;
        let variance_zeta = 4.0 * (&along_mean * &remainder).sum();
        let sums_squared: f64 = sums.iter().map(|s| s * s).sum();
        let tau = rho
            .iter()
            .map(|r| r * total + (1.0 - r) * sums_squared / total)
            .collect();
        Self {
            remainder,
            variance_zeta,
            tau,
        }
    }
}

/// R^(1/2) A R^(1/2), where R = (1 - rho) I + rho 11'. The root is known, so no
/// Cholesky decomposition is needed.
fn correlated_kernel(half_covariance: &Array2<f64>, rho: f64) -> Array2<f64> {
    let m = half_covariance.ncols();
    let sums = half_covariance.sum_axis(Axis(0));
    let total = sums.sum();
    let diagonal = (1.0 - rho).sqrt();
    let constant = ((1.0 - rho + m as f64 * rho).sqrt() - diagonal) / m as f64;
    Array2::from_shape_fn((m, m), |(j, l)| {
        diagonal * diagonal * half_covariance[[j, l]]
            + diagonal * constant * (sums[j] + sums[l])
            + constant * constant * total
    })
}

/// Integral over the chi-square_1 variable of the probability that `kappa`
/// exceeds the smallest of the limits. With x = u^2 the density has no pole.
///
/// The upper tail is integrated rather than subtracted from 1, so that small
/// p-values keep their precision.
pub fn integrate_upper_tail(
    quantiles: &[f64],
    tau: &[f64],
    rho: &[f64],
    kappa_upper: impl Fn(f64) -> f64 + Copy,
) -> f64 {
    let at = |u: f64| {
        let x = u * u;
        let limit = quantiles
            .iter()
            .zip(tau)
            .zip(rho)
            .map(|((q, t), r)| (q - t * x) / (1.0 - r))
            .fold(f64::INFINITY, f64::min);
        kappa_upper(limit).clamp(0.0, 1.0) * (2.0 / std::f64::consts::PI).sqrt() * (-x / 2.0).exp()
    };
    // Beyond this point the probability is close to 1. Before it the integrand
    // has a bend wherever another rho sets the limit, hence the many panels.
    // Their number is fixed: refining until convergence would chase the error of
    // the tail probabilities.
    let end = CHI2_MAX.sqrt();
    let turn = quantiles
        .iter()
        .zip(tau)
        .map(|(q, t)| (q / t).max(0.0).sqrt());
    let turn = turn.fold(end, f64::min);
    let mut p = chi2_upper(CHI2_MAX, 1.0);
    for (from, to, panels) in [(0.0, turn, 24), (turn, end, 8)] {
        let width = (to - from) / panels as f64;
        if width > 0.0 {
            let start = |i: usize| from + i as f64 * width;
            p += (0..panels)
                .map(|i| integrate(at, (start(i), start(i + 1)), Integral::GaussLegendre(8)))
                .sum::<f64>();
        }
    }
    p
}

/// Limits that the package puts on the p-value: SKAT-O lies between SKAT and
/// burden, so it cannot be larger than the smallest p-value times their number.
pub fn bound_p_value(p: f64, p_each_rho: &[f64]) -> f64 {
    let p_min = p_each_rho.iter().copied().fold(f64::INFINITY, f64::min);
    let mut p = p.min(p_min * p_each_rho.len() as f64);
    if p <= 0.0 || p_min <= 0.0 {
        p = p_min * if p_each_rho.len() < 3 { 2.0 } else { 3.0 };
    }
    if p == 0.0 {
        let positive = p_each_rho.iter().copied().filter(|p| *p > 0.0);
        p = positive.fold(f64::INFINITY, f64::min);
    }
    p.clamp(0.0, 1.0)
}

/// SKAT-O for large samples. For a binary trait in fewer than 2,000 individuals
/// use `small_sample::skato_small_sample`.
pub fn skato(statistics: &ScoreStatistics, rho: &[f64], each: EachRho) -> SkatO {
    let capped = cap_rho(rho);
    let half_covariance = &statistics.covariance / 2.0;
    if half_covariance.diag().iter().all(|v| *v <= 0.0) {
        return SkatO {
            p_value: 1.0,
            rho: rho.to_vec(),
            p_each_rho: vec![1.0; rho.len()],
        };
    }

    let (mut matched, mut p_each_rho) = (vec![], vec![]);
    for r in &capped {
        let q = q_rho(statistics.score.iter().copied(), *r);
        let lambda = positive_eigenvalues(&correlated_kernel(&half_covariance, *r));
        let approximation = MatchedChi2::from_eigenvalues(&lambda);
        let by_moments = approximation.upper(q);
        let p = match each {
            EachRho::Davies if lambda.len() > 1 => davies_upper(q, &lambda)
                .filter(|p| *p > 0.0 && *p <= 1.0)
                .unwrap_or(by_moments),
            _ => by_moments,
        };
        matched.push(approximation);
        p_each_rho.push(p);
    }

    let p_min = p_each_rho.iter().copied().fold(f64::INFINITY, f64::min);
    let quantiles: Vec<f64> = matched.iter().map(|m| m.upper_quantile(p_min)).collect();
    let parts = Decomposition::new(&half_covariance, &capped);
    let lambda = positive_eigenvalues(&parts.remainder);
    let p = if lambda.is_empty() {
        p_min
    } else {
        let p = conditional_p_value(&quantiles, &parts, &lambda, &capped);
        bound_p_value(p, &p_each_rho)
    };
    SkatO {
        p_value: p,
        rho: rho.to_vec(),
        p_each_rho,
    }
}

fn conditional_p_value(
    quantiles: &[f64],
    parts: &Decomposition,
    lambda: &[f64],
    rho: &[f64],
) -> f64 {
    let mut kappa = MatchedChi2::from_eigenvalues(lambda);
    let shrink = (kappa.variance / (kappa.variance + parts.variance_zeta)).sqrt();
    let failed = std::cell::Cell::new(false);
    let p = integrate_upper_tail(quantiles, &parts.tau, rho, |limit| {
        if limit > kappa.mean * 1e4 {
            return 0.0;
        }
        let q = (limit - kappa.mean) * shrink + kappa.mean;
        if q <= 0.0 {
            return 1.0;
        }
        davies_upper(q, lambda).unwrap_or_else(|| {
            failed.set(true);
            0.0
        })
    });
    if !failed.get() {
        return p;
    }
    kappa.variance += parts.variance_zeta;
    integrate_upper_tail(quantiles, &parts.tau, rho, |limit| kappa.upper(limit))
}
