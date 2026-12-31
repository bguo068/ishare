//! Tail probabilities of a mixture of chi-square distributions.

use crate::cffi;
use ndarray::Array2;
use ndarray_linalg::{EigValsh, UPLO};
use statrs::distribution::{ChiSquared, ContinuousCDF};

/// Same accuracy and number of terms as the SKAT package.
const DAVIES_ACCURACY: f64 = 1e-6;
const DAVIES_TERMS: i32 = 10_000;

pub fn chi2_upper(q: f64, df: f64) -> f64 {
    if q <= 0.0 {
        return 1.0;
    }
    ChiSquared::new(df).unwrap().sf(q)
}

/// The value that a chi-square variable exceeds with probability `p`. It works
/// on the upper tail, because 1 - p is 1 for any p below 1e-16.
pub fn chi2_upper_quantile(p: f64, df: f64) -> f64 {
    let (mut low, mut high) = (0.0, df.max(1.0));
    while chi2_upper(high, df) > p {
        low = high;
        high *= 2.0;
        if high > 1e6 {
            return f64::INFINITY;
        }
    }
    for _ in 0..200 {
        let middle = 0.5 * (low + high);
        if middle == low || middle == high {
            break;
        }
        if chi2_upper(middle, df) > p {
            low = middle;
        } else {
            high = middle;
        }
    }
    0.5 * (low + high)
}

/// Eigenvalues that are not negligible, in decreasing order.
pub fn positive_eigenvalues(matrix: &Array2<f64>) -> Vec<f64> {
    let values = matrix.eigvalsh(UPLO::Lower).expect("eigenvalues");
    let mut values: Vec<f64> = values.into_iter().filter(|x| *x >= 0.0).collect();
    let threshold = values.iter().sum::<f64>() / values.len().max(1) as f64 / 1e5;
    values.retain(|x| *x > threshold);
    values.sort_by(|a, b| b.total_cmp(a));
    values
}

/// Chi-square distribution that is moved and scaled to match the mean, the
/// variance and the kurtosis of a statistic (Lee 2012, Equation 11).
#[derive(Clone, Copy, Debug)]
pub struct MatchedChi2 {
    pub mean: f64,
    pub variance: f64,
    pub df: f64,
}

impl MatchedChi2 {
    pub fn from_eigenvalues(lambda: &[f64]) -> Self {
        let power_sum = |p: i32| lambda.iter().map(|x| x.powi(p)).sum::<f64>();
        let squares = power_sum(2);
        Self {
            mean: power_sum(1),
            variance: 2.0 * squares,
            df: squares * squares / power_sum(4),
        }
    }

    pub fn upper(&self, q: f64) -> f64 {
        let scaled = (q - self.mean) / self.variance.sqrt() * (2.0 * self.df).sqrt() + self.df;
        chi2_upper(scaled, self.df)
    }

    pub fn upper_quantile(&self, p: f64) -> f64 {
        let q = chi2_upper_quantile(p, self.df);
        (q - self.df) / (2.0 * self.df).sqrt() * self.variance.sqrt() + self.mean
    }
}

/// P(sum of lambda_j * chi-square_1 > q) by the method of Davies, or None if it
/// did not converge.
pub fn davies_upper(q: f64, lambda: &[f64]) -> Option<f64> {
    let (mut trace, mut fault, mut cdf) = ([0.0; 7], 0, 0.0);
    cffi::qfc(
        lambda,
        &vec![0.0; lambda.len()],
        &vec![1; lambda.len()],
        &(lambda.len() as i32),
        &0.0,
        &q,
        &DAVIES_TERMS,
        &DAVIES_ACCURACY,
        &mut trace,
        &mut fault,
        &mut cdf,
    )
    .ok()?;
    (fault == 0).then_some(1.0 - cdf)
}
