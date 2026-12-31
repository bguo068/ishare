//! SKAT-O (Lee et al. 2012 AJHG 91:224, https://pmc.ncbi.nlm.nih.gov/articles/PMC3415556/)
//! for a binary trait.
//!
//! Genotypes are given as the carriers of each variant, so the cost depends on
//! the number of carriers and not on the number of individuals.

pub mod cffi;
pub mod distribution;
pub mod optimal;
pub mod preprocess;
pub mod score;
pub mod small_sample;

pub use ndarray::{Array1, Array2};
pub use optimal::{skato, EachRho, SkatO, RHO_PACKAGE, RHO_PAPER};
pub use preprocess::*;
pub use score::{carriers_from_dense, maf_from_carriers, Carriers, NullModel, ScoreStatistics};
pub use small_sample::{skato_small_sample, BootstrapResiduals, BOOTSTRAPS, SMALL_SAMPLE};

/// Test one variant set with the weights Beta(MAF; 1, 25) and the default grid
/// of the SKAT package. `bootstrap` turns on the small-sample correction, which
/// is needed below `SMALL_SAMPLE` individuals.
pub fn test_variant_set(
    null: &NullModel,
    variants: &[Carriers],
    bootstrap: Option<&BootstrapResiduals>,
) -> SkatO {
    let maf: Vec<f64> = variants
        .iter()
        .map(|v| maf_from_carriers(v, null.n()))
        .collect();
    let mut weights = vec![];
    get_beta_weights(&maf, 1.0, 25.0, &mut weights);
    if bootstrap.is_some() {
        return skato_small_sample(null, variants, &weights, &RHO_PACKAGE, bootstrap);
    }
    let statistics = ScoreStatistics::new(null, variants, &weights);
    skato(&statistics, &RHO_PACKAGE, EachRho::Davies)
}

/// Covariates with a first column of ones for the intercept.
pub fn make_mat_x1(mat_x: &Array2<f64>) -> Array2<f64> {
    let ones = Array2::ones((mat_x.nrows(), 1));
    ndarray::concatenate![ndarray::Axis(1), ones, *mat_x]
}
