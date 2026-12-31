//! Comparison with the SKAT package; see testdata/reference.R.

use ndarray::Axis;
use rand::{rngs::StdRng, SeedableRng};
use skato::*;

fn weights(variants: &[Carriers], n: usize) -> Vec<f64> {
    let maf: Vec<f64> = variants.iter().map(|v| maf_from_carriers(v, n)).collect();
    let mut weights = vec![];
    get_beta_weights(&maf, 1.0, 25.0, &mut weights);
    weights
}

fn p_value(z: &Array2<f64>, x: &Array2<f64>, y: &Array1<f64>, rho: &[f64], each: EachRho) -> f64 {
    let null = NullModel::fit(x, y);
    let variants = carriers_from_dense(z);
    let statistics = ScoreStatistics::new(&null, &variants, &weights(&variants, y.len()));
    skato(&statistics, rho, each).p_value
}

fn assert_close(value: f64, reference: f64, relative: f64) {
    assert!(
        (value / reference - 1.0).abs() < relative,
        "{value:e} is not {reference:e}"
    );
}

/// Every tenth individual, variants without carriers removed.
fn small_sample() -> (NullModel, Vec<Carriers>) {
    let (x, z, y) = load_test_datasets();
    let rows: Vec<usize> = (0..y.len()).step_by(10).collect();
    let null = NullModel::fit(&x.select(Axis(0), &rows), &y.select(Axis(0), &rows));
    let mut variants = carriers_from_dense(&z.select(Axis(0), &rows));
    variants.retain(|v| !v.is_empty());
    (null, variants)
}

#[test]
fn example_of_the_package() {
    let (x, z, y) = load_test_datasets();
    let inner = [0.1, 0.3, 0.5, 0.7, 0.9];
    assert_close(
        p_value(&z, &x, &y, &inner, EachRho::MomentMatching),
        0.0843469,
        0.003,
    );
    assert_close(
        p_value(&z, &x, &y, &RHO_PAPER, EachRho::MomentMatching),
        0.1046525,
        0.003,
    );
    assert_close(
        p_value(&z, &x, &y, &RHO_PACKAGE, EachRho::Davies),
        0.1008976,
        0.003,
    );
}

#[test]
fn strong_signal_keeps_its_precision() {
    let (x, z, y) = load_test_datasets();
    let carriers = z.slice(ndarray::s![.., 9..19]).sum_axis(Axis(1));
    let y = Array1::from_shape_fn(y.len(), |i| if carriers[i] > 0.0 { 1.0 } else { y[i] });
    assert_close(
        p_value(&z, &x, &y, &RHO_PAPER, EachRho::MomentMatching),
        2.75407e-25,
        1e-4,
    );
}

#[test]
fn major_allele_counts_are_flipped() {
    let (x, mut z, y) = load_test_datasets();
    let before = p_value(&z, &x, &y, &RHO_PACKAGE, EachRho::Davies);
    z.column_mut(3).mapv_inplace(|g| 2.0 - g);
    assert_close(
        p_value(&z, &x, &y, &RHO_PACKAGE, EachRho::Davies),
        before,
        1e-9,
    );
}

#[test]
fn small_sample_variance() {
    let (null, variants) = small_sample();
    let weights = weights(&variants, null.n());
    let p = skato_small_sample(&null, &variants, &weights, &RHO_PAPER, None).p_value;
    assert_close(p, 0.8568722, 0.001);
}

#[test]
fn small_sample_kurtosis() {
    let (null, variants) = small_sample();
    let weights = weights(&variants, null.n());
    let bootstrap = BootstrapResiduals::new(&null, BOOTSTRAPS, &mut StdRng::seed_from_u64(1));
    let p = skato_small_sample(&null, &variants, &weights, &RHO_PAPER, Some(&bootstrap)).p_value;
    // four runs of the package gave 0.8595 to 0.8630
    assert_close(p, 0.861, 0.01);
}

#[test]
fn threads_do_not_disturb_each_other() {
    let lambda: Vec<f64> = (1..60).map(|i| 1.0 / i as f64).collect();
    let expected = distribution::davies_upper(9.0, &lambda);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                (0..200)
                    .for_each(|_| assert_eq!(distribution::davies_upper(9.0, &lambda), expected))
            });
        }
    });
}

#[test]
fn one_variant_or_none() {
    let (x, z, y) = load_test_datasets();
    let null = NullModel::fit(&x, &y);
    let common = carriers_from_dense(&z)
        .into_iter()
        .max_by_key(Vec::len)
        .unwrap();
    let one = test_variant_set(&null, &[common], None);
    assert!(one.p_value > 0.0 && one.p_value <= 1.0);
    assert_eq!(test_variant_set(&null, &[], None).p_value, 1.0);
}
