//! Integrated haplotype score (iHS) following scikit-allel 1.3.13
//! (`allel.ihs`, `allel.stats.selection.compute_ihh_gaps` and
//! `allel.standardize_by_allele_count`).
//!
//! scikit-allel scans pairwise shared suffix lengths; here extended haplotype
//! homozygosity (EHH) among the carriers of an allele is computed by splitting
//! haplotype clusters site by site away from the core site. Both count the same
//! number of identical carrier pairs at each step, and the integrated
//! haplotype homozygosity (iHH) is accumulated in the same order, so results
//! match scikit-allel. Genotypes come from a haplotype-level
//! [GenotypeMatrix] (rows are sites, columns are haplotypes, `true` is the
//! alternate allele), so there is no missing data.
use crate::error::{IshareError, Result};
use crate::genome::GenomeInfo;
use crate::genotype::common::GenotypeMatrix;
use crate::gmap::GeneticMap;
use crate::vcf::read_vcf_for_genotype_matrix;
use ahash::AHashSet;
use error_stack::*;
use rayon::prelude::*;
use rust_htslib::bcf::{self, record::GenotypeAllele, Read};
use statrs::distribution::{ChiSquared, ContinuousCDF};
use std::ops::Range;
use std::path::Path;

/// Parameters of `allel.ihs`
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IhsParams {
    /// Stop integrating once EHH drops to or below this value
    pub min_ehh: f64,
    /// Sites with minor allele frequency below this value get no score
    /// (they are still used when extending haplotypes from other sites)
    pub min_maf: f64,
    /// Report scores whose EHH does not decay below `min_ehh` before the
    /// first or last site of the chromosome
    pub include_edges: bool,
    /// Rescale distances between sites farther apart than this many bp
    pub gap_scale: Option<u32>,
    /// No score if EHH spans a gap larger than this many bp
    pub max_gap: Option<u32>,
}

impl Default for IhsParams {
    fn default() -> Self {
        Self {
            min_ehh: 0.05,
            min_maf: 0.05,
            include_edges: false,
            gap_scale: Some(20_000),
            max_gap: Some(200_000),
        }
    }
}

/// Integrated haplotype homozygosity of the reference (`ihh0`) and alternate
/// (`ihh1`) alleles at a site; NaN when not computable
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ihh {
    pub ihh0: f64,
    pub ihh1: f64,
}

impl Ihh {
    /// unstandardized iHS: ln(iHH1 / iHH0)
    pub fn score(&self) -> f64 {
        (self.ihh1 / self.ihh0).ln()
    }
}

/// Distances between adjacent sites (length `pos.len() - 1`), as
/// `compute_ihh_gaps` without an accessibility mask: `map_pos` defaults to
/// `pos`; a gap whose physical distance is larger than `gap_scale` is scaled by
/// `gap_scale / physical distance`; a gap whose physical distance is larger
/// than `max_gap` is set to -1.
pub fn compute_ihh_gaps(
    pos: &[u32],
    map_pos: Option<&[f64]>,
    gap_scale: Option<u32>,
    max_gap: Option<u32>,
) -> Vec<f64> {
    let n = pos.len().saturating_sub(1);
    let mut gaps = Vec::with_capacity(n);
    for i in 0..n {
        let physical_gap = pos[i + 1] - pos[i];
        let mut gap = match map_pos {
            Some(m) => m[i + 1] - m[i],
            None => physical_gap as f64,
        };
        if let Some(gap_scale) = gap_scale.filter(|x| *x > 0) {
            if physical_gap > gap_scale {
                gap *= gap_scale as f64 / physical_gap as f64;
            }
        }
        if let Some(max_gap) = max_gap.filter(|x| *x > 0) {
            if physical_gap > max_gap {
                gap = -1.0;
            }
        }
        gaps.push(gap);
    }
    gaps
}

/// iHH in one direction from the core site, for the haplotypes in `carriers`
/// (all carrying the same allele at the core site).
///
/// `others` yields `(row, gap)` for the sites visited in order moving away from
/// the core site, where `gap` is the distance between that site and the
/// previously visited one.
fn ihh_one_direction(
    gm: &GenotypeMatrix,
    carriers: &[u32],
    others: impl Iterator<Item = (usize, f64)>,
    params: &IhsParams,
) -> f64 {
    let n = carriers.len() as u64;
    let n_pairs = n * n.saturating_sub(1) / 2;
    if n_pairs == 0 {
        return f64::NAN;
    }
    let pairs = |k: usize| (k * (k - 1) / 2) as u64;

    let mut ihh = 0.0;
    let mut ehh_prv = 1.0;
    if ehh_prv <= params.min_ehh {
        return 0.0;
    }
    let mut clusters: Vec<Vec<u32>> = vec![carriers.to_vec()];
    let mut next: Vec<Vec<u32>> = vec![];
    for (row, gap) in others {
        let alleles = gm.get_row(row);
        next.clear();
        let mut n_pairs_ident = 0u64;
        for cluster in clusters.iter() {
            let (a1, a0): (Vec<u32>, Vec<u32>) =
                cluster.iter().partition(|h| alleles[**h as usize]);
            for c in [a0, a1] {
                // clusters of one haplotype have no pairs and can not grow again
                if c.len() >= 2 {
                    n_pairs_ident += pairs(c.len());
                    next.push(c);
                }
            }
        }
        std::mem::swap(&mut clusters, &mut next);

        let ehh_cur = n_pairs_ident as f64 / n_pairs as f64;
        if gap < 0.0 {
            return f64::NAN;
        }
        ihh += gap * (ehh_cur + ehh_prv) / 2.0;
        if ehh_cur <= params.min_ehh {
            return ihh;
        }
        ehh_prv = ehh_cur;
    }
    if params.include_edges {
        ihh
    } else {
        f64::NAN
    }
}

/// iHH of both alleles for each site of one chromosome.
///
/// `rows` are the (contiguous, position-sorted) rows of `gm` for the
/// chromosome and `pos` their physical positions; `map_pos` optionally gives
/// genetic positions used as distances instead of `pos`.
pub fn ihh_scan(
    gm: &GenotypeMatrix,
    rows: Range<usize>,
    pos: &[u32],
    map_pos: Option<&[f64]>,
    params: &IhsParams,
) -> Result<Vec<Ihh>> {
    ensure!(
        rows.len() == pos.len(),
        IshareError::Stats
            .into_report()
            .attach("number of rows and positions differ")
    );
    ensure!(
        pos.windows(2).all(|w| w[0] <= w[1]),
        IshareError::Stats
            .into_report()
            .attach("positions are not sorted")
    );
    if let Some(m) = map_pos {
        ensure!(
            m.len() == pos.len(),
            IshareError::Stats
                .into_report()
                .attach("number of genetic and physical positions differ")
        );
        ensure!(
            m.windows(2).all(|w| w[0] <= w[1]),
            IshareError::Stats
                .into_report()
                .attach("genetic positions are not sorted")
        );
    }
    let gaps = compute_ihh_gaps(pos, map_pos, params.gap_scale, params.max_gap);
    let first = rows.start;
    let last = rows.end;

    let res = rows
        .clone()
        .into_par_iter()
        .map(|core| {
            let alleles = gm.get_row(core);
            let mut carriers = [vec![], vec![]];
            for (h, a) in alleles.iter().by_vals().enumerate() {
                carriers[a as usize].push(h as u32);
            }
            let (c0, c1) = (carriers[0].len(), carriers[1].len());
            let maf = if c0 < c1 {
                c0 as f64 / (c0 + c1) as f64
            } else {
                c1 as f64 / (c0 + c1) as f64
            };
            if maf < params.min_maf {
                return Ihh {
                    ihh0: f64::NAN,
                    ihh1: f64::NAN,
                };
            }
            let ihh = |carriers: &[u32]| {
                // toward the first site; gaps[i] is between rows first+i and first+i+1
                let up = (first..core).rev().map(|r| (r, gaps[r - first]));
                // toward the last site
                let down = (core + 1..last).map(|r| (r, gaps[r - first - 1]));
                ihh_one_direction(gm, carriers, up, params)
                    + ihh_one_direction(gm, carriers, down, params)
            };
            Ihh {
                ihh0: ihh(&carriers[0]),
                ihh1: ihh(&carriers[1]),
            }
        })
        .collect();
    Ok(res)
}

/// Bin edges such that each bin holds roughly the same number of values, as
/// `allel.stats.selection.make_similar_sized_bins`
pub fn make_similar_sized_bins(x: &[u32], n: usize) -> Result<Vec<u32>> {
    let mut y = x.to_vec();
    y.sort_unstable();
    let step = y.len().checked_div(n).unwrap_or(0);
    ensure!(
        step > 0,
        IshareError::Stats
            .into_report()
            .attach(format!("too few values ({}) for {n} bins", y.len()))
    );
    let mut bins = vec![y[0]];
    for v in y.iter().skip(step).step_by(step) {
        if *v > *bins.last().unwrap_or(&y[0]) {
            bins.push(*v);
        }
    }
    if let Some(last) = bins.last_mut() {
        *last = y[y.len() - 1];
    }
    Ok(bins)
}

/// Standardize scores within alternate allele count bins, as
/// `allel.standardize_by_allele_count(score, aac, n_bins=n_bins)`: bins are
/// built from sites with a non-NaN score; each score is centred by its bin's
/// mean and scaled by its bin's population standard deviation. Sites not
/// assigned to any bin get NaN.
pub fn standardize_by_allele_count(score: &[f64], aac: &[u32], n_bins: usize) -> Result<Vec<f64>> {
    ensure!(
        score.len() == aac.len(),
        IshareError::Stats
            .into_report()
            .attach("number of scores and allele counts differ")
    );
    let aac_nonan: Vec<u32> = score
        .iter()
        .zip(aac.iter())
        .filter(|(s, _)| !s.is_nan())
        .map(|(_, a)| *a)
        .collect();
    let mut out = vec![f64::NAN; score.len()];
    if aac_nonan.is_empty() {
        return Ok(out);
    }
    let bins = make_similar_sized_bins(&aac_nonan, n_bins)?;
    if bins.len() < 2 {
        return Ok(out);
    }
    let nbins = bins.len() - 1;

    // per-bin mean and std as scipy.stats.binned_statistic: [left, right)
    // except the last bin, which also includes its right edge
    let mut values = vec![vec![]; nbins];
    for (s, a) in score.iter().zip(aac.iter()) {
        if s.is_nan() {
            continue;
        }
        let i = (bins.partition_point(|b| *b <= *a) - 1).min(nbins - 1);
        values[i].push(*s);
    }
    let stats: Vec<(f64, f64)> = values
        .iter()
        .map(|v| {
            let n = v.len() as f64;
            let mean = v.iter().sum::<f64>() / n;
            let var = v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n;
            (mean, var.sqrt())
        })
        .collect();

    // apply to every site, as standardize_by_allele_count assigns sites to bins
    for (i, (s, a)) in score.iter().zip(aac.iter()).enumerate() {
        let a = *a;
        let ibin = (0..nbins).find(|k| {
            let (x1, x2) = (bins[*k], bins[*k + 1]);
            if *k == 0 {
                a < x2
            } else if *k == nbins - 1 {
                a >= x1
            } else {
                (a >= x1) && (a < x2)
            }
        });
        if let Some(k) = ibin {
            let (m, sd) = stats[k];
            out[i] = (s - m) / sd;
        }
    }
    Ok(out)
}

/// Two-sided p-value of a standardized score: 1 - chi2.cdf(z^2, df=1)
pub fn pvalue(std_score: f64) -> f64 {
    match ChiSquared::new(1.0) {
        Ok(d) => 1.0 - d.cdf(std_score * std_score),
        Err(_) => f64::NAN,
    }
}

/// iHS of a site from [ihs_from_vcfs]
#[derive(Debug, Clone, PartialEq)]
pub struct IhsSite {
    pub chrom: String,
    /// 1-based position as in the vcf
    pub pos: u32,
    pub alt_count: u32,
    pub ihh0: f64,
    pub ihh1: f64,
    /// unstandardized iHS
    pub raw: f64,
    /// standardized iHS (NaN if not computable)
    pub std: f64,
    /// [pvalue] of `std`
    pub pvalue: f64,
}

/// Number of genotypes whose two alleles differ and are not phased; iHS needs
/// haplotypes, so such genotypes make the input unusable
pub fn count_unphased_hets(p: impl AsRef<Path>) -> Result<usize> {
    let p = p.as_ref();
    let mut reader = bcf::Reader::from_path(p)
        .change_context(IshareError::Vcf)
        .attach_with(|| format!("cannot create bcf reader from {}", p.display()))?;
    let mut record = reader.empty_record();
    let nsam = reader.header().sample_count() as usize;
    let mut n = 0;
    while let Some(res) = reader.read(&mut record) {
        res.change_context(IshareError::Vcf)
            .attach("cannot parse bcf record")?;
        let gts = record
            .genotypes()
            .change_context(IshareError::Vcf)
            .attach("cannot read FMT/GT field")?;
        for i in 0..nsam {
            if let [a, b @ GenotypeAllele::Unphased(_)] = gts.get(i).as_slice() {
                if a.index() != b.index() {
                    n += 1;
                }
            }
        }
    }
    Ok(n)
}

/// cM at `bp` by linear interpolation between map points in f64, as
/// [GeneticMap::get_cm] (which works in f32): sites are often much closer
/// than f32 resolves at tens of cM
fn interpolate_cm(gmap: &GeneticMap, bp: u32) -> f64 {
    let v = gmap.as_slice();
    let idx = v.partition_point(|e| e.0 <= bp).saturating_sub(1);
    let (x1, y1) = (v[idx].0 as f64, v[idx].1 as f64);
    match v.get(idx + 1) {
        Some(&(x2, y2)) if bp >= v[idx].0 => {
            let (x2, y2) = (x2 as f64, y2 as f64);
            (y1 + (bp as f64 - x1) * (y2 - y1) / (x2 - x1)).clamp(y1, y2)
        }
        _ => y1,
    }
}

/// iHS for all biallelic SNPs of indexed bcf/vcf files with phased genotypes
/// (e.g. one file per chromosome), read with [read_vcf_for_genotype_matrix]:
/// each chromosome is scanned with [ihh_scan], and raw scores of all sites of
/// all files are standardized together with [standardize_by_allele_count].
/// Files with unphased heterozygous genotypes are rejected.
///
/// EHH is integrated over physical distances (bp), or with `use_gmap` over
/// genetic distances (cM) from the chromosomes' genetic maps in `ginfo` (as
/// scikit-allel's `map_pos`); `params.gap_scale` and `params.max_gap` still
/// apply to physical distances.
///
/// Sites with minor allele frequency below `drop_maf` are dropped when
/// reading, so unlike sites below `params.min_maf` they are not used to
/// extend haplotypes either (Python ibdutils' `calc_ihs` dropped sites below
/// 0.01 before calling `allel.ihs`); 0 keeps all sites.
pub fn ihs_from_vcfs(
    paths: &[impl AsRef<Path>],
    ginfo: &GenomeInfo,
    params: &IhsParams,
    use_gmap: bool,
    drop_maf: f64,
    n_bins: usize,
) -> Result<Vec<IhsSite>> {
    let mut res = vec![];
    for p in paths {
        let p = p.as_ref();
        let n = count_unphased_hets(p)?;
        ensure!(
            n == 0,
            IshareError::Vcf.into_report().attach(format!(
                "{n} heterozygous genotypes are not phased in {}; iHS needs phased haplotypes",
                p.display()
            ))
        );
        let (sites, _inds, gm) =
            read_vcf_for_genotype_matrix(&AHashSet::new(), ginfo, p, drop_maf, None)
                .attach_with(|| format!("cannot read genotypes from {}", p.display()))?;
        let gw_pos = sites.get_gw_pos_slice();
        let chrids: Vec<usize> = gw_pos.iter().map(|x| ginfo.to_chr_pos(*x).0).collect();

        // scan each chromosome separately; rows of a chromosome are contiguous
        let mut start = 0;
        while start < gw_pos.len() {
            let chrid = chrids[start];
            let end = start + chrids[start..].partition_point(|c| *c == chrid);
            ensure!(
                !chrids[end..].contains(&chrid),
                IshareError::Vcf.into_report().attach(format!(
                    "records of a chromosome are not contiguous in {}",
                    p.display()
                ))
            );
            let map_pos = if use_gmap {
                let gmap = GeneticMap::from_genome_info_chr(ginfo, chrid)?;
                let chr_start = ginfo.gwstarts[chrid];
                let cm: Vec<f64> = gw_pos[start..end]
                    .iter()
                    .map(|x| interpolate_cm(&gmap, *x - chr_start))
                    .collect();
                Some(cm)
            } else {
                None
            };
            let ihh = ihh_scan(
                &gm,
                start..end,
                &gw_pos[start..end],
                map_pos.as_deref(),
                params,
            )?;
            for (row, x) in (start..end).zip(ihh.iter()) {
                let (_, chrname, chrpos) = ginfo.to_chr_pos(gw_pos[row]);
                res.push(IhsSite {
                    chrom: chrname.to_owned(),
                    pos: chrpos + 1,
                    alt_count: gm.get_row(row).count_ones() as u32,
                    ihh0: x.ihh0,
                    ihh1: x.ihh1,
                    raw: x.score(),
                    std: f64::NAN,
                    pvalue: f64::NAN,
                });
            }
            start = end;
        }
    }

    let raw: Vec<f64> = res.iter().map(|x| x.raw).collect();
    let aac: Vec<u32> = res.iter().map(|x| x.alt_count).collect();
    let std = standardize_by_allele_count(&raw, &aac, n_bins)?;
    for (x, z) in res.iter_mut().zip(std) {
        x.std = z;
        x.pvalue = pvalue(z);
    }
    Ok(res)
}

/// Multiple testing correction of p-values
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum PvalueCorrection {
    None,
    Bonferroni,
    /// Benjamini-Hochberg false discovery rate
    FdrBh,
}

/// Adjusted p-values as statsmodels `multipletests(p, method)[1]` for
/// `bonferroni` and `fdr_bh`
pub fn adjust_pvalues(p: &[f64], method: PvalueCorrection) -> Vec<f64> {
    let n = p.len() as f64;
    match method {
        PvalueCorrection::None => p.to_vec(),
        PvalueCorrection::Bonferroni => p.iter().map(|x| (x * n).min(1.0)).collect(),
        PvalueCorrection::FdrBh => {
            let mut order: Vec<usize> = (0..p.len()).collect();
            order.sort_by(|a, b| p[*a].total_cmp(&p[*b]));
            let mut out = vec![0.0; p.len()];
            let mut running_min = 1.0f64;
            for (rank, i) in order.iter().enumerate().rev() {
                running_min = running_min.min(p[*i] * n / (rank + 1) as f64);
                out[*i] = running_min;
            }
            out
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix(rows: &[&[u8]]) -> GenotypeMatrix {
        let mut gm = GenotypeMatrix::new(rows[0].len());
        for r in rows {
            gm.extend_gt_calls(r.iter().map(|a| *a == 1));
        }
        gm
    }

    #[test]
    fn test_compute_ihh_gaps() {
        let pos = [100, 200, 30_200, 300_000];
        let gaps = compute_ihh_gaps(&pos, None, Some(20_000), Some(200_000));
        assert_eq!(gaps[0], 100.0);
        // 30000 bp gap scaled by 20000 / 30000
        assert!((gaps[1] - 20_000.0).abs() < 1e-9);
        assert_eq!(gaps[2], -1.0);

        let gaps = compute_ihh_gaps(&pos, Some(&[0.0, 0.5, 1.0, 2.0]), None, None);
        assert_eq!(gaps, vec![0.5, 0.5, 1.0]);
    }

    #[test]
    fn test_ihh_by_hand() {
        // core at row 1; carriers of allele 0 at the core: haplotypes 0, 1, 2
        //               h0 h1 h2 h3 h4
        let gm = matrix(&[
            &[0, 0, 1, 1, 1], // row 0: splits {0,1,2} into {0,1},{2}: EHH 1/3
            &[0, 0, 0, 1, 1], // row 1: core
            &[0, 1, 1, 0, 0], // row 2: splits {0,1,2} into {0},{1,2}: EHH 1/3
            &[1, 0, 0, 0, 1], // row 3: splits {1,2} into {1,2}: EHH 1/3
        ]);
        let pos = [0, 10, 30, 60];
        let params = IhsParams {
            min_ehh: 0.5,
            min_maf: 0.0,
            include_edges: false,
            gap_scale: None,
            max_gap: None,
        };
        let res = ihh_scan(&gm, 0..4, &pos, None, &params).unwrap();
        // upstream: 10 * (1/3 + 1) / 2; downstream: 20 * (1/3 + 1) / 2
        let expected = 10.0 * (1.0 / 3.0 + 1.0) / 2.0 + 20.0 * (1.0 / 3.0 + 1.0) / 2.0;
        assert!((res[1].ihh0 - expected).abs() < 1e-12);
        // alternate carriers h3, h4 stay together upstream until row 0 ends the
        // chromosome without EHH decaying: NaN without include_edges
        assert!(res[1].ihh1.is_nan());
        // first site: nothing upstream, so EHH can not decay there
        assert!(res[0].ihh0.is_nan());

        let params = IhsParams {
            include_edges: true,
            ..params
        };
        let res = ihh_scan(&gm, 0..4, &pos, None, &params).unwrap();
        // allele 1 carriers {3,4}: row 0 keeps them together (EHH 1, 10 bp);
        // downstream row 2 keeps them (EHH 1, 20 bp), row 3 splits (EHH 0, 30 bp)
        let expected = 10.0 + 20.0 + 30.0 * 0.5;
        assert!((res[1].ihh1 - expected).abs() < 1e-12);
    }

    #[test]
    fn test_ihh_min_maf_and_large_gap() {
        let gm = matrix(&[&[0, 0, 1, 1], &[0, 0, 0, 1], &[0, 1, 0, 1], &[1, 0, 1, 0]]);
        let params = IhsParams {
            min_ehh: 0.05,
            min_maf: 0.3,
            include_edges: true,
            gap_scale: None,
            max_gap: Some(1000),
        };
        let res = ihh_scan(&gm, 0..4, &[0, 10, 20, 5000], None, &params).unwrap();
        // row 1 has maf 0.25 < 0.3
        assert!(res[1].ihh0.is_nan() && res[1].ihh1.is_nan());
        // row 2 alleles extend to row 3 across a gap over max_gap
        assert!(res[2].ihh0.is_nan());
    }

    #[test]
    fn test_make_similar_sized_bins() {
        let x: Vec<u32> = (0..10).collect();
        assert_eq!(make_similar_sized_bins(&x, 3).unwrap(), vec![0, 3, 6, 9]);
        // repeated values do not create empty bins
        let x = [1, 1, 1, 1, 2, 5];
        assert_eq!(make_similar_sized_bins(&x, 3).unwrap(), vec![1, 5]);
        assert!(make_similar_sized_bins(&[1, 2], 3).is_err());
    }

    #[test]
    fn test_standardize_by_allele_count() {
        let score = [1.0, 3.0, f64::NAN, 10.0, 20.0, 30.0];
        let aac = [1, 1, 1, 5, 5, 6];
        // bins from non-NaN aac [1,1,5,5,6] with n=2: step 2 -> [1, 5, 6]
        let res = standardize_by_allele_count(&score, &aac, 2).unwrap();
        // bin [1,5): mean 2 std 1
        assert_eq!(res[0], -1.0);
        assert_eq!(res[1], 1.0);
        assert!(res[2].is_nan());
        // last bin [5,6]: values 10,20,30: mean 20, population std sqrt(200/3)
        let sd = (200.0f64 / 3.0).sqrt();
        assert!((res[3] - (-10.0 / sd)).abs() < 1e-12);
        assert!((res[5] - (10.0 / sd)).abs() < 1e-12);
    }

    fn assert_close(a: f64, b: f64, what: &str) {
        let ok = (a.is_nan() && b.is_nan()) || (a - b).abs() <= 1e-9 * b.abs().max(1.0);
        assert!(ok, "{what}: {a} vs {b}");
    }

    /// compare with scikit-allel outputs in testdata/dir004 (see make_golden.py)
    #[test]
    fn test_ihs_matches_scikit_allel() {
        use std::path::PathBuf;

        let testdata = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata");
        let ginfo = GenomeInfo::from_toml_file(testdata.join("dir001/genome.toml")).unwrap();
        let paths: Vec<PathBuf> = (1..=3)
            .map(|i| testdata.join(format!("dir004/ihs_chr{i}.bcf")))
            .collect();
        let res = ihs_from_vcfs(&paths, &ginfo, &IhsParams::default(), false, 0.0, 50).unwrap();

        let golden = std::fs::read_to_string(testdata.join("dir004/ihs_allel.tsv")).unwrap();
        let lines: Vec<&str> = golden.lines().skip(1).collect();
        assert_eq!(lines.len(), res.len());
        for (x, line) in res.iter().zip(lines.iter()) {
            let f: Vec<&str> = line.split('\t').collect();
            assert_eq!(
                (f[0], f[1].parse::<u32>().unwrap()),
                (x.chrom.as_str(), x.pos)
            );
            assert_eq!(f[2].parse::<u32>().unwrap(), x.alt_count);
            assert_close(x.raw, f[3].parse().unwrap(), "raw iHS");
            assert_close(x.std, f[4].parse().unwrap(), "standardized iHS");
            assert_close(x.pvalue, f[5].parse().unwrap(), "p-value");
        }
    }

    #[test]
    fn test_ihs_drop_maf() {
        use std::path::PathBuf;

        let testdata = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata");
        let ginfo = GenomeInfo::from_toml_file(testdata.join("dir001/genome.toml")).unwrap();
        let paths: Vec<PathBuf> = (1..=3)
            .map(|i| testdata.join(format!("dir004/ihs_chr{i}.bcf")))
            .collect();
        let params = IhsParams::default();
        let all = ihs_from_vcfs(&paths, &ginfo, &params, false, 0.0, 50).unwrap();
        let kept = ihs_from_vcfs(&paths, &ginfo, &params, false, 0.1, 50).unwrap();
        // dir004 has 500 samples, so 1000 haplotypes
        let common = |x: &IhsSite| x.alt_count >= 100 && x.alt_count <= 900;
        let expected: Vec<(&str, u32)> = all
            .iter()
            .filter(|x| common(x))
            .map(|x| (x.chrom.as_str(), x.pos))
            .collect();
        assert!(!expected.is_empty() && expected.len() < all.len());
        let got: Vec<(&str, u32)> = kept.iter().map(|x| (x.chrom.as_str(), x.pos)).collect();
        assert_eq!(got, expected);
        // without the rare sites, haplotypes extend differently
        assert!(kept.iter().any(|x| x.std.is_finite()));
    }

    #[test]
    fn test_ihs_use_gmap() {
        use std::path::PathBuf;

        let testdata = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata");
        let ginfo = GenomeInfo::from_toml_file(testdata.join("dir001/genome.toml")).unwrap();
        let paths: Vec<PathBuf> = (1..=3)
            .map(|i| testdata.join(format!("dir004/ihs_chr{i}.bcf")))
            .collect();
        let params = IhsParams::default();
        let bp = ihs_from_vcfs(&paths, &ginfo, &params, false, 0.0, 50).unwrap();
        let cm = ihs_from_vcfs(&paths, &ginfo, &params, true, 0.0, 50).unwrap();
        // dir001 maps have a constant rate: iHH of both alleles are scaled by
        // the same factor, which cancels in the score
        assert_eq!(bp.len(), cm.len());
        let i = bp.iter().position(|x| x.ihh0.is_finite()).unwrap();
        let ratio = cm[i].ihh0 / bp[i].ihh0;
        assert!((ratio - 100.0 / 1_499_999.0).abs() < 1e-9, "{ratio}");
        for (a, b) in bp.iter().zip(cm.iter()) {
            assert_eq!((&a.chrom, a.pos), (&b.chrom, b.pos));
            assert!(
                (a.std.is_nan() && b.std.is_nan()) || (a.std - b.std).abs() < 1e-6,
                "{} vs {}",
                a.std,
                b.std
            );
        }
    }

    #[test]
    fn test_interpolate_cm() {
        let gmap = GeneticMap::from_vec(vec![(0, 0.0), (1000, 1.0), (3000, 5.0)]);
        assert_eq!(interpolate_cm(&gmap, 0), 0.0);
        assert_eq!(interpolate_cm(&gmap, 500), 0.5);
        assert_eq!(interpolate_cm(&gmap, 1000), 1.0);
        assert_eq!(interpolate_cm(&gmap, 2000), 3.0);
        assert_eq!(interpolate_cm(&gmap, 3000), 5.0);
        assert_eq!(interpolate_cm(&gmap, 4000), 5.0);
        let gmap = GeneticMap::from_vec(vec![(100, 0.5), (200, 1.5)]);
        assert_eq!(interpolate_cm(&gmap, 50), 0.5);
        assert!((interpolate_cm(&gmap, 101) - 0.51).abs() < 1e-12);
    }

    #[test]
    fn test_unphased_het_is_rejected() {
        let tmp = tempfile::tempdir().unwrap();
        let vcf = tmp.path().join("x.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1500000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n\
             chr1\t10\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0|1\n\
             chr1\t20\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\t1/1\n",
        )
        .unwrap();
        // homozygous unphased genotypes are fine; only the 0/1 counts
        assert_eq!(count_unphased_hets(&vcf).unwrap(), 1);
    }

    #[test]
    fn test_adjust_pvalues_matches_statsmodels() {
        let p = [0.01, 0.04, 0.03, 0.2, 0.001];
        let close = |a: &[f64], b: &[f64]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12);
        let bonf = adjust_pvalues(&p, PvalueCorrection::Bonferroni);
        assert!(close(&bonf, &[0.05, 0.2, 0.15, 1.0, 0.005]));
        let bh = adjust_pvalues(&p, PvalueCorrection::FdrBh);
        assert!(close(&bh, &[0.025, 0.05, 0.05, 0.2, 0.005]));
        assert_eq!(adjust_pvalues(&p, PvalueCorrection::None), p.to_vec());
    }

    #[test]
    fn test_pvalue() {
        assert!((pvalue(0.0) - 1.0).abs() < 1e-12);
        // two-sided normal p-value at 1.959964 is 0.05
        assert!((pvalue(1.959964) - 0.05).abs() < 1e-6);
    }
}
