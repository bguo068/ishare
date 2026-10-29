//! IBD filtering for selection correction, ported from ibdfilter
//! (https://github.com/bguo068/ibdfilter) with these changes:
//!
//! - every sampling point of a chromosome is used when finding peaks
//!   (ibdfilter skips the last one);
//! - peaks are removed using their exact bounds (ibdfilter also drops one bp
//!   after each peak and the first bp of each chromosome);
//! - pruning resolves ties in relatedness degree by the smallest sample index;
//! - after splitting chromosomes at removed peaks, contigs are joined without
//!   a gap in cM, as [GeneticMap::from_genome_info] joins chromosomes.
//!
//! Positions are genome-wide 0-based bp ([GenomeInfo]). IBD segments, peaks and
//! kept regions are closed intervals `[s, e]`.
use crate::error::{IshareError, Result};
use crate::genome::GenomeInfo;
use crate::gmap::GeneticMap;
use crate::indiv::Individuals;
use crate::share::ibd::ibdseg::IbdSeg;
use ahash::{HashMap, HashMapExt, HashSet, HashSetExt};
use error_stack::*;
use slice_group_by::GroupBy;
use std::io::Write;
use std::path::Path;

/// Choose samples to remove so no related pair is left: repeatedly remove the
/// sample with the most related pairs, breaking ties by the smallest sample
/// index so results do not depend on hash map iteration order
pub fn get_samples_to_remove(mut related_pairs: Vec<(u32, u32)>) -> HashSet<u32> {
    let mut removed = HashSet::new();
    let mut degree = HashMap::<u32, u32>::with_capacity(related_pairs.len() * 2);

    while !related_pairs.is_empty() {
        degree.clear();
        for (i, j) in related_pairs.iter() {
            *degree.entry(*i).or_insert(0) += 1;
            *degree.entry(*j).or_insert(0) += 1;
        }
        let target = get_sample_with_largest_degree(&degree);
        related_pairs.retain(|(i, j)| (*i != target) && (*j != target));
        removed.insert(target);
    }
    removed
}

/// Ties are broken by the smallest sample index
fn get_sample_with_largest_degree(degree: &HashMap<u32, u32>) -> u32 {
    degree
        .iter()
        .max_by_key(|(k, v)| (**v, std::cmp::Reverse(**k)))
        .map(|(k, _)| *k)
        .unwrap_or(0)
}

/// Remove segments shorter than `min_cm`
pub fn remove_short_segments(segs: &mut Vec<IbdSeg>, gmap: &GeneticMap, min_cm: f32) {
    segs.retain(|seg| seg.get_seg_len_cm(gmap) >= min_cm);
}

/// Remove all segments of the samples chosen by [get_samples_to_remove] from
/// sample pairs whose total IBD (sum over their segments) is at least
/// `min_total_cm`. Returns the removed sample indices.
pub fn prune_high_relatedness(
    segs: &mut Vec<IbdSeg>,
    gmap: &GeneticMap,
    min_total_cm: f32,
) -> HashSet<u32> {
    let filter = TotalIbdFilter {
        min_total_cm: Some(min_total_cm as f64),
        ..Default::default()
    };
    let related: Vec<(u32, u32)> = pair_total_ibd(segs, gmap, &filter)
        .into_iter()
        .map(|(pair, _)| pair)
        .collect();
    let removed = get_samples_to_remove(related);
    segs.retain(|seg| {
        let (i, j) = seg.individual_pair();
        !removed.contains(&i) && !removed.contains(&j)
    });
    removed
}

/// Bounds on segment length and pair total IBD for [pair_total_ibd] and
/// [total_ibd_matrix], as the arguments of Python ibdutils' `make_ibd_matrix`:
/// segments with `min_seg_cm <= cM < max_seg_cm` are summed, and pairs with
/// `min_total_cm <= total < max_total_cm` are kept. `None` is no bound.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct TotalIbdFilter {
    pub min_seg_cm: Option<f32>,
    pub max_seg_cm: Option<f32>,
    pub min_total_cm: Option<f64>,
    pub max_total_cm: Option<f64>,
}

impl TotalIbdFilter {
    fn keep_seg(&self, cm: f32) -> bool {
        self.min_seg_cm.is_none_or(|x| cm >= x) && self.max_seg_cm.is_none_or(|x| cm < x)
    }
    fn keep_total(&self, tot: f64) -> bool {
        self.min_total_cm.is_none_or(|x| tot >= x) && self.max_total_cm.is_none_or(|x| tot < x)
    }
}

/// Total IBD (cM) of each individual pair `(i, j)` from
/// [IbdSeg::individual_pair], within the bounds of `filter`, sorted by pair.
///
/// This is ibdfilter's `calculate_gw_total_ibd_matrix` and Python ibdutils'
/// `make_ibd_matrix` as a list of non-zero pairs. Segments are summed as
/// given; merge diploid IBD first for sample-level totals of non-overlapping
/// segments.
pub fn pair_total_ibd(
    segs: &[IbdSeg],
    gmap: &GeneticMap,
    filter: &TotalIbdFilter,
) -> Vec<((u32, u32), f64)> {
    let mut totals = HashMap::<(u32, u32), f64>::new();
    for seg in segs.iter() {
        let cm = seg.get_seg_len_cm(gmap);
        if filter.keep_seg(cm) {
            *totals.entry(seg.individual_pair()).or_insert(0.0) += cm as f64;
        }
    }
    let mut v: Vec<((u32, u32), f64)> = totals
        .into_iter()
        .filter(|(_, tot)| filter.keep_total(*tot))
        .collect();
    v.sort_unstable_by_key(|x| x.0);
    v
}

/// Indices of samples sharing at least one segment, sorted
pub fn samples_sharing_ibd(segs: &[IbdSeg]) -> Vec<u32> {
    let mut v: Vec<u32> = segs
        .iter()
        .flat_map(|seg| {
            let (i, j) = seg.individual_pair();
            [i, j]
        })
        .collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// Symmetric matrix of total IBD (cM) between samples, with zeros on the
/// diagonal and for pairs left out by the filter
#[derive(Debug, Clone, PartialEq)]
pub struct TotalIbdMatrix {
    /// sample indices of the rows and columns
    pub samples: Vec<u32>,
    /// row-major values, `samples.len()` x `samples.len()`
    pub values: Vec<f64>,
}

impl TotalIbdMatrix {
    pub fn get(&self, row: usize, col: usize) -> f64 {
        self.values[row * self.samples.len() + col]
    }

    /// Write as a tab-separated table (bgzipped if `path` ends with `.gz`)
    /// with a header `Sample` followed by sample names and one row per
    /// sample, which pandas reads with `read_csv(path, sep="\t", index_col=0)`
    pub fn write_tsv(&self, inds: &Individuals, path: impl AsRef<Path>) -> Result<()> {
        use rust_htslib::bgzf;
        let path = path.as_ref();
        let mut f: Box<dyn Write> = match path.extension().is_some_and(|x| x == "gz") {
            true => Box::new(std::io::BufWriter::new(
                bgzf::Writer::from_path(path)
                    .map_err(Box::new)
                    .change_context(IshareError::Io)?,
            )),
            false => Box::new(std::io::BufWriter::new(
                std::fs::File::create(path).change_context(IshareError::Io)?,
            )),
        };
        let names = inds.v();
        write!(f, "Sample").change_context(IshareError::Io)?;
        for i in self.samples.iter() {
            write!(f, "\t{}", names[*i as usize]).change_context(IshareError::Io)?;
        }
        writeln!(f).change_context(IshareError::Io)?;
        let n = self.samples.len();
        for (r, i) in self.samples.iter().enumerate() {
            write!(f, "{}", names[*i as usize]).change_context(IshareError::Io)?;
            for v in self.values[r * n..(r + 1) * n].iter() {
                write!(f, "\t{v}").change_context(IshareError::Io)?;
            }
            writeln!(f).change_context(IshareError::Io)?;
        }
        f.flush().change_context(IshareError::Io)
    }
}

/// Total IBD matrix over `samples` (e.g. [samples_sharing_ibd]) for network
/// clustering such as infomap, as Python ibdutils' `make_ibd_matrix`; pairs
/// with a sample not in `samples` are ignored
pub fn total_ibd_matrix(
    segs: &[IbdSeg],
    gmap: &GeneticMap,
    samples: &[u32],
    filter: &TotalIbdFilter,
) -> TotalIbdMatrix {
    let index: HashMap<u32, usize> = samples.iter().enumerate().map(|(k, i)| (*i, k)).collect();
    let n = samples.len();
    let mut values = vec![0.0; n * n];
    for ((i, j), tot) in pair_total_ibd(segs, gmap, filter) {
        if let (Some(r), Some(c)) = (index.get(&i), index.get(&j)) {
            values[r * n + c] = tot;
            values[c * n + r] = tot;
        }
    }
    TotalIbdMatrix {
        samples: samples.to_vec(),
        values,
    }
}

/// Sampling points every `step` bp from the start of each chromosome, before
/// its last bp
pub fn sampling_points(ginfo: &GenomeInfo, step: u32) -> Vec<u32> {
    let mut sp = vec![];
    for (gwstart, chrlen) in ginfo.gwstarts.iter().zip(ginfo.chromsize.iter()) {
        sp.extend((*gwstart..(*gwstart + *chrlen - 1)).step_by(step as usize));
    }
    sp
}

/// Number of segments covering each (sorted) sampling point; a segment
/// `[s, e]` covers points `p` with `s <= p <= e`
pub fn coverage(segs: &[IbdSeg], sp: &[u32]) -> Vec<u32> {
    let mut cov = vec![0u32; sp.len()];
    for seg in segs {
        let i = sp.partition_point(|x| *x < seg.s);
        let j = sp.partition_point(|x| *x <= seg.e);
        cov[i..j].iter_mut().for_each(|x| *x += 1);
    }
    cov
}

/// A region of excess IBD coverage
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IbdPeak {
    /// first sampling point in the peak
    pub start: u32,
    /// last sampling point in the peak
    pub end: u32,
    /// number of selection test hits within `[start, end]`
    pub num_hits: u32,
    /// excess coverage in the peak over the chromosome's non-peak mean,
    /// relative to the chromosome's total non-peak-mean coverage
    pub impact_index: f64,
}

/// linear interpolation quantile of sorted values (numpy's default method)
fn quantile(sorted: &[u32], q: f64) -> f64 {
    let pos = q * (sorted.len() - 1) as f64;
    let idx = pos.floor() as usize;
    let mut v = sorted[idx] as f64;
    if idx + 1 < sorted.len() {
        v += (pos - idx as f64) * (sorted[idx + 1] - sorted[idx]) as f64;
    }
    v
}

/// mean and population standard deviation of the values in
/// `[quantile(trim), quantile(1 - trim))`; NaN if no value is in range
fn trimmed_mean_std(sorted: &[u32], trim: f64) -> (f64, f64) {
    let lo = quantile(sorted, trim);
    let hi = quantile(sorted, 1.0 - trim);
    let v: Vec<f64> = sorted
        .iter()
        .map(|x| *x as f64)
        .filter(|x| (*x >= lo) && (*x < hi))
        .collect();
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let var = v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / n;
    (mean, var.sqrt())
}

/// Find peaks of IBD coverage on each chromosome.
///
/// A core region is a run of sampling points with coverage above the
/// chromosome's `trim`-trimmed mean plus `n_std` trimmed standard deviations;
/// it is extended in both directions while coverage stays above the
/// chromosome median, and overlapping extended regions are merged.
/// `hits` are genome-wide positions of selection test hits (any order).
pub fn find_peaks(
    sp: &[u32],
    cov: &[u32],
    ginfo: &GenomeInfo,
    hits: &[u32],
    trim: f64,
    n_std: f64,
) -> Result<Vec<IbdPeak>> {
    ensure!(
        sp.len() == cov.len(),
        IshareError::Ibd
            .into_report()
            .attach("number of sampling points and coverage values differ")
    );
    ensure!(
        (0.0..0.5).contains(&trim),
        IshareError::Ibd
            .into_report()
            .attach(format!("trim proportion {trim} is not in [0, 0.5)"))
    );
    let mut hits = hits.to_vec();
    hits.sort_unstable();

    let mut gw_peaks = vec![];
    for (gwstart, chrlen) in ginfo.gwstarts.iter().zip(ginfo.chromsize.iter()) {
        let s_idx = sp.partition_point(|x| *x < *gwstart);
        let e_idx = sp.partition_point(|x| *x < *gwstart + *chrlen);
        if s_idx == e_idx {
            continue;
        }
        let sp = &sp[s_idx..e_idx];
        let cov = &cov[s_idx..e_idx];
        let n = cov.len();

        let mut sorted = cov.to_vec();
        sorted.sort_unstable();
        let median = quantile(&sorted, 0.5);
        let (mean, std) = trimmed_mean_std(&sorted, trim);
        let threshold = mean + n_std * std;

        let in_core: Vec<(usize, bool)> = cov
            .iter()
            .enumerate()
            .map(|(i, c)| (i, *c as f64 > threshold))
            .collect();
        let mut bounds: Vec<(usize, usize)> = vec![];
        for grp in in_core.linear_group_by_key(|x| x.1).filter(|grp| grp[0].1) {
            let mut s = grp[0].0;
            let mut e = grp[grp.len() - 1].0;
            while (s > 0) && (cov[s - 1] as f64 > median) {
                s -= 1;
            }
            while (e < n - 1) && (cov[e + 1] as f64 > median) {
                e += 1;
            }
            match bounds.last_mut() {
                Some(last) if last.1 >= s => last.1 = last.1.max(e),
                _ => bounds.push((s, e)),
            }
        }

        let mut peaks: Vec<IbdPeak> = bounds
            .iter()
            .map(|(s, e)| {
                let (start, end) = (sp[*s], sp[*e]);
                let num_hits = (hits.partition_point(|x| *x <= end)
                    - hits.partition_point(|x| *x < start)) as u32;
                IbdPeak {
                    start,
                    end,
                    num_hits,
                    impact_index: 0.0,
                }
            })
            .collect();

        // impact index relative to mean coverage outside peaks
        let in_any_peak = |i: usize| bounds.iter().any(|(s, e)| (*s <= i) && (i <= *e));
        let (mut n_out, mut tot_out) = (0.0f64, 0.0f64);
        for (i, c) in cov.iter().enumerate() {
            if !in_any_peak(i) {
                n_out += 1.0;
                tot_out += *c as f64;
            }
        }
        let baseline = tot_out / n_out;
        for (peak, (s, e)) in peaks.iter_mut().zip(bounds.iter()) {
            let n_in = (e - s + 1) as f64;
            let tot_in: f64 = cov[*s..=*e].iter().map(|c| *c as f64).sum();
            peak.impact_index = (tot_in - n_in * baseline) / (baseline * n as f64);
        }
        gw_peaks.extend(peaks);
    }
    Ok(gw_peaks)
}

/// Peaks with at least `min_hits` selection test hits and an impact index of
/// at least `min_impact`
pub fn select_peaks(peaks: &[IbdPeak], min_hits: u32, min_impact: f64) -> Vec<IbdPeak> {
    peaks
        .iter()
        .filter(|p| (p.num_hits >= min_hits) && (p.impact_index >= min_impact))
        .copied()
        .collect()
}

/// Regions of each chromosome outside the given peaks, as sorted closed
/// intervals. Regions shorter than 2 bp are dropped as no segment fits in them.
pub fn regions_to_keep(ginfo: &GenomeInfo, peaks: &[IbdPeak]) -> Vec<(u32, u32)> {
    let mut peaks: Vec<(u32, u32)> = peaks.iter().map(|p| (p.start, p.end)).collect();
    peaks.sort_unstable();
    let mut keep = vec![];
    let mut push = |s: u32, e: u32| {
        if e > s {
            keep.push((s, e));
        }
    };
    for (gwstart, chrlen) in ginfo.gwstarts.iter().zip(ginfo.chromsize.iter()) {
        let chr_end = *gwstart + *chrlen - 1;
        let mut cur = *gwstart;
        for (ps, pe) in peaks.iter() {
            if (*pe < cur) || (*ps > chr_end) {
                continue;
            }
            if *ps > cur {
                push(cur, *ps - 1);
            }
            cur = cur.max(*pe + 1);
        }
        if cur <= chr_end {
            push(cur, chr_end);
        }
    }
    keep
}

/// Cut segments to the parts inside the (sorted, non-overlapping) kept regions
pub fn clip_segments(segs: &[IbdSeg], keep: &[(u32, u32)]) -> Vec<IbdSeg> {
    let mut out = vec![];
    for seg in segs {
        let first = keep.partition_point(|r| r.1 < seg.s);
        for (rs, re) in keep[first..].iter().take_while(|r| r.0 <= seg.e) {
            let mut piece = *seg;
            piece.s = seg.s.max(*rs);
            piece.e = seg.e.min(*re);
            if piece.s < piece.e {
                out.push(piece);
            }
        }
    }
    out
}

/// Make each kept region a contig of its own: contigs are concatenated in
/// order, named `{chromosome}_{first bp of the region (1-based)}`, and their
/// genetic maps are copied from `gmap` and joined without a gap in cM.
/// Segments (each within one kept region, e.g. from [clip_segments]) are moved
/// to the new coordinates.
pub fn split_at_regions(
    ginfo: &GenomeInfo,
    gmap: &GeneticMap,
    keep: &[(u32, u32)],
    segs: &[IbdSeg],
) -> Result<(GenomeInfo, GeneticMap, Vec<IbdSeg>)> {
    let mut chromsize = vec![];
    let mut chromnames = vec![];
    let mut idx = HashMap::new();
    let mut gwstarts = vec![];
    let mut points: Vec<(u32, f32)> = vec![];
    let old_points = gmap.as_slice();

    let mut new_start = 0u32;
    let mut new_start_cm = 0.0f32;
    for (i, (s, e)) in keep.iter().enumerate() {
        let (_, chrname, chrpos) = ginfo.to_chr_pos(*s);
        let name = format!("{chrname}_{}", chrpos + 1);
        idx.insert(name.clone(), i);
        chromnames.push(name);
        chromsize.push(*e - *s + 1);
        gwstarts.push(new_start);

        let s_cm = gmap.get_cm(*s);
        let e_cm = gmap.get_cm(*e);
        points.push((new_start, new_start_cm));
        let first = old_points.partition_point(|p| p.0 <= *s);
        for (bp, cm) in old_points[first..].iter().take_while(|p| p.0 < *e) {
            points.push((*bp - *s + new_start, *cm - s_cm + new_start_cm));
        }
        points.push((*e - *s + new_start, e_cm - s_cm + new_start_cm));

        new_start += *e - *s + 1;
        new_start_cm += e_cm - s_cm;
    }

    let mut new_segs = Vec::with_capacity(segs.len());
    for seg in segs {
        let i = keep.partition_point(|r| r.1 < seg.s);
        ensure!(
            (i < keep.len()) && (keep[i].0 <= seg.s) && (seg.e <= keep[i].1),
            IshareError::Ibd
                .into_report()
                .attach(format!("segment {seg:?} is not within one kept region"))
        );
        let mut new_seg = *seg;
        new_seg.s = seg.s - keep[i].0 + gwstarts[i];
        new_seg.e = seg.e - keep[i].0 + gwstarts[i];
        new_segs.push(new_seg);
    }

    let new_ginfo = GenomeInfo::new_from_parts(
        format!("{}_rmpeaks", ginfo.name),
        chromsize,
        chromnames,
        idx,
        gwstarts,
    );
    Ok((new_ginfo, GeneticMap::from_vec(points), new_segs))
}

/// hap-IBD haplotype index of an [IbdSeg] haplotype code: 1 and 2 for the two
/// haplotypes, 0 for merged diploid segments and haploid genomes
pub fn hapibd_hap(code: u8) -> u8 {
    match code {
        0 => 1,
        1 => 2,
        _ => 0,
    }
}

/// Write IBDNe input files: segments in hap-IBD format (bgzipped; 1-based
/// positions, readable back by [crate::share::ibd::ibdset::IbdSet::read_hapibd_file])
/// and a PLINK map with the genetic map points of each chromosome
pub fn write_ibdne_input(
    segs: &[IbdSeg],
    ginfo: &GenomeInfo,
    gmap: &GeneticMap,
    inds: &Individuals,
    ibd_path: impl AsRef<Path>,
    map_path: impl AsRef<Path>,
) -> Result<()> {
    use rust_htslib::bgzf;
    let names = inds.v();
    let mut ibd_file = bgzf::Writer::from_path(ibd_path.as_ref())
        .map(std::io::BufWriter::new)
        .map_err(Box::new)
        .change_context(IshareError::Io)?;
    for seg in segs {
        let (i, m, j, n) = seg.haplotype_pair();
        let (chrid, chrname, s) = ginfo.to_chr_pos(seg.s);
        let e = seg.e - ginfo.gwstarts[chrid];
        let cm = seg.get_seg_len_cm(gmap);
        writeln!(
            ibd_file,
            "{}\t{}\t{}\t{}\t{chrname}\t{}\t{}\t{cm}",
            names[i as usize],
            hapibd_hap(m),
            names[j as usize],
            hapibd_hap(n),
            s + 1,
            e + 1,
        )
        .change_context(IshareError::Io)?;
    }
    ibd_file.flush().change_context(IshareError::Io)?;

    let mut map_file = std::fs::File::create(map_path.as_ref())
        .map(std::io::BufWriter::new)
        .change_context(IshareError::Io)?;
    let points = gmap.as_slice();
    for (chrid, chrname) in ginfo.chromnames.iter().enumerate() {
        let gwstart = ginfo.gwstarts[chrid];
        let gwend = gwstart + ginfo.chromsize[chrid];
        let start_cm = gmap.get_cm(gwstart);
        let first = points.partition_point(|p| p.0 < gwstart);
        for (bp, cm) in points[first..].iter().take_while(|p| p.0 < gwend) {
            writeln!(
                map_file,
                "{chrname} . {} {}",
                cm - start_cm,
                bp - gwstart + 1
            )
            .change_context(IshareError::Io)?;
        }
    }
    map_file.flush().change_context(IshareError::Io)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// two chromosomes of 1000 bp, 10 cM each
    fn genome() -> (GenomeInfo, GeneticMap) {
        let mut idx = HashMap::new();
        idx.insert("c1".to_owned(), 0);
        idx.insert("c2".to_owned(), 1);
        let ginfo = GenomeInfo::new_from_parts(
            "g".to_owned(),
            vec![1000, 1000],
            vec!["c1".to_owned(), "c2".to_owned()],
            idx,
            vec![0, 1000],
        );
        let gmap = GeneticMap::from_vec(vec![(0, 0.0), (999, 10.0), (1000, 10.0), (1999, 20.0)]);
        (ginfo, gmap)
    }

    fn seg(i: u32, j: u32, s: u32, e: u32) -> IbdSeg {
        let mut seg = IbdSeg::new(i, 3, j, 3, s, e, 0);
        seg.normalized();
        seg
    }

    /// golden outputs from ibdfilter on testdata/dir001 (see
    /// testdata/dir004/make_golden.py); each stage starts from the oracle's
    /// own input for that stage
    mod golden {
        use super::*;
        use crate::share::ibd::ibdset::IbdSet;
        use std::io::Read;
        use std::path::PathBuf;
        use std::sync::Arc;

        fn testdata() -> PathBuf {
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata")
        }

        fn dir001_genome() -> (GenomeInfo, GeneticMap) {
            let ginfo = GenomeInfo::from_toml_file(testdata().join("dir001/genome.toml")).unwrap();
            let gmap = GeneticMap::from_genome_info(&ginfo).unwrap();
            (ginfo, gmap)
        }

        fn read_text(name: &str) -> String {
            let mut s = String::new();
            rust_htslib::bgzf::Reader::from_path(testdata().join("dir004").join(name))
                .unwrap()
                .read_to_string(&mut s)
                .unwrap();
            s
        }

        fn rows(name: &str) -> Vec<Vec<f64>> {
            read_text(name)
                .lines()
                .skip(1)
                .map(|l| l.split('\t').map(|x| x.parse().unwrap()).collect())
                .collect()
        }

        fn read_segs(name: &str) -> Vec<IbdSeg> {
            let mut v: Vec<IbdSeg> = rows(name)
                .iter()
                .map(|r| seg(r[0] as u32, r[1] as u32, r[2] as u32, r[3] as u32))
                .collect();
            v.sort();
            v
        }

        fn read_peaks() -> Vec<IbdPeak> {
            rows("peaks.tsv")
                .iter()
                .map(|r| IbdPeak {
                    start: r[0] as u32,
                    end: r[1] as u32,
                    num_hits: r[2] as u32,
                    impact_index: r[3],
                })
                .collect()
        }

        #[test]
        fn test_prune_matches_ibdfilter() {
            let (ginfo, gmap) = dir001_genome();
            let names: Vec<String> = (0..1000).map(|i| i.to_string()).collect();
            let inds = Individuals::from_str_iter(names.iter().map(|x| x.as_str()));
            let mut ibd = IbdSet::new(Arc::new(gmap.clone()), Arc::new(ginfo), Arc::new(inds));
            ibd.read_tskibd_dir(testdata().join("dir001/ibd_tskibd"))
                .unwrap();
            let mut segs = ibd.into_vec();
            remove_short_segments(&mut segs, &gmap, 2.0);
            prune_high_relatedness(&mut segs, &gmap, 150.0);
            segs.sort();
            assert_eq!(segs, read_segs("segs_pruned.tsv.gz"));
        }

        /// ibdfilter accumulates totals in f32
        fn assert_pairs_match(segs_name: &str, pairs_name: &str) {
            let (_, gmap) = dir001_genome();
            let filter = TotalIbdFilter {
                min_seg_cm: Some(2.0),
                min_total_cm: Some(2.0),
                ..Default::default()
            };
            let res = pair_total_ibd(&read_segs(segs_name), &gmap, &filter);
            let expected = rows(pairs_name);
            assert_eq!(res.len(), expected.len());
            for (((i, j), tot), r) in res.iter().zip(expected.iter()) {
                assert_eq!((*i, *j), (r[0] as u32, r[1] as u32));
                assert!((tot - r[2]).abs() < 1e-3, "({i}, {j}): {tot} vs {}", r[2]);
            }
        }

        #[test]
        fn test_total_ibd_matrix_matches_ibdfilter() {
            let (_, gmap) = dir001_genome();
            let segs = read_segs("segs_pruned.tsv.gz");
            let filter = TotalIbdFilter {
                min_seg_cm: Some(2.0),
                min_total_cm: Some(2.0),
                ..Default::default()
            };
            let samples = samples_sharing_ibd(&segs);
            assert_eq!(samples.len(), 1000);
            let m = total_ibd_matrix(&segs, &gmap, &samples, &filter);
            let expected = rows("pairs_pruned.tsv.gz");
            for r in expected.iter() {
                // sample index equals the row/column index here (ids 0..999)
                let (i, j) = (r[0] as usize, r[1] as usize);
                assert!((m.get(i, j) - r[2]).abs() < 1e-3);
                assert_eq!(m.get(i, j), m.get(j, i));
            }
            let n_nonzero = m.values.iter().filter(|x| **x != 0.0).count();
            assert_eq!(n_nonzero, 2 * expected.len());
        }

        #[test]
        fn test_pair_total_ibd_matches_ibdfilter() {
            assert_pairs_match("segs_pruned.tsv.gz", "pairs_pruned.tsv.gz");
            assert_pairs_match("segs_rmpeaks.tsv.gz", "pairs_rmpeaks.tsv.gz");
        }

        #[test]
        fn test_coverage_matches_ibdfilter() {
            let (ginfo, _) = dir001_genome();
            let segs = read_segs("segs_pruned.tsv.gz");
            let sp = sampling_points(&ginfo, 150);
            let golden = rows("cov_orig.tsv");
            let golden_sp: Vec<u32> = golden.iter().map(|r| r[0] as u32).collect();
            let golden_cov: Vec<u32> = golden.iter().map(|r| r[1] as u32).collect();
            assert_eq!(sp, golden_sp);
            assert_eq!(coverage(&segs, &sp), golden_cov);
        }

        #[test]
        fn test_find_peaks_matches_ibdfilter() {
            let (ginfo, _) = dir001_genome();
            let golden = rows("cov_orig.tsv");
            let sp: Vec<u32> = golden.iter().map(|r| r[0] as u32).collect();
            let cov: Vec<u32> = golden.iter().map(|r| r[1] as u32).collect();
            let hits: Vec<u32> = read_text("peaks_hits.txt")
                .lines()
                .map(|l| l.parse().unwrap())
                .collect();
            let peaks = find_peaks(&sp, &cov, &ginfo, &hits, 0.05, 2.0).unwrap();
            let expected = read_peaks();
            assert_eq!(peaks.len(), expected.len());
            for (p, q) in peaks.iter().zip(expected.iter()) {
                assert_eq!((p.start, p.end, p.num_hits), (q.start, q.end, q.num_hits));
                // ibdfilter leaves out the last sampling point of each
                // chromosome, which shifts the baseline slightly
                let rel = (p.impact_index - q.impact_index).abs() / q.impact_index;
                assert!(rel < 2e-3, "{p:?} vs {q:?}");
            }
        }

        #[test]
        fn test_remove_peaks_matches_ibdfilter() {
            let (ginfo, gmap) = dir001_genome();
            let segs = read_segs("segs_pruned.tsv.gz");
            let selected = select_peaks(&read_peaks(), 1, 0.01);
            assert_eq!(selected.len(), 3);
            let keep = regions_to_keep(&ginfo, &selected);
            let mut res = clip_segments(&segs, &keep);
            remove_short_segments(&mut res, &gmap, 2.0);
            res.sort();
            let expected = read_segs("segs_rmpeaks.tsv.gz");
            assert_eq!(res.len(), expected.len());
            // ibdfilter starts kept regions 1 bp later after each peak and at
            // each chromosome start, and ends them on the peak's first bp
            for (a, b) in res.iter().zip(expected.iter()) {
                assert_eq!((a.i, a.j), (b.i, b.j));
                assert!(b.s - a.s <= 1, "{a:?} vs {b:?}");
                assert!(b.e - a.e <= 1, "{a:?} vs {b:?}");
            }
            // no segment touches a removed peak
            for x in res.iter() {
                for p in selected.iter() {
                    assert!((x.e < p.start) || (x.s > p.end));
                }
            }
        }
    }

    #[test]
    fn test_largest_degree_tie_breaks_by_smallest_index() {
        let entries = [(7u32, 3u32), (2, 3), (5, 1), (9, 3)];
        for rot in 0..entries.len() {
            let mut degree = HashMap::new();
            for (k, v) in entries.iter().cycle().skip(rot).take(entries.len()) {
                degree.insert(*k, *v);
            }
            assert_eq!(get_sample_with_largest_degree(&degree), 2);
        }
    }

    #[test]
    fn test_samples_to_remove() {
        // a chain 0-1-2-3: samples 1 and 2 tie at degree 2
        let pairs = vec![(0u32, 1u32), (1, 2), (2, 3)];
        let expected = get_samples_to_remove(pairs.clone());
        for _ in 0..20 {
            assert_eq!(get_samples_to_remove(pairs.clone()), expected);
        }
        assert_eq!(expected, HashSet::from_iter([1, 2]));
        // a star centred on 4
        let star = vec![(4u32, 0u32), (4, 1), (4, 2), (3, 4)];
        assert_eq!(get_samples_to_remove(star), HashSet::from_iter([4]));
        assert!(get_samples_to_remove(vec![]).is_empty());
    }

    #[test]
    fn test_prune_high_relatedness() {
        let (_, gmap) = genome();
        // pair (1, 0): 5.005 + 4.004 cM; pair (2, 1): 3.003 cM; pair (3, 2): 9.009 cM
        let mut segs = vec![
            seg(0, 1, 0, 500),
            seg(1, 0, 1000, 1400),
            seg(1, 2, 0, 300),
            seg(2, 3, 0, 900),
        ];
        let removed = prune_high_relatedness(&mut segs, &gmap, 9.0);
        // pairs (1,0) and (3,2) reach 9 cM; no shared sample, so the smaller
        // index of each pair is removed
        assert_eq!(removed, HashSet::from_iter([0, 2]));
        assert!(segs.is_empty());

        let mut segs = vec![seg(0, 1, 0, 500), seg(1, 2, 0, 300)];
        assert!(prune_high_relatedness(&mut segs, &gmap, 9.0).is_empty());
        assert_eq!(segs.len(), 2);
    }

    #[test]
    fn test_pair_total_ibd() {
        let (_, gmap) = genome();
        // pair (1, 0): 5.005 + 1.001 cM; pair (2, 1): 3.003 cM
        let segs = [seg(0, 1, 0, 500), seg(1, 0, 1000, 1100), seg(1, 2, 0, 300)];
        let res = pair_total_ibd(&segs, &gmap, &TotalIbdFilter::default());
        assert_eq!(res.len(), 2);
        assert_eq!(res[0].0, (1, 0));
        assert!((res[0].1 - 6.006).abs() < 1e-3);
        // segment filter drops the 1 cM segment; total filter drops pair (2, 1)
        let filter = TotalIbdFilter {
            min_seg_cm: Some(2.0),
            min_total_cm: Some(4.0),
            ..Default::default()
        };
        let res = pair_total_ibd(&segs, &gmap, &filter);
        assert_eq!(res.len(), 1);
        assert!((res[0].1 - 5.005).abs() < 1e-3);
        // upper bounds are exclusive: the 5.005 cM segment is dropped, leaving
        // pair (1, 0) with 1.001 cM; pair (2, 1) with 3.003 cM is dropped
        let filter = TotalIbdFilter {
            max_seg_cm: Some(5.0),
            max_total_cm: Some(3.003),
            ..Default::default()
        };
        let res = pair_total_ibd(&segs, &gmap, &filter);
        assert_eq!(res.len(), 1);
        assert_eq!(res[0].0, (1, 0));
        assert!((res[0].1 - 1.001).abs() < 1e-3);
    }

    #[test]
    fn test_total_ibd_matrix() {
        let (_, gmap) = genome();
        let segs = [seg(0, 1, 0, 500), seg(1, 3, 0, 300)];
        assert_eq!(samples_sharing_ibd(&segs), vec![0, 1, 3]);
        // sample 2 has no IBD; sample 3 is not in the matrix
        let m = total_ibd_matrix(&segs, &gmap, &[0, 1, 2], &TotalIbdFilter::default());
        assert_eq!(m.samples, vec![0, 1, 2]);
        assert!((m.get(0, 1) - 5.005).abs() < 1e-3);
        assert_eq!(m.get(0, 1), m.get(1, 0));
        assert_eq!((m.get(0, 0), m.get(2, 1), m.get(1, 2)), (0.0, 0.0, 0.0));

        let inds = Individuals::from_str_iter(["a", "b", "c", "d"].into_iter());
        let tmp = tempfile::tempdir().unwrap();
        for name in ["m.tsv", "m.tsv.gz"] {
            let p = tmp.path().join(name);
            m.write_tsv(&inds, &p).unwrap();
            let mut text = String::new();
            std::io::Read::read_to_string(
                &mut rust_htslib::bgzf::Reader::from_path(&p).unwrap(),
                &mut text,
            )
            .unwrap();
            let lines: Vec<&str> = text.lines().collect();
            assert_eq!(lines[0], "Sample\ta\tb\tc");
            assert!(lines[1].starts_with("a\t0\t5.00"));
            assert_eq!(lines[3], "c\t0\t0\t0");
        }
    }

    #[test]
    fn test_sampling_points_and_coverage() {
        let (ginfo, _) = genome();
        let sp = sampling_points(&ginfo, 400);
        assert_eq!(sp, vec![0, 400, 800, 1000, 1400, 1800]);
        // ends are inclusive: [400, 800] covers both 400 and 800
        let segs = [seg(0, 1, 400, 800), seg(0, 2, 401, 799), seg(0, 3, 0, 1999)];
        assert_eq!(coverage(&segs, &sp), vec![1, 2, 2, 1, 1, 1]);
    }

    #[test]
    fn test_quantile_and_trimmed_stats() {
        let v = [1, 2, 3, 4];
        assert_eq!(quantile(&v, 0.5), 2.5);
        assert_eq!(quantile(&v, 1.0), 4.0);
        // [q(0.25), q(0.75)) = [1.75, 3.25): values 2 and 3
        assert_eq!(trimmed_mean_std(&v, 0.25), (2.5, 0.5));
        // flat profile: nothing in [q, q)
        let (m, s) = trimmed_mean_std(&[5, 5, 5], 0.05);
        assert!(m.is_nan() && s.is_nan());
    }

    #[test]
    fn test_find_peaks() {
        let (ginfo, _) = genome();
        let sp = sampling_points(&ginfo, 100);
        assert_eq!(sp.len(), 20);
        // chr1: a peak at points 3..=5 extended over 2 and 6 (above median 1);
        // chr2: flat, so no peak
        let mut cov = vec![1u32; 20];
        cov[..10].copy_from_slice(&[1, 1, 2, 9, 9, 9, 2, 1, 1, 1]);
        let peaks = find_peaks(&sp, &cov, &ginfo, &[350, 600, 650, 1500], 0.05, 2.0).unwrap();
        assert_eq!(peaks.len(), 1);
        assert_eq!(
            (peaks[0].start, peaks[0].end, peaks[0].num_hits),
            (200, 600, 2)
        );
        // baseline over the 5 non-peak points is 1; peak total 31 over 5 points
        let expected = (31.0 - 5.0) / (1.0 * 10.0);
        assert!((peaks[0].impact_index - expected).abs() < 1e-12);
    }

    #[test]
    fn test_find_peaks_uses_last_point_of_chromosome() {
        let (ginfo, _) = genome();
        let sp = sampling_points(&ginfo, 100);
        // peak at the last point of chr1 (900); ibdfilter ignored that point
        let mut cov = vec![1u32; 20];
        cov[9] = 50;
        let peaks = find_peaks(&sp, &cov, &ginfo, &[], 0.05, 2.0).unwrap();
        assert_eq!(peaks.len(), 1);
        assert_eq!((peaks[0].start, peaks[0].end), (900, 900));
        // a chromosome with no sampling points is skipped
        let peaks = find_peaks(&sp[..10], &cov[..10], &ginfo, &[], 0.05, 2.0).unwrap();
        assert_eq!(peaks.len(), 1);
    }

    #[test]
    fn test_select_peaks_thresholds_inclusive() {
        let p = |num_hits, impact_index| IbdPeak {
            start: 0,
            end: 10,
            num_hits,
            impact_index,
        };
        let peaks = [p(1, 0.01), p(0, 0.5), p(3, 0.0099)];
        assert_eq!(select_peaks(&peaks, 1, 0.01), vec![p(1, 0.01)]);
    }

    #[test]
    fn test_regions_to_keep_and_clip() {
        let (ginfo, _) = genome();
        let p = |start, end| IbdPeak {
            start,
            end,
            num_hits: 1,
            impact_index: 1.0,
        };
        // peaks at the start of chr1, inside chr1, and at the end of chr2
        let peaks = [p(1500, 1999), p(0, 99), p(300, 400)];
        let keep = regions_to_keep(&ginfo, &peaks);
        assert_eq!(keep, vec![(100, 299), (401, 999), (1000, 1499)]);

        let segs = [seg(0, 1, 50, 900), seg(0, 2, 1200, 1800), seg(0, 3, 0, 99)];
        let clipped = clip_segments(&segs, &keep);
        let coords: Vec<(u32, u32)> = clipped.iter().map(|x| (x.s, x.e)).collect();
        assert_eq!(coords, vec![(100, 299), (401, 900), (1200, 1499)]);
        // no clipped segment touches a peak
        for x in clipped.iter() {
            for pk in peaks.iter() {
                assert!((x.e < pk.start) || (x.s > pk.end));
            }
        }
    }

    #[test]
    fn test_split_at_regions() {
        let (ginfo, gmap) = genome();
        let keep = [(100, 299), (401, 999), (1000, 1499)];
        let segs = [
            seg(0, 1, 100, 299),
            seg(0, 1, 401, 900),
            seg(0, 2, 1200, 1499),
        ];
        let (g2, m2, s2) = split_at_regions(&ginfo, &gmap, &keep, &segs).unwrap();

        assert_eq!(g2.chromnames, vec!["c1_101", "c1_402", "c2_1"]);
        assert_eq!(g2.chromsize, vec![200, 599, 500]);
        assert_eq!(g2.gwstarts, vec![0, 200, 799]);
        // cM is monotonic and contigs are joined without a gap
        let pts = m2.as_slice();
        assert!(pts
            .windows(2)
            .all(|w| (w[0].0 < w[1].0) && (w[0].1 <= w[1].1)));
        assert!((m2.get_cm(200) - m2.get_cm(199)).abs() < 1e-3);
        // segments keep their cM length and lie within one contig
        for (old, new) in segs.iter().zip(s2.iter()) {
            assert!((old.get_seg_len_cm(&gmap) - new.get_seg_len_cm(&m2)).abs() < 1e-3);
            let (c1, _, _) = g2.to_chr_pos(new.s);
            let (c2, _, _) = g2.to_chr_pos(new.e);
            assert_eq!(c1, c2);
        }
        assert_eq!((s2[1].s, s2[1].e), (200, 699));

        assert!(split_at_regions(&ginfo, &gmap, &keep, &[seg(0, 1, 250, 450)]).is_err());
    }

    #[test]
    fn test_write_ibdne_input_round_trip() {
        use crate::share::ibd::ibdset::IbdSet;
        use std::sync::Arc;

        let (ginfo, gmap) = genome();
        let inds = Individuals::from_str_iter(["a", "b", "c"].into_iter());
        let segs = vec![seg(0, 1, 100, 299), seg(1, 2, 1200, 1499)];
        let tmp = tempfile::tempdir().unwrap();
        let ibd_path = tmp.path().join("x.ibd.gz");
        let map_path = tmp.path().join("x.map");
        write_ibdne_input(&segs, &ginfo, &gmap, &inds, &ibd_path, &map_path).unwrap();

        // read the ibd file back: same coordinates
        let mut ibd = IbdSet::new(
            Arc::new(gmap.clone()),
            Arc::new(ginfo.clone()),
            Arc::new(inds),
        );
        ibd.read_hapibd_file(&ibd_path, None).unwrap();
        let back: Vec<(u32, u32)> = ibd.iter().map(|x| (x.s, x.e)).collect();
        assert_eq!(back, vec![(100, 299), (1200, 1499)]);
        let text = std::fs::read_to_string(&map_path).unwrap();
        assert_eq!(text, "c1 . 0 1\nc1 . 10 1000\nc2 . 0 1\nc2 . 10 1000\n");
        // a chromosome's map lines read back as the same points
        let chr1_map = tmp.path().join("c1.map");
        std::fs::write(&chr1_map, &text[..text.find("c2").unwrap()]).unwrap();
        let m1 = GeneticMap::from_plink_map(&chr1_map, 1000).unwrap();
        assert_eq!(m1.as_slice(), &gmap.as_slice()[..2]);
    }
}
