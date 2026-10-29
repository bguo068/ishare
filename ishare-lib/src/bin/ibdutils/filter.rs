use super::args::*;
use super::encode::read_ibd;
use super::IbdUtilsError;
use super::Result;
use error_stack::*;
use ishare::{
    genome::GenomeInfo,
    gmap::GeneticMap,
    indiv::*,
    share::ibd::filter::{self as flt, IbdPeak},
    stat::ihs::{adjust_pvalues, PvalueCorrection},
    utils::path::output_from_prefix,
};
use log::*;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

pub fn main_filter(args: &Commands) -> Result<()> {
    if let Commands::Filter {
        genome_info,
        sample_lst,
        fmt,
        ibd_dir,
        ihs,
        ihs_alpha,
        ihs_correction,
        hits: hits_tables,
        min_cm,
        relatedness_threshold,
        step_bp,
        trim,
        n_std,
        min_hits,
        min_impact,
        split,
        pair_totals,
        pair_min_total_cm,
        hapne_dir,
        hapne_min_contig_cm,
        hapne_pseudo_diploid,
        out_prefix,
    } = args
    {
        let _ = env_logger::Builder::new()
            .filter(None, log::LevelFilter::Info)
            .format_module_path(false)
            .try_init();

        info!("read genome toml file");
        let ginfo =
            Arc::new(GenomeInfo::from_toml_file(genome_info).change_context(IbdUtilsError::Input)?);
        info!("read genetic map files");
        let gmap =
            Arc::new(GeneticMap::from_genome_info(&ginfo).change_context(IbdUtilsError::Input)?);
        info!("read samples list file");
        let (inds, inds_opt) =
            Individuals::from_txt_file(sample_lst).change_context(IbdUtilsError::Input)?;
        let ibd = read_ibd(
            ginfo.clone(),
            gmap.clone(),
            Arc::new(inds),
            inds_opt,
            ibd_dir,
            fmt,
        )?;
        // individuals after any ploidy conversion
        let inds = ibd.get_inds().clone();
        let mut segs = ibd.into_vec();
        info!("total IBD segment counts: {}", segs.len());

        flt::remove_short_segments(&mut segs, &gmap, *min_cm);
        let gsize = gmap.get_size_cm().change_context(IbdUtilsError::Library)?;
        let min_total_cm = gsize * *relatedness_threshold as f32;
        let removed = flt::prune_high_relatedness(&mut segs, &gmap, min_total_cm);
        info!(
            "removed {} highly related samples (total IBD >= {min_total_cm:.3} cM); {} segments left",
            removed.len(),
            segs.len()
        );
        write_removed_samples(out_prefix, &inds, &removed)?;
        let pairs_orig =
            pair_totals.then(|| flt::pair_total_ibd(&segs, &gmap, *min_cm, *pair_min_total_cm));

        let mut ihs_sites = vec![];
        for p in ihs {
            ihs_sites.extend(read_sites(p, true, &ginfo)?);
        }
        let mut hits: Vec<u32> = match ihs_alpha {
            Some(alpha) => {
                let pvalues: Vec<f64> = ihs_sites.iter().map(|x| x.1).collect();
                let padj = adjust_pvalues(&pvalues, *ihs_correction);
                ihs_sites
                    .iter()
                    .zip(padj)
                    .filter(|(_, q)| *q < *alpha)
                    .map(|(x, _)| x.0)
                    .collect()
            }
            None => {
                if *ihs_correction != PvalueCorrection::None {
                    warn!("--ihs-correction is ignored without --ihs-alpha");
                }
                ihs_sites.iter().map(|x| x.0).collect()
            }
        };
        for p in hits_tables {
            hits.extend(read_sites(p, false, &ginfo)?.into_iter().map(|x| x.0));
        }
        // a site reported by more than one table is one hit
        hits.sort_unstable();
        hits.dedup();
        if hits.is_empty() && (*min_hits > 0) {
            warn!(
                "no selection test hits; no peak will be removed (see --ihs, --hits and --min-hits)"
            );
        }
        info!("selection test hits: {}", hits.len());

        let sp = flt::sampling_points(&ginfo, *step_bp);
        let cov_orig = flt::coverage(&segs, &sp);
        let peaks = flt::find_peaks(&sp, &cov_orig, &ginfo, &hits, *trim, *n_std)
            .change_context(IbdUtilsError::Library)?;
        let selected = flt::select_peaks(&peaks, *min_hits, *min_impact);
        info!("found {} peaks; removing {}", peaks.len(), selected.len());

        let keep = flt::regions_to_keep(&ginfo, &selected);
        let mut segs = flt::clip_segments(&segs, &keep);
        flt::remove_short_segments(&mut segs, &gmap, *min_cm);
        info!("{} segments left after removing peaks", segs.len());
        let cov_rmpeaks = flt::coverage(&segs, &sp);

        write_peaks(out_prefix, &ginfo, &peaks, &selected)?;
        write_coverage(out_prefix, &ginfo, &sp, &cov_orig, &cov_rmpeaks)?;
        if let Some(pairs_orig) = pairs_orig {
            let pairs_rmpeaks = flt::pair_total_ibd(&segs, &gmap, *min_cm, *pair_min_total_cm);
            write_pair_totals(out_prefix, &inds, &pairs_orig, &pairs_rmpeaks)?;
        }

        let ibd_path =
            output_from_prefix(out_prefix, "ibd.gz").change_context(IbdUtilsError::Output)?;
        let map_path =
            output_from_prefix(out_prefix, "map").change_context(IbdUtilsError::Output)?;
        let (ginfo, gmap, segs) = match *split {
            true => {
                let (ginfo2, gmap2, segs2) = flt::split_at_regions(&ginfo, &gmap, &keep, &segs)
                    .change_context(IbdUtilsError::Library)?;
                info!("split chromosomes into {} contigs", ginfo2.chromnames.len());
                (Arc::new(ginfo2), Arc::new(gmap2), segs2)
            }
            false => (ginfo, gmap, segs),
        };
        flt::write_ibdne_input(&segs, &ginfo, &gmap, &inds, &ibd_path, &map_path)
            .change_context(IbdUtilsError::Output)?;
        info!("wrote {} and {}", ibd_path.display(), map_path.display());
        if let Some(hapne_dir) = hapne_dir {
            let config = flt::HapneConfig {
                population_name: "pop1",
                pseudo_diploid: *hapne_pseudo_diploid,
                min_cm: *min_cm,
                min_contig_cm: *hapne_min_contig_cm,
            };
            flt::write_hapne_input(&segs, &ginfo, &gmap, &config, hapne_dir)
                .change_context(IbdUtilsError::Output)?;
            info!("wrote HapNe-IBD input files to {}", hapne_dir.display());
        }
    }
    Ok(())
}

/// Sites of a tab-separated table with a header and `Chromosome` and
/// (1-based) `Position` columns, as (genome-wide position, p-value). For iHS
/// tables from `bcftk ihs` (`is_ihs`), only sites with a standardized score are
/// returned, with their `PValue`; otherwise every row is returned with a NaN
/// p-value.
fn read_sites(p: &Path, is_ihs: bool, ginfo: &GenomeInfo) -> Result<Vec<(u32, f64)>> {
    let text = std::fs::read_to_string(p)
        .change_context(IbdUtilsError::Input)
        .attach_with(|| format!("cannot read selection test hits from {}", p.display()))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| {
        header
            .iter()
            .position(|x| *x == name)
            .ok_or(IbdUtilsError::Input)
            .attach_with(|| format!("column {name} not found in {}", p.display()))
    };
    let (c_chrom, c_pos) = (col("Chromosome")?, col("Position")?);
    let ihs_cols = match is_ihs {
        true => Some((col("StdIHS")?, col("PValue")?)),
        false => None,
    };
    let mut sites = vec![];
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        let parse = |i: usize| {
            f.get(i)
                .ok_or(IbdUtilsError::Input)
                .attach_with(|| format!("missing field in line: {line}"))
        };
        let mut pvalue = f64::NAN;
        if let Some((c_std, c_pval)) = ihs_cols {
            let std: f64 = parse(c_std)?.parse().change_context(IbdUtilsError::Input)?;
            if std.is_nan() {
                continue;
            }
            pvalue = parse(c_pval)?
                .parse()
                .change_context(IbdUtilsError::Input)?;
        }
        let chrom = parse(c_chrom)?;
        let chrid = *ginfo
            .idx
            .get(*chrom)
            .ok_or(IbdUtilsError::Input)
            .attach_with(|| format!("chromosome {chrom} not in genome info file"))?;
        let pos: u32 = parse(c_pos)?.parse().change_context(IbdUtilsError::Input)?;
        ensure!(
            (pos >= 1) && (pos <= ginfo.chromsize[chrid]),
            IbdUtilsError::Input
                .into_report()
                .attach(format!("position out of chromosome range in line: {line}"))
        );
        sites.push((ginfo.to_gw_pos(chrid, pos - 1), pvalue));
    }
    Ok(sites)
}

fn create_output(prefix: &Path, suffix: &str) -> Result<std::io::BufWriter<std::fs::File>> {
    let p = output_from_prefix(prefix, suffix).change_context(IbdUtilsError::Output)?;
    std::fs::File::create(&p)
        .map(std::io::BufWriter::new)
        .change_context(IbdUtilsError::Output)
        .attach_with(|| format!("cannot create output file {}", p.display()))
}

fn write_removed_samples(
    prefix: &Path,
    inds: &Individuals,
    removed: &ahash::HashSet<u32>,
) -> Result<()> {
    let mut f = create_output(prefix, "removed_samples.txt")?;
    let mut removed: Vec<u32> = removed.iter().copied().collect();
    removed.sort_unstable();
    for i in removed {
        writeln!(f, "{}", inds.v()[i as usize]).change_context(IbdUtilsError::Output)?;
    }
    f.flush().change_context(IbdUtilsError::Output)
}

fn write_peaks(
    prefix: &Path,
    ginfo: &GenomeInfo,
    peaks: &[IbdPeak],
    selected: &[IbdPeak],
) -> Result<()> {
    let mut f = create_output(prefix, "peaks.tsv")?;
    writeln!(
        f,
        "Chromosome\tStart\tEnd\tGwStart\tGwEnd\tNumHits\tImpactIndex\tRemoved"
    )
    .change_context(IbdUtilsError::Output)?;
    for p in peaks {
        let (chrid, chrname, start) = ginfo.to_chr_pos(p.start);
        let end = p.end - ginfo.gwstarts[chrid];
        writeln!(
            f,
            "{chrname}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            start + 1,
            end + 1,
            p.start,
            p.end,
            p.num_hits,
            p.impact_index,
            selected.contains(p)
        )
        .change_context(IbdUtilsError::Output)?;
    }
    f.flush().change_context(IbdUtilsError::Output)
}

fn write_coverage(
    prefix: &Path,
    ginfo: &GenomeInfo,
    sp: &[u32],
    cov_orig: &[u32],
    cov_rmpeaks: &[u32],
) -> Result<()> {
    let mut f = create_output(prefix, "cov.tsv")?;
    writeln!(f, "Chromosome\tPosition\tGwPosition\tCovOrig\tCovRmPeaks")
        .change_context(IbdUtilsError::Output)?;
    for ((p, c1), c2) in sp.iter().zip(cov_orig.iter()).zip(cov_rmpeaks.iter()) {
        let (_, chrname, pos) = ginfo.to_chr_pos(*p);
        writeln!(f, "{chrname}\t{}\t{p}\t{c1}\t{c2}", pos + 1)
            .change_context(IbdUtilsError::Output)?;
    }
    f.flush().change_context(IbdUtilsError::Output)
}

/// total IBD of each pair (sorted by pair) before and after removing peaks;
/// 0 where a pair is not in a list
fn write_pair_totals(
    prefix: &Path,
    inds: &Individuals,
    orig: &[((u32, u32), f64)],
    rmpeaks: &[((u32, u32), f64)],
) -> Result<()> {
    let mut f = create_output(prefix, "pairs.tsv")?;
    writeln!(f, "Id1\tId2\tTotalCmOrig\tTotalCmRmPeaks").change_context(IbdUtilsError::Output)?;
    let names = inds.v();
    let (mut a, mut b) = (orig.iter().peekable(), rmpeaks.iter().peekable());
    loop {
        let (pair, x, y) = match (a.peek(), b.peek()) {
            (None, None) => break,
            (Some(p), Some(q)) if p.0 == q.0 => (p.0, p.1, q.1),
            (Some(p), Some(q)) if p.0 < q.0 => (p.0, p.1, 0.0),
            (Some(p), None) => (p.0, p.1, 0.0),
            (_, Some(q)) => (q.0, 0.0, q.1),
        };
        if a.peek().map(|p| p.0) == Some(pair) {
            a.next();
        }
        if b.peek().map(|q| q.0) == Some(pair) {
            b.next();
        }
        let (i, j) = pair;
        writeln!(f, "{}\t{}\t{x}\t{y}", names[i as usize], names[j as usize])
            .change_context(IbdUtilsError::Output)?;
    }
    f.flush().change_context(IbdUtilsError::Output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ishare::share::ibd::ibdset::IbdSet;
    use std::path::PathBuf;

    fn testdata() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata")
    }

    fn run(tmp: &Path, out_prefix: &Path, split: bool, ihs: Vec<PathBuf>, hits: Vec<PathBuf>) {
        let sample_lst = tmp.join("samples.txt");
        let names: Vec<String> = (0..1000).map(|i| i.to_string()).collect();
        std::fs::write(&sample_lst, names.join("\n")).unwrap();
        let args = Commands::Filter {
            genome_info: testdata().join("dir001/genome.toml"),
            sample_lst,
            fmt: "tskibd".to_owned(),
            ibd_dir: testdata().join("dir001/ibd_tskibd"),
            ihs,
            ihs_alpha: None,
            ihs_correction: PvalueCorrection::None,
            hits,
            min_cm: 2.0,
            relatedness_threshold: 0.5,
            step_bp: 150,
            trim: 0.05,
            n_std: 2.0,
            min_hits: 1,
            min_impact: 0.01,
            split,
            pair_totals: !split,
            pair_min_total_cm: 2.0,
            hapne_dir: split.then(|| tmp.join("hapne")),
            hapne_min_contig_cm: 20.0,
            hapne_pseudo_diploid: false,
            out_prefix: out_prefix.to_path_buf(),
        };
        main_filter(&args).unwrap();
    }

    fn ihs_allel() -> Vec<PathBuf> {
        vec![testdata().join("dir004/ihs_allel.tsv")]
    }

    /// (GwStart, GwEnd) of peaks marked as removed
    fn removed_peaks(peaks_tsv: &Path) -> Vec<(u32, u32)> {
        std::fs::read_to_string(peaks_tsv)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .filter(|f| f[7] == "true")
            .map(|f| (f[3].parse().unwrap(), f[4].parse().unwrap()))
            .collect()
    }

    #[test]
    fn test_read_sites() {
        let ginfo = GenomeInfo::from_toml_file(testdata().join("dir001/genome.toml")).unwrap();
        let tmp = tempfile::tempdir().unwrap();
        let p = tmp.path().join("ihs.tsv");
        std::fs::write(
            &p,
            "Chromosome\tPosition\tStdIHS\tPValue\n\
             chr1\t10\tnan\tnan\n\
             chr2\t1\t2.5\t0.01\n\
             chr3\t20\t0.1\t0.9\n",
        )
        .unwrap();
        // iHS tables: only sites with a standardized score
        let sites = read_sites(&p, true, &ginfo).unwrap();
        assert_eq!(sites, vec![(1_500_000, 0.01), (3_000_019, 0.9)]);
        // as a plain hits table, every row counts
        let sites = read_sites(&p, false, &ginfo).unwrap();
        assert_eq!(sites.len(), 3);
        assert!(sites.iter().all(|x| x.1.is_nan()));

        std::fs::write(&p, "Chromosome\tPosition\nchr1\t1500001\n").unwrap();
        assert!(read_sites(&p, false, &ginfo).is_err());
        std::fs::write(&p, "Chromosome\tPosition\nchrX\t1\n").unwrap();
        assert!(read_sites(&p, false, &ginfo).is_err());
    }

    /// hits from --hits alone: only the peak containing a hit is removed
    #[test]
    fn test_filter_dir001_with_hits_table() {
        let tmp = tempfile::tempdir().unwrap();
        let hits = tmp.path().join("hits.tsv");
        // inside peak 3961200-4045650 (genome-wide, 0-based) on chr3
        std::fs::write(&hits, "Chromosome\tPosition\nchr3\t1000001\n").unwrap();
        let prefix = tmp.path().join("flt");
        run(tmp.path(), &prefix, false, vec![], vec![hits]);
        assert_eq!(
            removed_peaks(&tmp.path().join("flt.peaks.tsv")),
            vec![(3961200, 4045650)]
        );
    }

    /// diploid hap-IBD input: pruning by sample pair, haplotype indices in the
    /// IBDNe file, and peaks removed by impact alone (--min-hits 0)
    #[test]
    fn test_filter_dir001_hapibd() {
        let tmp = tempfile::tempdir().unwrap();
        let prefix = tmp.path().join("flt");
        let args = Commands::Filter {
            genome_info: testdata().join("dir001/genome.toml"),
            sample_lst: testdata().join("dir001/sample.list"),
            fmt: "hapibd".to_owned(),
            ibd_dir: testdata().join("dir001/ibd_hapibd"),
            ihs: vec![],
            ihs_alpha: None,
            ihs_correction: PvalueCorrection::None,
            hits: vec![],
            min_cm: 2.0,
            relatedness_threshold: 0.5,
            step_bp: 150,
            trim: 0.05,
            n_std: 2.0,
            min_hits: 0,
            min_impact: 0.01,
            split: false,
            pair_totals: false,
            pair_min_total_cm: 0.0,
            hapne_dir: None,
            hapne_min_contig_cm: 20.0,
            hapne_pseudo_diploid: false,
            out_prefix: prefix.clone(),
        };
        main_filter(&args).unwrap();

        let removed = std::fs::read_to_string(tmp.path().join("flt.removed_samples.txt")).unwrap();
        assert_eq!(removed.lines().count(), 4);
        let removed_peaks = removed_peaks(&tmp.path().join("flt.peaks.tsv"));
        assert!(!removed_peaks.is_empty());

        let ginfo = GenomeInfo::from_toml_file(testdata().join("dir001/genome.toml")).unwrap();
        let gmap = GeneticMap::from_genome_info(&ginfo).unwrap();
        let (inds, _) = Individuals::from_txt_file(testdata().join("dir001/sample.list")).unwrap();
        let mut ibd = IbdSet::new(Arc::new(gmap), Arc::new(ginfo), Arc::new(inds));
        ibd.read_hapibd_file(tmp.path().join("flt.ibd.gz"), None)
            .unwrap();
        assert!(!ibd.as_slice().is_empty());
        let names: Vec<&str> = removed.lines().collect();
        for seg in ibd.iter() {
            let (i, m, j, n) = seg.haplotype_pair();
            assert!(m <= 1 && n <= 1, "{seg:?}");
            let v = ibd.get_inds().v();
            assert!(
                !names.contains(&v[i as usize].as_str())
                    && !names.contains(&v[j as usize].as_str())
            );
            for (s, e) in removed_peaks.iter() {
                assert!((seg.e < *s) || (seg.s > *e));
            }
        }
    }

    fn read_back(ginfo: GenomeInfo, gmap: GeneticMap, ibd_path: &Path) -> IbdSet {
        let names: Vec<String> = (0..1000).map(|i| i.to_string()).collect();
        let inds = Individuals::from_str_iter(names.iter().map(|x| x.as_str()));
        let mut ibd = IbdSet::new(Arc::new(gmap), Arc::new(ginfo), Arc::new(inds));
        ibd.read_hapibd_file(ibd_path, None).unwrap();
        ibd
    }

    /// dir001 with iHS from scikit-allel: the same three peaks as ibdfilter's
    /// pipeline are removed (testdata/dir004/peaks.tsv)
    #[test]
    fn test_filter_dir001() {
        let tmp = tempfile::tempdir().unwrap();
        let prefix = tmp.path().join("res/flt");
        run(tmp.path(), &prefix, false, ihs_allel(), vec![]);

        let peaks = std::fs::read_to_string(tmp.path().join("res/flt.peaks.tsv")).unwrap();
        let removed = removed_peaks(&tmp.path().join("res/flt.peaks.tsv"));
        assert_eq!(peaks.lines().count(), 16);
        assert_eq!(
            removed,
            vec![(1527750, 1615500), (3961200, 4045650), (4390350, 4486650)]
        );
        assert!(
            std::fs::read_to_string(tmp.path().join("res/flt.removed_samples.txt"))
                .unwrap()
                .is_empty()
        );

        let cov = std::fs::read_to_string(tmp.path().join("res/flt.cov.tsv")).unwrap();
        assert_eq!(cov.lines().count(), 30001);
        for l in cov.lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            let gw: u32 = f[2].parse().unwrap();
            if removed.iter().any(|(s, e)| (*s <= gw) && (gw <= *e)) {
                assert_eq!(f[4], "0", "coverage left in a removed peak: {l}");
            }
        }

        let ginfo = GenomeInfo::from_toml_file(testdata().join("dir001/genome.toml")).unwrap();
        let gmap = GeneticMap::from_genome_info(&ginfo).unwrap();
        let ibd = read_back(ginfo, gmap, &tmp.path().join("res/flt.ibd.gz"));
        // same count as ibdfilter's segs_rmpeaks.tsv.gz
        assert_eq!(ibd.as_slice().len(), 504581);

        // pairs: same as ibdfilter's pairs_pruned.tsv.gz (331568 pairs); totals
        // never grow after removing peaks
        let pairs = std::fs::read_to_string(tmp.path().join("res/flt.pairs.tsv")).unwrap();
        let mut n_orig = 0;
        for l in pairs.lines().skip(1) {
            let f: Vec<f64> = l.split('\t').map(|x| x.parse().unwrap()).collect();
            assert!(f[0] > f[1]);
            assert!(f[3] <= f[2] + 1e-6 || f[2] == 0.0, "{l}");
            if f[2] > 0.0 {
                n_orig += 1;
            }
        }
        assert_eq!(n_orig, 331568);
    }

    #[test]
    fn test_filter_dir001_split() {
        let tmp = tempfile::tempdir().unwrap();
        let prefix = tmp.path().join("flt");
        run(tmp.path(), &prefix, true, ihs_allel(), vec![]);
        let ginfo = GenomeInfo::from_toml_file(testdata().join("dir001/genome.toml")).unwrap();
        let gmap = GeneticMap::from_genome_info(&ginfo).unwrap();

        // three peaks inside chromosomes: 3 chromosomes become 6 contigs
        let map = std::fs::read_to_string(tmp.path().join("flt.map")).unwrap();
        let mut contigs: Vec<&str> = map.lines().map(|l| l.split(' ').next().unwrap()).collect();
        contigs.dedup();
        assert_eq!(
            contigs,
            vec![
                "chr1_1",
                "chr2_1",
                "chr2_115502",
                "chr3_1",
                "chr3_1045652",
                "chr3_1486652"
            ]
        );

        // total cM of contigs: genome size minus removed peaks
        let mut tot = 0.0f64;
        for c in contigs.iter() {
            let last = map
                .lines()
                .rfind(|l| l.starts_with(&format!("{c} ")))
                .unwrap();
            tot += last.split(' ').nth(2).unwrap().parse::<f64>().unwrap();
        }
        let peaks_cm: f64 = [
            (1527750u32, 1615500u32),
            (3961200, 4045650),
            (4390350, 4486650),
        ]
        .iter()
        .map(|(s, e)| (gmap.get_cm(*e + 1) - gmap.get_cm(*s - 1)) as f64)
        .sum();
        let expected = gmap.get_size_cm().unwrap() as f64 - peaks_cm;
        assert!((tot - expected).abs() < 0.05, "{tot} vs {expected}");

        // HapNe-IBD regions: contigs 2 (chr2_1, ~1.9 cM) and 6 (chr3_1486652,
        // ~0.9 cM) span less than 20 cM
        let regions = std::fs::read_to_string(tmp.path().join("hapne/regions.txt")).unwrap();
        let chr_ids: Vec<&str> = regions
            .lines()
            .skip(1)
            .map(|l| l.split('\t').next().unwrap())
            .collect();
        assert_eq!(chr_ids, vec!["1", "3", "4", "5"]);
        let mut n_hist = 0;
        for l in regions.lines().skip(1) {
            let name = l.split('\t').nth(3).unwrap();
            let hist =
                std::fs::read_to_string(tmp.path().join(format!("hapne/HIST/{name}.ibd.hist")))
                    .unwrap();
            n_hist += hist
                .lines()
                .map(|x| x.split('\t').nth(2).unwrap().parse::<usize>().unwrap())
                .sum::<usize>();
        }
        // every segment on those contigs is counted once
        let kept = ["chr1_1", "chr2_115502", "chr3_1", "chr3_1045652"];
        let ibd_lines: Vec<String> =
            rust_htslib::bgzf::Reader::from_path(tmp.path().join("flt.ibd.gz"))
                .map(|r| {
                    std::io::BufRead::lines(std::io::BufReader::new(r))
                        .map(|x| x.unwrap())
                        .collect()
                })
                .unwrap();
        let n_kept = ibd_lines
            .iter()
            .filter(|l| kept.contains(&l.split('\t').nth(4).unwrap()))
            .count();
        assert_eq!(n_hist, n_kept);
        assert!(std::fs::read_to_string(tmp.path().join("hapne/config.ini"))
            .unwrap()
            .contains("u_min = 0.02\nnb_samples = 500\n"));

        let n_lines = rust_htslib::bgzf::Reader::from_path(tmp.path().join("flt.ibd.gz"))
            .map(|r| std::io::BufRead::lines(std::io::BufReader::new(r)).count())
            .unwrap();
        assert_eq!(n_lines, 504581);
    }
}
