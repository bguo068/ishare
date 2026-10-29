use super::utils::create_parent_dir;
use super::{BcftkError, Result};
use error_stack::*;

use super::Commands;
use ahash::AHashSet;
use ishare::genome::GenomeInfo;
use ishare::stat::ihs::{ihh_scan, pvalue, standardize_by_allele_count, IhsParams};
use ishare::vcf::read_vcf_for_genotype_matrix;
use rust_htslib::bcf::{self, record::GenotypeAllele, Read};
use std::io::Write;
use std::path::{Path, PathBuf};

/// iHS inputs and outputs of one site
struct IhsSite {
    chrom: String,
    /// 1-based position as in the vcf
    pos: u32,
    alt_count: u32,
    ihh0: f64,
    ihh1: f64,
    raw: f64,
}

/// count genotypes whose two alleles differ and are not phased; iHS needs
/// haplotypes, so such genotypes make the input unusable
fn count_unphased_hets(p: &Path) -> Result<usize> {
    let mut reader = bcf::Reader::from_path(p)
        .change_context(BcftkError::Input)
        .attach_with(|| format!("cannot create bcf reader from {}", p.display()))?;
    let mut record = reader.empty_record();
    let mut n = 0;
    while let Some(res) = reader.read(&mut record) {
        res.change_context(BcftkError::Input)
            .attach("cannot parse bcf record")?;
        let gts = record
            .genotypes()
            .change_context(BcftkError::Input)
            .attach("cannot read FMT/GT field")?;
        for i in 0..reader.header().sample_count() as usize {
            let gt = gts.get(i);
            if let [a, b @ GenotypeAllele::Unphased(_)] = gt.as_slice() {
                if a.index() != b.index() {
                    n += 1;
                }
            }
        }
    }
    Ok(n)
}

fn read_sites_and_scan(
    p: &Path,
    ginfo: &GenomeInfo,
    params: &IhsParams,
    out: &mut Vec<IhsSite>,
) -> Result<()> {
    let (sites, _inds, gm) = read_vcf_for_genotype_matrix(&AHashSet::new(), ginfo, p, 0.0, None)
        .change_context(BcftkError::Input)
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
            BcftkError::Input.into_report().attach(format!(
                "records of a chromosome are not contiguous in {}",
                p.display()
            ))
        );
        let ihh = ihh_scan(&gm, start..end, &gw_pos[start..end], None, params)
            .change_context(BcftkError::Library)?;
        for (row, x) in (start..end).zip(ihh.iter()) {
            let (_, chrname, chrpos) = ginfo.to_chr_pos(gw_pos[row]);
            out.push(IhsSite {
                chrom: chrname.to_owned(),
                pos: chrpos + 1,
                alt_count: gm.get_row(row).count_ones() as u32,
                ihh0: x.ihh0,
                ihh1: x.ihh1,
                raw: x.score(),
            });
        }
        start = end;
    }
    Ok(())
}

pub fn main_ihs(args: &Commands) -> Result<()> {
    if let Commands::Ihs {
        inputs,
        genome_info,
        min_ehh,
        min_maf,
        include_edges,
        gap_scale,
        max_gap,
        n_bins,
        output,
    } = args
    {
        let ginfo = GenomeInfo::from_toml_file(genome_info)
            .change_context(BcftkError::Input)
            .attach("cannot read genome info toml file")?;
        let params = IhsParams {
            min_ehh: *min_ehh,
            min_maf: *min_maf,
            include_edges: *include_edges,
            gap_scale: Some(*gap_scale),
            max_gap: Some(*max_gap),
        };

        let mut res = vec![];
        for p in inputs {
            let n = count_unphased_hets(p)?;
            ensure!(
                n == 0,
                BcftkError::Input.into_report().attach(format!(
                    "{n} heterozygous genotypes are not phased in {}; iHS needs phased haplotypes",
                    p.display()
                ))
            );
            read_sites_and_scan(p, &ginfo, &params, &mut res)?;
        }

        let raw: Vec<f64> = res.iter().map(|x| x.raw).collect();
        let aac: Vec<u32> = res.iter().map(|x| x.alt_count).collect();
        let std =
            standardize_by_allele_count(&raw, &aac, *n_bins).change_context(BcftkError::Library)?;

        let outpath = output
            .clone()
            .unwrap_or_else(|| PathBuf::from("out_ihs.tsv"));
        create_parent_dir(&outpath)?;
        let mut outfile = std::fs::File::create(&outpath)
            .map(std::io::BufWriter::new)
            .change_context(BcftkError::Output)
            .attach_with(|| format!("cannot create output file {}", outpath.display()))?;
        writeln!(
            outfile,
            "Chromosome\tPosition\tAltCount\tIhh0\tIhh1\tRawIHS\tStdIHS\tPValue"
        )
        .change_context(BcftkError::Output)?;
        for (x, z) in res.iter().zip(std.iter()) {
            writeln!(
                outfile,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                x.chrom,
                x.pos,
                x.alt_count,
                x.ihh0,
                x.ihh1,
                x.raw,
                z,
                pvalue(*z)
            )
            .change_context(BcftkError::Output)?;
        }
        outfile.flush().change_context(BcftkError::Output)?;
        let n_std = std.iter().filter(|x| !x.is_nan()).count();
        eprintln!(
            "INFO: {n_std} of {} sites have a standardized iHS; wrote to file: {}",
            res.len(),
            outpath.display()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ihs_cli_matches_scikit_allel() {
        let testdata = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../testdata");
        let tmp = tempfile::tempdir().unwrap();
        let out = tmp.path().join("sub/ihs.tsv");
        let args = Commands::Ihs {
            inputs: (1..=3)
                .map(|i| testdata.join(format!("dir004/ihs_chr{i}.bcf")))
                .collect(),
            genome_info: testdata.join("dir001/genome.toml"),
            min_ehh: 0.05,
            min_maf: 0.05,
            include_edges: false,
            gap_scale: 20_000,
            max_gap: 200_000,
            n_bins: 50,
            output: Some(out.clone()),
        };
        main_ihs(&args).unwrap();

        let res = std::fs::read_to_string(&out).unwrap();
        let golden = std::fs::read_to_string(testdata.join("dir004/ihs_allel.tsv")).unwrap();
        let res: Vec<&str> = res.lines().skip(1).collect();
        let golden: Vec<&str> = golden.lines().skip(1).collect();
        assert_eq!(res.len(), golden.len());
        for (r, g) in res.iter().zip(golden.iter()) {
            let r: Vec<&str> = r.split('\t').collect();
            let g: Vec<&str> = g.split('\t').collect();
            // Chromosome, Position, AltCount
            assert_eq!(r[..3], g[..3]);
            // RawIHS, StdIHS, PValue
            for (a, b) in [(r[5], g[3]), (r[6], g[4]), (r[7], g[5])] {
                let (a, b): (f64, f64) = (a.parse().unwrap(), b.parse().unwrap());
                assert!(
                    (a.is_nan() && b.is_nan()) || (a - b).abs() <= 1e-9 * b.abs().max(1.0),
                    "{a} vs {b}"
                );
            }
        }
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
}
