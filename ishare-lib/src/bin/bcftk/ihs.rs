use super::utils::create_parent_dir;
use super::{BcftkError, Result};
use error_stack::*;

use super::Commands;
use ishare::genome::GenomeInfo;
use ishare::stat::ihs::{ihs_from_vcfs, IhsParams};
use std::io::Write;
use std::path::PathBuf;

pub fn main_ihs(args: &Commands) -> Result<()> {
    if let Commands::Ihs {
        inputs,
        genome_info,
        use_gmap,
        min_ehh,
        min_maf,
        drop_maf,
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
        let res = ihs_from_vcfs(inputs, &ginfo, &params, *use_gmap, *drop_maf, *n_bins)
            .change_context(BcftkError::Library)?;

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
        for x in res.iter() {
            writeln!(
                outfile,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                x.chrom, x.pos, x.alt_count, x.ihh0, x.ihh1, x.raw, x.std, x.pvalue
            )
            .change_context(BcftkError::Output)?;
        }
        outfile.flush().change_context(BcftkError::Output)?;
        let n_std = res.iter().filter(|x| !x.std.is_nan()).count();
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
            use_gmap: false,
            min_ehh: 0.05,
            min_maf: 0.05,
            drop_maf: 0.0,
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
}
