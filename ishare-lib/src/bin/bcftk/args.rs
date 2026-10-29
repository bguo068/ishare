use clap::{Parser, Subcommand};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name="bcftk", author, version, about, long_about=None)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Option<Commands>,
}

#[derive(Subcommand, Clone)]
pub enum Commands {
    /// Filter Bcf/Vcf by per-sample and/or per-site genotype nonmissing rates
    Filtmiss {
        /// input bcf or vcf files
        #[arg(short, long)]
        input: PathBuf,

        /// filter string for setting nonmissing rates either for individuals (samples) - `i` or for variants (sites) - `v`.
        /// eg. `-f 0.3:v -f 0.4:i` will first filter sites and keep those with
        /// site non-missing rate >=0.3, then filter samples and keep those with
        /// sample non-missing rate >=0.4. Note there can be multiple rounds such as
        /// `-f 0.3:v -f 0.4:i -f 0.6:v -f 0.7:i`
        #[arg(short, long)]
        filter: Vec<String>,

        /// output prefix. Kept sites and samples are written to
        /// `{prefix}_sites.txt` and `{prefix}_samples.txt`
        #[arg(short, long, default_value = "out")]
        output_prefix: String,
    },

    /// Calculate the within-host diversity statistic Fws from FMT/AD of biallelic sites
    Calcfws {
        /// Optional input bcf/vcf file path. If not provided, read input from stdin
        input: Option<PathBuf>,

        /// Option output fws table. If not provided, will use `out_fws.tsv` as filename
        #[arg(short, long, value_name = "FILE")]
        output: Option<PathBuf>,
    },

    /// Drop non-snp (indel/mnp) alleles from each record, recoding FMT/GT and FMT/AD accordingly
    Dropindel {
        /// Optional input bcf/vcf file path. If not provided, read input from stdin
        input: Option<PathBuf>,

        /// Optional output bcf/vcf file path. If not provided, write to stdout
        #[arg(short = 'o', long)]
        output: Option<PathBuf>,

        /// Output fmt: z: vcf.gz, v: vcf, b: bcf compressed, u: bcf uncompressed
        #[arg(short = 'O', long, default_value = "b")]
        output_format: String,

        /// Optional: maximum total frequency of non-snp alleles per record.
        /// If a site has a combined non-snp allele frequency higher than this threshold
        /// the whole record will be filtered out.
        #[arg(short = 'I', long)]
        max_total_nonsnp_afreq: Option<f64>,
    },

    /// Calculate standardized iHS (integrated haplotype score) from phased
    /// genotypes of biallelic SNPs, following scikit-allel `ihs` and
    /// `standardize_by_allele_count`. Distances between sites are physical,
    /// or genetic with --use-gmap.
    Ihs {
        /// Indexed bcf/vcf files (e.g. one per chromosome). Raw scores are
        /// standardized across all sites of all files.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,

        /// Path to genome info toml file; its chromosome names must match the
        /// bcf/vcf contigs
        #[arg(short = 'g', long, required = true)]
        genome_info: PathBuf,

        /// Integrate EHH over genetic distances (cM) from the genetic maps
        /// listed in --genome-info instead of physical distances (bp), as
        /// scikit-allel `ihs(..., map_pos=...)`. --gap-scale and --max-gap
        /// still apply to physical distances
        #[arg(long, default_value_t = false)]
        use_gmap: bool,

        /// Stop integrating EHH once it drops to or below this value
        #[arg(long, default_value_t = 0.05)]
        min_ehh: f64,

        /// Sites with minor allele frequency below this value get no score but
        /// are still used to extend haplotypes
        #[arg(long, default_value_t = 0.05)]
        min_maf: f64,

        /// Drop sites with minor allele frequency below this value before
        /// scanning, so they are not used to extend haplotypes either (Python
        /// ibdutils' calc_ihs dropped sites below 0.01). 0 keeps all sites, as
        /// scikit-allel `ihs`
        #[arg(long, default_value_t = 0.0)]
        drop_maf: f64,

        /// Report scores whose EHH does not decay below --min-ehh before the
        /// chromosome ends
        #[arg(long, default_value_t = false)]
        include_edges: bool,

        /// Rescale distances between sites farther apart than this many bp
        /// (0 disables)
        #[arg(long, default_value_t = 20_000)]
        gap_scale: u32,

        /// No score if EHH spans a gap larger than this many bp (0 disables)
        #[arg(long, default_value_t = 200_000)]
        max_gap: u32,

        /// Number of alternate allele count bins for standardization
        #[arg(long, default_value_t = 50)]
        n_bins: usize,

        /// Output table. If not provided, will use `out_ihs.tsv` as filename
        #[arg(short, long, value_name = "FILE")]
        output: Option<PathBuf>,
    },
}
