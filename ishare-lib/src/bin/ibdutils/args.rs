use clap::{Args, Parser, Subcommand};
use ishare::stat::ihs::PvalueCorrection;
use std::path::PathBuf;

#[derive(Parser)]
#[command(name="ibdutils", author, version, about, long_about=None)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Option<Commands>,
}

#[derive(Subcommand)]
pub enum Commands {
    /// Encode txt format IBD to binary version IBD with regions
    /// of extreme high IBD sharing or low SNP density region be excluded.
    Encode {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file for ibd set1
        #[arg(short = 's', long, required = true)]
        sample_lst: PathBuf,
        /// fmt of ibd set1, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt: String,
        /// IBD directory
        #[arg(short = 'i', long, required = true)]
        ibd_dir: PathBuf,
        /// genome regions with IBD coverage larger
        /// than `outlier_upper` * std above 3% trimmed mean will be removed
        #[arg(long, default_value_t = 10.0)]
        outlier_upper: f64,
        /// position list to calcualte snp density. If None, the start and end
        /// positions of IBD segments are used as SNP positions, which is often
        /// too sparse for --min-snp; pass a position list or use --min-snp 0
        #[arg(long)]
        position_lst: Option<PathBuf>,
        /// 1 cM windows with less than min_snp SNPs will be excluded
        /// (set to 0 to disable this filter)
        #[arg(long, default_value_t = 15)]
        min_snp: u32,
        /// IBD segments shorter than min_cm (after removing excluded regions)
        /// are dropped
        #[arg(long, default_value_t = 2.0)]
        min_cm: f32,
        /// Path to output file (prefix)
        #[arg(short = 'o', long, default_value = "ibd_encode")]
        out_prefix: PathBuf,
    },
    /// Encode genotype data from VCF file to tables or matrix (-m)
    Compare {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file for ibd set1
        #[arg(short = 's', long, required = true)]
        sample_lst1: PathBuf,
        /// Path to sample list file for ibd set2
        #[arg(short = 'S', long, required = true)]
        sample_lst2: PathBuf,
        /// fmt of ibd set1, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt1: String,
        /// fmt of ibd set2, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'F', long, required = true)]
        fmt2: String,
        /// IBD directory 1
        #[arg(short = 'i', long, required = true)]
        ibd1_dir: PathBuf,
        /// IBD directory 2
        #[arg(short = 'I', long, required = true)]
        ibd2_dir: PathBuf,
        /// by default no segments will be filterred out. By setting to a positive number
        /// any segment with length less than this positive number will be removed.
        #[arg(long, default_value_t = -0.1)]
        min_cm: f64,
        // length bin starts. example: "3,4,6,10,18"
        #[arg(long, default_value = "3,4,6,10,18")]
        length_bin_starts: String,
        // If specified, additional overlapping analysis will be done
        // for each window of the given size along the genome.
        #[arg(long)]
        window_size_bp: Option<u32>,
        /// Use (Do not Ignore) haplotype information (i.e. not flattening before overlapping analysis) if true
        #[arg(long, default_value_t = false)]
        use_hap_overlap: bool,
        /// Use (Do not Ignore) haplotype information for total ibd calculation. If true, calculate
        /// haplotype-level total ibd; if false, calculate merged sample-level total ibd.
        #[arg(long, default_value_t = false)]
        use_hap_totibd: bool,
        /// output details
        #[arg(short = 'D', long, default_value_t = false)]
        write_details: bool,
        /// Use this flag to supress calculation of total ibd
        #[arg(long, default_value_t = false)]
        suppress_total_ibd_calculation: bool,

        /// Path to sample list file
        #[arg(short = 'o', long, default_value = "ibd_cmp_res.txt")]
        out: PathBuf,
    },
    #[cfg(feature = "plotibd")]
    PlotIBD {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file for ibd set1
        #[arg(short = 's', long, required = true)]
        sample_lst1: PathBuf,
        /// Path to sample list file for ibd set2
        #[arg(short = 'S', long, required = true)]
        sample_lst2: PathBuf,
        /// fmt of ibd set1, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt1: String,
        /// fmt of ibd set2, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'F', long, required = true)]
        fmt2: String,
        /// IBD directory 1
        #[arg(short = 'i', long, required = true)]
        ibd1_dir: PathBuf,
        /// IBD directory 2
        #[arg(short = 'I', long, required = true)]
        ibd2_dir: PathBuf,
        /// Path to output file (prefix)
        #[arg(short = 'o', long, default_value = "ibd_cmp_res")]
        out: PathBuf,

        #[command(flatten)]
        sample1: Sample1,
        #[command(flatten)]
        sample2: Sample2,

        /// Server at the given port
        #[arg(long)]
        port: Option<u16>,
    },

    /// Get a list of unrelated sample names.
    GetUnrelated {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file for ibd set1
        #[arg(short = 's', long, required = true)]
        sample_lst: PathBuf,
        /// fmt of ibd set1, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt: String,
        /// IBD directory
        #[arg(short = 'i', long, required = true)]
        ibd_dir: PathBuf,
        /// threshold: sample pairs with flattend IBD > genome size * threshold
        /// are treated as highly related.
        #[arg(short = 'T', long, default_value_t = 0.5)]
        threshold: f64,
        /// Path to output file (prefix)
        #[arg(short = 'o', long, default_value = "unrelated.txt")]
        out: PathBuf,
    },
    /// Calculate IBD coverage for given sampling points
    Coverage {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file for ibd set
        #[arg(short = 's', long, required = true)]
        sample_lst: PathBuf,
        /// fmt of ibd set1, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt: String,
        /// IBD directory
        #[arg(short = 'i', long, required = true)]
        ibd_dir: PathBuf,
        /// by default no segments will be filterred out. By setting to a
        /// positive number any segment with length less than this positive
        /// number will be removed.
        #[arg(long, default_value_t = -0.1)]
        min_cm: f64,
        /// position in CM of the most left sampling point
        #[arg(long, default_value_t = 0.01)]
        start_cm: f64,
        /// step size between adjacent sampling points
        #[arg(long, default_value_t = 0.01)]
        step_cm: f64,
        /// Flatten diploid IBD (merge overlapping segments of each sample pair)
        /// before coverage analysis, so coverage counts sample pairs; by default
        /// coverage counts haplotype pairs. Only affects diploid (hapibd) IBD
        #[arg(long, default_value_t = false)]
        flatten: bool,
        /// Path to output file in CSV format
        #[arg(short = 'o', long, default_value = "ibdcov_res.csv")]
        out: PathBuf,
    },
    /// Remove IBD within peaks of excess IBD sharing that contain selection
    /// signals (ported from ibdfilter): drop short segments, prune highly
    /// related samples, find coverage peaks, remove peaks with enough
    /// selection test hits and impact, and write IBDNe input files.
    Filter {
        /// Path to genome info toml file (input)
        #[arg(short = 'g', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to sample list file
        #[arg(short = 's', long, required = true)]
        sample_lst: PathBuf,
        /// fmt of ibd, supported format 'hapibd', 'tskibd' and 'hmmibd'
        #[arg(short = 'f', long, required = true)]
        fmt: String,
        /// IBD directory
        #[arg(short = 'i', long, required = true)]
        ibd_dir: PathBuf,
        /// iHS tables from `bcftk ihs`; every site with a standardized iHS
        /// is a selection test hit (as in ibdfilter), unless --ihs-alpha is
        /// given
        #[arg(long)]
        ihs: Vec<PathBuf>,
        /// Only count iHS sites with p-value (adjusted by --ihs-correction
        /// over all --ihs sites) below this value as hits, as Python ibdutils'
        /// filter_peaks_by_ihs. On ibdfilter's neutral simulations, counting
        /// every site removes ~40% of peaks; Bonferroni-adjusted p < 0.05
        /// removes none.
        #[arg(long)]
        ihs_alpha: Option<f64>,
        /// Multiple testing correction of iHS p-values for --ihs-alpha
        #[arg(long, value_enum, default_value_t = PvalueCorrection::None)]
        ihs_correction: PvalueCorrection,
        /// Tab-separated tables of other selection test hits (e.g.
        /// significant XiR,s sites) with a header and `Chromosome` and
        /// 1-based `Position` columns; every row is a hit
        #[arg(long)]
        hits: Vec<PathBuf>,
        /// Segments shorter than this (cM) are dropped, both before pruning
        /// and after removing peaks
        #[arg(long, default_value_t = 2.0)]
        min_cm: f32,
        /// Sample pairs with total IBD >= genome size (cM) * threshold are
        /// highly related; samples are removed until no such pair is left
        #[arg(short = 'T', long, default_value_t = 0.5)]
        relatedness_threshold: f64,
        /// Distance (bp) between sampling points for IBD coverage
        #[arg(long, default_value_t = 150)]
        step_bp: u32,
        /// Proportion of coverage values trimmed on each side when
        /// calculating the mean and std for the peak threshold
        #[arg(long, default_value_t = 0.05)]
        trim: f64,
        /// Peak cores have coverage above trimmed mean + n_std * trimmed std
        #[arg(long, default_value_t = 2.0)]
        n_std: f64,
        /// Only remove peaks with at least this many selection test hits
        #[arg(long, default_value_t = 1)]
        min_hits: u32,
        /// Only remove peaks with impact index at least this value
        #[arg(long, default_value_t = 0.01)]
        min_impact: f64,
        /// Split chromosomes at removed peaks so each remaining region is a
        /// contig of its own in the IBDNe input files
        #[arg(long, default_value_t = false)]
        split: bool,
        /// Also write total IBD of each sample pair before and after removing
        /// peaks to {prefix}.pairs.tsv (e.g. for network clustering)
        #[arg(long, default_value_t = false)]
        pair_totals: bool,
        /// Leave out pairs whose total IBD (cM) is below this value in
        /// {prefix}.pairs.tsv
        #[arg(long, default_value_t = 0.0)]
        pair_min_total_cm: f64,
        /// Also write HapNe-IBD input files (regions.txt, HIST/*.ibd.hist and
        /// config.ini, with u_min from --min-cm) to this folder, using split
        /// contigs if --split is given
        #[arg(long)]
        hapne_dir: Option<PathBuf>,
        /// Contigs whose IBD spans less than this (cM) are left out of the
        /// HapNe-IBD regions
        #[arg(long, default_value_t = 20.0)]
        hapne_min_contig_cm: f32,
        /// Samples are pseudo-diploids made of two haploid genomes (HapNe-IBD
        /// config)
        #[arg(long, default_value_t = false)]
        hapne_pseudo_diploid: bool,
        /// Output prefix: writes {prefix}.removed_samples.txt,
        /// {prefix}.peaks.tsv, {prefix}.cov.tsv and IBDNe input files
        /// {prefix}.ibd.gz and {prefix}.map
        #[arg(short = 'o', long, default_value = "ibd_filter")]
        out_prefix: PathBuf,
    },
}

#[derive(Args)]
#[group(required = true, multiple = false)]
pub struct Sample1 {
    /// sample1 of the a pair by name
    #[arg(short = 'n', long)]
    pub ind_name1: Option<String>,
    /// sample1 of the a pair by index
    #[arg(short = 'x', long)]
    pub ind_ix1: Option<u32>,
}

#[derive(Args)]
#[group(required = true, multiple = false)]
pub struct Sample2 {
    /// sample2 of the a pair by name
    #[arg(short = 'N', long)]
    pub ind_name2: Option<String>,
    /// sample2 of the a pair by index
    #[arg(short = 'X', long)]
    pub ind_ix2: Option<u32>,
}
