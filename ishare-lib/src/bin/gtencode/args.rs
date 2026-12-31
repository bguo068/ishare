use clap::{Parser, Subcommand, ValueEnum};
use std::path::PathBuf;

#[derive(Parser)]
#[command(name="gtencode", author, version, about, long_about=None)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Option<Commands>,
}

#[derive(Subcommand, Clone)]
pub enum Commands {
    /// Encode genotype data from VCF file to tables or matrix (-m)
    Encode {
        /// Path to VCF (input)
        vcf: PathBuf,
        /// Path to a list of samples (input). Genotypes are only extracted for these samples;
        /// if none, genotypes for all samples will be extracted
        #[arg(short = 'S', long)]
        samples_lst: Option<PathBuf>,
        /// Path to genome info toml file (input)
        #[arg(short = 'I', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to Genotype record table (output)
        #[arg(short, long)]
        out: PathBuf,
        /// Set chunks size for parallelized parsing, if not set, the whole genome is treated as a single chunk
        #[arg(short = 'c', long)]
        parallel_chunksize_bp: Option<usize>,
        /// If set, encode genotype as matrix (not efficient for rare variants);
        /// otherwise encode genotype as table (efficient for rare variants)
        #[arg(short, long, default_value_t = false)]
        matrix: bool,
        /// For table encoding only keep variants with maf no larger than the threshold;
        /// for matrix encoding only keep variants with maf no less than the threshold;
        #[arg(short = 'T', long, default_value_t = 0.001)]
        threshold_maf: f64,
        /// For table encoding: path to a list of the alleles to treat as rare, in place of the
        /// frequency threshold (input).
        ///
        /// Tab-separated without header, one allele per line: chromosome as named in the genome
        /// info, 1-based position, nucleotide. Exactly the listed alleles are stored, whatever
        /// their count among the encoded samples; the reference allele can be listed too. Listed
        /// alleles that no sample carries have no effect. Alleles that are not single nucleotides
        /// are skipped, and their number is printed. Use it when rare is defined outside the
        /// encoded samples or not by one frequency, for example by the frequency in a reference
        /// panel or by the mean frequency over ancestry groups
        #[arg(short = 'R', long, conflicts_with_all = ["matrix", "threshold_maf"])]
        rare_alleles: Option<PathBuf>,
    },

    /// calculate sample pair discordance
    SampleDiff {
        /// Path to Genotype record table (input)
        rec: PathBuf,
        /// Path to list of sample pairs separated by tab
        #[arg(short, long)]
        pairs: Option<PathBuf>,
        /// Path to output matrix in parquet format
        #[arg(short, long)]
        out: Option<String>,
    },

    /// View encoded table records
    Records {
        /// Path to Genotype record table (input)
        rec: PathBuf,
        /// optional genome id, if not specified, show all genomes
        #[arg(short, long)]
        genome: Option<u32>,
        /// optional path to sample list (one sample name per line),
        /// if not specified, show all samples
        #[arg(short, long)]
        samples: Option<String>,

        /// optional genome-wide position, if not specified, show all positions
        #[arg(short, long)]
        pos: Option<u32>,

        #[arg(short, long)]
        out: Option<String>,
    },
    /// View encoded matrix contents
    Matrix {
        mat: PathBuf,
        /// optional genome id, if not specified, show all genomes
        #[arg(short, long)]
        genomes: Option<Vec<u32>>,
        /// optional genome-wide position, if not specified, show all positions
        #[arg(short, long)]
        positions: Option<Vec<u32>>,
    },
    /// View encoded sites
    Sites {
        /// Path to Genotype record table (input)
        sit: PathBuf,
        /// optional genome-wide pos, if not specified, show all positions
        #[arg(short, long)]
        pos: Option<u32>,
        #[arg(short = 'I', long, default_value = "genome.toml")]
        genome_info: PathBuf,
    },
    /// View individuals
    Samples {
        /// Path to Individal file (input)
        ind: PathBuf,
        /// optional sample name if not species show all samples.
        #[arg(short, long)]
        sample: Option<String>,
        /// optional sample idx if not species show all samples.
        #[arg(short = 'I', long)]
        idx_sample: Option<usize>,
        #[arg(short = 'i', long)]
        idx_genome: Option<usize>,
    },
    /// Calculate pairwise sharing via different metrics
    RvShare {
        /// Path to genotype record file(s).
        /// if multiple records files are provided, they will be concatenated
        rec: Vec<PathBuf>,

        /// optional genome or individual ids, if not set, use all genomes/individuals.
        /// The option can be used repeatedly to include different ids for analysis.
        #[arg(short, long, group = "genome_selection")]
        id: Option<Vec<u32>>,

        /// optional path to a 2 column, tab-separated group information file
        /// with 1st column being individual names, 2nd column being the group names
        #[arg(short = 'G', long)]
        groups: Option<PathBuf>,

        /// whether calculate rare variant sharing at haplotype level or sample level,
        #[arg(short = 'l', long, default_value = "individual-level")]
        level: Level,

        /// whether calculate rare variant sharing within-group,between-group, or both
        #[arg(short = 'T', long, default_value = "both")]
        sharing_type: SharingType,

        /// optional low threshold of sharing value of a genome/individual pair
        #[arg(short = 'j', long)]
        min_sharing: Option<f64>,
        /// optional low threshold of denominator of the sharing
        #[arg(short = 't', long)]
        min_denominator: Option<f64>,
        /// optional low threshold of numerator of the sharing
        #[arg(short = 's', long)]
        min_numerator: Option<f64>,

        /// optional num of pairs of chunk for parallelization
        #[arg(short = 'C', long, default_value = "50000")]
        chunk_size: usize,

        /// optional min frequency of rare variant to be considered
        #[arg(long)]
        min_ac: Option<u32>,

        /// optional max frequency of rare variant to be considered
        #[arg(short = 'A', long)]
        max_ac: Option<u32>,

        #[arg(short = 'm', long, default_value = "jaccard")]
        metric: SharingMetric,

        /// path to output file '*.jac'. If specified, results will not be printed on the screen
        #[arg(short = 'o', long)]
        output: Option<PathBuf>,

        /// optional flag. if set will skip a few process steps and load the processed
        /// file as input to accerlate computing and reduce memory footprint
        #[arg(long)]
        from_processed_records: bool,

        /// optional flag. if set, the program will concat records file(s),
        /// remove rare variants below min-ac and max-ac, write the processed
        /// records to path specificed by output which is mainly designed for
        /// quick loading for distributed computing.
        #[arg(long)]
        to_processed_records: bool,

        /// optional flag. if set, skip tracking/writing the sharing matrix for each indivial or genome pairs
        /// instead only the aggregates on group levels are tracked and written to disk
        #[arg(short = 'a', long)]
        aggregate_only: bool,

        /// optional argument to specify a path which contains tab-separate two column table.
        /// Each column is group name, each row is a group pairs.
        /// If two group names are the same, it will calculate within-group sharing.
        #[arg(long)]
        target_group_pairs: Option<PathBuf>,

        /// optional flag. if set, count sharing allele by allele instead of
        /// pair by pair: only pairs that share at least one rare allele are
        /// visited, which is much faster when all pairs of a large sample
        /// are wanted. Jaccard metric only. The ids selected by --id or
        /// --groups are treated as one set, and the result is a table of the
        /// sharing pairs written to '<output>.pairs', a parquet file with
        /// four columns. id1 and id2 are numbered as the rows of the default
        /// output (positions in the '.ind' table at individual level, genome
        /// numbers at haplotype level), with id1 > id2. shared is the number
        /// of shared allele copies and sharing is the Jaccard index. Every
        /// pair not listed has a sharing of 0, including the pairs for which
        /// the default mode writes NaN because neither id carries a rare
        /// allele. Memory and output grow with the number of sharing pairs.
        /// When nearly all pairs share something, as with a frequency cutoff
        /// of 0.01 or more, this mode is still faster but needs about twice
        /// the memory of the default one (113 against 71 GB for 60,000
        /// individuals; 8 against 71 GB at a cutoff of 0.001). A lower
        /// --max-ac reduces it.
        #[arg(long)]
        by_allele: bool,

        /// optional flag. if set, rare copies of the reference allele are
        /// left out, so that only alternate alleles are shared. Where the
        /// reference allele of the encoded VCF is the ancestral allele, this
        /// restricts sharing to derived alleles. Applied after --min-ac and
        /// --max-ac, and to the records written by --to-processed-records.
        /// The reference allele is the allele numbered 1 in the records; at
        /// a site where no genome carries the reference allele the encoder
        /// gives that number to the first alternate allele, which is then
        /// left out if it is rare.
        #[arg(long)]
        alt_only: bool,
    },
    /// Run binary trait SKAT-O test
    /// see details in Lee et al 2012 AJHG: https://www.cell.com/ajhg/fulltext/S0002-9297(12)00316-3
    #[cfg(feature = "skato")]
    Skato {
        /// Path to genotype record table (input)
        rec: PathBuf,
        /// windows size: the number of SNPs within the window
        #[arg(long, default_value_t = 200)]
        window: usize,
        /// step size: the number of SNPs between two consecutive windows's center
        #[arg(long, default_value_t = 200)]
        step: usize,
        /// optional subsets of genome, if not set, use all genomes
        #[arg(short, long, group = "genome_selection")]
        genomes: Option<Vec<u32>>,
    },
    /// analyze concordance/discordance of rare variant sharing and IBD sharing
    RvIBD {
        /// Path to encoded ibd (input)
        eibd: PathBuf,
        /// Path to encode rare vairant genotype records(input)
        rec: PathBuf,
        /// a list sample names to encode ibd. This is compared with
        /// samples order in encode rare genotype
        #[arg(short = 'S', long)]
        samples_lst: PathBuf,
        /// Path to genome info toml file (input)
        #[arg(short = 'I', long, default_value = "genome.toml")]
        genome_info: PathBuf,
        /// Path to Genotype record table (output)
        #[arg(short = 'o', long, default_value = "rvibd_out")]
        out_prefix: PathBuf,
        /// Analysis modes:|| 0 => position-scan, the result is a table with
        /// following columns (chrid, chrpos, mac, within, between, outside)
        /// of which the last 3 columns being counts of pair sharing IBD
        /// at the given position/site. || 1 => pairwise-compare,iterate
        /// each genome-pair and then site by site to count sites for all
        /// combinations of carrier state and IBD state. The results include
        /// a table with of matched RV-vs-IBD (g1, g2, s, e, pos, cm, mac),
        /// and a list of counts of different states for all genome pairs and
        /// all sites; || 2 => cmp RV and IBD similarity, is used to compare
        /// different metrics of genome-pair similarity, including pairwise
        /// totalibd, cosine and jaccard values; || 3 => count number of shared
        /// rare variants between genome pairs categorizing by IBD length bins
        /// and allele frequency bins.
        #[arg(short = 'w', long, default_value_t = 0)]
        which: u32,
    },

    /// Export rare genotype data from tabular format to other format, such as BCF
    Export {
        /// Path to encode rare vairant genotype records(input)
        rec: PathBuf,

        /// Ouput file format. Currently, it can be (1) "b": compressed bcf format;
        /// (2) "u": uncompressed bcf format;  (3) "z": compressed vcf format; and
        /// (4) "v": uncompressed vcf format
        #[arg(short = 'O', long)]
        output_fmt: String,

        /// Path to genome info toml file (input)
        #[arg(short = 'I', long, default_value = "genome.toml")]
        genome_info: PathBuf,

        /// Path to output file. if not provided, the output will dump to stdout
        #[arg(short = 'o', long)]
        out_prefix: Option<PathBuf>,
        #[arg(long, default_value_t = false)]
        keep_sites_with_multi_common_alleles: bool,
    },
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
pub enum Level {
    IndividualLevel,
    HaplotypeLevel,
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
pub enum SharingType {
    WithinGroup,
    BetweenGroup,
    Both,
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum)]
pub enum SharingMetric {
    /// dot product of the two allele count vectors over the product of their norms
    Cosine,
    /// copies of rare alleles that both carry over the copies that either carries
    Jaccard,
    /// genetic relationship as in GCTA and PLINK, over the alleles of the table
    /// and with allele frequencies from the whole file
    GRM,
}

#[test]
fn cli_definition_is_consistent() {
    use clap::CommandFactory;
    Cli::command().debug_assert();
}
