use crate::genome::GenomeInfo;
use crate::vcf::*;
use ahash::AHashSet;

#[test]
fn compare_table_matrix_enc() {
    use bstr::ByteSlice;

    let genome_info = "../testdata/dir001/genome.toml";
    let ginfo = GenomeInfo::from_toml_file(genome_info).unwrap();
    let vcf_path = "../testdata/dir001/bcf/sel_chr1.bcf";

    // alleles are rare if ac < floor(nsam * max_maf * 2); with 500 samples this
    // must be well above 0.001 (threshold 1, i.e. no carriers) to get any records
    let max_maf = 0.05f64;
    let (sit, _ind, rec) = read_vcf(
        &AHashSet::new(),
        &ginfo,
        vcf_path,
        RareAlleles::BelowFrequency(max_maf),
        None,
    )
    .unwrap();
    assert!(
        !rec.records().is_empty(),
        "no rare variant records to compare"
    );

    // here use a very low min_maf to encode rare variants and common varints in matrix,
    // so that it can use be to very the accuracy of table encoding of rare variants
    let min_maf = 0.0;
    let (sit2, _ind2, gm2) =
        read_vcf_for_genotype_matrix(&AHashSet::new(), &ginfo, vcf_path, min_maf, None).unwrap();

    for r in rec.records() {
        let pos = r.get_position();
        let aid = r.get_allele();
        let gid = r.get_genome();
        let alleles = sit.get_site_by_position(pos).unwrap();

        print!(
            "alleles=|{}|, aid={aid}, pos={pos}, gid={gid}, ",
            alleles.as_bstr(),
        );
        // record alleles are 1-based indices into the site's allele list
        let allele = alleles
            .as_bstr()
            .split(|x| *x == b' ')
            .nth(aid as usize - 1)
            .unwrap();
        println!("allele=|{}|", allele.as_bstr());

        println!(
            "sit2: {pos}, {}",
            sit2.get_site_by_position(pos).unwrap().as_bstr()
        );

        assert!(gm2.has_allele(pos, gid, allele, &sit2));
    }
}

/// Twenty diploid samples at three sites. A missing call must produce no
/// record and count toward no allele, whether the rare allele is ALT (site
/// 100) or REF (site 200), and across the lines of a split site (300).
#[test]
fn missing_calls_are_not_encoded() {
    use rust_htslib::bcf::{self, record::GenotypeAllele as G, Format, Header, Writer};

    let ginfo = GenomeInfo::from_toml_file("../testdata/dir001/genome.toml").unwrap();
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("missing.bcf");
    let nsam = 20;
    {
        let mut header = Header::new();
        header.push_record(b"##contig=<ID=chr1,length=1500000>");
        header.push_record(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">");
        for i in 0..nsam {
            header.push_sample(format!("s{i}").as_bytes());
        }
        let mut writer = Writer::from_path(&path, &header, false, Format::Bcf).unwrap();
        // (position, alleles, called allele of samples 0 and 1, of the rest)
        let hom = |a: i32| [G::Phased(a), G::Phased(a)];
        let miss = [G::UnphasedMissing, G::PhasedMissing];
        let lines: [(i64, [&[u8]; 2], [[G; 2]; 3]); 4] = [
            (100, [b"A", b"C"], [hom(1), miss, hom(0)]),
            (200, [b"A", b"C"], [hom(0), miss, hom(1)]),
            (300, [b"A", b"C"], [hom(1), miss, hom(0)]),
            (300, [b"A", b"G"], [hom(0), miss, hom(0)]),
        ];
        for (pos, alleles, [first, second, rest]) in lines {
            let mut record = writer.empty_record();
            record.set_rid(Some(0));
            record.set_pos(pos - 1);
            record.set_alleles(&alleles).unwrap();
            let mut gts = Vec::new();
            gts.extend(first);
            gts.extend(second);
            for _ in 2..nsam {
                gts.extend(rest);
            }
            record.push_genotypes(&gts).unwrap();
            writer.write(&record).unwrap();
        }
    }
    bcf::index::build(&path, None, 1, bcf::index::Type::Csi(14)).unwrap();

    // rare: allele count below floor(20 * 0.1 * 2) = 4
    let (_sit, _ind, rec) = read_vcf(
        &AHashSet::new(),
        &ginfo,
        &path,
        RareAlleles::BelowFrequency(0.1),
        None,
    )
    .unwrap();
    let mut got: Vec<(u32, u32)> = rec
        .records()
        .iter()
        .map(|r| (r.get_position(), r.get_genome()))
        .collect();
    got.sort();
    // only sample 0 (genomes 0 and 1) carries a rare allele at each site
    assert_eq!(
        got,
        vec![(99, 0), (99, 1), (199, 0), (199, 1), (299, 0), (299, 1)]
    );
}

/// With a list of alleles the table holds the carriers of exactly those
/// alleles, common ones included. Listing what the frequency threshold selects
/// must therefore give the same table as the threshold.
#[test]
fn listed_alleles_replace_the_frequency_threshold() {
    use std::io::Write;

    let ginfo = GenomeInfo::from_toml_file("../testdata/dir001/genome.toml").unwrap();
    let vcf_path = "../testdata/dir001/bcf/sel_chr1.bcf";
    let encode = |rare| read_vcf(&AHashSet::new(), &ginfo, vcf_path, rare, None).unwrap();
    // (position, nucleotide, genome) of every record
    let carriers = |rare| {
        let (sites, _, rec) = encode(rare);
        let mut out: Vec<(u32, u8, u32)> = rec
            .records()
            .iter()
            .map(|r| {
                let alleles = sites.get_site_by_position(r.get_position()).unwrap();
                let nth = r.get_allele() as usize - 1;
                let allele = alleles.split(|x| *x == b' ').nth(nth).unwrap();
                (r.get_position(), allele[0], r.get_genome())
            })
            .collect();
        out.sort();
        out
    };
    let every = carriers(RareAlleles::BelowFrequency(1.1));
    let below = carriers(RareAlleles::BelowFrequency(0.05));
    assert!(!below.is_empty() && below.len() < every.len());

    // written out as a user would and read back; the header-less file is
    // 1-based, and an insertion in it is left out
    let mut file = tempfile::NamedTempFile::new().unwrap();
    for (pos, allele, _) in &below {
        writeln!(file, "chr1\t{}\t{}", pos + 1, *allele as char).unwrap();
    }
    writeln!(file, "chr1\t100\tACG").unwrap();
    let (listed, n_left_out) = read_allele_list(file.path(), &ginfo).unwrap();
    assert_eq!(n_left_out, 1);
    assert_eq!(carriers(RareAlleles::Listed(&listed)), below);

    // the complement holds the common alleles
    let common: AlleleSet = every
        .iter()
        .map(|(pos, allele, _)| (*pos, *allele))
        .filter(|allele| !listed.contains(allele))
        .collect();
    let of_common = carriers(RareAlleles::Listed(&common));
    assert_eq!(of_common.len() + below.len(), every.len());
}

#[test]
fn allele_list_errors_are_reported() {
    let ginfo = GenomeInfo::from_toml_file("../testdata/dir001/genome.toml").unwrap();
    let dir = tempfile::tempdir().unwrap();
    for bad in ["chr1\t10", "chrNope\t10\tA", "chr1\tten\tA", "chr1\t0\tA"] {
        let path = dir.path().join("list.tsv");
        std::fs::write(&path, bad).unwrap();
        assert!(read_allele_list(&path, &ginfo).is_err(), "accepted '{bad}'");
    }
}

/// Counting sharing allele by allele must give, for every pair, exactly what
/// the pair-by-pair iterators give.
#[test]
fn by_allele_sharing_matches_pair_by_pair() {
    use crate::share::by_allele::jaccard_by_allele;
    use std::collections::HashMap;

    let ginfo = GenomeInfo::from_toml_file("../testdata/dir001/genome.toml").unwrap();
    let vcf_path = "../testdata/dir001/bcf/sel_chr1.bcf";
    let (_sit, ind, mut rec) = read_vcf(
        &AHashSet::new(),
        &ginfo,
        vcf_path,
        RareAlleles::BelowFrequency(0.05),
        None,
    )
    .unwrap();
    let n_ind = ind.v().len() as u32;

    for by_individual in [true, false] {
        rec.sort_by_position_allele_genome().unwrap();
        let fast = jaccard_by_allele(&rec, by_individual).unwrap();
        assert!(!fast.is_empty());
        let fast: HashMap<(u32, u32), (u32, f64)> = (0..fast.len())
            .map(|k| {
                (
                    (fast.id1[k], fast.id2[k]),
                    (fast.shared[k], fast.jaccard[k]),
                )
            })
            .collect();

        let n = if by_individual {
            rec.sort_by_individual_position_allele().unwrap();
            n_ind
        } else {
            rec.sort_by_genome_position_allele().unwrap();
            2 * n_ind
        };
        let mut n_sharing = 0;
        for id1 in 0..n.min(120) {
            for id2 in 0..id1 {
                let (mut shared, mut union) = (0, 0);
                let mut add = |n1: usize, n2: usize| {
                    shared += n1.min(n2);
                    union += n1.max(n2);
                };
                if by_individual {
                    rec.iter_individual_pair_pos_allele_count(id1, id2)
                        .for_each(|(_, n1, n2)| add(n1, n2));
                } else {
                    rec.iter_genome_pair_pos_allele_count(id1, id2)
                        .for_each(|(_, n1, n2)| add(n1, n2));
                }
                match fast.get(&(id1, id2)) {
                    Some(&(s, j)) => {
                        n_sharing += 1;
                        assert_eq!(s as usize, shared);
                        assert!((j - shared as f64 / union as f64).abs() < 1e-12);
                    }
                    None => assert_eq!(shared, 0),
                }
            }
        }
        assert!(n_sharing > 0);
    }
}
