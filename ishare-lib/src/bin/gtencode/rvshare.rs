use ahash::AHashMap;
use itertools::Itertools;
use log::info;
use log::warn;
use slice_group_by::GroupByMut;
use std::path::PathBuf;

use crate::args::Level;
use crate::args::SharingMetric;
use crate::args::SharingType;
use crate::utils::drop_reference_allele;
use crate::utils::prep_groups;
use crate::utils::read_and_concat_rare_genotypes;

use super::{GtencodeError, Result};
use error_stack::*;

use super::Commands;
use ishare::genotype::rare::GenotypeRecords;
use ishare::io::IntoParquet;
use ishare::share::mat::NamedMatrix;
use rayon::prelude::*;

struct CliParameters {
    level: Level,
    sharing_type: SharingType,
    min_sharing: f64,
    min_denominator: f64,
    min_numerator: f64,
    aggregate_only: bool,
    chunk_size: usize,
    metric: SharingMetric,
    min_ac: u32,
    max_ac: u32,
}

struct ChunkResult {
    paires_vec: Vec<(u32, u32, f64)>, // id1, id2, sharing
    npairs: u32,
    running_sum: f64,
}

pub fn main_rvshare(args: &Commands) -> Result<()> {
    if let Commands::RvShare {
        rec,
        id,
        groups,
        level,
        sharing_type,
        min_sharing,
        min_denominator,
        min_numerator,
        output,
        aggregate_only,
        chunk_size,
        metric,
        min_ac,
        max_ac,
        from_processed_records,
        to_processed_records,
        target_group_pairs,
        by_allele,
        alt_only,
    } = args
    {
        let min_jaccard = min_sharing.unwrap_or(-1.0f64);
        let min_total = min_denominator.unwrap_or(0.0f64);
        let min_shared = min_numerator.unwrap_or(0.0f64);
        let min_ac = min_ac.as_ref().unwrap_or(&0);
        let max_ac = max_ac.as_ref().unwrap_or(&u32::MAX);

        // use this struct to avoid passing them individually in function calls
        let cli = CliParameters {
            level: *level,
            sharing_type: *sharing_type,
            min_sharing: min_jaccard,
            min_numerator: min_shared,
            min_denominator: min_total,
            aggregate_only: *aggregate_only,
            chunk_size: *chunk_size,
            metric: *metric,
            min_ac: *min_ac,
            max_ac: *max_ac,
        };

        if groups.is_some() && !id.is_some() && !id.as_ref().unwrap_or(&vec![]).is_empty() {
            warn!("WARN: when --groups is set, --id options are ignored");
        }

        let (mut records, inds, freq_map) = if *from_processed_records {
            info!("read input genotype records from processed records");
            // read processed records
            let mut records =
                GenotypeRecords::from_parquet_file(&rec[0]).change_context(GtencodeError::Input)?;
            if *alt_only {
                drop_reference_allele(&mut records);
            }
            let ind_file = rec[0].with_extension("ind");
            let inds = ishare::indiv::Individuals::from_parquet_file(&ind_file)
                .change_context(GtencodeError::Input)
                .attach("fail to read individual file")?;
            let freq_map = if matches!(cli.metric, SharingMetric::GRM) {
                let mut records_for_freq =
                    GenotypeRecords::from_parquet_file(rec[0].with_extension("rec2"))
                        .change_context(GtencodeError::Input)?;
                if *alt_only {
                    drop_reference_allele(&mut records_for_freq);
                }
                info!("build allele frequency map");
                crate::utils::calc_allele_frequency(&mut records_for_freq, inds.v().len() * 2)
                    .change_context(GtencodeError::Input)?
            } else {
                AHashMap::new()
            };

            (records, inds, freq_map)
        } else {
            info!("read and concat genotype records");
            let (mut records, inds) = read_and_concat_rare_genotypes(rec, cli.min_ac, cli.max_ac)?;
            if *alt_only {
                info!("leave out rare copies of the reference allele");
                drop_reference_allele(&mut records);
            }
            let freq_map = if matches!(cli.metric, SharingMetric::GRM) {
                info!("build allele frequency map");
                let freq_map =
                    crate::utils::calc_allele_frequency(&mut records, inds.v().len() * 2)
                        .change_context(GtencodeError::Input)?;
                if *to_processed_records {
                    records
                        .clone()
                        .into_parquet_file(rec[0].with_extension("rec2"))
                        .change_context(GtencodeError::Output)
                        .attach("fail to write records file for allele frequency calculation")?;
                }
                freq_map
            } else {
                AHashMap::new()
            };

            info!("sort records according sharing level");
            match &level {
                Level::IndividualLevel => {
                    records
                        .sort_by_individual_position_allele()
                        .change_context(GtencodeError::Library)
                        .attach("fail to sort genotype records by individual/position/allele")?;
                }
                Level::HaplotypeLevel => {
                    records
                        .sort_by_genome_position_allele()
                        .change_context(GtencodeError::Library)
                        .attach("fail to sort genotype records by genome position allele")?;
                }
            }
            if *to_processed_records {
                info!("write processed genotype records to file");
                let p = output
                    .as_ref()
                    .unwrap_or(&PathBuf::from("merged.rec"))
                    .with_extension("rec");
                records
                    .clone()
                    .into_parquet_file(&p)
                    .change_context(GtencodeError::Output)
                    .attach("fail to write merged records")?;
                inds.clone()
                    .into_parquet_file(p.with_extension("ind"))
                    .change_context(GtencodeError::Output)
                    .attach("fail to write ind file for merged records")?;
            }
            (records, inds, freq_map)
        };

        if *to_processed_records {
            info!("successfully processed genotype records. Exit");
            return Ok(());
        }

        // create a file to write aggregate per group pairs
        let agg_file_path = output
            .as_ref()
            .unwrap_or(&PathBuf::from("gtencode_jaccard"))
            .with_extension("aggfile");
        let mut aggfile = std::fs::File::create(agg_file_path)
            // .map(std::io::BufWriter::new)
            .change_context(GtencodeError::Output)
            .attach("fail to create output file to write aggregates")?;

        info!("prep groups mapping from group name to a vector of Ids in that group");
        let group_map = prep_groups(id, groups, level, &inds)?;

        let target_group_pairs =
            prep_target_group_pairs(&group_map, target_group_pairs, cli.sharing_type)?;

        // ensure level and sort status are consistent and consolidate records for only target samples
        // FIXME: need to allow filtering while reading records from parquet, instead of slurp in everything
        // before filtering
        info!("consolidate genotype records only for targeted individuals or genomes");
        {
            let mut target_ids: Vec<u32> = vec![];
            {
                let mut tgrp = ahash::AHashSet::new();
                target_group_pairs.iter().for_each(|(grp1, grp2)| {
                    tgrp.insert(grp1);
                    tgrp.insert(grp2);
                });
                for grp in tgrp.iter() {
                    target_ids.extend(group_map[*grp].iter());
                }
                target_ids.sort();
                eprintln!("target_ids counts: {}", target_ids.len());
            }

            match &level {
                Level::IndividualLevel => {
                    ensure!(
                records.is_sorted_by_individual_position_allele(),
                GtencodeError::Input.into_report().attach("requested individual level sharing analysis but genotype records is not sorted by individual/position/allele")
                );

                    records
                        .records_mut()
                        .linear_group_by_key_mut(|s| s.get_individual())
                        .merge_join_by(target_ids.iter(), |a, b| a[0].get_individual().cmp(*b))
                        .for_each(|e| {
                            if let itertools::EitherOrBoth::Left(to_exclude) = e {
                                to_exclude.iter_mut().for_each(|rec| rec.set_sentinel());
                            }
                        });
                    records.records_mut().retain(|rec| !rec.is_sentinel());
                    eprintln!("record counts: {}", records.records().len());
                }
                Level::HaplotypeLevel => {
                    ensure!(
                records.is_sorted_by_genome_position_allele(),
                GtencodeError::Input.into_report().attach("requested haplotype level sharing analysis but genotype records is not sorted by individual/position/allele")
                );
                    records
                        .records_mut()
                        .linear_group_by_key_mut(|s| s.get_genome())
                        .merge_join_by(target_ids.iter(), |a, b| a[0].get_genome().cmp(*b))
                        .for_each(|e| {
                            if let itertools::EitherOrBoth::Left(to_exclude) = e {
                                to_exclude.iter_mut().for_each(|rec| rec.set_sentinel());
                            }
                        });
                    records.records_mut().retain(|rec| !rec.is_sentinel());
                }
            }
        }

        if *by_allele {
            return share_by_allele(records, &cli, &mut aggfile, output);
        }

        let grm_sites = GrmSites::new(freq_map, cli.level);

        // process id pairs in each group pair
        let mut id_pairs = vec![];
        for (grp1, grp2) in target_group_pairs.iter() {
            let ids1 = &group_map[grp1];
            let ids2 = &group_map[grp2];
            // avoid repeated calculation such as grp1-grp2 and then grp2- rp1
            if grp1 < grp2 {
                continue;
            }
            id_pairs.clear();
            if grp1 == grp2 && !matches!(cli.sharing_type, SharingType::BetweenGroup) {
                id_pairs.extend(
                    ids1.iter()
                        .copied()
                        .cartesian_product(ids2.iter().copied())
                        // filter to avoid duplicated calculation when a and b are in the same group
                        .filter(|(a, b)| a > b),
                );
            }
            if grp1 != grp2 && !matches!(cli.sharing_type, SharingType::WithinGroup) {
                id_pairs.extend(
                    ids1.iter()
                        .copied()
                        .cartesian_product(ids2.iter().copied())
                        // order them
                        .map(|(a, b)| if a < b { (b, a) } else { (a, b) })
                        .collect_vec(),
                );
            };
            id_pairs.par_sort_unstable();

            info!(
                "process group pair of '{grp1}' and '{grp2}' with {} pairs of genomes/individuals",
                id_pairs.len()
            );

            // process group pairs
            let res = process_group_pair(&records, id_pairs.as_slice(), &cli, &grm_sites)?;

            // write result for a group pair
            write_results_for_a_group_pair(
                (grp1, grp2),
                (ids1, ids2),
                res,
                &mut aggfile,
                cli.aggregate_only,
                cli.level,
                output,
            )?;
        }
    }
    Ok(())
}

/// Sharing of all pairs of the target ids, counted allele by allele.
fn share_by_allele(
    mut records: GenotypeRecords,
    cli: &CliParameters,
    aggfile: &mut std::fs::File,
    output: &Option<PathBuf>,
) -> Result<()> {
    use ishare::share::by_allele::jaccard_by_allele;
    use std::io::Write;

    ensure!(
        matches!(cli.metric, SharingMetric::Jaccard),
        GtencodeError::Input
            .into_report()
            .attach("--by-allele supports the jaccard metric only")
    );
    let by_individual = matches!(cli.level, Level::IndividualLevel);
    let mut ids: Vec<u32> = records
        .records()
        .iter()
        .map(|r| if by_individual { r.get_individual() } else { r.get_genome() })
        .collect();
    ids.par_sort_unstable();
    ids.dedup();
    // ids without any rare allele are absent from the records; they share nothing
    let n_carriers = ids.len();

    info!("sort records by position, allele and genome");
    records
        .sort_by_position_allele_genome()
        .change_context(GtencodeError::Library)
        .attach("fail to sort genotype records by position/allele/genome")?;
    info!("count sharing allele by allele");
    let mut pairs = jaccard_by_allele(&records, by_individual)
        .change_context(GtencodeError::Library)
        .attach("fail to count sharing by allele")?;
    pairs.retain(|shared, total, sharing| {
        shared >= cli.min_numerator && total >= cli.min_denominator && sharing >= cli.min_sharing
    });
    let sum: f64 = pairs.jaccard.iter().sum();
    info!(
        "{} pairs share a rare allele, among {n_carriers} ids that carry one",
        pairs.len()
    );
    // number of sharing pairs and the sum of their sharing; the mean over all
    // pairs is the sum divided by the number of pairs of the ids analysed
    writeln!(aggfile, "by_allele\t{}\t{sum}", pairs.len())
        .change_context(GtencodeError::Output)
        .attach("fail to write aggregate into file")?;

    if cli.aggregate_only {
        return Ok(());
    }
    match output {
        Some(output) => {
            let p = output.with_extension("pairs");
            pairs
                .into_parquet(&p)
                .change_context(GtencodeError::Output)
                .attach("fail to write the table of sharing pairs")?;
            info!("wrote {p:?}");
        }
        None => {
            for k in 0..pairs.len() {
                println!(
                    "id1={}, id2={}, shared={}, sharing: {:.6}",
                    pairs.id1[k], pairs.id2[k], pairs.shared[k], pairs.jaccard[k]
                );
            }
        }
    }
    Ok(())
}

/// The count of an allele in each member of a pair, for every allele that
/// either member carries.
type AlleleCounts = ((u32, u8), usize, usize);

/// Jaccard index of a pair: (shared copies, total copies).
fn jaccard_counts(counts: impl Iterator<Item = AlleleCounts>) -> (f64, f64) {
    counts.fold((0.0, 0.0), |(shared, total), (_, n1, n2)| {
        (shared + n1.min(n2) as f64, total + n1.max(n2) as f64)
    })
}

/// Cosine similarity of a pair: (dot product, product of the two norms).
fn cosine_parts(counts: impl Iterator<Item = AlleleCounts>) -> (f64, f64) {
    let (dot, sq1, sq2) = counts.fold((0.0, 0.0, 0.0), |(dot, sq1, sq2), (_, n1, n2)| {
        let (n1, n2) = (n1 as f64, n2 as f64);
        (dot + n1 * n2, sq1 + n1 * n1, sq2 + n2 * n2)
    });
    (dot, (sq1 * sq2).sqrt())
}

/// The genetic relationship matrix of GCTA and PLINK over the alleles of
/// the table: the mean over sites of (x1 - c p)(x2 - c p) / (c p (1 - p)),
/// where x is the count of the allele in a member of the pair, p its
/// frequency in the whole file and c the copies a member can carry.
///
/// A pair's records only cover the alleles that one of the two carries. At
/// every other site the term is c p / (1 - p), so the sum of that term over
/// all sites is kept and corrected at the sites a pair does carry.
struct GrmSites {
    freq: AHashMap<(u32, u8), f64>,
    ploidy: f64,
    n_sites: f64,
    noncarrier_sum: f64,
}

impl GrmSites {
    fn new(mut freq: AHashMap<(u32, u8), f64>, level: Level) -> Self {
        // a fixed allele has no variance and no term
        freq.retain(|_, p| *p > 0.0 && *p < 1.0);
        let ploidy = match level {
            Level::IndividualLevel => 2.0,
            Level::HaplotypeLevel => 1.0,
        };
        let noncarrier_sum = freq.values().map(|p| ploidy * p / (1.0 - p)).sum();
        let n_sites = freq.len() as f64;
        Self {
            freq,
            ploidy,
            n_sites,
            noncarrier_sum,
        }
    }

    fn relationship(&self, counts: impl Iterator<Item = AlleleCounts>) -> f64 {
        let c = self.ploidy;
        let carried: f64 = counts
            .filter_map(|(pos_allele, n1, n2)| {
                let p = *self.freq.get(&pos_allele)?;
                let (n1, n2) = (n1 as f64, n2 as f64);
                // the term of the site less its non-carrier term
                Some((n1 * n2 - c * p * (n1 + n2)) / (c * p * (1.0 - p)))
            })
            .sum();
        (self.noncarrier_sum + carried) / self.n_sites
    }
}

fn process_group_pair(
    records: &GenotypeRecords,
    pairs: &[(u32, u32)],
    cli: &CliParameters,
    grm_sites: &GrmSites,
) -> Result<Vec<ChunkResult>> {
    // run in parallel and collect row results
    let res: Vec<_> = pairs
        .par_chunks(cli.chunk_size)
        .map(|chunk| {
            let mut local_vec = Vec::<(u32, u32, f64)>::with_capacity(chunk.len());
            let mut npairs = 0;
            let mut running_sum = 0.0f64;

            for &(id1, id2) in chunk {
                let counts = match cli.level {
                    Level::IndividualLevel => itertools::Either::Left(
                        records.iter_individual_pair_pos_allele_count(id1, id2),
                    ),
                    Level::HaplotypeLevel => itertools::Either::Right(
                        records.iter_genome_pair_pos_allele_count(id1, id2),
                    ),
                };
                let sharing = match cli.metric {
                    SharingMetric::Jaccard => {
                        let (shared, total) = jaccard_counts(counts);
                        if total < cli.min_denominator || shared < cli.min_numerator {
                            continue;
                        }
                        shared / total
                    }
                    SharingMetric::Cosine => {
                        let (dot, norms) = cosine_parts(counts);
                        if norms < cli.min_denominator || dot < cli.min_numerator {
                            continue;
                        }
                        dot / norms
                    }
                    // a relationship can be negative, so only --min-sharing applies
                    SharingMetric::GRM => grm_sites.relationship(counts),
                };
                if sharing < cli.min_sharing {
                    continue;
                }
                let out = (id1, id2, sharing);

                npairs += 1;
                running_sum += sharing;

                if !cli.aggregate_only {
                    local_vec.push(out);
                }
            }
            ChunkResult {
                paires_vec: local_vec,
                npairs,
                running_sum,
            }
        })
        .collect::<Vec<_>>();
    Ok(res)
}

fn write_results_for_a_group_pair(
    groups: (&str, &str),
    ids: (&[u32], &[u32]),
    res: Vec<ChunkResult>,
    aggrefile: &mut std::fs::File,
    aggregate_only: bool,
    level: Level,
    output: &Option<PathBuf>,
) -> Result<()> {
    let (grp1, grp2) = groups;
    let (ids1, ids2) = ids;
    // for identicial sets, elements correponsing to lower matrix is not
    // calculated use this as an indicator to fill the the low part of
    // the matrix when updating the full jaccard matrix
    let identifical = grp1 == grp2;

    let mut resmat = NamedMatrix::new(ids1.to_vec(), ids2.to_vec());

    let mut grand_npairs = 0;
    let mut grand_running_sum = 0.0f64;
    for chunk_res in res {
        grand_npairs += chunk_res.npairs;
        grand_running_sum += chunk_res.running_sum;
        for (id1, id2, sharing) in chunk_res.paires_vec {
            if output.is_none() {
                match level {
                    Level::HaplotypeLevel => {
                        println!("g1={id1}, g2={id2}, sharing: {sharing:.6}",);
                    }
                    Level::IndividualLevel => {
                        println!("ind1={id1}, ind2={id2}, sharing: {sharing:.6}",);
                    }
                }
            }
            // update the matrix
            resmat.set_by_names(id1, id2, sharing);
            if identifical {
                resmat.set_by_names(id2, id1, sharing);
            }
        }
    }
    let grand_mean = grand_running_sum / (grand_npairs as f64);
    use std::io::Write;

    writeln!(aggrefile, "{grp1}\t{grp2}\t{grand_npairs}\t{grand_mean}")
        .change_context(GtencodeError::Output)
        .attach("fail to write aggregate into file")?;

    if output.is_none() {
        println!("group1={grp1}, group2={grp2}, npairs={grand_npairs}, grand_mean={grand_mean}");
    }

    if !aggregate_only {
        // write matrix to files
        if let Some(output) = output.as_ref() {
            let p = output.with_extension("jac.avg.txt");
            std::fs::write(p, format!("{grand_mean}"))
                .change_context(GtencodeError::Output)
                .attach("error write jav.avg.txt")?;
            let p = output.with_extension(format!("{grp1}_{grp2}.jac"));
            println!("WARN: output option is specified, results are not printed on the screen, check file {p:?}");
            // println!("\n writing...");
            resmat
                .into_parquet(&p)
                .change_context(GtencodeError::Output)?
        }
    }
    Ok(())
}

fn prep_target_group_pairs(
    group_map: &std::collections::HashMap<String, Vec<u32>>,
    target_group_pairs_file: &Option<PathBuf>,
    sharing_type: SharingType,
) -> Result<Vec<(String, String)>> {
    let mut target_group_pair = vec![];

    if let Some(p) = target_group_pairs_file.as_ref() {
        for line in std::fs::read_to_string(p)
            .change_context(GtencodeError::Input)
            .attach("fail to read target group pair file")?
            .trim()
            .split("\n")
        {
            let mut fields = line.trim().split("\t");
            let mut grp1 = fields
                .next()
                .ok_or(GtencodeError::Input)
                .attach("fail to parse column 1 in target group file")?
                .to_owned();
            if !group_map.contains_key(&grp1) {
                eprintln!("{grp1} is not a valid group name, related group paris are ignored");
                continue;
            }
            let mut grp2 = fields
                .next()
                .ok_or(GtencodeError::Input)
                .attach("fail to parse column 2 in target group file")?
                .to_owned();
            if !group_map.contains_key(&grp2) {
                eprintln!("{grp2} is not a valid group name, related group paris are ignored");
                continue;
            }
            if grp1 < grp2 {
                std::mem::swap(&mut grp1, &mut grp2);
            }
            target_group_pair.push((grp1, grp2));
        }
    } else {
        for grp1 in group_map.keys() {
            for grp2 in group_map.keys() {
                // avoid repeated calculation such as grp1-grp2 and then grp2- rp1
                if grp1 < grp2 {
                    continue;
                }
                if grp1 == grp2 && !matches!(sharing_type, SharingType::BetweenGroup) {
                    target_group_pair.push((grp1.to_owned(), grp2.to_owned()))
                }
                if grp1 != grp2 && !matches!(sharing_type, SharingType::WithinGroup) {
                    target_group_pair.push((grp1.to_owned(), grp2.to_owned()))
                };
            }
        }
    }
    target_group_pair.sort();

    Ok(target_group_pair)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::calc_allele_frequency;
    use ishare::genotype::rare::{GenotypeRecord, GenotypeRecordSortStatus};

    const N_GENOMES: usize = 8;
    // (position, genome): individual 0 is homozygous at 10 and shares 20 with
    // individual 1; individual 3 alone carries 30
    const CARRIERS: [(u32, u32); 5] = [(10, 0), (10, 1), (20, 0), (20, 2), (30, 6)];

    fn records() -> GenotypeRecords {
        let recs = CARRIERS
            .iter()
            .map(|&(position, genome)| {
                let mut rec = GenotypeRecord::new(0);
                rec.set(position, genome, 2);
                rec
            })
            .collect();
        GenotypeRecords::new(recs, GenotypeRecordSortStatus::Unsorted)
    }

    /// The GRM written out over every site, carried or not.
    fn dense_relationship(id1: u32, id2: u32, ploidy: u32) -> f64 {
        let count = |position: u32, id: u32| {
            CARRIERS
                .iter()
                .filter(|&&(pos, genome)| pos == position && genome / ploidy == id)
                .count() as f64
        };
        let c = ploidy as f64;
        let terms = [10, 20, 30].map(|position| {
            let carriers = CARRIERS.iter().filter(|c| c.0 == position).count();
            let p = carriers as f64 / N_GENOMES as f64;
            (count(position, id1) - c * p) * (count(position, id2) - c * p) / (c * p * (1.0 - p))
        });
        terms.iter().sum::<f64>() / terms.len() as f64
    }

    #[test]
    fn grm_of_individuals_equals_the_sum_over_all_sites() {
        let mut recs = records();
        let freq = calc_allele_frequency(&mut recs, N_GENOMES).unwrap();
        recs.sort_by_individual_position_allele().unwrap();
        let sites = GrmSites::new(freq, Level::IndividualLevel);
        for (id1, id2) in [(1, 0), (2, 0), (3, 0), (3, 2), (3, 1)] {
            let got = sites.relationship(recs.iter_individual_pair_pos_allele_count(id1, id2));
            assert!((got - dense_relationship(id1, id2, 2)).abs() < 1e-12);
        }
    }

    #[test]
    fn grm_of_genomes_equals_the_sum_over_all_sites() {
        let mut recs = records();
        let freq = calc_allele_frequency(&mut recs, N_GENOMES).unwrap();
        recs.sort_by_genome_position_allele().unwrap();
        let sites = GrmSites::new(freq, Level::HaplotypeLevel);
        for (id1, id2) in [(1, 0), (2, 0), (6, 0), (7, 3)] {
            let got = sites.relationship(recs.iter_genome_pair_pos_allele_count(id1, id2));
            assert!((got - dense_relationship(id1, id2, 1)).abs() < 1e-12);
        }
    }

    #[test]
    fn cosine_is_the_dot_product_over_the_product_of_norms() {
        // counts (2, 1) and (1, 0): dot 2, norms sqrt(5) and 1
        let counts = [((10, 2), 2, 1), ((20, 2), 1, 0)];
        let (dot, norms) = cosine_parts(counts.into_iter());
        assert_eq!(dot, 2.0);
        assert!((norms - 5f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn jaccard_counts_shared_and_total_copies() {
        let counts = [((10, 2), 2, 1), ((20, 2), 1, 0), ((30, 2), 0, 1)];
        assert_eq!(jaccard_counts(counts.into_iter()), (1.0, 4.0));
    }
}
