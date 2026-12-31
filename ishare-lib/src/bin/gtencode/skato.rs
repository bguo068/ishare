use super::{GtencodeError, Result};
use error_stack::*;
use skato::*;

use super::Commands;
use ishare::{
    genotype::rare::{GenotypeRecord, GenotypeRecords},
    indiv::Individuals,
    site::Sites,
};
use std::collections::BTreeMap;

/// Carriers of each allele. Alleles of one site are separate variants, and an
/// individual with two copies has one entry.
fn carriers_by_allele(records: &[GenotypeRecord]) -> Vec<Carriers> {
    let mut variants = BTreeMap::<(u32, u8), BTreeMap<u32, f64>>::new();
    for r in records {
        let copies = variants.entry(r.get_pos_allele()).or_default();
        *copies.entry(r.get_individual()).or_default() += 1.0;
    }
    variants
        .into_values()
        .map(|carriers| carriers.into_iter().collect())
        .collect()
}

pub fn main_skato(args: &Commands) -> Result<()> {
    if let Commands::Skato {
        rec,
        genomes: _,
        window,
        step,
    } = args
    {
        // read files
        let mut records =
            GenotypeRecords::from_parquet_file(rec).change_context(GtencodeError::Input)?;

        let ind_file = rec.with_extension("ind");
        let inds =
            Individuals::from_parquet_file(&ind_file).change_context(GtencodeError::Input)?;

        let sites_file = rec.with_extension("sit");
        let sites = Sites::from_parquet_file(&sites_file).change_context(GtencodeError::Input)?;

        println!("number of individuals: {}", inds.v().len());
        println!("number of sites      : {}", sites.len());

        // check sort status
        println!("check sort status of genotype records");
        if !records.is_sorted_by_position_genome_allele_slow() {
            records.assume_unsorted();
            println!("sorting gennotype");
            records
                .sort_by_position_genome_allele()
                .change_context(GtencodeError::Library)?;
        }

        // data slices
        let all_records = records.records();
        let sitepos = sites.get_gw_pos_slice();
        assert!(sitepos.is_sorted());

        let it1 = (0..sitepos.len()).step_by(*step);
        let it2 = (0..sitepos.len()).skip(*window).step_by(*step);

        let mut total_steps = (sitepos.len() - *window) / (*step);
        if ((sitepos.len() - *window) % (*step)) != 0 {
            total_steps += 1;
        }
        // others --------------------
        let nsams = inds.v().len();
        println!("\trun logistic regression");
        // make a fake x matrix
        let mut x = Array2::<f64>::from_elem([nsams, 1], 1.0);
        x.iter_mut()
            .enumerate()
            .for_each(|(i, x)| *x = (i / 2) as f64);

        // make a fake y matrix
        let y = Array1::<f64>::from_iter((0..nsams).map(|n| (n % 2) as f64));
        let null = NullModel::fit(&x, &y);
        let bootstrap = (nsams < SMALL_SAMPLE)
            .then(|| BootstrapResiduals::new(&null, BOOTSTRAPS, &mut rand::rng()));

        // iterator windows
        for (istep, (min_idx, max_idx)) in it1.zip(it2).enumerate() {
            let min_pos = sitepos[min_idx];
            let max_pos = sitepos[max_idx];
            let span_pos = max_pos - min_pos;
            println!(
                "istep = {istep}, percentage = {:.4} ======================",
                istep as f64 / total_steps as f64
            );
            println!("\tsite min_pos = {min_pos}, site max_pos = {max_pos}, span = {span_pos}");
            println!("\tnumber of selected sites  : {}", *window);

            let sel_records = {
                let s = all_records.partition_point(|x| x.get_position() < min_pos);
                let e = all_records.partition_point(|x| x.get_position() < max_pos);
                // dbg!(s, e, min_pos, max_pos);
                &all_records[s..e]
            };
            if sel_records.is_empty() {
                continue;
            }
            println!("\tnumber of selected records: {}", sel_records.len());
            let variants = carriers_by_allele(sel_records);
            let result = test_variant_set(&null, &variants, bootstrap.as_ref());
            println!("\tnumber of variants        : {}", variants.len());
            println!("\trho with smallest p-value : {}", result.best_rho());
            println!("t_pval = {:e}", result.p_value);
        }
    }
    Ok(())
}
