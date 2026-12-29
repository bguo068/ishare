//! Rare variant sharing counted allele by allele.
//!
//! Visiting every pair of genomes costs time in proportion to the number of
//! pairs, most of which share nothing. Here each rare allele is visited once
//! and only the pairs of its carriers are touched, so the cost follows the
//! number of shared alleles. The result is the list of pairs that share at
//! least one allele; every other pair has a sharing of zero.

use std::fs::File;
use std::io::BufWriter;
use std::path::Path;
use std::sync::Arc;

use arrow_array::{ArrayRef, Float64Array, RecordBatch, UInt32Array};
use error_stack::ResultExt;
use parquet::arrow::arrow_writer::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use rayon::prelude::*;

use crate::error::{IshareError, Result};
use crate::genotype::rare::{GenotypeRecord, GenotypeRecords};
use crate::io::IntoParquet;

/// Pairs that share at least one rare allele, with `id1 > id2`.
#[derive(Debug, Default, PartialEq)]
pub struct SharingPairs {
    pub id1: Vec<u32>,
    pub id2: Vec<u32>,
    /// sum over alleles of the smaller of the two copy numbers
    pub shared: Vec<u32>,
    /// `shared` over the sum of the larger of the two copy numbers
    pub jaccard: Vec<f64>,
}

impl SharingPairs {
    pub fn len(&self) -> usize {
        self.id1.len()
    }
    pub fn is_empty(&self) -> bool {
        self.id1.is_empty()
    }
    /// Keep the pairs for which `keep(shared, union, jaccard)` holds.
    pub fn retain(&mut self, keep: impl Fn(f64, f64, f64) -> bool) {
        let kept: Vec<usize> = (0..self.len())
            .filter(|&k| {
                let shared = self.shared[k] as f64;
                keep(shared, shared / self.jaccard[k], self.jaccard[k])
            })
            .collect();
        self.id1 = kept.iter().map(|&k| self.id1[k]).collect();
        self.id2 = kept.iter().map(|&k| self.id2[k]).collect();
        self.shared = kept.iter().map(|&k| self.shared[k]).collect();
        self.jaccard = kept.iter().map(|&k| self.jaccard[k]).collect();
    }
}

/// Jaccard sharing of every pair of genomes (or of individuals, when
/// `by_individual`) that share at least one allele in `records`, which must
/// be sorted by position, allele and genome.
///
/// A unit's copy number of an allele is 1, or 2 for an individual that is
/// homozygous. As in the pair-by-pair computation, a pair's numerator sums
/// the smaller copy number over alleles and its denominator the larger.
pub fn jaccard_by_allele(records: &GenotypeRecords, by_individual: bool) -> Result<SharingPairs> {
    error_stack::ensure!(
        records.is_sorted_by_position_allele_genome(),
        IshareError::RareGenotype
    );
    let unit = |r: &GenotypeRecord| {
        if by_individual {
            r.get_individual()
        } else {
            r.get_genome()
        }
    };

    let blocks: Vec<&[GenotypeRecord]> = records
        .records()
        .chunk_by(|a, b| a.get_pos_allele() == b.get_pos_allele())
        .collect();

    // copies of rare alleles carried by each unit
    let n_units = records.records().iter().map(unit).max().map_or(0, |m| m as usize + 1);
    let mut carried = vec![0u32; n_units];
    records.records().iter().for_each(|r| carried[unit(r) as usize] += 1);

    // one key per shared allele copy of a pair
    let mut keys: Vec<u64> = blocks
        .par_iter()
        .flat_map_iter(|block| {
            let carriers: Vec<(u32, u32)> = block
                .chunk_by(|a, b| unit(a) == unit(b))
                .map(|copies| (unit(&copies[0]), copies.len() as u32))
                .collect();
            let mut out = Vec::with_capacity(carriers.len() * (carriers.len() - 1) / 2);
            for (k, &(lo, n_lo)) in carriers.iter().enumerate() {
                for &(hi, n_hi) in &carriers[k + 1..] {
                    let key = ((hi as u64) << 32) | lo as u64;
                    for _ in 0..n_lo.min(n_hi) {
                        out.push(key);
                    }
                }
            }
            out
        })
        .collect();
    keys.par_sort_unstable();

    let mut res = SharingPairs::default();
    for run in keys.chunk_by(|a, b| a == b) {
        let (id1, id2) = ((run[0] >> 32) as u32, run[0] as u32);
        let shared = run.len() as u32;
        let union = carried[id1 as usize] + carried[id2 as usize] - shared;
        res.id1.push(id1);
        res.id2.push(id2);
        res.shared.push(shared);
        res.jaccard.push(shared as f64 / union as f64);
    }
    Ok(res)
}

impl IntoParquet for SharingPairs {
    /// One row per pair, with columns `id1`, `id2`, `shared` and `sharing`.
    fn into_parquet(self, p: impl AsRef<Path>) -> Result<()> {
        let batch = RecordBatch::try_from_iter(vec![
            ("id1", Arc::new(UInt32Array::from(self.id1)) as ArrayRef),
            ("id2", Arc::new(UInt32Array::from(self.id2)) as ArrayRef),
            ("shared", Arc::new(UInt32Array::from(self.shared)) as ArrayRef),
            ("sharing", Arc::new(Float64Array::from(self.jaccard)) as ArrayRef),
        ])
        .change_context(IshareError::Matrix)?;
        let file = BufWriter::new(File::create(p).change_context(IshareError::Matrix)?);
        let props = WriterProperties::builder()
            .set_compression(Compression::ZSTD(ZstdLevel::default()))
            .build();
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(props))
            .change_context(IshareError::Matrix)?;
        writer.write(&batch).change_context(IshareError::Matrix)?;
        writer.close().change_context(IshareError::Matrix)?;
        Ok(())
    }
}
