#![allow(clippy::result_large_err)]

use ahash::{AHashSet, HashMap};

use ishare::{
    genome::GenomeInfo,
    genotype::{afreq::get_afreq_from_vcf_genome_wide, rare::GenotypeRecords},
    gmap::GeneticMap,
    indiv::Individuals,
    share::{
        ibd::{
            coverage::CovCounter,
            filter::{self as flt, IbdPeak},
            ibdseg::IbdSeg,
            ibdset::{IbdSet, IbdSetPloidyStatus, IbdSetSortStatus},
        },
        mat::NamedMatrix,
        pairs::PairChunkIter,
    },
    site::Sites,
    stat::{
        ihs::{adjust_pvalues as adjust, ihs_from_vcfs, IhsParams, PvalueCorrection},
        xirs::{XirsBuilder, XirsBuilder2},
    },
    utils::path::from_prefix,
    vcf::read_vcf,
};
use numpy::{IntoPyArray, ToPyArray};
use pyo3::{
    exceptions::{PyOSError, PyValueError},
    prelude::*,
    types::{PyDict, PyList},
};
use rayon::prelude::*;
use std::sync::Arc;

fn convert_err<E>(e: E) -> PyErr
where
    E: std::fmt::Display,
{
    PyOSError::new_err(e.to_string())
}

#[pyclass]
struct GInfo {
    pub ginfo: Arc<GenomeInfo>,
}

#[pymethods]
impl GInfo {
    #[new]
    fn new(
        name: String,
        chromsizes: Vec<u32>,
        chromnames: Vec<String>,
        additional_chromname_2_id_map: HashMap<String, usize>,
    ) -> PyResult<Self> {
        let errm = |m| Err(PyErr::new::<PyValueError, _>(m));
        if chromsizes.len() != chromnames.len() {
            return errm("chromsizes length not equal to chrnames length");
        }
        // add chromnames and its order into idx map
        let mut idx: HashMap<String, usize> = chromnames
            .iter()
            .enumerate()
            .map(|(i, n)| (n.to_owned(), i))
            .collect();
        // validate the length of chromnames
        if idx.len() != chromsizes.len() {
            return errm("the chromnames should be unique and has the same length as chromsizes");
        }
        // add additional name to id mappings
        for (k, v) in additional_chromname_2_id_map.iter() {
            match idx.get(k) {
                Some(v2) => {
                    if v != v2 {
                        return errm("chromname conflicts between chromnames and additional_chromname_2_id_map");
                    }
                }
                None => {
                    idx.insert(k.to_owned(), *v);
                }
            }
        }

        // calculate cumsum for gw_starts
        let gwstarts = {
            let mut s = 0;
            let mut v = vec![0u32];
            for x in chromsizes.iter().take(chromsizes.len() - 1) {
                s += *x;
                v.push(s);
            }
            v
        };
        let ginfo = Arc::new(GenomeInfo::new_from_parts(
            name, chromsizes, chromnames, idx, gwstarts,
        ));

        Ok(GInfo { ginfo })
    }

    /// read a genome info toml file (genetic map files listed in it are
    /// relative to the toml file)
    #[staticmethod]
    fn from_toml_file(path: &str) -> PyResult<Self> {
        let ginfo = GenomeInfo::from_toml_file(path).map_err(convert_err)?;
        Ok(GInfo {
            ginfo: Arc::new(ginfo),
        })
    }
}

#[pyclass]
struct GMap {
    pub gmap: Arc<GeneticMap>,
}
#[pymethods]
impl GMap {
    #[staticmethod]
    /// position is 0-based, position indicate the left bound of a base-pair
    fn from_list(mut lst: Vec<(u32, f32)>, chrlen: u32) -> PyResult<Self> {
        // trimming
        lst.retain(|x| x.0 < chrlen);
        if lst.len() < 2 {
            return Err(PyErr::new::<PyValueError, _>(
                "argument `lst`  must have a length >=2 after trimming ends",
            ));
        }

        // add left ends
        if lst.first().unwrap().0 != 0 {
            lst.insert(0, (0, 0.0));
        }

        // add right end
        let (last_bp, last_cm) = lst.last().unwrap();
        let (last_bp, last_cm) = (*last_bp, *last_cm);
        let average_rate = last_cm / (last_bp + 1) as f32;
        if last_bp != chrlen - 1 {
            lst.push((chrlen - 1, (chrlen - 1) as f32 * average_rate));
        }

        let gmap = Arc::new(GeneticMap::from_vec(lst));
        Ok(Self { gmap })
    }
    #[staticmethod]
    fn from_plink_map_file(p: &str, chrlen: u32) -> PyResult<Self> {
        Ok(Self {
            gmap: Arc::new(GeneticMap::from_plink_map(p, chrlen).unwrap()),
        })
    }
    /// genome-wide map from the genetic map files listed in a genome info
    /// toml file (see `GInfo.from_toml_file`)
    #[staticmethod]
    fn from_ginfo(ginfo: &GInfo) -> PyResult<Self> {
        let gmap = GeneticMap::from_genome_info(&ginfo.ginfo).map_err(convert_err)?;
        Ok(Self {
            gmap: Arc::new(gmap),
        })
    }
    #[staticmethod]
    fn from_constant_rate(rate: f32, chrlen: u32) -> PyResult<Self> {
        Ok(Self {
            gmap: Arc::new(GeneticMap::from_constant_rate(rate, chrlen)),
        })
    }

    #[staticmethod]
    fn from_list_of_gmap<'py>(lst_gmap: Bound<'py, PyList>) -> PyResult<Self> {
        let (mut bp_offset, mut cm_offset) = (0, 0.0);
        let mut out = vec![];
        for gmap in lst_gmap.into_iter() {
            let gmap: PyRefMut<GMap> = gmap.extract()?;
            let v = gmap.gmap.as_slice();
            // add data
            for (chr_bp, chr_cm) in v {
                out.push((chr_bp + bp_offset, chr_cm + cm_offset))
            }

            // update offsets
            let (bp1, cm1) = v[v.len() - 1];
            let (bp2, cm2) = v[v.len() - 2];
            let last_rate = (cm1 - cm2) / (bp1 - bp2) as f32;
            let bp_len = bp1 + 1;
            let cm_len = cm1 + last_rate * 1.0;
            bp_offset += bp_len;
            cm_offset += cm_len;
        }
        Ok(GMap {
            gmap: Arc::new(GeneticMap::from_vec(out)),
        })
    }
}

/// a version of IbdSet to construct pyclass (no references)
#[pyclass]
struct Ibd {
    gmap: Arc<GeneticMap>,
    ginfo: Arc<GenomeInfo>,
    inds: Arc<Individuals>,
    ibd: Vec<IbdSeg>,
    ploidy_status: IbdSetPloidyStatus,
    sort_status: IbdSetSortStatus,
}
#[pymethods]
impl Ibd {
    #[new]
    fn new(
        ginfo: &GInfo,
        gmap: &GMap,
        ibd_files: Vec<String>,
        ibd_format: String,
        samples: Vec<String>,
    ) -> PyResult<Self> {
        // individuals
        let inds = Arc::new(Individuals::from_str_iter(
            samples.iter().map(|s| s.as_str()),
        ));
        let ginfo = ginfo.ginfo.clone();
        let gmap = gmap.gmap.clone();

        // Ibdset
        let mut ibdset = IbdSet::new(gmap.clone(), ginfo.clone(), inds.clone());

        for (fname, chrname) in ibd_files.iter().zip(ginfo.chromnames.iter()) {
            if ibd_format == "hapibd" {
                ibdset.read_hapibd_file(fname, None).map_err(convert_err)?;
            } else if ibd_format == "tskibd" {
                ibdset
                    .read_tskibd_file(fname, chrname)
                    .map_err(convert_err)?;
            } else if ibd_format == "hmmibd" {
                ibdset.read_hmmibd_file(fname, None).map_err(convert_err)?;
            } else {
                return Err(PyErr::new::<PyValueError, _>(
                    "ibd_format is not correct: should be in 'hapibd', 'tskibd', or 'hmmibd'",
                ));
            }
        }

        ibdset.sort_by_haplotypes();
        ibdset.infer_ploidy();

        let (ibd, ps, ss) = ibdset.into_parts();

        Ok(Ibd {
            gmap,
            ginfo,
            inds,
            ibd,
            ploidy_status: ps,
            sort_status: ss,
        })
    }

    fn get_coverage<'py>(&self, py: Python<'py>, step: u32) -> PyResult<Py<PyDict>> {
        let genomesize = self.ginfo.get_total_len_bp();
        let mut cov_counter = CovCounter::from_range(0, genomesize, step);
        for seg in self.ibd.iter() {
            cov_counter.count_over_interval(&(seg.s..seg.e));
        }

        let n_sample_points = cov_counter.get_n_interval();
        let mut gw_bp = Vec::<u32>::with_capacity(n_sample_points);
        let mut ch_bp = Vec::<u32>::with_capacity(n_sample_points);
        let mut chrid = Vec::<u32>::with_capacity(n_sample_points);
        let mut cov = Vec::<u32>::with_capacity(n_sample_points);
        for (bp, _, cnt) in cov_counter.iter_sorted_start_end_count() {
            gw_bp.push(bp);
            let (chid0, _, chpos0) = self.ginfo.to_chr_pos(bp);
            chrid.push(chid0 as u32);
            ch_bp.push(chpos0);
            cov.push(cnt as u32);
        }

        let dict = PyDict::new(py);
        dict.set_item("ChromosomeId", chrid.into_pyarray(py))?;
        dict.set_item("ChrPos", ch_bp.into_pyarray(py))?;
        dict.set_item("GwPos", gw_bp.into_pyarray(py))?;
        dict.set_item("Coverage", cov.into_pyarray(py))?;
        Ok(dict.unbind())
    }

    fn get_xirs<'py>(
        &mut self,
        py: Python<'py>,
        vcf_files: Vec<String>,
        min_maf: f32,
        method: u32,
    ) -> PyResult<Py<PyDict>> {
        // get allele frequency and site postion vectors from the vec files
        let mut pos_afreq_vec =
            get_afreq_from_vcf_genome_wide(&vcf_files, &self.ginfo).map_err(convert_err)?;

        // remove sites of low minor allele frequency
        pos_afreq_vec.retain(|x| (x.1 >= min_maf) && (x.1 <= 1.0 - min_maf));

        let afrq: Vec<_> = pos_afreq_vec
            .iter()
            .map(|(_pos, afreq)| *afreq as f64)
            .collect();
        let site_pos: Vec<_> = pos_afreq_vec.iter().map(|(pos, _afreq)| *pos).collect();

        let mut ibdvec = vec![];
        std::mem::swap(&mut self.ibd, &mut ibdvec);
        let mut ibdset = IbdSet::new(self.gmap.clone(), self.ginfo.clone(), self.inds.clone());
        ibdset.update_parts(ibdvec, self.ploidy_status, self.sort_status);
        dbg!(self.ploidy_status);

        // calculate xirs stats
        let xirs_res = match method {
            1 => XirsBuilder::new(afrq, site_pos, &ibdset)
                .map_err(convert_err)?
                .finish(),
            2 => XirsBuilder2::new(afrq, site_pos, &ibdset)
                .map_err(convert_err)?
                .finish(),
            _ => {
                return Err(PyErr::new::<PyValueError, _>(format!(
                    "method: {method} is not implemented"
                )));
            }
        }
        .map_err(convert_err)?;

        // return ibd vec back to PyIbdSet
        self.ibd = ibdset.into_parts().0;

        let res_dict: Bound<'_, PyDict> = PyDict::new(py);
        res_dict.set_item("ChrId", xirs_res.chr_id.into_pyarray(py))?;
        res_dict.set_item("ChrPos", xirs_res.chr_pos.into_pyarray(py))?;
        res_dict.set_item("GwPos", xirs_res.gw_pos.into_pyarray(py))?;
        res_dict.set_item("Raw", xirs_res.raw.into_pyarray(py))?;
        res_dict.set_item("Xirs", xirs_res.xirs.into_pyarray(py))?;
        res_dict.set_item("Pvalue", xirs_res.pval.into_pyarray(py))?;

        Ok(res_dict.unbind())
    }

    /// remove segments shorter than `min_cm`
    fn remove_short_segments(&mut self, min_cm: f32) {
        flt::remove_short_segments(&mut self.ibd, &self.gmap, min_cm);
    }

    /// remove all segments of samples chosen so that no sample pair with total
    /// IBD >= `min_total_cm` is left; returns the removed sample names
    fn prune_high_relatedness(&mut self, min_total_cm: f32) -> Vec<String> {
        let removed = flt::prune_high_relatedness(&mut self.ibd, &self.gmap, min_total_cm);
        let mut removed: Vec<u32> = removed.into_iter().collect();
        removed.sort_unstable();
        removed
            .iter()
            .map(|i| self.inds.v()[*i as usize].clone())
            .collect()
    }

    /// total IBD (cM) of each sample pair over segments of at least
    /// `min_seg_cm`, leaving out pairs below `min_total_cm`: `Id1`/`Id2`
    /// (names), `Index1`/`Index2` (sample indices) and `TotalCm`
    #[pyo3(signature = (min_seg_cm=0.0, min_total_cm=0.0))]
    fn get_pair_total_ibd<'py>(
        &self,
        py: Python<'py>,
        min_seg_cm: f32,
        min_total_cm: f64,
    ) -> PyResult<Py<PyDict>> {
        let pairs = flt::pair_total_ibd(&self.ibd, &self.gmap, min_seg_cm, min_total_cm);
        let names = self.inds.v();
        let d = PyDict::new(py);
        d.set_item(
            "Id1",
            pairs
                .iter()
                .map(|((i, _), _)| names[*i as usize].clone())
                .collect::<Vec<_>>(),
        )?;
        d.set_item(
            "Id2",
            pairs
                .iter()
                .map(|((_, j), _)| names[*j as usize].clone())
                .collect::<Vec<_>>(),
        )?;
        let (i, j): (Vec<u32>, Vec<u32>) = pairs.iter().map(|(p, _)| *p).unzip();
        d.set_item("Index1", i.into_pyarray(py))?;
        d.set_item("Index2", j.into_pyarray(py))?;
        let tot: Vec<f64> = pairs.iter().map(|(_, t)| *t).collect();
        d.set_item("TotalCm", tot.into_pyarray(py))?;
        Ok(d.unbind())
    }

    /// IBD coverage at sampling points every `step_bp` bp from each chromosome
    /// start; a segment covers points between its start and end inclusive
    fn get_coverage_at<'py>(&self, py: Python<'py>, step_bp: u32) -> PyResult<Py<PyDict>> {
        let sp = flt::sampling_points(&self.ginfo, step_bp);
        let cov = flt::coverage(&self.ibd, &sp);
        let (chrid, chrpos): (Vec<u32>, Vec<u32>) = sp
            .iter()
            .map(|p| {
                let (c, _, pos) = self.ginfo.to_chr_pos(*p);
                (c as u32, pos)
            })
            .unzip();
        let d = PyDict::new(py);
        d.set_item("ChromosomeId", chrid.into_pyarray(py))?;
        d.set_item("ChrPos", chrpos.into_pyarray(py))?;
        d.set_item("GwPos", sp.into_pyarray(py))?;
        d.set_item("Coverage", cov.into_pyarray(py))?;
        Ok(d.unbind())
    }

    /// peaks of IBD coverage (sampling every `step_bp` bp) with the number of
    /// selection test hits (genome-wide 0-based positions in `hits`) and
    /// impact index: `GwStart`, `GwEnd` (0-based, inclusive), `Chromosome`,
    /// `Start`, `End` (1-based), `NumHits`, `ImpactIndex`
    #[pyo3(signature = (step_bp, hits, trim=0.05, n_std=2.0))]
    fn find_peaks<'py>(
        &self,
        py: Python<'py>,
        step_bp: u32,
        hits: Vec<u32>,
        trim: f64,
        n_std: f64,
    ) -> PyResult<Py<PyDict>> {
        let sp = flt::sampling_points(&self.ginfo, step_bp);
        let cov = flt::coverage(&self.ibd, &sp);
        let peaks =
            flt::find_peaks(&sp, &cov, &self.ginfo, &hits, trim, n_std).map_err(convert_err)?;
        let mut chrom = vec![];
        let mut start = vec![];
        let mut end = vec![];
        for p in peaks.iter() {
            let (c, name, s) = self.ginfo.to_chr_pos(p.start);
            chrom.push(name.to_owned());
            start.push(s + 1);
            end.push(p.end - self.ginfo.gwstarts[c] + 1);
        }
        let d = PyDict::new(py);
        d.set_item(
            "GwStart",
            peaks
                .iter()
                .map(|p| p.start)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item(
            "GwEnd",
            peaks
                .iter()
                .map(|p| p.end)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item("Chromosome", chrom)?;
        d.set_item("Start", start.into_pyarray(py))?;
        d.set_item("End", end.into_pyarray(py))?;
        d.set_item(
            "NumHits",
            peaks
                .iter()
                .map(|p| p.num_hits)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item(
            "ImpactIndex",
            peaks
                .iter()
                .map(|p| p.impact_index)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        Ok(d.unbind())
    }

    /// remove IBD within peaks given by genome-wide 0-based inclusive bounds
    /// (e.g. selected rows of `find_peaks`); with `split`, each remaining
    /// region of a chromosome becomes a contig of its own and the genome and
    /// genetic map of this object are replaced (see `get_contigs`)
    #[pyo3(signature = (gw_starts, gw_ends, split=false))]
    fn remove_peaks(
        &mut self,
        gw_starts: Vec<u32>,
        gw_ends: Vec<u32>,
        split: bool,
    ) -> PyResult<()> {
        if gw_starts.len() != gw_ends.len() {
            return Err(PyValueError::new_err(
                "gw_starts and gw_ends differ in length",
            ));
        }
        let peaks: Vec<IbdPeak> = gw_starts
            .iter()
            .zip(gw_ends.iter())
            .map(|(s, e)| IbdPeak {
                start: *s,
                end: *e,
                num_hits: 0,
                impact_index: 0.0,
            })
            .collect();
        let keep = flt::regions_to_keep(&self.ginfo, &peaks);
        let mut segs = flt::clip_segments(&self.ibd, &keep);
        if split {
            let (ginfo, gmap, new_segs) =
                flt::split_at_regions(&self.ginfo, &self.gmap, &keep, &segs)
                    .map_err(convert_err)?;
            self.ginfo = Arc::new(ginfo);
            self.gmap = Arc::new(gmap);
            segs = new_segs;
        }
        segs.sort_by_key(|s| (s.haplotype_pair(), s.coords()));
        self.ibd = segs;
        self.sort_status = IbdSetSortStatus::SortedByHaplotypePair;
        Ok(())
    }

    /// segments: `Id1`, `Hap1`, `Id2`, `Hap2` (hap-IBD haplotype index: 1, 2,
    /// or 0 for merged/haploid), `Chromosome`, `Start`, `End` (1-based),
    /// `GwStart`, `GwEnd` (genome-wide 0-based) and `Cm`
    fn to_dict<'py>(&self, py: Python<'py>) -> PyResult<Py<PyDict>> {
        let names = self.inds.v();
        let n = self.ibd.len();
        let (mut id1, mut id2, mut chrom) = (vec![], vec![], vec![]);
        let (mut hap1, mut hap2) = (Vec::with_capacity(n), Vec::with_capacity(n));
        let (mut start, mut end, mut cm) = (vec![], vec![], vec![]);
        for seg in self.ibd.iter() {
            let (i, m, j, k) = seg.haplotype_pair();
            id1.push(names[i as usize].clone());
            id2.push(names[j as usize].clone());
            hap1.push(flt::hapibd_hap(m));
            hap2.push(flt::hapibd_hap(k));
            let (c, name, s) = self.ginfo.to_chr_pos(seg.s);
            chrom.push(name.to_owned());
            start.push(s + 1);
            end.push(seg.e - self.ginfo.gwstarts[c] + 1);
            cm.push(seg.get_seg_len_cm(&self.gmap));
        }
        let d = PyDict::new(py);
        d.set_item("Id1", id1)?;
        d.set_item("Hap1", hap1.into_pyarray(py))?;
        d.set_item("Id2", id2)?;
        d.set_item("Hap2", hap2.into_pyarray(py))?;
        d.set_item("Chromosome", chrom)?;
        d.set_item("Start", start.into_pyarray(py))?;
        d.set_item("End", end.into_pyarray(py))?;
        d.set_item(
            "GwStart",
            self.ibd
                .iter()
                .map(|x| x.s)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item(
            "GwEnd",
            self.ibd
                .iter()
                .map(|x| x.e)
                .collect::<Vec<_>>()
                .into_pyarray(py),
        )?;
        d.set_item("Cm", cm.into_pyarray(py))?;
        Ok(d.unbind())
    }

    /// chromosomes (or contigs after `remove_peaks(..., split=True)`):
    /// `Name`, `GwStart`, `Size` (bp) and `Cm`
    fn get_contigs<'py>(&self, py: Python<'py>) -> PyResult<Py<PyDict>> {
        let g = &self.ginfo;
        let cm: Vec<f32> = g
            .gwstarts
            .iter()
            .zip(g.chromsize.iter())
            .map(|(s, n)| self.gmap.get_cm_len(*s, *s + *n - 1))
            .collect();
        let d = PyDict::new(py);
        d.set_item("Name", g.chromnames.clone())?;
        d.set_item("GwStart", g.gwstarts.clone().into_pyarray(py))?;
        d.set_item("Size", g.chromsize.clone().into_pyarray(py))?;
        d.set_item("Cm", cm.into_pyarray(py))?;
        Ok(d.unbind())
    }

    /// write IBDNe input files: bgzipped segments in hap-IBD format and a
    /// PLINK map of each chromosome/contig
    fn write_ibdne_input(&self, ibd_path: &str, map_path: &str) -> PyResult<()> {
        flt::write_ibdne_input(
            &self.ibd,
            &self.ginfo,
            &self.gmap,
            &self.inds,
            ibd_path,
            map_path,
        )
        .map_err(convert_err)
    }

    /// write HapNe-IBD input files (regions.txt, HIST/*.ibd.hist, config.ini)
    #[pyo3(signature = (out_dir, pseudo_diploid=false, min_cm=2.0, min_contig_cm=20.0, population_name="pop1"))]
    fn write_hapne_input(
        &self,
        out_dir: &str,
        pseudo_diploid: bool,
        min_cm: f32,
        min_contig_cm: f32,
        population_name: &str,
    ) -> PyResult<()> {
        let config = flt::HapneConfig {
            population_name,
            pseudo_diploid,
            min_cm,
            min_contig_cm,
        };
        flt::write_hapne_input(&self.ibd, &self.ginfo, &self.gmap, &config, out_dir)
            .map_err(convert_err)
    }

    fn cmp_with(&self) {}
}

#[pyclass]
struct RVar {
    records: Option<GenotypeRecords>,
    inds: Option<Individuals>,
    sits: Option<Sites>,
}

#[pymethods]
impl RVar {
    #[staticmethod]
    fn from_vcf(
        ginfo: &GInfo,
        samples: Vec<String>,
        vcf: &str,
        chunksize: usize,
        max_maf: f64,
        _py: Python<'_>,
    ) -> PyResult<Self> {
        let ginfo = &ginfo.ginfo;

        // split chromosome into regions for parallele reading
        // divide genome into 10Mb chunks
        let regions = ginfo.partition_genome(Some(chunksize as u32));

        let target_samples: AHashSet<String> = samples.into_iter().collect();

        // parallel running
        let mut res: Vec<_> = regions
            .into_par_iter()
            .map(|region| {
                // (sites, individuals, GenotypeRecords)
                let res = read_vcf(&target_samples, ginfo, vcf, max_maf, region);
                if region.is_some() {
                    println!("{region:?}");
                }
                res
            })
            .collect::<Result<Vec<_>, _>>()
            .unwrap();

        // merge results
        let (mut sites, individuals, mut records) = res.pop().unwrap();

        for (ss, _, rr) in res {
            sites.merge(ss);
            records.merge(rr);
        }

        // sort
        _ = sites.sort_by_position_then_allele();
        records
            .sort_by_genome_position_allele()
            .map_err(convert_err)?;

        Ok(RVar {
            records: Some(records),
            inds: Some(individuals),
            sits: Some(sites),
        })
    }

    fn to_files(&self, prefix: String) -> PyResult<()> {
        // construct output file names
        use ishare::utils::path::output_from_prefix;
        let gt_file = output_from_prefix(&prefix, "rec").map_err(convert_err)?;
        let sites_file = output_from_prefix(&prefix, "sit").map_err(convert_err)?;
        let ind_file = output_from_prefix(&prefix, "ind").map_err(convert_err)?;

        if let Some(records) = self.records.as_ref() {
            records
                .clone()
                .into_parquet_file(&gt_file)
                .map_err(convert_err)?;
        }
        if let Some(sits) = self.sits.as_ref() {
            sits.clone()
                .into_parquet_file(&sites_file)
                .map_err(convert_err)?;
        }
        if let Some(inds) = self.inds.as_ref() {
            inds.clone()
                .into_parquet_file(&ind_file)
                .map_err(convert_err)?;
        }
        Ok(())
    }

    #[new]
    fn new() -> Self {
        Self {
            records: None,
            inds: None,
            sits: None,
        }
    }

    fn read_genotype(&mut self, prefix: String) -> PyResult<()> {
        let gt_file = from_prefix(&prefix, "rec")
            .map_err(|_e| PyErr::new::<PyValueError, _>("err in path to genotype file"))?;
        self.records = Some(GenotypeRecords::from_parquet_file(gt_file).map_err(convert_err)?);
        Ok(())
    }

    fn read_sites(&mut self, prefix: String) -> PyResult<()> {
        let sites_file = from_prefix(&prefix, "sit")
            .map_err(|_e| PyErr::new::<PyValueError, _>("err in path to sites file"))?;
        self.sits = Some(Sites::from_parquet_file(sites_file).map_err(convert_err)?);
        Ok(())
    }

    fn read_inds(&mut self, prefix: String) -> PyResult<()> {
        let inds_file = from_prefix(&prefix, "ind")
            .map_err(|_e| PyErr::new::<PyValueError, _>("err in path to sites file"))?;
        self.inds = Some(Individuals::from_parquet_file(inds_file).map_err(convert_err)?);
        Ok(())
    }

    #[staticmethod]
    fn from_files(
        prefix: String,
        read_genotype: bool,
        read_sites: bool,
        read_individuals: bool,
    ) -> PyResult<Self> {
        let gt_file = from_prefix(&prefix, "rec").unwrap();
        let sites_file = from_prefix(&prefix, "sit").unwrap();
        let ind_file = from_prefix(&prefix, "ind").unwrap();
        let records = if read_genotype {
            Some(GenotypeRecords::from_parquet_file(&gt_file).map_err(convert_err)?)
        } else {
            None
        };
        let sits = if read_sites {
            let sites = Sites::from_parquet_file(sites_file).map_err(convert_err)?;
            Some(sites)
        } else {
            None
        };
        let inds = if read_individuals {
            let inds = Individuals::from_parquet_file(ind_file).map_err(convert_err)?;
            Some(inds)
        } else {
            None
        };
        Ok(RVar {
            records,
            inds,
            sits,
        })
    }

    fn check_genotype(&self) -> PyResult<()> {
        if let Some(_recs) = self.records.as_ref() {
            Ok(())
        } else {
            Err(PyErr::new::<PyValueError, _>(
                "genotype is empty - have you loaded it?",
            ))
        }
    }
    fn check_sites(&self) -> PyResult<()> {
        if self.sits.as_ref().is_some() {
            Ok(())
        } else {
            Err(PyErr::new::<PyValueError, _>(
                "sites is empty - have you loaded it?",
            ))
        }
    }
    fn check_individuals(&self) -> PyResult<()> {
        if self.inds.as_ref().is_some() {
            Ok(())
        } else {
            Err(PyErr::new::<PyValueError, _>(
                "individuals is empty - have you loaded it?",
            ))
        }
    }

    fn get_genotype_table<'py>(&self, py: Python<'py>) -> PyResult<Py<PyDict>> {
        self.check_genotype()?;
        let d = PyDict::new(py);
        let recs = self.records.as_ref().unwrap();
        let n = recs.records().len();
        let mut gid = Vec::with_capacity(n);
        let mut gt = Vec::with_capacity(n);
        let mut pos = Vec::with_capacity(n);
        for r in recs.records() {
            let (p, g, a) = r.get();
            gid.push(g);
            gt.push(a);
            pos.push(p);
        }
        d.set_item("GenomeId", gid.into_pyarray(py))?;
        d.set_item("GenomeWidePosition", pos.into_pyarray(py))?;
        d.set_item("AlleleID", gt.into_pyarray(py))?;
        Ok(d.unbind())
    }
    fn get_individuals_lst(&self) -> PyResult<Vec<String>> {
        self.check_individuals()?;
        Ok(self.inds.as_ref().unwrap().v().clone())
    }
    fn get_sites_table<'py>(&self, py: Python<'py>) -> PyResult<Py<PyDict>> {
        self.check_sites()?;
        let sites = self.sits.as_ref().unwrap();
        let d = PyDict::new(py);
        let p = sites.get_gw_pos_slice();
        let n = p.len();
        let mut alleles_v = vec![];
        for i in 0..n {
            let alleles_str = std::str::from_utf8(sites.get_alleles_by_idx(i))?;
            alleles_v.push(alleles_str.to_owned())
        }
        d.set_item("GenomeWidePosition", p.to_pyarray(py))?;
        d.set_item("Alleles", alleles_v)?;
        Ok(d.unbind())
    }

    fn calculate_jaccard_matrix<'py>(
        &self,
        ids1: Option<Vec<u32>>,
        ids2: Option<Vec<u32>>,
        chunksize: Option<u32>,
        copy_chunk: Option<bool>,
        py: Python<'py>,
    ) -> PyResult<Py<PyDict>> {
        // check
        self.check_genotype()?;
        self.check_individuals()?;

        // normalized ids lists
        // eprintln!("normalized ids list");
        let (ids1, ids2) = match (ids1, ids2) {
            (Some(ids1), Some(ids2)) => (ids1, ids2),
            (Some(ids), None) | (None, Some(ids)) => (ids.clone(), ids),
            (None, None) => {
                let n = self.inds.as_ref().unwrap().v().len() * 2;
                let ids = (0..n as u32).collect::<Vec<u32>>();
                (ids.clone(), ids)
            }
        };
        let chunksize = chunksize.unwrap_or(10000);
        let copy_chunk = copy_chunk.unwrap_or(false);
        // chunks preparation
        let mut pair_chunk_iter =
            PairChunkIter::new(ids1.as_slice(), ids2.as_slice(), chunksize as usize);

        // let nchunk = pair_chunk_iter.get_n_chunks();
        // let mut ichunk = 0usize;
        // eprintln!("chunksize={} and there are {} chunks", chunksize, nchunk);

        // chunk temporary buffers
        let mut pairs = vec![];
        let mut related = vec![];
        let mut res_vec = vec![];
        let mut is_within = false;

        // result matrix to store results
        let mut res_matrix = NamedMatrix::new(ids1.clone(), ids2.clone());

        // iterate over pair chunks
        while pair_chunk_iter.next_pair_chunks(&mut pairs, &mut related, &mut is_within) {
            // make a copy of a subset of records to better take advantage cache-locality
            let mut gt = self.records.as_ref().unwrap();
            let store: Option<GenotypeRecords>;
            // use copy_chunk to control whether to copy chunks of genotypes or directly use the genotype
            // from self
            if copy_chunk {
                store = self
                    .records
                    .as_ref()
                    .unwrap()
                    .subset_by_genomes(&related)
                    .ok();
                gt = store.as_ref().unwrap();
            }
            // parallelization over pairs within each pair-chunks
            pairs
                .as_slice()
                .into_par_iter()
                .map(|(i, j)| {
                    let (genome1, genome2) = (*i, *j);
                    let (mut total, mut shared) = (0u32, 0u32);

                    if is_within && genome1 < genome2 {
                        for (_pos, a, b) in gt.iter_genome_pair_genotypes(genome1, genome2) {
                            match (a, b) {
                                (Some(a), Some(b)) if a == b => {
                                    shared += 1;
                                    total += 1
                                }
                                (None, None) => {}
                                (_, _) => total += 1,
                            }
                        }
                        (genome1, genome2, total, shared)
                    } else {
                        // skip calculation to avoid duplication
                        (0, 0, 0, 0)
                    }
                })
                .collect_into_vec(&mut res_vec);

            // save results from vector to matrix
            for (g1, g2, total, shared) in res_vec.iter() {
                if !((*g1 == 0) && (*g2 == 0)) {
                    // if *shared > 10 {
                    //     eprintln!("{} {} {} {}", *g1, *g2, *shared, *total);
                    // }
                    res_matrix.set_by_names(*g1, *g2, (*shared as f32) / (*total as f32));
                }
            }
            // ichunk += 1;
            // eprint!("\r {:.3} %", (ichunk * 100) as f32 / nchunk as f32);
        }
        let (row_ids, col_ids, data) = res_matrix.into_parts();
        let d = PyDict::new(py);
        let data = numpy::ndarray::Array2::from_shape_vec([row_ids.len(), col_ids.len()], data)
            .map_err(|x| PyErr::new::<PyValueError, _>(x.to_string()))?;
        d.set_item("RowIds", row_ids.into_pyarray(py))?;
        d.set_item("ColumnIds", col_ids.into_pyarray(py))?;
        d.set_item("Matrix", data.into_pyarray(py))?;
        Ok(d.unbind())
    }
}

/// standardized iHS (following scikit-allel) of biallelic SNPs in indexed
/// bcf/vcf files with phased genotypes: `Chromosome`, `Position` (1-based),
/// `GwPos` (genome-wide 0-based), `AltCount`, `Ihh0`, `Ihh1`, `RawIHS`,
/// `StdIHS`, `PValue`; raw scores of all files are standardized together
#[pyfunction]
#[pyo3(signature = (ginfo, vcf_files, min_ehh=0.05, min_maf=0.05, include_edges=false, gap_scale=20000, max_gap=200000, n_bins=50))]
#[allow(clippy::too_many_arguments)]
fn ihs<'py>(
    py: Python<'py>,
    ginfo: &GInfo,
    vcf_files: Vec<String>,
    min_ehh: f64,
    min_maf: f64,
    include_edges: bool,
    gap_scale: u32,
    max_gap: u32,
    n_bins: usize,
) -> PyResult<Py<PyDict>> {
    let params = IhsParams {
        min_ehh,
        min_maf,
        include_edges,
        gap_scale: Some(gap_scale),
        max_gap: Some(max_gap),
    };
    let g = &ginfo.ginfo;
    let res = py
        .detach(|| ihs_from_vcfs(&vcf_files, g, &params, n_bins))
        .map_err(convert_err)?;
    let gw_pos: Vec<u32> = res
        .iter()
        .map(|x| g.to_gw_pos(g.idx[&x.chrom], x.pos - 1))
        .collect();
    let d = PyDict::new(py);
    d.set_item(
        "Chromosome",
        res.iter().map(|x| x.chrom.clone()).collect::<Vec<_>>(),
    )?;
    d.set_item(
        "Position",
        res.iter()
            .map(|x| x.pos)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item("GwPos", gw_pos.into_pyarray(py))?;
    d.set_item(
        "AltCount",
        res.iter()
            .map(|x| x.alt_count)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item(
        "Ihh0",
        res.iter()
            .map(|x| x.ihh0)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item(
        "Ihh1",
        res.iter()
            .map(|x| x.ihh1)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item(
        "RawIHS",
        res.iter()
            .map(|x| x.raw)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item(
        "StdIHS",
        res.iter()
            .map(|x| x.std)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    d.set_item(
        "PValue",
        res.iter()
            .map(|x| x.pvalue)
            .collect::<Vec<_>>()
            .into_pyarray(py),
    )?;
    Ok(d.unbind())
}

/// adjusted p-values as statsmodels `multipletests`; `method` is "none",
/// "bonferroni" or "fdr_bh"
#[pyfunction]
fn adjust_pvalues<'py>(py: Python<'py>, pvalues: Vec<f64>, method: &str) -> PyResult<Py<PyAny>> {
    let method = match method {
        "none" => PvalueCorrection::None,
        "bonferroni" => PvalueCorrection::Bonferroni,
        "fdr_bh" => PvalueCorrection::FdrBh,
        _ => {
            return Err(PyValueError::new_err(format!(
                "method {method} is not one of none, bonferroni, fdr_bh"
            )))
        }
    };
    Ok(adjust(&pvalues, method)
        .into_pyarray(py)
        .into_any()
        .unbind())
}

/// A Python module implemented in Rust.
#[pymodule]
mod isharepy {
    use super::*;
    #[pymodule_init]
    fn init(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<Ibd>()?;
        m.add_class::<GMap>()?;
        m.add_class::<GInfo>()?;
        m.add_class::<RVar>()?;
        m.add_function(wrap_pyfunction!(super::ihs, m)?)?;
        m.add_function(wrap_pyfunction!(super::adjust_pvalues, m)?)?;
        Ok(())
    }
}
