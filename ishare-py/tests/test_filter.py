"""Tests of the IBD filtering and iHS bindings, comparing with the golden
outputs in testdata/dir004 (ibdfilter and scikit-allel; see make_golden.py).

Build and install isharepy first, e.g. `maturin develop --release` in
ishare-py, then run `pytest ishare-py/tests` (needs numpy and pandas).
"""

from pathlib import Path

import isharepy
import numpy as np
import pandas as pd
import pytest

TESTDATA = Path(__file__).resolve().parents[2] / "testdata"
DIR001 = TESTDATA / "dir001"
DIR004 = TESTDATA / "dir004"


@pytest.fixture()
def genome():
    ginfo = isharepy.GInfo.from_toml_file(str(DIR001 / "genome.toml"))
    gmap = isharepy.GMap.from_ginfo(ginfo)
    return ginfo, gmap


@pytest.fixture()
def ibd(genome):
    ginfo, gmap = genome
    files = [str(DIR001 / f"ibd_tskibd/{i}.ibd") for i in (1, 2, 3)]
    samples = [str(i) for i in range(1000)]
    return isharepy.Ibd(ginfo, gmap, files, "tskibd", samples)


def segs_df(ibd):
    d = ibd.to_dict()
    df = pd.DataFrame(
        {
            "id1": np.array(d["Id1"], dtype=int),
            "id2": np.array(d["Id2"], dtype=int),
            "start": d["GwStart"],
            "end": d["GwEnd"],
        }
    )
    return df.sort_values(["id1", "id2", "start", "end"]).reset_index(drop=True)


def golden_segs(name):
    df = pd.read_csv(DIR004 / name, sep="\t")
    return df.sort_values(["id1", "id2", "start", "end"]).reset_index(drop=True)


def peaks_to_remove(peaks):
    sel = (peaks["NumHits"] >= 1) & (peaks["ImpactIndex"] >= 0.01)
    return peaks["GwStart"][sel], peaks["GwEnd"][sel]


def test_prune_and_coverage(ibd):
    ibd.remove_short_segments(2.0)
    assert ibd.prune_high_relatedness(150.0) == []
    pd.testing.assert_frame_equal(segs_df(ibd), golden_segs("segs_pruned.tsv.gz"), check_dtype=False)

    cov = ibd.get_coverage_at(150)
    golden = pd.read_csv(DIR004 / "cov_orig.tsv", sep="\t")
    assert (cov["GwPos"] == golden.SamplingPoint).all()
    assert (cov["Coverage"] == golden.Coverage).all()


def test_pair_total_ibd(ibd):
    ibd.remove_short_segments(2.0)
    pairs = ibd.get_pair_total_ibd(min_seg_cm=2.0, min_total_cm=2.0)
    golden = pd.read_csv(DIR004 / "pairs_pruned.tsv.gz", sep="\t")
    assert (pairs["Index1"] == golden.id1).all()
    assert (pairs["Index2"] == golden.id2).all()
    assert np.allclose(pairs["TotalCm"], golden.total_cm, atol=1e-3)
    assert pairs["Id1"][0] == str(golden.id1[0])


def test_total_ibd_matrix(ibd):
    ibd.remove_short_segments(2.0)
    mat = ibd.get_total_ibd_matrix(min_seg_cm=2.0, min_total_cm=2.0)
    names, m = mat["Samples"], mat["Matrix"]
    assert names == [str(i) for i in range(1000)]
    assert m.shape == (1000, 1000)
    assert np.allclose(m, m.T) and (np.diag(m) == 0).all()
    golden = pd.read_csv(DIR004 / "pairs_pruned.tsv.gz", sep="\t")
    assert np.allclose(m[golden.id1, golden.id2], golden.total_cm, atol=1e-3)
    assert (m > 0).sum() == 2 * len(golden)

    # after removing peaks, over the same samples
    hits = np.loadtxt(DIR004 / "peaks_hits.txt", dtype=np.uint32)
    ibd.remove_peaks(*peaks_to_remove(ibd.find_peaks(150, hits)))
    m2 = ibd.get_total_ibd_matrix(min_seg_cm=2.0, min_total_cm=2.0, samples=names)["Matrix"]
    assert m2.shape == m.shape
    assert ((m2 <= m + 1e-6) | (m == 0)).all()
    with pytest.raises(ValueError):
        ibd.get_total_ibd_matrix(samples=["no_such_sample"])


def test_peaks_and_removal(ibd):
    ibd.remove_short_segments(2.0)
    hits = np.loadtxt(DIR004 / "peaks_hits.txt", dtype=np.uint32)
    peaks = ibd.find_peaks(150, hits)
    golden = pd.read_csv(DIR004 / "peaks.tsv", sep="\t")
    assert (peaks["GwStart"] == golden.start_bp).all()
    assert (peaks["GwEnd"] == golden.end_bp).all()
    assert (peaks["NumHits"] == golden.num_selection_test_hits).all()
    # ibdfilter leaves out the last sampling point of each chromosome
    assert np.allclose(peaks["ImpactIndex"], golden.impact_index, rtol=2e-3)

    starts, ends = peaks_to_remove(peaks)
    assert len(starts) == 3
    ibd.remove_peaks(starts, ends)
    ibd.remove_short_segments(2.0)
    res = segs_df(ibd)
    expected = golden_segs("segs_rmpeaks.tsv.gz")
    # ibdfilter keeps up to 1 bp more or less at peak and chromosome edges
    assert len(res) == len(expected)
    assert ((expected.start - res.start).between(0, 1)).all()
    assert ((expected.end - res.end).between(0, 1)).all()


def test_split_and_ibdne_input(ibd, tmp_path):
    ibd.remove_short_segments(2.0)
    hits = np.loadtxt(DIR004 / "peaks_hits.txt", dtype=np.uint32)
    peaks = ibd.find_peaks(150, hits)
    cm_before = ibd.to_dict()["Cm"].sum()
    ibd.remove_peaks(*peaks_to_remove(peaks), split=True)
    contigs = ibd.get_contigs()
    assert contigs["Name"] == [
        "chr1_1",
        "chr2_1",
        "chr2_115502",
        "chr3_1",
        "chr3_1045652",
        "chr3_1486652",
    ]
    assert np.all(np.diff(contigs["GwStart"]) == contigs["Size"][:-1])
    segs = ibd.to_dict()
    assert segs["Cm"].sum() < cm_before

    ibd.write_ibdne_input(str(tmp_path / "x.ibd.gz"), str(tmp_path / "x.map"))
    df = pd.read_csv(tmp_path / "x.ibd.gz", sep="\t", header=None)
    assert len(df) == len(segs["Cm"])
    assert set(df[4]) <= set(contigs["Name"])



def test_ihs_matches_scikit_allel(genome):
    ginfo, _ = genome
    files = [str(DIR004 / f"ihs_chr{i}.bcf") for i in (1, 2, 3)]
    res = isharepy.ihs(ginfo, files)
    golden = pd.read_csv(DIR004 / "ihs_allel.tsv", sep="\t")
    assert res["Chromosome"] == golden.Chromosome.tolist()
    assert (res["Position"] == golden.Position).all()
    assert (res["AltCount"] == golden.AltCount).all()
    for col in ["RawIHS", "StdIHS", "PValue"]:
        assert np.allclose(res[col], golden[col], rtol=1e-9, equal_nan=True), col
    # genome-wide positions are 0-based
    chr2 = np.array(res["Chromosome"]) == "chr2"
    assert (res["GwPos"][chr2] == res["Position"][chr2] - 1 + 1_500_000).all()


def test_ihs_use_gmap(genome):
    ginfo, _ = genome
    files = [str(DIR004 / f"ihs_chr{i}.bcf") for i in (1, 2, 3)]
    bp = isharepy.ihs(ginfo, files)
    cm = isharepy.ihs(ginfo, files, use_gmap=True)
    # dir001 maps have a constant rate, which cancels in the score
    ok = np.isfinite(bp["Ihh0"])
    assert np.allclose(cm["Ihh0"][ok] / bp["Ihh0"][ok], 100 / 1_499_999)
    assert np.allclose(cm["StdIHS"], bp["StdIHS"], atol=1e-6, equal_nan=True)


def test_adjust_pvalues():
    p = [0.01, 0.04, 0.03, 0.2, 0.001]
    assert np.allclose(isharepy.adjust_pvalues(p, "bonferroni"), [0.05, 0.2, 0.15, 1.0, 0.005])
    assert np.allclose(isharepy.adjust_pvalues(p, "fdr_bh"), [0.025, 0.05, 0.05, 0.2, 0.005])
    with pytest.raises(ValueError):
        isharepy.adjust_pvalues(p, "holm")
