from typing import Any, cast

import numpy as np
import pandas as pd
from pytest import approx

from cn_postprocess.regions import (
    ACROCENTRIC_P_ARMS,
    arm_level_cn,
    arm_regions,
    cytoband_level_cn,
    read_cytobands,
    summarize_by_region,
    weighted_mean,
    weighted_median,
)
from cn_postprocess.types import Regions, type_data_frame

from .conftest import make_seg


def _f(x: Any) -> float:
    return cast(float, x)


class TestWeightedStats:
    def test_weighted_mean(self):
        assert weighted_mean(np.array([1.0, 3.0]), np.array([1.0, 3.0])) == approx(2.5)

    def test_weighted_mean_ignores_nan_and_zero_weight(self):
        assert weighted_mean(np.array([1.0, np.nan, 100.0]), np.array([1.0, 1.0, 0.0])) == approx(
            1.0
        )
        assert np.isnan(weighted_mean(np.array([np.nan]), np.array([1.0])))

    def test_weighted_median_equal_weights_matches_median(self):
        assert weighted_median(np.array([3.0, 1.0, 2.0]), np.ones(3)) == approx(2.0)
        assert weighted_median(np.array([1.0, 3.0]), np.ones(2)) == approx(2.0)

    def test_weighted_median_heavy_segment_dominates(self):
        # one 10 bp segment at CN 3 outweighs two 1 bp segments at 1 and 2
        assert weighted_median(np.array([1.0, 2.0, 3.0]), np.array([1.0, 1.0, 10.0])) == approx(3.0)

    def test_weighted_median_vs_mean_focal_event(self):
        # focal amplification: median stays at 2, mean is pulled up
        v = np.array([2.0, 2.0, 20.0])
        w = np.array([45.0, 45.0, 10.0])
        assert weighted_median(v, w) == approx(2.0)
        assert weighted_mean(v, w) == approx(3.8)


class TestCytobands:
    def test_bundled_table(self):
        bands = read_cytobands()
        # 862 bands over chr1-22, X, Y once chrM and alt contigs are dropped
        assert len(bands) == 862
        assert set(bands["chrom"]) == {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
        assert set(bands["arm"]) == {"p", "q"}
        assert bands["name"].iloc[0] == "1p36.33"
        assert bands["name"].is_unique

    def test_arm_regions(self):
        arms = arm_regions()
        assert len(arms) == 48
        chr1 = arms[arms["chrom"] == "chr1"].set_index("arm")
        # p and q meet at the centromere (between UCSC's two acen bands)
        assert chr1.loc["p", "start"] == 0
        assert _f(chr1.loc["p", "end"]) == _f(chr1.loc["q", "start"]) == 123_400_000
        assert chr1.loc["q", "end"] == 248_956_422
        assert set(arms["name"]) >= ACROCENTRIC_P_ARMS


def toy_regions():
    return type_data_frame(
        pd.DataFrame(
            [
                {"chrom": "chr1", "start": 0, "end": 100, "name": "chr1p", "arm": "p"},
                {"chrom": "chr1", "start": 100, "end": 200, "name": "chr1q", "arm": "q"},
                {"chrom": "chr2", "start": 0, "end": 100, "name": "chr2p", "arm": "p"},
            ]
        ),
        Regions,
    )


class TestSummarizeByRegion:
    def test_overlap_weighting(self):
        # segment A covers all of 1p at CN 2; segment B straddles the boundary at CN 4,
        # contributing 50 bp to 1p? no: A is [0,100), B is [100,150), C is [150,200)
        seg = make_seg(
            [
                {"chrom": "chr1", "start": 0, "end": 100, "tau": 2.0},
                {"chrom": "chr1", "start": 100, "end": 150, "tau": 4.0},
                {"chrom": "chr1", "start": 150, "end": 200, "tau": 1.0},
            ]
        )
        out = summarize_by_region(seg, toy_regions()).set_index("name")

        assert out.loc["chr1p", "total_cn_weighted_mean"] == approx(2.0)
        assert out.loc["chr1p", "n_segments"] == 1
        assert out.loc["chr1p", "covered_fraction"] == approx(1.0)

        # 1q: 50 bp at 4 and 50 bp at 1 -> mean 2.5, median midpoint 2.5
        assert out.loc["chr1q", "total_cn_weighted_mean"] == approx(2.5)
        assert out.loc["chr1q", "total_cn_weighted_median"] == approx(2.5)
        assert out.loc["chr1q", "n_segments"] == 2

        # uncovered region is kept with NaN stats and zero coverage
        assert out.loc["chr2p", "n_segments"] == 0
        assert out.loc["chr2p", "covered_fraction"] == 0
        assert np.isnan(_f(out.loc["chr2p", "total_cn_weighted_mean"]))

    def test_segment_split_across_regions(self):
        # one segment [50,150) at CN 3 contributes 50 bp to each arm
        seg = make_seg([{"chrom": "chr1", "start": 50, "end": 150, "tau": 3.0}])
        out = summarize_by_region(seg, toy_regions()).set_index("name")

        assert out.loc["chr1p", "covered_bp"] == 50
        assert out.loc["chr1q", "covered_bp"] == 50
        assert out.loc["chr1p", "total_cn_weighted_mean"] == approx(3.0)

    def test_minor_major_columns(self):
        seg = make_seg(
            [{"chrom": "chr1", "start": 0, "end": 100, "tau": 3.0, "minor": 1.0, "major": 2.0}]
        )
        out = summarize_by_region(seg, toy_regions()).set_index("name")

        assert out.loc["chr1p", "minor_cn_weighted_median"] == approx(1.0)
        assert out.loc["chr1p", "major_cn_weighted_mean"] == approx(2.0)

    def test_sample_id_carried(self):
        seg = make_seg([{"chrom": "chr1", "start": 0, "end": 100, "tau": 2.0}])
        seg.insert(0, "sample_id", "S1")
        out = summarize_by_region(seg, toy_regions())
        assert out.columns[0] == "sample_id"
        assert out["sample_id"].eq("S1").all()


class TestRealSample:
    def test_arm_level(self, seg):
        arms = arm_level_cn(seg)
        assert len(arms) == 48

        covered = arms[arms["chrom"].isin([f"chr{i}" for i in range(17, 23)])].set_index("name")
        # ACH-000811 is near-diploid on these chromosomes
        for arm in ["chr17q", "chr18q", "chr19q", "chr20q", "chr22q"]:
            assert _f(covered.loc[arm, "covered_fraction"]) > 0.8
            assert 1.5 < _f(covered.loc[arm, "total_cn_weighted_median"]) < 3.5

        # acrocentric p arms are mostly unassembled -> below the 50 % scoring threshold
        assert _f(covered.loc["chr21p", "covered_fraction"]) < 0.1
        assert _f(covered.loc["chr22p", "covered_fraction"]) < 0.5

        # chromosomes not in the fixture are present but empty
        assert arms.loc[arms["chrom"] == "chr1", "n_segments"].eq(0).all()

    def test_cytoband_level(self, seg):
        bands = cytoband_level_cn(seg)
        assert len(bands) == 862
        chr17 = bands[bands["chrom"] == "chr17"]
        assert chr17["n_segments"].gt(0).mean() > 0.8
        # weighted mean and median agree closely on a near-diploid chromosome
        diff = (chr17["total_cn_weighted_mean"] - chr17["total_cn_weighted_median"]).abs()
        assert diff.dropna().median() < 0.2
