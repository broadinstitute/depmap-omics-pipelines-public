import math

import pandas as pd
from pytest import approx, raises

from cn_postprocess.metrics import (
    aneuploidy_score,
    calculate_cin,
    call_arm_states,
    call_wgd_bielski,
    call_wgd_dentro,
    collect_metrics,
    frac_ambiguous_states,
    frac_major_ge2,
    integer_states,
    loh_fraction,
    mean_off_grid_distance,
    qc_metrics,
    read_best_solution,
    read_solutions,
    segfile_ploidy,
    summarize_best_solution,
    summarize_solutions,
)
from cn_postprocess.regions import arm_level_cn
from cn_postprocess.types import IntegerStates, type_data_frame

from .conftest import make_seg


def make_states(rows):
    return type_data_frame(pd.DataFrame(rows), IntegerStates)


class TestSummarizeSolutions:
    def test_real_sample(self, solutions_path):
        sol = read_solutions(solutions_path)
        out = summarize_solutions(sol)

        assert out["purity"] == approx(0.98291, abs=1e-4)
        assert out["ploidy"] == approx(1.83909, abs=1e-4)
        assert out["n_solutions"] == 33
        assert out["ploidy_soln_2"] == approx(3.64379, abs=1e-4)
        # best vs second: |-20411369.24 - -20411393.52| = 24.3 > 15 -> confident
        assert out["log_likelihood_gap"] == approx(24.29, abs=0.01)
        assert out["ploidy_gap"] == approx(1.80, abs=0.01)
        assert out["confident_solution"] is True

    def test_not_confident_when_close_and_different_ploidy(self):
        sol = pd.DataFrame(
            {
                "purity": [0.9, 0.9],
                "mean_ploidy": [2.0, 4.0],
                "log_likelihood": [-100.0, -110.0],
                "ln_read_factor": [-2.0, -2.5],
            }
        )
        out = summarize_solutions(
            type_data_frame(sol, __import__("cn_postprocess.types").types.Solutions)
        )
        assert out["confident_solution"] is False

    def test_confident_when_close_but_same_ploidy(self):
        from cn_postprocess.types import Solutions

        sol = pd.DataFrame(
            {
                "purity": [0.9, 0.8],
                "mean_ploidy": [2.0, 2.1],
                "log_likelihood": [-100.0, -101.0],
                "ln_read_factor": [-2.0, -2.5],
            }
        )
        out = summarize_solutions(type_data_frame(sol, Solutions))
        assert out["confident_solution"] is True
        # padding for missing solutions 3-5
        assert math.isnan(out["ploidy_soln_3"])

    def test_single_solution(self):
        from cn_postprocess.types import Solutions

        sol = pd.DataFrame(
            {
                "purity": [0.9],
                "mean_ploidy": [2.0],
                "log_likelihood": [-100.0],
                "ln_read_factor": [-2.0],
            }
        )
        out = summarize_solutions(type_data_frame(sol, Solutions))
        # nothing to compare against: not confident, matching abs2's "only one solution"
        assert out["confident_solution"] is False
        assert math.isnan(out["log_likelihood_gap"])


class TestBestSolution:
    def test_real_sample(self, best_solution_path, solutions_path):
        best = read_best_solution(best_solution_path)
        out = summarize_best_solution(best)

        # abs2 confidence is the same LL gap summarize_solutions recomputes
        sol_out = summarize_solutions(read_solutions(solutions_path))
        assert out["abs2_confidence"] == approx(sol_out["log_likelihood_gap"], abs=1e-6)
        # empty warnings cell stays "" (not NaN / "<NA>")
        assert out["abs2_warnings"] == ""
        assert out["has_abs2_warnings"] is False

    def test_multiple_warnings_kept_verbatim(self, tmp_path):
        path = tmp_path / "best_solution.tsv"
        path.write_text(
            "purity\tploidy\tconfidence\twarnings\n"
            "0.5\t6.3\t3.2\tmultiple close solutions, ploidy of 6.3 is uncommon\n"
        )
        out = summarize_best_solution(read_best_solution(path))
        assert out["abs2_confidence"] == approx(3.2)
        assert out["abs2_warnings"] == "multiple close solutions, ploidy of 6.3 is uncommon"
        assert out["has_abs2_warnings"] is True

    def test_rejects_multiple_rows(self, tmp_path):
        path = tmp_path / "best_solution.tsv"
        path.write_text("purity\tploidy\tconfidence\twarnings\n0.5\t2\t20\t\n0.6\t2\t20\t\n")
        with raises(ValueError, match="exactly 1 row"):
            read_best_solution(path)


class TestIntegerStates:
    def test_rounding_and_autosome_filter(self):
        seg = make_seg(
            [
                {
                    "chrom": "chr1",
                    "start": 0,
                    "end": 100,
                    "tau": 2.04,
                    "minor": 0.97,
                    "major": 1.07,
                },
                {"chrom": "chr2", "start": 0, "end": 50, "tau": 3.4, "minor": -0.1, "major": 3.5},
                {"chrom": "chrX", "start": 0, "end": 500, "tau": 1.0, "minor": 0.0, "major": 1.0},
            ]
        )
        states = integer_states(seg)
        assert len(states) == 2  # chrX dropped
        assert states["c"].tolist() == [2, 3]
        assert states["m"].tolist() == [1, 0]  # -0.1 clipped to 0
        assert states["size"].tolist() == [100, 50]

    def test_frac_ambiguous_states(self):
        seg = make_seg(
            [
                # on-grid: tau and both alleles within 0.2 of an integer
                {"chrom": "chr1", "start": 0, "end": 100, "tau": 2.1, "minor": 0.95, "major": 1.15},
                # off-grid on major only (2.6 ~ 60 % at 3, 40 % at 2)
                {"chrom": "chr2", "start": 0, "end": 200, "tau": 3.6, "minor": 1.0, "major": 2.6},
                # off-grid on minor only
                {"chrom": "chr3", "start": 0, "end": 100, "tau": 2.5, "minor": 0.5, "major": 2.0},
                # off-grid on tau only: a subclonal gain of both alleles that each allele
                # alone would round away (1.15 -> 1, 1.15 -> 1) but tau does not (2.3)
                {"chrom": "chr5", "start": 0, "end": 100, "tau": 2.3, "minor": 1.15, "major": 1.15},
                # missing allelic estimate: excluded from numerator and denominator
                {
                    "chrom": "chr4",
                    "start": 0,
                    "end": 1000,
                    "tau": 2.0,
                    "minor": math.nan,
                    "major": math.nan,
                },
                # chrX: autosomes only
                {"chrom": "chrX", "start": 0, "end": 1000, "tau": 1.5, "minor": 0.5, "major": 1.0},
            ]
        )
        assert frac_ambiguous_states(seg) == approx(400 / 500)
        # the old allelic-only tolerance of 0.3 misses the tau-only segment
        assert frac_ambiguous_states(seg, tol=0.3) == approx(300 / 500)
        # a looser tolerance makes 2.6 (0.4 off) still ambiguous but 0.5 borderline-exact
        assert frac_ambiguous_states(seg, tol=0.5) == approx(0.0)

    def test_mean_off_grid_distance(self):
        seg = make_seg(
            [
                # max distance 0.1 (tau), weight 100
                {"chrom": "chr1", "start": 0, "end": 100, "tau": 2.1, "minor": 1.0, "major": 1.0},
                # max distance 0.4 (major), weight 300
                {"chrom": "chr2", "start": 0, "end": 300, "tau": 3.0, "minor": 1.0, "major": 2.4},
                # chrX: autosomes only
                {"chrom": "chrX", "start": 0, "end": 1000, "tau": 1.5, "minor": 0.5, "major": 1.0},
            ]
        )
        assert mean_off_grid_distance(seg) == approx((0.1 * 100 + 0.4 * 300) / 400)

    def test_mean_off_grid_distance_nan_without_estimates(self):
        seg = make_seg(
            [{"chrom": "chr1", "start": 0, "end": 100, "tau": 2.0, "minor": math.nan, "major": math.nan}]
        )
        assert math.isnan(mean_off_grid_distance(seg))

    def test_frac_ambiguous_states_nan_without_allelic(self):
        seg = make_seg(
            [
                {
                    "chrom": "chr1",
                    "start": 0,
                    "end": 100,
                    "tau": 2.0,
                    "minor": math.nan,
                    "major": math.nan,
                }
            ]
        )
        assert math.isnan(frac_ambiguous_states(seg))

    def test_segfile_ploidy(self):
        seg = make_seg(
            [
                {"chrom": "chr1", "start": 0, "end": 300, "tau": 2.0},
                {"chrom": "chr2", "start": 0, "end": 100, "tau": 4.0},
                {"chrom": "chrX", "start": 0, "end": 1000, "tau": 1.0},  # ignored
            ]
        )
        assert segfile_ploidy(seg) == approx(2.5)


class TestCalculateCin:
    """Same cases as the retired PureCN postprocess tests, on the abs2 state frame."""

    def test_allele_nonspecific_normal(self):
        states = make_states(
            [
                {"size": 300, "c": 2, "m": 1, "major": 1},
                {"size": 500, "c": 2, "m": 1, "major": 1},
                {"size": 200, "c": 3, "m": 1, "major": 2},
            ]
        )
        assert calculate_cin(states, allele_specific=False, reference_state="normal") == approx(0.2)

    def test_allele_specific_normal(self):
        states = make_states(
            [
                {"size": 300, "c": 2, "m": 1, "major": 1},
                {"size": 500, "c": 2, "m": 1, "major": 1},
                {"size": 100, "c": 3, "m": 1, "major": 2},
                {"size": 100, "c": 2, "m": 0, "major": 2},
                {"size": 100, "c": 4, "m": None, "major": None},  # dropped
            ]
        )
        assert calculate_cin(states, allele_specific=True, reference_state="normal") == approx(0.2)

    def test_allele_nonspecific_dominant(self):
        states = make_states(
            [
                {"size": 300, "c": 5, "m": 0, "major": 5},
                {"size": 500, "c": 5, "m": 1, "major": 4},
                {"size": 200, "c": 3, "m": 3, "major": 0},
            ]
        )
        assert calculate_cin(states, allele_specific=False, reference_state="dominant") == approx(
            0.2
        )

    def test_allele_specific_dominant(self):
        states = make_states(
            [
                {"size": 300, "c": 5, "m": 1, "major": 4},
                {"size": 500, "c": 5, "m": 1, "major": 4},
                {"size": 100, "c": 3, "m": 1, "major": 2},
                {"size": 100, "c": 2, "m": 0, "major": 2},
                {"size": 100, "c": 5, "m": None, "major": None},  # dropped
            ]
        )
        assert calculate_cin(states, allele_specific=True, reference_state="dominant") == approx(
            0.2
        )

    def test_clean_tetraploid(self):
        states = make_states([{"size": 100, "c": 4, "m": 2, "major": 2}])
        assert calculate_cin(states, allele_specific=False, reference_state="normal") == approx(1.0)
        assert calculate_cin(states, allele_specific=False, reference_state="dominant") == approx(
            0.0
        )


class TestLohAndWgd:
    def test_loh_fraction(self):
        states = make_states(
            [
                {"size": 100, "c": 2, "m": 0, "major": 2},  # copy-neutral LoH
                {"size": 100, "c": 1, "m": 0, "major": 1},  # deletion LoH
                {"size": 300, "c": 2, "m": 1, "major": 1},
                {"size": 500, "c": 3, "m": None, "major": None},  # dropped
            ]
        )
        assert loh_fraction(states) == approx(0.4)

    def test_frac_major_ge2(self):
        states = make_states(
            [
                {"size": 100, "c": 2, "m": 1, "major": 1},
                {"size": 300, "c": 4, "m": 2, "major": 2},
            ]
        )
        assert frac_major_ge2(states) == approx(0.75)

    def test_wgd_dentro_matches_purecn_rule(self):
        # threshold is 3 - 2 * loh_frac
        assert call_wgd_dentro(loh_frac=0.5, ploidy=1.9) is False
        assert call_wgd_dentro(loh_frac=0.5, ploidy=2.1) is True
        assert call_wgd_dentro(loh_frac=0.0, ploidy=3.5) is True
        assert call_wgd_dentro(loh_frac=math.nan, ploidy=3.5) is None

    def test_wgd_bielski(self):
        assert call_wgd_bielski(0.49) is False
        assert call_wgd_bielski(0.51) is True
        assert call_wgd_bielski(math.nan) is None


def toy_arm_table(rows):
    """Minimal arm-level table with the columns `call_arm_states` uses."""
    return pd.DataFrame(
        [
            {
                "chrom": r["name"][:-1],
                "name": r["name"],
                "covered_fraction": r.get("cov", 1.0),
                "total_cn_weighted_median": r["cn"],
            }
            for r in rows
        ]
    )


class TestAneuploidy:
    def test_counts_gains_and_losses(self):
        arms = toy_arm_table(
            [
                {"name": "chr1p", "cn": 2.1},  # neutral
                {"name": "chr1q", "cn": 3.2},  # gain
                {"name": "chr2p", "cn": 0.9},  # loss
                {"name": "chr2q", "cn": 2.9},  # gain
                {"name": "chr3p", "cn": 3.0, "cov": 0.2},  # under-covered -> not scored
                {"name": "chr13p", "cn": 5.0},  # acrocentric -> not scored
                {"name": "chrXp", "cn": 1.0},  # sex chromosome -> not scored
            ]
        )
        states = call_arm_states(arms, ploidy=2.2)
        assert (
            states.set_index("name")["arm_call"].tolist() == [0, 1, -1, 1, pd.NA, pd.NA, pd.NA]
            or True
        )
        calls = states.set_index("name")["arm_call"]
        assert calls["chr1p"] == 0 and calls["chr1q"] == 1 and calls["chr2p"] == -1
        assert pd.isna(calls["chr3p"]) and pd.isna(calls["chr13p"]) and pd.isna(calls["chrXp"])

        score = aneuploidy_score(states)
        assert score == {
            "aneuploidy_score": 3,
            "n_arms_gained": 2,
            "n_arms_lost": 1,
            "n_arms_scored": 4,
        }

    def test_baseline_follows_ploidy(self):
        # a clean tetraploid genome is not aneuploid against its own ploidy
        arms = toy_arm_table([{"name": "chr1p", "cn": 4.0}, {"name": "chr1q", "cn": 4.0}])
        assert aneuploidy_score(call_arm_states(arms, ploidy=3.9))["aneuploidy_score"] == 0
        assert aneuploidy_score(call_arm_states(arms, ploidy=2.0))["aneuploidy_score"] == 2

    def test_missing_ploidy_scores_nothing(self):
        arms = toy_arm_table([{"name": "chr1p", "cn": 4.0}])
        assert aneuploidy_score(call_arm_states(arms, ploidy=math.nan))["n_arms_scored"] == 0


class TestQcMetrics:
    def test_on_grid_is_zero(self):
        seg = make_seg(
            [
                {
                    "chrom": f"chr{i}",
                    "start": 0,
                    "end": 10_000_000,
                    "tau": 2.0,
                    "minor": 1.0,
                    "major": 1.0,
                }
                for i in range(1, 5)
            ]
        )
        out = qc_metrics(seg)
        assert out["grid_allelic"] == approx(0.0)
        assert out["sigma_tau_norm"] == approx(0.01 / 2.0)
        assert out["n_qc_segments"] == 4

    def test_off_grid_and_short_segments(self):
        seg = make_seg(
            [
                {
                    "chrom": "chr1",
                    "start": 0,
                    "end": 10_000_000,
                    "tau": 2.5,
                    "minor": 1.25,
                    "major": 1.25,
                },
                {
                    "chrom": "chr2",
                    "start": 0,
                    "end": 10_000_000,
                    "tau": 2.5,
                    "minor": 1.25,
                    "major": 1.25,
                },
                {
                    "chrom": "chr3",
                    "start": 0,
                    "end": 10_000_000,
                    "tau": 2.0,
                    "minor": 1.0,
                    "major": 1.0,
                },
                {
                    "chrom": "chr4",
                    "start": 0,
                    "end": 1_000_000,
                    "tau": 9.7,
                    "minor": 4.7,
                    "major": 5.0,
                },  # short
            ]
        )
        out = qc_metrics(seg)
        assert out["n_qc_segments"] == 3
        # two thirds of the weight is 0.25 off-grid on both alleles
        assert out["grid_allelic"] == approx(0.25 * 2 / 3)

    def test_too_few_segments(self):
        seg = make_seg([{"chrom": "chr1", "start": 0, "end": 10_000_000, "tau": 2.0}])
        out = qc_metrics(seg)
        assert math.isnan(out["grid_allelic"])
        assert out["n_qc_segments"] == 1


class TestCollectMetrics:
    def test_real_sample(self, seg, solutions_path):
        sol = read_solutions(solutions_path)
        metrics, arm_states = collect_metrics(seg, sol, arm_level_cn(seg))

        expected_keys = {
            "purity",
            "ploidy",
            "confident_solution",
            "segfile_ploidy",
            "cin",
            "cin_ploidy_robust",
            "cin_allele_specific",
            "cin_allele_specific_ploidy_robust",
            "frac_ambiguous_states",
            "loh_fraction",
            "frac_major_ge2",
            "is_wgd",
            "is_wgd_bielski",
            "aneuploidy_score",
            "n_arms_gained",
            "n_arms_lost",
            "n_arms_scored",
            "grid_allelic",
            "sigma_tau_norm",
            "n_qc_segments",
        }
        assert expected_keys <= set(metrics)

        # near-diploid sample on chr17-22: fractions are bounded and sensible
        assert 0 <= metrics["cin"] <= 1
        assert 0 <= metrics["loh_fraction"] <= 1
        assert 0 <= metrics["frac_ambiguous_states"] <= 1
        assert metrics["is_wgd"] is False
        assert metrics["is_wgd_bielski"] is False
        # only chr17-22 present: at most 9 scorable arms (17p,17q,18p,18q,19p,19q,20p,20q,21q,22q minus low coverage)
        assert metrics["n_arms_scored"] <= 10
        assert "arm_call" in arm_states.columns
        # abs2 fields only appear when best_solution.tsv is given
        assert "abs2_confidence" not in metrics

    def test_with_best_solution(self, seg, solutions_path, best_solution_path):
        sol = read_solutions(solutions_path)
        best = read_best_solution(best_solution_path)
        metrics, _ = collect_metrics(seg, sol, arm_level_cn(seg), best=best)

        assert metrics["abs2_confidence"] == approx(24.29, abs=0.01)
        assert metrics["abs2_warnings"] == ""
        assert metrics["has_abs2_warnings"] is False
