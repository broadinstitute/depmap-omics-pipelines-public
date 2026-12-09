"""
Per-sample summary metrics from abs2 output.

  - solution summary (purity, ploidy, confidence) from `solutions.tsv`
  - abs2's own confidence and warnings from `best_solution.tsv`, when given
  - chromosomal instability (CIN), ported from the retired PureCN postprocess package
    (`purecn_postprocess.utils.calculate_cin`; see git history)
  - LoH fraction and whole-genome doubling (WGD), Dentro (as in PureCN) and Bielski rules
  - aneuploidy score from the arm-level table
  - solution QC (`grid_allelic`, `sigma_tau_norm`) from `abs2_qc_score.py`

All genome-fraction metrics are computed on autosomes only: a single-copy X in a male
sample is LoH by definition and would inflate `loh_fraction` and CIN and bias the WGD
call. Integer states are obtained by rounding abs2's continuous estimates (pandas
`round`, half to even), since `segfile_best.tsv` is already on the best solution's
integer scale.
"""

import math
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
from typer import echo

from cn_postprocess.regions import ACROCENTRIC_P_ARMS
from cn_postprocess.segments import AUTOSOMES, read_table
from cn_postprocess.types import (
    BestSolution,
    IntegerStates,
    Segfile,
    Solutions,
    TypedDataFrame,
    type_data_frame,
)

# a solution is "confident" if the runner-up is either much less likely or has nearly the
# same ploidy (i.e. the ambiguity does not matter). Cutoffs from the abs2 README (15) and
# the abs2_CN karyotype-comparison notebooks (0.5).
CONFIDENT_LOG_LIKELIHOOD_GAP = 15.0
CONFIDENT_PLOIDY_GAP = 0.5
N_TOP_SOLUTIONS = 5

# arms with less than this fraction of their length segmented are not scored
MIN_ARM_COVERED_FRACTION = 0.5

# segments shorter than this carry too little signal for the QC metrics (abs2_qc_score.py)
MIN_QC_SEGMENT_BP = 3_000_000

# a continuous CN (tau, mu.minor or mu.major) further than this from the nearest integer
# is treated as an ambiguous rounding call, most likely a subclonal mixture. Chosen from
# the bp distribution of off-grid distances in high-purity abs2 runs, which is bimodal:
# a noise floor below ~0.1 and a subclonal mode above ~0.2. On CDS-051xn7, 0.2 (with
# tau) recovers 80 % of the genome an ABS2-likelihood-based subclone assignment calls
# subclonal, at 1 % false positives; the previous 0.3 (allelic only) recovered 60 %.
AMBIGUOUS_STATE_TOL = 0.2


# --- solutions -----------------------------------------------------------------------


def read_solutions(path: Path) -> TypedDataFrame[Solutions]:
    """
    Read `solutions.tsv`. Rows are candidate solutions, best first.

    :param path: path to solutions.tsv
    :return: validated solutions frame
    """

    echo(f"Reading solutions from {path}")
    df = read_table(path, sep="\t")
    return type_data_frame(df, Solutions)


def summarize_solutions(sol: TypedDataFrame[Solutions], n_top: int = N_TOP_SOLUTIONS) -> dict:
    """
    Flatten the solution table into per-sample fields.

    Emits the best solution's `purity`, `ploidy` and `ln_read_factor`, the top `n_top`
    solutions as `purity_soln_1..n` / `ploidy_soln_1..n` / `log_likelihood_soln_1..n`
    (NaN-padded), and the confidence fields:
      - `log_likelihood_gap`: |LL(best) - LL(second)|
      - `ploidy_gap`: |ploidy(best) - ploidy(second)|
      - `confident_solution`: gap > 15 or ploidy_gap < 0.5. A near-identical-ploidy
        runner-up is not a real alternative; a WGD-vs-not ambiguity shows up as a
        ~2x ploidy gap with a small log-likelihood gap.
    With a single solution the gaps are NaN and the solution counts as not confident:
    there is no evidence against alternatives (abs2 likewise warns "only one solution").

    :param sol: solutions frame
    :param n_top: how many top solutions to flatten
    :return: dict of scalar fields
    """

    if len(sol) == 0:
        raise ValueError("solutions.tsv has no rows")

    best = sol.iloc[0]
    out: dict = {
        "purity": float(best["purity"]),
        "ploidy": float(best["mean_ploidy"]),
        "ln_read_factor": float(best["ln_read_factor"])
        if pd.notna(best["ln_read_factor"])
        else math.nan,
        "n_solutions": len(sol),
    }

    for i in range(n_top):
        row = sol.iloc[i] if i < len(sol) else None
        out[f"purity_soln_{i + 1}"] = float(row["purity"]) if row is not None else math.nan
        out[f"ploidy_soln_{i + 1}"] = float(row["mean_ploidy"]) if row is not None else math.nan
        out[f"log_likelihood_soln_{i + 1}"] = (
            float(row["log_likelihood"]) if row is not None else math.nan
        )

    if len(sol) >= 2:
        second = sol.iloc[1]
        ll_gap = abs(float(best["log_likelihood"]) - float(second["log_likelihood"]))
        ploidy_gap = abs(float(best["mean_ploidy"]) - float(second["mean_ploidy"]))
        confident = ll_gap > CONFIDENT_LOG_LIKELIHOOD_GAP or ploidy_gap < CONFIDENT_PLOIDY_GAP
    else:
        ll_gap, ploidy_gap, confident = math.nan, math.nan, False

    out["log_likelihood_gap"] = ll_gap
    out["ploidy_gap"] = ploidy_gap
    out["confident_solution"] = bool(confident)  # pyrefly: ignore[unnecessary-type-conversion]
    return out


def read_best_solution(path: Path) -> TypedDataFrame[BestSolution]:
    """
    Read abs2 `best_solution.tsv`, which has exactly one row.

    :param path: path to best_solution.tsv
    :return: validated one-row frame
    """

    echo(f"Reading best solution from {path}")
    # keep_default_na=False so an empty warnings cell stays "" rather than NaN
    df = read_table(path, sep="\t", keep_default_na=False)
    if len(df) != 1:
        raise ValueError(f"{path} should have exactly 1 row, got {len(df)}")
    return type_data_frame(df, BestSolution)


def summarize_best_solution(best: TypedDataFrame[BestSolution]) -> dict:
    """
    abs2's own verdict on its best solution, copied through unchanged:
      - `abs2_confidence`: LL(best) - LL(second); 0 with a single solution
      - `abs2_warnings`: abs2's ", "-joined warnings ("" if none). Possible warnings:
        multiple close solutions (confidence < 15), only one solution, SNP
        overdispersion unexpectedly high, ploidy outside [1, 6)
      - `has_abs2_warnings`: whether any warning was raised

    :param best: frame from `read_best_solution`
    :return: dict of scalar fields
    """

    warnings = str(best["warnings"].iloc[0]).strip()
    return {
        "abs2_confidence": float(best["confidence"].iloc[0]),
        "abs2_warnings": warnings,
        "has_abs2_warnings": warnings != "",
    }


# --- integer states ------------------------------------------------------------------


def autosomal(seg: pd.DataFrame, chrom_col: str = "Chromosome") -> pd.DataFrame:
    """Keep only chr1-chr22."""
    return seg[seg[chrom_col].isin(AUTOSOMES)]


def segfile_ploidy(seg: TypedDataFrame[Segfile]) -> float:
    """
    Length-weighted mean `tau` over autosomes: the ploidy this segfile is on the scale
    of. Should agree with the best solution's `mean_ploidy` when the segfile is
    `segfile_best.tsv`; a large discrepancy means the two files are from different
    solutions.

    :param seg: segments
    :return: mean ploidy
    """

    df = autosomal(seg).dropna(subset=["tau"])
    length = df["length"].to_numpy(dtype=float)

    if length.sum() == 0:
        return math.nan

    return float(np.average(df["tau"].to_numpy(dtype=float), weights=length))


def integer_states(seg: TypedDataFrame[Segfile]) -> TypedDataFrame[IntegerStates]:
    """
    Round abs2's continuous copy numbers to integer states, autosomes only.

    This builds the same (`size`, `c`, `m`) frame that the retired PureCN postprocess
    package read from PureCN's `_loh.csv`, so the CIN logic below is a straight port.
    Negative rounded
    values (possible for tiny noisy segments) are clipped to 0. Segments with missing
    `tau` are dropped; missing `mu.minor`/`mu.major` stay null and are dropped only by
    the metrics that need them.

    :param seg: segments
    :return: integer state frame
    """

    df = autosomal(seg).dropna(subset=["tau"])

    states = pd.DataFrame(
        {
            "size": df["length"].astype("int64"),
            "c": df["tau"].round(0).clip(lower=0).astype("int64"),
            "m": df["mu.minor"].round(0).clip(lower=0).astype("Int64"),
            "major": df["mu.major"].round(0).clip(lower=0).astype("Int64"),
        }
    ).reset_index(drop=True)

    return type_data_frame(states, IntegerStates)


def off_grid_distances(seg: TypedDataFrame[Segfile]) -> tuple[np.ndarray, np.ndarray]:
    """
    Per-segment distance from the integer copy-number grid, autosomes only.

    For each segment with finite `tau`, `mu.minor` and `mu.major`, the distance is the
    largest of the three |value - round(value)|, so a segment is "off-grid" if *any* of
    its copy-number estimates is fractional. `tau` is included because abs2's own
    subclone calls are driven by fractional total copy number (its likelihood is
    dominated by the coverage channel); a subclonal gain of both alleles shows up in
    `tau` before it is visible in either allele.

    `segfile_best.tsv` is purity-corrected observed data (allelic ratio x coverage), not
    a model fit, so this is a model-free measure: a purity/ploidy solution that is right
    puts clonal segments on integers and subclonal mixtures between them (e.g.
    `mu.major` 2.6 for 60 % of cells at 3 and 40 % at 2). A wrong solution puts
    *everything* off-grid, so a very high value also flags a bad solution.

    :param seg: segments
    :return: (distance, length) arrays over the usable autosomal segments
    """

    df = autosomal(seg)
    tau = df["tau"].to_numpy(dtype=float)
    minor = df["mu.minor"].to_numpy(dtype=float)
    major = df["mu.major"].to_numpy(dtype=float)
    length = df["length"].to_numpy(dtype=float)

    ok = np.isfinite(tau) & np.isfinite(minor) & np.isfinite(major)

    def dist(x: np.ndarray) -> np.ndarray:
        return np.abs(x - np.round(x))

    distance = np.maximum.reduce([dist(tau[ok]), dist(minor[ok]), dist(major[ok])])
    return distance, length[ok]


def frac_ambiguous_states(seg: TypedDataFrame[Segfile], tol: float = AMBIGUOUS_STATE_TOL) -> float:
    """
    bp fraction of the autosomal genome where rounding to an integer state is ambiguous:
    `tau`, `mu.minor` or `mu.major` sits more than `tol` from its nearest integer
    (see `off_grid_distances`).

    This is the share of the genome on which the integer-state metrics (CIN,
    `loh_fraction`, `frac_major_ge2`, WGD) rest on a coin-flip call, and the pipeline's
    proxy for subclonal copy-number burden. Segments with a missing estimate are
    excluded from both numerator and denominator.

    Unlike `grid_allelic` (a length-weighted mean distance over segments >= 3 Mb),
    this is a fraction over every autosomal segment, so it reads directly as "how much
    of the genome is off-grid".

    :param seg: segments
    :param tol: max distance from the nearest integer to count as unambiguous
    :return: fraction, or NaN if no segment has all three estimates
    """

    distance, length = off_grid_distances(seg)
    total = length.sum()

    if total == 0:
        return math.nan

    return float(length[distance > tol].sum() / total)


def mean_off_grid_distance(seg: TypedDataFrame[Segfile]) -> float:
    """
    Length-weighted mean of the per-segment off-grid distance (see `off_grid_distances`)
    over every autosomal segment. The continuous companion to `frac_ambiguous_states`:
    it does not depend on a tolerance cutoff. Ranges from 0 (everything on integers)
    to 0.5.

    :param seg: segments
    :return: mean distance, or NaN if no segment has all three estimates
    """

    distance, length = off_grid_distances(seg)

    if length.sum() == 0:
        return math.nan

    return float(np.average(distance, weights=length))


# --- CIN (port of the retired purecn_postprocess.utils.calculate_cin) ----------------


def calculate_cin(
    states: TypedDataFrame[IntegerStates],
    allele_specific: bool,
    reference_state: Literal["dominant", "normal"],
) -> float:
    """
    Chromosomal instability: the bp fraction of the genome *not* in the reference or 'dominant' state.

    Identical in logic to the retired `purecn_postprocess.utils.calculate_cin`:
      - `allele_specific=False`: state is total CN `c`; `True`: state is `c/m`
      - `reference_state="normal"`: reference is `2` (or `2/1`)
      - `reference_state="dominant"`: reference is whichever state covers the most bp,
        which makes the metric robust to ploidy (a clean tetraploid scores 0)

    :param states: integer state frame
    :param allele_specific: whether to consider allele-specific copy number
    :param reference_state: the reference state to compare against
    :return: fraction of the genome not matching the reference state
    """

    echo(
        "Calling chromosomal instability given"
        f" allele-specific={allele_specific} and reference_state='{reference_state}'"
    )

    df = pd.DataFrame(states).copy()
    
    # allele specific reveals copy-neutral LoH
    if allele_specific:
        # remove rows with NaN in 'm' (minor integer copy number) column
        df = df.dropna(subset=["m"])
        # write as, e.g., "2/1"
        df["state"] = df["c"].astype(str) + "/" + df["m"].astype(str)
    else:
        df["state"] = df["c"].astype(str)

    if len(df) == 0:
        return math.nan

    # get the index name ("state") of dominant copy number state
    reference_state_cn = df.groupby("state")["size"].sum().idxmax() 

    if reference_state == "normal":
        reference_state_cn = "2/1" if allele_specific else "2"

    # calculate proportion of genome not matching the reference state
    df["is_reference"] = df["state"].eq(str(reference_state_cn))
    return float(df.loc[~df["is_reference"], "size"].sum() / df["size"].sum())


def all_cin_variants(states: TypedDataFrame[IntegerStates]) -> dict:
    """The four CIN variants emitted by the PureCN branch, with the same names."""
    return {
        "cin": calculate_cin(states, allele_specific=False, reference_state="normal"),
        "cin_ploidy_robust": calculate_cin(
            states, allele_specific=False, reference_state="dominant"
        ),
        "cin_allele_specific": calculate_cin(
            states, allele_specific=True, reference_state="normal"
        ),
        "cin_allele_specific_ploidy_robust": calculate_cin(
            states, allele_specific=True, reference_state="dominant"
        ),
    }


# --- LoH and WGD ---------------------------------------------------------------------


def loh_fraction(states: TypedDataFrame[IntegerStates]) -> float:
    """
    Fraction of the autosomal genome (bp) with minor copy number 0.

    LoH is derived from `mu.minor`, not the segfile's `SegLabelCNLOH` column, which
    abs2 hardcodes to 0 for HapASeg compatibility. This is the quantity PureCN's
    `call_wgd` computes internally from its `LOH`-type labels but never emits.

    :param states: integer state frame
    :return: LoH fraction
    """

    df = pd.DataFrame(states).dropna(subset=["m"])
    total = df["size"].sum()

    if total == 0:
        return math.nan
    
    #minor allele == 0 and major allele > 0
    return float(df.loc[(df["m"].eq(0)) & (df["c"] > 0), "size"].sum() / total)


def frac_major_ge2(states: TypedDataFrame[IntegerStates]) -> float:
    """
    Fraction of the autosomal genome (bp) with major copy number >= 2 (Bielski 2018).

    :param states: integer state frame
    :return: fraction
    """

    df = pd.DataFrame(states).dropna(subset=["major"])
    total = df["size"].sum()

    if total == 0:
        return math.nan

    return float(df.loc[df["major"].ge(2), "size"].sum() / total)


def call_wgd_dentro(loh_frac: float, ploidy: float) -> bool | None:
    """
    WGD if `ploidy > 3 - 2 * loh_frac` (Dentro et al., Cell 2021, Fig 1B).

    :param loh_frac: LoH fraction
    :param ploidy: sample ploidy
    :return: WGD call, or None if inputs are missing
    """

    if not (math.isfinite(loh_frac) and math.isfinite(ploidy)):
        return None

    stat = -2 * loh_frac + 3
    return bool(stat < ploidy)  # pyrefly: ignore[unnecessary-type-conversion]


def call_wgd_bielski(frac_major: float) -> bool | None:
    """
    WGD if more than half the autosomal genome has major CN >= 2 (Bielski et al., Nat
    Genet 2018). Ploidy-independent, so it does not inherit any solver ploidy bias.

    :param frac_major: fraction of genome with major CN >= 2
    :return: WGD call, or None if input is missing
    """

    if not math.isfinite(frac_major):
        return None

    return bool(frac_major > 0.5)  # pyrefly: ignore[unnecessary-type-conversion]


# --- aneuploidy ----------------------------------------------------------------------


def call_arm_states(
    arm_cn: pd.DataFrame,
    ploidy: float,
    cn_col: str = "total_cn_weighted_median",
    min_covered_fraction: float = MIN_ARM_COVERED_FRACTION,
) -> pd.DataFrame:
    """
    Classify each arm as lost (-1), neutral (0) or gained (+1) relative to ploidy.

    Following Taylor et al. 2018 / Cohen-Sharir et al. 2021: an arm's integer CN is the
    rounded length-weighted median `tau` (the median is robust to focal events inside
    the arm), and the baseline is the rounded sample ploidy. Arms are scorable only if
    autosomal, not an acrocentric p arm, and at least `min_covered_fraction` segmented.

    Adds columns `arm_cn_integer`, `arm_call` (nullable int) and `arm_scorable`.

    :param arm_cn: arm-level table from `regions.arm_level_cn`
    :param ploidy: sample ploidy
    :param cn_col: which arm statistic to round into the arm's integer CN
    :param min_covered_fraction: minimum covered fraction for an arm to be scored
    :return: arm table with call columns
    """

    out = arm_cn.copy()
    baseline = round(ploidy) if math.isfinite(ploidy) else None

    scorable = (
        out["chrom"].isin(AUTOSOMES)
        & ~out["name"].isin(ACROCENTRIC_P_ARMS)
        & (out["covered_fraction"] >= min_covered_fraction)
        & out[cn_col].notna()
    )
    if baseline is None:
        scorable[:] = False

    out["arm_cn_integer"] = out[cn_col].round(0).astype("Int64")
    out["arm_call"] = pd.array([pd.NA] * len(out), dtype="Int64")
    if baseline is not None:
        out.loc[scorable, "arm_call"] = np.sign(
            out.loc[scorable, "arm_cn_integer"].astype(int) - baseline
        ).astype("Int64")
    out["arm_scorable"] = scorable.astype(bool)
    return out


def aneuploidy_score(arm_states: pd.DataFrame) -> dict:
    """
    Aneuploidy score: number of scorable autosomal arms (max 39) whose integer CN
    differs from the sample's rounded ploidy, split into gained and lost.

    :param arm_states: output of `call_arm_states`
    :return: `aneuploidy_score`, `n_arms_gained`, `n_arms_lost`, `n_arms_scored`
    """

    calls = arm_states.loc[arm_states["arm_scorable"], "arm_call"].dropna().astype(int)

    return {
        "aneuploidy_score": int((calls != 0).sum()),
        "n_arms_gained": int((calls > 0).sum()),
        "n_arms_lost": int((calls < 0).sum()),
        "n_arms_scored": len(calls),
    }


# --- QC (port of abs2_CN/scripts/abs2_qc_score.py) -----------------------------------


def qc_metrics(seg: TypedDataFrame[Segfile], min_segment_bp: int = MIN_QC_SEGMENT_BP) -> dict:
    """
    Two solution-quality metrics from `abs2_qc_score.segment_metrics`, over autosomal
    segments at least `min_segment_bp` long:

      - `grid_allelic`: length-weighted mean of
        (|mu.minor - round(mu.minor)| + |mu.major - round(mu.major)|) / 2.
        If purity/ploidy are right, allelic CN should sit on integers.
      - `sigma_tau_norm`: length-weighted mean of `sigma.tau / max(tau, 0.1)`.
        Coverage noise scaled by CN level.

    Both are NaN with fewer than 3 scorable segments. Reference cohort p90 cutoffs
    (0.147 and 0.0073) live in the original script; thresholds are not applied here.

    :param seg: segments
    :param min_segment_bp: minimum segment length to score
    :return: `grid_allelic`, `sigma_tau_norm`, `n_qc_segments`
    """

    df = autosomal(seg)
    length = df["length"].to_numpy(dtype=float)
    tau = df["tau"].to_numpy(dtype=float)
    minor = df["mu.minor"].to_numpy(dtype=float)
    major = df["mu.major"].to_numpy(dtype=float)
    sigma_tau = df["sigma.tau"].to_numpy(dtype=float)

    big = (
        (length >= min_segment_bp)
        & np.isfinite(tau)
        & np.isfinite(minor)
        & np.isfinite(major)
        & np.isfinite(sigma_tau)
    )

    if big.sum() < 3:
        return {
            "grid_allelic": math.nan,
            "sigma_tau_norm": math.nan,
            "n_qc_segments": int(big.sum()),
        }

    w = length[big]
    grid = (
        np.abs(minor[big] - np.round(minor[big])) + np.abs(major[big] - np.round(major[big]))
    ) / 2
    noise = sigma_tau[big] / np.maximum(tau[big], 0.1)

    return {
        "grid_allelic": float(np.average(grid, weights=w)),
        "sigma_tau_norm": float(np.average(noise, weights=w)),
        "n_qc_segments": int(big.sum()),
    }


# --- everything ----------------------------------------------------------------------


def collect_metrics(
    seg: TypedDataFrame[Segfile],
    sol: TypedDataFrame[Solutions],
    arm_cn: pd.DataFrame,
    best: TypedDataFrame[BestSolution] | None = None,
) -> tuple[dict, pd.DataFrame]:
    """
    Compute every per-sample metric.

    Steps:
      1. flatten `solutions.tsv` (purity, ploidy, confidence), plus abs2's own
         confidence/warnings from `best_solution.tsv` if `best` is given
      2. `segfile_ploidy` and its difference to the solution ploidy, as a self-check
      3. integer states -> four CIN variants, `loh_fraction`, `frac_major_ge2`, plus
         `frac_ambiguous_states` / `mean_off_grid_distance` (how much genome the
         rounding was a coin flip on, i.e. the subclonal-CNA-burden proxy)
      4. WGD by the Dentro (PureCN) and Bielski rules, using the solution ploidy
      5. arm calls and aneuploidy score from the arm-level table
      6. `grid_allelic` / `sigma_tau_norm` QC

    :param seg: segments
    :param sol: solutions
    :param arm_cn: arm-level table from `regions.arm_level_cn`
    :param best: optional frame from `read_best_solution`
    :return: (flat metrics dict, arm table with call columns added)
    """

    metrics = summarize_solutions(sol)
    if best is not None:
        metrics.update(summarize_best_solution(best))
    ploidy = metrics["ploidy"]

    metrics["segfile_ploidy"] = segfile_ploidy(seg)
    metrics["ploidy_minus_segfile_ploidy"] = ploidy - metrics["segfile_ploidy"]
    metrics["n_segments"] = len(seg)

    states = integer_states(seg)
    metrics["frac_ambiguous_states"] = frac_ambiguous_states(seg)
    metrics["mean_off_grid_distance"] = mean_off_grid_distance(seg)
    metrics.update(all_cin_variants(states))

    metrics["loh_fraction"] = loh_fraction(states)
    metrics["frac_major_ge2"] = frac_major_ge2(states)
    metrics["is_wgd"] = call_wgd_dentro(metrics["loh_fraction"], ploidy)
    metrics["is_wgd_bielski"] = call_wgd_bielski(metrics["frac_major_ge2"])

    arm_states = call_arm_states(arm_cn, ploidy)
    metrics.update(aneuploidy_score(arm_states))

    metrics.update(qc_metrics(seg))

    return metrics, arm_states
