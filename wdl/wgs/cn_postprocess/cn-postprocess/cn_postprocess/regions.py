"""
Region-level (chromosome arm and cytoband) copy number.

Both levels share one code path: build a `Regions` table, intersect the segments with
it, and reduce each region to length-weighted statistics. Arms and cytobands both come
from the UCSC hg38 `cytoBand.txt.gz` table bundled in `cn_postprocess/data/`, so no
network access is needed at run time and the reference is pinned with the code.
"""

from importlib import resources
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

from cn_postprocess.segments import CHROM_ORDER, SAMPLE_ID_COL, read_table, sort_genomic
from cn_postprocess.types import Regions, Segfile, TypedDataFrame, type_data_frame

# the acrocentric p arms carry essentially no assembled, mappable sequence in hg38,
# so they are never scorable and are excluded from arm-count metrics
ACROCENTRIC_P_ARMS = frozenset({"chr13p", "chr14p", "chr15p", "chr21p", "chr22p"})

# segfile column -> prefix used in the region-level output
VALUE_COLS = {"tau": "total_cn", "mu.minor": "minor_cn", "mu.major": "major_cn"}


def default_cytoband_path() -> Path:
    """Path to the bundled UCSC hg38 cytoband table."""
    return Path(str(resources.files("cn_postprocess") / "data" / "cytoBand_hg38.txt.gz"))


def read_cytobands(path: Path | None = None) -> TypedDataFrame[Regions]:
    """
    Read a UCSC `cytoBand.txt(.gz)` table into a `Regions` frame.

    Steps:
      1. read the 5 headerless columns (chrom, start, end, band, Giemsa stain)
      2. keep only chr1-22, X, Y (drops chrM and alt/unplaced contigs)
      3. `arm` is the first character of the band name (`p`/`q`)
      4. `name` becomes e.g. `1p36.33` (chromosome number + band)

    :param path: path to the cytoband table; defaults to the bundled hg38 copy
    :return: one row per cytoband
    """

    if path is None:
        path = default_cytoband_path()

    df = read_table(
        path,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "band", "gie_stain"],
        dtype={"chrom": "string", "band": "string", "gie_stain": "string"},
    )
    df = df[df["chrom"].isin(CHROM_ORDER)].copy()
    df["arm"] = df["band"].str[0]
    df["name"] = df["chrom"].str.replace("chr", "", regex=False) + df["band"]
    df = df[["chrom", "start", "end", "name", "arm"]]

    return type_data_frame(sort_genomic(df, "chrom", "start"), Regions)


def arm_regions(cytobands: TypedDataFrame[Regions] | None = None) -> TypedDataFrame[Regions]:
    """
    Collapse cytobands to one region per chromosome arm.

    The p arm spans from the first p band's start to the last p band's end; the q arm
    likewise. Because UCSC's two `acen` bands (`p11.1` / `q11`) meet exactly at the
    centromere, this puts the p/q boundary at the centromere midpoint with no extra
    centromere lookup. Names are e.g. `chr1p`, `chr1q`.

    :param cytobands: cytoband regions; defaults to the bundled hg38 table
    :return: one row per arm (48 for chr1-22, X, Y)
    """

    if cytobands is None:
        cytobands = read_cytobands()

    arms = (
        cytobands.groupby(["chrom", "arm"], sort=False, observed=True)
        .agg(start=("start", "min"), end=("end", "max"))
        .reset_index()
    )
    arms["name"] = arms["chrom"] + arms["arm"]
    arms = arms[["chrom", "start", "end", "name", "arm"]]

    return type_data_frame(sort_genomic(arms, "chrom", "start"), Regions)


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    """
    Length-weighted mean, ignoring NaN values and zero weights.

    :param values: values
    :param weights: non-negative weights (segment lengths)
    :return: the weighted mean, or NaN if nothing is weighable
    """

    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    mask = np.isfinite(v) & (w > 0)

    if not mask.any():
        return float("nan")

    return float(np.average(v[mask], weights=w[mask]))


def weighted_median(values: np.ndarray, weights: np.ndarray) -> float:
    """
    Length-weighted median: the value at which cumulative weight first reaches half
    the total. If half the total falls exactly on a boundary between two values, their
    midpoint is returned, so with equal weights this matches the ordinary median.

    :param values: values
    :param weights: non-negative weights (segment lengths)
    :return: the weighted median, or NaN if nothing is weighable
    """

    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    # keep only entries with a finite value and a positive weight (see weighted_mean)
    mask = np.isfinite(v) & (w > 0)

    if not mask.any():
        return float("nan")

    # sort values ascending and carry their weights along; stable sort keeps ties in
    # input order so the result is deterministic
    order = np.argsort(v[mask], kind="stable")
    v, w = v[mask][order], w[mask][order]

    # running total of weight as we walk up the sorted values; cum[-1] is the total
    cum = np.cumsum(w)
    half = cum[-1] / 2
    # index of the first value whose cumulative weight reaches half the total
    idx = int(np.searchsorted(cum, half, side="left"))

    # if the half-point lands exactly on the boundary between v[idx] and v[idx + 1],
    # neither is "more central", so return their midpoint (matches the ordinary median
    # for an even count of equal weights)
    if np.isclose(cum[idx], half) and idx + 1 < v.size:
        return float((v[idx] + v[idx + 1]) / 2)

    return float(v[idx])


def intersect_segments_with_regions(
    seg: TypedDataFrame[Segfile], regions: TypedDataFrame[Regions]
) -> pd.DataFrame:
    """
    Pair every segment with every region it overlaps and record the overlap length.

    Both intervals are treated as half-open `[start, end)`. A segment spanning two
    regions contributes to both, weighted by the bp it contributes to each.

    :param seg: segments
    :param regions: regions
    :return: one row per (region, segment) overlap with an `overlap` bp column
    """

    hits = regions.merge(seg, left_on="chrom", right_on="Chromosome", how="inner")
    hits["overlap"] = np.minimum(hits["End.bp"], hits["end"]) - np.maximum(
        hits["Start.bp"], hits["start"]
    )
    return hits[hits["overlap"] > 0].copy()


def summarize_by_region(
    seg: TypedDataFrame[Segfile],
    regions: TypedDataFrame[Regions],
    value_cols: dict[str, str] | None = None,
) -> pd.DataFrame:
    """
    Reduce segments to one row per region with length-weighted statistics.

    For each region and each value column (`tau`, `mu.minor`, `mu.major` by default):
      - `<prefix>_weighted_mean`: overlap-weighted mean
      - `<prefix>_weighted_median`: overlap-weighted median
    plus `n_segments`, `covered_bp`, `region_length` and `covered_fraction`
    (`covered_bp / region_length`), which tells you how much of the region abs2
    actually segmented. Regions with no overlapping segment are kept with NaN values
    and `n_segments = 0`, so every sample yields the same set of rows.

    :param seg: segments for one sample
    :param regions: regions to summarise over
    :param value_cols: mapping of segfile column -> output prefix
    :return: region-level table, genomically sorted
    """

    if value_cols is None:
        value_cols = VALUE_COLS

    hits = intersect_segments_with_regions(seg, regions)

    rows = []
    for name, g in hits.groupby("name", sort=False):
        w = g["overlap"].to_numpy(dtype=float)
        row: dict[str, object] = {
            "name": name,
            "n_segments": len(g),
            "covered_bp": int(w.sum()),
        }
        for col, prefix in value_cols.items():
            v = g[col].to_numpy(dtype=float)
            row[f"{prefix}_weighted_mean"] = weighted_mean(v, w)
            row[f"{prefix}_weighted_median"] = weighted_median(v, w)
        rows.append(row)

    stat_cols = [
        f"{p}_{s}" for p in value_cols.values() for s in ("weighted_mean", "weighted_median")
    ]
    summary = pd.DataFrame(rows, columns=["name", "n_segments", "covered_bp", *stat_cols])

    out = pd.DataFrame(regions).merge(summary, on="name", how="left")
    out["n_segments"] = out["n_segments"].fillna(0).astype("int64")
    out["covered_bp"] = out["covered_bp"].fillna(0).astype("int64")
    out["region_length"] = out["end"] - out["start"]
    out["covered_fraction"] = out["covered_bp"] / out["region_length"]

    # carry the sample ID through if the segments had one
    if SAMPLE_ID_COL in seg.columns:
        out.insert(0, SAMPLE_ID_COL, seg[SAMPLE_ID_COL].iloc[0] if len(seg) else pd.NA)  # pyrefly: ignore[bad-argument-type]

    ordered = [
        *([SAMPLE_ID_COL] if SAMPLE_ID_COL in out.columns else []),
        "chrom",
        "start",
        "end",
        "name",
        "arm",
        "region_length",
        "covered_bp",
        "covered_fraction",
        "n_segments",
        *stat_cols,
    ]
    return sort_genomic(out[ordered], "chrom", "start")

def arm_level_cn(
    seg: TypedDataFrame[Segfile], cytobands: TypedDataFrame[Regions] | None = None
) -> pd.DataFrame:
    """Chromosome-arm-level copy number; see `summarize_by_region`."""
    return summarize_by_region(seg, arm_regions(cytobands))


def cytoband_level_cn(
    seg: TypedDataFrame[Segfile], cytobands: TypedDataFrame[Regions] | None = None
) -> pd.DataFrame:
    """Cytoband-level copy number; see `summarize_by_region`."""
    if cytobands is None:
        cytobands = read_cytobands()
    return summarize_by_region(seg, cytobands)


def region_names(regions: TypedDataFrame[Regions]) -> Sequence[str]:
    """Convenience: the region names in genomic order."""
    return list(regions["name"])
