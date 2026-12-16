import pandas as pd

OUT_COLS = ["chrom", "pos", "ref_count", "alt_count"]

# every column read from the input Parquet file (the filters plus the output columns)
IN_COLS = [
    "vep_gnom_adg_af",
    "vep_gnom_ade_af",
    "vep_variant_class",
    "in_clustered_event",
    "pon",
    "dp",
    *OUT_COLS,
]


def split_variants(muts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Split variants into (somatic, germline) tables of SNVs outside clustered events.

    Somatic: gnomAD AF < 1e-6, not in PoN, ref_count > 0, dp > 15.
    Germline: gnomAD AF >= 1e-5 or in PoN, dp > 15.

    :param muts: data frame of enriched variants, with the `vep_gnom_adg_af`,
        `vep_gnom_ade_af`, `vep_variant_class`, `in_clustered_event`, `pon`,
        `ref_count`, and `dp` columns
    :return: tuple of the somatic and germline data frames, each restricted to the
        `chrom`, `pos`, `ref_count`, and `alt_count` columns
    """
    muts["vep_gnom_adg_af"] = muts["vep_gnom_adg_af"].fillna(0)
    muts["vep_gnom_ade_af"] = muts["vep_gnom_ade_af"].fillna(0)

    muts = muts[muts["vep_variant_class"].eq("SNV") & ~muts["in_clustered_event"]]

    somatic = muts[
        muts["vep_gnom_adg_af"].lt(1e-06)
        & muts["vep_gnom_ade_af"].lt(1e-06)
        & ~muts["pon"]
        & muts["ref_count"].gt(0)
        & muts["dp"].gt(15)
    ]

    germline = muts[
        (
            muts["vep_gnom_adg_af"].ge(1e-05)
            | muts["vep_gnom_ade_af"].ge(1e-05)
            | muts["pon"]
        )
        & muts["dp"].gt(15)
    ]

    return somatic[OUT_COLS], germline[OUT_COLS]
