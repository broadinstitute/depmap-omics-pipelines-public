"""
Reading abs2 segfiles and stacking per-sample tables into cohort tables.
"""

from pathlib import Path
from typing import Iterable

import pandas as pd
from typer import echo

from cn_postprocess.types import Segfile, TypedDataFrame, type_data_frame

# canonical hg38 chromosome order; anything not listed sorts after these, alphabetically
CHROM_ORDER = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
AUTOSOMES = frozenset(CHROM_ORDER[:22])

SAMPLE_ID_COL = "sample_id"


def read_table(path: Path | str, **kwargs) -> pd.DataFrame:
    """
    `pd.read_csv` that transparently handles gzipped input regardless of file name.

    Pandas infers compression from the extension only; sniffing the gzip magic bytes
    also covers gzipped files that lack a `.gz` suffix.

    :param path: path to a plain or gzipped delimited file
    :param kwargs: passed through to `pd.read_csv`
    :return: the parsed table
    """

    with open(path, "rb") as f:
        is_gzip = f.read(2) == b"\x1f\x8b"

    return pd.read_csv(path, compression="gzip" if is_gzip else None, **kwargs)


def sort_genomic(
    df: pd.DataFrame, chrom_col: str = "Chromosome", start_col: str = "Start.bp"
) -> pd.DataFrame:
    """
    Sort rows by chromosome (chr1..chr22, chrX, chrY, then anything else) and start.

    abs2 writes segments in solver order, not genomic order (chr19 first in practice),
    so every table we emit is re-sorted for readability and stable diffs.

    :param df: data frame with a chromosome and a start column
    :param chrom_col: chromosome column name
    :param start_col: start coordinate column name
    :return: sorted copy of the data frame
    """

    df = df.copy()
    known = {c: i for i, c in enumerate(CHROM_ORDER)}
    # unknown contigs get rank len(CHROM_ORDER) and then sort by name
    df["_chrom_rank"] = df[chrom_col].map(known).fillna(len(CHROM_ORDER)).astype(int)
    df = df.sort_values(["_chrom_rank", chrom_col, start_col], kind="stable").drop(
        columns="_chrom_rank"
    )
    return df.reset_index(drop=True)


def read_segfile(path: Path, sample_id: str | None = None) -> TypedDataFrame[Segfile]:
    """
    Read an abs2 `segfile_best.tsv` (or `segfile.tsv`).

    Steps:
      1. read the TSV
      2. recompute `length` as `End.bp - Start.bp` if abs2 did not write it (it does
         today, and the two agree exactly, so this is only a fallback)
      3. optionally prepend a `sample_id` column so the frame is ready to be stacked
         with other samples
      4. sort genomically and validate against the `Segfile` schema

    :param path: path to the segfile
    :param sample_id: optional sample ID to add as the first column
    :return: validated, genomically sorted segfile
    """

    echo(f"Reading segfile from {path}")
    df = read_table(path, sep="\t")

    if "length" not in df.columns:
        df["length"] = df["End.bp"] - df["Start.bp"]

    if sample_id is not None:
        df.insert(0, SAMPLE_ID_COL, sample_id)

    df = sort_genomic(df)
    return type_data_frame(df, Segfile)


def concatenate_tables(
    paths: Iterable[Path],
    sample_ids: Iterable[str] | None = None,
    sep: str = "\t",
) -> pd.DataFrame:
    """
    Stack per-sample TSVs (segments, arm-level CN, cytoband-level CN, ...) into one
    long table. This is the cohort "segments" file when given every sample's
    `segfile_best.tsv`.

    Steps:
      1. read each file
      2. if `sample_ids` is given, insert a `sample_id` column first; if the file already
         has one (e.g. written by the `sample` command) it is left alone
      3. check every file has the same columns, so a schema drift between abs2 versions
         fails loudly rather than producing a ragged table
      4. concatenate

    :param paths: per-sample TSV paths
    :param sample_ids: optional sample IDs, same order and length as `paths`
    :param sep: field separator
    :return: the stacked table
    """

    paths = list(paths)
    ids: list[str | None] = list(sample_ids) if sample_ids is not None else [None] * len(paths)

    if len(ids) != len(paths):
        raise ValueError(f"got {len(paths)} paths but {len(ids)} sample IDs")

    frames = []
    expected_cols: list[str] | None = None

    for path, sample_id in zip(paths, ids):
        df = read_table(path, sep=sep)

        if sample_id is not None and SAMPLE_ID_COL not in df.columns:
            df.insert(0, SAMPLE_ID_COL, sample_id)

        cols = list(df.columns)
        if expected_cols is None:
            expected_cols = cols
        elif cols != expected_cols:
            raise ValueError(f"{path} columns {cols} do not match first file {expected_cols}")

        frames.append(df)

    if not frames:
        return pd.DataFrame()

    out = pd.concat(frames, ignore_index=True)
    n_samples = out[SAMPLE_ID_COL].nunique() if SAMPLE_ID_COL in out.columns else len(frames)
    echo(f"Concatenated {len(frames)} files ({n_samples} samples, {len(out)} rows)")
    return out
