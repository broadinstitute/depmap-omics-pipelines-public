"""
Pandera schemas for the tables this package reads and writes.

Every schema coerces on construction, so `TypedDataFrame[Schema](df)` both validates
the columns and casts them to the declared dtypes. Extra columns are allowed and pass
through untouched (pandera's default `strict=False`), which lets abs2 columns we do
not use (`n_probes`, `n_hets`, `f`, `SegLabelCNLOH`) ride along.
"""

from typing import TypeVar

import pandas as pd
import pandera.typing

import pandera.pandas as pa

from pandera.typing import Series


class CoercedDataFrame(pa.DataFrameModel):
    class Config:  # pyrefly: ignore[bad-override]
        coerce = True  # convert to indicated dtype upon TypedDataFrame init


PanderaBaseSchema = TypeVar("PanderaBaseSchema", bound=CoercedDataFrame)
TypedDataFrame = pandera.typing.DataFrame


class Segfile(CoercedDataFrame):
    """
    One row per copy-number segment, as written by `abs2 solve` to `segfile_best.tsv`
    (and `segfile.tsv`). Column names are kept exactly as abs2 writes them so the
    validated frame can be written back out unchanged. `tau` is total copy number,
    `mu.minor`/`mu.major` are the allele-specific copy numbers, and the `sigma.*`
    columns are their error estimates.
    """

    chromosome: Series[pd.StringDtype] = pa.Field(alias="Chromosome")
    start_bp: Series[pd.Int64Dtype] = pa.Field(alias="Start.bp")
    end_bp: Series[pd.Int64Dtype] = pa.Field(alias="End.bp")
    length: Series[pd.Int64Dtype]
    tau: Series[pd.Float64Dtype] = pa.Field(nullable=True)
    sigma_tau: Series[pd.Float64Dtype] = pa.Field(alias="sigma.tau", nullable=True)
    mu_minor: Series[pd.Float64Dtype] = pa.Field(alias="mu.minor", nullable=True)
    sigma_minor: Series[pd.Float64Dtype] = pa.Field(alias="sigma.minor", nullable=True)
    mu_major: Series[pd.Float64Dtype] = pa.Field(alias="mu.major", nullable=True)
    sigma_major: Series[pd.Float64Dtype] = pa.Field(alias="sigma.major", nullable=True)


class Solutions(CoercedDataFrame):
    """
    One row per candidate purity/ploidy solution from `solutions.tsv`, best solution
    first. abs2's README cautions that `log_likelihood` is only useful for comparing
    solutions within a sample, not as an absolute likelihood.
    """

    purity: Series[pd.Float64Dtype]
    mean_ploidy: Series[pd.Float64Dtype]
    log_likelihood: Series[pd.Float64Dtype]
    ln_read_factor: Series[pd.Float64Dtype] = pa.Field(nullable=True)


class BestSolution(CoercedDataFrame):
    """
    The single row of abs2's `best_solution.tsv`. `ploidy` is the best-solution
    segfile's ploidy. `confidence` is the log-likelihood gap between the best and
    second-best solutions (0 if there is only one); abs2 warns below 15. `warnings` is
    abs2's ", "-joined warning list, empty if there are none.
    """

    purity: Series[pd.Float64Dtype]
    ploidy: Series[pd.Float64Dtype]
    confidence: Series[pd.Float64Dtype]
    warnings: Series[pd.StringDtype]


class Regions(CoercedDataFrame):
    """
    Genomic regions to summarise copy number over: either cytobands or whole
    chromosome arms. `name` is the human-readable label (e.g. `1p36.33` or `1p`),
    `arm` is `p` or `q`. Coordinates are 0-based half-open, as in the UCSC table.
    """

    chrom: Series[pd.StringDtype]
    start: Series[pd.Int64Dtype]
    end: Series[pd.Int64Dtype]
    name: Series[pd.StringDtype]
    arm: Series[pd.StringDtype] = pa.Field(isin=["p", "q"])


class IntegerStates(CoercedDataFrame):
    """
    Per-segment integer copy-number states, the abs2 analogue of the PureCN `_loh.csv`
    frame used by the retired purecn_postprocess package. `c` is total CN (rounded
    `tau`), `m` is minor CN (rounded `mu.minor`), `major` is rounded `mu.major`,
    `size` is segment bp.
    """

    size: Series[pd.Int64Dtype]
    c: Series[pd.Int64Dtype]
    m: Series[pd.Int64Dtype] = pa.Field(nullable=True)
    major: Series[pd.Int64Dtype] = pa.Field(nullable=True)


def type_data_frame(
    df: pd.DataFrame, pandera_schema: type[PanderaBaseSchema]
) -> TypedDataFrame[PanderaBaseSchema]:
    """
    Validate and coerce a data frame against a schema.

    :param df: a data frame
    :param pandera_schema: the schema to validate against
    :return: the validated, coerced data frame
    """

    return TypedDataFrame[pandera_schema](df)
