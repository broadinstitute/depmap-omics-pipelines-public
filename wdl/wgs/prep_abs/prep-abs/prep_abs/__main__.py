"""
Command line interface.

    python -m prep_abs prep-variants \
        --mut-enriched-variants muts.parquet \
        --somatic-out somatic.tsv.gz \
        --germline-out germline.tsv.gz

    python -m prep_abs run-format-bin-coverage \
        --cnv-bin-coverage bins.tsv.gz \
        --out bins_for_abs.tsv.gz
"""

from pathlib import Path
from typing import Annotated

import pandas as pd
import typer

from prep_abs.coverage import format_bin_coverage
from prep_abs.variants import IN_COLS, split_variants

app = typer.Typer(add_completion=False, no_args_is_help=True)


@app.command()
def prep_variants(
    mut_enriched_variants: Annotated[
        Path, typer.Option(exists=True, help="variants Parquet file")
    ],
    somatic_out: Annotated[
        Path, typer.Option(help="output somatic variants TSV (.gz ok)")
    ],
    germline_out: Annotated[
        Path, typer.Option(help="output germline variants TSV (.gz ok)")
    ],
) -> None:
    """
    Filter a sample's variants into somatic and germline tables.

    :param mut_enriched_variants: Parquet file of all variants that pass quality filters
    :param somatic_out: path to write the somatic variants TSV to
    :param germline_out: path to write the germline variants TSV to
    :return: None; the tables are written to `somatic_out` and `germline_out`
    """
    muts = pd.read_parquet(mut_enriched_variants, columns=IN_COLS)
    somatic, germline = split_variants(muts)

    somatic.to_csv(somatic_out, sep="\t", index=False)
    germline.to_csv(germline_out, sep="\t", index=False)


@app.command()
def run_format_bin_coverage(
    cnv_bin_coverage: Annotated[
        Path, typer.Option(exists=True, help="headerless bin coverage TSV")
    ],
    out: Annotated[Path, typer.Option(help="output TSV (.gz ok)")],
) -> None:
    """
    Add the columns abs2 expects to a headerless bin coverage file.

    :param cnv_bin_coverage: gzipped headerless TSV of per-bin coverage counts
    :param out: path to write the formatted TSV to
    :return: None; the table is written to `out`
    """
    cov = pd.read_csv(cnv_bin_coverage, compression="gzip", sep="\t", header=None)
    format_bin_coverage(cov).to_csv(out, sep="\t", header=False, index=False)


if __name__ == "__main__":
    app()
