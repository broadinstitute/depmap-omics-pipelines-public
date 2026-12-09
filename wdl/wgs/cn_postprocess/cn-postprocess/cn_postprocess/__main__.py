"""
Command line interface.

    python -m cn_postprocess sample  --segfile segfile_best.tsv --solutions solutions.tsv \
        [--best-solution best_solution.tsv] --sample-id ACH-000811 --out-dir out/
    python -m cn_postprocess concat  --input a_segments.tsv --input b_segments.tsv --out all.tsv
"""

import gzip
import json
import math
from pathlib import Path
from typing import Annotated, Optional

import numpy as np
import pandas as pd
import typer

from cn_postprocess.metrics import collect_metrics, read_best_solution, read_solutions
from cn_postprocess.regions import arm_level_cn, cytoband_level_cn, read_cytobands
from cn_postprocess.segments import concatenate_tables, read_segfile

app = typer.Typer(add_completion=False, no_args_is_help=True)


def _jsonable(value):
    """Convert numpy scalars and NaN to JSON-safe Python values (NaN -> null)."""
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return None if math.isnan(float(value)) else float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


@app.command()
def sample(
    segfile: Annotated[Path, typer.Option(exists=True, help="abs2 segfile_best.tsv")],
    solutions: Annotated[Path, typer.Option(exists=True, help="abs2 solutions.tsv")],
    sample_id: Annotated[str, typer.Option(help="sample ID written into every output")],
    out_dir: Annotated[Path, typer.Option(help="directory for outputs")],
    cytobands: Annotated[
        Optional[Path],
        typer.Option(exists=True, help="UCSC cytoBand.txt(.gz); default: bundled hg38"),
    ] = None,
    best_solution: Annotated[
        Optional[Path],
        typer.Option(
            exists=True, help="abs2 best_solution.tsv; adds abs2 confidence/warnings to metrics"
        ),
    ] = None,
) -> None:
    """
    Post-process one sample. Writes to `out_dir`:

      {sample_id}.segments.tsv.gz     segfile_best with sample_id, genomically sorted
      {sample_id}.arm_cn.tsv.gz       arm-level CN (weighted mean and median) + arm calls
      {sample_id}.cytoband_cn.tsv.gz  cytoband-level CN (weighted mean and median)
      {sample_id}.metrics.json.gz     flat dict: purity, ploidy, confidence, CIN, LoH, WGD,
                                   aneuploidy, QC
    """

    out_dir.mkdir(parents=True, exist_ok=True)

    seg = read_segfile(segfile, sample_id=sample_id)
    sol = read_solutions(solutions)
    best = read_best_solution(best_solution) if best_solution is not None else None
    bands = read_cytobands(cytobands)

    # 1. per-sample segments, ready to be concatenated across the cohort
    seg.to_csv(out_dir / f"{sample_id}.segments.tsv.gz", sep="\t", index=False)

    # 2. region-level copy number
    arm_cn = arm_level_cn(seg, bands)
    band_cn = cytoband_level_cn(seg, bands)
    band_cn.to_csv(out_dir / f"{sample_id}.cytoband_cn.tsv.gz", sep="\t", index=False)

    # 3. scalar metrics (also adds arm calls to the arm table)
    metrics, arm_states = collect_metrics(seg, sol, arm_cn, best=best)
    arm_states.to_csv(out_dir / f"{sample_id}.arm_cn.tsv.gz", sep="\t", index=False)

    metrics = {"sample_id": sample_id, **{k: _jsonable(v) for k, v in metrics.items()}}
    with gzip.open(out_dir / f"{sample_id}.metrics.json.gz", "wt") as f:
        f.write(json.dumps(metrics, indent=2) + "\n")

    typer.echo(f"Wrote outputs for {sample_id} to {out_dir}")


@app.command()
def concat(
    out: Annotated[Path, typer.Option(help="output TSV")],
    input: Annotated[Optional[list[Path]], typer.Option(help="per-sample TSV (repeatable)")] = None,
    inputs_file: Annotated[
        Optional[Path],
        typer.Option(exists=True, help="text file with one input path per line"),
    ] = None,
    sample_id: Annotated[
        Optional[list[str]],
        typer.Option(
            help="sample ID per input, same order (repeatable); omit if inputs already have sample_id"
        ),
    ] = None,
) -> None:
    """
    Stack per-sample TSVs into one cohort table (e.g. every sample's segments, arm CN,
    or cytoband CN file). Also works to stack `*_metrics.json` converted to TSV.
    """

    paths: list[Path] = list(input or [])
    if inputs_file is not None:
        paths += [
            Path(line.strip()) for line in inputs_file.read_text().splitlines() if line.strip()
        ]

    if not paths:
        raise typer.BadParameter("provide at least one --input or an --inputs-file")

    df = concatenate_tables(paths, sample_ids=sample_id)
    df.to_csv(out, sep="\t", index=False)
    typer.echo(f"Wrote {out}")


@app.command()
def concat_metrics(
    out: Annotated[Path, typer.Option(help="output TSV")],
    input: Annotated[
        Optional[list[Path]], typer.Option(help="per-sample *_metrics.json (repeatable)")
    ] = None,
    inputs_file: Annotated[
        Optional[Path],
        typer.Option(exists=True, help="text file with one JSON path per line"),
    ] = None,
) -> None:
    """Stack per-sample metrics JSON files into one TSV, one row per sample."""

    paths: list[Path] = list(input or [])
    if inputs_file is not None:
        paths += [
            Path(line.strip()) for line in inputs_file.read_text().splitlines() if line.strip()
        ]

    if not paths:
        raise typer.BadParameter("provide at least one --input or an --inputs-file")

    rows = []
    for p in paths:
        opener = gzip.open if p.suffix == ".gz" else open
        with opener(p, "rt") as f:
            rows.append(json.load(f))
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    typer.echo(f"Wrote {len(rows)} samples to {out}")


if __name__ == "__main__":
    app()
