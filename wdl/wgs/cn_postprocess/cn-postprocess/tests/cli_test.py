import gzip
import json

import pandas as pd
from pytest import approx
from typer.testing import CliRunner

from cn_postprocess.__main__ import app

from .conftest import SAMPLE

runner = CliRunner()


def test_sample_and_concat(tmp_path, segfile_path, solutions_path, best_solution_path):
    out_dir = tmp_path / "out"

    result = runner.invoke(
        app,
        [
            "sample",
            "--segfile",
            str(segfile_path),
            "--solutions",
            str(solutions_path),
            "--best-solution",
            str(best_solution_path),
            "--sample-id",
            SAMPLE,
            "--out-dir",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.output

    segments = pd.read_csv(out_dir / f"{SAMPLE}.segments.tsv.gz", sep="\t")
    arms = pd.read_csv(out_dir / f"{SAMPLE}.arm_cn.tsv.gz", sep="\t")
    bands = pd.read_csv(out_dir / f"{SAMPLE}.cytoband_cn.tsv.gz", sep="\t")
    metrics = json.loads(gzip.open(out_dir / f"{SAMPLE}.metrics.json.gz", "rt").read())

    assert len(segments) == 269 and segments.columns[0] == "sample_id"
    assert len(arms) == 48 and {"arm_call", "arm_scorable"} <= set(arms.columns)
    assert len(bands) == 862
    assert metrics["sample_id"] == SAMPLE
    assert metrics["confident_solution"] is True
    assert metrics["abs2_confidence"] == approx(24.29, abs=0.01)
    assert metrics["abs2_warnings"] == ""
    assert metrics["has_abs2_warnings"] is False
    # NaN must be serialised as null, not the invalid JSON literal NaN
    assert "NaN" not in gzip.open(out_dir / f"{SAMPLE}.metrics.json.gz", "rt").read()

    # concatenating two copies of the sample doubles the rows and keeps sample_id first
    result = runner.invoke(
        app,
        [
            "concat",
            "--input",
            str(out_dir / f"{SAMPLE}.segments.tsv.gz"),
            "--input",
            str(out_dir / f"{SAMPLE}.segments.tsv.gz"),
            "--out",
            str(tmp_path / "all_segments.tsv.gz"),
        ],
    )
    assert result.exit_code == 0, result.output
    all_seg = pd.read_csv(tmp_path / "all_segments.tsv.gz", sep="\t")
    assert len(all_seg) == 2 * 269

    # concat via an inputs file with explicit sample IDs on raw segfiles
    listing = tmp_path / "inputs.txt"
    listing.write_text(f"{segfile_path}\n{segfile_path}\n")
    result = runner.invoke(
        app,
        [
            "concat",
            "--inputs-file",
            str(listing),
            "--sample-id",
            "A",
            "--sample-id",
            "B",
            "--out",
            str(tmp_path / "raw.tsv"),
        ],
    )
    assert result.exit_code == 0, result.output
    raw = pd.read_csv(tmp_path / "raw.tsv", sep="\t")
    assert raw["sample_id"].value_counts().to_dict() == {"A": 269, "B": 269}

    # metrics JSONs -> one-row-per-sample TSV
    result = runner.invoke(
        app,
        [
            "concat-metrics",
            "--input",
            str(out_dir / f"{SAMPLE}.metrics.json.gz"),
            "--out",
            str(tmp_path / "metrics.tsv"),
        ],
    )
    assert result.exit_code == 0, result.output
    assert len(pd.read_csv(tmp_path / "metrics.tsv", sep="\t")) == 1
