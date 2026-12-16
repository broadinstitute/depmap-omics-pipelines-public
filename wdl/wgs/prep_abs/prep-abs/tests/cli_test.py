import pandas as pd
from typer.testing import CliRunner

from prep_abs.__main__ import app

runner = CliRunner()


def test_prep_variants(tmp_path):
    muts = pd.DataFrame(
        {
            "chrom": ["chr1"] * 7,
            "pos": range(1, 8),
            "ref_count": [10, 10, 0, 10, 10, 10, 10],
            "alt_count": [5] * 7,
            "dp": [20, 20, 20, 10, 20, 20, 20],
            "vep_variant_class": ["SNV", "SNV", "SNV", "SNV", "SNV", "deletion", "SNV"],
            "vep_gnom_adg_af": [None, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0],
            "vep_gnom_ade_af": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            "pon": [False, False, False, False, False, False, True],
            "in_clustered_event": [False] * 7,
            "unused": ["x"] * 7,
        }
    )
    path = tmp_path / "muts.parquet"
    muts.to_parquet(path)

    result = runner.invoke(
        app,
        [
            "prep-variants",
            "--mut-enriched-variants",
            str(path),
            "--somatic-out",
            str(tmp_path / "som.tsv.gz"),
            "--germline-out",
            str(tmp_path / "germ.tsv.gz"),
        ],
    )
    assert result.exit_code == 0, result.output

    som = pd.read_csv(tmp_path / "som.tsv.gz", sep="\t")
    germ = pd.read_csv(tmp_path / "germ.tsv.gz", sep="\t")
    assert list(som.columns) == ["chrom", "pos", "ref_count", "alt_count"]
    assert som["pos"].tolist() == [1, 5]  # 2: high AF, 3: ref_count 0, 4: dp <= 15
    assert germ["pos"].tolist() == [2, 7]  # high AF, and PoN


def test_run_format_bin_coverage(tmp_path):
    path = tmp_path / "bins.tsv.gz"
    pd.DataFrame([["chr1", 1, 100, 2.5], ["chr1", 101, 200, 3.5]]).to_csv(
        path, sep="\t", header=False, index=False
    )

    result = runner.invoke(
        app,
        [
            "run-format-bin-coverage",
            "--cnv-bin-coverage",
            str(path),
            "--out",
            str(tmp_path / "out.tsv.gz"),
        ],
    )
    assert result.exit_code == 0, result.output

    out = pd.read_csv(tmp_path / "out.tsv.gz", sep="\t", header=None)
    assert out.shape == (2, 9)
    assert out[7].tolist() == [2.5, 3.5]
    assert out[4].tolist() == [1.0, 1.0]
    assert out[8].tolist() == [0.0, 0.0]
