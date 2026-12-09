import gzip
import shutil

import pandas as pd
import pytest

from cn_postprocess.segments import (
    concatenate_tables,
    read_segfile,
    read_table,
    sort_genomic,
)

from .conftest import SAMPLE


class TestReadTable:
    @pytest.mark.parametrize("name", ["segfile.tsv.gz", "segfile_no_extension"])
    def test_gzipped_matches_plain(self, segfile_path, tmp_path, name):
        gz_path = tmp_path / name
        with open(segfile_path, "rb") as f_in, gzip.open(gz_path, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)

        pd.testing.assert_frame_equal(
            read_table(gz_path, sep="\t"), read_table(segfile_path, sep="\t")
        )
        pd.testing.assert_frame_equal(
            read_segfile(gz_path, sample_id=SAMPLE),
            read_segfile(segfile_path, sample_id=SAMPLE),
        )


class TestReadSegfile:
    def test_reads_sorts_and_labels(self, segfile_path):
        seg = read_segfile(segfile_path, sample_id=SAMPLE)

        # sample_id is the first column and constant
        assert seg.columns[0] == "sample_id"
        assert seg["sample_id"].eq(SAMPLE).all()

        # abs2 writes segments unsorted; we sort by chromosome then start
        chroms = seg["Chromosome"].tolist()
        assert chroms == sorted(chroms, key=lambda c: int(c[3:]))
        for _, g in seg.groupby("Chromosome"):
            assert g["Start.bp"].is_monotonic_increasing

        # abs2's own length column equals End - Start
        assert (seg["length"] == seg["End.bp"] - seg["Start.bp"]).all()
        assert len(seg) == 269

    def test_original_columns_preserved(self, segfile_path):
        seg = read_segfile(segfile_path)
        raw = pd.read_csv(segfile_path, sep="\t")
        assert list(seg.columns) == list(raw.columns)


class TestSortGenomic:
    def test_order(self):
        df = pd.DataFrame(
            {
                "Chromosome": ["chrX", "chr2", "chr10", "chr1", "chr1", "chrUn_1"],
                "Start.bp": [5, 5, 5, 20, 10, 1],
            }
        )
        out = sort_genomic(df)
        assert out["Chromosome"].tolist() == ["chr1", "chr1", "chr2", "chr10", "chrX", "chrUn_1"]
        assert out["Start.bp"].tolist() == [10, 20, 5, 5, 5, 1]


class TestConcatenateTables:
    def test_adds_sample_ids(self, tmp_path):
        a = pd.DataFrame({"Chromosome": ["chr1"], "Start.bp": [0], "End.bp": [10], "tau": [2.0]})
        b = pd.DataFrame({"Chromosome": ["chr2"], "Start.bp": [0], "End.bp": [20], "tau": [3.0]})
        pa, pb = tmp_path / "a.tsv", tmp_path / "b.tsv"
        a.to_csv(pa, sep="\t", index=False)
        b.to_csv(pb, sep="\t", index=False)

        out = concatenate_tables([pa, pb], sample_ids=["A", "B"])

        assert out.columns[0] == "sample_id"
        assert out["sample_id"].tolist() == ["A", "B"]
        assert len(out) == 2

    def test_existing_sample_id_kept(self, tmp_path):
        a = pd.DataFrame({"sample_id": ["A"], "tau": [2.0]})
        pa = tmp_path / "a.tsv"
        a.to_csv(pa, sep="\t", index=False)

        out = concatenate_tables([pa], sample_ids=["IGNORED"])
        assert out["sample_id"].tolist() == ["A"]

    def test_column_mismatch_raises(self, tmp_path):
        pd.DataFrame({"x": [1]}).to_csv(tmp_path / "a.tsv", sep="\t", index=False)
        pd.DataFrame({"y": [1]}).to_csv(tmp_path / "b.tsv", sep="\t", index=False)

        with pytest.raises(ValueError, match="do not match"):
            concatenate_tables([tmp_path / "a.tsv", tmp_path / "b.tsv"])

    def test_length_mismatch_raises(self, tmp_path):
        pd.DataFrame({"x": [1]}).to_csv(tmp_path / "a.tsv", sep="\t", index=False)
        with pytest.raises(ValueError, match="sample IDs"):
            concatenate_tables([tmp_path / "a.tsv"], sample_ids=["A", "B"])
