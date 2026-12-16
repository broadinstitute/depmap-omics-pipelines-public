# prep-abs

Python CLI that prepares inputs for [ABSOLUTE 2](https://github.com/getzlab/ABSOLUTE2) in the
[`prep_abs`](../prep_abs.wdl) workflow.

## Commands

- `prep-variants`: splits a sample's `mut_enriched_variants` Parquet file into
  `--somatic-out` (SNVs outside clustered events with gnomAD
  AF < 1e-6, not in the PoN, `ref_count > 0`, `dp > 15`) and
  `--germline-out` (gnomAD AF >= 1e-5 or in the PoN, `dp > 15`).
  Both have columns `chrom`, `pos`, `ref_count`, `alt_count`.
- `run-format-bin-coverage`: adds the `mean_frag_len`, `std_frag_len`, `num_frags`, `tot_reads`,
  and `fail_reads` columns abs2 expects to a headerless bin coverage TSV, writing
  `--out`.

## Development

```shell
uv sync
uv run pytest
```

## Usage

```shell
uv run python -m prep_abs prep-variants \
    --mut-enriched-variants muts.parquet \\
    --somatic-out somatic.tsv.gz --germline-out germline.tsv.gz

uv run python -m prep_abs run-format-bin-coverage \
    --cnv-bin-coverage bins.tsv.gz \\
    --out bins_for_abs.tsv.gz
```
