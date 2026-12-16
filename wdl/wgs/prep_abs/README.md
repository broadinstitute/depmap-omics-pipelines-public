# Filter mutations

The `prep_abs` workflow splits a sample's `mut_enriched_variants` Parquet file (from
[`select_somatic_variants`](../../../../../depmap-omics-pipelines/wdl/wgs/select_somatic_variants))
into the two read-count tables that [ABSOLUTE 2](https://github.com/getzlab/ABSOLUTE2) needs:

- `mut_filtered_germline_muts` — likely-germline SNPs (gnomAD AF >= 1e-5, or in the panel of normals) at `dp > 15`
- `mut_filtered_somatic_muts` — high-confidence somatic SNVs (gnomAD AF < 1e-6, not in the panel of normals, `dp > 15`)

Both tables are restricted to SNVs that are not part of a clustered event.

When `format_bin_coverage` is true, the workflow also reformats the sample's `cnv_bin_coverage`
file (from [`call_cnvs`](../../../../../depmap-omics-pipelines/wdl/wgs/call_cnvs)) to add the
placeholder and derived columns abs2 expects: `mean_frag_len`, `std_frag_len`, `num_frags`,
`tot_reads`, and `fail_reads`.

The logic lives in the [`prep-abs`](./prep-abs) Python module and CLI (`prep-variants` and
`run-format-bin-coverage` commands); see its README for details and for building the image.
