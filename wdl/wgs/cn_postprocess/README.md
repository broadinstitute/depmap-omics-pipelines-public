# cn_postprocess

WDL for post-processing [ABSOLUTE 2](https://github.com/getzlab/absolute2) output from the
[`call_absolute_copy_numbers`](../call_absolute_copy_numbers) workflow into DepMap
release-style tables and per-sample summary metrics. The logic lives in the
[`cn-postprocess`](./cn-postprocess) Python module and CLI; see its README for inputs,
outputs, metrics, and usage.

## Workflow

[`cn_postprocess.wdl`](./cn_postprocess.wdl) runs the `sample` command on one sample.
`segfile_best_tsv` and `solutions_tsv` are the `segfile_best_tsv` and `solutions_tsv`
outputs of [`call_absolute_copy_numbers`](../call_absolute_copy_numbers); the optional
`best_solution_tsv` is its `best_solution_tsv` output and adds the `abs2_*` metrics.
`cytobands` defaults to
`gs://depmap-omics-public-ref/wgs/absolute_copy_number/cn_postprocess/cytoBand_hg38.txt.gz`;
unset it to use the copy bundled in the image instead.

Cohort-level tables are built from the per-sample outputs with the `concat` and
`concat-metrics` CLI commands, which have no workflow of their own.
