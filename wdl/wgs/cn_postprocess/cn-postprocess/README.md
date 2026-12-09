# cn-postprocess

Post-process [ABSOLUTE 2](https://github.com/getzlab/absolute2) output from the
[`call_absolute_copy_numbers`](../../call_absolute_copy_numbers) workflow into DepMap
release-style tables and per-sample summary metrics. The CIN and WGD logic is a port of
the retired PureCN postprocess package (see git history).

## Inputs

Per sample (plain or gzipped, regardless of file extension), from `call_absolute_copy_numbers`:

- `segfile_best.tsv`: one row per segment on the best solution's integer scale, with
  `tau` (total CN), `mu.minor` / `mu.major` (allele-specific CN) and their `sigma.*`
  error estimates.
- `solutions.tsv`: candidate `purity` / `mean_ploidy` / `log_likelihood` solutions, best
  first.

The bundled hg38 cytoband table (`cn_postprocess/data/cytoBand_hg38.txt.gz`, UCSC
`goldenPath/hg38/database/cytoBand.txt.gz`) defines cytobands and, via its `p`/`q` band
names, chromosome arms.

## Outputs

`python -m cn_postprocess sample` writes, per sample:

| file | contents |
|---|---|
| `{id}_segments.tsv` | `segfile_best.tsv` with a leading `sample_id`, genomically sorted |
| `{id}_arm_cn.tsv` | one row per arm (48): length-weighted mean and median of `tau`, `mu.minor`, `mu.major`; `covered_fraction`; `arm_cn_integer`, `arm_call` (-1/0/1 vs ploidy), `arm_scorable` |
| `{id}_cytoband_cn.tsv` | one row per cytoband (862): same weighted statistics and coverage |
| `{id}_metrics.json` | flat dict of per-sample metrics (below) |

`python -m cn_postprocess concat` stacks any of the per-sample TSVs across a cohort;
`concat-metrics` stacks the JSON files into a one-row-per-sample TSV.

### Metrics

| field | definition |
|---|---|
| `purity`, `ploidy`, `ln_read_factor` | best solution |
| `purity_soln_1..5`, `ploidy_soln_1..5`, `log_likelihood_soln_1..5` | top five solutions |
| `log_likelihood_gap`, `ploidy_gap`, `confident_solution` | best vs. second; confident if gap > 15 or ploidy gap < 0.5; a lone solution is not confident (matches abs2) |
| `abs2_confidence`, `abs2_warnings`, `has_abs2_warnings` | only with `--best-solution`: copied from abs2 `best_solution.tsv`. abs2's log-likelihood gap to the runner-up (0 if only one solution), its warnings verbatim (multiple close solutions, only one solution, high SNP overdispersion, ploidy outside [1, 6)), and whether any were raised |
| `segfile_ploidy`, `ploidy_minus_segfile_ploidy` | length-weighted mean `tau` (autosomes) and its difference from the solution ploidy, as a consistency check |
| `cin`, `cin_ploidy_robust`, `cin_allele_specific`, `cin_allele_specific_ploidy_robust` | bp fraction not in the reference CN state (`2` / `2/1`, or the dominant state); direct port of the retired `purecn_postprocess.utils.calculate_cin` |
| `frac_ambiguous_states`, `mean_off_grid_distance` | subclonal-CNA-burden proxy: bp fraction where `tau`, `mu.minor` or `mu.major` is > 0.2 from the nearest integer (i.e. the rounding behind the integer-state metrics below was a coin flip, most likely a subclonal mixture), and the length-weighted mean of that distance without a cutoff. `segfile_best.tsv` is purity-corrected observed data, so this is model-free; on the samples checked it recovers ~80 % of the genome an ABS2-likelihood-based subclone assignment calls subclonal at ~1 % false positives. Caveat: a wrong purity/ploidy solution also puts the whole genome off-grid (values > 0.7 mean "bad solution", not "very subclonal") |
| `loh_fraction` | bp fraction with rounded `mu.minor` == 0 |
| `frac_major_ge2` | bp fraction with rounded `mu.major` >= 2 |
| `is_wgd` | Dentro et al. 2021: `ploidy > 3 - 2 * loh_fraction` (same rule as the retired `purecn_postprocess.utils.call_wgd`) |
| `is_wgd_bielski` | Bielski et al. 2018: `frac_major_ge2 > 0.5` |
| `aneuploidy_score`, `n_arms_gained`, `n_arms_lost`, `n_arms_scored` | arms (of 39 autosomal, acrocentric p arms excluded, >= 50 % covered) whose rounded weighted-median `tau` differs from rounded ploidy |
| `grid_allelic`, `sigma_tau_norm`, `n_qc_segments` | solution QC from `abs2_qc_score.py`: allelic distance from the integer grid and normalised coverage noise, over autosomal segments >= 3 Mb |

All genome-fraction metrics use autosomes only. Integer states are pandas `round`
(half to even) of abs2's continuous estimates.

## Building the image

[`Dockerfile`](./Dockerfile) installs the package from
`uv.lock` onto a `python:3.13-slim` base. Build and push with

```shell
./build_cn_postprocess.sh [tag]
```

which prints the image digest to pin in the WDL.

## Development

```shell
uv sync
uv run pytest
```

Tests use real abs2 output for one sample (`tests/fixtures/ACH-000811/`): the full
`solutions.tsv` and `segfile_best.tsv` restricted to chr17-chr22.

## Usage

```shell
uv run python -m cn_postprocess sample \
    --segfile segfile_best.tsv \
    --solutions solutions.tsv \
    --sample-id ACH-000811 \
    --out-dir out/

uv run python -m cn_postprocess concat \
    --input out/ACH-000811_segments.tsv --input out/ACH-000967_segments.tsv \
    --out all_segments.tsv

uv run python -m cn_postprocess concat-metrics \
    --input out/ACH-000811_metrics.json --input out/ACH-000967_metrics.json \
    --out all_metrics.tsv
```
