#!/usr/bin/env bash
# One-off: copy every reference input of the ABSOLUTE 2 pipeline from the Terra
# workspace bucket (SRC) to a destination prefix (DEST), normally
# gs://ccleparams/absolute_copy_number. The WDLs and inputs JSON in this directory
# already point at that destination, so run this before launching any of the workflows.
#
# Usage: stage_inputs_to_ccleparams.sh SRC DEST
#
# Copies only; delete the originals manually after verifying a Terra run.

set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 SRC DEST" >&2
    echo "  e.g. $0 gs://fc-secure-f258e0b3-a1e3-4984-be4f-5f75970fb931 gs://ccleparams/absolute_copy_number" >&2
    exit 1
fi

SRC="${1%/}"
DEST="${2%/}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# phase_germline_snps: genetic map + 1000 Genomes phased reference panel
files=(genetic_map_hg38_withX.txt.gz)
for chrom in {1..22} X; do
    files+=("ALL.chr${chrom}_GRCh38.phased.bcf" "ALL.chr${chrom}_GRCh38.phased.bcf.csi")
done

# call_absolute_copy_numbers: abs2 reference tarball, the mappability blacklist, and the ENCODE blacklist
# that make_mappability_blacklist_regions.ipynb derives it from
files+=(
    ref_files_hg38c.tar.gz
    mappability_blacklist_overlap_regions.bed
    hg38-blacklist.v2.bed
)

printf '%s\n' "${files[@]/#/${SRC}/}" | gcloud storage cp -I "${DEST}/"

# cn_postprocess: UCSC hg38 cytobands, otherwise only bundled in the Python package
gcloud storage cp \
    "${HERE}/cn-postprocess/cn_postprocess/data/cytoBand_hg38.txt.gz" \
    "${DEST}/cytoBand_hg38.txt.gz"

gcloud storage ls -l "${DEST}/"
