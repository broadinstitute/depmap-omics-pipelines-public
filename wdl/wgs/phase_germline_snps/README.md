# Phase germline SNPs

The `phase_germline_snps` workflow uses [Eagle2](https://alkesgroup.broadinstitute.org/Eagle/) to phase a
sample's germline SNPs against the 1000 Genomes GRCh38 reference panel. Phasing is scattered over
chromosomes 1-22 and X, and the per-chromosome results are concatenated into a single VCF.

Before phasing, the input VCF is subset to the SNP positions in `filtered_snp_file` (the
`mut_filtered_germline_muts` output of [`prep_abs`](../prep_abs)). The resulting
`phased_vcf` is used as the `phasing_file` input to
[`call_absolute_copy_numbers`](../call_absolute_copy_numbers).

The tasks run the image built by [`eagle2.Dockerfile`](./eagle2.Dockerfile), which installs Eagle
v2.4.1 alongside `bcftools` and `tabix` on a Debian slim base.

The genetic map default at
`gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/genetic_map_hg38_withX.txt.gz` is
byte-identical (md5 `70f0be81e1ad1314ccc88e48091bcba1`) to `Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz`
from [Eagle_v2.4.1.tar.gz](https://alkesgroup.broadinstitute.org/Eagle/downloads/Eagle_v2.4.1.tar.gz).

