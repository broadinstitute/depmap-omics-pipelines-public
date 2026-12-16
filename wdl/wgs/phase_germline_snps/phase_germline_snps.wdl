version 1.0

workflow phase_germline_snps {
    meta {
        description: "Phase a sample's germline SNPs against the 1000 Genomes reference panel with Eagle2"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        input_vcf: "bgzip-compressed VCF of this sample's variants"
        filtered_germline_muts: "TSV of germline SNP positions to retain before phasing"
        genetic_map: "Eagle2 genetic map file (e.g. genetic_map_hg38_withX.txt.gz). The copy at gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/genetic_map_hg38_withX.txt.gz is byte-identical (md5 70f0be81e1ad1314ccc88e48091bcba1) to Eagle_v2.4.1/tables/genetic_map_hg38_withX.txt.gz from https://alkesgroup.broadinstitute.org/Eagle/downloads/Eagle_v2.4.1.tar.gz"
        chromosomes: "array of chromosomes to phase, in the same order as ref_bcfs"
        ref_bcfs: "array of per-chromosome phased reference panel BCFs"
        ref_bcf_indices: "array of indices of ref_bcfs"

        # outputs
        phased_vcf: "bgzip-compressed VCF of phased variants for all chromosomes"
        phased_vcf_index: "index of phased_vcf"
    }

    input {
        String sample_id
        File input_vcf
        File filtered_germline_muts
        File genetic_map = "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/genetic_map_hg38_withX.txt.gz"
        Array[String] chromosomes = [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8",
            "chr9", "chr10", "chr11", "chr12", "chr13", "chr14", "chr15",
            "chr16", "chr17", "chr18", "chr19", "chr20", "chr21", "chr22",
            "chrX"
        ]
        Array[File] ref_bcfs = [
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr1_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr2_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr3_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr4_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr5_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr6_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr7_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr8_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr9_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr10_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr11_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr12_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr13_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr14_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr15_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr16_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr17_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr18_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr19_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr20_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr21_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr22_GRCh38.phased.bcf",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chrX_GRCh38.phased.bcf"
        ]
        Array[File] ref_bcf_indices = [
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr1_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr2_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr3_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr4_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr5_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr6_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr7_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr8_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr9_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr10_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr11_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr12_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr13_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr14_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr15_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr16_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr17_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr18_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr19_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr20_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr21_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chr22_GRCh38.phased.bcf.csi",
            "gs://depmap-omics-public-ref/wgs/absolute_copy_number/phase_germline_snps/ALL.chrX_GRCh38.phased.bcf.csi"
        ]
    }

    scatter (i in range(length(chromosomes))) {
        call run_eagle2 {
            input:
                sample_id = sample_id,
                input_vcf = input_vcf,
                snp_positions = filtered_germline_muts,
                genetic_map = genetic_map,
                ref_bcf = ref_bcfs[i],
                ref_bcf_index = ref_bcf_indices[i],
                chrom = chromosomes[i]
        }
    }

    call concat_vcfs {
        input:
            sample_id = sample_id,
            vcfs = run_eagle2.phased_vcf
    }

    output {
        File phased_vcf = concat_vcfs.phased_vcf
        File phased_vcf_index = concat_vcfs.phased_vcf_index
    }
}

task run_eagle2 {
    meta {
        description: "Phase one chromosome of a sample's SNPs against a reference panel BCF with Eagle2"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        input_vcf: "bgzip-compressed VCF of this sample's variants"
        snp_positions: "TSV of germline SNP positions to retain before phasing (may be gzipped)"
        genetic_map: "Eagle2 genetic map file; see the workflow-level parameter_meta for the provenance of the hg38 copy"
        ref_bcf: "phased reference panel BCF for chrom"
        ref_bcf_index: "index of ref_bcf"
        chrom: "chromosome to phase"

        # outputs
        phased_vcf: "VCF of phased variants for chrom"
    }

    input {
        String sample_id
        File input_vcf
        File snp_positions
        File genetic_map
        File ref_bcf
        File ref_bcf_index
        String chrom

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/eagle2"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 4
        Int mem_gb = 8
        Int preemptible = 1
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    String out_prefix = "~{sample_id}_~{chrom}_phased"
    Int disk_space = ceil(
        size(input_vcf, "GiB")
        + size(ref_bcf, "GiB")
        + size(genetic_map, "GiB")
        + 5 * size(snp_positions, "GiB")
    ) + 50 + additional_disk_gb

    command <<<
        set -euo pipefail

        # snp_positions may or may not be gzipped (`-f` passes plain files through)
        gzip -cdf ~{snp_positions} > snp_positions.tsv

        # subset the VCF to this chromosome and the positions in snp_positions
        gunzip -c ~{input_vcf} | awk -v chrom="~{chrom}" \
            'NR==FNR && !/^#/ {pos[$1"\t"$2]; next} /^#/ || ($1==chrom && ($1"\t"$2) in pos)' \
            snp_positions.tsv - | bgzip -c > filtered.vcf.gz

        tabix -p vcf filtered.vcf.gz

        eagle \
            --noImpMissing \
            --vcfOutFormat=v \
            --vcfTarget filtered.vcf.gz \
            --vcfRef ~{ref_bcf} \
            --geneticMapFile ~{genetic_map} \
            --outPrefix ~{out_prefix} \
            --numThreads ~{cpu}
    >>>

    output {
        File phased_vcf = "~{out_prefix}.vcf"
    }

    runtime {
        docker: "~{docker_image}~{docker_image_hash_or_tag}"
        memory: "~{mem_gb} GiB"
        disks: "local-disk ~{disk_space} HDD"
        preemptible: preemptible
        maxRetries: max_retries
        cpu: cpu
    }
}

task concat_vcfs {
    meta {
        description: "Concatenate per-chromosome phased VCFs into a single bgzip-compressed VCF"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        vcfs: "array of per-chromosome phased VCFs to concatenate"

        # outputs
        phased_vcf: "bgzip-compressed VCF of phased variants for all chromosomes"
        phased_vcf_index: "index of phased_vcf"
    }

    input {
        String sample_id
        Array[File] vcfs

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/eagle2"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 4
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(size(vcfs, "GiB")) + 50 + additional_disk_gb

    command <<<
        set -euo pipefail

        bcftools concat --no-version -Oz -o ~{sample_id}.phased.vcf.gz ~{sep=" " vcfs}
        bcftools index -t ~{sample_id}.phased.vcf.gz
    >>>

    output {
        File phased_vcf = "~{sample_id}.phased.vcf.gz"
        File phased_vcf_index = "~{sample_id}.phased.vcf.gz.tbi"
    }

    runtime {
        docker: "~{docker_image}~{docker_image_hash_or_tag}"
        memory: "~{mem_gb} GiB"
        disks: "local-disk ~{disk_space} HDD"
        preemptible: preemptible
        maxRetries: max_retries
        cpu: cpu
    }
}
