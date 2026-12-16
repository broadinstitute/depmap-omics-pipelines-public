version 1.0

workflow prep_abs {
    meta {
        description: "Prep germline SNP, somatic SNV, and bin coverage files for ABSOLUTE 2"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        mut_enriched_variants: "Parquet file of all variants that pass quality filters"
        cnv_bin_coverage: "gzipped headerless TSV of per-bin coverage counts"
        format_bin_coverage: "if true, run format_bin_coverage to add the columns abs2 expects"

        # outputs
        mut_filtered_germline_muts: "TSV of likely-germline SNPs (gnomAD AF >= 1e-5 or in PoN) at dp > 15"
        mut_filtered_somatic_muts: "TSV of high-confidence somatic SNVs (gnomAD AF < 1e-6, not in PoN, dp > 15)"
        cnv_bin_coverage_for_abs: "TSV of bin coverage with the placeholder/derived columns abs2 expects"
    }

    input {
        String sample_id
        File mut_enriched_variants
        File? cnv_bin_coverage
        Boolean format_bin_coverage = false
    }

    call prep_variants {
        input:
            sample_id = sample_id,
            mut_enriched_variants = mut_enriched_variants
    }

    if (format_bin_coverage) {
        call run_format_bin_coverage {
            input:
                sample_id = sample_id,
                cnv_bin_coverage = select_first([cnv_bin_coverage])
        }
    }

    output {
        File mut_filtered_germline_muts = prep_variants.mut_filtered_germline_muts
        File mut_filtered_somatic_muts = prep_variants.mut_filtered_somatic_muts
        File? cnv_bin_coverage_for_abs = run_format_bin_coverage.cnv_bin_coverage_for_abs
    }
}

task prep_variants {
    meta {
        description: "Apply germline SNP and somatic SNV filters to a sample's mut_enriched_variants Parquet file"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        mut_enriched_variants: "Parquet file of all variants that pass quality filters"

        # outputs
        mut_filtered_germline_muts: "TSV of likely-germline SNPs (gnomAD AF >= 1e-5 or in PoN) at dp > 15"
        mut_filtered_somatic_muts: "TSV of high-confidence somatic SNVs (gnomAD AF < 1e-6, not in PoN, dp > 15)"
    }

    input {
        String sample_id
        File mut_enriched_variants

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/prep-abs"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 4
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(size(mut_enriched_variants, "GiB")) + 20 + additional_disk_gb

    command <<<
        set -euo pipefail

        python -m prep_abs prep-variants \
            --mut-enriched-variants "~{mut_enriched_variants}" \
            --somatic-out "~{sample_id}.mut_filtered_somatic_muts.tsv.gz" \
            --germline-out "~{sample_id}.mut_filtered_germline_muts.tsv.gz"
    >>>

    output {
        File mut_filtered_germline_muts = "~{sample_id}.mut_filtered_germline_muts.tsv.gz"
        File mut_filtered_somatic_muts = "~{sample_id}.mut_filtered_somatic_muts.tsv.gz"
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

task run_format_bin_coverage {
    meta {
        description: "Add the placeholder/derived columns that abs2 expects to a sample's bin coverage file"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        cnv_bin_coverage: "gzipped headerless TSV of per-bin coverage counts"

        # outputs
        cnv_bin_coverage_for_abs: "TSV of bin coverage with the placeholder/derived columns abs2 expects"
    }

    input {
        String sample_id
        File cnv_bin_coverage

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/prep-abs"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 4
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(size(cnv_bin_coverage, "GiB")) + 20 + additional_disk_gb

    command <<<
        set -euo pipefail

        python -m prep_abs run-format-bin-coverage \
            --cnv-bin-coverage "~{cnv_bin_coverage}" \
            --out "~{sample_id}.cnv_bin_coverage_for_abs.tsv.gz"
    >>>

    output {
        File cnv_bin_coverage_for_abs = "~{sample_id}.cnv_bin_coverage_for_abs.tsv.gz"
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
