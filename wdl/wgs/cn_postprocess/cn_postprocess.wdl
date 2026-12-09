version 1.0

workflow cn_postprocess {
    meta {
        description: "Post-process one sample's ABSOLUTE 2 output into arm- and cytoband-level copy number tables and a flat metrics JSON"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        segfile_best_tsv: "segfile_best.tsv from call_absolute_copy_numbers: segment-level copy number for the best solution"
        solutions_tsv: "solutions.tsv from call_absolute_copy_numbers: candidate purity/ploidy solutions, best first"
        best_solution_tsv: "optional best_solution.tsv from call_absolute_copy_numbers: abs2's confidence and warnings for the best solution"
        cytobands: "UCSC hg38 cytoBand.txt.gz; if omitted, the copy bundled in the image is used"

        # outputs
        segments_tsv: "segfile_best_tsv with a leading sample_id, genomically sorted"
        arm_cn_tsv: "one row per chromosome arm: weighted mean/median CN, coverage, and arm calls"
        cytoband_cn_tsv: "one row per cytoband: weighted mean/median CN and coverage"
        metrics_json: "flat JSON of per-sample metrics (purity, ploidy, CIN, LoH, WGD, aneuploidy, QC)"
    }

    input {
        String sample_id
        File segfile_best_tsv
        File solutions_tsv
        File? best_solution_tsv
        File? cytobands = "gs://depmap-omics-public-ref/wgs/absolute_copy_number/cn_postprocess/cytoBand_hg38.txt.gz"
    }

    call run_cn_postprocess {
        input:
            sample_id = sample_id,
            segfile_best_tsv = segfile_best_tsv,
            solutions_tsv = solutions_tsv,
            best_solution_tsv = best_solution_tsv,
            cytobands = cytobands
    }

    output {
        File segments_tsv = run_cn_postprocess.segments_tsv
        File arm_cn_tsv = run_cn_postprocess.arm_cn_tsv
        File cytoband_cn_tsv = run_cn_postprocess.cytoband_cn_tsv
        File metrics_json = run_cn_postprocess.metrics_json
    }
}

task run_cn_postprocess {
    meta {
        description: "Run `cn_postprocess sample` on one sample's abs2 segfile and solutions"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        segfile_best_tsv: "segfile_best.tsv from call_absolute_copy_numbers"
        solutions_tsv: "solutions.tsv from call_absolute_copy_numbers"
        best_solution_tsv: "optional best_solution.tsv from call_absolute_copy_numbers"
        cytobands: "UCSC hg38 cytoBand.txt.gz; if omitted, the copy bundled in the image is used"

        # outputs
        segments_tsv: "segfile_best_tsv with a leading sample_id, genomically sorted"
        arm_cn_tsv: "one row per chromosome arm: weighted mean/median CN, coverage, and arm calls"
        cytoband_cn_tsv: "one row per cytoband: weighted mean/median CN and coverage"
        metrics_json: "flat JSON of per-sample metrics"
    }

    input {
        String sample_id
        File segfile_best_tsv
        File solutions_tsv
        File? best_solution_tsv
        File? cytobands

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/cn-postprocess"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 8
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(
        size(segfile_best_tsv, "GiB")
        + size(solutions_tsv, "GiB")
        + size(best_solution_tsv, "GiB")
        + size(cytobands, "GiB")
    ) + 20 + additional_disk_gb

    command <<<
        set -euo pipefail

        python -m cn_postprocess sample \
            --segfile "~{segfile_best_tsv}" \
            --solutions "~{solutions_tsv}" \
            ~{"--best-solution " + best_solution_tsv} \
            --sample-id "~{sample_id}" \
            ~{"--cytobands " + cytobands} \
            --out-dir .
    >>>

    output {
        File segments_tsv = "~{sample_id}.segments.tsv.gz"
        File arm_cn_tsv = "~{sample_id}.arm_cn.tsv.gz"
        File cytoband_cn_tsv = "~{sample_id}.cytoband_cn.tsv.gz"
        File metrics_json = "~{sample_id}.metrics.json.gz"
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
