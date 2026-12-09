version 1.0

import "../prep_abs/prep_abs.wdl" as prep_abs
import "../phase_germline_snps/phase_germline_snps.wdl" as phase_germline_snps
import "../call_absolute_copy_numbers/call_absolute_copy_numbers.wdl" as call_absolute_copy_numbers
import "../cn_postprocess/cn_postprocess.wdl" as cn_postprocess

workflow call_postprocess_abs {
    meta {
        description: "filter mutations, phase germline SNPs, call copy numbers with ABSOLUTE 2, and postprocess the results"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        mut_enriched_variants: "Parquet file of all variants that pass quality filters"
        cnv_bin_coverage: "gzipped headerless TSV of per-bin coverage counts"
        input_vcf: "bgzip-compressed VCF of this sample's variants"

        # outputs
        mut_filtered_germline_muts: "TSV of likely-germline SNPs"
        mut_filtered_somatic_muts: "TSV of high-confidence somatic SNVs"
        cnv_bin_coverage_for_abs: "TSV of bin coverage formatted for abs2"
        phased_vcf: "bgzip-compressed VCF of phased variants for all chromosomes"
        phased_vcf_index: "index of phased_vcf"
        filtered_snps_tsv: "gzipped TSV of SNPs retained by `abs2 filter-snps`"
        solutions_tsv: "gzipped TSV of candidate purity/ploidy solutions"
        segfile_tsv: "gzipped TSV of segment-level copy number for all solutions"
        segfile_best_tsv: "gzipped TSV of segment-level copy number for the best solution"
        best_solution_tsv: "gzipped TSV report of the best purity/ploidy solution"
        output_tarball: "gzip-compressed tarball of the full abs2 output directory"
        segments_tsv: "segfile_best_tsv with a leading sample_id, genomically sorted"
        arm_cn_tsv: "one row per chromosome arm: weighted mean/median CN, coverage, and arm calls"
        cytoband_cn_tsv: "one row per cytoband: weighted mean/median CN and coverage"
        metrics_json: "flat JSON of per-sample metrics"
    }

    input {
        String sample_id
        File mut_enriched_variants
        File? cnv_bin_coverage
        File input_vcf
    }

    call prep_abs.prep_abs {
        input:
            sample_id = sample_id,
            mut_enriched_variants = mut_enriched_variants,
            cnv_bin_coverage = cnv_bin_coverage
    }

    call phase_germline_snps.phase_germline_snps {
        input:
            sample_id = sample_id,
            input_vcf = input_vcf,
            filtered_germline_muts = prep_abs.mut_filtered_germline_muts
    }

    call call_absolute_copy_numbers.call_absolute_copy_numbers {
        input:
            sample_id = sample_id,
            mutations_file = prep_abs.mut_filtered_somatic_muts,
            snps_file = prep_abs.mut_filtered_germline_muts,
            tumor_coverage_file = select_first([prep_abs.cnv_bin_coverage_for_abs]),
            phasing_file = phase_germline_snps.phased_vcf
    }

    call cn_postprocess.cn_postprocess {
        input:
            sample_id = sample_id,
            segfile_best_tsv = call_absolute_copy_numbers.segfile_best_tsv,
            solutions_tsv = call_absolute_copy_numbers.solutions_tsv,
            best_solution_tsv = call_absolute_copy_numbers.best_solution_tsv
    }

    output {
        File mut_filtered_germline_muts = prep_abs.mut_filtered_germline_muts
        File mut_filtered_somatic_muts = prep_abs.mut_filtered_somatic_muts
        File? cnv_bin_coverage_for_abs = prep_abs.cnv_bin_coverage_for_abs
        File phased_vcf = phase_germline_snps.phased_vcf
        File phased_vcf_index = phase_germline_snps.phased_vcf_index
        File filtered_snps_tsv = call_absolute_copy_numbers.filtered_snps_tsv
        File solutions_tsv = call_absolute_copy_numbers.solutions_tsv
        File segfile_tsv = call_absolute_copy_numbers.segfile_tsv
        File segfile_best_tsv = call_absolute_copy_numbers.segfile_best_tsv
        File best_solution_tsv = call_absolute_copy_numbers.best_solution_tsv
        File output_tarball = call_absolute_copy_numbers.output_tarball
        File segments_tsv = cn_postprocess.segments_tsv
        File arm_cn_tsv = cn_postprocess.arm_cn_tsv
        File cytoband_cn_tsv = cn_postprocess.cytoband_cn_tsv
        File metrics_json = cn_postprocess.metrics_json
    }
}
