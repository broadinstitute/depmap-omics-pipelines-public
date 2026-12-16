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
        filtered_snps: "gzipped TSV of SNPs retained by `abs2 filter-snps`"
        solutions: "gzipped TSV of candidate purity/ploidy solutions"
        segfile: "gzipped TSV of segment-level copy number for all solutions"
        segfile_best: "gzipped TSV of segment-level copy number for the best solution"
        solution_best: "gzipped TSV report of the best purity/ploidy solution"
        output_tarball: "gzip-compressed tarball of the full abs2 output directory"
        segments: "segfile_best with a leading sample_id, genomically sorted"
        arm_cn: "one row per chromosome arm: weighted mean/median CN, coverage, and arm calls"
        cytoband_cn: "one row per cytoband: weighted mean/median CN and coverage"
        metrics: "flat JSON of per-sample metrics"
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
            segfile_best = call_absolute_copy_numbers.segfile_best,
            solutions = call_absolute_copy_numbers.solutions,
            solution_best = call_absolute_copy_numbers.solution_best
    }

    output {
        File mut_filtered_germline_muts = prep_abs.mut_filtered_germline_muts
        File mut_filtered_somatic_muts = prep_abs.mut_filtered_somatic_muts
        File? cnv_bin_coverage_for_abs = prep_abs.cnv_bin_coverage_for_abs
        File phased_vcf = phase_germline_snps.phased_vcf
        File phased_vcf_index = phase_germline_snps.phased_vcf_index
        File filtered_snps = call_absolute_copy_numbers.filtered_snps
        File solutions = call_absolute_copy_numbers.solutions
        File segfile = call_absolute_copy_numbers.segfile
        File segfile_best = call_absolute_copy_numbers.segfile_best
        File solution_best = call_absolute_copy_numbers.solution_best
        File output_tarball = call_absolute_copy_numbers.output_tarball
        File segments = cn_postprocess.segments
        File arm_cn = cn_postprocess.arm_cn
        File cytoband_cn = cn_postprocess.cytoband_cn
        File metrics = cn_postprocess.metrics
    }
}
