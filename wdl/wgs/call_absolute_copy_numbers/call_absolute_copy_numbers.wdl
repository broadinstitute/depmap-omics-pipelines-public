version 1.0

workflow call_absolute_copy_numbers {
    meta {
        description: "Call absolute copy number alterations in a tumor sample with ABSOLUTE 2, using allelic imbalance, mutation frequencies, and read coverage"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        mutations_file: "TSV or VCF of somatic mutations (contig, pos, ref_count, alt_count); may be gzipped"
        snps_file: "TSV or VCF of germline SNP read counts"
        tumor_coverage_file: "BED of tumor read coverage; may be gzipped (contig, start_pos, end_pos, total_coverage, ...)"
        normal_coverage_file: "optional BED of matched normal read coverage, same format as tumor_coverage_file"
        phasing_file: "optional VCF of phased germline SNPs"
        germline_file: "optional TSV of germline copy number"
        picard_metrics_file: "optional Picard insert-size/alignment metrics TXT"
        ref_files_tarball: "optional .tar.gz of the abs2 reference directory produced by `abs2 download-ref-files`; if omitted, abs2 uses its built-in defaults"
        blacklist_file: "optional three-column BED (chrom, start, end) of regions to subtract from tumor_coverage_file before solving"
        germline_sex: "germline sex keyword: \"xx\", \"xy\", \"female\", \"male\", or \"noxy\"; leave unset for autosomes only. Ignored if germline_file is provided"
        use_unphased_snps: "if true, use homozygous unphased SNPs; abs2 default false"
        phase_density: "rate of phasing errors in events/bp; abs2 default 1e-6"
        segment_density: "rate of CNA events in events/bp; abs2 default 1e-8"
        coverage_bin_cap: "max coverage bins used for parameter estimation; abs2 default 50000"
        max_clusters: "max clusters in segmentation; abs2 default 16"
        max_ploidy: "max allele-specific ploidy searched; abs2 default 6"
        min_mut_read_count: "min reads for a mutation to be used; abs2 default 4"
        mut_sample_count: "MCMC samples for the mutation score; abs2 default 4"
        large_cluster_cutoff: "cluster size in bp treated as large; abs2 default 50000000"
        min_cov_bin_length: "filter coverage bins shorter than this in bp; abs2 default 0"
        outlier_window: "window size for outlier detection; abs2 default unset"
        outlier_consensus: "consensus threshold for outlier detection; abs2 default unset"
        seed: "random seed"
        downsample: "fraction of data to use, for testing; abs2 default 1.0"
        implicit_subclone_std: "implicit subclone standard deviation (not yet implemented); abs2 default 0.0"
        use_highest_mut_band: "if true, use the top mutation band to validate clusters; abs2 default true"
        germline_leak: "if true, account for germline leak into somatic calls"

        # outputs
        filtered_snps: "gzipped TSV of SNPs retained by `abs2 filter-snps`"
        solutions: "gzipped TSV of candidate purity/ploidy solutions"
        segfile: "gzipped TSV of segment-level copy number for all solutions"
        segfile_best: "gzipped TSV of segment-level copy number for the best solution"
        solution_best: "gzipped TSV report of the best purity/ploidy solution with confidence and warnings"
        output_tarball: "gzip-compressed tarball of the full abs2 output directory"
    }

    input {
        String sample_id
        File mutations_file
        File snps_file
        File tumor_coverage_file
        File? normal_coverage_file
        File? phasing_file
        File? germline_file
        File? picard_metrics_file
        File? ref_files_tarball
        File? blacklist_file

        # input section extras
        String? germline_sex
        Boolean? use_unphased_snps

        # solver tuning
        Float? phase_density
        Float? segment_density
        Int? coverage_bin_cap
        Int? max_clusters
        Int? max_ploidy
        Int? min_mut_read_count
        Int? mut_sample_count
        Int? large_cluster_cutoff
        Int? min_cov_bin_length
        Int? outlier_window
        Int? outlier_consensus
        Int? seed
        Float? downsample
        Float? implicit_subclone_std
        Boolean? use_highest_mut_band
        Boolean? germline_leak
    }

    call filter_snps {
        input:
            sample_id = sample_id,
            snps_file = snps_file
    }

    if (defined(blacklist_file)) {
        call filter_coverage {
            input:
                sample_id = sample_id,
                coverage_file = tumor_coverage_file,
                blacklist_file = select_first([blacklist_file])
        }
    }

    call solve_abs2 {
        input:
            sample_id = sample_id,
            mutations_file = mutations_file,
            snps_file = filter_snps.filtered_snps,
            tumor_coverage_file = select_first([
                filter_coverage.filtered_coverage_bed,
                tumor_coverage_file
            ]),
            normal_coverage_file = normal_coverage_file,
            phasing_file = phasing_file,
            germline_file = germline_file,
            picard_metrics_file = picard_metrics_file,
            ref_files_tarball = ref_files_tarball,
            germline_sex = germline_sex,
            use_unphased_snps = use_unphased_snps,
            phase_density = phase_density,
            segment_density = segment_density,
            coverage_bin_cap = coverage_bin_cap,
            max_clusters = max_clusters,
            max_ploidy = max_ploidy,
            min_mut_read_count = min_mut_read_count,
            mut_sample_count = mut_sample_count,
            large_cluster_cutoff = large_cluster_cutoff,
            min_cov_bin_length = min_cov_bin_length,
            outlier_window = outlier_window,
            outlier_consensus = outlier_consensus,
            seed = seed,
            downsample = downsample,
            implicit_subclone_std = implicit_subclone_std,
            use_highest_mut_band = use_highest_mut_band,
            germline_leak = germline_leak
    }

    output {
        File filtered_snps = filter_snps.filtered_snps
        File solutions = solve_abs2.solutions
        File segfile = solve_abs2.segfile
        File segfile_best = solve_abs2.segfile_best
        File solution_best = solve_abs2.solution_best
        File output_tarball = solve_abs2.output_tarball
    }
}

task filter_coverage {
    meta {
        description: "Remove blacklisted regions from a tumor coverage BED with bedtools subtract"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        coverage_file: "BED of tumor read coverage; may be gzipped"
        blacklist_file: "three-column BED (chrom, start, end) of regions to subtract"

        # outputs
        filtered_coverage_bed: "BED of tumor coverage with blacklisted regions removed"
    }

    input {
        String sample_id
        File coverage_file
        File blacklist_file

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/bedtools2"
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 4
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(
        size(coverage_file, "GiB") * 5
        + size(blacklist_file, "GiB")
    ) + 100 + additional_disk_gb

    command <<<
        set -euo pipefail

        tmp_filtered="~{sample_id}.coverage_blacklist_filtered.tmp.bed"

        # coverage_file may or may not be gzipped (`-f` passes plain files through)
        gzip -cdf "~{coverage_file}" > coverage.bed

        bedtools subtract \
            -a coverage.bed \
            -b "~{blacklist_file}" \
            > "$tmp_filtered"

        # add a small pseudocount to exact-zero values in non-coordinate columns
        awk 'BEGIN{OFS="\t"} {
            for (i = 4; i <= 8; i++) {
                if ($i ~ /^-?0+(\.0+)?$/) {
                    $i = "0.0001"
                }
            }
            print
        }' "$tmp_filtered" > "~{sample_id}.coverage_blacklist_filtered.bed"
    >>>

    output {
        File filtered_coverage_bed = "~{sample_id}.coverage_blacklist_filtered.bed"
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

task filter_snps {
    meta {
        description: "Filter germline SNPs with `abs2 filter-snps` before solving"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        snps_file: "TSV or VCF of germline SNP read counts"

        # outputs
        filtered_snps: "gzipped TSV of SNPs retained by `abs2 filter-snps`"
    }

    input {
        String sample_id
        File snps_file

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/absolute2"
        # getzlab/absolute2 @ 57d6d4ccce8607cc725404d0d1e72812c1c8ca5a (2026-11-23)
        String docker_image_hash_or_tag = ":production"
        Int cpu = 1
        Int mem_gb = 4
        Int preemptible = 2
        Int max_retries = 1
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(size(snps_file, "GiB")) + 100 + additional_disk_gb

    command <<<
        set -euo pipefail

        # SNPs file may or may not be gzipped (`-f` passes plain files through)
        gzip -cdf "~{snps_file}" > snps.tsv

        abs2 filter-snps snps.tsv "~{sample_id}.filtered_snps.tsv"

        gzip -f "~{sample_id}.filtered_snps.tsv"
    >>>

    output {
        File filtered_snps = "~{sample_id}.filtered_snps.tsv.gz"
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

task solve_abs2 {
    meta {
        description: "Write an abs2 config.toml and run `abs2 solve` on a single tumor sample"
        allowNestedInputs: true
    }

    parameter_meta {
        # inputs
        sample_id: "ID of this sample"
        mutations_file: "TSV or VCF of somatic mutations (contig, pos, ref_count, alt_count); may be gzipped"
        snps_file: "gzipped TSV of SNPs retained by `abs2 filter-snps`"
        max_n_muts: "optional max number of somatic mutations to use; if set, rows of mutations_file are randomly subsampled to this many"
        tumor_coverage_file: "BED of tumor read coverage; may be gzipped"
        normal_coverage_file: "optional BED of matched normal read coverage"
        phasing_file: "optional VCF of phased germline SNPs"
        germline_file: "optional TSV of germline copy number"
        picard_metrics_file: "optional Picard insert-size/alignment metrics TXT"
        ref_files_tarball: "optional .tar.gz of the abs2 reference directory"
        germline_sex: "germline sex keyword; ignored if germline_file is provided"
        use_unphased_snps: "if true, use homozygous unphased SNPs"
        phase_density: "rate of phasing errors in events/bp"
        segment_density: "rate of CNA events in events/bp"
        coverage_bin_cap: "max coverage bins used for parameter estimation"
        max_clusters: "max clusters in segmentation"
        max_ploidy: "max allele-specific ploidy searched"
        min_mut_read_count: "min reads for a mutation to be used"
        mut_sample_count: "MCMC samples for the mutation score"
        large_cluster_cutoff: "cluster size in bp treated as large"
        min_cov_bin_length: "filter coverage bins shorter than this in bp"
        outlier_window: "window size for outlier detection"
        outlier_consensus: "consensus threshold for outlier detection"
        seed: "random seed"
        downsample: "fraction of data to use, for testing"
        implicit_subclone_std: "implicit subclone standard deviation"
        use_highest_mut_band: "if true, use the top mutation band to validate clusters"
        germline_leak: "if true, account for germline leak into somatic calls"

        # outputs
        solutions: "gzipped TSV of candidate purity/ploidy solutions"
        segfile: "gzipped TSV of segment-level copy number for all solutions"
        segfile_best: "gzipped TSV of segment-level copy number for the best solution"
        solution_best: "gzipped TSV report of the best purity/ploidy solution with confidence and warnings"
        output_tarball: "gzip-compressed tarball of the full abs2 output directory"
    }

    input {
        String sample_id
        File mutations_file
        Int? max_n_muts
        File snps_file
        File tumor_coverage_file
        File? normal_coverage_file
        File? phasing_file
        File? germline_file
        File? picard_metrics_file
        File? ref_files_tarball
        String? germline_sex
        Boolean? use_unphased_snps
        Float? phase_density
        Float? segment_density
        Int? coverage_bin_cap
        Int? max_clusters
        Int? max_ploidy
        Int? min_mut_read_count
        Int? mut_sample_count
        Int? large_cluster_cutoff
        Int? min_cov_bin_length
        Int? outlier_window
        Int? outlier_consensus
        Int? seed
        Float? downsample
        Float? implicit_subclone_std
        Boolean? use_highest_mut_band
        Boolean? germline_leak

        String docker_image = "us-central1-docker.pkg.dev/depmap-omics/terra-images/absolute2"
        # getzlab/absolute2 @ 57d6d4ccce8607cc725404d0d1e72812c1c8ca5a (2026-11-23)
        String docker_image_hash_or_tag = ":production"
        Int cpu = 2
        Int mem_gb = 8
        Int preemptible = 1
        Int max_retries = 0
        Int additional_disk_gb = 0
    }

    Int disk_space = ceil(
        size(mutations_file, "GiB") * 5
        + size(snps_file, "GiB") * 5
        + size(tumor_coverage_file, "GiB") * 5
        + size(normal_coverage_file, "GiB")
        + size(phasing_file, "GiB")
        + size(ref_files_tarball, "GiB") * 3
    ) + 100 + additional_disk_gb

    command <<<
        set -euo pipefail

        # ── 1. Set up directory layout ────────────────────────────────────────
        INPUT_DIR="~{sample_id}_input"
        OUTPUT_DIR="~{sample_id}_output"
        mkdir -p "$INPUT_DIR" "$OUTPUT_DIR"

        # ── 2. Capture optional inputs as bash variables ──────────────────────
        # Each optional is interpolated with default="" so undefined inputs become
        # empty strings. All conditional logic is then handled in bash.
        NORMAL_COV="~{default="" normal_coverage_file}"
        PHASE_FILE="~{default="" phasing_file}"
        GERMLINE_FILE="~{default="" germline_file}"
        PICARD_FILE="~{default="" picard_metrics_file}"
        REF_TARBALL="~{default="" ref_files_tarball}"
        GERMLINE_SEX="~{default="" germline_sex}"
        USE_UNPHASED="~{default="" use_unphased_snps}"

        # ── 3. Localise input files into the input directory ──────────────────
        # mutations_file and tumor_coverage_file may or may not be gzipped
        # (`gzip -cdf` passes plain files through); snps_file is always gzipped.
        # Extract all before abs2 reads them.
        gzip -cdf "~{mutations_file}"      > "$INPUT_DIR/mutations.tsv"
        gzip -cdf "~{snps_file}"           > "$INPUT_DIR/snps.tsv"
        gzip -cdf "~{tumor_coverage_file}" > "$INPUT_DIR/tumor.bed"

        # optionally subsample mutations (random rows, keeping the header line)
        MAX_N_MUTS="~{default="" max_n_muts}"
        if [ -n "$MAX_N_MUTS" ]; then
            M="$INPUT_DIR/mutations.tsv"
            { head -n 1 "$M"; tail -n +2 "$M" | shuf -n "$MAX_N_MUTS"; } > "$M.sub"
            mv "$M.sub" "$M"
        fi

        [ -n "$NORMAL_COV"    ] && cp "$NORMAL_COV"    "$INPUT_DIR/normal.bed"
        if [ -n "$PHASE_FILE" ]; then
            # Decompress and strip each sample column down to just the GT field
            # (e.g. "0|1:0,10:0.917:..." -> "0|1") so abs2 can detect the genotype.
            gunzip -c "$PHASE_FILE" \
                | awk 'BEGIN{OFS="\t"} /^#/{print;next} {for(i=10;i<=NF;i++){split($i,a,":");$i=a[1]} print}' \
                > "$INPUT_DIR/phasing.vcf"
        else
            # Generate a stub VCF with one dummy record so abs2 can detect the
            # genotype column format. The dummy SNP at pos 1 won't match real data.
            # Combined with use_unphased_snps=true and phase_density=1, all SNPs
            # from the read-count file are kept in unphased mode.
            printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\nchr0\t1\t.\tN\tN\t.\t.\t.\tGT\t0|1\n' \
                > "$INPUT_DIR/phasing.vcf"
        fi
        [ -n "$GERMLINE_FILE" ] && cp "$GERMLINE_FILE" "$INPUT_DIR/germline.tsv"
        [ -n "$PICARD_FILE"   ] && cp "$PICARD_FILE"   "$INPUT_DIR/metrics.txt"

        # ── 4. Extract reference files (if provided) ──────────────────────────
        REF_PATH=""
        if [ -n "$REF_TARBALL" ] ; then
            mkdir -p ref_files
            tar -xzf "$REF_TARBALL" -C ref_files
            REF_PATH="$(find ref_files -mindepth 1 -maxdepth 1 -type d | head -n1)"
            if [ -z "$REF_PATH" ]; then
                REF_PATH="ref_files"
            fi
            REF_PATH="$(realpath "$REF_PATH")"
        fi

        # ── 5. Write config.toml ─────────────────────────────────────────────
        CONFIG="$INPUT_DIR/config.toml"
        cat > "$CONFIG" <<'TOML'
        [input]
        mut_path = "mutations.tsv"
        snp_path = "snps.tsv"
        tumor_coverage_path = "tumor.bed"
        TOML

        [ -n "$NORMAL_COV"  ] && echo 'normal_coverage_path = "normal.bed"' >> "$CONFIG"
        echo 'phase_path = "phasing.vcf"' >> "$CONFIG"
        [ -n "$PICARD_FILE" ] && echo 'picard_path = "metrics.txt"'         >> "$CONFIG"

        # germline: TSV file takes precedence over sex keyword
        if [ -n "$GERMLINE_FILE" ]; then
            echo 'germline = "germline.tsv"' >> "$CONFIG"
        elif [ -n "$GERMLINE_SEX" ]; then
            echo "germline = \"$GERMLINE_SEX\"" >> "$CONFIG"
        fi

        [ -n "$USE_UNPHASED" ] && echo "use_unphased_snps = $USE_UNPHASED" >> "$CONFIG"
        # If no real phasing file was given, force unphased mode so SNPs are still used
        if [ -z "$PHASE_FILE" ] && [ -z "$USE_UNPHASED" ]; then
            echo "use_unphased_snps = true" >> "$CONFIG"
        fi
        [ -n "$REF_PATH"     ] && echo "ref_file_path = \"$REF_PATH\""     >> "$CONFIG"

        # ── 5b. Append [solver] section ───────────────────────────────────────
        PHASE_DENSITY="~{default="" phase_density}"
        SEGMENT_DENSITY="~{default="" segment_density}"

        # If no real phasing file was given, default phase_density to 1 (uninformative)
        if [ -z "$PHASE_FILE" ] && [ -z "$PHASE_DENSITY" ]; then
            PHASE_DENSITY="1"
        fi
        COVERAGE_BIN_CAP="~{default="" coverage_bin_cap}"
        MAX_CLUSTERS="~{default="" max_clusters}"
        MAX_PLOIDY="~{default="" max_ploidy}"
        MIN_MUT_READ_COUNT="~{default="" min_mut_read_count}"
        SEED="~{default="" seed}"
        USE_HIGHEST="~{default="" use_highest_mut_band}"
        GERM_LEAK="~{default="" germline_leak}"
        DOWNSAMPLE="~{default="" downsample}"
        IMPL_SUBCLONE="~{default="" implicit_subclone_std}"
        MIN_COV_BIN="~{default="" min_cov_bin_length}"
        MUT_SAMPLES="~{default="" mut_sample_count}"
        LARGE_CLUSTER="~{default="" large_cluster_cutoff}"
        OUTLIER_WINDOW="~{default="" outlier_window}"
        OUTLIER_CONSENSUS="~{default="" outlier_consensus}"

        HAS_SOLVER=false
        for _v in "$PHASE_DENSITY" "$SEGMENT_DENSITY" "$COVERAGE_BIN_CAP" "$MAX_CLUSTERS" \
                  "$MAX_PLOIDY" "$MIN_MUT_READ_COUNT" "$SEED" "$USE_HIGHEST" "$GERM_LEAK" \
                  "$DOWNSAMPLE" "$IMPL_SUBCLONE" "$MIN_COV_BIN" "$MUT_SAMPLES" "$LARGE_CLUSTER" \
                  "$OUTLIER_WINDOW" "$OUTLIER_CONSENSUS" ; do
            [ -n "$_v" ] && HAS_SOLVER=true && break
        done

        if $HAS_SOLVER ; then
            echo '' >> "$CONFIG"
            echo '[solver]' >> "$CONFIG"
            [ -n "$PHASE_DENSITY"      ] && echo "phase_density = $PHASE_DENSITY"           >> "$CONFIG"
            [ -n "$SEGMENT_DENSITY"    ] && echo "segment_density = $SEGMENT_DENSITY"       >> "$CONFIG"
            [ -n "$COVERAGE_BIN_CAP"   ] && echo "coverage_bin_cap = $COVERAGE_BIN_CAP"     >> "$CONFIG"
            [ -n "$MAX_CLUSTERS"       ] && echo "max_clusters = $MAX_CLUSTERS"             >> "$CONFIG"
            [ -n "$MAX_PLOIDY"         ] && echo "max_ploidy = $MAX_PLOIDY"                 >> "$CONFIG"
            [ -n "$MIN_MUT_READ_COUNT" ] && echo "min_mut_read_count = $MIN_MUT_READ_COUNT" >> "$CONFIG"
            [ -n "$SEED"               ] && echo "seed = $SEED"                             >> "$CONFIG"
            [ -n "$USE_HIGHEST"        ] && echo "use_highest_mut_band = $USE_HIGHEST"      >> "$CONFIG"
            [ -n "$GERM_LEAK"          ] && echo "germline_leak = $GERM_LEAK"               >> "$CONFIG"
            [ -n "$DOWNSAMPLE"         ] && echo "downsample = $DOWNSAMPLE"                 >> "$CONFIG"
            [ -n "$IMPL_SUBCLONE"      ] && echo "implicit_subclone_std = $IMPL_SUBCLONE"   >> "$CONFIG"
            [ -n "$MIN_COV_BIN"        ] && echo "min_cov_bin_length = $MIN_COV_BIN"        >> "$CONFIG"
            [ -n "$MUT_SAMPLES"        ] && echo "mut_sample_count = $MUT_SAMPLES"          >> "$CONFIG"
            [ -n "$LARGE_CLUSTER"      ] && echo "large_cluster_cutoff = $LARGE_CLUSTER"    >> "$CONFIG"
            [ -n "$OUTLIER_WINDOW"     ] && echo "outlier_window = $OUTLIER_WINDOW"         >> "$CONFIG"
            [ -n "$OUTLIER_CONSENSUS"  ] && echo "outlier_consensus = $OUTLIER_CONSENSUS"   >> "$CONFIG"
        fi

        echo "Generated config.toml:"
        cat "$CONFIG"

        # ── 6. Run abs2 solve ─────────────────────────────────────────────────
        abs2 solve "$INPUT_DIR" "$OUTPUT_DIR"

        # ── 7. Verify expected outputs exist ─────────────────────────────────
        for f in solutions.tsv segfile.tsv segfile_best.tsv best_solution.tsv ; do
            if [ ! -f "$OUTPUT_DIR/$f" ]; then
                echo "ERROR: expected output file $f not found in $OUTPUT_DIR" >&2
                exit 1
            fi
        done

        # ── 8. Archive the full output directory ──────────────────────────────
        tar -czf "~{sample_id}.abs2_output.tar.gz" --exclude="$OUTPUT_DIR/cache_*" "$OUTPUT_DIR"

        # ── 9. Gzip the TSV outputs (after archiving, so the tarball keeps plain TSVs)
        for f in solutions.tsv segfile.tsv segfile_best.tsv best_solution.tsv ; do
            gzip -f "$OUTPUT_DIR/$f"
            # symlink to a sample-prefixed name (e.g. foo.tsv.gz -> {sample_id}.foo.tsv.gz)
            ln -sf "$OUTPUT_DIR/$f.gz" "~{sample_id}.$f.gz"
        done
    >>>

    output {
        File solutions = "~{sample_id}.solutions.tsv.gz"
        File segfile = "~{sample_id}.segfile.tsv.gz"
        File segfile_best = "~{sample_id}.segfile_best.tsv.gz"
        File solution_best = "~{sample_id}.best_solution.tsv.gz"
        File output_tarball = "~{sample_id}.abs2_output.tar.gz"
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
