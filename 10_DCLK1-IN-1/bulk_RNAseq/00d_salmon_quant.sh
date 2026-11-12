#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/00_config.sh"

# 1. Check that the selected Salmon supports genome-alignment mode, as in CPP.
# Do not feed this genomic BAM to Salmon 1's transcriptome-alignment mode.
require_tool "$salmon_bin"
require_file "$manifest"
require_file "$fasta"
require_file "$gtf"
salmon_help="$("$salmon_bin" quant --help)"
if [[ "$salmon_help" != *"--annotation"* || "$salmon_help" != *"--genome"* ]]; then
    echo "This script requires Salmon with --annotation and --genome support." >&2
    exit 1
fi
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    require_file "${star_dir}/${sample_id}/${sample_id}.Aligned.out.bam"
    [[ -f "${star_dir}/${sample_id}/alignment.complete" ]] || {
        echo "STAR has not completed successfully for ${sample_id}." >&2
        exit 1
    }
    require_new "${salmon_dir}/${sample_id}"
done < "$manifest"

# 2. Quantify transcripts; retain quant.sf for length-aware tximport in R.
# STAR BAM Unsorted keeps fragment records together, avoiding a collated copy.
mkdir -p "$salmon_dir"
"$salmon_bin" --version > "${salmon_dir}/salmon_version.txt"
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    echo "Salmon: ${sample_id}"
    sample_dir="${salmon_dir}/${sample_id}"
    mkdir -p "$sample_dir"
    "$salmon_bin" quant \
        -a "${star_dir}/${sample_id}/${sample_id}.Aligned.out.bam" \
        --annotation "$gtf" \
        --genome "$fasta" \
        -l "$salmon_library_type" \
        -p "$threads" \
        --seqBias \
        --gcBias \
        -o "$sample_dir" \
        > "${sample_dir}/run.log" 2>&1
    require_file "${sample_dir}/quant.sf"
    touch "${sample_dir}/quantification.complete"
done < "$manifest"
