#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/00_config.sh"

# 1. Check all sample inputs and outputs before processing any sample.
require_tool "$fastp_bin"
# Record the installed version without enforcing the previous fastp pin.
fastp_version="$("$fastp_bin" --version 2>&1)"
require_file "$manifest"
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    require_file "${raw_dir}/${r1}"
    require_file "${raw_dir}/${r2}"
    require_new "${trimmed_dir}/${sample_id}_R1.fastq.gz"
    require_new "${trimmed_dir}/${sample_id}_R2.fastq.gz"
    require_new "${fastp_dir}/${sample_id}.html"
    require_new "${fastp_dir}/${sample_id}.json"
    require_new "${fastp_dir}/${sample_id}.log"
done < "$manifest"

# 2. CPP filtering parameters; its implicit defaults are explicit below.
# Difference from CPP: no fixed R1/R2 adapter sequences are supplied because
# the RAID25 library adapters have not been confirmed. Auto-detection is retained.
mkdir -p "$trimmed_dir" "$fastp_dir"
printf '%s\n' "$fastp_version" > "${fastp_dir}/fastp_version.txt"
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    echo "fastp: ${sample_id}"
    "$fastp_bin" \
        --in1 "${raw_dir}/${r1}" \
        --in2 "${raw_dir}/${r2}" \
        --out1 "${trimmed_dir}/${sample_id}_R1.fastq.gz" \
        --out2 "${trimmed_dir}/${sample_id}_R2.fastq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --qualified_quality_phred 15 \
        --unqualified_percent_limit 40 \
        --n_base_limit 5 \
        --length_required 15 \
        --html "${fastp_dir}/${sample_id}.html" \
        --json "${fastp_dir}/${sample_id}.json" \
        --report_title "RAID25 ${sample_id}" \
        --thread "$threads" \
        --dont_overwrite \
        > "${fastp_dir}/${sample_id}.log" 2>&1
done < "$manifest"
