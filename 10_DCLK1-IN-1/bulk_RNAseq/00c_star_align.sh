#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/00_config.sh"

# 1. Check the index, trimmed mates and output locations.
require_tool "$star_bin"
require_file "$manifest"
require_file "${star_index_dir}/Genome"
require_file "${star_index_dir}/SA"
require_file "${star_index_dir}/SAindex"
[[ -f "${star_index_dir}/index.complete" ]] || {
    echo "STAR index construction has not completed successfully." >&2
    exit 1
}
command -v zcat >/dev/null
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    require_file "${trimmed_dir}/${sample_id}_R1.fastq.gz"
    require_file "${trimmed_dir}/${sample_id}_R2.fastq.gz"
    require_new "${star_dir}/${sample_id}"
done < "$manifest"

# 2. Align one sample at a time, using CPP's two-pass / BySJout settings.
# Unsorted genomic BAM is directly compatible with Salmon 2 genome projection.
# Put STAR temporary files on Linux, so compressed-input FIFOs work under WSL.
mkdir -p "$star_dir" "$star_tmp_root"
"$star_bin" --version > "${star_dir}/STAR_version.txt"
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    echo "STAR: ${sample_id}"
    sample_dir="${star_dir}/${sample_id}"
    mkdir -p "$sample_dir"
    scratch_dir="$(mktemp -d "${star_tmp_root}/RAID25_${sample_id}.XXXXXX")"
    # STAR requires its immediate temporary directory not to exist already.
    "$star_bin" \
        --runMode alignReads \
        --runThreadN "$threads" \
        --runRNGseed "$seed" \
        --genomeDir "$star_index_dir" \
        --readFilesIn "${trimmed_dir}/${sample_id}_R1.fastq.gz" \
                      "${trimmed_dir}/${sample_id}_R2.fastq.gz" \
        --readFilesCommand zcat \
        --twopassMode Basic \
        --outFilterType BySJout \
        --outSAMtype BAM Unsorted \
        --outSAMunmapped Within KeepPairs \
        --outSAMattrRGline "ID:${sample_id}" "SM:${sample_id}" \
                           "PL:ILLUMINA" "PU:${sequencing_run}" \
        --outTmpDir "${scratch_dir}/STARtmp" \
        --outFileNamePrefix "${sample_dir}/${sample_id}." \
        > "${sample_dir}/${sample_id}.run.log" 2>&1
    require_file "${sample_dir}/${sample_id}.Aligned.out.bam"
    touch "${sample_dir}/alignment.complete"
    # STAR normally removes STARtmp after success; retain failure scratch.
    rmdir "$scratch_dir" 2>/dev/null || true
done < "$manifest"
