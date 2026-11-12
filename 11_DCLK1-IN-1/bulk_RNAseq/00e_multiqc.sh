#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/00_config.sh"

# One combined report from existing processing summaries; no extra QC runs.
require_tool "$multiqc_bin"
require_file "$manifest"
while IFS=$'\t' read -r sample_id treatment sequencing_run r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    require_file "${fastp_dir}/${sample_id}.json"
    require_file "${star_dir}/${sample_id}/${sample_id}.Log.final.out"
    require_file "${salmon_dir}/${sample_id}/quant.sf"
    [[ -f "${salmon_dir}/${sample_id}/quantification.complete" ]] || {
        echo "Salmon has not completed successfully for ${sample_id}." >&2
        exit 1
    }
done < "$manifest"
require_new "$multiqc_dir"
mkdir -p "$multiqc_dir"
"$multiqc_bin" --version > "${multiqc_dir}/multiqc_version.txt"
"$multiqc_bin" "$fastp_dir" "$star_dir" "$salmon_dir" \
    --outdir "$multiqc_dir" \
    --filename RAID25_preprocessing_multiqc.html \
    --title "RAID25 bulk RNA-seq: fastp, STAR and Salmon" \
    > "${multiqc_dir}/multiqc.log" 2>&1
