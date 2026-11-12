#!/usr/bin/env bash
# Shared paths/settings and environment activation; no read processing occurs here.

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="/mnt/v/RAID25"
raw_dir="${project_dir}/raw"
processed_dir="${project_dir}/processed"
manifest="${script_dir}/sample_manifest.tsv"

reference_dir="/path/to/data/RAGE24/reference/GRCr8"
fasta="${reference_dir}/GCF_036323735.1_GRCr8_mt.fna"
gtf="${reference_dir}/GCF_036323735.1_GRCr8_mt.gtf"
star_index_dir="${processed_dir}/reference/STAR_GRCr8_mt_sjdb150"

trimmed_dir="${processed_dir}/trimmed"
fastp_dir="${processed_dir}/fastp_report"
star_dir="${processed_dir}/STAR_alignment"
salmon_dir="${processed_dir}/salmon_quant"
multiqc_dir="${processed_dir}/multiqc"

# One environment for fastp, STAR, Salmon, samtools and MultiQC.
# Created manually using README.md. Override these paths on another host.
conda_base="${RAID25_CONDA_BASE:-/path/to/data/tools/miniforge3}"
preprocess_env="${RAID25_PREPROCESS_ENV:-${conda_base}/envs/raid25_preprocess}"

# Noninteractive scripts need the conda shell hook before activation.
# Mamba-created environments can be activated with conda.
if [[ ! -f "${conda_base}/etc/profile.d/conda.sh" ]]; then
    echo "Conda shell hook missing; check conda_base in 00_config.sh." >&2
    exit 1
fi
if [[ ! -d "${preprocess_env}/conda-meta" ]]; then
    echo "Environment missing: ${preprocess_env}. Follow README.md to create it." >&2
    exit 1
fi
source "${conda_base}/etc/profile.d/conda.sh"
conda activate "$preprocess_env"

fastp_bin="${preprocess_env}/bin/fastp"
star_bin="${preprocess_env}/bin/STAR"
salmon_bin="${preprocess_env}/bin/salmon"
samtools_bin="${preprocess_env}/bin/samtools"
multiqc_bin="${preprocess_env}/bin/multiqc"
# conda activate also sets PATH and environment activation variables for subprocesses.

threads=14
seed=1105
sjdb_overhang=150                     # observed 151-bp reads
star_index_ram=48000000000            # maximum bytes for index generation
star_tmp_root="/tmp"                  # Linux filesystem: STAR creates FIFOs
salmon_library_type="A"               # infer orientation; inspect Salmon report

# Minimal checks: stop clearly rather than overwrite existing output.
require_file() {
    [[ -s "$1" ]] || { echo "Missing or empty input: $1" >&2; exit 1; }
}
require_tool() {
    [[ -x "$1" ]] || { echo "Executable not found: $1. Set up raid25_preprocess as described in README.md." >&2; exit 1; }
}
require_new() {
    [[ ! -e "$1" ]] || {
        echo "Output already exists: $1. Move it aside or choose a new output path." >&2
        exit 1
    }
}
