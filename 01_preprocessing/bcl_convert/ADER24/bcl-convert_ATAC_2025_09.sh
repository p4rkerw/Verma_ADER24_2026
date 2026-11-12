# This script is for running the bcl convert for ATAC on PMACS
bcl_dir="/home/<user>/ADER24/BCL/Sep2025/ATAC/090825-891-XB-fcA-ATAC_8_0_1-mismatch-predem.log+_ds.f853b5f2c7b24390a33c237fdb912235"
out_dir="/home/<user>/ADER24/Fastq/ATAC"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_09/bcl-convert_sample_sheet_atac.csv"
mkdir -p $out_dir

# Add bcl-convert to PATH
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force