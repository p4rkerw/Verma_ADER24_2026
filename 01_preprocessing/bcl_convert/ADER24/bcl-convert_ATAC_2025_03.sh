# This script is for running the bcl convert for ATAC on PMACS
bcl_dir="/home/<user>/ADER24/bcl/March2025/"
out_dir="/home/<user>/ADER24/Fastq_ADER24/ATAC"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_03/bcl-convert_sample_sheet_atac.csv"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force