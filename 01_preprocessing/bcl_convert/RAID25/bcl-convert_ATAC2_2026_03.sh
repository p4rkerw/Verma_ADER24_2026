# This script is for running the bcl convert for ATAC, lane 1, on PMACS
bcl_dir="/home/<user>/RAID25/BCL/bcl_deliver_24182-12_032226-891-XB-fcB_L1-2/"
out_dir="/home/<user>/RAID25/Fastq/ATAC"
sample_sheet="/home/<user>/RAID25/sample_sheets/bcl-convert_sample_sheet_atac2.csv"
mkdir -p $out_dir

# Add bcl-convert to PATH
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force