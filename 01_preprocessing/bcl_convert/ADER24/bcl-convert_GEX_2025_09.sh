# This script is for running the bcl convert for GEX on PMACS
bcl_dir="/home/<user>/ADER24/BCL/Sep2025/RNA/CopyComplete.txt+_ds.d8bbb1789c6f415289caaaf15873c4d6/"
out_dir="/home/<user>/ADER24/Fastq/GEX"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_09/bcl-convert_sample_sheet_gex.csv"
mkdir -p $out_dir

# Add bcl-convert to PATH
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force