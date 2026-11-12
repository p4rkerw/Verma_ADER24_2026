#!/usr/bin/env bash
set -euo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/00_config.sh"

# Build once from the full rat GRCr8 + mitochondrial FASTA and GTF.
require_tool "$star_bin"
require_file "$fasta"
require_file "$gtf"
require_new "$star_index_dir"
mkdir -p "$star_index_dir"
"$star_bin" --version > "${star_index_dir}/STAR_version.txt"

"$star_bin" \
    --runMode genomeGenerate \
    --runThreadN "$threads" \
    --runRNGseed "$seed" \
    --genomeDir "$star_index_dir" \
    --genomeFastaFiles "$fasta" \
    --sjdbGTFfile "$gtf" \
    --sjdbOverhang "$sjdb_overhang" \
    --limitGenomeGenerateRAM "$star_index_ram" \
    --outFileNamePrefix "${star_index_dir}/" \
    > "${star_index_dir}/build.log" 2>&1

require_file "${star_index_dir}/Genome"
require_file "${star_index_dir}/SA"
require_file "${star_index_dir}/SAindex"
touch "${star_index_dir}/index.complete"
echo "STAR index ready: ${star_index_dir}"
