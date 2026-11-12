input_bam=<input_bam>
output_bam=<output_bam>
num_threads=<num_threads>
adapter=/home/<user>/ADER24/long_read/reference/Kinnex_barcoded_terminal_adapter_indexes.fasta

# Initialize environment
eval "$(micromamba shell hook --shell bash)"
micromamba activate isoseq_all

lima $input_bam $adapter $output_bam --hifi-preset SYMMETRIC-ADAPTERS \
    -j $num_threads \
    --log-level INFO \
    --store-unbarcoded \
    --split-named
