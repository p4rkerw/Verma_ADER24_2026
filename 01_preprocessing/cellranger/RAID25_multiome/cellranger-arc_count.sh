sample_id=<sample_id>

cellranger_arc=/home/<user>/tools/cellranger-arc/cellranger-arc-2.1.0/cellranger-arc
reference=/home/<user>/wilson_lab/reference/GRCr8/GRCr8_mt_cellrangerarc
lib_csv=/home/<user>/RAID25/cellranger_arc/library_csv/library_${sample_id}.csv
output_dir=/home/<user>/RAID25/cellranger_arc

cd ${output_dir}

${cellranger_arc} count \
    --id=${sample_id} \
    --reference=${reference} \
    --libraries=${lib_csv} \
    --create-bam=true