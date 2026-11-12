aggr_dir=/home/<user>/RAID25/cellranger_arc_aggr/
reference=/home/<user>/wilson_lab/reference/GRCr8/GRCr8_mt_cellrangerarc

cd $aggr_dir

cellranger-arc aggr \
    --id=RAID25_cellranger_arc_aggr \
    --reference=$reference \
    --csv=$aggr_dir/library_aggregation.csv \
    --normalize=none \
    --localcores=20 \
    --localmem=256