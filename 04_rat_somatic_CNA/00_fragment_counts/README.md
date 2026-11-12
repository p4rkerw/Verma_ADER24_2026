Analyze ATAC / DEFND libraries with CHASM algorithm.

# set up container 
```
SCRATCH1=/mnt/h/scratch
docker run -it --rm \
--workdir $HOME \
-v /mnt/h/scratch/ADER24:$HOME/project \
-v /mnt/g/github_repository/ADER24:$HOME/github \
-v /mnt/g/reference:$HOME/reference \
-v $HOME:$HOME \
-v $SCRATCH1:$SCRATCH1 \
-e SCRATCH1="/mnt/h/scratch" \
p4rkerw/sctools:R4.3.2 /bin/bash
```

# set up pipeline script
```
# pipeline_mvi_kidney.sh
function run_step1_count_frags() {
	library_id_sel=$1
	fragment_file=$2
	barcode_csv=$3
	outputdir=$4
	
	Rscript github/chasm/model1_NB/step1_count_frags.R $library_id_sel $fragment_file $barcode_csv $outputdir
}
export -f run_step1_count_frags

function run_step2_aggregate_counts() {
	library_id_sel=$1
	datadir=$2
	feature_count_mat=$3
	cytoband=$4
	
	Rscript github/chasm/model1_NB/step2_aggregateV2_counts.R $library_id_sel $datadir $feature_count_mat $cytoband
}
export -f run_step2_aggregate_counts

function run_step3_model_counts() {
	library_id=$1
	datadir=$2
	feature_counts=$3
	
	Rscript github/chasm/model1_NB/step3_model_counts_mode.R $library_id $datadir $feature_counts
}
export -f run_step3_model_counts

###############################################################################
barcode_csv=project/gex_aggr_prep/step3_anno.csv
outputdir=project/chasm/model1_NB

# prepare jobs
ls project/cellranger/*/outs/fragments.tsv.gz > /tmp/fragment_files.txt

# switch ATAC library to GEX library format
cut -f3 -d'/' /tmp/fragment_files.txt | sed 's/ATAC-.*/RNA/g' > /tmp/library_ids.txt
paste -d " " /tmp/library_ids.txt /tmp/fragment_files.txt > /tmp/run_file.txt
awk -v arg1="$barcode_csv" -v arg2="$outputdir" '{print $0, arg1, arg2}' /tmp/run_file.txt > /tmp/parallel_jobs1.txt

# count all fragment files
# parallel -j1 --dry-run --colsep ' ' run_step1_count_frags :::: /tmp/parallel_jobs1.txt
parallel -j1 --bar --colsep ' ' --bar run_step1_count_frags :::: /tmp/parallel_jobs1.txt

feature_count_mats=(cellx_macs3-aggr_region.rds)
ls $outputdir > /tmp/library_ids.txt
parallel -j1 --bar run_step2_aggregate_counts :::: /tmp/library_ids.txt ::: $outputdir ::: ${feature_count_mats[@]} ::: "chromosome"

feature_counts=(cellx_macs3-aggr_region_5Mb_accessibility_metrics.csv)
parallel -j3 run_step3_model_counts :::: /tmp/library_ids.txt ::: $outputdir ::: ${feature_counts[@]}
```


