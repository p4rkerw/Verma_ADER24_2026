#!/bin/bash
# Downstream on NORM=svd calls with the rule chosen from calibration/nb_vs_z_grid.csv and calls_real_vs_null_svd.csv:
#   whole-chrom loss |dev| >= 1.0, gain |dev| >= 0.75, with z test AND NB padj < 0.01 (same direction); sub-chrom loss >= 20 Mb dev <= -1.25;
#   sub-chrom gain >= 50 Mb dev >= 1.0. Then releases the queued rat SVD run.
export RES=results_svd TW=0.75 TWL=1.0 TWG=0.75 TSL=1.25 TSG=1.0 TEST=both SUF=_svd
K=/mnt/h/scratch/kidney_atlas_202
python3 $K/wavelet/scripts/08_celltype_enrichment.py > $K/wavelet/logs/08_svd.log 2>&1
python3 $K/wavelet/scripts/09_enrichment_by_disease.py > $K/wavelet/logs/09_svd.log 2>&1
python3 $K/manuscript_compare/scripts/02_ptvcam1_vs_pct.py > $K/wavelet/logs/02_ptvcam1_svd.log 2>&1
docker rm ka99_rna_svd >/dev/null 2>&1; docker run -d --name ka99_rna_svd -e RES -e TW -e TWL -e TWG -e TSL -e TSG -e TEST -e SUF -v $K:/k p4rkerw/sctools:R4.5.1 Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R >/dev/null
while docker ps --format '{{.Names}}' | grep -q ka99_rna_svd; do sleep 30; done
python3 $K/wavelet/scripts/13_fig_rna_dosage_celltype.py > $K/wavelet/logs/13_svd.log 2>&1
python3 $K/wavelet/scripts/14_fig_ptvcam1_vs_pct.py > $K/wavelet/logs/14_svd.log 2>&1
touch $K/wavelet/logs/human_downstream_done.flag
