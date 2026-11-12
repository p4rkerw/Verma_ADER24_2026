#!/bin/bash
# kidney_atlas_202 stage 1 (2026-11-04): joint events, prevalence, enrichment O/E, disease, PT_VCAM1 vs PCT, fragment distributions,
# chaotic flag; then the same with chaotic nuclei excluded. Same scripts / rules as kidney_atlas_99 (run_svd_downstream.sh + run_nochaos.sh).
K=/mnt/h/scratch/kidney_atlas_202; L=$K/logs; S() { echo "$(date '+%F %T') $*" >> $L/stage1_status.txt; }
while pgrep -f 12b_nb_new.py >/dev/null; do sleep 30; done; S "nb done ($(ls $K/wavelet/nb_cells | wc -l) files)"
docker run --rm --name ka202_ratio --memory 32g -v $K:/k -v /mnt/h/scratch/RAID25:/r -v /mnt/h/scratch/kidney_atlas_99:/mnt/h/scratch/kidney_atlas_99:ro \
  -v /mnt/z/KPMP_snATAC_multiome:/mnt/z/KPMP_snATAC_multiome:ro p4rkerw/sctools:R4.5.1 Rscript /k/wavelet/scripts/10_raw_chrom_ratio.R $(cat $K/data/new_libs.txt) > $L/10_ratio.log 2>&1; S "ratio $?"
python3 $K/burden_de/scripts/01_burden_events.py > $L/01_events.log 2>&1; S "events $?"
export RES=results_svd TW=0.75 TWL=1.0 TWG=0.75 TSL=1.25 TSG=1.0 TEST=both SUF=_svd CHAOS=include
for s in wavelet/scripts/08_celltype_enrichment.py wavelet/scripts/09_enrichment_by_disease.py manuscript_compare/scripts/02_ptvcam1_vs_pct.py wavelet/scripts/14_fig_ptvcam1_vs_pct.py figures/scripts/01_prevalence.py figures/scripts/03_ratio_density.py figures/scripts/04_extreme_ratio_check.py burden_de/scripts/07_flag_chaotic.py; do
  python3 $K/$s > $L/$(basename $s .py)_all.log 2>&1; S "$s $?"; done
export CHAOS=exclude SUF=_svd_nochaos
for s in wavelet/scripts/08_celltype_enrichment.py wavelet/scripts/09_enrichment_by_disease.py wavelet/scripts/14_fig_ptvcam1_vs_pct.py figures/scripts/01_prevalence.py figures/scripts/03_ratio_density.py; do
  python3 $K/$s > $L/$(basename $s .py)_nochaos.log 2>&1; S "$s nochaos $?"; done
S "stage1 done"
