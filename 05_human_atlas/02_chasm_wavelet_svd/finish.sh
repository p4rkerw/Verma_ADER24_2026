#!/bin/bash
# 2026-11-05: remaining kidney_atlas_202 steps after the TL rerun (replaces lanes.sh / rerun_tl.sh / final_rna_rebuild.sh, stopped).
# Thread caps at container start (R-level Sys.setenv came too late for OpenBLAS: load ~110 on 16 cores). Burden DE resumes finished cell types.
K=/mnt/h/scratch/kidney_atlas_202; L=$K/logs; IMG=p4rkerw/sctools:R4.5.1; S() { echo "$(date '+%F %T') $*" >> $L/finish_status.txt; }
M="-e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -v $K:/k -v /mnt/h/scratch/RAID25:/r -v /mnt/h/scratch/kidney_atlas_99:/mnt/h/scratch/kidney_atlas_99:ro -v /mnt/z/KPMP_snATAC_multiome:/mnt/z/KPMP_snATAC_multiome:ro"
RD="-e RES=results_svd -e TW=0.75 -e TWL=1.0 -e TWG=0.75 -e TSL=1.25 -e TSG=1.0 -e TEST=both"
for c in include exclude; do docker run --rm --name ka202_motif_$c --memory 32g -e CHAOS=$c $M $IMG Rscript /k/motif/scripts/02_motif_burden.R > $L/motif_$c.log 2>&1; S "motif burden $c $?"; done
bde() { E=""; for kv in "$@"; do E="$E -e $kv"; done; docker run --rm --name ka202_burden --memory 56g -e RESUME=1 $E $M $IMG Rscript /k/burden_de/scripts/02_burden_de.R > $L/burden_$(echo "$@" | tr ' =' '__').log 2>&1; S "burden DE [$*] $?"; }
bde MATCH=1 CHAOS=include
docker run --rm --name ka202_rna_exclude --memory 56g $RD -e SUF=_svd_nochaos -e CHAOS=exclude $M $IMG Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R > $L/07b_exclude.log 2>&1; S "07b exclude $?"
docker run --rm --name ka202_rna_include2 --memory 56g $RD -e SUF=_svd -e CHAOS=include $M $IMG Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R > $L/07b_include_TLfix.log 2>&1; S "07b include (TL-fixed atlas rna_bins) $?"
bde MATCH=1 CHAOS=exclude
for c in include exclude; do docker run --rm --name ka202_chromde_$c --memory 56g -e CHAOS=$c $M $IMG Rscript /k/burden_de/scripts/06_chrom_celltype_de.R > $L/chromde_$c.log 2>&1; S "chrom DE $c $?"; done
for r in results_matched results_matched_nochaos; do for s in 03_onco_tsg 04_figures 05_cross_species; do RES=$r python3 $K/burden_de/scripts/$s.py > $L/${s}_$r.log 2>&1; S "$s $r $?"; done; done
cd $K/explorer && python3 build_data.py > $L/build_main.log 2>&1 && python3 build_html.py >> $L/build_main.log 2>&1; S "explorer built (main) $?"
bde MATCH=1 CHAOS=include DATASET=atlas99; bde MATCH=1 CHAOS=include DATASET=kpmp_new
S "PT_PROM1 scan: explorer data $(grep -c PT_PROM1 $K/explorer/data.json), tables $(grep -rl PT_PROM1 --include=*.csv $K/figures $K/wavelet/calibration $K/burden_de $K/motif 2>/dev/null | wc -l), svg $(grep -rl PT_PROM1 --include=*.svg $K | wc -l)"
S "finish done"
