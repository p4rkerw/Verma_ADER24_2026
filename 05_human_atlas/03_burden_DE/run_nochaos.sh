#!/bin/bash
# Re-run the analyses with flagged chaotic / partial nuclei excluded (CHAOS=exclude; outputs suffixed _nochaos / *_nochaos dirs).
# Order: depth-adjusted enrichment (08) -> disease (09) -> PT_VCAM1 vs PCT (14) -> prevalence + figures (01) -> ratio densities (03);
# RNA dosage (07b) and burden DE (02, MATCH=1) in docker in parallel -> onco/TSG (03), figures (04), cross-species (05).
K=/mnt/h/scratch/kidney_atlas_202; L=$K/burden_de/logs; mkdir -p $L
export RES=results_svd TW=0.75 TWL=1.0 TWG=0.75 TSL=1.25 TSG=1.0 TEST=both CHAOS=exclude SUF=_svd_nochaos
docker rm -f ka99_rna_nochaos ka99_burden_nochaos >/dev/null 2>&1
docker run -d --name ka99_rna_nochaos -e RES -e TW -e TWL -e TWG -e TSL -e TSG -e TEST -e SUF -e CHAOS -v $K:/k p4rkerw/sctools:R4.5.1 Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R >/dev/null
if ls /mnt/s/kidney_atlas_99 >/dev/null 2>&1; then docker run -d --name ka99_burden_nochaos -e MATCH=1 -e CHAOS=exclude -v $K:/k -v /mnt/s:/s -v /mnt/h/scratch/RAID25:/r p4rkerw/sctools:R4.5.1 Rscript /k/burden_de/scripts/02_burden_de.R >/dev/null 2>$L/burden_docker.err; else echo 'NAS down: burden DE (nochaos) not run' > $L/burden_skipped.txt; fi
python3 $K/wavelet/scripts/08_celltype_enrichment.py > $L/08_nochaos.log 2>&1
python3 $K/wavelet/scripts/09_enrichment_by_disease.py > $L/09_nochaos.log 2>&1
python3 $K/wavelet/scripts/14_fig_ptvcam1_vs_pct.py > $L/14_nochaos.log 2>&1
python3 $K/figures/scripts/01_prevalence.py > $L/01_nochaos.log 2>&1
python3 $K/figures/scripts/03_ratio_density.py > $L/03_nochaos.log 2>&1
while docker ps --format '{{.Names}}' | grep -q "ka99_rna_nochaos\|ka99_burden_nochaos"; do sleep 30; done
export RES=results_matched_nochaos
if [ -f $K/burden_de/results_matched_nochaos/de_overall_meta.csv.gz ]; then
python3 $K/burden_de/scripts/03_onco_tsg.py > $L/onco_nochaos.log 2>&1
python3 $K/burden_de/scripts/04_figures.py > $L/fig_nochaos.log 2>&1
python3 $K/burden_de/scripts/05_cross_species.py > $L/xs_nochaos.log 2>&1
fi
echo done > $L/nochaos_done.flag
