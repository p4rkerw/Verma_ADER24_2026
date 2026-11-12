#!/bin/bash
# kidney_atlas_202 stage 2: after the RNA store -> RNA bins (new libs) + LOY RNA; RNA dosage (07b) all + nochaos (after stage 1's chaotic flag).
K=/mnt/h/scratch/kidney_atlas_202; L=$K/logs; S() { echo "$(date '+%F %T') $*" >> $L/stage2_status.txt; }
while docker ps --format '{{.Names}}' | grep -qx ka202_rnastore; do sleep 30; done; S "store: $(tail -1 $L/03_rna_store.log)"
docker run --rm --name ka202_rnabins --memory 32g -v $K:/k -v /mnt/h/scratch/kidney_atlas_99:/mnt/h/scratch/kidney_atlas_99:ro p4rkerw/sctools:R4.5.1 Rscript /k/scripts/04_rna_from_store.R > $L/04_rna_from_store.log 2>&1; S "rna bins + chrY $?"
until grep -q "07_flag_chaotic.py 0" $L/stage1_status.txt 2>/dev/null; do sleep 60; done
M="-v $K:/k -v /mnt/h/scratch/kidney_atlas_99:/mnt/h/scratch/kidney_atlas_99:ro"
docker run --rm --name ka202_rna_svd --memory 40g -e RES=results_svd -e TW=0.75 -e TWL=1.0 -e TWG=0.75 -e TSL=1.25 -e TSG=1.0 -e TEST=both -e SUF=_svd -e CHAOS=include $M p4rkerw/sctools:R4.5.1 Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R > $L/07b_all.log 2>&1; S "07b all $?"
docker run --rm --name ka202_rna_nc --memory 40g -e RES=results_svd -e TW=0.75 -e TWL=1.0 -e TWG=0.75 -e TSL=1.25 -e TSG=1.0 -e TEST=both -e SUF=_svd_nochaos -e CHAOS=exclude $M p4rkerw/sctools:R4.5.1 Rscript /k/wavelet/scripts/07b_rna_dosage_celltype.R > $L/07b_nochaos.log 2>&1; S "07b nochaos $?"
S "stage2 done"
