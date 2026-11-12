#!/bin/bash
# kidney_atlas_202 stages 3-4 (queued after stage 2; one heavy job at a time).
# 3: chromVAR on the new libraries (atlas outputs symlinked) + joint LOY (01 model, 03 RNA + association).
# 4: burden DE (MATCH=1) all / chaotic excluded / atlas-only / new-only; onco-TSG, figures, cross-species; chromosome x cell type DE all /
#    excluded; motif-burden association both; explorer data + html.
K=/mnt/h/scratch/kidney_atlas_202; L=$K/logs; S() { echo "$(date '+%F %T') $*" >> $L/stage34_status.txt; }
IMG=p4rkerw/sctools:R4.5.1; M="-v $K:/k -v /mnt/h/scratch/RAID25:/r -v /mnt/h/scratch/kidney_atlas_99:/mnt/h/scratch/kidney_atlas_99:ro"
until grep -q "stage2 done" $L/stage2_status.txt 2>/dev/null && grep -q "stage1 done" $L/stage1_status.txt 2>/dev/null; do sleep 60; done
docker run --rm --name ka202_pk2rds --memory 24g $M $IMG Rscript /k/scripts/05_peaks_to_rds.R > $L/05_peaks_to_rds.log 2>&1; S "peaks->rds $?"
docker run --rm --name ka202_chromvar --memory 48g -e NC=4 $M $IMG Rscript /k/motif/scripts/01_chromvar.R > $L/chromvar.log 2>&1; S "chromvar $? ($(ls $K/motif/chromvar/*_z.rds | wc -l) libs)"
python3 $K/loy/scripts/01_loy_model.py > $L/loy01.log 2>&1; S "loy01 $?"
python3 $K/loy/scripts/03_rna_and_assoc.py > $L/loy03.log 2>&1; S "loy03 $?"
for v in "MATCH=1 CHAOS=include" "MATCH=1 CHAOS=exclude" "MATCH=1 CHAOS=include DATASET=atlas99" "MATCH=1 CHAOS=include DATASET=kpmp_new"; do
  E=""; for kv in $v; do E="$E -e $kv"; done
  docker run --rm --name ka202_burden --memory 64g $E $M $IMG Rscript /k/burden_de/scripts/02_burden_de.R > $L/burden_$(echo $v | tr ' =' '__').log 2>&1; S "burden DE [$v] $?"
done
for r in results_matched results_matched_nochaos; do for s in 03_onco_tsg 04_figures 05_cross_species; do RES=$r python3 $K/burden_de/scripts/$s.py > $L/${s}_$r.log 2>&1; S "$s $r $?"; done; done
for c in include exclude; do docker run --rm --name ka202_chromde --memory 64g -e CHAOS=$c $M $IMG Rscript /k/burden_de/scripts/06_chrom_celltype_de.R > $L/chromde_$c.log 2>&1; S "chrom DE $c $?"; done
for c in include exclude; do docker run --rm --name ka202_motif --memory 48g -e CHAOS=$c $M $IMG Rscript /k/motif/scripts/02_motif_burden.R > $L/motif_$c.log 2>&1; S "motif burden $c $?"; done
S "stage34 done"
