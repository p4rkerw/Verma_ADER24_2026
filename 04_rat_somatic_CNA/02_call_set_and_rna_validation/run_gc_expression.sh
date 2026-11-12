#!/bin/bash
# RNA consequences for the GC-corrected CHASM models (runs in p4rkerw/sctools:R4.5.1, /work = /mnt/h/scratch/RAID25)
S=/work/chasm/cna_analysis/v1_gex/scripts; L=/work/chasm/cna_analysis/v1_gex
for M in model1_gc_untrim model1_gc_untrim_chromdisp; do
  CNA_FILE=cna_states_$M.csv.gz VERSION=$M Rscript $S/04_pooled_library.R > $L/04_pooled_$M.log 2>&1 && echo OK04 $M || echo FAIL04 $M
done
CNA_FILE=cna_states_model1_gc_untrim.csv.gz RES_DIR=results_gc_untrim Rscript $S/03_cna_expression_untrim.R > $L/03_cna_expression_gc_untrim.log 2>&1 && echo OK03 gc || echo FAIL03 gc
CNA_FILE=cna_states_model1_gc_untrim_chromdisp.csv.gz RES_DIR=results_gc_chromdisp_untrim Rscript $S/03_cna_expression_untrim.R > $L/03_cna_expression_gc_chromdisp.log 2>&1 && echo OK03 gc_chromdisp || echo FAIL03 gc_chromdisp
echo EXPR_DONE
