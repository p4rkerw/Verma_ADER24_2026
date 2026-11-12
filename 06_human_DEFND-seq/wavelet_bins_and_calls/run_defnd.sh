#!/bin/bash
# Human DEFND-seq: atlas pipeline steps 1, 2 (NORM=svd, real + null), 5 (z test), 11 (chromosome counts). Mounts /k = human_defnd, /r = RAID25.
W=/k/wavelet
for lib in HK2794-KYC-LN-01 HK3041-KYC-LN-01; do
  Rscript $W/scripts/01_gc_bins_1mb.R $lib > $W/logs/01_$lib.log 2>&1 || { echo "01 $lib FAILED"; exit 1; }
  for run in real null; do NORM=svd Rscript $W/scripts/02_wavelet_1mb.R $lib $run 12 > $W/logs/02_${lib}_$run.log 2>&1 || { echo "02 $lib $run FAILED"; exit 1; }; done
done
Rscript $W/scripts/05_wholechrom_ztest.R > $W/logs/05.log 2>&1 && W=$W Rscript $W/scripts/11_chrom_counts.R > $W/logs/11.log 2>&1 && echo ALL_DONE
