#!/bin/bash
# kidney_atlas_202: SVD wavelet (02_wavelet_1mb.R NORM=svd) + whole-chromosome z test (05) for the 103 new KPMP libraries, real and null.
# Atlas libraries are symlinked from kidney_atlas_99/wavelet (already done). Skips finished jobs. Status: logs/status_new.txt
W=/k/wavelet; NC=${1:-10}
for lib in $(cat $W/logs/new_libs.txt); do for run in real null; do
  [ -f $W/results_svd/${lib}_${run}_done.txt ] || { NORM=svd Rscript $W/scripts/02_wavelet_1mb.R $lib $run $NC > $W/logs/svd_${lib}_${run}.log 2>&1 \
      && echo "$lib $run svd ok" >> $W/logs/status_new.txt || echo "$lib $run svd FAILED" >> $W/logs/status_new.txt; }
  [ -f $W/ztest/${lib}_${run}_z.csv.gz ] || { Rscript $W/scripts/05_wholechrom_ztest.R $lib >> $W/logs/z_new.log 2>&1 \
      && echo "$lib $run z ok" >> $W/logs/status_new.txt || echo "$lib $run z FAILED" >> $W/logs/status_new.txt; }
done; done; echo "all done" >> $W/logs/status_new.txt
