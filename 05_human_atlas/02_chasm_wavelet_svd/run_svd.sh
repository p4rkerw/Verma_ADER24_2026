#!/bin/bash
# NORM=svd rerun (02_wavelet_1mb.R -> results_svd/). Args: <stream> <n_streams> <cores> [library list file]
W=/k/wavelet; ST=${1:-0}; NS=${2:-1}; NC=${3:-8}; LF=$4
if [ -n "$LF" ]; then ALL=$(cat $LF); else ALL=$(ls $W/bins_raw/*.mtx.gz | xargs -n1 basename | sed 's/.mtx.gz//'); fi
LIBS=$(echo "$ALL" | awk -v s=$ST -v n=$NS 'NR % n == s')
for lib in $LIBS; do for run in real null; do
  [ -f $W/results_svd/${lib}_${run}_done.txt ] && continue
  NORM=svd Rscript $W/scripts/02_wavelet_1mb.R $lib $run $NC > $W/logs/svd_${lib}_${run}.log 2>&1 \
    && echo "$lib $run ok" >> $W/logs/status_svd.txt || echo "$lib $run FAILED" >> $W/logs/status_svd.txt
done; done
echo "stream $ST done" >> $W/logs/status_svd.txt
