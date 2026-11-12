#!/bin/bash
# kidney_atlas_99 wavelet run. Mounts: /k = /mnt/h/scratch/kidney_atlas_202, /r = /mnt/h/scratch/RAID25 (CHASM-main, Rlib_extra).
#   docker run -d --name ka99_wavelet_<n> -v /mnt/h/scratch/kidney_atlas_202:/k -v /mnt/h/scratch/RAID25:/r p4rkerw/sctools:R4.5.1 \
#     bash /k/wavelet/scripts/run_all.sh <stream> <n_streams> <cores>
# Libraries are split into streams (every n-th library) so two containers can run in parallel; skips finished jobs.
W=/k/wavelet; ST=${1:-0}; NS=${2:-1}; NC=${3:-12}
LIBS=$(ls $W/bins_raw/*.mtx.gz | xargs -n1 basename | sed 's/.mtx.gz//' | awk -v s=$ST -v n=$NS 'NR % n == s')
for lib in $LIBS; do
  [ -f $W/bins/${lib}_null.rds ] || Rscript $W/scripts/01_gc_bins_1mb.R $lib >> $W/logs/01_bins_s${ST}.log 2>&1
  for run in real null; do
    [ -f $W/results/${lib}_${run}_done.txt ] && continue
    Rscript $W/scripts/02_wavelet_1mb.R $lib $run $NC > $W/logs/${lib}_${run}.log 2>&1 \
      && echo "$lib $run ok" >> $W/logs/status.txt || echo "$lib $run FAILED" >> $W/logs/status.txt
  done
done
echo "stream $ST done" >> $W/logs/status.txt
