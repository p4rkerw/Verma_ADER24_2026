#!/bin/bash
# runs inside p4rkerw/sctools:R4.3.2 with /w/project = /mnt/h/scratch/RAID25, /w/reference = /mnt/g/reference
cd /w; touch /w/.here
S=project/chasm/gc_model/scripts
cat $S/library_ids.txt | xargs -P6 -I{} sh -c "Rscript $S/gc_correct_bins.R {} gc > project/chasm/gc_model/logs/gc_correct_{}.log 2>&1 && echo GC_OK {} || echo GC_FAIL {}"
echo GC_DONE
cat $S/jobs.txt | xargs -P6 -L1 sh -c 'Rscript project/chasm/gc_model/scripts/step3_model_counts_mode_disp.R "$0" "$1" "$2" "$3" "$4" "$5" > project/chasm/gc_model/logs/$3_$0.log 2>&1 && echo OK $3 $0 || echo FAIL $3 $0'
echo ALL_DONE
