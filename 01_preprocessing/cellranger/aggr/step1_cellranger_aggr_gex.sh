# aggregate gex libraries with cellranger
#
# to run locally:
# SCRATCH1=/mnt/h/scratch
# docker run -it --rm \
# --workdir $HOME \
# -v /mnt/z/RAID25:$HOME/project/RAID25 \
# -v /mnt/z/ADER24:$HOME/project/ADER24 \
# -v /mnt/h/scratch/RAID25:$HOME/project \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# p4rkerw/cellranger:8.0.1 /bin/bash

aggrcsv=$(pwd)/project/cellranger_aggr_gex.csv

# change directory
change_directory () {
  cd $1
}

# set up output dir
change_directory project

# aggregate the output
cellranger aggr \
--id=cellranger_aggr_gex \
--csv=$aggrcsv \
--normalize="none" \
--nosecondary 
