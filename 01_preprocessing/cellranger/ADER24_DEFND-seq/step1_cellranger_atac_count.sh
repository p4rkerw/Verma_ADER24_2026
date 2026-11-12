# step1_cellranger_atac_count.sh
# assign library_id
library_id=<library_id>
# library_id=ADER24-F091-KYC-LN-01-DEFND-ATAC-22NKHLLT4
sample_id=<sample_id>
# sample_id=ADER24-F091-KYC-LN-01

# create path variables
cellranger_atac=$HOME/tools/cellranger-atac/cellranger-atac-2.2.0/cellranger-atac
outputdir=$HOME/ADER24/cellranger
fastq=$HOME/ADER24/Fastq_ADER24/$sample_id
reference=/project/parkercwlab/reference/GRCr8/GRCr8_mt_cellrangerarc

# change directory
change_directory () {
  cd $1
}

# set up output dir
mkdir -p $outputdir
change_directory $outputdir

# count the fastq files
# By default, cellranger-atac uses all available cores and 90% of available memory.
# localcores and localmem specify resource usage upper bounds.
${cellranger_atac} count \
--sample=$library_id \
--id=$library_id \
--reference=$reference \
--fastqs="$fastq" \
--localcores=32 \
--localmem=300 \
--chemistry=ARC-v1
