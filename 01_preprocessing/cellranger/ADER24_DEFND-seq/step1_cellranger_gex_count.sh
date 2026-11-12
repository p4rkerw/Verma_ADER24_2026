# step1_cellranger_gex_count.sh
# assign library_id
library_id=<library_id>
# library_id=ADER24-M351-KYC-LN-01-DEFND-RNA-22NKHLLT4
sample_id=<sample_id>
# sample_id=ADER24-F021-KYC-LN-01

# create path variables
cellranger=$HOME/tools/cellranger/cellranger-9.0.1/cellranger
outputdir=$HOME/ADER24/cellranger
fastq=$HOME/ADER24/Fastq_ADER24/$sample_id
reference=/project/parkercwlab/reference/GRCr8/GRCr8_mt_cellranger

# change directory
change_directory () {
  cd $1
}

# set up output dir
mkdir -p $outputdir
change_directory $outputdir

# count the fastq files
${cellranger} count \
--sample=$library_id \
--id=$library_id \
--transcriptome=$reference \
--fastqs="$fastq" \
--localcores=32 \
--localmem=300 \
--chemistry=ARC-v1 \
--create-bam true
