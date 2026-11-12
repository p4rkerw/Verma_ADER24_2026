# SCRATCH1=/mnt/g/scratch
# docker run -it --rm \
# --workdir $HOME \
# -v /mnt/s:$HOME/data \
# -v /mnt/g/reference:$HOME/reference \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/c/scratch" \
# -v /mnt/c/scratch:$HOME/scratch \
# p4rkerw/sctools:R4.3.2 R

suppressMessages ({
library(Seurat)
library(Signac)
library(GenomicRanges)
library(plyranges)
library(dplyr)
library(tidyr)
library(data.table)
library(ggplot2)
library(here)
library(tibble)
})

args <- commandArgs(trailingOnly=TRUE)
library_id_sel <- args[1]
datadir <- args[2]
feature_count_mat <- args[3]
cytoband_sel <- args[4]

# library_id_sel <- "ADER24-F021-KYC-LN-01-DEFND-RNA"
# datadir <- "project/chasm/model1_NB"
# feature_count_mat <- "cellx_macs3-aggr_region.rds"
# cytoband_sel <- "chromosome" 

inputdir <- here(datadir, library_id_sel)
outputdir <- here(inputdir)
refdir <- here("reference")

print(library_id_sel)
print(feature_count_mat)
print(cytoband_sel)

# ==============================================================================
# Read data
# ==============================================================================
# read in cellxfeature mat
cellxfeature <- readRDS(here(inputdir, feature_count_mat))
features.gr <- cellxfeature@Dimnames[[1]] %>% StringToGRanges

# # remove features on nonstandard chromosomes and in genomic blacklist regions
# # cellranger includes these features by default and they will not be filtered out in prior steps
# features_subset.gr <- keepStandardChromosomes(features.gr, pruning.mode = "coarse")
features_subset.df <- features.gr %>% as.data.frame 

# # ==============================================================================
# # Calculate read depth
# # ==============================================================================
# # subset cellxfeature matrix if there are non-standard contigs
# cellxfeature <- cellxfeature[features.gr %in% features_subset.gr, ]

# # set sparse matrix identifier to be chrom to prepare for summing up read depth
cellxfeature@Dimnames[[1]] <- features_subset.df$seqnames 

print('dim of cellxfeature')
print(dim(cellxfeature))
# sum read depth by cell and cytoband
sum_depth <- aggregate(cellxfeature, 
                       by=list(rownames(cellxfeature)), 
                       FUN=sum)
rm(cellxfeature)

# reformat
sum_depth <- t(sum_depth)

# assign cytoband to column name
colnames(sum_depth) <- sum_depth[1, ]

# remove grouping variable in first row
sum_depth <- as.data.frame(sum_depth[-c(1), ])

# identify any cytobands with zero counts across cells and assign them a value of zero in final matrix
# eg. chr13p, chr14p, chr15p, chrM
cytobands <- unique(seqnames(features.gr))
regions <- colnames(sum_depth)
missing_regions <- !(cytobands %in% regions)
sum_depth[, missing_regions] <- 0
sum_depth <- sum_depth[, cytobands]

outputfile <- paste0(tools::file_path_sans_ext(feature_count_mat), "_", cytoband_sel, ".csv")
sum_depth <- sum_depth %>% tibble::rownames_to_column(var = "barcode")
fwrite(sum_depth, here(outputdir, outputfile))
