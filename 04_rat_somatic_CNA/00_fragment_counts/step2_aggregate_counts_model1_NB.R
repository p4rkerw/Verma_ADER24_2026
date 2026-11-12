# SCRATCH1=/mnt/h/scratch
# docker run -it --rm \
# --workdir $HOME \
# -v /mnt/h/scratch/RAID25:$HOME/project \
# -v /mnt/z/RAID25:$HOME/RAID25 \
# -v /mnt/z/ADER24:$HOME/ADER24 \
# -v /mnt/g/github_repository/RAID25:$HOME/github \
# -v /mnt/g/reference:$HOME/reference \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# p4rkerw/sctools:R4.3.2 R

suppressMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(here)
  library(tibble)
})

args <- commandArgs(trailingOnly=TRUE)
library_id_sel   <- args[1]
datadir          <- args[2]
feature_count_mat<- args[3]
cytoband_sel     <- args[4]

# library_id_sel <- "ADER24-F021-KYC-LN-01-DEFND-RNA"
# datadir <- "project/chasm/fragment_counts"
# feature_count_mat <- "cellx_macs3-aggr_region.rds"
# cytoband_sel <- "chromosome" 

inputdir  <- here(datadir, library_id_sel)
outputdir <- here(inputdir)

print(library_id_sel)
print(feature_count_mat)

# ==============================================================================
# Load matrix (5 Mb bins x cells)
# ==============================================================================

cellxfeature <- readRDS(here(inputdir, feature_count_mat))
bins.gr <- StringToGRanges(rownames(cellxfeature))

cat("Matrix dimensions (bins x cells):\n")
print(dim(cellxfeature))

# Ensure sparse
if (!inherits(cellxfeature, "dgCMatrix")) {
  cellxfeature <- as(cellxfeature, "dgCMatrix")
}

# ==============================================================================
# Binary accessibility detection (≥1 fragment)
# ==============================================================================

# This remains sparse — no densification
bin_detect <- cellxfeature > 0

total_bins <- nrow(bin_detect)

# ------------------------------------------------------------------------------
# Genome-wide accessibility breadth
# ------------------------------------------------------------------------------

genome_accessibility <- Matrix::colSums(bin_detect) / total_bins

# ==============================================================================
# Chromosome-level accessibility breadth
# ==============================================================================



# ==============================================================================
# (Optional) Chromosome depth — keep separate from accessibility
# ==============================================================================

chr_depth_list <- lapply(chr_levels, function(chr) {
  idx <- which(bin_chr == chr)
  Matrix::colSums(cellxfeature[idx, , drop=FALSE])
})

chr_depth <- do.call(rbind, chr_depth_list)
rownames(chr_depth) <- chr_levels

chr_depth <- t(chr_depth)
colnames(chr_depth) <- paste0(colnames(chr_depth), "_depth")

# ==============================================================================
# Assemble final table
# ==============================================================================

output_df <- data.frame(
  barcode = colnames(cellxfeature),
  genome_accessibility = genome_accessibility
)

output_df <- cbind(output_df, chr_access, chr_depth)

# ==============================================================================
# Write output
# ==============================================================================

outputfile <- paste0(
  tools::file_path_sans_ext(feature_count_mat),
  "_5Mb_accessibility_metrics.csv"
)

fwrite(output_df, here(outputdir, outputfile))

cat("Accessibility metrics written to:\n")
print(here(outputdir, outputfile))
