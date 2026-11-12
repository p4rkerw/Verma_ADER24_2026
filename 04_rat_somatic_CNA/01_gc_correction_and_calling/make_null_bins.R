# Null input for CHASM calibration: per library, reassign the 5 Mb bins of chr1-20 + chrX to pseudo-chromosomes
# (one fixed shuffle for all cells and libraries; each pseudo-chromosome keeps the real chromosome's bin count).
# A real whole-chromosome CNA is spread thinly across all pseudo-chromosomes; cell- and bin-level technical noise is kept.
# chrY is left as the real chrY (female cells on chrY = second null). Output mirrors step2's *_5Mb_accessibility_metrics.csv
# depth columns, so step3 runs unchanged.
suppressMessages({library(Matrix); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); lib <- args[1]
indir <- file.path("/w/project/chasm/fragment_counts", lib); outdir <- file.path("/w/project/chasm/fragment_counts_null", lib)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
m <- readRDS(file.path(indir, "cellx_macs3-aggr_region.rds"))
seq <- sub("-.*$", "", rownames(m))
lv <- c(paste0("chr", 1:20), "chrX", "chrY")
auto <- which(seq != "chrY")
set.seed(20261013)
pseudo <- seq; ord <- sort(rownames(m)[auto])            # same shuffle in every library (bins sorted by name first)
perm_names <- sample(ord); pseudo[match(perm_names, rownames(m))] <- seq[match(ord, rownames(m))]
d <- sapply(lv, function(ch) Matrix::colSums(m[pseudo == ch, , drop = FALSE]))
out <- data.table(barcode = colnames(m)); out[, paste0(lv, "_depth") := as.data.table(d)]
fwrite(out, file.path(outdir, "cellx_macs3-aggr_region_5Mb_accessibility_metrics.csv"))
fwrite(data.table(bin = rownames(m), chrom = seq, pseudo_chrom = pseudo), file.path(outdir, "bin_to_pseudo.csv"))
cat(lib, ncol(m), "cells; bins kept on own chrom:", sum(pseudo == seq & seq != "chrY"), "/", length(auto), "\n")
