# Per-cell 1 Mb bin coverage by chromosome: ADER24 DEFND-seq (genomic DNA) vs RAID25 multiome (ATAC).
# Cells = annotated cells in gex_aggr_prep/step2_anno_40.csv (ADER24 ATAC barcodes converted to GEX via barcode_conversion_10Xmultiome.csv).
# For each cell and chromosome: fraction of that chromosome's 1 Mb bins with >= 1 fragment (observed), and the same after
# binomial thinning of every cell to D fragments (cells with fewer are dropped) so the two assays are depth-matched.
# Output: chasm/bin_qc/coverage/bin_coverage_by_chrom.csv (per library x chromosome), bin_coverage_cells.csv.gz (per cell totals)
suppressMessages({ library(Matrix); library(data.table) })
set.seed(1); D <- 5000
meta <- fread("/work/gex_aggr_prep/step2_anno_40.csv")
conv <- fread("/work/barcode_conversion_10Xmultiome.csv")
F <- "/work/chasm/fragment_counts"; out <- list(); cells_out <- list()
for (lib in list.files(F)) {
  m <- readRDS(file.path(F, lib, "cellx_macs3-aggr_1Mb_region.rds"))
  ml <- meta[startsWith(library_id, lib)]
  if (startsWith(lib, "ADER24")) {
    gex <- sub("-\\d+$", "", ml$barcode); atac <- paste0(conv$ATAC_bc[match(gex, conv$GEX_bc)], "-1"); keep <- intersect(colnames(m), atac)
  } else keep <- intersect(colnames(m), paste0(sub("-\\d+$", "", ml$barcode), "-1"))   # aggr gem suffix -> per-library -1
  m <- m[, keep, drop = FALSE]
  chrom <- sub("-.*", "", rownames(m)); chrom <- factor(chrom, levels = unique(chrom))
  tot <- colSums(m)
  # observed coverage
  nz <- m; nz@x[] <- 1
  covered <- as.matrix(rowsum(as.matrix(nz), as.character(chrom)))          # chrom x cell, # bins covered
  nb <- as.numeric(table(as.character(chrom))[rownames(covered)])
  obs <- rowMeans(covered / nb)
  # depth-matched (thin each cell to D fragments)
  ok <- which(tot >= D); mm <- m[, ok, drop = FALSE]; p <- D / tot[ok]
  mm@x <- as.numeric(rbinom(length(mm@x), size = as.integer(mm@x), prob = rep(p, diff(mm@p))))
  mm <- drop0(mm); mm@x[] <- 1
  cov2 <- as.matrix(rowsum(as.matrix(mm), as.character(chrom)))
  dm <- rowMeans(cov2 / nb)
  study <- sub("-.*", "", lib)
  out[[lib]] <- data.table(study = study, assay = ifelse(study == "ADER24", "DEFND-seq", "Multiome ATAC"), library = lib,
                           chrom = rownames(covered), n_bins = nb, n_cells = ncol(m), median_frags = median(tot),
                           frac_bins_covered = obs, n_cells_depthmatched = length(ok), frac_bins_covered_at_5000 = dm)
  cells_out[[lib]] <- data.table(library = lib, barcode = colnames(m), fragments = tot)
  cat(lib, ncol(m), "cells, median", median(tot), "\n")
}
fwrite(rbindlist(out), "/work/chasm/bin_qc/coverage/bin_coverage_by_chrom.csv")
fwrite(rbindlist(cells_out), "/work/chasm/bin_qc/coverage/bin_coverage_cells.csv.gz")
