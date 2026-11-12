# Per-cell GC bias from 1 Mb bins and its effect on chromosome-level depth.
# Expected = celltype-specific bin fraction x cell total (chr1-20 + chrX). Per cell: weighted slope of log2((x+0.5)/(e+0.5)) on GC
# across bins of reference chromosomes only (all autosomes except chr10, chr12, chr19, chr20; chrX excluded), weights = e.
# Per cell x chromosome: observed/expected log2 ratio, and the same after removing the cell's GC trend
# (expected scaled by 2^(slope * (GC_bin - mean GC of reference bins))).
suppressPackageStartupMessages({library(Matrix); library(data.table)})
fc <- "/w/project/chasm/fragment_counts"; out <- "/w/project/chasm/bin_qc/results"
gc <- fread(file.path(out, "gc_1Mb.csv"))
test <- c("chr10", "chr12", "chr19", "chr20")
res <- list()
for (lib in list.files(fc)) {
  m <- readRDS(file.path(fc, lib, "cellx_macs3-aggr_1Mb_region.rds"))
  ct <- unique(fread(file.path("/w/project/chasm/model1_calib_real_untrim", lib, "chasm_all_mode.csv"), select = c("barcode", "celltype")))
  ct <- ct[barcode %in% colnames(m)]; ct <- ct[celltype %in% ct[, .N, by = celltype][N >= 30, celltype]]
  seq <- sub("-.*$", "", rownames(m)); st <- as.numeric(sub("^[^-]+-([0-9]+)-.*$", "\\1", rownames(m)))
  keep <- seq %in% c(paste0("chr", 1:20), "chrX")
  m <- m[keep, ct$barcode]; seq <- seq[keep]; bidx <- (st[keep] - 1) %/% 1e6
  g <- gc$gc[match(paste(seq, bidx), paste(gc$chrom, gc$bin_idx))]
  ok_bin <- !is.na(g) & rowSums(m) > 0; m <- m[ok_bin, ]; seq <- seq[ok_bin]; g <- g[ok_bin]
  tot <- colSums(m); okc <- tot > 0; m <- m[, okc]; ct <- ct[okc]; tot <- tot[okc]
  ref <- !(seq %in% c(test, "chrX")); gref <- mean(g[ref]); gcen <- g - gref
  rows <- list()
  for (c in unique(ct$celltype)) {
    j <- which(ct$celltype == c); x <- as.matrix(m[, j, drop = FALSE]); tj <- tot[j]
    f <- rowSums(x) / sum(tj); e <- outer(f, tj)
    lr <- log2((x + 0.5) / (e + 0.5))
    # weighted least squares slope per cell on reference bins
    w <- e[ref, , drop = FALSE]; gr <- gcen[ref]
    sw <- colSums(w); mg <- colSums(w * gr) / sw; ml <- colSums(w * lr[ref, , drop = FALSE]) / sw
    slope <- colSums(w * (gr - rep(mg, each = sum(ref))) * (lr[ref, , drop = FALSE] - rep(ml, each = sum(ref)))) /
             colSums(w * (gr - rep(mg, each = sum(ref)))^2)
    adj <- 2^(outer(gcen, slope))                     # GC-trend multiplier per bin x cell
    ea <- e * adj
    chr_lr <- sapply(unique(seq), function(ch) { i <- seq == ch; log2((colSums(x[i, , drop = FALSE]) + 0.5) / (colSums(e[i, , drop = FALSE]) + 0.5)) })
    chr_lr_adj <- sapply(unique(seq), function(ch) { i <- seq == ch; log2((colSums(x[i, , drop = FALSE]) + 0.5) / (colSums(ea[i, , drop = FALSE]) + 0.5)) })
    if (is.null(dim(chr_lr))) { chr_lr <- matrix(chr_lr, nrow = 1, dimnames = list(NULL, unique(seq))); chr_lr_adj <- matrix(chr_lr_adj, nrow = 1, dimnames = list(NULL, unique(seq))) }
    d <- data.table(library = lib, barcode = colnames(x), celltype = c, total = tj, gc_slope = slope)
    d <- cbind(d, setnames(as.data.table(chr_lr), paste0("lr_", colnames(chr_lr))), setnames(as.data.table(chr_lr_adj), paste0("lradj_", colnames(chr_lr_adj))))
    rows[[c]] <- d
  }
  res[[lib]] <- rbindlist(rows, fill = TRUE); cat(lib, nrow(res[[lib]]), "\n")
}
fwrite(rbindlist(res, fill = TRUE), file.path(out, "cell_gc_bias_1Mb.csv.gz")); cat("done\n")
