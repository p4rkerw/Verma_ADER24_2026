# Step 1 (human adaptation of RAID25 chasm/model_wavelet_1mb_gc/scripts/01_gc_bins_1mb.R): GC-corrected 1 Mb bin matrices
# (real + matched shuffled-bin null) for the CHASM wavelet model, kidney_atlas_99.
# Input: bins_raw/<lib>.mtx.gz (1 Mb bins x annotated cells; Tn5 insertion counts summed from snapATAC2 10 kb tiles),
#   bins_raw/<lib>_celltype.txt (filtered_annotations labels), bins_1mb.csv (GC from GRCh38 primary assembly).
# Bins kept (same set in every library): chr1-22 + chrX, N fraction < 0.5, pooled count across all 99 libraries
#   >= 20% of the median bin (drops centromere / gap / unmappable bins); then arms with < 8 kept bins are dropped
#   (acrocentric p arms). Bin names in CHASM package format chrN_start_end_arm (arm from GRCh38 centromere midpoints).
# GC correction identical to the rat workflow: per cell, per target chromosome, leave-one-chromosome-out LOESS of
#   log2((O+1)/(E+1)) on 20 GC strata (E = cell total x same-library celltype bin share; celltypes < 30 cells use the
#   library profile), centred, factor clipped to [1/4, 4]; each bin divided by its own factor.
# Null: one fixed permutation (seed 20261013, same in every library) of the bin positions of the corrected matrix.
# Outputs: bins/<lib>_real.rds, bins/<lib>_null.rds (dense bins x cells, rownames = bin, colnames = barcode)
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
args <- commandArgs(trailingOnly = TRUE); lib <- args[1]
W <- "/k/wavelet"; OUT <- file.path(W, "bins"); K_PSEUDO <- 1; N_STRATA <- 20; N_NEIGH <- 10
CEN <- c(chr1 = 123.4, chr2 = 93.9, chr3 = 90.9, chr4 = 50.0, chr5 = 48.8, chr6 = 59.8, chr7 = 60.1, chr8 = 45.2, chr9 = 43.0,
         chr10 = 39.8, chr11 = 53.4, chr12 = 35.5, chr13 = 17.7, chr14 = 17.2, chr15 = 19.0, chr16 = 36.8, chr17 = 25.1,
         chr18 = 18.5, chr19 = 26.2, chr20 = 28.1, chr21 = 12.0, chr22 = 15.0, chrX = 60.6) * 1e6   # GRCh38 centromere midpoints
gcb <- fread(file.path(W, "bins_1mb.csv"))
gcb[, arm := ifelse((start + end) / 2 < CEN[chrom], "p", "q")]
gcb[, keep := n_frac < 0.5 & !is.na(gc) & pooled_count >= 0.2 * median(pooled_count)]
gcb[keep == TRUE, n_arm := .N, by = .(chrom, arm)]; gcb[is.na(n_arm), n_arm := 0L]
gcb[, keep := keep & n_arm >= 8]
gcb[, pkg_bin := paste(chrom, start, end, arm, sep = "_")]
m <- readMM(file.path(W, "bins_raw", paste0(lib, ".mtx.gz"))); m <- as(m, "CsparseMatrix")
colnames(m) <- readLines(file.path(W, "bins_raw", paste0(lib, "_cells.txt"))); rownames(m) <- gcb$bin
m <- m[gcb$keep, , drop = FALSE]; g <- gcb[keep == TRUE]; rownames(m) <- g$pkg_bin
cell_ct <- readLines(file.path(W, "bins_raw", paste0(lib, "_celltype.txt")))
big <- names(which(table(cell_ct) >= 30)); cell_ct[!cell_ct %in% big] <- ".library"
allch <- c(paste0("chr", 1:22), "chrX"); chrom <- g$chrom
tot <- colSums(m)
prof_cols <- unique(cell_ct)
Fb <- sapply(prof_cols, function(k) { j <- if (k == ".library") seq_len(ncol(m)) else which(cell_ct == k)
  r <- Matrix::rowSums(m[, j, drop = FALSE]); r / sum(r) })
covar <- g$gc
brk <- quantile(covar, seq(0, 1, length.out = N_STRATA + 1)); brk[1] <- -Inf; brk[N_STRATA + 1] <- Inf
s <- as.integer(cut(covar, brk))
gs <- as.numeric(tapply(covar, s, median)); gs <- (gs - min(gs)) / (max(gs) - min(gs))
ci <- match(chrom, allch); grp <- (ci - 1) * N_STRATA + s
A <- sparseMatrix(i = seq_along(grp), j = grp, x = 1, dims = c(nrow(m), length(allch) * N_STRATA))
O <- as.matrix(t(A) %*% m); Fg <- as.matrix(t(A) %*% Fb)
E <- Fg[, match(cell_ct, prof_cols), drop = FALSE] * rep(tot, each = nrow(Fg))
arr <- function(M) array(M, dim = c(N_STRATA, length(allch), ncol(M)))
Oa <- arr(O); Ea <- arr(E)
Oall <- apply(Oa, c(1, 3), sum); Eall <- apply(Ea, c(1, 3), sum)
Kmat <- t(sapply(seq_len(N_STRATA), function(i) { d <- abs(gs - gs[i]); h <- sort(d)[N_NEIGH] * 1.0001; pmax(0, 1 - (d / h)^3)^3 }))
loess_fit <- function(Os, Es) {
  y <- log2((Os + K_PSEUDO) / (Es + K_PSEUDO)); fit <- matrix(0, N_STRATA, ncol(Os))
  for (i in seq_len(N_STRATA)) {
    w <- Kmat[i, ] * Es; x <- gs - gs[i]
    S0 <- colSums(w); S1 <- colSums(w * x); S2 <- colSums(w * x^2); T0 <- colSums(w * y); T1 <- colSums(w * x * y)
    den <- S0 * S2 - S1^2; f <- (S2 * T0 - S1 * T1) / den; f[!is.finite(f)] <- 0; fit[i, ] <- f
  }
  wref <- sweep(Eall, 2, pmax(colSums(Eall), 1e-9), "/")
  fit <- sweep(fit, 2, colSums(wref * fit), "-")
  pmin(pmax(fit, -2), 2)
}
fac <- array(1, dim = dim(Oa))
for (k in seq_along(allch)) fac[, k, ] <- 2^loess_fit(Oall - Oa[, k, ], Eall - Ea[, k, ])
facg <- matrix(fac, nrow = length(allch) * N_STRATA)
real <- as.matrix(m) / facg[grp, , drop = FALSE]
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
saveRDS(real, file.path(OUT, paste0(lib, "_real.rds")), compress = FALSE)
set.seed(20261013)
perm <- sample(nrow(real))
null <- real[perm, , drop = FALSE]; rownames(null) <- rownames(real)
saveRDS(null, file.path(OUT, paste0(lib, "_null.rds")), compress = FALSE)
cat(lib, ncol(m), "cells,", nrow(m), "bins; bins on own position in null:", sum(perm == seq_along(perm)), "\n")
