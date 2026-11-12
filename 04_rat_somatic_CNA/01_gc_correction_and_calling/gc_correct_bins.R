# Per-cell GC correction of 1 Mb fragment-count bins before CHASM (model1, untrimmed dispersion).
#
# Expected bin counts e_b = celltype bin profile (library-specific; celltypes with < 30 cells use the library profile)
# x cell total (chr1-20 + chrX). Bins are grouped into 20 GC strata (quantiles of autosome+X bin GC). For each cell and each
# target chromosome c, the GC curve is a weighted local-linear (LOESS, degree 1, tricube kernel over the 10 nearest strata)
# fit of log2((O+1)/(E+1)) on stratum GC, using bins of all chromosomes except c (leave-one-chromosome-out, so a real CNA
# on c cannot flatten its own signal), weights = E. The fitted curve is centred (E-weighted mean 0 over the cell's genome),
# so only GC shape is removed, never the cell's level on c. Corrected chromosome depth = sum over strata of O / 2^fit,
# rounded. chrY is corrected with the fit from chr1-20 + chrX.
#
# Outputs (step3-compatible depth tables, same file name as step2):
#   chasm/fragment_counts_gc/<lib>/cellx_macs3-aggr_region_5Mb_accessibility_metrics.csv           real, GC corrected
#   chasm/fragment_counts_null1Mb_raw/<lib>/...   shuffled-bin null (1 Mb bins -> pseudo-chromosomes), uncorrected
#   chasm/fragment_counts_null1Mb_gc/<lib>/...    same shuffle, GC-corrected bins
#   chasm/gc_model/results/cell_gc_fit/<lib>.csv.gz  per-cell GC slope (log2 ratio per GC fraction) before/after
#
# MODE (args[2]): "gc" (default, covariate = bin GC fraction) or "gcpc" (covariate = the library's main technical bin
# profile: loading of PC1 of per-cell log2(observed/expected) over chr1-20 + chrX bins, from up to 4000 annotated cells
# with >= 3000 reads; sign set to correlate positively with GC). gcpc exists because GC alone left a uniform whole-chr10
# excess on the same per-cell bias axis. Same LOCO LOESS machinery, strata are quantiles of the covariate.
# gcpc outputs: fragment_counts_gcpc/, fragment_counts_null1Mb_gcpc/, results/cell_gcpc_fit/, results/bias_profile/<lib>.csv
suppressPackageStartupMessages({library(Matrix); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); lib <- args[1]; MODE <- if (length(args) > 1) args[2] else "gc"
stopifnot(MODE %in% c("gc", "gcpc"))
P <- "/w/project/chasm"; K_PSEUDO <- 1; N_STRATA <- 20; N_NEIGH <- 10
gcb <- fread(file.path(P, "gc_model/gc_per_bin_exact.csv"))
m <- readRDS(file.path(P, "fragment_counts", lib, "cellx_macs3-aggr_1Mb_region.rds"))
stopifnot(identical(rownames(m), gcb$bin))
ct <- unique(fread(file.path(P, "model1_calib_real_untrim", lib, "chasm_all_mode.csv"), select = c("barcode", "celltype")))
cell_ct <- ct$celltype[match(colnames(m), ct$barcode)]
big <- names(which(table(cell_ct) >= 30)); cell_ct[is.na(cell_ct) | !cell_ct %in% big] <- ".library"

lv <- c(paste0("chr", 1:20), "chrX"); chrom <- gcb$chrom; auto <- chrom %in% lv
tot <- colSums(m[auto, , drop = FALSE])
prof_cols <- unique(cell_ct)
Fb <- sapply(prof_cols, function(k) { j <- if (k == ".library") seq_len(ncol(m)) else which(cell_ct == k)
  r <- Matrix::rowSums(m[, j, drop = FALSE]); r / sum(r[auto]) })
covar <- gcb$gc
if (MODE == "gcpc") {
  set.seed(1); sel <- which(cell_ct != ".library" & tot >= 3000); if (length(sel) > 4000) sel <- sort(sample(sel, 4000))
  ub <- which(auto & Matrix::rowSums(m) > 0)
  x <- as.matrix(m[ub, sel]); e <- Fb[ub, match(cell_ct[sel], prof_cols)] * rep(tot[sel], each = length(ub))
  lr <- log2((x + 1) / (e + 1)); lr <- lr - rowMeans(lr)
  sv <- svd(t(lr), nu = 0, nv = 1); load <- sv$v[, 1]
  if (cor(load, gcb$gc[ub]) < 0) load <- -load
  covar <- rep(median(load), nrow(m)); covar[ub] <- load
  ve <- sv$d[1]^2 / sum(lr^2)
  dir.create(file.path(P, "gc_model/results/bias_profile"), recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(bin = gcb$bin, chrom = chrom, gc = gcb$gc, loading = covar, used = seq_len(nrow(m)) %in% ub),
         file.path(P, "gc_model/results/bias_profile", paste0(lib, ".csv")))
  cat(lib, "PC1 variance explained", round(ve, 3), "; rho(loading, GC)", round(cor(load, gcb$gc[ub], method = "spearman"), 2), "\n")
}
brk <- quantile(covar[auto], seq(0, 1, length.out = N_STRATA + 1)); brk[1] <- -Inf; brk[N_STRATA + 1] <- Inf
s <- as.integer(cut(covar, brk))
gs <- as.numeric(tapply(covar[auto], s[auto], median))           # stratum covariate centres
gs <- (gs - min(gs)) / (max(gs) - min(gs))                       # rescale to 0-1 (slopes are per unit of this range)

allch <- c(lv, "chrY"); ci <- match(chrom, allch)
grp <- (ci - 1) * N_STRATA + s                                   # chrom x stratum group
A <- sparseMatrix(i = seq_along(grp), j = grp, x = 1, dims = c(nrow(m), length(allch) * N_STRATA))
O <- as.matrix(t(A) %*% m)                                       # groups x cells
Fg <- as.matrix(t(A) %*% Fb)                                     # groups x profile
E <- Fg[, match(cell_ct, prof_cols), drop = FALSE] * rep(tot, each = nrow(Fg))
arr <- function(M) array(M, dim = c(N_STRATA, length(allch), ncol(M)))   # strata x chrom x cell
Oa <- arr(O); Ea <- arr(E)
Oall <- apply(Oa[, 1:21, , drop = FALSE], c(1, 3), sum); Eall <- apply(Ea[, 1:21, , drop = FALSE], c(1, 3), sum)  # strata x cell

# kernel weights: K[s0, s] tricube on distance to the N_NEIGH-th nearest centre
Kmat <- t(sapply(seq_len(N_STRATA), function(i) { d <- abs(gs - gs[i]); h <- sort(d)[N_NEIGH] * 1.0001; pmax(0, 1 - (d / h)^3)^3 }))
loess_fit <- function(Os, Es) {                                  # Os, Es: strata x cell -> fitted log2 ratio strata x cell
  y <- log2((Os + K_PSEUDO) / (Es + K_PSEUDO)); fit <- matrix(0, N_STRATA, ncol(Os))
  for (i in seq_len(N_STRATA)) {
    w <- Kmat[i, ] * Es; x <- gs - gs[i]
    S0 <- colSums(w); S1 <- colSums(w * x); S2 <- colSums(w * x^2); T0 <- colSums(w * y); T1 <- colSums(w * x * y)
    den <- S0 * S2 - S1^2; f <- (S2 * T0 - S1 * T1) / den; f[!is.finite(f)] <- 0; fit[i, ] <- f
  }
  wref <- sweep(Eall, 2, pmax(colSums(Eall), 1e-9), "/")       # centre: E-weighted mean over the cell's genome = 0
  fit <- sweep(fit, 2, colSums(wref * fit), "-")
  pmin(pmax(fit, -2), 2)                                         # factor clipped to [1/4, 4]
}
wslope <- function(Os, Es) {                                     # weighted LS slope of log2 ratio on GC, per cell
  y <- log2((Os + K_PSEUDO) / (Es + K_PSEUDO)); w <- Es; sw <- colSums(w)
  mx <- colSums(w * gs) / sw; my <- colSums(w * y) / sw
  colSums(w * (gs - rep(mx, each = N_STRATA)) * (y - rep(my, each = N_STRATA))) / colSums(w * (gs - rep(mx, each = N_STRATA))^2)
}
fac <- array(1, dim = dim(Oa))                                   # 2^fit per strata x chrom x cell
for (k in seq_along(allch)) {
  if (allch[k] == "chrY") f <- loess_fit(Oall, Eall) else f <- loess_fit(Oall - Oa[, k, ], Eall - Ea[, k, ])
  fac[, k, ] <- 2^f
}
Oc <- Oa / fac
dep <- apply(Oc, c(2, 3), sum)                                   # chrom x cell
out <- data.table(barcode = colnames(m)); out[, paste0(allch, "_depth") := as.data.table(t(round(dep)))]
write_tab <- function(dt, dir) { d <- file.path(P, dir, lib); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  fwrite(dt, file.path(d, "cellx_macs3-aggr_region_5Mb_accessibility_metrics.csv")) }
write_tab(out, paste0("fragment_counts_", MODE))

# diagnostics: per-cell GC slope over chr1-20 + chrX before and after correction
Ocall <- apply(Oc[, 1:21, , drop = FALSE], c(1, 3), sum)
diag <- data.table(barcode = colnames(m), celltype = cell_ct, total = tot,
                   gc_slope_raw = wslope(Oall, Eall), gc_slope_corrected = wslope(Ocall, Eall))
fd <- file.path(P, "gc_model/results", paste0("cell_", MODE, "_fit")); dir.create(fd, recursive = TRUE, showWarnings = FALSE)
fwrite(diag, file.path(fd, paste0(lib, ".csv.gz")))

# shuffled-bin null at 1 Mb: one fixed shuffle of chr1-20 + chrX bins into pseudo-chromosomes (same in every library);
# chrY stays real. Raw = uncorrected counts; GC = counts divided by the bin's real-chromosome LOCO factor.
set.seed(20261013)
pseudo <- chrom; ia <- which(auto); pseudo[ia] <- chrom[ia][sample(length(ia))]
pi_ <- match(pseudo, allch)
combo <- (grp - 1) * length(allch) + pi_                          # (real chrom x stratum) x pseudo chrom
uc <- sort(unique(combo)); B <- sparseMatrix(i = seq_along(combo), j = match(combo, uc), x = 1, dims = c(nrow(m), length(uc)))
On <- as.matrix(t(B) %*% m)                                      # combos x cells
g_of <- (uc - 1) %/% length(allch) + 1; p_of <- (uc - 1) %% length(allch) + 1
facg <- matrix(fac, nrow = length(allch) * N_STRATA)             # groups x cells (same order as grp: (chrom-1)*S + s)
Onc <- On / facg[g_of, , drop = FALSE]
agg <- function(M) t(rowsum(M, p_of))                            # cells x pseudo chrom
nr <- agg(On); ng <- agg(Onc)
mk <- function(M) { dt <- data.table(barcode = colnames(m)); dt[, paste0(allch[as.integer(colnames(M))], "_depth") := as.data.table(round(M))]; dt }
if (MODE == "gc") write_tab(mk(nr), "fragment_counts_null1Mb_raw"); write_tab(mk(ng), paste0("fragment_counts_null1Mb_", MODE))
cat(lib, MODE, ncol(m), "cells; median |slope| raw", round(median(abs(diag$gc_slope_raw), na.rm = TRUE), 3),
    "corrected", round(median(abs(diag$gc_slope_corrected), na.rm = TRUE), 3),
    "; bins on own chrom in null:", sum(pseudo[ia] == chrom[ia]), "/", length(ia), "\n")
