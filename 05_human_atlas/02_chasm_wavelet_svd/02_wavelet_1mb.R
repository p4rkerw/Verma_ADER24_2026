# Step 2, kidney_atlas_99 (human adaptation of RAID25 chasm/model_wavelet_1mb_gc/scripts/02_wavelet_1mb.R; same maths).
# CHASM wavelet model (CHASM-main package, emilia v0.0.1) on GC-corrected 1 Mb bins, real or matched null.
# Pipeline = package tutorial/run_chasm_full_pipeline.R: normalize_depth -> wavelet_transform (chromosome-informed Haar)
#   -> robust_pca (rsvd::rrpca; residual = sparse part) -> inv_wavelet_transform -> segment_residuals (DNAcopy CBS,
#   alpha 0.005, min.width 5, undo.splits prune) -> assign_cn_state (bin CN = round(2 x observed/expected count),
#   segment CN = expected-count-weighted mean, cn_state_adj = rounded).
# Engineering changes only (same maths): normalize_depth and the wide reshape are done with matrices (the package's
#   stats::reshape on ~40M long rows is impractically slow); segmentation and CN assignment are run on cell chunks in
#   parallel (both are per-cell independent given the global beta_i_hat). CHECK=1 verifies the matrix normalisation and
#   the wavelet input against the package functions on a 300-cell subset before the full run.
# Human changes: chromosomes chr1-22 + chrX with p/q arms (package bin names chrN_start_end_arm; the package treats
#   chr21/22 as single blocks); cells = all annotated cells in the bin matrix (filtered_annotations.csv, applied in step 0).
# Args: <library> <real|null> [n_cores]
# NORM=svd (2026-10-23): replace robust PCA with the manuscript model2 normalisation (wavelet coefficients winsorized at
#   the global 15th/85th percentiles, rank-10 SVD of the clipped matrix = expected normal, residual = unclipped - expected),
#   because rrpca's low-rank part absorbs recurrent whole-chromosome gains (manuscript_compare/gain_filter). Outputs go to
#   results_svd/ instead of results/.
# Outputs: results/<lib>_<run>_segments.csv.gz, results/<lib>_<run>_cn.csv.gz, results/<lib>_<run>_done.txt
suppressPackageStartupMessages({
  .libPaths(c("/r/Rlib_extra", .libPaths()))
  library(data.table); library(dplyr); library(parallel)
  pkgload::load_all("/r/chasm/model_wavelet_1mb_gc/CHASM-main", export_all = TRUE, quiet = TRUE)
})
args <- commandArgs(trailingOnly = TRUE); lib <- args[1]; run <- args[2]
NC <- if (length(args) > 2) as.integer(args[3]) else 12
CHECK <- Sys.getenv("CHECK", "0") == "1"
NORM <- Sys.getenv("NORM", "rrpca"); RES <- if (NORM == "svd") "results_svd" else "results"; dir.create(file.path("/k/wavelet", RES), showWarnings = FALSE)
B <- "/k/wavelet"; chromosomes <- c(paste0("chr", 1:22), "chrX")
t0 <- Sys.time(); say <- function(...) cat(format(Sys.time(), "%H:%M:%S"), lib, run, ..., "\n")

X <- readRDS(file.path(B, "bins", paste0(lib, "_", run, ".rds")))          # bins x cells (corrected counts)
X <- t(X)                                                                   # cells x bins (all annotated cells)
rownames(X) <- normalize_dnacopy_ids(rownames(X))
bins <- colnames(X)
say(nrow(X), "cells x", ncol(X), "bins")

# ---- normalize_depth (matrix form): beta = sqrt(depth / lib), beta_hat = per-bin median over cells with lib >= Q75
lib_size <- rowSums(X)
beta <- sqrt(X / lib_size)
hi <- lib_size >= quantile(lib_size, 0.75)
beta_hat <- apply(beta[hi, , drop = FALSE], 2, median)
centered <- sweep(beta, 2, beta_hat, "-")

if (CHECK) {   # compare with the package on a subset
  set.seed(1); sub <- sample(nrow(X), min(300, nrow(X)))
  df <- as.data.frame(X[sub, ]); df$barcode <- rownames(X)[sub]
  pk <- normalize_depth(df, bins, chromosomes)
  bs <- sqrt(X[sub, ] / rowSums(X[sub, ])); bh <- apply(bs[rowSums(X[sub, ]) >= quantile(rowSums(X[sub, ]), .75), ], 2, median)
  mine <- sweep(bs, 2, bh, "-")
  pkw <- tidyr::pivot_wider(pk[, c("barcode", "bin", "read_depth_sqrt_centered")], names_from = "bin", values_from = "read_depth_sqrt_centered")
  pkm <- as.matrix(pkw[match(rownames(mine), pkw$barcode), colnames(mine)])
  say("CHECK normalize max |diff| =", signif(max(abs(pkm - mine)), 3))
  wt_pkg <- wavelet_transform(pk, bins, chromosomes)$mat.wavelet.transform
}

# ---- wavelet_transform: package bin ordering, basis and padding
bin_info <- data.frame(bins = bins, stringsAsFactors = FALSE)
bin_info[, c("chrom", "start", "end", "arm")] <- stringr::str_split_fixed(bin_info$bins, "-|_", 4)
bin_info$chrom_arm <- paste0(bin_info$chrom, bin_info$arm); bin_info$start <- as.numeric(bin_info$start)
bin_info <- merge(data.frame(chromosomes = chromosomes, order = seq_along(chromosomes)), bin_info, by.x = "chromosomes", by.y = "chrom")
bin_info <- bin_info %>% arrange(order, chrom_arm, start)
bin_info$bins <- paste0("read_depth_sqrt_centered.", bin_info$bins)
colnames(centered) <- paste0("read_depth_sqrt_centered.", colnames(centered))
centered <- centered[, bin_info$bins, drop = FALSE]
ws <- construct_chrom_informed_wavelet_matrix(bin_info)
padded <- pad_read_depth_matrix_for_wavelet(centered, ws$bin_info, ws$arm_bin_counts)
W <- ws$wavelet_matrix
wt <- W %*% t(padded); rownames(wt) <- colnames(padded)
if (CHECK) {
  d <- wt[, match(rownames(X)[sub], colnames(wt))] - wt_pkg[, rownames(X)[sub]]
  say("CHECK wavelet input max |diff| (subset beta_hat differs, so expect small, not 0) =", signif(max(abs(d)), 3))
}
say("wavelet", nrow(wt), "x", ncol(wt))

# ---- robust PCA, back to bin space
if (NORM == "svd") {                                           # manuscript model2: clip 15-85%, rank-10 SVD
  qt <- quantile(wt, c(0.15, 0.85)); wc <- pmin(pmax(wt, qt[1]), qt[2])
  sv <- rsvd::rsvd(wc, k = 10); Lr <- sv$u %*% (sv$d * t(sv$v)); dimnames(Lr) <- dimnames(wt)
  rp <- list(Expected_Normal = Lr, Sparse_Signal = wt - Lr); rm(wc, sv, Lr)
} else rp <- robust_pca(wt)
resid <- inv_wavelet_transform(rp$Sparse_Signal, W)            # cells x padded bins
expn <- inv_wavelet_transform(rp$Expected_Normal, W)
colnames(resid) <- colnames(padded); colnames(expn) <- colnames(padded)
rm(rp, wt); invisible(gc())
say(NORM, "normalisation done")

# ---- segmentation + CN assignment on cell chunks
chunks <- split(seq_len(nrow(resid)), cut(seq_len(nrow(resid)), max(1, NC * 4), labels = FALSE))
cdp_long <- function(ix) {                                     # package-format chrom_depth_per_cell for these cells
  b <- beta[ix, , drop = FALSE]
  data.frame(barcode = rep(rownames(b), times = ncol(b)), bin = rep(colnames(b), each = nrow(b)),
             lib_size = rep(lib_size[ix], times = ncol(b)), beta_i_c = as.vector(b),
             beta_i_hat = rep(beta_hat[colnames(b)], each = nrow(b)), stringsAsFactors = FALSE)
}
res <- mclapply(chunks, function(ix) {
  seg <- segment_residuals(resid[ix, , drop = FALSE], alpha = 0.005)
  cn <- assign_cn_state(cdp_long(ix), expn[ix, , drop = FALSE], seg)
  cn <- as.data.table(cn)[, .(chrom_name = chrom_name[1], cn_state_raw = cn_state_raw[1], cn_state_adj = cn_state_adj[1],
                              n_bins = .N, expected = sum(expected_count), indicator = indicator[1]), by = .(ID, segment_id)]
  list(seg = seg, cn = cn)
}, mc.cores = NC, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("chunk failures: ", paste(which(bad), collapse = ","), "\n", as.character(res[[which(bad)[1]]]))
seg <- rbindlist(lapply(res, function(r) as.data.table(r$seg)))
cn <- rbindlist(lapply(res, `[[`, "cn"))
fwrite(seg, file.path(B, RES, paste0(lib, "_", run, "_segments.csv.gz")))
fwrite(cn, file.path(B, RES, paste0(lib, "_", run, "_cn.csv.gz")))
msg <- sprintf("%s %s %d cells %d segments %.1f min", lib, run, nrow(X), nrow(seg), as.numeric(difftime(Sys.time(), t0, units = "mins")))
writeLines(msg, file.path(B, RES, paste0(lib, "_", run, "_done.txt"))); say(msg)
