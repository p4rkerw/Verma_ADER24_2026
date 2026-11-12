# Post-processing (2026-10-23): per-cell significance test for whole-chromosome (single_segment) copy-number deviations.
# Why: CBS only tests breakpoints, so a shift of a whole chromosome is never tested against the cell's own noise; its CN is
# taken from observed/expected and thresholded on the library median. Here, per cell, using the same normalisation as the
# wavelet input (beta = sqrt(bin / cell total), centred on beta_hat = per-bin median over cells with total >= Q75):
#   m_c = mean centred value of chromosome c's bins; m_o, s_o = mean and SD of the centred values of the cell's bins on all
#   OTHER chromosomes;  z = (m_c - m_o) / (s_o * sqrt(1/n_c + 1/n_o)).
# Positive z = more reads than the cell's other chromosomes (gain-like), negative = loss-like. Bin-level SD treats bins as
# independent, so |z| is not a calibrated p-value: thresholds are set against the matched null (06_compare_ztest.py).
# Run on real and null bin matrices identically. Output: ztest/<lib>_<run>_z.csv.gz (ID in DNAcopy form, chrom, z, n_c)
suppressPackageStartupMessages({ library(data.table); .libPaths(c("/r/Rlib_extra", .libPaths()))
  pkgload::load_all("/r/chasm/model_wavelet_1mb_gc/CHASM-main", export_all = TRUE, quiet = TRUE) })
W <- "/k/wavelet"; dir.create(file.path(W, "ztest"), showWarnings = FALSE)
libs <- sub("_null_done.txt", "", basename(Sys.glob(file.path(W, "results", "*_null_done.txt"))))
if (length(commandArgs(TRUE))) libs <- commandArgs(TRUE)   # kidney_atlas_202: explicit library list
for (lib in libs) for (run in c("real", "null")) {
  of <- file.path(W, "ztest", paste0(lib, "_", run, "_z.csv.gz")); if (file.exists(of)) next
  X <- t(readRDS(file.path(W, "bins", paste0(lib, "_", run, ".rds"))))                   # cells x bins
  lib_size <- rowSums(X); beta <- sqrt(X / lib_size)
  hi <- lib_size >= quantile(lib_size, 0.75); beta_hat <- apply(beta[hi, , drop = FALSE], 2, median)
  C <- sweep(beta, 2, beta_hat, "-")
  chrom <- sub("_.*", "", colnames(X)); chs <- unique(chrom)
  S1 <- sapply(chs, function(ch) rowSums(C[, chrom == ch, drop = FALSE])); S2 <- sapply(chs, function(ch) rowSums(C[, chrom == ch, drop = FALSE]^2))
  n <- as.numeric(table(factor(chrom, levels = chs))); N <- sum(n); T1 <- rowSums(S1); T2 <- rowSums(S2)
  out <- rbindlist(lapply(seq_along(chs), function(k) {
    mc <- S1[, k] / n[k]; no <- N - n[k]; mo <- (T1 - S1[, k]) / no
    vo <- ((T2 - S2[, k]) - no * mo^2) / (no - 1)
    data.table(ID = normalize_dnacopy_ids(rownames(X)), chrom_name = chs[k], n_c = n[k], z = (mc - mo) / sqrt(pmax(vo, 1e-12) * (1 / n[k] + 1 / no)))
  }))
  fwrite(out, of); cat(lib, run, nrow(X), "cells\n")
}
