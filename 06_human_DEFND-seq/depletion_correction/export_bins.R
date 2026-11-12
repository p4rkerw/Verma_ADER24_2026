# Export GC-corrected 1 Mb bin matrices (wavelet/bins/<lib>_<run>.rds, bins x nuclei) to MatrixMarket for Python bin QC (2026-10-31).
# DEFND: both libraries, real + null. Atlas reference: 10 Multiome libraries (5 male, 5 female in-house + KPMP, chosen in bin_qc.py's list).
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE); src <- args[1]; out <- args[2]; libs <- args[-(1:2)]
for (lib in libs) for (run in c("real", "null")) {
  f <- file.path(src, paste0(lib, "_", run, ".rds")); if (!file.exists(f)) next
  X <- readRDS(f); writeMM(Matrix(round(X), sparse = TRUE), file.path(out, paste0(lib, "_", run, ".mtx")))
  writeLines(rownames(X), file.path(out, paste0(lib, "_bins.txt"))); writeLines(colnames(X), file.path(out, paste0(lib, "_cells.txt"))); cat(lib, run, dim(X), "\n")
}
