# Per cell x chromosome counts (sum of GC-corrected 1 Mb bins), real and matched null, as input to the NB chromosome test
# (12_nb_test.py). Same counts the wavelet and z test use, so the NB vs z comparison differs only in the test.
# Output: chrom_counts/<lib>_<run>.csv.gz (ID, chrom_name, count, lib_size)
suppressPackageStartupMessages({ library(data.table); .libPaths(c("/r/Rlib_extra", .libPaths()))
  pkgload::load_all("/r/chasm/model_wavelet_1mb_gc/CHASM-main", export_all = TRUE, quiet = TRUE) })
W <- Sys.getenv("W", "/k/wavelet"); dir.create(file.path(W, "chrom_counts"), showWarnings = FALSE)
for (f in Sys.glob(file.path(W, "bins", "*_null.rds"))) {
  lib <- sub("_null.rds", "", basename(f))
  for (run in c("real", "null")) {
    of <- file.path(W, "chrom_counts", paste0(lib, "_", run, ".csv.gz")); if (file.exists(of)) next
    X <- t(readRDS(file.path(W, "bins", paste0(lib, "_", run, ".rds"))))
    chrom <- sub("_.*", "", colnames(X)); chs <- unique(chrom)
    C <- sapply(chs, function(ch) rowSums(X[, chrom == ch, drop = FALSE]))
    fwrite(data.table(ID = rep(normalize_dnacopy_ids(rownames(X)), length(chs)), chrom_name = rep(chs, each = nrow(X)),
                      count = as.vector(C), lib_size = rep(rowSums(X), length(chs))), of)
  }
  cat(lib, "\n")
}
