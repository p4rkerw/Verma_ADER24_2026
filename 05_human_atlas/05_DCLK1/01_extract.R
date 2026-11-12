# Per-nucleus DCLK1 UMIs + total UMIs for all multiome nuclei in kidney_atlas_202 (RNA store data/rna_lib). 2026-11-09
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
K <- "/k"; CT <- fread(file.path(K, "data/rna_lib/celltypes.csv.gz")); out <- list()
for (L in unique(CT$lib2)) { X <- readRDS(file.path(K, "data/rna_lib", paste0(L, ".rds")))
  out[[L]] <- data.table(cell = colnames(X), library = L, DCLK1 = as.numeric(X["DCLK1", ]), total = colSums(X)) }
D <- merge(rbindlist(out), CT[, .(cell, celltype, dataset)], by = "cell"); fwrite(D, file.path(K, "dclk1/dclk1_cells.csv.gz")); cat("done", nrow(D), "\n")
