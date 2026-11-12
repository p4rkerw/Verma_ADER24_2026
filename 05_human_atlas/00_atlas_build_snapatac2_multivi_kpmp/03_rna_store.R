# Per-library RNA store for kidney_atlas_202 (2026-11-04): data/rna_lib/<lib2>.rds = dgCMatrix genes x cells (raw counts), rownames =
# the atlas Seurat gene names (36,600; new libraries in the same order, AC007325.2 dropped), colnames = "<barcode>_<lib2>_multi" (the
# atlas convention parsed by the DE scripts). Atlas: gary_multi_only_preprocess_srat.rds (66 libraries; local copy). New: data/rna_mtx/
# (02_export_rna_new.py; label-transfer kept nuclei). Also data/rna_lib/celltypes.csv.gz (cell, lib2, celltype).
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
O <- "/k/data/rna_lib"
s <- readRDS("/a/data/local_copies/gary_multi_only_preprocess_srat.rds")
cnt <- LayerData(s, assay = "RNA", layer = "counts"); ct <- s$celltype; rm(s); invisible(gc())
G <- rownames(cnt); lib2 <- tstrsplit(colnames(cnt), "_", fixed = TRUE)[[2]]
CT <- list(data.table(cell = colnames(cnt), lib2 = lib2, celltype = as.character(ct), dataset = "atlas99"))
for (L in unique(lib2)) { j <- which(lib2 == L); saveRDS(cnt[, j, drop = FALSE], file.path(O, paste0(L, ".rds"))) }
message("atlas libraries: ", length(unique(lib2))); rm(cnt); invisible(gc())
gn <- readLines("/k/data/rna_mtx/genes.txt"); stopifnot(identical(gn[seq_along(G)], G))
for (f in Sys.glob("/k/data/rna_mtx/*.mtx.gz")) {
  L <- sub(".mtx.gz", "", basename(f)); X <- as(readMM(f), "CsparseMatrix")[seq_along(G), , drop = FALSE]
  bc <- readLines(sub(".mtx.gz", "_barcodes.txt", f)); cty <- readLines(sub(".mtx.gz", "_celltype.txt", f))
  dimnames(X) <- list(G, paste0(bc, "_", L, "_multi")); saveRDS(X, file.path(O, paste0(L, ".rds")))
  CT[[length(CT) + 1]] <- data.table(cell = colnames(X), lib2 = L, celltype = cty, dataset = "kpmp_new")
}
CT <- rbindlist(CT); fwrite(CT, file.path(O, "celltypes.csv.gz")); message("total libraries: ", uniqueN(CT$lib2), "; cells: ", nrow(CT))
