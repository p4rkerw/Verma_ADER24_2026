# Per-nucleus RNA UMIs of male-specific chrY genes (+ XIST) for the LOY RNA check (multiome nuclei of the Seurat object) (2026-10-27).
# Output: loy/data/rna_chrY.csv.gz (cell, barcode, lib2, nUMI, chrY_umi = sum of the MSY genes present, XIST, one column per gene)
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table) })
s <- readRDS("/k/data/local_copies/gary_multi_only_preprocess_srat.rds")
cnt <- LayerData(s, assay = "RNA", layer = "counts"); rm(s); invisible(gc())
G <- c("RPS4Y1", "ZFY", "TBL1Y", "PRKY", "USP9Y", "DDX3Y", "UTY", "TMSB4Y", "NLGN4Y", "KDM5D", "EIF1AY", "TXLNGY", "PCDH11Y", "LINC00278")
G <- intersect(G, rownames(cnt)); cat("chrY genes present:", paste(G, collapse = ", "), "\n")
nm <- colnames(cnt); parts <- tstrsplit(nm, "_", fixed = TRUE)
out <- data.table(cell = nm, barcode = parts[[1]], lib2 = parts[[2]], nUMI = colSums(cnt), chrY_umi = colSums(cnt[G, , drop = FALSE]), XIST = cnt["XIST", ])
for (g in G) out[[g]] <- cnt[g, ]
fwrite(out, "/k/loy/data/rna_chrY.csv.gz"); cat(nrow(out), "nuclei\n")
