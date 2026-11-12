# Extract RNA counts, metadata and gene->chromosome map from step2_anno_40.rds
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix); library(data.table)})
out <- "/work/chasm/cna_analysis/v1_gex/extract"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()
srat <- readRDS("/work/gex_aggr_prep/step2_anno_40.rds")
message("loaded in ", format(Sys.time() - t0))
print(srat); print(Assays(srat))
for (a in Assays(srat)) { message(a, ": ", class(srat[[a]])[1]); if (inherits(srat[[a]], "Assay5")) print(Layers(srat[[a]])) }

if (!file.exists(file.path(out, "meta.csv"))) {
  md <- srat@meta.data
  md$cell <- rownames(md)
  fwrite(md, file.path(out, "meta.csv"))
}

# gene -> chromosome from the ATAC (ChromatinAssay) annotation
ann <- NULL
for (a in Assays(srat)) if (inherits(srat[[a]], "ChromatinAssay")) { ann <- Annotation(srat[[a]]); if (!is.null(ann)) { message("annotation from ", a); break } }
if (!is.null(ann) && !file.exists(file.path(out, "gene_chrom.csv"))) {
  g <- as.data.table(as.data.frame(ann))
  print(head(g)); print(table(g$type))
  gm <- g[, .(chrom = seqnames[1], start = min(start), end = max(end), strand = strand[1], gene_biotype = gene_biotype[1]), by = gene_name]
  fwrite(gm, file.path(out, "gene_chrom.csv"))
}

# counts is a single layer already; JoinLayers on the full object exhausted memory (WSL crash 2026-10-13)
cnt <- if (inherits(srat[["RNA"]], "Assay5")) LayerData(srat, assay = "RNA", layer = "counts") else GetAssayData(srat, assay = "RNA", slot = "counts")
rm(srat, ann); invisible(gc())
message("counts: ", nrow(cnt), " x ", ncol(cnt))
saveRDS(cnt, file.path(out, "rna_counts_all.rds"))
message("done in ", format(Sys.time() - t0))
