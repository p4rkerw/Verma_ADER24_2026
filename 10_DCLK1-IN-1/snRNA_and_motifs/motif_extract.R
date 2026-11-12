# Pull what the CNA x TF-motif analysis needs out of gex_aggr_prep/step3_allCells_chromVAR.rds (21 GB, loaded once):
# chromVAR deviations (z and raw), ATAC peak counts, peak ranges, peak x motif matrix, motif names, cell metadata.
# Output: v1_working/motif/extract/
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(Matrix); library(data.table) })
out <- "/work/chasm/cna_analysis/v1_working/motif/extract"
t0 <- Sys.time(); srat <- readRDS("/work/gex_aggr_prep/step3_allCells_chromVAR.rds"); message("loaded in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
print(srat); print(Assays(srat)); for (a in Assays(srat)) { message(a, ": ", paste(Layers(srat[[a]]), collapse = ",")) }
md <- srat@meta.data; md$cell <- rownames(md); fwrite(md, file.path(out, "meta.csv"))
cv <- srat[["chromvar"]]; z <- GetAssayData(srat, assay = "chromvar", layer = "data")
message("chromvar: ", nrow(z), " motifs x ", ncol(z), " cells; NA cells: ", sum(is.na(colSums(z))))
saveRDS(z, file.path(out, "chromvar_z.rds"))
mot <- Motifs(srat[["ATAC"]]); mm <- GetMotifData(srat, assay = "ATAC", slot = "data")
nm <- unlist(mot@motif.names); fwrite(data.table(motif = names(nm), tf = nm), file.path(out, "motif_names.csv"))
saveRDS(mm, file.path(out, "peak_motif_matrix.rds"))
gr <- granges(srat[["ATAC"]]); fwrite(data.table(peak = rownames(srat[["ATAC"]]), chrom = as.character(seqnames(gr)), start = start(gr), end = end(gr)), file.path(out, "peaks.csv"))
cnt <- GetAssayData(srat, assay = "ATAC", layer = "counts"); message("ATAC counts: ", nrow(cnt), " peaks x ", ncol(cnt), " cells, nnz ", length(cnt@x))
saveRDS(cnt, file.path(out, "atac_counts.rds"))
rs <- tryCatch(srat[["ATAC"]]@meta.features, error = function(e) NULL); if (!is.null(rs)) { rs$peak <- rownames(rs); fwrite(rs, file.path(out, "peak_meta.csv")) }
message("done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
