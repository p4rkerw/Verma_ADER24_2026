# RNA UMIs per cell in 1 Mb gene-start bins (chr1-22, chrX) for the multiome cells (gary_multi_only_preprocess_srat.rds,
# 226,984 annotated cells, 66 libraries), for the RNA dosage check on wavelet segments (as RAID25 05_rna_dosage.R).
# Genes: Ensembl GRCh38.114 gene names (make.unique suffixes stripped; names on >1 chromosome dropped; first locus kept).
# Output: rna_bins/<lib>.rds = list(M = cells x bins dgCMatrix (rownames = barcode), celltype)
suppressMessages({ library(Seurat); library(Matrix); library(data.table) })
s <- readRDS("/mnt/s/kidney_atlas_99/adata_mvi_model100/annotated_h5ad/gary_multi_only_preprocess_srat.rds")
cnt <- LayerData(s, assay = "RNA", layer = "counts")
g <- fread("/k/data/grch38_114_genes.csv.gz")[chrom %in% c(paste0("chr", 1:22), "chrX")]
amb <- g[, .(n = uniqueN(chrom)), by = gene_name][n > 1, gene_name]; g <- g[!gene_name %in% amb][order(gene_name, start)][!duplicated(gene_name)]
feat <- data.table(feature = rownames(cnt), gene_name = sub("\\.[0-9]+$", "", rownames(cnt)))
feat <- merge(feat, g[, .(gene_name, chrom, start)], by = "gene_name")
feat[, bin := paste0(chrom, "-", (start %/% 1e6) * 1e6)]
lv <- unique(feat[order(factor(chrom, c(paste0("chr", 1:22), "chrX")), start), bin])
G <- sparseMatrix(i = match(feat$feature, rownames(cnt)), j = match(feat$bin, lv), x = 1, dims = c(nrow(cnt), length(lv)), dimnames = list(rownames(cnt), lv))
nm <- colnames(cnt); bc <- sub("_.*", "", nm); lib <- sub("_multi$", "", sub("^[^_]+_", "", nm))
dir.create("/k/wavelet/rna_bins", showWarnings = FALSE)
for (l in unique(lib)) {
  j <- which(lib == l); M <- t(cnt[, j, drop = FALSE]) %*% G; rownames(M) <- bc[j]
  saveRDS(list(M = as(M, "CsparseMatrix"), celltype = s$celltype[j]), file.path("/k/wavelet/rna_bins", paste0(l, ".rds")))
}
cat("done", length(unique(lib)), "libraries,", length(lv), "bins\n")
