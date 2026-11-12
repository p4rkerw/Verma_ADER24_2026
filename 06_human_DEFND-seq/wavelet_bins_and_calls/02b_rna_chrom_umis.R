# Per-nucleus RNA UMIs per chromosome for the two human DEFND-seq libraries (step2_anno.rds, copied from Z:/human_DEFND/gex_aggr_prep),
# same gene -> chromosome mapping as the atlas (kidney_atlas_99/scripts/02_rna_chrom_umis.R, Ensembl GRCh38.114). Adds the ATAC barcode.
# Output: human_defnd/data/rna_chrom_umis.csv.gz (cell, library, barcode_gex, barcode_atac, celltype, total, chr1-22, X, Y)
suppressMessages({ library(Seurat); library(Matrix); library(data.table) })
s <- readRDS("/h/data/step2_anno.rds"); cnt <- LayerData(s, assay = "RNA", layer = "counts")
g <- fread("/k/data/grch38_114_genes.csv.gz")[chrom %in% paste0("chr", c(1:22, "X", "Y"))]
amb <- g[, .(n = uniqueN(chrom)), by = gene_name][n > 1, gene_name]; g <- unique(g[!gene_name %in% amb, .(gene_name, chrom)])
feat <- data.table(feature = rownames(cnt), gene_name = sub("\\.[0-9]+$", "", rownames(cnt))); feat <- merge(feat, g, by = "gene_name", all.x = TRUE)
cat("features mapped:", sum(!is.na(feat$chrom)), "of", nrow(feat), "\n")
chroms <- paste0("chr", c(1:22, "X", "Y")); feat <- feat[match(rownames(cnt), feature)]
M <- sparseMatrix(i = match(feat$chrom[!is.na(feat$chrom)], chroms), j = which(!is.na(feat$chrom)), x = 1, dims = c(length(chroms), nrow(cnt)))
per <- as.matrix(M %*% cnt); rownames(per) <- chroms
md <- s@meta.data; print(head(colnames(cnt))); print(colnames(md))
out <- data.table(cell = colnames(cnt), library = md$library_id, celltype = md$celltype, total = colSums(cnt))
out <- cbind(out, as.data.table(t(per))); fwrite(out, "/h/data/rna_chrom_umis.csv.gz"); print(table(out$library))
