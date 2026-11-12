# Per-cell RNA UMI totals by chromosome for the multiome RNA object (gary_multi_only_preprocess_srat.rds; 226,984 cells).
# Genes mapped to chromosomes with Ensembl GRCh38.114 gene names (features = cellranger GRCh38 symbols; make.unique '.1'
# suffixes stripped; ambiguous names on >1 chromosome dropped). Output: data/rna_chrom_umis.csv.gz (cell, library,
# barcode, celltype_rna, total UMIs, UMIs per chr1-22,X,Y), data/rna_gene_chrom_map.csv
suppressMessages({ library(Seurat); library(Matrix); library(data.table) })
s <- readRDS("/mnt/s/kidney_atlas_99/adata_mvi_model100/annotated_h5ad/gary_multi_only_preprocess_srat.rds")
cnt <- LayerData(s, assay = "RNA", layer = "counts")
g <- fread("/work/data/grch38_114_genes.csv.gz")[chrom %in% paste0("chr", c(1:22, "X", "Y"))]
amb <- g[, .(n = uniqueN(chrom)), by = gene_name][n > 1, gene_name]
g <- unique(g[!gene_name %in% amb, .(gene_name, chrom)])
feat <- data.table(feature = rownames(cnt), gene_name = sub("\\.[0-9]+$", "", rownames(cnt)))
feat <- merge(feat, g, by = "gene_name", all.x = TRUE)
fwrite(feat, "/work/data/rna_gene_chrom_map.csv")
cat("features mapped:", sum(!is.na(feat$chrom)), "of", nrow(feat), "\n")
chroms <- paste0("chr", c(1:22, "X", "Y"))
feat <- feat[match(rownames(cnt), feature)]
M <- sparseMatrix(i = match(feat$chrom[!is.na(feat$chrom)], chroms), j = which(!is.na(feat$chrom)), x = 1, dims = c(length(chroms), nrow(cnt)))
per <- as.matrix(M %*% cnt); rownames(per) <- chroms
nm <- colnames(cnt); parts <- tstrsplit(nm, "_", fixed = TRUE)
out <- data.table(cell = nm, barcode = parts[[1]], library = parts[[2]], celltype_rna = s$celltype, total = colSums(cnt))
out <- cbind(out, as.data.table(t(per)))
fwrite(out, "/work/data/rna_chrom_umis.csv.gz"); print(table(out$library)[1:5]); cat("done\n")
