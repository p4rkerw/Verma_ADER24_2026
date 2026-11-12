# kidney_atlas_202 (2026-11-04): RNA inputs from the per-library store (data/rna_lib), same definitions as kidney_atlas_99:
# (a) wavelet/rna_bins/<lib>.rds for the NEW libraries (04_rna_gene_bins.R: UMIs in 1 Mb gene-start bins, GRCh38.114; atlas libraries are
#     symlinked from kidney_atlas_99), (b) loy/data/rna_chrY.csv.gz for ALL multiome nuclei (02_rna_chrY.R: MSY genes + XIST).
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
RL <- "/k/data/rna_lib"; CT <- fread(file.path(RL, "celltypes.csv.gz")); rlib <- function(L) readRDS(file.path(RL, paste0(L, ".rds")))
GN <- rownames(rlib(CT$lib2[1]))
g <- fread("/k/data/grch38_114_genes.csv.gz")[chrom %in% c(paste0("chr", 1:22), "chrX")]
amb <- g[, .(n = uniqueN(chrom)), by = gene_name][n > 1, gene_name]; g <- g[!gene_name %in% amb][order(gene_name, start)][!duplicated(gene_name)]
feat <- merge(data.table(feature = GN, gene_name = sub("\\.[0-9]+$", "", GN)), g[, .(gene_name, chrom, start)], by = "gene_name")
feat[, bin := paste0(chrom, "-", (start %/% 1e6) * 1e6)]
lv <- unique(feat[order(factor(chrom, c(paste0("chr", 1:22), "chrX")), start), bin])
G <- sparseMatrix(i = match(feat$feature, GN), j = match(feat$bin, lv), x = 1, dims = c(length(GN), length(lv)), dimnames = list(GN, lv))
Y <- c("RPS4Y1", "ZFY", "TBL1Y", "PRKY", "USP9Y", "DDX3Y", "UTY", "TMSB4Y", "NLGN4Y", "KDM5D", "EIF1AY", "TXLNGY", "PCDH11Y", "LINC00278"); Y <- intersect(Y, GN)
out <- list()
for (L in unique(CT$lib2)) {
  X <- rlib(L); bc <- sub("_.*", "", colnames(X))
  if (CT[lib2 == L, dataset[1]] == "kpmp_new") {
    M <- t(X) %*% G; rownames(M) <- bc; ct <- CT[match(colnames(X), cell), celltype]
    saveRDS(list(M = as(M, "CsparseMatrix"), celltype = ct), file.path("/k/wavelet/rna_bins", paste0(L, ".rds"))) }
  o <- data.table(cell = colnames(X), barcode = bc, lib2 = L, nUMI = colSums(X), chrY_umi = colSums(X[Y, , drop = FALSE]), XIST = X["XIST", ])
  for (y in Y) o[[y]] <- X[y, ]; out[[L]] <- o
}
fwrite(rbindlist(out), "/k/loy/data/rna_chrY.csv.gz"); cat("libraries", length(out), "nuclei", sum(sapply(out, nrow)), "bins", length(lv), "\n")
