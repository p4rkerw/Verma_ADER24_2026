# Rat chrY gene UMIs per nucleus (both studies; RNA linked through v1 working_calls rna_bc as 04_rna_chrom_umis.R) for the chrY CNA RNA check (2026-10-27).
# Genes: protein-coding chrY (NC_086040.1) genes present in the counts, excluding the multicopy Sry / Rbmy / Tspy / LOC families; plus Xist.
# Output: chrY_rat/data/rna_chrY.csv.gz (library, bc, total = UMIs all genes, chrY_umi, Xist, one column per gene)
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
X <- "/w/chasm/cna_analysis/v1_gex/extract"; W <- "/w/chasm/cna_analysis/v1_working"
cnt <- readRDS(file.path(X, "rna_counts_all.rds")); meta <- fread(file.path(X, "meta.csv")); gc <- fread(file.path(X, "gene_chrom.csv"))
G <- gc[chrom == "NC_086040.1" & gene_biotype == "protein_coding" & !grepl("^(Sry|Rbmy|Tspy|LOC|Ssty)", gene_name) & gene_name %in% rownames(cnt), gene_name]
cat("chrY genes:", paste(G, collapse = ", "), "\n")
xg <- intersect(c("Xist"), rownames(cnt))
v1 <- unique(fread(cmd = paste("zcat", file.path(W, "working_calls.csv.gz")), select = c("library", "bc", "rna_bc")))
out <- list()
for (lib in unique(v1$library)) {
  ml <- meta[startsWith(library_id, lib)]; vl <- v1[library == lib]
  vl[, cell := ml$cell[match(rna_bc, sub("-[0-9]+$", "", ml$barcode))]]; vl <- vl[!is.na(cell)]
  sub <- cnt[, vl$cell, drop = FALSE]
  d <- data.table(library = lib, bc = vl$bc, total = colSums(sub), chrY_umi = colSums(sub[G, , drop = FALSE]), Xist = if (length(xg)) sub[xg, ] else NA)
  for (g in G) d[[g]] <- sub[g, ]
  out[[lib]] <- d; cat(lib, nrow(d), "\n")
}
fwrite(rbindlist(out), "/w/chasm/chrY_rat/data/rna_chrY.csv.gz"); cat("done\n")
