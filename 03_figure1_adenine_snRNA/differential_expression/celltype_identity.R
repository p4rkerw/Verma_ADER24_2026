# Cell-type identity profile (no factor comparison): for each Seurat step2_anno_40 celltype, all its cells vs all other cells
# of the same rat, both studies (22 rats). Pseudobulk per rat: the celltype's counts and the rest of that rat's counts;
# DESeq2 ~ rat + group (paired by rat, so study, diet, sex, age, treatment and library depth are absorbed by the rat term),
# Wald test celltype vs rest; rats need >= MIN_CELLS cells of the celltype. GSEA as factor_de.R (fgsea on the Wald statistic,
# MSigDB 2024.1 Hallmark / Reactome / GO:BP via Alliance rat->human orthologs). TF motifs (RAID25, 6 rats): per rat mean
# chromVAR z of the celltype minus that of the rat's other cells, paired t-test across rats, BH per celltype.
# Output: v1_working/factor_de/ de_all_celltype.csv.gz, gsea_celltype.csv.gz, fits_celltype.csv, motif_celltype.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(fgsea); library(BiocParallel) })
W <- "/work/chasm/cna_analysis/v1_working"; ext <- "/work/chasm/cna_analysis/v1_gex/extract"; ex <- file.path(W, "motif/extract"); out <- file.path(W, "factor_de")
MIN_CELLS <- 10; N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "8")); logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
md <- fread(file.path(ext, "meta.csv"), select = c("cell", "library_id", "celltype")); md[, library := sub("-2[A-Z0-9]+$", "", library_id)]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds")); md <- md[cell %in% colnames(cnt)]; md[, grp := paste(library, celltype, sep = "|")]
gs <- md[, .N, by = .(grp, library, celltype)]
A <- sparseMatrix(i = match(md$cell, colnames(cnt)), j = match(md$grp, gs$grp), x = 1, dims = c(ncol(cnt), nrow(gs)))
PB <- as.matrix(cnt %*% A); colnames(PB) <- gs$grp; rm(cnt, A); invisible(gc())
libs <- unique(gs$library); TOT <- sapply(libs, function(l) rowSums(PB[, gs$grp[gs$library == l], drop = FALSE]))
orth <- fread(cmd = "zcat /work/reference_link/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz | grep -v '^#'", quote = "")
orth <- unique(orth[Gene1SpeciesTaxonID == "NCBITaxon:10116" & Gene2SpeciesTaxonID == "NCBITaxon:9606" & IsBestScore == "Yes" & IsBestRevScore == "Yes", .(rat = Gene1Symbol, human = Gene2Symbol)])[rat %in% rownames(PB)]
rd <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, `[`, -(1:2)), sapply(L, `[`, 1)) }
GMT <- "/work/reference_downloads/msigdb"
SETS <- list(Hallmark = rd(file.path(GMT, "h.all.v2024.1.Hs.symbols.gmt")), Reactome = rd(file.path(GMT, "c2.cp.reactome.v2024.1.Hs.symbols.gmt")), GO_BP = rd(file.path(GMT, "c5.go.bp.v2024.1.Hs.symbols.gmt")))
h2r <- split(orth$rat, orth$human)
one <- function(ct) {
  d <- gs[celltype == ct & N >= MIN_CELLS]; if (nrow(d) < 3) return(NULL)
  Yc <- PB[, d$grp, drop = FALSE]; Yr <- TOT[, d$library, drop = FALSE] - Yc
  Y <- cbind(Yc, Yr); colnames(Y) <- c(paste0(d$library, "|ct"), paste0(d$library, "|rest"))
  cd <- data.frame(rat = factor(make.names(rep(d$library, 2))), group = factor(rep(c("celltype", "rest"), each = nrow(d)), levels = c("rest", "celltype")))   # Y columns: celltype block first, then rest
  Y <- Y[rowSums(Y >= 5) >= nrow(d), , drop = FALSE]
  dds <- DESeq(DESeqDataSetFromMatrix(Y, cd, ~ rat + group), quiet = TRUE, fitType = "glmGamPoi")
  r <- as.data.table(as.data.frame(results(dds, name = "group_celltype_vs_rest")), keep.rownames = "gene")
  r[, `:=`(contrast = "celltype", celltype = ct, n_rats_ref = nrow(d), n_rats_alt = nrow(d), n_cells = sum(d$N), covariates = "rat (absorbs study, diet, sex, age, treatment)")]
  rk <- merge(r[is.finite(stat), .(rat = gene, stat)], orth, by = "rat")[order(-abs(stat))][!duplicated(human)]
  st <- setNames(rk$stat, rk$human)
  g <- rbindlist(lapply(names(SETS), function(cl) {
    f <- suppressWarnings(fgsea(SETS[[cl]], st, minSize = 15, maxSize = 500, nproc = 1, eps = 1e-10)); if (!nrow(f)) return(NULL); f[, padj := p.adjust(pval, "BH")]   # p floored at 1e-10: identity stats are extreme and deeper multilevel sampling is very slow
    data.table(collection = cl, pathway = f$pathway, NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
               leading_edge = sapply(f$leadingEdge, function(le) paste(head(unique(unlist(h2r[le])), 25), collapse = ";")), n_leading = lengths(f$leadingEdge)) }))
  g[, `:=`(contrast = "celltype", celltype = ct)]
  logm(sprintf("%s: %d rats, %d genes, padj<0.05 %d (%d up), pathways padj<0.05 %d", ct, nrow(d), nrow(r), r[padj < 0.05, .N], r[padj < 0.05 & log2FoldChange > 0, .N], g[padj < 0.05, .N]))
  list(de = r, gsea = g)
}
res <- bplapply(sort(unique(gs$celltype)), function(ct) tryCatch(one(ct), error = function(e) { message("FAILED ", ct, ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS))
res <- res[!sapply(res, is.null)]
de <- rbindlist(lapply(res, `[[`, "de")); gsea <- rbindlist(lapply(res, `[[`, "gsea"))
fwrite(de, file.path(out, "de_all_celltype.csv.gz")); fwrite(gsea, file.path(out, "gsea_celltype.csv.gz"))
fits <- de[, .(n_rats_ref = n_rats_ref[1], n_rats_alt = n_rats_alt[1], n_cells = n_cells[1], covariates = covariates[1], n_genes = .N,
               n_up = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE), n_down = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
               pct_p05 = round(100 * mean(pvalue < 0.05, na.rm = TRUE), 1)), by = .(contrast, celltype)]
fwrite(fits, file.path(out, "fits_celltype.csv")); print(fits)

# TF motif identity (RAID25)
Z <- readRDS(file.path(W, "motif/chromvar_jaspar_vert_z.rds")); Z[is.na(Z)] <- 0
mm <- fread(file.path(ex, "meta.csv"))[cell %in% colnames(Z), .(cell, library_id, celltype)]; mm[, library := sub("-2[A-Z0-9]+$", "", library_id)]
mm <- mm[match(colnames(Z), cell)]; mm[, grp := paste(library, celltype, sep = "|")]
g2 <- mm[, .N, by = .(grp, library, celltype)]
A <- sparseMatrix(i = seq_len(nrow(mm)), j = match(mm$grp, g2$grp), x = 1, dims = c(nrow(mm), nrow(g2)))
S <- as.matrix(Z %*% A); colnames(S) <- g2$grp                              # motif z sums per rat x celltype
lt <- sapply(unique(g2$library), function(l) rowSums(S[, g2$grp[g2$library == l], drop = FALSE])); ln <- g2[, .(n = sum(N)), by = library]
mo <- rbindlist(lapply(sort(unique(g2$celltype)), function(ct) {
  d <- g2[celltype == ct & N >= 20]; if (nrow(d) < 3) return(NULL)
  mc <- S[, d$grp, drop = FALSE] / rep(d$N, each = nrow(S)); nr <- ln$n[match(d$library, ln$library)] - d$N
  mr <- (lt[, d$library, drop = FALSE] - S[, d$grp, drop = FALSE]) / rep(nr, each = nrow(S)); D <- mc - mr
  p <- apply(D, 1, function(v) if (sd(v) == 0) NA else t.test(v)$p.value)
  data.table(celltype = ct, motif = rownames(S), n_rats = nrow(d), n_cells = sum(d$N), mean_z_ref = rowMeans(mr), mean_z_alt = rowMeans(mc), effect = rowMeans(D), p = p)
}))
mo[, padj := p.adjust(p, "BH"), by = celltype]
mo <- merge(mo, fread(file.path(ex, "motif_names_jaspar_vert.csv"), select = c("motif", "tf", "family")), by = "motif")
fwrite(mo, file.path(out, "motif_celltype.csv")); print(mo[, .(sig = sum(padj < 0.05, na.rm = TRUE), up = sum(padj < 0.05 & effect > 0, na.rm = TRUE)), by = celltype])
logm("done")
