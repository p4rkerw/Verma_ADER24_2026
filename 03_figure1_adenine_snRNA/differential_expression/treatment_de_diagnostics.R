# Is the DCLK1-IN-1 pseudobulk DE (factor_de.R, DESeq2 Wald, 3 vs 3 RAID25 rats) too conservative? Per celltype:
#   1. methods on the same pseudobulks: DESeq2 Wald (as factor_de.R), edgeR quasi-likelihood (filterByExpr, TMM, robust QL),
#      limma-voom with sample quality weights (down-weights an outlying rat); n padj < 0.05 and % of genes with p < 0.05.
#   2. all 10 distinct 3 vs 3 splits of the 6 rats (edgeR QL): does the real treatment split give more signal than random ones?
#   3. biological coefficient of variation (edgeR common BCV) among RAID25 rats vs among ADER24 rats of one diet x sex x age-
#      balanced subset (6 rats), same celltype: how variable are the rats?
#   4. rat-level PCA (log-CPM of the 2,000 most variable genes): PC1 share, |correlation| of PC1/PC2 with arm, most extreme rat.
#   5. p-value histograms (20 bins) per method for the real split.
# Output: v1_working/factor_de/treatment_diagnostics{,_perm,_phist}.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
.libPaths(c("/work/Rlib_extra", .libPaths()))
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(edgeR); library(limma); library(BiocParallel) })
W <- "/work/chasm/cna_analysis/v1_working"; ext <- "/work/chasm/cna_analysis/v1_gex/extract"; out <- file.path(W, "factor_de"); MIN_CELLS <- 10
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
md <- fread(file.path(ext, "meta.csv"), select = c("cell", "library_id", "celltype")); md[, library := sub("-2[A-Z0-9]+$", "", library_id)]
lib <- unique(fread(file.path(W, "tables/library_rates.csv"))[, .(library, study, sex, diet, treatment, age = paste0(age_months, "mo"))])
md <- merge(md, lib, by = "library"); md[, grp := paste(library, celltype, sep = "|")]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds")); md <- md[cell %in% colnames(cnt)]
gs <- md[, .N, by = .(grp, library, celltype)]
A <- sparseMatrix(i = match(md$cell, colnames(cnt)), j = match(md$grp, gs$grp), x = 1, dims = c(ncol(cnt), nrow(gs)))
PB <- as.matrix(cnt %*% A); colnames(PB) <- gs$grp; rm(cnt, A); invisible(gc())
gs <- merge(gs, lib, by = "library", sort = FALSE); gs <- gs[match(colnames(PB), grp)]
splits <- combn(6, 3)[, combn(6, 3)[1, ] == 1, drop = FALSE]   # 10 distinct splits (rat 1 always in group A)

eqr <- function(Y, g) {   # edgeR QL: returns p-values (named by gene)
  y <- DGEList(Y, group = g); keep <- filterByExpr(y, group = g); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  d <- model.matrix(~ g); y <- estimateDisp(y, d); f <- glmQLFit(y, d, robust = TRUE); t <- glmQLFTest(f, coef = 2)
  list(p = t$table$PValue, bcv = sqrt(y$common.dispersion), gene = rownames(y)) }
one <- function(ct) {
  d <- gs[study == "RAID25" & celltype == ct & N >= MIN_CELLS]; d <- d[order(library)]
  if (nrow(d) < 6) return(NULL)
  Y <- PB[, d$grp]; g <- factor(d$treatment, levels = c("vehicle", "DCLK1-IN-1"))
  Yd <- Y[rowSums(Y >= 5) >= 3, ]
  dds <- DESeq(DESeqDataSetFromMatrix(Yd, data.frame(g = g), ~ g), quiet = TRUE)
  rd <- results(dds); e <- eqr(Y, g)
  y <- DGEList(Y); keep <- filterByExpr(y, group = g); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  v <- voomWithQualityWeights(y, model.matrix(~ g)); fv <- eBayes(lmFit(v, model.matrix(~ g))); tv <- topTable(fv, coef = 2, n = Inf, sort.by = "none")
  wts <- setNames(round(v$targets$sample.weights, 2), sub("RAID25-(...).*", "\\1", d$library))
  # permutations (edgeR QL)
  perm <- rbindlist(lapply(seq_len(ncol(splits)), function(k) { gg <- factor(ifelse(seq_len(6) %in% splits[, k], "A", "B")); r <- eqr(Y, gg)
    data.table(split = paste(sub("RAID25-(...).*", "\\1", d$library[splits[, k]]), collapse = "+"), real = all(sort(as.character(g[splits[, k]])) == sort(as.character(g[splits[, k]][1]))) && length(unique(g[splits[, k]])) == 1,
               pct_p05 = 100 * mean(r$p < 0.05), n_fdr05 = sum(p.adjust(r$p, "BH") < 0.05)) }))
  # ADER24 comparison set: 6 control rats (3 F, 3 M) for BCV
  a <- gs[study == "ADER24" & celltype == ct & N >= MIN_CELLS & diet == "control"][order(sex, library)]
  bcv_a <- if (nrow(a) >= 6) { ya <- DGEList(PB[, a$grp]); ka <- filterByExpr(ya, group = a$sex); ya <- calcNormFactors(ya[ka, , keep.lib.sizes = FALSE]); sqrt(estimateDisp(ya, model.matrix(~ factor(a$sex)))$common.dispersion) } else NA
  # PCA
  lc <- cpm(y, log = TRUE); top <- head(order(-apply(lc, 1, var)), 2000); pc <- prcomp(t(lc[top, ]), center = TRUE)
  ve <- pc$sdev^2 / sum(pc$sdev^2); arm <- as.numeric(g == "DCLK1-IN-1")
  ext_rat <- sub("RAID25-(...).*", "\\1", d$library[which.max(abs(scale(pc$x[, 1])))])
  ph <- rbind(data.table(method = "DESeq2", bin = cut(rd$pvalue, seq(0, 1, 0.05), include.lowest = TRUE)), data.table(method = "edgeR_QL", bin = cut(e$p, seq(0, 1, 0.05), include.lowest = TRUE)),
              data.table(method = "voom_qw", bin = cut(tv$P.Value, seq(0, 1, 0.05), include.lowest = TRUE)))[!is.na(bin), .N, by = .(method, bin)][, celltype := ct]
  res <- data.table(celltype = ct, n_cells = sum(d$N),
    deseq2_n = sum(rd$padj < 0.05, na.rm = TRUE), deseq2_pct_p05 = 100 * mean(rd$pvalue < 0.05, na.rm = TRUE), deseq2_disp_median = median(dispersions(dds), na.rm = TRUE),
    edger_n = sum(p.adjust(e$p, "BH") < 0.05), edger_pct_p05 = 100 * mean(e$p < 0.05),
    voom_n = sum(tv$adj.P.Val < 0.05), voom_pct_p05 = 100 * mean(tv$P.Value < 0.05), voom_weights = paste(names(wts), wts, sep = "=", collapse = " "),
    bcv_raid25 = e$bcv, bcv_ader24_control = bcv_a,
    perm_rank_pct_p05 = sum(perm$pct_p05 >= perm$pct_p05[perm$real]), perm_median_pct_p05 = median(perm$pct_p05[!perm$real]),
    pc1_var = ve[1], pc1_cor_arm = abs(cor(pc$x[, 1], arm)), pc2_cor_arm = abs(cor(pc$x[, 2], arm)), pc1_extreme_rat = ext_rat)
  logm(sprintf("%s: DESeq2 %d (%.1f%%), edgeR %d (%.1f%%), voom %d (%.1f%%); BCV %.2f vs ADER24 %.2f; real split rank %d/10; PC1 %.0f%% |r arm| %.2f, extreme %s; weights %s",
               ct, res$deseq2_n, res$deseq2_pct_p05, res$edger_n, res$edger_pct_p05, res$voom_n, res$voom_pct_p05, res$bcv_raid25, res$bcv_ader24_control, res$perm_rank_pct_p05, 100 * res$pc1_var, res$pc1_cor_arm, ext_rat, res$voom_weights))
  list(res = res, perm = perm[, celltype := ct], ph = ph)
}
cts <- sort(unique(gs$celltype))
R <- bplapply(cts, function(ct) tryCatch(one(ct), error = function(e) { message("FAILED ", ct, ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(8))
R <- R[!sapply(R, is.null)]
fwrite(rbindlist(lapply(R, `[[`, "res")), file.path(out, "treatment_diagnostics.csv"))
fwrite(rbindlist(lapply(R, `[[`, "perm")), file.path(out, "treatment_diagnostics_perm.csv"))
fwrite(rbindlist(lapply(R, `[[`, "ph")), file.path(out, "treatment_diagnostics_phist.csv"))
logm("done")
