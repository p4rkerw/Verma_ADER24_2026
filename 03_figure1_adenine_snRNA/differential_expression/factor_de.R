# Celltype-specific differential expression and GSEA for study factors (all cells of each Seurat step2_anno_40 celltype,
# independent of CNA calls). Pseudobulk = sum of RNA counts per library (= rat) x celltype (>= MIN_CELLS cells).
# Contrasts (DESeq2 Wald on the last term; rats with too few cells of the celltype dropped):
#   treatment : RAID25 (all adenine-fed males, 2 months), ~ treatment, DCLK1-IN-1 vs vehicle (3 vs 3 rats)
#   diet      : ADER24, ~ sex + age + diet, adenine vs control (8 vs 8)
#   sex       : ADER24, ~ diet + age + sex, M vs F
#   age       : ADER24, ~ diet + sex + age, 4 vs 2 months
# A contrast is fitted for a celltype when each level has >= MIN_PER_LEVEL rats. Genes kept if >= 5 counts in >= the smaller
# group size of samples. GSEA: fgsea (multilevel) on the DESeq2 Wald statistic, rat genes mapped to human symbols with the
# Alliance best-score reciprocal orthologs (duplicates: largest |stat|), MSigDB 2024.1 Hallmark, Reactome and GO:BP
# (15-500 genes), BH per celltype x contrast x collection. Expression lookup: mean over rats of log2(CPM + 1) per gene x
# celltype x group (RAID25 vehicle / DCLK1-IN-1; ADER24 control / adenine x F / M).
#   treatment_noA01 : as treatment without vehicle rat A01 (2 vs 3; sensitivity, see CON)
# CONTRASTS (comma list) and TAG (output suffix) run a subset into separate files.
# Output: v1_working/factor_de/ (de_all<TAG>.csv.gz, gsea<TAG>.csv.gz, expr_groups.csv.gz, fits<TAG>.csv)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(fgsea); library(BiocParallel) })
W <- "/work/chasm/cna_analysis/v1_working"; ext <- "/work/chasm/cna_analysis/v1_gex/extract"; out <- file.path(W, "factor_de")
dir.create(out, showWarnings = FALSE); MIN_CELLS <- 10; MIN_PER_LEVEL <- 2; N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "10"))
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

md <- fread(file.path(ext, "meta.csv"), select = c("cell", "library_id", "celltype")); md[, library := sub("-2[A-Z0-9]+$", "", library_id)]
lib <- unique(fread(file.path(W, "tables/library_rates.csv"))[, .(library, study, rat, sex, diet, treatment, age = paste0(age_months, "mo"))])
md <- merge(md, lib, by = "library"); md[, grp := paste(library, celltype, sep = "|")]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds")); md <- md[cell %in% colnames(cnt)]
gs <- md[, .N, by = .(grp, library, celltype)]
A <- sparseMatrix(i = match(md$cell, colnames(cnt)), j = match(md$grp, gs$grp), x = 1, dims = c(ncol(cnt), nrow(gs)))
PB <- as.matrix(cnt %*% A); colnames(PB) <- gs$grp; rm(cnt, A); invisible(gc())
gs <- merge(gs, lib, by = "library", sort = FALSE); gs <- gs[match(colnames(PB), grp)]
logm(nrow(PB), " genes x ", ncol(PB), " library x celltype pseudobulks")

# expression lookup (groups with >= MIN_CELLS cells)
cpm <- log2(t(t(PB) / colSums(PB)) * 1e6 + 1)
gs[, egroup := fifelse(study == "RAID25", paste("RAID25", treatment), paste("ADER24", diet, sex))]
ok <- gs$N >= MIN_CELLS
eg <- gs[ok, .(cols = list(grp), n_rats = .N, n_cells = sum(N)), by = .(celltype, egroup)]
ex <- rbindlist(lapply(seq_len(nrow(eg)), function(i) data.table(gene = rownames(cpm), celltype = eg$celltype[i], egroup = eg$egroup[i],
  log2cpm = rowMeans(cpm[, eg$cols[[i]], drop = FALSE]))))
ex <- ex[, if (max(log2cpm) >= 1) .SD, by = gene]   # gene expressed at >= 1 CPM in some celltype x group
ex[, log2cpm := round(log2cpm, 2)]; fwrite(dcast(ex, gene + celltype ~ egroup, value.var = "log2cpm"), file.path(out, "expr_groups.csv.gz"))
fwrite(eg[, .(celltype, egroup, n_rats, n_cells)], file.path(out, "expr_group_sizes.csv"))
rm(cpm, ex); invisible(gc())

# orthology and gene sets
orth <- fread(cmd = "zcat /work/reference_link/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz | grep -v '^#'", quote = "")
orth <- orth[Gene1SpeciesTaxonID == "NCBITaxon:10116" & Gene2SpeciesTaxonID == "NCBITaxon:9606" & IsBestScore == "Yes" & IsBestRevScore == "Yes", .(rat = Gene1Symbol, human = Gene2Symbol)]
orth <- unique(orth)[rat %in% rownames(PB)]; logm(uniqueN(orth$rat), " rat genes with a human best reciprocal ortholog")
rd <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, `[`, -(1:2)), sapply(L, `[`, 1)) }
GMT <- "/work/reference_downloads/msigdb"
SETS <- list(Hallmark = rd(file.path(GMT, "h.all.v2024.1.Hs.symbols.gmt")), Reactome = rd(file.path(GMT, "c2.cp.reactome.v2024.1.Hs.symbols.gmt")), GO_BP = rd(file.path(GMT, "c5.go.bp.v2024.1.Hs.symbols.gmt")))
h2r <- split(orth$rat, orth$human)

CON <- list(treatment = list(study = "RAID25", var = "treatment", lv = c("vehicle", "DCLK1-IN-1"), cov = character(0)),
            diet = list(study = "ADER24", var = "diet", lv = c("control", "adenine"), cov = c("sex", "age")),
            sex = list(study = "ADER24", var = "sex", lv = c("F", "M"), cov = c("diet", "age")),
            age = list(study = "ADER24", var = "age", lv = c("2mo", "4mo"), cov = c("diet", "sex")),
            # sensitivity: vehicle rat A01 has 2-3x the ribosomal-protein read fraction of the other 5 RAID25 libraries in every celltype
            treatment_noA01 = list(study = "RAID25", var = "treatment", lv = c("vehicle", "DCLK1-IN-1"), cov = character(0), drop = "RAID25-A01-KYC-LN-01"))
SEL <- strsplit(Sys.getenv("CONTRASTS", paste(names(CON), collapse = ",")), ",")[[1]]; TAG <- Sys.getenv("TAG", "")
jobs <- CJ(contrast = intersect(names(CON), SEL), celltype = sort(unique(gs$celltype)))
one <- function(cn, ct) {
  k <- CON[[cn]]; d <- gs[study == k$study & celltype == ct & N >= MIN_CELLS & !library %in% k$drop]
  if (any(table(factor(d[[k$var]], levels = k$lv)) < MIN_PER_LEVEL)) return(NULL)
  cov <- Filter(function(v) uniqueN(d[[v]]) > 1, k$cov)
  cd <- as.data.frame(d[, c(cov, k$var), with = FALSE]); for (v in names(cd)) cd[[v]] <- factor(cd[[v]], levels = if (v == k$var) k$lv else sort(unique(cd[[v]])))
  if (qr(model.matrix(as.formula(paste("~", paste(c(cov, k$var), collapse = "+"))), cd))$rank < length(c(cov, k$var)) + 1) cov <- character(0)
  Y <- PB[, d$grp, drop = FALSE]; nmin <- min(table(cd[[k$var]]))
  Y <- Y[rowSums(Y >= 5) >= nmin, , drop = FALSE]; if (nrow(Y) < 500) return(NULL)
  dds <- DESeqDataSetFromMatrix(Y, cd, as.formula(paste("~", paste(c(cov, k$var), collapse = "+"))))
  dds <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) DESeq(dds, quiet = TRUE, fitType = "mean"))
  r <- as.data.table(as.data.frame(results(dds, contrast = c(k$var, k$lv[2], k$lv[1]))), keep.rownames = "gene")
  r[, `:=`(contrast = cn, celltype = ct, n_rats_ref = sum(cd[[k$var]] == k$lv[1]), n_rats_alt = sum(cd[[k$var]] == k$lv[2]), n_cells = sum(d$N), covariates = paste(cov, collapse = "+"))]
  # GSEA
  rk <- merge(r[is.finite(stat), .(rat = gene, stat)], orth, by = "rat")[order(-abs(stat))][!duplicated(human)]
  st <- setNames(rk$stat, rk$human)
  g <- rbindlist(lapply(names(SETS), function(cl) {
    f <- suppressWarnings(fgsea(SETS[[cl]], st, minSize = 15, maxSize = 500, nproc = 1)); if (!nrow(f)) return(NULL)
    f[, padj := p.adjust(pval, "BH")]
    data.table(collection = cl, pathway = f$pathway, NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
               leading_edge = sapply(f$leadingEdge, function(le) paste(head(unique(unlist(h2r[le])), 25), collapse = ";")), n_leading = lengths(f$leadingEdge)) }))
  g[, `:=`(contrast = cn, celltype = ct)]
  logm(sprintf("%s %s: %d vs %d rats, %d genes, padj<0.05 %d (%d up), pathways padj<0.05 %d", cn, ct, r$n_rats_ref[1], r$n_rats_alt[1], nrow(r),
               r[padj < 0.05, .N], r[padj < 0.05 & log2FoldChange > 0, .N], g[padj < 0.05, .N]))
  list(de = r, gsea = g)
}
res <- bplapply(seq_len(nrow(jobs)), function(i) tryCatch(one(jobs$contrast[i], jobs$celltype[i]),
  error = function(e) { message("FAILED ", jobs$contrast[i], " ", jobs$celltype[i], ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS))
res <- res[!sapply(res, is.null)]
de <- rbindlist(lapply(res, `[[`, "de")); gsea <- rbindlist(lapply(res, `[[`, "gsea"))
fwrite(de, file.path(out, sprintf("de_all%s.csv.gz", TAG))); fwrite(gsea, file.path(out, sprintf("gsea%s.csv.gz", TAG)))
fits <- de[, .(n_rats_ref = n_rats_ref[1], n_rats_alt = n_rats_alt[1], n_cells = n_cells[1], covariates = covariates[1], n_genes = .N,
               n_up = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE), n_down = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
               pct_p05 = round(100 * mean(pvalue < 0.05, na.rm = TRUE), 1)), by = .(contrast, celltype)]
fits <- merge(fits, gsea[, .(n_path_up = sum(padj < 0.05 & NES > 0), n_path_down = sum(padj < 0.05 & NES < 0)), by = .(contrast, celltype)], all.x = TRUE)
fwrite(fits, file.path(out, sprintf("fits%s.csv", TAG))); options(width = 200); print(fits)
logm("done")
