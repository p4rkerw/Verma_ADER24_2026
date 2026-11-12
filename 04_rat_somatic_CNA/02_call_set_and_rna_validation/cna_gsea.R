# CNA-related pathways (GSEA) per study (ADER24, RAID25) and jointly (joint_excl: ADER24 without chr10/12), locked call set.
# Inputs (celltype_de.R): within-celltype CNA vs neutral pseudobulk DE (comparisons any / loss / gain; DESeq2 LRT, paired by
# library) and rat-level CNA burden DE. The LRT statistic is unsigned, so genes are ranked by a signed z = sign(log2FC) x
# qnorm(1 - p/2). Two rankings for the CNA vs neutral comparisons:
#   all   : every tested gene
#   trans : genes whose chromosome is called in < 5% of the compared CNA cells (cis_frac < 0.05), so the copy-number dosage of
#           genes on the called chromosomes cannot create pathway enrichment by chromosome location.
# Quality control: CNA cells are lower-quality nuclei (fewer UMIs). Per scope x celltype, neutral cells only: per library x
# celltype the lowest-UMI 20% of neutral cells vs the other neutral cells (>= 30 neutral cells per library, >= 3 libraries),
# same pseudobulk design (DESeq2 ~ library + group, Wald). Its GSEA marks pathways a low-UMI nucleus alone would produce:
# quality_flag = the same pathway has padj < 0.05 in the same direction in the quality control of that scope x celltype.
# GSEA: fgsea multilevel, MSigDB 2024.1 Hallmark / Reactome / GO:BP via Alliance rat->human orthologs, 15-500 genes, BH per
# analysis x ranking x scope x celltype x collection.
# Output: v1_working/celltype_de/cna_gsea.csv.gz, cna_gsea_summary.csv, quality_control_de.csv.gz
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(fgsea); library(BiocParallel) })
W <- "/work/chasm/cna_analysis/v1_working"; ext <- "/work/chasm/cna_analysis/v1_gex/extract"; out <- file.path(W, "celltype_de")
N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "12")); SC <- c("ADER24", "RAID25", "joint_excl"); logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
set.seed(1105)
orth <- fread(cmd = "zcat /work/reference_link/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz | grep -v '^#'", quote = "")
orth <- unique(orth[Gene1SpeciesTaxonID == "NCBITaxon:10116" & Gene2SpeciesTaxonID == "NCBITaxon:9606" & IsBestScore == "Yes" & IsBestRevScore == "Yes", .(rat = Gene1Symbol, human = Gene2Symbol)])
rd <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, `[`, -(1:2)), sapply(L, `[`, 1)) }
GMT <- "/work/reference_downloads/msigdb"
SETS <- list(Hallmark = rd(file.path(GMT, "h.all.v2024.1.Hs.symbols.gmt")), Reactome = rd(file.path(GMT, "c2.cp.reactome.v2024.1.Hs.symbols.gmt")), GO_BP = rd(file.path(GMT, "c5.go.bp.v2024.1.Hs.symbols.gmt")))
h2r <- split(orth$rat, orth$human)
sz <- function(lfc, p) sign(lfc) * qnorm(1 - pmax(p, 1e-300) / 2)
gsea <- function(gene, stat) {
  rk <- merge(data.table(rat = gene, stat = stat)[is.finite(stat)], orth, by = "rat")[order(-abs(stat))][!duplicated(human)]
  if (nrow(rk) < 500) return(NULL); st <- setNames(rk$stat, rk$human)
  rbindlist(lapply(names(SETS), function(cl) { f <- suppressWarnings(fgsea(SETS[[cl]], st, minSize = 15, maxSize = 500, nproc = 1, eps = 1e-10)); if (!nrow(f)) return(NULL)
    f[, padj := p.adjust(pval, "BH")]
    data.table(collection = cl, pathway = f$pathway, NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
               leading_edge = sapply(f$leadingEdge, function(le) paste(head(unique(unlist(h2r[le])), 25), collapse = ";"))) })) }

# ---- quality control DE (low-UMI vs other neutral cells) ----
md <- fread(file.path(ext, "meta.csv")); md[, lib := sub("-2[A-Z0-9]+$", "", library_id)]; md[, bcr := sub("-.*$", "", barcode)]
cs <- fread(file.path(W, "cell_states.csv.gz"))[chrom_set == "autosomes"]
bmap <- unique(fread(file.path(W, "working_calls.csv.gz"), select = c("library", "bc", "rna_bc"))[, .(library, bc, rna_bc)])
cs <- merge(merge(cs, bmap, by = c("library", "bc")), md[, .(lib, bcr, cell, nCount_RNA)], by.x = c("library", "rna_bc"), by.y = c("lib", "bcr"))
cnt <- readRDS(file.path(ext, "rna_counts_all.rds"))
qjobs <- list()
for (sc in SC) { h <- if (sc == "joint_excl") "excl" else "reliable"; st <- if (sc == "joint_excl") c("ADER24", "RAID25") else sc
  d <- cs[study %in% st & handling == h & cna_state == "neutral"]
  d[, n := .N, by = .(library, celltype)]; d <- d[n >= 30]
  d[, group := fifelse(nCount_RNA <= quantile(nCount_RNA, 0.2), "low", "rest"), by = .(library, celltype)]
  for (ct in unique(d$celltype)) { x <- d[celltype == ct]; if (uniqueN(x$library) >= 3) qjobs[[length(qjobs) + 1]] <- list(sc = sc, ct = ct, x = x[, .(cell, library, group, nCount_RNA)]) } }
cnt <- cnt[, unique(unlist(lapply(qjobs, function(j) j$x$cell)))]; invisible(gc())
logm(length(qjobs), " quality-control jobs")
qde <- function(j) {
  x <- j$x; x[, col := paste(library, group, sep = "|")]; cols <- unique(x$col)
  A <- sparseMatrix(i = match(x$cell, colnames(cnt)), j = match(x$col, cols), x = 1, dims = c(ncol(cnt), length(cols)))
  Y <- as.matrix(cnt %*% A); colnames(Y) <- cols; Y <- Y[rowSums(Y >= 5) >= length(cols) / 2, , drop = FALSE]
  cd <- data.frame(library = factor(make.names(sub("\\|.*", "", cols))), group = factor(sub(".*\\|", "", cols), levels = c("rest", "low")))
  dds <- DESeq(DESeqDataSetFromMatrix(Y, cd, ~ library + group), quiet = TRUE, fitType = "glmGamPoi")
  r <- as.data.table(as.data.frame(results(dds, name = "group_low_vs_rest")), keep.rownames = "gene")
  umi_ratio <- x[, mean(nCount_RNA[group == "low"]) / mean(nCount_RNA[group == "rest"])]
  r[, `:=`(scope = j$sc, celltype = j$ct, umi_ratio = umi_ratio)]; r }
Q <- bplapply(qjobs, function(j) tryCatch(qde(j), error = function(e) { message("FAILED qc ", j$sc, " ", j$ct, ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS))
Q <- rbindlist(Q); fwrite(Q, file.path(out, "quality_control_de.csv.gz")); rm(cnt); invisible(gc())
logm("quality control DE done: ", Q[, uniqueN(paste(scope, celltype))], " scope x celltype")

# ---- GSEA jobs ----
de <- fread(file.path(out, "celltype_gene_de_all.csv.gz"))[scope %in% SC]
bu <- fread(file.path(out, "burden_gene_de_all.csv.gz"))[scope %in% SC]
jobs <- list()
for (k in split(de, by = c("scope", "celltype", "comparison"))) {
  jobs[[length(jobs) + 1]] <- list(analysis = paste0("cna_", k$comparison[1]), ranking = "all", scope = k$scope[1], celltype = k$celltype[1], gene = k$gene, stat = sz(k$log2FoldChange, k$pvalue))
  t <- k[cis_frac < 0.05]; jobs[[length(jobs) + 1]] <- list(analysis = paste0("cna_", k$comparison[1]), ranking = "trans", scope = k$scope[1], celltype = k$celltype[1], gene = t$gene, stat = sz(t$log2FoldChange, t$pvalue)) }
for (k in split(bu, by = c("scope", "celltype"))) jobs[[length(jobs) + 1]] <- list(analysis = "burden", ranking = "all", scope = k$scope[1], celltype = k$celltype[1], gene = k$gene, stat = sz(k$log2FoldChange, k$pvalue))
for (k in split(Q, by = c("scope", "celltype"))) jobs[[length(jobs) + 1]] <- list(analysis = "quality_lowUMI", ranking = "all", scope = k$scope[1], celltype = k$celltype[1], gene = k$gene, stat = k$stat)
logm(length(jobs), " GSEA runs")
G <- bplapply(jobs, function(j) tryCatch({ g <- gsea(j$gene, j$stat); if (is.null(g)) NULL else g[, `:=`(analysis = j$analysis, ranking = j$ranking, scope = j$scope, celltype = j$celltype)] },
  error = function(e) { message("FAILED gsea ", j$analysis, " ", j$scope, " ", j$celltype, ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS))
G <- rbindlist(G)
qc <- G[analysis == "quality_lowUMI" & padj < 0.05, .(scope, celltype, collection, pathway, qc_sign = sign(NES))]
G <- merge(G, qc, by = c("scope", "celltype", "collection", "pathway"), all.x = TRUE)
G[, quality_flag := analysis != "quality_lowUMI" & !is.na(qc_sign) & qc_sign == sign(NES)]; G[, qc_sign := NULL]
fwrite(G, file.path(out, "cna_gsea.csv.gz"))
S <- G[, .(n_sig = sum(padj < 0.05), n_up = sum(padj < 0.05 & NES > 0), n_down = sum(padj < 0.05 & NES < 0), n_sig_not_quality = sum(padj < 0.05 & !quality_flag)),
       by = .(analysis, ranking, scope, celltype)]
fwrite(S, file.path(out, "cna_gsea_summary.csv")); options(width = 200)
print(S[, .(celltypes = .N, n_sig = sum(n_sig), n_sig_not_quality = sum(n_sig_not_quality)), by = .(analysis, ranking, scope)][order(analysis, ranking, scope)])
logm("done")
