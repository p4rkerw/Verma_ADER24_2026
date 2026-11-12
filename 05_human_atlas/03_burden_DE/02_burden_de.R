# Genes associated with somatic CNA burden, kidney_atlas_99 multiome RNA (gary_multi_only_preprocess_srat.rds, 66 libraries)
# with the final SVD wavelet calls (01_burden_events.py). 2026-10-24.
# Burden group per cell (autosomal events): 0, 1, 2+ -> numeric 0/1/2 (trend term, log2FC per step).
# Pseudobulk per library x cell type x group (group 0 >= 10 cells, groups 1 / 2+ >= 5 cells; library x cell type kept if
# group 0 and >= 1 burden group pass). Cis masking: in each cell, counts of genes inside that cell's own called segments
# (autosomes + chrX) are removed before pseudobulking; DESeq2 normalization factors carry the per gene x sample exposure
# (sum of cell UMI totals of the unmasked cells / sample total) so masked genes are not biased down. The result is a trans
# (non-dosage) association. Nucleus quality covariate q = mean log10 UMIs of the sample's cells (CNA cells have fewer UMIs).
# Per cell type (>= 3 libraries with a burden group): DESeq2 (glmGamPoi) ~ library + q + burden, Wald test on burden.
# Overall: fixed-effect inverse-variance meta-analysis of the per-cell-type burden log2FC (+ number of cell types
# significant up / down). GSEA (fgsea, Hallmark) on the per-cell-type and overall Wald statistics.
# MATCH=1 (2026-10-24): quality-matched controls. The unmatched run showed a nucleus-integrity signature (ribosomal /
# mitochondrial / FTL up, MALAT1 and long nuclear genes down in burden cells across cell types). Within each library x cell
# type, each burden cell (1 or 2+ events) gets its K = 3 nearest group-0 cells (without replacement) on standardized log10 UMIs,
# log10 genes detected, % mitochondrial and % ribosomal-protein UMIs; unmatched group-0 cells are dropped. Outputs ->
# results_matched/ plus balance.csv (cell-level quality by group, before and after matching).
# Outputs (burden_de/results/): de_<celltype>.csv.gz, de_all_celltypes.csv.gz, de_overall_meta.csv.gz, samples.csv, gsea_hallmark.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(data.table); library(DESeq2); library(fgsea); library(BiocParallel) })
K <- "/k"; MATCH <- Sys.getenv("MATCH", "0") == "1"; KNN <- 3; set.seed(1024)
CHAOS <- Sys.getenv("CHAOS", "include")   # exclude: drop flagged chaotic / partial nuclei (data/chaotic_nuclei.csv) before matching
O <- file.path(K, paste0(if (MATCH) "burden_de/results_matched" else "burden_de/results", if (CHAOS == "exclude") "_nochaos" else "")); dir.create(O, showWarnings = FALSE, recursive = TRUE)
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
MIN0 <- 10; MIN1 <- 5; MIN_LIBS <- 3; NC <- 8
# kidney_atlas_202 (2026-11-04): counts come from the per-library RNA store (data/rna_lib/<lib2>.rds; atlas Seurat counts split by library +
# the 103 new KPMP libraries, same gene space) and are read one library at a time (a joint matrix would be ~1.3 B non-zeros).
# DATASET=atlas99 | kpmp_new restricts to one dataset (concordance check); outputs then go to <O>_<dataset>.
RL <- file.path(K, "data/rna_lib"); RCT <- fread(file.path(RL, "celltypes.csv.gz")); DS <- Sys.getenv("DATASET", "")
if (nzchar(DS)) { RCT <- RCT[dataset == DS]; O <- paste0(O, "_", DS); dir.create(O, showWarnings = FALSE, recursive = TRUE) }
rlib <- function(L) readRDS(file.path(RL, paste0(L, ".rds")))
cells <- rbindlist(lapply(unique(RCT$lib2), function(L) { X <- rlib(L); nU <- colSums(X)
  data.table(cell = colnames(X), barcode = tstrsplit(colnames(X), "_", fixed = TRUE)[[1]], lib2 = L, nUMI = nU,
             pct_mt = 100 * colSums(X[grepl("^MT-", rownames(X)), , drop = FALSE]) / nU,
             pct_ribo = 100 * colSums(X[grepl("^RP[LS][0-9XYAP]", rownames(X)), , drop = FALSE]) / nU,
             nGene = colSums(X > 0), malat1 = 100 * X["MALAT1", ] / nU) }))
GENES <- rownames(rlib(RCT$lib2[1])); logm("cells from RNA store: ", nrow(cells), " in ", uniqueN(cells$lib2), " libraries")
# burden table (wavelet library names may carry the KPMP '_single-nuc_expression_matrix' suffix)
B <- fread(file.path(K, "burden_de/data/cell_burden.csv.gz")); B[, lib2 := sub("_single-nuc_expression_matrix", "", library)]
B[, barcode := sub("\\.([0-9]+)$", "-\\1", ID)]
cells <- merge(cells, B[, .(lib2, barcode, library, ID, celltype, n_events)], by = c("lib2", "barcode"))
cells[, grp := pmin(n_events, 2)]
if (CHAOS == "exclude") { FL <- fread(file.path(K, "burden_de/data/chaotic_nuclei.csv")); cells <- cells[!paste(library, ID) %in% FL[, paste(library, ID)]]; logm("after chaotic exclusion: ", nrow(cells)) }
balance <- function(x, tag) x[, .(n = .N, log10_UMI = mean(log10(nUMI)), log10_genes = mean(log10(nGene)), pct_mt = mean(pct_mt),
                                  pct_ribo = mean(pct_ribo), pct_MALAT1 = mean(malat1)), by = .(celltype, grp)][, set := tag]
BAL <- balance(cells, "before")
cells[, stratum := 0L]
if (MATCH) {
  # 1:1 matching per burden group (2+ first, then 1) on standardized log10 UMIs, log10 genes, % mito, % ribosomal, % MALAT1,
  # within library x cell type, without replacement; controls inherit the stratum of the cells they were matched to.
  qz <- function(d) cbind(log10(d$nUMI), log10(d$nGene), d$pct_mt, d$pct_ribo, d$malat1)
  mm <- cells[, {
    X <- qz(.SD); mu <- colMeans(X); sdv <- apply(X, 2, sd); sdv[!is.finite(sdv) | sdv == 0] <- 1; X <- sweep(sweep(X, 2, mu), 2, sdv, "/")
    z0 <- which(grp == 0); avail <- rep(TRUE, length(z0)); outc <- character(0); outs <- integer(0)
    for (gg in c(2L, 1L)) { b <- which(grp == gg); if (!length(b)) next
      outc <- c(outc, cell[b]); outs <- c(outs, rep(gg, length(b)))
      for (i in b[sample.int(length(b))]) { if (!any(avail)) break
        dd <- colSums((t(X[z0[avail], , drop = FALSE]) - X[i, ])^2); ix <- which(avail)[which.min(dd)]
        avail[ix] <- FALSE; outc <- c(outc, cell[z0[ix]]); outs <- c(outs, gg) } }
    list(cell = outc, stratum = outs) }, by = .(lib2, celltype)]
  cells <- merge(cells[, !"stratum"], mm[, .(cell, stratum)], by = "cell"); logm("after matching: ", nrow(cells), " cells")
}
BAL <- rbind(BAL[, grp := as.character(grp)], balance(copy(cells)[, grp := paste0("stratum", stratum, "_grp", grp)], "after")); fwrite(BAL, file.path(O, "balance.csv"))
logm("cells with burden: ", nrow(cells), "; group share: ", paste(round(prop.table(table(cells$grp)), 3), collapse = " "))
# genes with positions
g <- fread(file.path(K, "data/grch38_114_genes.csv.gz"))[chrom %in% paste0("chr", c(1:22, "X"))]
amb <- g[, .(n = uniqueN(chrom)), by = gene_name][n > 1, gene_name]; g <- g[!gene_name %in% amb][!duplicated(gene_name)]
feat <- data.table(feature = GENES, gene_name = sub("\\.[0-9]+$", "", GENES))[!duplicated(gene_name)]
feat <- merge(feat, g[, .(gene_name, chrom, start, end)], by = "gene_name")
logm("genes with positions: ", nrow(feat))
# samples
cells[, sample := paste(lib2, celltype, stratum, grp, sep = "|")]
sc <- cells[, .N, by = .(lib2, celltype, stratum, grp)]
ok <- sc[(grp == 0 & N >= (if (MATCH) MIN1 else MIN0)) | (grp > 0 & N >= MIN1)]
keep_lc <- ok[, .(has0 = any(grp == 0), has1 = any(grp > 0)), by = .(lib2, celltype, stratum)][has0 & has1]
ok <- merge(ok, keep_lc[, .(lib2, celltype, stratum)], by = c("lib2", "celltype", "stratum"))
cells <- cells[paste(lib2, celltype, stratum, grp) %in% ok[, paste(lib2, celltype, stratum, grp)]]
logm("pseudobulk samples: ", uniqueN(cells$sample), "; cells used: ", nrow(cells))
# events for cis masking
E <- fread(file.path(K, "burden_de/data/events.csv.gz")); E[, lib2 := sub("_single-nuc_expression_matrix", "", library)]
E <- merge(E, cells[, .(lib2, ID, cell)], by = c("lib2", "ID"))
gidx <- split(seq_len(nrow(feat)), feat$chrom); gpos <- feat$start
# pseudobulk with masking, per library
PB <- list(); EXPO <- list(); MASKC <- list()
for (L in unique(cells$lib2)) {
  cl <- cells[lib2 == L]; X <- rlib(L)[feat$feature, cl$cell, drop = FALSE]; rownames(X) <- feat$gene_name
  el <- E[lib2 == L]
  if (nrow(el)) {
    ii <- list(); jj <- list()
    for (k in seq_len(nrow(el))) { gi <- gidx[[el$chrom_name[k]]]; gi <- gi[gpos[gi] >= el$start[k] & gpos[gi] < el$end[k]]
      if (length(gi)) { ii[[k]] <- gi; jj[[k]] <- rep(match(el$cell[k], cl$cell), length(gi)) } }
    Mk <- sparseMatrix(i = unlist(ii), j = unlist(jj), x = 1, dims = dim(X)); Mk@x[] <- 1
  } else Mk <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = dim(X))
  Mk <- as(Mk > 0, "dMatrix")
  S <- sparseMatrix(i = seq_len(nrow(cl)), j = match(cl$sample, unique(cl$sample)), x = 1, dimnames = list(NULL, unique(cl$sample)))
  Xm <- X - X * Mk                                              # masked counts
  PB[[L]] <- as.matrix(Xm %*% S)
  tot <- as.vector(cl$nUMI %*% S)                               # sample totals
  EXPO[[L]] <- sweep(as.matrix(-(Mk %*% (cl$nUMI * S))), 2, tot, "+") / rep(tot, each = nrow(X))   # unmasked UMI share
  MASKC[[L]] <- as.matrix(Mk %*% S)                             # masked cells per gene x sample
}
PB <- do.call(cbind, PB); EXPO <- do.call(cbind, EXPO); MASKC <- do.call(cbind, MASKC); rownames(PB) <- rownames(EXPO) <- rownames(MASKC) <- feat$gene_name
smp <- cells[, .(n_cells = .N, q = mean(log10(nUMI)), pct_mt = mean(pct_mt)), by = .(sample, lib2, celltype, stratum, grp)][match(colnames(PB), sample)]
fwrite(smp, file.path(O, "samples.csv")); logm("pseudobulk matrix ", nrow(PB), " x ", ncol(PB))
invisible(gc())
H <- gmtPathways("/r/reference_downloads/msigdb/h.all.v2024.1.Hs.symbols.gmt")
run_ct <- function(ct) {
  of <- file.path(O, paste0("de_", ct, ".csv.gz")); if (Sys.getenv("RESUME", "0") == "1" && file.exists(of)) { logm(ct, ": reusing finished result"); return(fread(of)) }   # 2026-11-05 resume (matching is seeded, so identical)
  sm <- smp[celltype == ct]; libs_b <- sm[grp > 0, uniqueN(lib2)]
  if (libs_b < MIN_LIBS) return(NULL)
  sm <- sm[lib2 %in% sm[grp > 0, unique(lib2)]]
  Y <- round(PB[, sm$sample]); ex <- EXPO[, sm$sample]
  kg <- rowSums(Y >= 5) >= max(3, 0.25 * ncol(Y)); Y <- Y[kg, ]; ex <- ex[kg, ]
  cd <- data.frame(lib = factor(sm$lib2), q = sm$q - mean(sm$q), burden = sm$grp, stratum = factor(sm$stratum), row.names = sm$sample)
  # matched: burden dose vs own matched controls within stratum (dose 0 = control, 1 / 2 = burden group); stratum absorbs
  # the quality level shared by each burden group and its controls
  fm <- if (MATCH && nlevels(cd$stratum) > 1) ~ lib + stratum + q + burden else ~ lib + q + burden
  dds <- DESeqDataSetFromMatrix(Y, cd, fm)
  # size factors from exposure-corrected counts (masked counts / unmasked share), then exposure folded back per gene x
  # sample (estimating size factors on the masked counts and multiplying by the exposure again double-corrects: fixed 2026-10-24)
  sf <- estimateSizeFactorsForMatrix(Y / pmax(ex, 0.05))
  nf <- pmax(ex, 0.05) * rep(sf, each = nrow(ex)); nf <- nf / exp(rowMeans(log(nf)))
  normalizationFactors(dds) <- nf
  dds <- DESeq(dds, fitType = "glmGamPoi", quiet = TRUE)
  r <- as.data.table(as.data.frame(results(dds, name = "burden")), keep.rownames = "gene")
  mc <- MASKC[r$gene, sm[grp > 0, sample], drop = FALSE]; nb <- sum(sm[grp > 0, n_cells])
  r[, `:=`(celltype = ct, cis_frac = rowSums(mc) / nb, n_samples = ncol(Y), n_libs = libs_b,
           n_cells_burden = nb, n_cells_0 = sum(sm[grp == 0, n_cells]))]
  r <- merge(r, feat[, .(gene = gene_name, chrom)], by = "gene", all.x = TRUE)
  fwrite(r, file.path(O, paste0("de_", ct, ".csv.gz"))); logm(ct, ": ", nrow(r), " genes, ", sum(r$padj < 0.05, na.rm = TRUE), " FDR<0.05")
  r
}
cts <- sort(unique(smp$celltype))
res <- bplapply(cts, function(ct) tryCatch(run_ct(ct), error = function(e) { message(ct, " failed: ", conditionMessage(e)); NULL }),
                BPPARAM = MulticoreParam(NC))
D <- rbindlist(res); fwrite(D, file.path(O, "de_all_celltypes.csv.gz"))
# overall: inverse-variance fixed-effect meta-analysis across cell types
M <- D[!is.na(log2FoldChange) & !is.na(lfcSE) & lfcSE > 0, .(
  n_celltypes = .N, lfc_meta = sum(log2FoldChange / lfcSE^2) / sum(1 / lfcSE^2), se_meta = sqrt(1 / sum(1 / lfcSE^2)),
  n_up_fdr05 = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE), n_down_fdr05 = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
  het_Q = { w <- 1 / lfcSE^2; m <- sum(w * log2FoldChange) / sum(w); sum(w * (log2FoldChange - m)^2) },
  cis_frac = mean(cis_frac), chrom = chrom[1]), by = gene]
M[, z := lfc_meta / se_meta][, pvalue := 2 * pnorm(-abs(z))][, padj := p.adjust(pvalue, "BH")][, het_p := pchisq(het_Q, pmax(n_celltypes - 1, 1), lower.tail = FALSE)]
fwrite(M[order(pvalue)], file.path(O, "de_overall_meta.csv.gz")); logm("overall: ", nrow(M), " genes, ", sum(M$padj < 0.05), " FDR<0.05")
# Hallmark GSEA on Wald statistics
G <- rbindlist(c(lapply(split(D, D$celltype), function(x) { st <- setNames(x$stat, x$gene); st <- st[!is.na(st)]
  as.data.table(fgseaMultilevel(H, st, minSize = 15, maxSize = 500))[, celltype := x$celltype[1]] }),
  list(as.data.table(fgseaMultilevel(H, setNames(M$z, M$gene), minSize = 15, maxSize = 500))[, celltype := "OVERALL"])))
G[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]; fwrite(G, file.path(O, "gsea_hallmark.csv")); logm("done")
