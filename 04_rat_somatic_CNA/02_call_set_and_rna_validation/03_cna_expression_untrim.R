# Gene expression consequences of CHASM v1 CNA calls, UNTRIMMED-dispersion model (chasm/model1_calib_real_untrim).
# Inputs: extract/ (01_extract.R), cna_states_model1_calib_real_untrim.csv.gz (00_cna_states.py model1_calib_real_untrim)
# Calls re-derived from p_val_adjust at each threshold: PADJ_LIST (primary 1e-3; sensitivity 0.05, 1e-6); direction from gamma_ci.
# Scopes: RAID25, ADER24 (CHASM ATAC-side barcodes -> GEX via barcode_conversion_10Xmultiome.csv), joint.
# chrY excluded. Celltype = Seurat annotation (step2_anno_40.rds).
# Env CNA_FILE / RES_DIR select another call set / output folder (defaults = the untrimmed run below).
# Outputs: results_untrim/padj<thr>/<scope>/ plus results_untrim/padj<thr>/scope_comparison_*.csv and dose_response_*.csv
# Parallel DESeq2: one BLAS/OpenMP thread per worker (thread oversubscription made the earlier joint run take >3 h);
# every DE job logs start/end time and gene count.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(DESeq2); library(ggplot2); library(BiocParallel)
})
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) { RhpcBLASctl::blas_set_num_threads(1); RhpcBLASctl::omp_set_num_threads(1) }
base <- "/work/chasm/cna_analysis/v1_gex"
ext <- file.path(base, "extract")
CNA_FILE <- Sys.getenv("CNA_FILE", "cna_states_model1_calib_real_untrim.csv.gz")   # e.g. cna_states_model1_gc_untrim.csv.gz
res_root <- file.path(base, Sys.getenv("RES_DIR", "results_untrim"))                # e.g. results_gc_untrim
PADJ_LIST <- as.numeric(strsplit(Sys.getenv("PADJ_LIST", "1e-3,0.05,1e-6"), ",")[[1]])
MIN_CELLS <- 10   # min CNA cells and min neutral cells per library x celltype x chrom pseudobulk
N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "8"))
SCOPES <- list(RAID25 = "RAID25", ADER24 = "ADER24", joint = c("ADER24", "RAID25"))
run_scopes <- if (nzchar(Sys.getenv("RUN_SCOPES"))) strsplit(Sys.getenv("RUN_SCOPES"), ",")[[1]] else names(SCOPES)
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

## ---- inputs --------------------------------------------------------------
md <- fread(file.path(ext, "meta.csv"))
md[, lib := sub("-2[A-Z0-9]+$", "", library_id)]
md[, bc := sub("-.*$", "", barcode)]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds"))
gc_map <- fread(file.path(ext, "gene_chrom.csv"))
gc_map[, chrom := as.character(chrom)]
rs <- fread(file.path(ext, "refseq_chrom_map.csv"))          # GRCr8 RefSeq accession -> chr1..chrY
gc_map[, chrom := rs$chrom[match(chrom, rs$refseq)]]
gc_map <- gc_map[!is.na(chrom)]

cna <- fread(file.path(base, CNA_FILE))
cna <- cna[chrom != "chrY"]
cna[, study := substr(library, 1, 6)]
conv <- fread("/work/barcode_conversion_10Xmultiome.csv")
cna[, rna_bc := bc]
cna[study == "ADER24", rna_bc := conv$GEX_bc[match(bc, conv$ATAC_bc)]]
cna <- merge(cna, md[, .(lib, bc, cell, celltype_rna = celltype)], by.x = c("library", "rna_bc"), by.y = c("lib", "bc"))
setnames(cna, "celltype", "celltype_chasm"); cna[, celltype := celltype_rna]
dir.create(res_root, showWarnings = FALSE, recursive = TRUE)
fwrite(cna[chrom == "chr1", .(n_cells = .N), by = .(study, library)], file.path(res_root, "linked_cells_by_library.csv"))
logm("linked cells: ", uniqueN(cna$cell))

cells <- unique(cna$cell)
cnt <- cnt[, cells]
genes <- intersect(rownames(cnt), gc_map$gene_name)
gchr <- setNames(gc_map$chrom, gc_map$gene_name)[genes]
chroms <- sort(unique(cna$chrom)); chroms <- chroms[chroms %in% unique(gchr)]
chr_lv <- chroms[order(suppressWarnings(as.numeric(sub("chr", "", chroms))), chroms)]

## ---- per-cell chromosome RNA share (threshold-independent) -------------------
gi <- match(gchr, chroms); kg <- !is.na(gi)                  # drops chrY genes (chrY excluded)
X <- cnt[genes[kg], ]
ind <- sparseMatrix(i = gi[kg], j = seq_len(sum(kg)), x = 1, dims = c(length(chroms), sum(kg)), dimnames = list(chroms, NULL))
chr_umi <- as.matrix(ind %*% X); tot <- colSums(X); rm(X); invisible(gc())
share <- data.table(cell = rep(colnames(chr_umi), each = length(chroms)), chrom = rep(chroms, ncol(chr_umi)),
                    umi = as.vector(chr_umi), total = rep(tot, each = length(chroms)))
base_d <- merge(cna[, .(cell, study, library, celltype, chrom, gamma_ci, p_val_adjust)], share, by = c("cell", "chrom"))
rm(share); invisible(gc())

## ---- functions ---------------------------------------------------------------
dosage_scope <- function(d, scope, studies, out) {
  ds <- d[study %in% studies]
  cell_sum <- ds[, {
    n0 <- log2_dosage[state == "neutral"]
    rbindlist(lapply(c("gain", "loss"), function(s) {
      x <- log2_dosage[state == s]
      data.table(state = s, n_cna = length(x), n_neutral = length(n0), median_log2_cna = if (length(x)) median(x) else NA_real_,
                 median_log2_neutral = median(n0), p_wilcox = if (length(x) >= 5) wilcox.test(x, n0)$p.value else NA_real_)
    }))
  }, by = chrom]
  cell_sum[, p_adj := p.adjust(p_wilcox, "BH")]
  fwrite(cell_sum, file.path(out, "chrom_dosage_cell_level_summary.csv"))
  pbw <- pb_wide[study %in% studies]
  fwrite(pbw, file.path(out, "chrom_dosage_pseudobulk_lib_celltype.csv"))
  pb_sum <- rbindlist(lapply(c("gain", "loss"), function(s) {
    v <- paste0("log2_ratio_", s)
    pbw[!is.na(get(v)), .(state = s, n_groups = .N, n_libraries = uniqueN(library), mean_log2_ratio = mean(get(v)),
                          median_log2_ratio = median(get(v)), frac_expected_direction = mean(if (s == "gain") get(v) > 0 else get(v) < 0),
                          p_wilcox_signed = if (.N >= 3) wilcox.test(get(v), mu = 0)$p.value else NA_real_), by = chrom]
  }))
  pb_sum[, p_adj := p.adjust(p_wilcox_signed, "BH")]; setorder(pb_sum, state, chrom)
  fwrite(pb_sum, file.path(out, "chrom_dosage_pseudobulk_summary.csv"))
  set.seed(1)
  pl <- ds[state != "neutral" | runif(.N) < 0.05]
  pl[, chrom := factor(chrom, chr_lv)]; pl[, state := factor(state, c("loss", "neutral", "gain"))]
  p1 <- ggplot(pl, aes(chrom, log2_dosage, fill = state)) +
    geom_hline(data = data.frame(y = c(-1, 0, log2(1.5)), lt = c("dotted", "solid", "dotted")), aes(yintercept = y, linetype = I(lt)), colour = "grey50") +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, position = position_dodge(0.8), width = 0.7) +
    coord_cartesian(ylim = c(-2, 1.5)) + scale_fill_manual(values = c(loss = "#3b6fb6", neutral = "grey80", gain = "#c8553d")) +
    labs(x = NULL, y = "log2 RNA share vs neutral cells\n(same library x celltype)",
         title = paste0("RNA dosage by CHASM v1 (untrimmed) CNA state, padj < ", PADJ, " (", scope, ")"),
         subtitle = "dotted: 1-copy loss (-1) and 1-copy gain (+0.58) in a diploid") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (length(studies) > 1) p1 <- p1 + facet_wrap(~ study, ncol = 1)
  ggsave(file.path(out, "chrom_dosage_by_state.png"), p1, width = 11, height = 4.5 * length(studies), dpi = 200)
}

# Dose response: pseudobulk RNA log2 share per library x celltype x state (>= MIN_CELLS cells), relative to neutral of the
# same library x celltype; per chrom fit lm(log2_share ~ group + copy), copy = -1 (loss), 0 (neutral), +1 (gain).
dose_response <- function(scope, studies) {
  pb <- pb_long[study %in% studies & n >= MIN_CELLS]
  pb[, log2_share := log2(umi / total)]
  pb[, ref := log2_share[state == "neutral"][1], by = .(library, celltype, chrom)]
  pb <- pb[!is.na(ref)]
  pb[, rel := log2_share - ref]; pb[, copy := c(loss = -1, neutral = 0, gain = 1)[state]]
  pb[, group := paste(library, celltype)]
  pb[, .(scope = scope, padj = PADJ,
         n_groups_loss = sum(state == "loss"), n_groups_gain = sum(state == "gain"),
         mean_rel_loss = if (any(state == "loss")) mean(rel[state == "loss"]) else NA_real_,
         mean_rel_gain = if (any(state == "gain")) mean(rel[state == "gain"]) else NA_real_,
         slope_per_copy = {
           if (sum(state != "neutral") >= 3 && uniqueN(copy) >= 2) coef(lm(log2_share ~ group + copy))[["copy"]] else NA_real_ },
         p_slope = {
           if (sum(state != "neutral") >= 3 && uniqueN(copy) >= 2) { f <- summary(lm(log2_share ~ group + copy)); f$coefficients["copy", 4] } else NA_real_ }),
     by = chrom][, monotonic := mean_rel_loss < 0 & mean_rel_gain > 0][, p_slope_adj := p.adjust(p_slope, "BH")][order(match(chrom, chr_lv))]
}

de_one <- function(ch, s, studies) {
  t0 <- Sys.time()
  sub <- cna_t[study %in% studies & chrom == ch & state %in% c(s, "neutral")]
  ok <- sub[, .(nc = sum(state == s), nn = sum(state == "neutral")), by = .(library, celltype)][nc >= MIN_CELLS & nn >= MIN_CELLS]
  if (nrow(ok) < 3) return(NULL)
  sub <- merge(sub, ok[, .(library, celltype)], by = c("library", "celltype"))
  sub[, sample := paste(library, celltype, state, sep = "|")]
  grp <- factor(sub$sample)
  M <- sparseMatrix(i = match(sub$cell, colnames(cnt)), j = as.integer(grp), x = 1, dims = c(ncol(cnt), nlevels(grp)), dimnames = list(NULL, levels(grp)))
  Y <- as.matrix(cnt %*% M)
  cd <- unique(sub[, .(sample, library, celltype, state)])[match(colnames(Y), sample)]
  cd[, group := factor(make.names(paste(library, celltype)))]; cd[, state := factor(state, c("neutral", s))]
  # gene filter: >= 10 counts in >= half (and >= 3) of samples, and mean count >= 10 (drops near-empty genes in small jobs)
  keep <- rowSums(Y >= 10) >= max(3, ceiling(ncol(Y) / 2)) & rowMeans(Y) >= 10
  Y <- Y[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(Y, as.data.frame(cd), ~ group + state)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE, fitType = "glmGamPoi", test = "LRT", reduced = ~ group, useT = FALSE,
                                minReplicatesForReplace = Inf))
  # glmGamPoi names the coefficient "stategain"/"stateloss"
  r <- as.data.table(as.data.frame(results(dds, name = grep("^state", resultsNames(dds), value = TRUE))), keep.rownames = "gene")
  r[, `:=`(cna_chrom = ch, cna_state = s, n_pairs = nrow(ok), n_libraries = uniqueN(ok$library), n_genes_tested = nrow(Y),
           gene_chrom = gchr[gene], cis = gchr[gene] == ch)]
  message(sprintf("%s DE %s %s: %d samples, %d genes, %.0f s", format(Sys.time(), "%H:%M:%S"), ch, s, ncol(Y), nrow(Y),
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  r[]
}

de_scope <- function(scope, studies, out) {
  jobs <- CJ(chrom = chroms, state = c("gain", "loss"))
  de <- rbindlist(bplapply(seq_len(nrow(jobs)), function(i) {
    tryCatch(de_one(jobs$chrom[i], jobs$state[i], studies),
             error = function(e) { message("DE ", scope, " ", jobs$chrom[i], " ", jobs$state[i], " failed: ", conditionMessage(e)); NULL })
  }, BPPARAM = MulticoreParam(N_WORKERS)))
  if (!nrow(de)) { logm(scope, ": no DE jobs had >= 3 library x celltype pairs"); return(invisible(NULL)) }
  de[is.na(cis), cis := FALSE]
  fwrite(de, file.path(out, "gene_de_cna_vs_neutral_all.csv.gz"))
  fwrite(de[padj < 0.05][order(cna_chrom, cna_state, padj)], file.path(out, "gene_de_cna_vs_neutral_sig.csv"))
  de_sum <- de[!is.na(log2FoldChange), .(
    n_pairs = n_pairs[1], n_libraries = n_libraries[1], n_genes_tested = n_genes_tested[1],
    n_cis_genes = sum(cis), median_lfc_cis = median(log2FoldChange[cis]), median_lfc_trans = median(log2FoldChange[!cis]),
    p_cis_vs_trans = if (sum(cis) > 10) wilcox.test(log2FoldChange[cis], log2FoldChange[!cis])$p.value else NA_real_,
    n_sig_cis_up = sum(cis & padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
    n_sig_cis_down = sum(cis & padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
    n_sig_trans = sum(!cis & padj < 0.05, na.rm = TRUE)), by = .(cna_chrom, cna_state)]
  setorder(de_sum, cna_state, cna_chrom)
  fwrite(de_sum, file.path(out, "gene_de_cis_trans_summary.csv"))
  pd <- de[!is.na(log2FoldChange)]; pd[, cna_chrom := factor(cna_chrom, chr_lv)]
  p2 <- ggplot(pd, aes(cna_chrom, log2FoldChange, fill = cis)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, position = position_dodge(0.8), width = 0.7) +
    facet_wrap(~ cna_state, ncol = 1) + coord_cartesian(ylim = c(-1.5, 1.5)) +
    scale_fill_manual(values = c(`TRUE` = "#c8553d", `FALSE` = "grey80"), labels = c(`TRUE` = "genes on CNA chrom (cis)", `FALSE` = "other genes (trans)"), name = NULL) +
    labs(x = "chromosome carrying the CNA", y = "pseudobulk log2FC, CNA vs neutral cells",
         title = paste0("Gene-level expression change, CHASM v1 (untrimmed) padj < ", PADJ, " (", scope, ")")) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
  ggsave(file.path(out, "gene_lfc_cis_vs_trans.png"), p2, width = 11, height = 6, dpi = 200)
}

## ---- run: thresholds x scopes ------------------------------------------------
for (PADJ in PADJ_LIST) {
  tag <- paste0("padj", format(PADJ, scientific = FALSE, drop0trailing = TRUE)); res <- file.path(res_root, tag)
  dir.create(res, showWarnings = FALSE, recursive = TRUE)
  logm("==== threshold ", PADJ)
  cna_t <- cna[, .(cell, study, library, celltype, chrom, state = fifelse(p_val_adjust < PADJ, fifelse(gamma_ci > 1, "gain", "loss"), "neutral"))]
  d <- copy(base_d)[, state := fifelse(p_val_adjust < PADJ, fifelse(gamma_ci > 1, "gain", "loss"), "neutral")]
  d[, ref := sum(umi[state == "neutral"]) / sum(total[state == "neutral"]), by = .(library, celltype, chrom)]
  d[, log2_dosage := log2((umi + 0.5) / (total * ref + 0.5))]
  pb_long <- d[, .(umi = sum(umi), total = sum(total), n = .N), by = .(study, library, celltype, chrom, state)]
  pb_wide <- dcast(pb_long, study + library + celltype + chrom ~ state, value.var = c("umi", "total", "n"), fill = 0)
  for (s in c("gain", "loss")) {
    if (!paste0("n_", s) %in% names(pb_wide)) pb_wide[, (paste0(c("umi_", "total_", "n_"), s)) := 0]
    pb_wide[, (paste0("log2_ratio_", s)) := ifelse(get(paste0("n_", s)) >= MIN_CELLS & n_neutral >= MIN_CELLS,
            log2((get(paste0("umi_", s)) / get(paste0("total_", s))) / (umi_neutral / total_neutral)), NA_real_)]
  }
  dr <- list()
  for (sc in run_scopes) {
    out <- file.path(res, sc); dir.create(out, showWarnings = FALSE, recursive = TRUE)
    logm("== ", sc, ": dosage"); dosage_scope(d, sc, SCOPES[[sc]], out)
    dr[[sc]] <- dose_response(sc, SCOPES[[sc]]); fwrite(dr[[sc]], file.path(out, "dose_response_by_chrom.csv"))
    logm("== ", sc, ": DE");     de_scope(sc, SCOPES[[sc]], out)
    logm("== ", sc, ": done")
  }
  drc <- rbindlist(dr); fwrite(drc, file.path(res, "dose_response_all_scopes.csv"))
  pdr <- copy(drc)[, chrom := factor(chrom, chr_lv)]
  pdr <- melt(pdr, id.vars = c("scope", "chrom"), measure.vars = c("mean_rel_loss", "mean_rel_gain"), variable.name = "state", value.name = "rel")
  pdr[, copy := ifelse(state == "mean_rel_loss", -1, 1)]
  pdr <- rbind(pdr, unique(pdr[, .(scope, chrom, state = "neutral", rel = 0, copy = 0)]))
  p3 <- ggplot(pdr[!is.na(rel)], aes(copy, rel, colour = scope)) + geom_hline(yintercept = 0, colour = "grey70") +
    geom_abline(slope = c(1, 0.58), intercept = 0, linetype = "dotted", colour = "grey50") +
    geom_line() + geom_point(size = 1.2) + facet_wrap(~ chrom, ncol = 7) +
    scale_x_continuous(breaks = c(-1, 0, 1), labels = c("loss", "neutral", "gain")) +
    labs(x = NULL, y = "mean pseudobulk log2 RNA share vs neutral", title = paste0("RNA dose response by chromosome, CHASM v1 (untrimmed) padj < ", PADJ)) +
    theme_bw(base_size = 9)
  ggsave(file.path(res, "dose_response_by_chrom.png"), p3, width = 12, height = 6, dpi = 200)
  sc_ok <- names(SCOPES)[file.exists(file.path(res, names(SCOPES), "gene_de_cis_trans_summary.csv"))]
  if (length(sc_ok)) {
    pbc <- rbindlist(lapply(sc_ok, function(sc) fread(file.path(res, sc, "chrom_dosage_pseudobulk_summary.csv"))[, scope := sc]))
    fwrite(dcast(pbc, chrom + state ~ scope, value.var = c("median_log2_ratio", "frac_expected_direction", "p_adj", "n_groups")), file.path(res, "scope_comparison_chrom_dosage.csv"))
    dec <- rbindlist(lapply(sc_ok, function(sc) fread(file.path(res, sc, "gene_de_cis_trans_summary.csv"))[, scope := sc]))
    fwrite(dcast(dec, cna_chrom + cna_state ~ scope, value.var = c("median_lfc_cis", "median_lfc_trans", "p_cis_vs_trans", "n_sig_cis_up", "n_sig_cis_down", "n_pairs")), file.path(res, "scope_comparison_gene_de.csv"))
  }
}
writeLines(capture.output(sessionInfo()), file.path(res_root, "sessionInfo.txt"))
logm("done")
