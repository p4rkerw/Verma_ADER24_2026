# Gene expression consequences of CHASM v1 (model1_NB) somatic CNA calls.
# Inputs: extract/ (from 01_extract.R) + cna_states_model1_NB_anno40.csv.gz (from 00_cna_states.py)
# Scopes: RAID25 (multiome; CNA barcodes = GEX barcodes), ADER24 (DEFND-seq; CNA barcodes are ATAC-side and are
# converted to GEX with barcode_conversion_10Xmultiome.csv), and joint (all 22 libraries).
# Celltype = Seurat annotation (step2_anno_40.rds), not the CHASM table label.
# Outputs: results/<scope>/ plus results/scope_comparison_*.csv
suppressPackageStartupMessages({
  library(Matrix); library(data.table); library(DESeq2); library(ggplot2); library(BiocParallel)
})
base <- "/work/chasm/cna_analysis/v1_gex"
ext <- file.path(base, "extract")
res <- file.path(base, "results")
MIN_CELLS <- 10   # min CNA cells and min neutral cells per library x celltype x chrom pseudobulk
N_WORKERS <- 6
SCOPES <- list(RAID25 = "RAID25", ADER24 = "ADER24", joint = c("ADER24", "RAID25"))

## ---- inputs --------------------------------------------------------------
md <- fread(file.path(ext, "meta.csv"))
md[, lib := sub("-2[A-Z0-9]+$", "", library_id)]
md[, bc := sub("-.*$", "", barcode)]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds"))
gc_map <- fread(file.path(ext, "gene_chrom.csv"))
gc_map[, chrom := as.character(chrom)]
# annotation uses GRCr8 RefSeq accessions (NC_086019.1 ...); CHASM uses chr1..chrY
rs <- fread(file.path(ext, "refseq_chrom_map.csv"))
gc_map[, chrom := rs$chrom[match(chrom, rs$refseq)]]
gc_map <- gc_map[!is.na(chrom)]

cna <- fread(file.path(base, "cna_states_model1_NB_anno40.csv.gz"))   # v1 calls rerun with finalized step2_anno_40 labels
cna[, study := substr(library, 1, 6)]
# ADER24 CHASM barcodes come from the DEFND-seq DNA (ATAC-side) reads; map to the paired GEX barcode
conv <- fread("/work/barcode_conversion_10Xmultiome.csv")
cna[, rna_bc := bc]
cna[study == "ADER24", rna_bc := conv$GEX_bc[match(bc, conv$ATAC_bc)]]
cna <- merge(cna, md[, .(lib, bc, cell, celltype_rna = celltype)], by.x = c("library", "rna_bc"), by.y = c("lib", "bc"))
# all celltype grouping/summaries use the finalized Seurat annotation; CHASM's label kept as celltype_chasm
# (ADER24 CHASM labels are an older naming: PT -> PST/PCT, some IPT2 -> IPT3/PEC)
setnames(cna, "celltype", "celltype_chasm")
cna[, celltype := celltype_rna]
link <- cna[chrom == "chr1", .(n_cells = .N, celltype_agreement = mean(celltype_chasm == celltype_rna)), by = .(study, library)]
dir.create(res, showWarnings = FALSE, recursive = TRUE)
fwrite(link, file.path(res, "linked_cells_by_library.csv"))
print(link[, .(libraries = .N, cells = sum(n_cells), celltype_agreement = weighted.mean(celltype_agreement, n_cells)), by = study])

cells <- unique(cna$cell)
cnt <- cnt[, cells]
genes <- intersect(rownames(cnt), gc_map$gene_name)
message("genes with chromosome position: ", length(genes), " / ", nrow(cnt))
gchr <- setNames(gc_map$chrom, gc_map$gene_name)[genes]
chroms <- sort(unique(cna$chrom))
chroms <- chroms[chroms %in% unique(gchr)]
chr_lv <- chroms[order(suppressWarnings(as.numeric(sub("chr", "", chroms))), chroms)]

## ---- 1. chromosome-level dosage per cell (all cells) ----------------------
# share of a cell's UMIs from each chromosome, relative to neutral cells of the same library x celltype
X <- cnt[genes, ]
ind <- sparseMatrix(i = match(gchr, chroms), j = seq_along(genes), x = 1, dims = c(length(chroms), length(genes)),
                    dimnames = list(chroms, NULL))
chr_umi <- as.matrix(ind %*% X)                     # chrom x cell
tot <- colSums(X)
rm(X); invisible(gc())
share <- data.table(cell = rep(colnames(chr_umi), each = length(chroms)), chrom = rep(chroms, ncol(chr_umi)),
                    umi = as.vector(chr_umi), total = rep(tot, each = length(chroms)))
d <- merge(cna[, .(cell, study, library, celltype, celltype_chasm, chrom, state, gamma_ci, read_depth)], share, by = c("cell", "chrom"))
d[, share := umi / total]
d[, ref := sum(umi[state == "neutral"]) / sum(total[state == "neutral"]), by = .(library, celltype, chrom)]
d[, log2_dosage := log2((umi + 0.5) / (total * ref + 0.5))]
fwrite(d, file.path(res, "cell_chrom_rna_dosage.csv.gz"))
pb <- d[, .(umi = sum(umi), total = sum(total), n = .N), by = .(study, library, celltype, chrom, state)]
pbw_all <- dcast(pb, study + library + celltype + chrom ~ state, value.var = c("umi", "total", "n"), fill = 0)
for (s in c("gain", "loss")) {
  pbw_all[, (paste0("log2_ratio_", s)) := ifelse(get(paste0("n_", s)) >= MIN_CELLS & n_neutral >= MIN_CELLS,
          log2((get(paste0("umi_", s)) / get(paste0("total_", s))) / (umi_neutral / total_neutral)), NA_real_)]
}

dosage_scope <- function(scope, studies, out) {
  ds <- d[study %in% studies]
  # per chrom: CNA-state cells vs neutral (cell level, Wilcoxon) + correlation with DNA gamma
  cell_sum <- ds[, {
    n0 <- log2_dosage[state == "neutral"]
    rbindlist(lapply(c("gain", "loss"), function(s) {
      x <- log2_dosage[state == s]
      data.table(state = s, n_cna = length(x), n_neutral = length(n0),
                 median_log2_cna = if (length(x)) median(x) else NA_real_, median_log2_neutral = median(n0),
                 p_wilcox = if (length(x) >= 5) wilcox.test(x, n0)$p.value else NA_real_)
    }))
  }, by = chrom]
  rho <- ds[, .(spearman_rho_gamma_vs_rna = cor(log(gamma_ci), log2_dosage, method = "spearman")), by = chrom]
  cell_sum <- merge(cell_sum, rho, by = "chrom")
  cell_sum[, p_adj := p.adjust(p_wilcox, "BH")]
  fwrite(cell_sum, file.path(out, "chrom_dosage_cell_level_summary.csv"))

  # pseudobulk per library x celltype x chrom: share in CNA cells / share in neutral cells
  pbw <- pbw_all[study %in% studies]
  fwrite(pbw, file.path(out, "chrom_dosage_pseudobulk_lib_celltype.csv"))
  pb_sum <- rbindlist(lapply(c("gain", "loss"), function(s) {
    v <- paste0("log2_ratio_", s)
    pbw[!is.na(get(v)), .(state = s, n_groups = .N, n_libraries = uniqueN(library),
                          mean_log2_ratio = mean(get(v)), median_log2_ratio = median(get(v)),
                          frac_expected_direction = mean(if (s == "gain") get(v) > 0 else get(v) < 0),
                          p_wilcox_signed = if (.N >= 3) wilcox.test(get(v), mu = 0)$p.value else NA_real_), by = chrom]
  }))
  pb_sum[, p_adj := p.adjust(p_wilcox_signed, "BH")]
  setorder(pb_sum, state, chrom)
  fwrite(pb_sum, file.path(out, "chrom_dosage_pseudobulk_summary.csv"))

  set.seed(1)
  pl <- ds[state != "neutral" | runif(.N) < 0.05]   # subsample neutral for plotting
  pl[, chrom := factor(chrom, chr_lv)]; pl[, state := factor(state, c("loss", "neutral", "gain"))]
  p1 <- ggplot(pl, aes(chrom, log2_dosage, fill = state)) +
    geom_hline(data = data.frame(y = c(-1, 0, log2(1.5)), lt = c("dotted", "solid", "dotted")),
               aes(yintercept = y, linetype = I(lt)), colour = "grey50") +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, position = position_dodge(0.8), width = 0.7) +
    coord_cartesian(ylim = c(-2, 1.5)) +
    scale_fill_manual(values = c(loss = "#3b6fb6", neutral = "grey80", gain = "#c8553d")) +
    labs(x = NULL, y = "log2 RNA share vs neutral cells\n(same library x celltype)",
         title = paste0("RNA dosage by CHASM v1 CNA state (", scope, ")"),
         subtitle = "dotted: 1-copy loss (-1) and 1-copy gain (+0.58) in a diploid") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (length(studies) > 1) p1 <- p1 + facet_wrap(~ study, ncol = 1)
  ggsave(file.path(out, "chrom_dosage_by_state.png"), p1, width = 11, height = 4.5 * length(studies), dpi = 200)
  pb_sum[, scope := scope][]
}

## ---- 2. gene-level pseudobulk DE: CNA vs neutral cells, per chrom ---------
# samples = library x celltype x state pseudobulks; design ~ group + state (paired within library x celltype,
# so library/study effects are absorbed by group in the joint scope)
de_one <- function(ch, s, studies) {
  sub <- cna[study %in% studies & chrom == ch & state %in% c(s, "neutral")]
  ok <- sub[, .(nc = sum(state == s), nn = sum(state == "neutral")), by = .(library, celltype)][nc >= MIN_CELLS & nn >= MIN_CELLS]
  if (nrow(ok) < 3) return(NULL)
  sub <- merge(sub, ok[, .(library, celltype)], by = c("library", "celltype"))
  sub[, sample := paste(library, celltype, state, sep = "|")]
  grp <- factor(sub$sample)
  M <- sparseMatrix(i = match(sub$cell, colnames(cnt)), j = as.integer(grp), x = 1,
                    dims = c(ncol(cnt), nlevels(grp)), dimnames = list(NULL, levels(grp)))
  Y <- as.matrix(cnt %*% M)
  cd <- unique(sub[, .(sample, library, celltype, state)])[match(colnames(Y), sample)]
  cd[, group := factor(make.names(paste(library, celltype)))]; cd[, state := factor(state, c("neutral", s))]
  Y <- Y[rowSums(Y >= 10) >= ceiling(ncol(Y) / 2), , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(Y, as.data.frame(cd), ~ group + state)
  dds <- DESeq(dds, quiet = TRUE, fitType = "glmGamPoi", test = "LRT", reduced = ~ group, useT = FALSE)
  # glmGamPoi names the coefficient "stategain"/"stateloss", not "state_gain_vs_neutral"
  r <- as.data.table(as.data.frame(results(dds, name = grep("^state", resultsNames(dds), value = TRUE))), keep.rownames = "gene")
  r[, `:=`(cna_chrom = ch, cna_state = s, n_pairs = nrow(ok), n_libraries = uniqueN(ok$library),
           gene_chrom = gchr[gene], cis = gchr[gene] == ch)]
  r[]
}

de_scope <- function(scope, studies, out) {
  jobs <- CJ(chrom = chroms, state = c("gain", "loss"))
  de <- rbindlist(bplapply(seq_len(nrow(jobs)), function(i) {
    tryCatch(de_one(jobs$chrom[i], jobs$state[i], studies),
             error = function(e) { message("DE ", scope, " ", jobs$chrom[i], " ", jobs$state[i], " failed: ", conditionMessage(e)); NULL })
  }, BPPARAM = MulticoreParam(N_WORKERS)))
  de[is.na(cis), cis := FALSE]
  fwrite(de, file.path(out, "gene_de_cna_vs_neutral_all.csv.gz"))
  fwrite(de[padj < 0.05][order(cna_chrom, cna_state, padj)], file.path(out, "gene_de_cna_vs_neutral_sig.csv"))

  de_sum <- de[!is.na(log2FoldChange), .(
    n_pairs = n_pairs[1], n_libraries = n_libraries[1],
    n_cis_genes = sum(cis), median_lfc_cis = median(log2FoldChange[cis]),
    median_lfc_trans = median(log2FoldChange[!cis]),
    p_cis_vs_trans = if (sum(cis) > 10) wilcox.test(log2FoldChange[cis], log2FoldChange[!cis])$p.value else NA_real_,
    n_sig_cis_up = sum(cis & padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
    n_sig_cis_down = sum(cis & padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
    n_sig_trans = sum(!cis & padj < 0.05, na.rm = TRUE)), by = .(cna_chrom, cna_state)]
  setorder(de_sum, cna_state, cna_chrom)
  fwrite(de_sum, file.path(out, "gene_de_cis_trans_summary.csv"))

  pd <- de[!is.na(log2FoldChange)]
  pd[, cna_chrom := factor(cna_chrom, chr_lv)]
  p2 <- ggplot(pd, aes(cna_chrom, log2FoldChange, fill = cis)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_boxplot(outlier.shape = NA, linewidth = 0.25, position = position_dodge(0.8), width = 0.7) +
    facet_wrap(~ cna_state, ncol = 1) + coord_cartesian(ylim = c(-1.5, 1.5)) +
    scale_fill_manual(values = c(`TRUE` = "#c8553d", `FALSE` = "grey80"), labels = c(`TRUE` = "genes on CNA chrom (cis)", `FALSE` = "other genes (trans)"), name = NULL) +
    labs(x = "chromosome carrying the CNA", y = "pseudobulk log2FC, CNA vs neutral cells",
         title = paste0("Gene-level expression change in cells with CHASM v1 CNA calls (", scope, ")")) +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top")
  ggsave(file.path(out, "gene_lfc_cis_vs_trans.png"), p2, width = 11, height = 6, dpi = 200)
  de_sum[, scope := scope][]
}

## ---- run all scopes -------------------------------------------------------
# RUN_SCOPES env var (comma-separated) reruns a subset; comparison tables are built from all scopes on disk
run_scopes <- if (nzchar(Sys.getenv("RUN_SCOPES"))) strsplit(Sys.getenv("RUN_SCOPES"), ",")[[1]] else names(SCOPES)
for (sc in run_scopes) {
  out <- file.path(res, sc); dir.create(out, showWarnings = FALSE, recursive = TRUE)
  message("== ", sc, ": dosage"); dosage_scope(sc, SCOPES[[sc]], out)
  message("== ", sc, ": DE");     de_scope(sc, SCOPES[[sc]], out)
  message("== ", sc, ": done")
}
pbc <- rbindlist(lapply(names(SCOPES), function(sc) fread(file.path(res, sc, "chrom_dosage_pseudobulk_summary.csv"))[, scope := sc]))
fwrite(dcast(pbc, chrom + state ~ scope, value.var = c("median_log2_ratio", "frac_expected_direction", "p_adj", "n_groups")),
       file.path(res, "scope_comparison_chrom_dosage.csv"))
dec <- rbindlist(lapply(names(SCOPES), function(sc) fread(file.path(res, sc, "gene_de_cis_trans_summary.csv"))[, scope := sc]))
fwrite(dcast(dec, cna_chrom + cna_state ~ scope, value.var = c("median_lfc_cis", "median_lfc_trans", "p_cis_vs_trans", "n_sig_cis_up", "n_sig_cis_down", "n_pairs")),
       file.path(res, "scope_comparison_gene_de.csv"))

writeLines(capture.output(sessionInfo()), file.path(res, "sessionInfo.txt"))
message("done")
