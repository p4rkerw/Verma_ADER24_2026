# Genome-wide isoform switching (differential transcript usage, DTU), CKD vs control, PacBio long-read kidney RNA.
# CKD = ADER24 adenine rats (12); control = RAGE24 young Wistar controls (16 + 30 wk, 12 males; age-matched to ADER24).
# Caveat: ADER24 and RAGE24 are different colonies/providers and different sequencing runs, so "CKD vs control" is also a
# batch contrast. Library intron retention (lIR, as in 01_dclk1_isoforms.R) and sex are covariates; an unadjusted run is kept.
# Method: transcripts with CPM >= 1 in >= 6 of the 24 samples, genes with >= 2 such transcripts; limma voomWithQualityWeights,
#   ~ ckd + sex + lIR; diffSplice (transcript vs rest of gene): transcript-level t test (FDR) and gene-level Simes.
#   Isoform fraction (IF) = transcript counts / kept transcripts of the gene, per sample; dIF = mean IF CKD - mean IF control.
#   Switching transcript: FDR < 0.05 and |dIF| >= 0.1. Switching gene: >= 1 switching transcript. Dominant-isoform switch:
#   the most-used transcript differs between groups.
# Annotation: IsoQuant SQANTI-like structural_category / subcategory (intron retention) / coding.
# Outputs: results/switch/dtu_transcripts.csv.gz, dtu_genes.csv, dtu_summary.txt
suppressMessages({ .libPaths(c("/work/Rlib_extra", .libPaths())); library(edgeR); library(limma); library(data.table) })
setwd("/work/ader24_longread"); dir.create("results/switch", showWarnings = FALSE)
cnt <- fread("data/RAGE24_ADER24.discovered_transcript_grouped_counts.tsv"); ids <- cnt[[1]]; cnt <- as.matrix(cnt[, -1]); rownames(cnt) <- ids
t2g <- fread("data/tx2gene.tsv", header = FALSE, col.names = c("tx", "gene", "chr", "start", "end", "strand")); t2g <- unique(t2g, by = "tx")
meta <- fread("data/sample_meta.csv"); meta <- meta[match(colnames(cnt), meta$sample_col)]
meta[, group := ifelse(study == "ADER24", "ADER24", ifelse(age_wks <= 30, "RAGE24_young", "RAGE24_old"))]
sq <- fread("data/RAGE24_ADER24.novel_vs_known.SQANTI-like.tsv"); irtx <- sq[grepl("intron_retention", subcategory), `#isoform`]
meta[, frac_IR := colSums(cnt[rownames(cnt) %in% irtx, ]) / colSums(cnt)]; meta[, lIR := log(frac_IR)]
gene <- t2g$gene[match(rownames(cnt), t2g$tx)]; gene[is.na(gene)] <- rownames(cnt)[is.na(gene)]; names(gene) <- rownames(cnt)

sel <- meta$group %in% c("ADER24", "RAGE24_young"); m <- meta[sel]; m[, ckd := as.integer(group == "ADER24")]
C <- cnt[, sel]; keep <- rowSums(cpm(C) >= 1) >= 6
ng <- table(gene[keep]); keep <- keep & gene %in% names(ng)[ng >= 2]
C <- C[keep, ]; g <- gene[keep]
cat(sprintf("samples: %d CKD, %d control; transcripts tested %d in %d genes\n", sum(m$ckd), sum(!m$ckd), nrow(C), length(unique(g))))

y <- calcNormFactors(DGEList(C)); res <- list()
for (adj in c("IRadj", "unadj")) {
  X <- if (adj == "IRadj") model.matrix(~ ckd + sex + lIR, m) else model.matrix(~ ckd + sex, m)
  v <- voomWithQualityWeights(y, X); fit <- lmFit(v, X)
  ds <- diffSplice(fit, geneid = g, exonid = rownames(C), verbose = FALSE)
  tt <- topSplice(ds, coef = "ckd", test = "t", number = Inf); gs <- topSplice(ds, coef = "ckd", test = "simes", number = Inf)
  res[[adj]] <- list(tx = as.data.table(tt), gene = as.data.table(gs))
}
# isoform fractions
gs_cnt <- rowsum(C, g); IF <- C / gs_cnt[g, ]; IF[!is.finite(IF)] <- NA
ifc <- rowMeans(IF[, m$ckd == 0], na.rm = TRUE); ifk <- rowMeans(IF[, m$ckd == 1], na.rm = TRUE)
lc <- cpm(y, log = TRUE)
tx <- data.table(tx = rownames(C), gene = g, IF_control = ifc, IF_ckd = ifk, dIF = ifk - ifc,
                 logCPM_control = rowMeans(lc[, m$ckd == 0]), logCPM_ckd = rowMeans(lc[, m$ckd == 1]))
a <- res$IRadj$tx[, .(tx = ExonID, t_usage = t, p = P.Value, fdr = FDR)]; u <- res$IRadj$tx[0]
b <- res$unadj$tx[, .(tx = ExonID, p_unadj = P.Value, fdr_unadj = FDR)]
tx <- merge(merge(tx, a, by = "tx", all.x = TRUE), b, by = "tx", all.x = TRUE)
sqa <- sq[, .(tx = `#isoform`, structural_category, subcategory, coding, n_exons = exons, length)]
tx <- merge(tx, sqa, by = "tx", all.x = TRUE)
tx[is.na(structural_category), structural_category := "full-splice_match (reference)"]
tx[, ir := grepl("intron_retention", subcategory)]
tx[, switching := !is.na(fdr) & fdr < 0.05 & abs(dIF) >= 0.1]; tx[, switching_unadj := !is.na(fdr_unadj) & fdr_unadj < 0.05 & abs(dIF) >= 0.1]
dom <- tx[, .(dom_control = tx[which.max(IF_control)], dom_ckd = tx[which.max(IF_ckd)], n_tx = .N,
              max_abs_dIF = max(abs(dIF)), n_switch_tx = sum(switching), n_switch_tx_unadj = sum(switching_unadj),
              mean_logCPM = log2(sum(2^((logCPM_control + logCPM_ckd) / 2)))), by = gene]
dom[, dominant_switch := dom_control != dom_ckd]
gg <- res$IRadj$gene[, .(gene = GeneID, gene_p_simes = P.Value, gene_fdr_simes = FDR)]
genes <- merge(dom, gg, by = "gene", all.x = TRUE); genes[, switching := n_switch_tx > 0]
fwrite(tx[order(fdr)], "results/switch/dtu_transcripts.csv.gz"); fwrite(genes[order(gene_fdr_simes)], "results/switch/dtu_genes.csv")
s <- c(sprintf("genes tested %d; transcripts %d", nrow(genes), nrow(tx)),
       sprintf("switching genes (IR-adjusted): %d (%.1f%%); with dominant-isoform switch: %d", genes[switching == TRUE, .N], 100 * genes[, mean(switching, na.rm = TRUE)], genes[switching & dominant_switch, .N]),
       sprintf("switching genes without IR adjustment: %d", genes[n_switch_tx_unadj > 0, .N]),
       sprintf("gene-level Simes FDR < 0.05: %d", genes[gene_fdr_simes < 0.05, .N]),
       sprintf("switching transcripts: %d gained, %d lost; IR transcripts among gained %.1f%%, lost %.1f%%, all tested %.1f%%",
               tx[switching & dIF > 0, .N], tx[switching & dIF < 0, .N], 100 * tx[switching & dIF > 0, mean(ir)], 100 * tx[switching & dIF < 0, mean(ir)], 100 * tx[, mean(ir)]))
writeLines(s, "results/switch/dtu_summary.txt"); cat(s, sep = "\n")
for (gn in c("Pdgfra", "Dclk1")) { cat("\n", gn, "\n"); print(tx[gene == gn, .(tx, structural_category, IF_control = round(IF_control, 3), IF_ckd = round(IF_ckd, 3), dIF = round(dIF, 3), fdr = signif(fdr, 2), fdr_unadj = signif(fdr_unadj, 2))]) }
