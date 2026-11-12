# RAID25 kidney bulk RNA-seq, DCLK1-IN-1 (DIN, G07-L12) vs vehicle (A01-F06), 6 vs 6, compared with the single-cell results.
# Salmon 1.10.3 transcript quants (bulk_rnaseq/salmon_quant, GRCr8 index, Ensembl transcripts) -> genes with tximport and the
# Ensembl GRCr8 release 114 GTF (version-stripped transcript ids). Same model as RAID25-main/bulk_rnaseq2/02_deseq2.R:
# DESeqDataSetFromTximport, ~ sequencing_run + treatment (manifest bulk_rnaseq2/sample_manifest.tsv), genes with >= 10
# counts in >= 6 samples, Wald test. Also: the same model on the 6 rats that have single-nucleus data (A01 C03 F06 G07 I09 L12);
# edgeR QL on the full set; 200 random run-balanced 6 vs 6 relabellings (edgeR QL) to place the real split; sample PCA.
# GSEA: fgsea on the Wald statistic, MSigDB 2024.1 Hallmark / Reactome / GO:BP via Alliance rat->human orthologs.
# Comparison with single cell: Spearman of bulk log2FC with each celltype's snRNA DCLK1-IN-1 log2FC (genes tested in both),
# Hallmark/Reactome NES correlation per celltype, and celltype-marker GSEA (top 200 identity genes per celltype from
# celltype_identity.R, padj < 0.05 and log2FC > 1, ranked by stat) on the bulk ranking: composition shift with treatment.
# Output: v1_working/factor_de/bulk_*.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
.libPaths(c("/work/Rlib_extra", .libPaths()))
suppressPackageStartupMessages({ library(data.table); library(tximport); library(DESeq2); library(edgeR); library(fgsea) })
W <- "/work/chasm/cna_analysis/v1_working"; out <- file.path(W, "factor_de"); B <- "/work/bulk_rnaseq/salmon_quant"
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...); set.seed(1105)
man <- fread("/work/RAID25-main/RAID25-main/bulk_rnaseq2/sample_manifest.tsv")[, .(sample_id, treatment, sequencing_run)]
man[, treatment := factor(treatment, levels = c("Vehicle", "DIN"))]; man[, run := factor(as.integer(factor(sequencing_run)))]
dirs <- list.dirs(B, recursive = FALSE); man[, dir := dirs[match(sample_id, sub("^RAID25_(...)_.*", "\\1", basename(dirs)))]]
stopifnot(!anyNA(man$dir)); files <- setNames(file.path(man$dir, "quant.sf"), man$sample_id)
gtf <- fread(cmd = "zcat /work/reference_link/Rattus_norvegicus.GRCr8.114.gtf.gz | awk -F'\\t' '$3==\"transcript\"' | cut -f9", header = FALSE, sep = "\t", col.names = "a")
gtf[, `:=`(tx = sub('.*transcript_id "([^"]+)".*', "\\1", a), gene_id = sub('.*gene_id "([^"]+)".*', "\\1", a),
           gene_name = fifelse(grepl('gene_name "', a), sub('.*gene_name "([^"]+)".*', "\\1", a), NA_character_),
           biotype = sub('.*gene_biotype "([^"]+)".*', "\\1", a))]
tx2g <- unique(gtf[, .(tx, gene_id)]); ann <- unique(gtf[, .(gene_id, gene_name, biotype)])[!duplicated(gene_id)]
ann[, symbol := fifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name)]
txi <- tximport(files, type = "salmon", tx2gene = tx2g, ignoreTxVersion = TRUE)
logm(nrow(txi$counts), " genes; mapped transcripts in GTF: ", round(100 * mean(sub("\\..*", "", fread(files[1], select = 1)[[1]]) %in% tx2g$tx), 1), "%")
cd <- as.data.frame(man[, .(treatment, run)]); rownames(cd) <- man$sample_id

fit_deseq <- function(samples) {
  k <- man$sample_id %in% samples; t2 <- lapply(txi[c("abundance", "counts", "length")], function(m) m[, k]); t2$countsFromAbundance <- txi$countsFromAbundance
  c2 <- droplevels(cd[k, , drop = FALSE]); des <- if (nlevels(c2$run) > 1 && qr(model.matrix(~ run + treatment, c2))$rank == 3) ~ run + treatment else ~ treatment
  dds <- DESeqDataSetFromTximport(t2, c2, des); dds <- dds[rowSums(counts(dds) >= 10) >= min(6, sum(k) / 2), ]
  dds <- DESeq(dds, quiet = TRUE); r <- as.data.table(as.data.frame(results(dds, contrast = c("treatment", "DIN", "Vehicle"))), keep.rownames = "gene_id")
  list(r = r, dds = dds) }
full <- fit_deseq(man$sample_id); sn6 <- fit_deseq(c("A01", "C03", "F06", "G07", "I09", "L12"))
de <- merge(full$r, ann[, .(gene_id, symbol, biotype)], by = "gene_id", all.x = TRUE)
de <- merge(de, sn6$r[, .(gene_id, log2FoldChange_sn6rats = log2FoldChange, pvalue_sn6rats = pvalue, padj_sn6rats = padj)], by = "gene_id", all.x = TRUE)
logm(sprintf("bulk 6 v 6: %d genes, padj<0.05 %d (%d up), padj<0.1 %d, %% p<0.05 %.1f; 3 v 3 (snRNA rats): padj<0.05 %d, %% p<0.05 %.1f",
  nrow(de), de[padj < 0.05, .N], de[padj < 0.05 & log2FoldChange > 0, .N], de[padj < 0.1, .N], 100 * de[, mean(pvalue < 0.05, na.rm = TRUE)],
  sn6$r[padj < 0.05, .N], 100 * sn6$r[, mean(pvalue < 0.05, na.rm = TRUE)]))

# edgeR QL and run-balanced permutations
cnt <- round(txi$counts); y0 <- DGEList(cnt); keep <- rowSums(cnt >= 10) >= 6; y0 <- calcNormFactors(y0[keep, , keep.lib.sizes = FALSE])
eq <- function(trt) { d <- model.matrix(~ cd$run + trt); y <- estimateDisp(y0, d); t <- glmQLFTest(glmQLFit(y, d, robust = TRUE), coef = 3); t$table$PValue }
pr <- eq(cd$treatment); edger <- data.table(n_fdr05 = sum(p.adjust(pr, "BH") < 0.05), pct_p05 = 100 * mean(pr < 0.05))
r1 <- which(cd$run == levels(cd$run)[1]); r2 <- which(cd$run != levels(cd$run)[1])
perm <- rbindlist(lapply(1:200, function(i) { lab <- rep("A", 12); lab[sample(r1, length(r1) / 2)] <- "B"; lab[sample(r2, length(r2) / 2)] <- "B"
  p <- eq(factor(lab)); data.table(perm = i, pct_p05 = 100 * mean(p < 0.05), n_fdr05 = sum(p.adjust(p, "BH") < 0.05)) }))
perm_rank <- mean(perm$pct_p05 >= edger$pct_p05)
logm(sprintf("edgeR QL: %d FDR<0.05, %.1f%% p<0.05; real split vs 200 run-balanced relabellings: %.0f%% of relabellings give at least as much signal",
             edger$n_fdr05, edger$pct_p05, 100 * perm_rank))
vsd <- vst(full$dds, blind = TRUE); pc <- prcomp(t(assay(vsd)[head(order(-apply(assay(vsd), 1, var)), 2000), ]))
pca <- data.table(sample_id = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2], treatment = cd[rownames(pc$x), "treatment"], run = cd[rownames(pc$x), "run"],
                  in_snrna = rownames(pc$x) %in% c("A01", "C03", "F06", "G07", "I09", "L12"))
ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
sinfo <- data.table(sample_id = man$sample_id, treatment = man$treatment, run = man$run, mapped_reads = colSums(txi$counts),
                    pct_mito = 100 * colSums(txi$counts[ann$symbol[match(rownames(txi$counts), ann$gene_id)] %like% "^Mt-", , drop = FALSE]) / colSums(txi$counts))
sinfo <- merge(sinfo, pca[, .(sample_id, PC1, PC2, in_snrna)], by = "sample_id"); sinfo[, `:=`(pc1_var = ve[1], pc2_var = ve[2])]

# GSEA
orth <- fread(cmd = "zcat /work/reference_link/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz | grep -v '^#'", quote = "")
orth <- unique(orth[Gene1SpeciesTaxonID == "NCBITaxon:10116" & Gene2SpeciesTaxonID == "NCBITaxon:9606" & IsBestScore == "Yes" & IsBestRevScore == "Yes", .(rat = Gene1Symbol, human = Gene2Symbol)])
rd <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, `[`, -(1:2)), sapply(L, `[`, 1)) }
GMT <- "/work/reference_downloads/msigdb"
SETS <- list(Hallmark = rd(file.path(GMT, "h.all.v2024.1.Hs.symbols.gmt")), Reactome = rd(file.path(GMT, "c2.cp.reactome.v2024.1.Hs.symbols.gmt")), GO_BP = rd(file.path(GMT, "c5.go.bp.v2024.1.Hs.symbols.gmt")))
h2r <- split(orth$rat, orth$human)
gsea_of <- function(r, tag) {
  rk <- merge(r[is.finite(stat), .(rat = symbol, stat)], orth, by = "rat")[order(-abs(stat))][!duplicated(human)]; st <- setNames(rk$stat, rk$human)
  rbindlist(lapply(names(SETS), function(cl) { f <- suppressWarnings(fgsea(SETS[[cl]], st, minSize = 15, maxSize = 500, nproc = 1)); f[, padj := p.adjust(pval, "BH")]
    data.table(analysis = tag, collection = cl, pathway = f$pathway, NES = f$NES, pval = f$pval, padj = f$padj, size = f$size,
               leading_edge = sapply(f$leadingEdge, function(le) paste(head(unique(unlist(h2r[le])), 25), collapse = ";")), n_leading = lengths(f$leadingEdge)) })) }
gs_full <- gsea_of(de, "bulk_6v6")
gs_sn6 <- gsea_of(merge(sn6$r, ann[, .(gene_id, symbol)], by = "gene_id"), "bulk_snrna_rats_3v3")
gsea <- rbind(gs_full, gs_sn6)
logm("bulk GSEA padj<0.05: ", gs_full[padj < 0.05, .N], " (Hallmark ", gs_full[collection == "Hallmark" & padj < 0.05, .N], ")")

# comparison with single-cell DCLK1-IN-1 results
sc <- rbind(fread(file.path(out, "de_all.csv.gz"))[contrast == "treatment"], fread(file.path(out, "de_all_noA01.csv.gz")))
sg <- rbind(fread(file.path(out, "gsea.csv.gz"))[contrast == "treatment"], fread(file.path(out, "gsea_noA01.csv.gz")))
bl <- de[!is.na(symbol) & !duplicated(symbol), .(gene = symbol, bulk = log2FoldChange, bulk_stat = stat)]
cmp <- sc[, { m <- merge(.SD[, .(gene, sc = log2FoldChange, sc_stat = stat)], bl, by = "gene"); m <- m[is.finite(sc_stat) & is.finite(bulk_stat)]
  .(n_genes = nrow(m), rho_lfc = cor(m$sc_stat, m$bulk_stat, method = "spearman"), p_rho = suppressWarnings(cor.test(m$sc_stat, m$bulk_stat, method = "spearman")$p.value)) }, by = .(contrast, celltype)]
nes <- merge(sg[collection %in% c("Hallmark", "Reactome"), .(contrast, celltype, collection, pathway, NES_sc = NES)], gs_full[, .(collection, pathway, NES_bulk = NES)], by = c("collection", "pathway"))
ncmp <- nes[, .(n_pathways = .N, rho_nes = cor(NES_sc, NES_bulk, method = "spearman")), by = .(contrast, celltype)]
cmp <- merge(cmp, ncmp, by = c("contrast", "celltype"), all.x = TRUE)
# celltype marker GSEA on the bulk ranking (composition)
if (file.exists(file.path(out, "de_all_celltype.csv.gz"))) {
idn <- fread(file.path(out, "de_all_celltype.csv.gz"))
mk <- idn[padj < 0.05 & log2FoldChange > 1][order(-stat)][, head(gene, 200), by = celltype]; mks <- split(mk$V1, mk$celltype)
stb <- setNames(bl$bulk_stat, bl$gene); stb <- stb[is.finite(stb)]
comp <- suppressWarnings(fgsea(mks, stb, minSize = 15, maxSize = 500, nproc = 1)); comp[, padj := p.adjust(pval, "BH")]
comp <- data.table(celltype = comp$pathway, NES = comp$NES, pval = comp$pval, padj = comp$padj, size = comp$size,
                   leading_edge = sapply(comp$leadingEdge, function(le) paste(head(le, 25), collapse = ";")))
logm("composition (marker GSEA on bulk): ", paste(comp[order(pval)][1:6, sprintf("%s %+.2f (padj %.2g)", celltype, NES, padj)], collapse = "; "))
fwrite(comp, file.path(out, "bulk_composition.csv")); print(comp[order(pval)], digits = 2) }
fwrite(de, file.path(out, "bulk_de.csv.gz")); fwrite(gsea, file.path(out, "bulk_gsea.csv.gz")); fwrite(cmp, file.path(out, "bulk_vs_snrna.csv"))
fwrite(sinfo, file.path(out, "bulk_samples.csv"))
fwrite(data.table(method = c("DESeq2 6v6", "DESeq2 3v3 snRNA rats", "edgeR QL 6v6"), n_padj05 = c(de[padj < 0.05, .N], sn6$r[padj < 0.05, .N], edger$n_fdr05),
                  pct_p05 = c(100 * de[, mean(pvalue < 0.05, na.rm = TRUE)], 100 * sn6$r[, mean(pvalue < 0.05, na.rm = TRUE)], edger$pct_p05),
                  perm_frac_at_least = c(NA, NA, perm_rank)), file.path(out, "bulk_summary.csv"))
options(width = 200); print(cmp[order(contrast, -rho_lfc)], digits = 2)
logm("done")
