# Manuscript check (2026-10-28): ADER24 injured vs healthy counterparts, pseudobulk per rat, DESeq2 ~ rat + group (paired within rat), fgsea Hallmark.
# Contrasts: IPT (IPT1+2+3) vs PT (PCT+PST); IPT1, IPT2, IPT3 each vs PT; ITAL vs TAL. Rats with >= 20 cells in both groups.
# Output: manuscript/checks/ipt_vs_pt_de.csv.gz, ipt_vs_pt_gsea.csv
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(fgsea) })
ext <- "/work/chasm/cna_analysis/v1_gex/extract"; O <- "/work/manuscript/checks"; set.seed(1)
md <- fread(file.path(ext, "meta.csv"), select = c("cell", "library_id", "celltype")); md <- md[grepl("^ADER24", library_id)]; md[, rat := sub("-KYC.*", "", library_id)]
cnt <- readRDS(file.path(ext, "rna_counts_all.rds")); md <- md[cell %in% colnames(cnt)]
orth <- fread(cmd = "zcat /work/reference_link/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz | grep -v '^#'", quote = "")
orth <- unique(orth[Gene1SpeciesTaxonID == "NCBITaxon:10116" & Gene2SpeciesTaxonID == "NCBITaxon:9606" & IsBestScore == "Yes" & IsBestRevScore == "Yes", .(rat = Gene1Symbol, human = Gene2Symbol)])
rd <- function(f) { L <- strsplit(readLines(f), "\t"); setNames(lapply(L, `[`, -(1:2)), sapply(L, `[`, 1)) }
H <- rd("/work/reference_downloads/msigdb/h.all.v2024.1.Hs.symbols.gmt")
CON <- list(IPT_vs_PT = list(c("IPT1", "IPT2", "IPT3"), c("PCT", "PST")), IPT1_vs_PT = list("IPT1", c("PCT", "PST")), IPT2_vs_PT = list("IPT2", c("PCT", "PST")),
            IPT3_vs_PT = list("IPT3", c("PCT", "PST")), ITAL_vs_TAL = list("ITAL", "TAL"))
de <- list(); gs <- list()
for (nm in names(CON)) {
  a <- md[celltype %in% CON[[nm]][[1]], .(cell, rat, g = "alt")]; b <- md[celltype %in% CON[[nm]][[2]], .(cell, rat, g = "ref")]; x <- rbind(a, b)
  n <- x[, .N, by = .(rat, g)]; ok <- n[N >= 20, .N, by = rat][N == 2, rat]; x <- x[rat %in% ok]; x[, col := paste(rat, g, sep = "|")]; cols <- unique(x$col)
  M <- sparseMatrix(i = match(x$cell, colnames(cnt)), j = match(x$col, cols), x = 1, dims = c(ncol(cnt), length(cols)))
  Y <- as.matrix(cnt %*% M); colnames(Y) <- cols; Y <- Y[rowSums(Y >= 10) >= 3, ]
  cd <- data.frame(rat = factor(sub("\\|.*", "", cols)), g = factor(sub(".*\\|", "", cols), levels = c("ref", "alt")))
  dds <- DESeq(DESeqDataSetFromMatrix(round(Y), cd, ~ rat + g), quiet = TRUE); r <- as.data.table(as.data.frame(results(dds, name = "g_alt_vs_ref")), keep.rownames = "gene")
  r[, `:=`(contrast = nm, n_rats = length(ok))]; de[[nm]] <- r
  rk <- merge(r[is.finite(stat), .(rat = gene, stat)], orth, by = "rat")[order(-abs(stat))][!duplicated(human)]
  f <- fgsea(H, setNames(rk$stat, rk$human), minSize = 15, maxSize = 500, eps = 1e-10); f[, contrast := nm]; gs[[nm]] <- f[, .(contrast, pathway, NES, padj, size)]
  message(nm, ": ", length(ok), " rats, ", sum(r$padj < 0.05, na.rm = TRUE), " DEGs")
}
fwrite(rbindlist(de), file.path(O, "ipt_vs_pt_de.csv.gz")); fwrite(rbindlist(gs), file.path(O, "ipt_vs_pt_gsea.csv"))
