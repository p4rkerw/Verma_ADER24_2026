# Within-celltype gene expression vs somatic CNA (locked v1 working call set, autosomes).
# For each Seurat celltype, compare cells carrying a CNA call with neutral cells of the same celltype and library:
#   comparison any  = cells with any autosomal call (gain and/or loss) vs neutral
#              gain = cells with >= 1 gain call vs neutral;  loss = cells with >= 1 loss call vs neutral
# Pseudobulk per library x celltype x group (>= MIN_CNA called and >= MIN_NEUTRAL neutral cells in that library x celltype),
# DESeq2 ~ library + state (paired within library), LRT vs ~ library; needs >= MIN_LIBS libraries.
# Scopes: ADER24 (reliable: no chr10/12), RAID25 (reliable: with chr10/12), joint_excl, joint_incl (both studies).
# Each gene also gets cis_frac = share of the called cells in the comparison that carry a call (of that comparison's
# direction) on the gene's own chromosome, so dosage (cis) effects can be told apart from trans responses.
# Part 2 (burden): each rat's total somatic CNA burden = % of its cells (all celltypes) with any autosomal call (same
# chr10/12 handling as the scope). Per celltype, all cells of that celltype are pseudobulked per rat (>= MIN_CELLS_BURDEN),
# DESeq2 ~ burden (single study) or ~ study + burden (joint), LRT vs the model without burden; >= MIN_LIBS_BURDEN rats.
# log2FC = change per +1 percentage point of burden (> 0: higher in high-burden rats; < 0: higher in low-burden rats).
# PART=de|burden|both (default both).
# Output: v1_working/celltype_de/celltype_gene_de_all.csv.gz, celltype_gene_de_summary.csv,
#         burden_gene_de_all.csv.gz, burden_gene_de_summary.csv, rat_burden.csv
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(DESeq2); library(BiocParallel) })
# CALLS env (2026-10-26): v1 (default) or v2 / v2p05 / v3 / v3p05 -> reads cell_states_<CALLS>, working_calls_<CALLS>, writes to <dir>_<CALLS>/
CS <- Sys.getenv("CALLS", "v1"); CSFX <- if (CS == "v1") "" else paste0("_", CS)
W <- "/work/chasm/cna_analysis/v1_working"; ext <- "/work/chasm/cna_analysis/v1_gex/extract"
out <- file.path(W, paste0("celltype_de", CSFX)); dir.create(out, showWarnings = FALSE); dir.create(out, showWarnings = FALSE)
MIN_CNA <- 5; MIN_NEUTRAL <- 10; MIN_LIBS <- 3; MIN_CELLS_BURDEN <- 20; MIN_LIBS_BURDEN <- 5; PART <- Sys.getenv("PART", "both"); N_WORKERS <- as.integer(Sys.getenv("N_WORKERS", "12"))
SCOPES <- list(ADER24 = list(st = "ADER24", h = "reliable"), RAID25 = list(st = "RAID25", h = "reliable"),
               joint_excl = list(st = c("ADER24", "RAID25"), h = "excl"), joint_incl = list(st = c("ADER24", "RAID25"), h = "incl"))
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)

md <- fread(file.path(ext, "meta.csv")); md[, lib := sub("-2[A-Z0-9]+$", "", library_id)]; md[, bcr := sub("-.*$", "", barcode)]
cs <- fread(file.path(W, paste0("cell_states", CSFX, ".csv.gz")))[chrom_set == "autosomes"]
wc <- fread(file.path(W, paste0("working_calls", CSFX, ".csv.gz")), select = c("library", "bc", "rna_bc", "chrom", "state", "reliable"))
bmap <- unique(wc[, .(library, bc, rna_bc)])
cs <- merge(cs, bmap, by = c("library", "bc"))
cs <- merge(cs, md[, .(lib, bcr, cell)], by.x = c("library", "rna_bc"), by.y = c("lib", "bcr"))
logm(uniqueN(cs$cell), " cells linked to RNA")
cnt <- readRDS(file.path(ext, "rna_counts_all.rds"))
gc_map <- fread(file.path(ext, "gene_chrom.csv")); rs <- fread(file.path(ext, "refseq_chrom_map.csv"))
gc_map[, chrom := rs$chrom[match(as.character(chrom), rs$refseq)]]; gc_map <- gc_map[!is.na(chrom) & chrom != "chrY"]
genes <- intersect(rownames(cnt), gc_map$gene_name); gchr <- setNames(gc_map$chrom, gc_map$gene_name)[genes]
cnt <- cnt[genes, unique(cs$cell)]; invisible(gc())

# called autosomal chromosomes per cell (for cis_frac), per handling
calls <- wc[state != "neutral" & chrom != "chrX" & chrom != "chrY"]
calls <- merge(calls, unique(cs[, .(library, bc, cell)]), by = c("library", "bc"))
rm(wc); invisible(gc())

one <- function(sc, ct, cmp) {
  S <- SCOPES[[sc]]
  d <- cs[study %in% S$st & handling == S$h & celltype == ct]
  hit <- if (cmp == "any") d$cna_state != "neutral" else if (cmp == "gain") d$n_gain > 0 else d$n_loss > 0
  d[, grp := fifelse(cna_state == "neutral", "neutral", fifelse(hit, "cna", NA_character_))]
  d <- d[!is.na(grp)]
  n <- dcast(d[, .N, by = .(library, grp)], library ~ grp, value.var = "N", fill = 0)
  if (!all(c("cna", "neutral") %in% names(n))) return(NULL)
  libs <- n[cna >= MIN_CNA & neutral >= MIN_NEUTRAL, library]
  if (length(libs) < MIN_LIBS) return(NULL)
  d <- d[library %in% libs]; d[, col := paste0(library, "|", grp)]
  cols <- c(paste0(libs, "|cna"), paste0(libs, "|neutral"))
  M <- sparseMatrix(i = match(d$cell, colnames(cnt)), j = match(d$col, cols), x = 1, dims = c(ncol(cnt), length(cols)))
  Y <- as.matrix(cnt %*% M); colnames(Y) <- cols; rownames(Y) <- rownames(cnt)
  cd <- data.frame(library = factor(make.names(rep(libs, 2))), state = factor(rep(c("cna", "neutral"), each = length(libs)), levels = c("neutral", "cna")))
  keep <- rowSums(Y >= 5) >= max(3, ceiling(ncol(Y) / 2)) & rowMeans(Y) >= 5
  Y <- Y[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(Y, cd, ~ library + state)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE, fitType = "glmGamPoi", test = "LRT", reduced = ~ library, useT = FALSE, minReplicatesForReplace = Inf))
  r <- as.data.table(as.data.frame(results(dds, name = grep("^state", resultsNames(dds), value = TRUE))), keep.rownames = "gene")
  # cis_frac: share of the compared called cells with a call (matching direction) on each gene's chromosome
  cc <- d[grp == "cna", cell]
  cl <- calls[cell %in% cc & (reliable == "True" | reliable == TRUE | S$h == "incl")]
  if (S$h == "excl") cl <- cl[!chrom %in% c("chr10", "chr12")]
  if (cmp != "any") cl <- cl[state == cmp]
  fr <- unique(cl[, .(cell, chrom)])[, .(f = .N / length(cc)), by = chrom]
  r[, `:=`(scope = sc, celltype = ct, comparison = cmp, gene_chrom = gchr[gene], n_libraries = length(libs),
           n_cna_cells = length(cc), n_neutral_cells = sum(d$grp == "neutral"), n_genes_tested = nrow(Y))]
  r[, cis_frac := fr$f[match(gene_chrom, fr$chrom)]]; r[is.na(cis_frac), cis_frac := 0]
  logm(sprintf("%s %s %s: %d libs, %d CNA vs %d neutral cells, %d genes, %d padj<0.05", sc, ct, cmp, length(libs), length(cc),
               sum(d$grp == "neutral"), nrow(Y), sum(r$padj < 0.05, na.rm = TRUE)))
  r[]
}
if (PART %in% c("de", "both")) {
jobs <- CJ(scope = names(SCOPES), celltype = sort(unique(cs$celltype)), comparison = c("any", "gain", "loss"))
res <- rbindlist(bplapply(seq_len(nrow(jobs)), function(i) tryCatch(one(jobs$scope[i], jobs$celltype[i], jobs$comparison[i]),
  error = function(e) { message("FAILED ", paste(jobs[i], collapse = " "), ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS)))
fwrite(res, file.path(out, "celltype_gene_de_all.csv.gz"))
sm <- res[, .(n_libraries = n_libraries[1], n_cna_cells = n_cna_cells[1], n_neutral_cells = n_neutral_cells[1], n_genes_tested = n_genes_tested[1],
              n_up = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE), n_down = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE)),
          by = .(scope, celltype, comparison)]
fwrite(sm, file.path(out, "celltype_gene_de_summary.csv"))
logm("done: ", nrow(sm), " celltype x comparison x scope tests; ", sum(res$padj < 0.05, na.rm = TRUE), " gene rows at padj < 0.05")
}

## ---- part 2: genes associated with rat-level CNA burden, per celltype ----
burden_one <- function(sc, ct, rb) {
  S <- SCOPES[[sc]]
  d <- cs[study %in% S$st & handling == S$h & celltype == ct]
  n <- d[, .N, by = library][N >= MIN_CELLS_BURDEN]
  libs <- n$library
  if (length(libs) < MIN_LIBS_BURDEN) return(NULL)
  d <- d[library %in% libs]
  M <- sparseMatrix(i = match(d$cell, colnames(cnt)), j = match(d$library, libs), x = 1, dims = c(ncol(cnt), length(libs)))
  Y <- as.matrix(cnt %*% M); colnames(Y) <- libs; rownames(Y) <- rownames(cnt)
  b <- rb[match(libs, rb$library)]
  cd <- data.frame(burden = b$burden, study = factor(b$study))
  joint <- length(S$st) > 1 && nlevels(cd$study) > 1
  keep <- rowSums(Y >= 5) >= max(3, ceiling(ncol(Y) / 2)) & rowMeans(Y) >= 5
  Y <- Y[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(Y, cd, if (joint) ~ study + burden else ~ burden)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE, fitType = "glmGamPoi", test = "LRT", reduced = if (joint) ~ study else ~ 1,
                                useT = FALSE, minReplicatesForReplace = Inf))
  r <- as.data.table(as.data.frame(results(dds, name = "burden")), keep.rownames = "gene")
  rng <- diff(range(cd$burden))
  r[, `:=`(scope = sc, celltype = ct, gene_chrom = gchr[gene], n_libraries = length(libs), n_cells = nrow(d),
           burden_min = min(cd$burden), burden_max = max(cd$burden), lfc_range = log2FoldChange * rng, n_genes_tested = nrow(Y))]
  logm(sprintf("burden %s %s: %d rats (burden %.1f-%.1f%%), %d cells, %d genes, %d padj<0.05", sc, ct, length(libs), min(cd$burden),
               max(cd$burden), nrow(d), nrow(Y), sum(r$padj < 0.05, na.rm = TRUE)))
  r[]
}
if (PART %in% c("burden", "both")) {
  rb_all <- cs[, .(n_cells = .N, burden = 100 * mean(cna_state != "neutral")), by = .(study, library, handling)]
  fwrite(rb_all, file.path(out, "rat_burden.csv"))
  jobs <- CJ(scope = names(SCOPES), celltype = sort(unique(cs$celltype)))
  res <- rbindlist(bplapply(seq_len(nrow(jobs)), function(i) tryCatch(
    burden_one(jobs$scope[i], jobs$celltype[i], rb_all[handling == SCOPES[[jobs$scope[i]]]$h]),
    error = function(e) { message("FAILED burden ", paste(jobs[i], collapse = " "), ": ", conditionMessage(e)); NULL }), BPPARAM = MulticoreParam(N_WORKERS)))
  fwrite(res, file.path(out, "burden_gene_de_all.csv.gz"))
  sm <- res[, .(n_libraries = n_libraries[1], n_cells = n_cells[1], burden_min = burden_min[1], burden_max = burden_max[1], n_genes_tested = n_genes_tested[1],
                n_up = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE), n_down = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE)), by = .(scope, celltype)]
  fwrite(sm, file.path(out, "burden_gene_de_summary.csv"))
  logm("burden done: ", nrow(sm), " celltype x scope tests; ", sum(res$padj < 0.05, na.rm = TRUE), " gene rows at padj < 0.05")
}
