# Celltype-specific TF motif accessibility vs DCLK1-IN-1 treatment (RAID25: 3 DCLK1-IN-1 vs 3 vehicle rats, all adenine-fed
# males). chromVAR deviation z-scores for 746 JASPAR2020 CORE vertebrate motifs (motif_chromvar.R), all cells of each Seurat
# celltype regardless of CNA calls. Per rat x celltype (>= MIN_CELLS cells): mean z, mean FRiP (peak reads / all fragments in
# CHASM's 1 Mb tiles), mean promoter read fraction, mean log2 peak reads. Across rats, OLS mean z ~ treatment
# (model "none", df 4) and ~ treatment + mean FRiP (model "frip", df 3; FRiP was the main technical driver in the IPT1
# follow-up). Effect = DCLK1-IN-1 minus vehicle in z units. Celltype "ALL" = per-rat cell-weighted mean over celltypes.
# BH per celltype x model over motifs. Also the per-rat QC means per celltype and treatment arm.
# Output: v1_working/factor_de/motif_treatment.csv, motif_treatment_qc.csv
suppressPackageStartupMessages({ library(Matrix); library(data.table); library(GenomicRanges) })
W <- "/work/chasm/cna_analysis/v1_working"; ex <- file.path(W, "motif/extract"); out <- file.path(W, "factor_de"); MIN_CELLS <- 20
logm <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
Z <- readRDS(file.path(W, "motif/chromvar_jaspar_vert_z.rds")); Z[is.na(Z)] <- 0
X <- readRDS(file.path(ex, "atac_counts.rds"))[, colnames(Z)]
gtf <- fread(cmd = "zcat /work/reference_link/GCF_036323735.1_GRCr8_genomic.gtf.gz | awk -F'\\t' '$3==\"transcript\"' | cut -f1,4,5,7", header = FALSE, col.names = c("seq", "s", "e", "str"))
tss <- GRanges(gtf$seq, IRanges(ifelse(gtf$str == "+", gtf$s, gtf$e), width = 1))
pm <- do.call(rbind, regmatches(rownames(X), regexec("^(N[CW])-(.+)-([0-9]+)-([0-9]+)$", rownames(X))))
prom <- overlapsAny(GRanges(paste0(pm[, 2], "_", pm[, 3]), IRanges(as.integer(pm[, 4]), as.integer(pm[, 5]))), tss, maxgap = 1000)
tot <- colSums(X); cell <- data.table(cell = colnames(Z), reads = tot, prom_frac = colSums(X[prom, ]) / tot); rm(X); invisible(gc())
md <- fread(file.path(ex, "meta.csv"))[cell %in% colnames(Z), .(cell, library_id, barcode, celltype)]
md[, library := sub("-2[A-Z0-9]+$", "", library_id)]; md[, rna_bc := sub("-.*$", "", barcode)]
cell <- merge(cell, md, by = "cell")
fr <- rbindlist(lapply(unique(cell$library), function(l) { f <- readRDS(sprintf("/work/chasm/fragment_counts/%s/cellx_macs3-aggr_1Mb_region.rds", l))
  data.table(library = l, rna_bc = sub("-.*$", "", colnames(f)), frags = colSums(f)) }))
cell <- merge(cell, fr, by = c("library", "rna_bc"), all.x = TRUE); cell[, frip := pmin(reads / frags, 1)]
trt <- unique(fread(file.path(W, "tables/library_rates.csv"))[study == "RAID25", .(library, treatment)])
cell <- merge(cell, trt, by = "library"); cell[, grp := paste(library, celltype, sep = "|")]
logm(nrow(cell), " RAID25 cells; FRiP available for ", sum(is.finite(cell$frip)))
gs <- cell[, .(N = .N, frip = mean(frip, na.rm = TRUE), prom_frac = mean(prom_frac), log2_reads = mean(log2(reads))), by = .(grp, library, celltype, treatment)][N >= MIN_CELLS]
cell <- cell[grp %in% gs$grp]
A <- sparseMatrix(i = match(cell$cell, colnames(Z)), j = match(cell$grp, gs$grp), x = 1, dims = c(ncol(Z), nrow(gs)))
MZ <- as.matrix(Z %*% A) / rep(gs$N, each = nrow(Z)); colnames(MZ) <- gs$grp
fit <- function(M, d, covs) { D <- cbind(1, d$treatment == "DCLK1-IN-1"); if (length(covs)) D <- cbind(D, as.matrix(d[, ..covs])); df <- nrow(D) - ncol(D)
  if (df < 2 || qr(D)$rank < ncol(D)) return(list(b = rep(NA, nrow(M)), p = rep(NA, nrow(M))))
  XtX <- solve(crossprod(D)); B <- XtX %*% t(D) %*% t(M); R <- t(M) - D %*% B; se <- sqrt(colSums(R^2) / df * XtX[2, 2])
  list(b = B[2, ], p = 2 * pt(-abs(B[2, ] / se), df)) }
res <- list(); qc <- list()
run <- function(M, d, ct) {
  if (sum(d$treatment == "vehicle") < 2 || sum(d$treatment == "DCLK1-IN-1") < 2) return(NULL)
  a <- fit(M, d, character(0)); b <- fit(M, d, "frip")
  veh <- rowMeans(M[, d$treatment == "vehicle", drop = FALSE]); dcl <- rowMeans(M[, d$treatment == "DCLK1-IN-1", drop = FALSE])
  qc[[length(qc) + 1]] <<- d[, .(celltype = ct, n_rats = .N, n_cells = sum(N), frip = mean(frip), prom_frac = mean(prom_frac), log2_reads = mean(log2_reads)), by = treatment]
  data.table(celltype = ct, motif = rownames(M), n_rats_vehicle = sum(d$treatment == "vehicle"), n_rats_dclk = sum(d$treatment == "DCLK1-IN-1"), n_cells = sum(d$N),
             mean_z_vehicle = veh, mean_z_dclk = dcl, effect = a$b, p = a$p, effect_frip = b$b, p_frip = b$p)
}
for (ct in sort(unique(gs$celltype))) { k <- which(gs$celltype == ct); res[[length(res) + 1]] <- run(MZ[, k, drop = FALSE], gs[k], ct) }
rl <- sort(unique(gs$library)); P <- sapply(rl, function(l) { k <- which(gs$library == l); MZ[, k, drop = FALSE] %*% gs$N[k] / sum(gs$N[k]) }); rownames(P) <- rownames(MZ)
pd <- gs[, .(N = sum(N), frip = weighted.mean(frip, N), prom_frac = weighted.mean(prom_frac, N), log2_reads = weighted.mean(log2_reads, N)), by = .(library, treatment)][match(rl, library)]
res[[length(res) + 1]] <- run(P, pd, "ALL")
r <- rbindlist(res); r[, padj := p.adjust(p, "BH"), by = celltype]; r[, padj_frip := p.adjust(p_frip, "BH"), by = celltype]
r <- merge(r, fread(file.path(ex, "motif_names_jaspar_vert.csv"), select = c("motif", "tf", "family")), by = "motif")
fwrite(r, file.path(out, "motif_treatment.csv")); fwrite(rbindlist(qc), file.path(out, "motif_treatment_qc.csv"))
options(width = 200)
print(r[, .(n_cells = n_cells[1], sig = sum(padj < 0.05, na.rm = TRUE), up = sum(padj < 0.05 & effect > 0, na.rm = TRUE), sig_frip = sum(padj_frip < 0.05, na.rm = TRUE),
            pct_p05 = round(100 * mean(p < 0.05, na.rm = TRUE), 1), pct_p05_frip = round(100 * mean(p_frip < 0.05, na.rm = TRUE), 1)), by = celltype])
print(rbindlist(qc)[celltype %in% c("ALL", "FIB", "MONO", "IPT1", "PST", "TAL")], digits = 3)
logm("done")
