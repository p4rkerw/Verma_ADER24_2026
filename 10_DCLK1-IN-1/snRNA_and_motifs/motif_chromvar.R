# chromVAR on the RAID25 ATAC peaks with the JASPAR2020 CORE vertebrate motifs (746; motif_match.R), replacing the 6
# rat-only motifs in step3_allCells_chromVAR.rds. Peak GC = RegionStats GC.percent stored in that object; background peaks
# matched on GC and accessibility (getBackgroundPeaks, 50 iterations); deviations over all 68,206 RAID25 cells.
# Output: v1_working/motif/chromvar_jaspar_vert_{z,dev}.rds (motifs x cells)
suppressPackageStartupMessages({ library(chromVAR); library(SummarizedExperiment); library(Matrix); library(data.table); library(BiocParallel) })
set.seed(1234)
ex <- "/work/chasm/cna_analysis/v1_working/motif/extract"; out <- "/work/chasm/cna_analysis/v1_working/motif"
register(MulticoreParam(as.integer(Sys.getenv("N_WORKERS", "8"))))
X <- readRDS(file.path(ex, "atac_counts.rds")); M <- readRDS(file.path(ex, "peak_motif_jaspar_vert.rds"))
pm <- fread(file.path(ex, "peak_meta.csv"), select = c("GC.percent", "peak"))
stopifnot(identical(rownames(X), rownames(M)))
gc <- pm$GC.percent[match(rownames(X), pm$peak)] / 100
keep <- rowSums(X) > 0 & !is.na(gc)
message(sum(keep), " of ", nrow(X), " peaks kept; ", ncol(X), " cells; ", ncol(M), " motifs")
se <- SummarizedExperiment(assays = list(counts = X[keep, ]), rowData = DataFrame(bias = gc[keep]))
bg <- getBackgroundPeaks(se, niterations = 50)
ann <- SummarizedExperiment(assays = list(motifMatches = M[keep, ] > 0))
t0 <- Sys.time(); dv <- computeDeviations(se, annotations = ann, background_peaks = bg)
message("deviations in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
z <- deviationScores(dv); d <- deviations(dv)
saveRDS(z, file.path(out, "chromvar_jaspar_vert_z.rds")); saveRDS(d, file.path(out, "chromvar_jaspar_vert_dev.rds"))
message("done: ", nrow(z), " motifs x ", ncol(z), " cells; NA fraction ", round(mean(is.na(z)), 4))
