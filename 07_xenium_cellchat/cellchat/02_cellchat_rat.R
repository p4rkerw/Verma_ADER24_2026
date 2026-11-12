# Spatial CellChat per rat on the ADER24 Xenium slide (0054014; Xenium Prime 5K mouse panel -> CellChatDB.mouse directly).
# Groups = the user's 14 cell types (data/meta.csv.gz from 01_prep_meta.py). Coordinates in um (ratio 1, tol 5 = half a ~10 um cell).
# DB: Secreted Signaling + ECM-Receptor + Cell-Cell Contact (non-protein signaling excluded).
# computeCommunProb: truncatedMean trim 0.1, distance.use, interaction.range 250 um, contact.dependent with contact.range 20 um
# (the user's settings in xenium/xenium_cellchat.R). scale.distance = 1 (the user's value). It only multiplies every probability and its
# bootstrap null by one constant (P.spatial = 1 / (distance * scale.distance)), so p-values do not depend on it; summaries rescale to 1.
# (F031 was run first with 0.015, accepted by the step-up loop; its probabilities are rescaled exactly.)
# filterCommunication(min.cells = 50). Usage: Rscript 02_cellchat_rat.R <rat> [n_subsample_for_trial] [scale.distance]
suppressMessages({ library(CellChat); library(Matrix); library(rhdf5); library(data.table) })
args <- commandArgs(TRUE); rat <- args[1]; nsub <- if (length(args) > 1) as.integer(args[2]) else 0; sd_use <- if (length(args) > 2) as.numeric(args[3]) else 1
W <- "/work/ader24_xenium"; set.seed(1)
meta <- fread(file.path(W, "data/meta.csv.gz")); meta[, idx := .I]
F <- file.path(W, "data/step2_xenium_adata_filt.h5ad")
genes <- as.character(h5read(F, "var/_index")); ip <- as.numeric(h5read(F, "layers/counts/indptr"))
sel <- meta[rat_id == rat]$idx; if (nsub > 0) sel <- sort(sample(sel, nsub))
# read only the selected rows of the cells x genes CSR (rows of one rat are contiguous blocks)
rng <- range(sel); a <- ip[rng[1]] + 1; b <- ip[rng[2] + 1]
ind <- h5read(F, "layers/counts/indices", index = list(a:b)); dat <- h5read(F, "layers/counts/data", index = list(a:b))
p <- ip[rng[1]:(rng[2] + 1)] - ip[rng[1]]
M <- sparseMatrix(i = as.integer(ind) + 1L, p = as.integer(p), x = as.numeric(dat), dims = c(length(genes), rng[2] - rng[1] + 1))
M <- M[, sel - rng[1] + 1]; rownames(M) <- genes; mm <- as.data.frame(meta[sel]); rownames(mm) <- colnames(M) <- paste0(rat, "_", mm$idx)
cat(rat, ncol(M), "cells,", nrow(M), "genes\n")
data.input <- normalizeData(M)
mm$samples <- factor(rat); mm$celltype <- factor(mm$celltype)
cc <- createCellChat(object = data.input, meta = mm[, c("celltype", "samples")], group.by = "celltype", datatype = "spatial",
                     coordinates = as.matrix(mm[, c("x", "y")]), spatial.factors = data.frame(ratio = 1, tol = 5))
db <- subsetDB(CellChatDB.mouse, search = c("Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"), key = "annotation")
cc@DB <- db; cc <- subsetData(cc)
future::plan("multicore", workers = 4); options(future.globals.maxSize = 40 * 1024^3)
cc <- identifyOverExpressedGenes(cc); cc <- identifyOverExpressedInteractions(cc, variable.both = FALSE)
# CellChat stops early (before the heavy computation) if the scaled minimum distance is outside [1, 2]; step scale.distance up until accepted
for (sdv in c(sd_use, sd_use * c(2, 5, 10, 50))) {
  res <- tryCatch(computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE, interaction.range = 250, scale.distance = sdv,
                                    contact.dependent = TRUE, contact.range = 20), error = function(e) e)
  if (!inherits(res, "error")) { cc <- res; cat("scale.distance used:", sdv, "\n"); break }
  if (!grepl("scale.distance", conditionMessage(res))) stop(res)
}
if (inherits(res, "error")) stop(res)
if (nsub > 0) quit(save = "no")
cc <- filterCommunication(cc, min.cells = 50); cc <- computeCommunProbPathway(cc); cc <- aggregateNet(cc); cc <- netAnalysis_computeCentrality(cc)
dir.create(file.path(W, "results/cellchat"), showWarnings = FALSE)
saveRDS(cc, file.path(W, sprintf("results/cellchat/cellchat_%s.rds", rat)))
fwrite(subsetCommunication(cc, slot.name = "net"), file.path(W, sprintf("results/cellchat/net_%s.csv.gz", rat)))
fwrite(subsetCommunication(cc, slot.name = "netP"), file.path(W, sprintf("results/cellchat/netP_%s.csv.gz", rat)))
cat("done", rat, "\n")
