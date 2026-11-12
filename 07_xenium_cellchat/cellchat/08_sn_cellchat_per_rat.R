# Per-rat snRNA CellChat for RAID25 (6 rats: vehicle A01/C03/F06, DCLK1-IN-1 G07/I09/L12), so treatment effects on
# communication have rat-level replicates (the pooled step5_cellchat.rds has one network per arm).
# Same settings as RAID25-main/gex_prep/step5_cellchat.R: step2_anno_40 celltypes, CellChatDB.mouse (full),
# truncatedMean trim 0.1, filterCommunication min.cells 10.
# Stage 1 splits the 21 GB Seurat object into small per-rat inputs (run once); stage 2 runs CellChat per rat.
# Outputs (results/sn_per_rat/): input_<lib>.rds, net_all_<lib>.csv.gz (every L-R x pair with prob > 0, with pval),
#   netP_<lib>.csv.gz, done_<lib>.txt
# Run: docker run -d --name sn_cc_rat -v /mnt/h/scratch/RAID25:/work p4rkerw/sctools:R4.5.1 \
#        Rscript /work/ader24_xenium/scripts/08_sn_cellchat_per_rat.R
suppressMessages({ library(Seurat); library(CellChat); library(data.table); library(future) })
O <- "/work/ader24_xenium/results/sn_per_rat"; dir.create(O, showWarnings = FALSE, recursive = TRUE)

libs_file <- file.path(O, "libraries.csv")
if (!file.exists(libs_file)) {
  srat <- readRDS("/work/gex_aggr_prep/step2_anno_40.rds")
  md <- srat@meta.data
  keep <- rownames(md)[md$is_vehicle == "TRUE" | md$is_din1 == "TRUE"]
  srat <- subset(srat, cells = keep)
  DefaultAssay(srat) <- "RNA"
  md <- srat@meta.data
  libs <- sort(unique(md$library_id))
  out <- rbindlist(lapply(libs, function(l) {
    cells <- rownames(md)[md$library_id == l]
    arm <- ifelse(md[cells[1], "is_din1"] == "TRUE", "DIN1", "Vehicle")
    x <- GetAssayData(srat, assay = "RNA", layer = "data")[, cells]
    saveRDS(list(data = x, meta = data.frame(labels = md[cells, "celltype"], samples = l, row.names = cells)),
            file.path(O, sprintf("input_%s.rds", l)))
    data.table(library = l, arm = arm, n_cells = length(cells))
  }))
  fwrite(out, libs_file); print(out)
  rm(srat); invisible(gc())
}

libs <- fread(libs_file)
plan("multicore", workers = 6); options(future.globals.maxSize = 20 * 1024^3)
for (l in libs$library) {
  if (file.exists(file.path(O, sprintf("done_%s.txt", l)))) next
  t0 <- Sys.time()
  inp <- readRDS(file.path(O, sprintf("input_%s.rds", l)))
  cc <- createCellChat(object = inp$data, meta = inp$meta, group.by = "labels")
  cc@DB <- CellChatDB.mouse
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  net <- as.data.table(subsetCommunication(cc, slot.name = "net", thresh = 1))
  fwrite(net, file.path(O, sprintf("net_all_%s.csv.gz", l)))
  fwrite(as.data.table(subsetCommunication(cc, slot.name = "netP", thresh = 1)), file.path(O, sprintf("netP_%s.csv.gz", l)))
  writeLines(sprintf("%s %d rows %.1f min", l, nrow(net), as.numeric(difftime(Sys.time(), t0, units = "mins"))),
             file.path(O, sprintf("done_%s.txt", l)))
  cat(l, "done", nrow(net), "rows\n")
  rm(cc, inp); invisible(gc())
}
cat("all done\n")
