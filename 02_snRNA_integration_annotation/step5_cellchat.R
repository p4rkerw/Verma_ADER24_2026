
#!/usr/bin/env Rscript
# to run locally:
# SCRATCH1=/mnt/h/scratch
# docker run -it --rm \
# -v /mnt/z/RAID25:$HOME/project/RAID25 \
# -v /mnt/z/ADER24:$HOME/project/ADER24 \
# -v /mnt/h/scratch/RAID25:$HOME/project \
# -v /mnt/g/reference:$HOME/reference \
# --workdir $HOME \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# -v /mnt/h/scratch:$HOME/scratch \
# p4rkerw/sctools:R4.5.1 R

library(Signac) 
library(Seurat) 
library(TFBSTools)
library(patchwork) 
library(motifmatchr) 
library(here) 
library(chromVAR) 
library(future) 
library(openxlsx) 
library(GenomeInfoDb)
library(dplyr)
library(tibble)
library(JASPAR2020)
library(Rsamtools)
library(CellChat)
set.seed(1234)

run_cellchat <- function(seu){

    data.input <- GetAssayData(
        seu,
        assay = "RNA",
        layer = "data"
    )

    meta <- data.frame(
        labels = seu$celltype,
        row.names = colnames(seu),
        samples = seu$library_id
    )

    cellchat <- createCellChat(
        object = data.input,
        meta = meta,
        group.by = "labels"
    )

    cellchat@DB <- CellChatDB.mouse

    cellchat <- subsetData(cellchat)

    future::plan("multicore", workers = 12)

    cellchat <- identifyOverExpressedGenes(cellchat)

    cellchat <- identifyOverExpressedInteractions(cellchat)

    cellchat <- computeCommunProb(
        cellchat,
        type = "truncatedMean",
        trim = 0.1
    )

    cellchat <- filterCommunication(
        cellchat,
        min.cells = 10
    )

    cellchat <- computeCommunProbPathway(cellchat)

    cellchat <- aggregateNet(cellchat)

    cellchat <- netAnalysis_computeCentrality(cellchat)

    return(cellchat)
}

library(future)

plan(multisession, workers = 4)

options(future.globals.maxSize = 80 * 1024^3)   # 80 GB

gex_aggr_prep <- here("project","gex_aggr_prep")
srat <- readRDS(here(gex_aggr_prep,"step2_anno_40.rds"))

srat <- subset(srat, is_vehicle == "TRUE")
cellchat_vehicle <- run_cellchat(srat)

srat <- readRDS(here(gex_aggr_prep,"step2_anno_40.rds"))
srat <- subset(srat, is_din1 == "TRUE")
cellchat_din1 <- run_cellchat(srat)

object.list <- list(
    Vehicle = cellchat_vehicle,
    DIN1 = cellchat_din1
)

cellchat <- mergeCellChat(
    object.list,
    add.names = names(object.list)
)

saveRDS(cellchat, here("project","gex_aggr_prep","step5_cellchat.rds"), compress=FALSE)

compareInteractions(cellchat, show.legend = FALSE)

compareInteractions(
    cellchat,
    measure = "weight",
    show.legend = FALSE
)
