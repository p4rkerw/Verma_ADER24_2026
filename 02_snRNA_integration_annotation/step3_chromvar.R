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
set.seed(1234)

gex_aggr_prep <- here("project","gex_aggr_prep")
srat <- readRDS(here(gex_aggr_prep,"step2_anno_40.rds"))

# Get a list of motif position frequency matrices from the JASPAR database
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(species = 10116, all_versions = FALSE)  # 10116 for rat
)
#########################
# all cells workflow
DefaultAssay(srat) <- "ATAC"

fasta <- FaFile("reference/GCF_036323735.1_GRCr8_mt.fna")
# indexFa(fasta)

srat <- RegionStats(
  object = srat,
  genome = fasta
)

# add motif information
srat <- AddMotifs(
  object = srat,
  genome = fasta,
  pfm = pfm
)

srat <- RunChromVAR(
  object = srat,
  genome = fasta
)

saveRDS(srat, here(gex_aggr_prep,"step3_allCells_chromVAR.rds"), compress=FALSE)


##########################
# PT only workflow

DefaultAssay(srat) <- "ATAC"
pt <- subset(srat, subset = celltype %in% c("IPT1","IPT2","IPT3","PCT","PST"))

library(Rsamtools)

fasta <- FaFile("reference/GCF_036323735.1_GRCr8_mt.fna")
# indexFa(fasta)

pt <- RegionStats(
  object = pt,
  genome = fasta
)

# add motif information
pt <- AddMotifs(
  object = pt,
  genome = fasta,
  pfm = pfm
)

pt <- RunChromVAR(
  object = pt,
  genome = fasta
)

saveRDS(pt, here(gex_aggr_prep,"step3_PT_chromVAR.rds"), compress=FALSE)

mot <- GetAssayData(pt, assay = "ATAC", layer = "motifs")   # accessibility matrix
motif.names <- mot@motif.names

DefaultAssay(pt) <- "chromvar"
test <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("IPT1","IPT2","IPT3"), is_vehicle == "TRUE" | is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST"), is_vehicle == "TRUE" | is_din1 == "TRUE") %>% pull(srat_barcode) 

ipt_dam <- FindMarkers(
  pt,
  ident.1 = test,
  ident.2 = ref,
  test.use = "wilcox"
  )
motifs_to_genes <- data.frame(gene = unlist(motif.names)) %>% as.data.frame() %>% rownames_to_column(var = "motif")

ipt_dam <- ipt_dam %>% rownames_to_column(var = "motif") %>% left_join(motifs_to_genes, by = "motif")


test <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("IPT2"), is_vehicle == "TRUE" | is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST"), is_vehicle == "TRUE" | is_din1 == "TRUE") %>% pull(srat_barcode) 

ipt2_dam <- FindMarkers(
  pt,
  ident.1 = test,
  ident.2 = ref,
  test.use = "wilcox"
  )
motifs_to_genes <- data.frame(gene = unlist(motif.names)) %>% as.data.frame() %>% rownames_to_column(var = "motif")
ipt2_dam <- ipt2_dam %>% rownames_to_column(var = "motif") %>% left_join(motifs_to_genes, by = "motif")


test <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST","IPT1","IPT2","IPT3"), is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST","IPT1","IPT2","IPT3"), is_vehicle == "TRUE") %>% pull(srat_barcode) 

din1_allPT_dam <- FindMarkers(
  pt,
  ident.1 = test,
  ident.2 = ref,
  test.use = "wilcox"
  )
motifs_to_genes <- data.frame(gene = unlist(motif.names)) %>% as.data.frame() %>% rownames_to_column(var = "motif")

din1_allPT_dam <- din1_allPT_dam %>% rownames_to_column(var = "motif") %>% left_join(motifs_to_genes, by = "motif")


test <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("IPT1","IPT2","IPT3"), is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- pt@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("IPT1","IPT2","IPT3"), is_vehicle == "TRUE") %>% pull(srat_barcode) 

din1_ipt_dam <- FindMarkers(
  pt,
  ident.1 = test,
  ident.2 = ref,
  test.use = "wilcox"
  )
motifs_to_genes <- data.frame(gene = unlist(motif.names)) %>% as.data.frame() %>% rownames_to_column(var = "motif")

din1_ipt_dam <- din1_ipt_dam %>% rownames_to_column(var = "motif") %>% left_join(motifs_to_genes, by = "motif")





