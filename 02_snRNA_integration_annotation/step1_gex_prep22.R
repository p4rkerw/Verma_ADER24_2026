#!/usr/bin/env Rscript
# 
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
# <dockerhub-user>/ragemultiome:1.0.4 R

library(Seurat)
library(Signac)
library(ggplot2) # 
library(harmony) #
library(dplyr) # 
library(stringr) #
library(tibble) # 
library(here) # 
library(future) # 
library(BiocParallel)
library(scDblFinder)
library(scCustomize)
library(rtracklayer)
library(data.table)
library(Rsamtools)

set.seed(1234)

#########################################
#########################################
run_doublet_workflow <- function(
  srat,
  outdir,
  dbl_rate = 0.08,
  dbl_rate_sd = 0.05,
  n_cores = 10,
  harmony_dims = 1:30,
  umap_dims = 1:30,
  seed = 1105
) {
  message("=== Step 1: Running scDblFinder ===")

  sce <- as.SingleCellExperiment(srat)

  sce <- scDblFinder(
    sce,
    samples = "library_id",
    removeUnidentifiable = TRUE,
    dbr = dbl_rate,
    dbr.sd = dbl_rate_sd,
    BPPARAM = MulticoreParam(n_cores, RNGseed = seed),
    verbose = TRUE
  )

  # Transfer results back to Seurat
  srat$scDblFinder.class <- sce$scDblFinder.class
  srat$scDblFinder.score <- sce$scDblFinder.score
  rm(sce)

  message("=== Step 2: Per-library QC plots ===")

  Idents(srat) <- "library_id"

  unique_libs <- unique(srat$library_id)

  lapply(unique_libs, function(lib_id) {
    sobj <- subset(srat, idents = lib_id)
    sobj <- NormalizeData(sobj)
    sobj <- FindVariableFeatures(sobj, selection.method = "vst", nfeatures = 2000)
    sobj <- ScaleData(sobj)
    sobj <- RunPCA(sobj)
    sobj <- RunUMAP(sobj, dims = 1:50)

    p1 <- hist(sobj$scDblFinder.score, plot = FALSE)
    p1$density <- p1$counts / sum(p1$counts) * 100

    p2 <- DimPlot(sobj, group.by = "scDblFinder.class") +
      ggtitle(
        "Doublet class",
        paste0(
          "Cell identities: ",
          table(sobj$scDblFinder.class)["singlet"], " singlets and ",
          table(sobj$scDblFinder.class)["doublet"], " doublets"
        )
      )

    p3 <- FeaturePlot(sobj, features = "scDblFinder.score")
    p4 <- VlnPlot(sobj, features = "nFeature_RNA", group.by = "scDblFinder.class")
    p5 <- VlnPlot(sobj, features = "nCount_RNA", group.by = "scDblFinder.class")

    outfile <- file.path(outdir, paste0("step1_doublets.", lib_id, ".pdf"))
    pdf(outfile)
    plot(p1)
    print(p2)
    print(p3)
    print(p4)
    print(p5)
    dev.off()
  })

  message("=== Step 3: Global visualization with Harmony ===")

  srat <- NormalizeData(srat)
  srat <- FindVariableFeatures(srat)
  srat <- ScaleData(srat)
  srat <- RunPCA(srat, verbose = TRUE)

  srat <- RunHarmony(
    srat,
    group.by.vars = "library_id",
    reduction.use = "pca",
    plot_convergence = TRUE
  )

  srat <- FindNeighbors(srat, dims = harmony_dims, reduction = "harmony")
  srat <- FindClusters(srat, resolution = 0.6)
  srat <- RunUMAP(srat, dims = umap_dims, reduction = "harmony")

  Idents(srat) <- "seurat_clusters"

  p1 <- DimPlot(srat, reduction = "umap", label = TRUE, raster = FALSE) +
    ggtitle("Clustering with Harmony Including Doublets")

  p2 <- DimPlot(srat, group.by = "scDblFinder.class", order = TRUE, raster = FALSE) +
    ggtitle("scDblFinder")

  p2.0 <- DimPlot(srat, reduction = "umap", group.by = "scDblFinder.class") +
    theme(legend.position = "none")

  p2.1 <- VlnPlot_scCustom(
    srat,
    features = "nFeature_RNA",
    group.by = "scDblFinder.class",
    pt.size = 0.005,
    raster = FALSE
  )

  p2.2 <- VlnPlot_scCustom(
    srat,
    features = "nCount_RNA",
    group.by = "scDblFinder.class",
    pt.size = 0.005,
    raster = FALSE
  )

  outfile_global <- file.path(outdir, "step1_doublets.pdf")
  pdf(outfile_global)
  p0 <- hist(srat$scDblFinder.score, plot = FALSE)
  p0$density <- p0$counts / sum(p0$counts) * 100
  plot(p0)
  print(list(p1, p2, p2.0, p2.1, p2.2))
  dev.off()

  message("=== Doublet workflow complete ===")
  return(srat)
}
################################################
################################################

# create output and plots directory
gex_aggr_prep <- here("project","gex_aggr_prep")
dir.create(here(gex_aggr_prep,"plots"), recursive=TRUE, showWarnings=FALSE)

# define cellranger aggregation input dir
ader24_aggr_input_dir <- here("project","ADER24","cellranger_aggr_gex","outs")

# load aggregated data from cellranger aggregate matrix and create seurat objects
ader24_counts <- Read10X_h5(here(ader24_aggr_input_dir, "count", "filtered_feature_bc_matrix.h5"))
ader24_aggcsv <- read.csv(here(ader24_aggr_input_dir, "aggregation.csv"))

# load aggregated snRNAseq data from cellranger aggregate matrix and create seurat objects
ader24_srat <- CreateSeuratObject(counts = ader24_counts, min.cells = 10, min.features = 500, project = "RNA")

# add library_ids
ader24_srat$gem <- str_split(rownames(ader24_srat@meta.data), pattern="-", simplify=TRUE)[,2]
gem_to_library_id <- ader24_aggcsv %>% rownames_to_column(var = "gem") %>% dplyr::mutate(library_id = sample_id) %>% dplyr::select(gem, library_id)
meta <- ader24_srat@meta.data %>% rownames_to_column(var = "barcode") %>% left_join(gem_to_library_id, by = "gem")
rownames(meta) <- meta$barcode
ader24_srat@meta.data <- meta

# mitochondrial genes added to rn8
mito_genes <- c("COX1","COX2","COX3","mt-Rnr1","mt-Rnr2","ATP6","ATP8","ND1","ND2","ND3","ND4","ND5","ND6","CYTB")

# Calculate percent.mt
ader24_srat[["percent.mt"]] <- PercentageFeatureSet(ader24_srat, features = mito_genes)

# draw qc plots
dir.create(here(gex_aggr_prep,"plots","ader24"))
pdf(here(gex_aggr_prep,"plots","ader24", "step1_qc.pdf"))
  VlnPlot(object = ader24_srat, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size=0)
  VlnPlot(object = ader24_srat, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "library_id",pt.size=0)
  VlnPlot(object = ader24_srat, features = c("percent.mt", "nCount_RNA"), ncol = 2, group.by = "library_id",pt.size=0)
dev.off()

Q1_count <- quantile(ader24_srat$nCount_RNA, .25)
Q3_count <- quantile(ader24_srat$nCount_RNA, .75)
IQR_count <- IQR(ader24_srat$nCount_RNA)

Q3_mt <- quantile(ader24_srat$percent.mt, .75)
IQR_mt <- IQR(ader24_srat$percent.mt)

#subset data where points value is outside 1.5*IQR of Q1 and Q3
ader24_srat <- subset(ader24_srat, subset = nCount_RNA > (Q1_count - 1.5*IQR_count) & nCount_RNA < (Q3_count + 1.5*IQR_count) & percent.mt < (Q3_mt + 1.5*IQR_mt))

# doublet detection
dir.create(here(gex_aggr_prep, "plots","ader24"))
ader24_srat <- run_doublet_workflow(
  ader24_srat,
  outdir = here(gex_aggr_prep, "plots","ader24"),
  dbl_rate = 0.08,
  dbl_rate_sd = 0.05,
  n_cores = 1
)

saveRDS(ader24_srat, here(gex_aggr_prep, "ader24_srat_gex.rds"), compress=FALSE)

##########################################
##########################################

# define cellranger aggregation input dir
raid25_aggr_input_dir <- here("project","RAID25","cellranger_arc_aggr","RAID25_cellranger_arc_aggr","outs")

# load aggregated data from cellranger aggregate matrix and create seurat objects
raid25_counts <- Read10X_h5(here(raid25_aggr_input_dir, "filtered_feature_bc_matrix.h5"))

raid25_fragpath <- here(raid25_aggr_input_dir, "atac_fragments.tsv.gz")
raid25_aggcsv <- read.csv(here(raid25_aggr_input_dir, "aggr.csv"))

# prepare annotations for fragments
# ---- 1. Import GTF ----
gtf <- rtracklayer::import("reference/GCF_036323735.1_GRCr8_mt.gtf")

# Convert to data.frame for easier manipulation
df <- as.data.frame(gtf)

# ---- 2. Standardize column names ----
# GTFs vary: some use gene_biotype, some use gene_type
if ("gene_type" %in% colnames(df)) {
  df$gene_biotype <- df$gene_type
}

# transcript_id may be missing for gene-level rows
if (!"transcript_id" %in% colnames(df)) {
  df$transcript_id <- NA
}

# ---- 3. Select required columns ----
df2 <- df %>%
  dplyr::select(
    seqnames,
    start,
    end,
    strand,
    type,                # exon, gene, transcript, gap, etc.
    transcript_id,
    gene_id,
    gene,
    gene_biotype
  )

# ---- 4. Convert back to GRanges ----
anno.gr <- GenomicRanges::GRanges(
  seqnames = df2$seqnames,
  ranges   = IRanges(df2$start, df2$end),
  strand   = df2$strand,
  type            = df2$type,
  tx_id           = df2$transcript_id,
  gene_id         = df2$gene_id,
  gene_name       = df2$gene,
  gene_biotype    = df2$gene_biotype
)

anno.gr

# create a Seurat object containing the RNA data
raid25_srat <- CreateSeuratObject(
  counts = raid25_counts$`Gene Expression`,
  assay = "RNA"
)

# add library_id
raid25_srat$gem <- str_split(rownames(raid25_srat@meta.data), pattern="-", simplify=TRUE)[,2]
gem_to_library_id <- raid25_aggcsv %>% rownames_to_column(var = "gem") %>% dplyr::select(gem, library_id)
meta <- raid25_srat@meta.data %>% rownames_to_column(var = "barcode") %>% left_join(gem_to_library_id, by = "gem")
rownames(meta) <- meta$barcode
raid25_srat@meta.data <- meta

# Calculate percent.mt
raid25_srat[["percent.mt"]] <- PercentageFeatureSet(raid25_srat, features = mito_genes)

# draw qc plots
dir.create(here(gex_aggr_prep,"plots","raid25"))
pdf(here(gex_aggr_prep,"plots","raid25", "step1_qc.pdf"))
  VlnPlot(object = raid25_srat, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, pt.size=0)
  VlnPlot(object = raid25_srat, features = c("nFeature_RNA", "nCount_RNA"), ncol = 2, group.by = "library_id",pt.size=0)
  VlnPlot(object = raid25_srat, features = c("percent.mt", "nCount_RNA"), ncol = 2, group.by = "library_id",pt.size=0)
dev.off()

Q1_count <- quantile(raid25_srat$nCount_RNA, .25)
Q3_count <- quantile(raid25_srat$nCount_RNA, .75)
IQR_count <- IQR(raid25_srat$nCount_RNA)

Q3_mt <- quantile(raid25_srat$percent.mt, .75)
IQR_mt <- IQR(raid25_srat$percent.mt)


# create ATAC assay and add it to the object
raid25_srat[["ATAC"]] <- CreateChromatinAssay(
  counts = raid25_counts$Peaks,
  sep = c(":", "-"),
  fragments = here(raid25_aggr_input_dir,"atac_fragments.tsv.gz"),
  annotation = anno.gr
)

#subset data where points value is outside 1.5*IQR of Q1 and Q3
raid25_srat <- subset(raid25_srat, subset = nCount_RNA > (Q1_count - 1.5*IQR_count) & nCount_RNA < (Q3_count + 1.5*IQR_count) & percent.mt < (Q3_mt + 1.5*IQR_mt))


# doublet detection
dir.create(here(gex_aggr_prep, "plots","raid25"))
raid25_srat <- run_doublet_workflow(
  raid25_srat,
  outdir = here(gex_aggr_prep, "plots","raid25"),
  dbl_rate = 0.08,
  dbl_rate_sd = 0.05,
  n_cores = 1
)

srat <- merge(ader24_srat, raid25_srat, add.cell.ids = c("ader24","raid25"))

# save an object with doublets
saveRDS(srat, here(gex_aggr_prep,"step1_doublets_scDblFinder.rds"), compress=FALSE)

# subset the object for singlets to do additional processing
table(srat$scDblFinder.class) 
table(srat$scDblFinder.class)[1]/ncol(srat) # XX% doublet rate
Idents(srat) <- "scDblFinder.class"
srat <- subset(srat, idents = "singlet")
saveRDS(srat, here(gex_aggr_prep,"step1_no_doublets_scDblFinder.rds"))

Idents(raid25_srat) <- "scDblFinder.class"
raid25_srat <- subset(raid25_srat, idents = "singlet")
saveRDS(raid25_srat, here(gex_aggr_prep, "raid25_srat_multi.rds"), compress=FALSE)



