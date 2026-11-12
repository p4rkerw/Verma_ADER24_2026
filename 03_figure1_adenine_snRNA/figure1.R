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

# run in rstudio server with NAS mount
# SCRATCH1=/mnt/h/scratch
# workdir=/home/rstudio
# docker run -it --rm \
# -p 8888:8787 \
# -e DISABLE_AUTH=true \
# -v /mnt/z/RAID25:$workdir/project/RAID25 \
# -v /mnt/z/ADER24:$workdir/project/ADER24 \
# -v /mnt/h/scratch/RAID25:$workdir/project \
# -v /mnt/g/reference:$workdir/reference \
# -v $workdir:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# -v /mnt/h/scratch:$workdir/scratch \
# <dockerhub-user>/ragemultiome:1.0.4 
# navigate browser to localhost:8888


################################
################################
run_gsea_gsego <- function(df, outname, outdir = here::here(gex_aggr_prep, "plots")) {

  # ensure required packages
  library(clusterProfiler)
  library(org.Rn.eg.db)
  library(here)
  library(ggplot2)

  # extract log2FC vector
  gene_list <- df$avg_log2FC
  names(gene_list) <- rownames(df)

  # remove NA and sort decreasing
  gene_list <- sort(na.omit(gene_list), decreasing = TRUE)

  # run GSEA
  gse <- gseGO(
    geneList      = gene_list,
    ont           = "BP",
    keyType       = "SYMBOL",
    minGSSize     = 5,
    maxGSSize     = 800,
    pvalueCutoff  = 0.05,
    verbose       = TRUE,
    OrgDb         = org.Rn.eg.db,
    pAdjustMethod = "none",
    seed          = TRUE
  )

  # ensure output directory exists
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  # output file path
  outfile <- file.path(outdir, paste0("gsea_", outname, ".pdf"))

  # save plot
  pdf(outfile, width = 10, height = 5)
  print(
    dotplot(gse, showCategory = 5, split = ".sign") +
      facet_grid(. ~ .sign)
  )
  dev.off()

  return(gse)
}

run_fgsea_hallmark <- function(df, outname, outdir = here::here(gex_aggr_prep, "plots")) {

  # packages
  library(fgsea)
  library(msigdbr)
  library(here)
  library(ggplot2)
  library(dplyr)
  library(org.Rn.eg.db)

  df$ENSEMBL <- mapIds(
    org.Rn.eg.db,
    keys = rownames(df),
    keytype = "SYMBOL",
    column = "ENSEMBL",
    multiVals = "first"
  )
  
  # build ranked list using ENSEMBL
  gene_list <- df$avg_log2FC
  names(gene_list) <- df$ENSEMBL
  
  # remove entries whose names are NA
  gene_list <- gene_list[!is.na(names(gene_list))]
  
  # remove NA values and sort
  gene_list <- sort(na.omit(gene_list), decreasing = TRUE)
  gene_list <- gene_list[!duplicated(names(gene_list))]

  # load Hallmark pathways (human or rat depending on your dataset)
  hallmark <- msigdbr(species = "Rattus norvegicus", category = "H") %>%
    dplyr::select(gs_name, ensembl_gene)

  hallmark_list <- split(hallmark$ensembl_gene, hallmark$gs_name)

  # run fgsea
  fg <- fgseaMultilevel(
    pathways = hallmark_list,
    stats = gene_list
  )


  # clean results
  fg_clean <- fg %>%
    arrange(padj) %>%
    dplyr::select(pathway, NES, pval, padj, leadingEdge)

  # ensure output directory exists
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  # output file path
  outfile <- file.path(outdir, paste0("fgsea_", outname, ".pdf"))

  library(scales)

df_plot <- fg_clean %>%
  mutate(
    direction     = ifelse(NES > 0, "Activated", "Suppressed"),
    neglog10padj  = -log10(padj),
    pathway_clean = sub("HALLMARK_", "", pathway)
  ) %>%
  # remove low-effect pathways in the -1 to +1 NES band
  filter(NES <= -1 | NES >= 1) %>%
  slice_head(n = 10)

p <- ggplot(df_plot, aes(
    x     = NES,
    y     = reorder(pathway_clean, NES),
    size  = neglog10padj,
    color = direction
)) +
  geom_point(alpha = 0.9) +
  scale_color_manual(values = c(
    "Activated"  = "red",
    "Suppressed" = "blue"
  )) +
  scale_size(range = c(3, 10)) +
  labs(
    x     = "NES",
    y     = "",
    size  = "-log10(padj)",
    color = "Direction",
    title = paste("Hallmark fgsea:", outname)
  ) +
  theme_bw(base_size = 14)



  # save plot
  pdf(outfile, width = 12, height = 6)
  print(p)
  dev.off()

  return(fg_clean)
}


###############################
###############################

library(data.table)
library(Seurat) # 
library(ggplot2) # 
library(harmony) #
library(dplyr) # 
library(stringr) #
library(tibble) # 
library(here) # 
library(scDblFinder)
library(scCustomize)
set.seed(1234)

# serum creatinine and kidney weight / body weight plots by diet and time point
meta <- fread('scratch/ADER24_meta.csv') %>%
  mutate(TIME.MONTHS = factor(TIME.MONTHS, levels = c(0.5, 1, 2, 4))) %>%
  mutate(DIET = factor(DIET, levels = c("CONTROL","0.25% ADENINE","0.5% ADENINE" ,"0.75% ADENINE")))
meta %>% 
  ggplot(aes(
    x = serum_creatinine,
    y = DIET,
    fill = TIME.MONTHS,
    group = interaction(DIET, TIME.MONTHS)
  )) + 
  geom_boxplot(
    position = position_dodge(width = 0.75)
  ) +
  geom_point(
    aes(shape = SEX),
    position = position_dodge(width = 0.75),
    size = 2,
    color = "black"
  ) +
  theme_bw()

meta %>% 
  ggplot(aes(
    x = kidney_weight / endpoint_weight,
    y = DIET,
    fill = TIME.MONTHS,
    group = interaction(DIET, TIME.MONTHS)
  )) + 
  geom_boxplot(
    position = position_dodge(width = 0.75)
  ) +
  geom_point(
    aes(shape = SEX),
    position = position_dodge(width = 0.75),
    size = 2,
    color = "black"
  ) +
  theme_bw()



# create output and plots directory
gex_aggr_prep <- here("project","gex_aggr_prep")
srat <- readRDS(here(gex_aggr_prep,"step2_anno_40.rds"))

# umap for DEFND-seq RNA assay

my_cols <- c(
  "#0072B2","#D55E00","#009E73","#CC79A7","#F0E442",
  "#56B4E9","#E69F00","#000000","#1b9e77","#d95f02",
  "#7570b3","#e7298a","#66a61e","#e6ab02","#a6761d",
  "#666666","#88CCEE","#CC6677","#DDCC77","#117733",
  "#332288","#AA4499"
)

DimPlot(srat, group.by = "celltype", cols = my_cols)

# ipt vs pt markers dotplot
markers <- c("Cubn","Lrp2","Slc34a1","Aqp1","Hnf4a","Havcr1","Spp1","Cdh6","Dclk1","Cald1","Tgfb2","Nfkb1","Creb5")


# DotPlot(srat, features = markers, idents = c("PCT","PST","IPT1","IPT2","IPT3")) + 
#   theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
#   xlab("") + ylab("")

# dotplot using custom color scheme to match cell types
library(Seurat)
library(ggplot2)
library(scales)

# Get Seurat plotting data
df <- DotPlot(
  srat,
  features = markers,
  idents = c("PCT","PST","IPT1","IPT2","IPT3")
)$data

# Reverse y-axis order
df$id <- factor(
  df$id,
  levels = rev(c("PCT","PST","IPT1","IPT2","IPT3"))
)

# Row colors
row_colors <- c(
  "PCT"  = "#0072B2",
  "PST"  = "#D55E00",
  "IPT1" = "#009E73",
  "IPT2" = "#CC79A7",
  "IPT3" = "#F0E442"
)

df$row_color <- row_colors[as.character(df$id)]

# Match Seurat clipping
col.min <- -2.5
col.max <-  2.5

expr <- pmin(pmax(df$avg.exp.scaled, col.min), col.max)
expr <- rescale(expr, to = c(0,1), from = c(col.min, col.max))

# Create white -> row color gradient
df$dot_color <- mapply(
  function(col, x)
    colour_ramp(c("white", col))(x),
  df$row_color,
  expr
)

ggplot(df, aes(features.plot, id)) +
  geom_point(
    aes(
      size = pct.exp,
      colour = I(dot_color)   # use precomputed colors
    ),
    shape = 16
  ) +
  scale_radius(
    range = c(0,6),
    name = "Percent Expressed"
  ) +
  guides(
    size = guide_legend(order = 1),
    colour = guide_colourbar(
      title = "Average Expression",
      order = 2
    )
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    axis.title = element_blank()
  )




# gsea for ipt
test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("IPT1","IPT2","IPT3")) %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST")) %>% pull(srat_barcode) 
iptAll_deg <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(iptAll_deg, here(gex_aggr_prep, "markers","iptAll_deg.csv"))

test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT1") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST")) %>% pull(srat_barcode) 
ipt1_deg <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(ipt1_deg, here(gex_aggr_prep, "markers","ipt1_deg.csv"))

test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT2") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST")) %>% pull(srat_barcode) 
ipt2_deg <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(ipt2_deg, here(gex_aggr_prep, "markers","ipt2_deg.csv"))

test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT3") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PCT","PST")) %>% pull(srat_barcode) 
ipt3_deg <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(ipt3_deg, here(gex_aggr_prep, "markers","ipt3_deg.csv"))

gse_results1 <- run_gsea_gsego(iptAll_deg, "iptAll")
fgsea_results1 <- run_fgsea_hallmark(iptAll_deg, "iptAll")

gse_results1 <- run_gsea_gsego(ipt1_deg, "ipt1")
fgsea_results1 <- run_fgsea_hallmark(ipt1_deg, "ipt1")

gse_results2 <- run_gsea_gsego(ipt2_deg, "ipt2")
fgsea_results2 <- run_fgsea_hallmark(ipt2_deg, "ipt2")

gse_results3 <- run_gsea_gsego(ipt3_deg, "ipt3")
fgsea_results3 <- run_fgsea_hallmark(ipt3_deg, "ipt3")


ipt2_vs_ipt1_deg <- FindMarkers(srat, ident.1 = "IPT2", ident.2 = "IPT2")
fgsea_ipt2_vs_ipt1 <- run_fgsea_hallmark(ipt2_vs_ipt1_deg, "ipt2_vs_ipt1")
      
test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT1", is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT1", is_vehicle == "TRUE") %>% pull(srat_barcode) 
deg0 <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(deg0, here(gex_aggr_prep, "markers","deg0.csv"))
      
test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT2", is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "IPT2", is_vehicle == "TRUE") %>% pull(srat_barcode) 
deg1 <- FindMarkers(srat, ident.2 = ref, ident.1 = test)
write.csv(deg1, here(gex_aggr_prep, "markers","deg1.csv"))


test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "PT", is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "PT", is_vehicle == "TRUE") %>% pull(srat_barcode) 
deg2 <- FindMarkers(srat, ident.2 = ref, ident.1 = test)

test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "FIB", is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype == "FIB", is_vehicle == "TRUE") %>% pull(srat_barcode) 
deg3 <- FindMarkers(srat, ident.2 = ref, ident.1 = test)

test <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PT","IPT1","IPT2"), is_din1 == "TRUE") %>% pull(srat_barcode)
ref <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% filter(celltype %in% c("PT","IPT1","IPT2"), is_vehicle == "TRUE") %>% pull(srat_barcode) 
deg4 <- FindMarkers(srat, ident.2 = ref, ident.1 = test)    


gse_results <- run_gsea(deg0, "deg0")
gse_results <- run_gsea(deg1, "deg1")
gse_results <- run_gsea(deg2, "deg2")
gse_results <- run_gsea(deg3, "deg3")
gse_results <- run_gsea(deg4, "deg4")

            
      
