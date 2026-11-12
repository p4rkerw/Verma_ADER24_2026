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
# -e PASSWORD=<your-password> \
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
# username: rstudio
# password: <your-password>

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

  # dotplot-like visualization
  df_plot <- fg_clean %>%
    mutate(
      direction = ifelse(NES > 0, "Activated", "Suppressed"),
      neglog10padj = -log10(padj)
    ) %>%
    slice_head(n = 10)

  p <- ggplot(df_plot, aes(
    x = NES,
    y = reorder(pathway, NES),
    size = neglog10padj,
    color = NES
  )) +
    geom_point(alpha = 0.9) +
    scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    scale_size_continuous(range = c(3, 10)) +
    facet_grid(. ~ direction) +
    labs(
      x = "NES",
      y = "",
      size = "-log10(padj)",
      color = "NES",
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

# create output and plots directory
gex_aggr_prep <- here("project","gex_aggr_prep")
srat <- readRDS(here(gex_aggr_prep,"step1_no_doublets_scDblFinder.rds"))

# normalization and batch correction
options(future.globals.maxSize = 5 * 1024^3)  # 5 GB
srat <- SCTransform(srat, vars.to.regress = c("nCount_RNA"), verbose = TRUE, conserve.memory=TRUE)
srat <- RunPCA(srat, verbose = TRUE)
# ElbowPlot(srat, ndims = 50) # to determine number of dimensions for clustering
srat <- RunHarmony(srat, c("library_id"), plot_convergence = TRUE, assay.use="SCT") #https://satijalab.org/seurat/archive/v4.3/sctransform_v2_vignette
srat <- FindNeighbors(srat, dims = 1:40, verbose = TRUE, reduction = "harmony")
srat <- FindClusters(srat, verbose = TRUE, future.seed=TRUE, method = "igraph")
srat <- RunUMAP(srat, dims = 1:40, verbose = TRUE, reduction = "harmony")

# visualize the clustering
Idents(srat) <- "seurat_clusters"
p1 <- DimPlot(srat, reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("Clustering with Harmony No Doublets") +
  NoLegend()

# Print UMAP clustering
print("Drawing UMAP clusters")
pdf(here(gex_aggr_prep,"plots","step2_clusters_40.pdf"))
tryCatch(print(p1), error=function(e) NULL)
dev.off()

#### Plot marker gene expression ####
Idents(srat) <- "seurat_clusters"
marker.genes <- c("Lrp2","Slc34a1","Cubn","Havcr1","Slc5a1","Slc5a2","Dclk1","Vcam1","Cryab", # PT and PTVCAM1+ markers
                  "Igfbp2","Osr2","Cfh","Akap12","Ncam1", # PEC
                  # TL
                  "Slc12a1", # TAL NKCC2
                  "Cldn10", #MTAL
                  "Cldn16", #CTAL
                  "S100a2", #ATL
                  "Slc12a3","Trpm6", # DCT1 and DCT2 NCC
                  "Scnn1g","Trpv5", # DCT2/CNT ENaC
                  "Calb1", # CNT
                  "Aqp2", # PC
                  "Atp6v0d2", # ICA and ICB
                  "Slc4a1","Slc26a7", # ICA
                  "Slc26a4", # ICB
                  "Nphs1","Nphs2", # PODO
                  "Pecam1","Flt1", # ENDO 
                  "Igfbp5","Igfbp7", # PTC and AVR
                  "Plvap", # PTC and AVR https://www.nature.com/articles/s41467-019-12872-5
                  "Ehd3", # GEC
                  "Slc6a6","Slc14a1","Aqp1", # EA and DVR
                  "Nos1", # MD
                  "Itga8","Pdgfrb","Meis2","Piezo2","Ren", # MES and JGA
                  "Acta2","Cald1", # FIB
                  "Prox1","Flt4","Pdpn", # Lymphatics
                  "Ptprc","Cd3e","Ms4a1", # Lymphocytes
                  "Fcgr3a","Cd14","Csf1r") # Monocyte / Macrophage
         
print("Drawing UMAP markers")
pdf(here(gex_aggr_prep,"plots","step2_markers_40.pdf")) 
    lapply(marker.genes, function(gene) {
      tryCatch({plot <- FeaturePlot(srat, features=gene, reduction="umap")
                        AugmentPlot(plot) # downsample
                }, warning=function(w) return(NULL)) 
    })
dev.off()

pdf(here(gex_aggr_prep,"plots","step2_dotplot_40.pdf"), height=8, width=10) 
DotPlot(srat, features = marker.genes) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
dev.off()

pdf(here(gex_aggr_prep,"plots","step2_scdblscore_40.pdf")) 
FeaturePlot(srat, features = "scDblFinder.score")
FeaturePlot(srat, features = "nFeature_RNA")
FeaturePlot(srat, features = "nCount_RNA")
dev.off()

# enable parallel processing
srat <- PrepSCTFindMarkers(srat)
library(future)
plan("multicore", workers = 8) 
options(future.globals.maxSize = 128000 * 1024^2) # for 128 Gb RAM
plan()
mark <- FindAllMarkers(srat, group.by = "seurat_clusters")
mark$gene <- rownames(mark)
      
dir.create(here(gex_aggr_prep,"markers"), recursive=TRUE, showWarnings=FALSE)
mark$gene <- str_split(mark$gene, pattern="[.]", simplify=TRUE)[,1]      
write.csv(mark, here(gex_aggr_prep,"markers","deg.celltype_40.csv"), row.names=FALSE)

# assign adenine diet meta data      
adenine_libs <- c("ADER24-F081","ADER24-F091","ADER24-F331","ADER24-F332",
                  "ADER24-M111","ADER24-M112","ADER24-M351","ADER24-M352",
                  "RAID25-A01","RAID25-C03","RAID25-F06",
                  "RAID25-G07","RAID25-L12","RAID25-I09")
vehicle_libs <- c("RAID25-A01","RAID25-C03","RAID25-F06")
din1_libs <- c("RAID25-G07","RAID25-L12","RAID25-I09")

meta <- srat@meta.data %>%
  mutate(is_adenine = str_detect(library_id, str_c(adenine_libs,collapse="|")),
         is_vehicle = str_detect(library_id, str_c(vehicle_libs,collapse="|")),
         is_din1 = str_detect(library_id, str_c(din1_libs,collapse="|")))

srat$is_adenine <- meta$is_adenine
srat$is_vehicle <- meta$is_vehicle
srat$is_din1 <- meta$is_din1
      
pdf(here(gex_aggr_prep,"plots","step2_library_40.pdf"), width=10, height=6) 
DimPlot(srat, group.by="library_id") + NoLegend()
DimPlot(srat, group.by="is_adenine") + NoLegend()
DimPlot(srat, group.by="is_vehicle") + NoLegend()
DimPlot(srat, group.by="is_din1") + NoLegend()
DimPlot(srat, group.by="library_id") + NoLegend() + facet_wrap(~library_id)      
dev.off()      

srat@meta.data %>% 
      group_by(is_adenine, seurat_clusters) %>% 
      summarize(n()) %>% 
      group_by(seurat_clusters) %>% 
      mutate(prop_adenine = `n()`/sum(`n()`)) %>% 
      filter(is_adenine == TRUE) %>% 
      as.data.frame()

# save the preprocessed rna file
saveRDS(srat, file = here(gex_aggr_prep,"step2_prepanno_40.rds"), compress=FALSE)      

# annotate cells
Idents(srat) <- "seurat_clusters"
srat <- RenameIdents(srat,
                     '0' = "IPT1",
                     '1' = "PC",
                     '2' = "TAL",
                     '3' = "IPT2",
                     '4' = "FIB",
                     '5' = "PST",
                     '6' = "MONO",
                     '7' = "ENDO",
                     '8' = "DCT1",
                     '9' = "PCT",
                     '10' = "ICA",
                     '11' = "TAL",
                     '12' = "ITAL",
                     '13' = "TL",
                     '14' = "ICB",
                     '15' = "LYMPH",
                     '16' = "TAL",
                     '17' = "MONO",
                     '18' = "PODO",
                     '19' = "MONO",
                     '20' = "DCT2",
                     '21' = "MONO",
                     '22' = "PC",
                     '23' = "IPT3",
                     '24' = "LYMPH",
                     '25' = "PST",
                     '26' = "MES",
                     '27' = "LEC",
                     '28' = 'PLASMA',
                     '29' = 'PC',
                     '30' = 'ENDO',
                     '31' = 'PST'
                    )
srat$celltype <- Idents(srat)

# subcluster the IPT2 celltype to isolate PEC
ipt2 <- subset(srat, celltype == "IPT2")
ipt2 <- FindClusters(ipt2, verbose = TRUE, future.seed=TRUE, method = "igraph", resolution=0.6)
ipt2 <- RunUMAP(ipt2, dims = 1:40, verbose = TRUE, reduction = "harmony")
FeaturePlot(ipt2, features = "Igfbp2") # marker unique to PEC not seen in IPT
DotPlot(ipt2, features = c("Cubn","Dclk1","Igfbp2"))
ipt2 <- RenameIdents(ipt2,
                     '3' = "PEC")
pec_barcodes <- rownames(ipt2@meta.data)[Idents(ipt2) == "PEC"]
      
# update anno in parent srat obj
meta <- srat@meta.data %>%
  rownames_to_column(var = "gex_barcode") %>%
  mutate(
    celltype = as.character(celltype),
    new_celltype = ifelse(gex_barcode %in% pec_barcodes, "PEC", celltype)
  )
srat$celltype <- meta$new_celltype
srat$celltype <- factor(srat$celltype, levels = c("PCT", "PST","IPT1","IPT2","IPT3",
                                                  "PEC","TL","TAL","ITAL","DCT1",
                                                  "DCT2","ICA","ICB","PC",
                                                  "ENDO","LEC","PODO","MES","FIB",
                                                  "MONO","LYMPH","PLASMA"))
Idents(srat) <- "celltype"     

pdf(here(gex_aggr_prep,"plots","step2_celltype_40.pdf")) 
my_cols <- c(
  "#0072B2","#D55E00","#009E73","#CC79A7","#F0E442",
  "#56B4E9","#E69F00","#000000","#1b9e77","#d95f02",
  "#7570b3","#e7298a","#66a61e","#e6ab02","#a6761d",
  "#666666","#88CCEE","#CC6677","#DDCC77","#117733",
  "#332288","#AA4499"
)

DimPlot(srat, group.by = "celltype", cols = my_cols, label=TRUE) + ggtitle("")

dev.off() 

srat@meta.data %>% 
write.csv(here(gex_aggr_prep, "step2_anno_40.csv"))
      
# save the preprocessed rna file
saveRDS(srat, file = here(gex_aggr_prep,"step2_anno_40.rds"), compress=FALSE)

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

gse_results_ipt <-  run_gsea_gsego(iptAll_deg, "iptAll")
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

            
      
