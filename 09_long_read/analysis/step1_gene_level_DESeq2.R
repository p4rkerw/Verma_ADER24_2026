# ==============================================================================
# Example Docker launch command for the analysis environment:
# 
# RHOME=/home/rstudio
# docker run -it \
#   --cpus=14 \
#   --memory="600g" \
#   --restart unless-stopped \
#   --workdir $HOME \
#   --name ragegex \
#   -v /mnt/y:$HOME/y \
#   -v /mnt/j:$HOME/j \
#   -v /mnt/g:$HOME/g \
#   -v /mnt/e:$HOME/e \
#   -v /path/to/data:$HOME/data \
#   -v /mnt/v:$HOME/v \
#   -v $HOME:$HOME \
#   -v /mnt/y:$RHOME/y \
#   -v /mnt/j:$RHOME/j \
#   -v /mnt/g:$RHOME/g \
#   -v /mnt/e:$RHOME/e \
#   -v /path/to/data:$RHOME/data \
#   -v /mnt/v:$RHOME/v \
#   -v /var/run/docker.sock:/var/run/docker.sock \
#   -e PASSWORD=<your-password> \
#   -e DISABLE_AUTH=TRUE \
#   -p 8787:8787 \
#   <dockerhub-user>/ragemultiome:1.0.4
# ==============================================================================

library(here)
library(tidyverse)
library(fs)
library(DESeq2)

future::plan("multisession", workers = 14)
options(future.globals.maxSize = 100000 * 1024^2)  # ~100 GB

#### Directories ####
proj_dir <- here("~/v/ADER24_LongRead")
data_dir <- here(proj_dir, "data")
meta_dir <- here(proj_dir, "meta")

# Directory for analysis and plots
out_dir <- here(proj_dir, "analysis")
dir_create(out_dir)

#### Wrangle meta data ####
# Wrangle RAGE meta
RAGE_age <- readxl::read_xlsx(here(meta_dir,"meta_RAGE24_ages.xlsx")) 
RAGE_meta1 <- readxl::read_xlsx(here(meta_dir,"meta_RAGE24_longread_7_23_2025.xlsx")) 
RAGE_meta <- RAGE_meta1 %>%
  left_join(RAGE_age) %>%
  mutate(
    sample_id_full = sample_prefix,
    sample_id = paste0("RAGE24_",rat_id),
    CKD = "non-CKD",
    study = "RAGE24",
    sex = "male",
    treatment = "control"
  ) %>%
  distinct(rat_id,sample_id, sample_id_full, study,
         age_wks, treatment, CKD, sex)

# Wrangle ADER meta
ADER_meta1 <- readxl::read_xlsx(here(meta_dir, "meta_ADER24_longread_01_26_2026.xlsx"))
ADER_meta <- ADER_meta1 %>%
  mutate(
    CKD = "CKD",
    study = "ADER24",
    # The rats arrived 10-12 weeks old. We add the treatment time together.
    age_wks = case_when(
      # For 2 months treatment, say the rats are 19 weeks old.
      time_months == 2 ~ "19",
      # For 4 months treatment, say the rats are 27 weeks old.
      time_months == 4 ~ "27"
    ),
    treatment = paste0(adenine_perc, "% ade ", time_months," mo"),
    sample_id_full = sample_prefix,
    sample_id = paste0("ADER24_", rat_id)
  ) %>%
  distinct(
    rat_id,sample_id, sample_id_full, study,
    age_wks, treatment, CKD, sex 
  )

# Merge metadata together
meta <- rbind(RAGE_meta, ADER_meta)
write_csv(meta, here(meta_dir, "meta_combined.csv"))

DESeq2_meta <- meta %>%
  column_to_rownames("sample_id_full") %>%
  mutate(
    CKD = factor(CKD, levels = c("non-CKD","CKD")),
    sex = factor(sex),
    treatment = factor(treatment),
    age_wks = as.numeric(age_wks)
  ) 

#### 1. Gene level preprocessing and QC ####
gene.raw.counts <- read_tsv(here(data_dir,"IsoQuant/RAGE24_ADER24_combined",
                                 "RAGE24_ADER24.discovered_gene_grouped_counts.tsv"))
gene.counts <- gene.raw.counts %>%
  tibble::column_to_rownames("gene_id") 

# Make sure the COLUMNS of count matrix are of the same order as 
# ROWS in metadata (coldata)
gene.counts<- gene.counts[,rownames(DESeq2_meta)]

# Construct DESeq object
dds<- DESeqDataSetFromMatrix(countData = gene.counts,
                              colData = DESeq2_meta,
                              design = ~ CKD + sex + age_wks)

#Pre-filtering genes for visualization and speed for DESeq
# Require genes to have at least 5 counts in at least 6 samples (smallest subgroup size)
# There is no absolute reason why 5, but 5-10 should be reasonable choice.
smallestGroupSize <- min(table(DESeq2_meta$treatment))
keep <- rowSums(counts(dds) >= 5) >= smallestGroupSize
dds <- dds[keep,]

vsd <- vst(dds, blind = FALSE)

# Function to plot single gene expression
vst_plot <- function(gene, .groupby = "CKD", .fillby = "CKD"){
  df <- assay(vsd)[gene,] %>%
    as.data.frame() %>%
    tibble::rownames_to_column("sample")%>%
    dplyr::rename("counts" = ".") %>%
    left_join(DESeq2_meta %>% 
                tibble::rownames_to_column("sample")) %>%
    mutate(age_wks = factor(age_wks))
  
  p <- df %>%
    ggplot(aes( x = !!sym(.groupby),
                y = counts,
                color = !!sym(.fillby),
                fill = !!sym(.fillby)))+
    geom_boxplot(alpha = 0.7, outlier.shape = NA)+
    geom_point(alpha = 0.9,position = position_dodge(width = .75))+
    xlab(.groupby)+
    ylab("VST Normalized counts")+
    ggtitle(paste0("long read: ", gene)) +
    ggpubr::theme_pubr() +
    ggsci::scale_color_jama() +
    ggsci::scale_fill_jama()
    # ggpubr::theme_pubr() +
    # scale_color_manual(values = age.col) +
    # scale_fill_manual(values = age.col)
  return(p)
}
p <- vst_plot("Havcr1", .groupby = "treatment", .fillby = "age_wks")
ggsave(here(out_dir,"plot/Havcr1 gene expression.pdf"), p, width = 8, height = 4)

p <- vst_plot("Dclk1", .groupby = "treatment", .fillby = "age_wks")
ggsave(here(out_dir,"plot/Dclk1 gene expression.pdf"), p, width = 8, height = 4)

# We can see sample distribution with PCA plot
# For PCA, we need to use rlog or vst transformation to avoid 
# the influence of strongly expressed genes
# See https://www.bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html
# and https://hbctraining.github.io/Intro-to-DGE/lessons/03_DGE_QC_analysis.html
pcaData <- plotPCA(vsd, intgroup = "CKD", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
PCA_p <- ggplot(pcaData %>% mutate(age_wks = factor(age_wks)), 
                             aes(PC1, PC2, color=CKD)) +
  geom_point(size=4, alpha = 0.8) +
  stat_ellipse()+
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  ggpubr::theme_classic2() +
  scale_color_manual(values = ckd_pal)
ggsave(here(out_dir,"plot", "PCA gene level.pdf"), PCA_p, width = 8, height = 3)

# PC1 variance
pcaData_summary <- pcaData %>%
  group_by(age_wks) %>%
  mutate(PC1_mean = mean(PC1),
         PC1_sd = sd(PC1))

# Plot PC1, as PC1 explains the majority of variance
p <- pcaData %>%
  mutate(age_wks = factor(age_wks, levels = sort(unique(meta$age_wks))))%>%
  ggplot(aes(x = age_wks, y = PC1, color=age_wks)) +
  geom_jitter(size=3, alpha = 0.8, width = 0.2) +
  geom_boxplot(alpha = 0.4, outliers = FALSE)+
  xlab(paste0("Age (weeks)")) +
  ylab(paste0("PC1: ",percentVar[1],"% variance")) +
  ggpubr::theme_classic2()+
  ggsci::scale_color_jama()
ggsave(here(out_dir,"plot", "PCA_PC1 gene level_by age.pdf"), p, width = 8, height = 3)

p <- pcaData %>%
  mutate(age_wks = factor(age_wks, levels = sort(unique(meta$age_wks))))%>%
  ggplot(aes(x = age_wks, y = PC1, color=sex)) +
  geom_point(size=3, alpha = 0.8, position = position_dodge(width = 0.75)) +
  geom_boxplot(alpha = 0.4, outliers = FALSE)+
  xlab(paste0("Age (weeks)")) +
  ylab(paste0("PC1: ",percentVar[1],"% variance")) +
  ggpubr::theme_classic2()+
  ggsci::scale_color_bmj()
ggsave(here(out_dir,"plot", "PCA_PC1 gene level_by age and sex.pdf"), p, width = 8, height = 3)

ckd_pal <- c(
  "non-CKD" = "#B8D86B",
  "CKD"     = "#2C5AA0"
)
p <- pcaData%>%
  ggplot(aes(x = CKD, y = PC1, color = CKD))+
  geom_jitter(size=3, alpha = 0.8, width = 0.2) +
  geom_boxplot(alpha = 0.4, outliers = FALSE)+
  xlab(paste0("CKD condition")) +
  ylab(paste0("PC1: ",percentVar[1],"% variance")) +
  ggpubr::theme_classic2()+
  scale_color_manual(values = ckd_pal)
ggsave(here(out_dir,"plot", "PCA_PC1 gene level_by CKD.pdf"), p, width = 8, height = 3)

#### 2. Gene level DEseq and volcano plots ####
# Run DESeq
dds <- DESeq(dds, test = "Wald")
res <- results(dds, contrast = c("CKD", "CKD", "non-CKD")) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene_id")

# Volcano plots
BiocManager::install('EnhancedVolcano')
library(EnhancedVolcano)
p <- EnhancedVolcano(res,
                     title = "CKD vs non-CKD",
                pointSize = 0.5,
                FCcutoff = 2,
                pCutoff = 1E-10,
                lab = res$gene_id,
                x = 'log2FoldChange',
                y = 'padj')
ggsave(here(out_dir,"plot/Volcano DEG.pdf"), p, width = 10, height = 10)

#### 3. Pathway enrichment analysis--GSEA ####
pathway_up_pal <- c(
  "#C85F33",  # darkest
  "#E97A4A",
  "#F0A07C",
  "#F7D7C8"   # faintest
)

pathway_down_pal <- c(
  "#176F67",  # darkest
  "#1F9A8A",
  "#5FB8AE",
  "#DCEFEB"   # faintest
)

# GSEA plot themes
gsea_theme <- theme(
  axis.text.x = element_text(size = 8),
  axis.text.y = element_text(size = 8),
  axis.title.x = element_text(size = 9),
  axis.title.y = element_text(size = 9),
  legend.text = element_text(size = 8),
  legend.title = element_text(size = 9),
  plot.title = element_text(size = 10)
)

# Use results from previous section: CKD vs non-CKD
set.seed(1105)
msigDb <- msigdbr::msigdbr(species = "Rattus norvegicus")
# According to https://stephenturner.github.io/deseq-to-fgsea/ and https://davetang.org/muse/2018/01/10/using-fast-preranked-gene-set-enrichment-analysis-fgsea-package/
# "stat" from DESeq or Limma are good ranking metrics
# The default metric is signal-to-noise ratio, so we use "stat" here ,which is log2FC/lfcSE
library(fgsea)
library(BiocParallel)
param <- SnowParam(workers = parallel::detectCores() - 2)

# directory to store data
gsea_dir <- here(out_dir, "gsea")
dir_create(gsea_dir)
# directory for plots
plot_dir <- here(out_dir,"plot/gsea")
dir_create(plot_dir)

# To generate stats for each gene, we have to remove duplicates
gsea_stat <- function(res){
  res <- res %>% dplyr::distinct(gene_id,stat)%>%
    group_by(gene_id) %>%
    slice_max(order_by = abs(stat), n = 1, with_ties = FALSE) %>%  # one row per gene_name
    ungroup() %>%
    arrange(stat)
}

gsea_stat <- gsea_stat(res)

# save for external GSEA analysis
write.table(gsea_stat, here(gsea_dir, "gsea_ranks.rnk"),quote = F, sep = "\t", row.names = F, col.names = F )

# Function for GSEA 
gsea_wrapper <- function(gsea_res, gset){
  if(length(gset) == 1){
    if(! gset %in% unique(msigDb$gs_collection)) {
      stop("gene set: ",gset," is not in MsigDb")
    }
    Db <- dplyr::filter(msigDb, gs_collection == gset)
    pathway_list <- split(x = Db$gene_symbol,
                          f = Db$gs_name)
  }
  if(length(gset) == 2){
    if(! gset[[1]] %in% unique(msigDb$gs_collection)) {
      stop("gene set: ",gset[[1]]," is not in MsigDb")
    }
    Db <- dplyr::filter(msigDb, gs_collection == gset[[1]],
                        gs_subcollection %in% gset[[2]])
    pathway_list <- split(x = Db$gene_symbol,
                          f = Db$gs_name)
  }
  rank <- deframe(gsea_res)
  fgseaRes <- fgsea(pathways = pathway_list,
                    stats = rank,
                    maxSize = 500,
                    nproc = parallel::detectCores() - 2,
                    BPPARAM = param)
  return(list(path_list = pathway_list, gsea = fgseaRes))
}

# Function to plot GSEA dotplot and save the plot at temp_plotdir
plot_gsea <- function(res = res, reg = "UP",
                      paths = 10){
  if(reg == "UP"){pal <- pathway_up_pal}else{pal<-pathway_down_pal}
  p <- res %>%
    filter(change == reg) %>%
    slice_max(order_by = abs(NES), n = paths) %>%
    mutate(padj = signif(padj, digits = 3)) %>%
    ggplot(aes(x = reorder(x = pathway, X = abs(NES)), y = NES)) + 
    geom_point(aes(color = padj, size = abs(NES))) +
    scale_x_discrete(labels = scales::label_wrap(width = 25))+
    coord_flip()+
    labs(x = "", y="Normalized Enrichment Score", size = "|NES|")+
    scale_color_gradientn(colours = pal,
                          guide = guide_colorbar(reverse = TRUE))+
    scale_size_continuous(range = c(2, 6)) +
    ggpubr::theme_classic2() +
    gsea_theme+
    theme(
      legend.direction = "vertical",  #"horizontal",
      legend.position = "right", #"bottom",
      legend.box = "vertical",
      legend.title.align = 0 ,
      legend.key.width = unit(0.3, "in")
    ) 
  return(p)
}

## 3.1 Hallmark results ##
gsea_Hallmark <- gsea_wrapper(gsea_stat, gset = "H")
saveRDS(gsea_Hallmark, here(gsea_dir, "gsea_hallmark.rds"))

res <- gsea_Hallmark$gsea %>%
  filter(padj < 0.1) %>%
  dplyr::arrange(desc(NES), padj) %>%
  mutate(change = if_else(NES > 0, true = "UP", false = "DOWN"))
res$pathway <- res$pathway%>%
  str_remove_all("HALLMARK_") %>%
  str_replace_all("_"," ")

# Plot dotplot
temp_plotdir <- here(plot_dir,"Hallmark")
dir_create(temp_plotdir)

lapply(unique(res$change), function(reg){
 p <- plot_gsea(res, reg = reg)
 ggsave(here(temp_plotdir,paste0(reg,".pdf")), p, width = 6,
        height = 5, dpi = 1500)
})

## Reactome results ##
gsea_Reactome <- gsea_wrapper(gsea_stat, gset = list("C2", c("CP:REACTOME")))

res <- gsea_Reactome$gsea %>%
  filter(padj < 0.1) %>%
  dplyr::arrange(desc(NES), padj) %>%
  mutate(change = if_else(NES > 0, true = "UP", false = "DOWN"))
res$pathway <- res$pathway%>%
  str_remove_all("REACTOME_") %>%
  str_replace_all("_"," ")

# Plot reactome GSEA results
temp_plotdir <- here(plot_dir,"Reactome")
dir_create(temp_plotdir)

lapply(unique(res$change), function(reg){
  p <- plot_gsea(res, reg = reg)
  ggsave(here(temp_plotdir,paste0(reg,".pdf")), p, width = 6,
         height = 6, dpi = 1500)
})

## GO results ##
gsea_GO <- gsea_wrapper(gsea_stat, gset = list("C5", c("GO:BP","GO:MF","GO:CC")))

res <- gsea_GO$gsea %>%
  filter(padj < 0.1) %>%
  dplyr::arrange(desc(NES), padj) %>%
  mutate(change = if_else(NES > 0, true = "UP", false = "DOWN"))
res$pathway <- res$pathway%>%
  str_remove_all("GO:") %>%
  str_replace_all("_"," ")

# Plot GO GSEA results
temp_plotdir <- here(plot_dir,"GO")
dir_create(temp_plotdir)

lapply(unique(res$change), function(reg){
  p <- plot_gsea(res, reg = reg)
  ggsave(here(temp_plotdir,paste0(reg,".pdf")), p, width = 6,
         height = 6, dpi = 1500)
})

#### 4. Save DEG data ####
dir_create(here(out_dir,"gene_level"))
saveRDS(dds, file = here(out_dir,"gene_level","DESeq obj.rds"))
res <- results(dds, contrast = c("CKD", "CKD", "non-CKD")) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene_id") %>%
  arrange(padj)
write_csv(res, file = here(out_dir, "gene_level","DEG_CKD vs nonCKD.csv"))  

#### 5. Identify co-expression modules with WGCNA ####
# Refere to https://alexslemonade.github.io/refinebio-examples/04-advanced-topics/network-analysis_rnaseq_01_wgcna.html#1_Purpose_of_this_analysis 
BiocManager::install("impute")
BiocManager::install("preprocessCore")
BiocManager::install("WGCNA")
library(WGCNA)
plot_dir <- here(out_dir,"plot","WGCNA")
dir_create(plot_dir)

# We have already filtered the genes to have at least 30 counts (having at least 5 counts in 6 samples)
# Retrieve the normalized data from the `DESeqDataSet`
normalized_counts <- assay(vsd) %>%
  t() # Transpose this data

# Identify "power" parameter for adjacency
sft <- pickSoftThreshold(normalized_counts,
                         dataIsExpr = TRUE,
                         powerVector = seq(1,22, by = 1),
                         corFnc = cor,
                         networkType = "signed"
)

# Calculate signed R^2
sft_df <- data.frame(sft$fitIndices) %>%
  dplyr::mutate(model_fit = -sign(slope) * SFT.R.sq)

# Plot the model fitting threshold--17 seems to be the best
p <- ggplot(sft_df, aes(x = Power, y = model_fit, label = Power)) +
  geom_point() +
  # We'll put the Power labels slightly above the data points
  geom_text(nudge_y = 0.1) +
  # We will plot what WGCNA recommends as an R^2 cutoff
  geom_hline(yintercept = 0.80, col = "red") +
  # Just in case our values are low, we want to make sure we can still see the 0.80 level
  ylim(c(min(sft_df$model_fit), 1.05)) +
  xlab("Soft Threshold (power)") +
  ylab("Scale Free Topology Model Fit, signed R^2") +
  ggtitle("Scale independence") +
  theme_classic()
ggsave(here(plot_dir,"power soft pick R2.pdf"),plot = p)

# Run WGCNA
bwnet <- blockwiseModules(normalized_counts,
                          maxBlockSize = 40000, # What size chunks (how many genes) the calculations should be run in
                          TOMType = "signed", # topological overlap matrix
                          power = 17, # soft threshold for network construction
                          numericLabels = TRUE, # Let's use numbers instead of colors for module labels
                          randomSeed = 1105
)

readr::write_rds(bwnet,
                 file = here(out_dir,"gene_level", "WGCNA_gene_level.RDS")
)

# Explore the modules
module_eigengenes <- bwnet$MEs

## Identify modules that show significant difference between CKD and non-CKD
# Create the design matrix from the variable
des_mat <- model.matrix(~ meta$CKD)

# Run a linear fit
# lmFit() needs a transposed version of the matrix
fit <- limma::lmFit(t(module_eigengenes), design = des_mat)

# Apply empirical Bayes to smooth standard errors
fit <- limma::eBayes(fit)

# Apply multiple testing correction and obtain stats
stats_df <- limma::topTable(fit, number = ncol(module_eigengenes)) %>%
  tibble::rownames_to_column("module") %>%
  arrange(adj.P.Val)

# Merge eigengenes with metadata
df.me <- module_eigengenes %>%
  tibble::rownames_to_column("sample_id_full") %>%
  pivot_longer(cols = -sample_id_full, values_to = "expression",
               names_to = "module") %>%
  left_join(meta)

# Plot eigengenes
p <- df.me %>%
  # Arrange orders of module to be the most significant to the least
  mutate(module = factor(module, levels = stats_df$module)) %>%
  ggplot(aes(x = CKD, y = expression, color = CKD)) +
  geom_boxplot(width = 0.2, outlier.shape = NA) +
  # A sina plot to show all of the individual data points
  ggforce::geom_sina(maxwidth = 0.3, alpha = 0.5, size = 0.5) +
  theme_classic() +
  facet_wrap(vars(module)) +
  scale_color_manual(values = ckd_pal)
ggsave(here(plot_dir, "Eigengene module expression.pdf"), plot= p,
       width = 10, height = 8)

# What genes are which module?
gene_module_key <- tibble::enframe(bwnet$colors, name = "gene_id", value = "module") %>%
  # Let's add the `ME` part so its more clear what these numbers are and it matches elsewhere
  dplyr::mutate(module = paste0("ME", module)) %>%
  # Join with DESeq2 results
  left_join(res)
  
write_csv(gene_module_key, file = here(out_dir, "gene_level", "gene module with DESeq2 cores.csv"))

# Dclk1 is in ME6 but ME6 expression goes down in CKD? It could be because that Dclk1 has a negative module membership for ME6. Check the correlation:
kME_table <- signedKME(normalized_counts, datME = bwnet$MEs,
                       outputColumnName = "kME")%>%
  rownames_to_column("gene_id")
# Dclk1 has a correlation = -0.94 with ME6!
write_csv(kME_table, file = here(out_dir, "gene_level", "gene module membership scores per gene.csv"))  
