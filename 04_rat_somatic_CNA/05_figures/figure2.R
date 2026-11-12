# run in rstudio server with NAS mount
# navigate browser to localhost:8888
# SCRATCH1=/mnt/h/scratch
# workdir=/home/rstudio
# docker run -it --rm \
# -p 8888:8787 \
# -e DISABLE_AUTH=true \
# -v /mnt/g/reference:$workdir/reference \
# -v $workdir:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# -v /mnt/h/scratch:$workdir/scratch \
# p4rkerw/sctools:R4.3.2d

# 1Mb bin genome wide accessibility for DEFND-seq vs multiomes
library(Matrix)
library(data.table)
library(dplyr)
library(ggplot2)

library(Matrix)
library(data.table)

library(Matrix)
library(data.table)

path <- "scratch/RAID25/chasm/fragment_counts"

files <- list.files(
  path = path,
  pattern = "cellx_macs3-aggr_1Mb_region.rds",
  recursive = TRUE,
  full.names = TRUE
)

# extract library ID from directory name
get_library_id <- function(x) {
  sub(".*/([^/]+)/cellx_macs3-aggr_1Mb_region.rds", "\\1", x)
}

# extract chromosome from bin name "chr1-1-999859"
get_chr <- function(bin_names) {
  sub("(chr[^-]+).*", "\\1", bin_names)
}

compute_zero_prop_cells <- function(file) {
  mat <- readRDS(file)

  # chromosome for each bin
  chr <- get_chr(rownames(mat))
  chr_levels <- unique(chr)

  # global metrics
  nz <- colSums(mat != 0)
  total_bins <- nrow(mat)
  depth <- colSums(mat)

  zero_prop <- 1 - (nz / total_bins)
  zero_prop_norm <- zero_prop / log10(depth + 1)

  # per-chromosome zero_prop + zero_prop_norm
  chr_zero_list <- lapply(chr_levels, function(ch) {
    idx <- which(chr == ch)
    nz_chr <- colSums(mat[idx, ] != 0)
    total_chr_bins <- length(idx)
    zero_prop_chr <- 1 - (nz_chr / total_chr_bins)
    zero_prop_chr_norm <- zero_prop_chr / log10(depth + 1)

    list(zero_prop_chr = zero_prop_chr,
         zero_prop_chr_norm = zero_prop_chr_norm)
  })

  names(chr_zero_list) <- chr_levels

  # build output table
  dt <- data.table(
    library_id = get_library_id(file),
    cell = colnames(mat),
    zero_prop = zero_prop,
    zero_prop_norm = zero_prop_norm,
    depth = depth
  )

  # add chromosome-specific columns
  for (ch in chr_levels) {
    dt[[paste0("zero_prop_", ch)]] <- chr_zero_list[[ch]]$zero_prop_chr
    dt[[paste0("zero_prop_norm_", ch)]] <- chr_zero_list[[ch]]$zero_prop_chr_norm
  }

  dt
}

res <- rbindlist(lapply(files, compute_zero_prop_cells))

head(res)

res <- res %>%
  distinct(library_id, cell, .keep_all = TRUE)

# apply to all libraries
res <- rbindlist(lapply(files, compute_zero_prop_cells))
res$is_defnd <- grepl("ADER24", res$library_id)

# compare defnd vs multiome genome wide coverage
p1 <- res %>% ggplot(aes(1 - zero_prop, fill=is_defnd, alpha=0.5)) + geom_density()
  ggplot(res, aes(log10(depth), 1 - zero_prop, color = is_defnd)) +
    stat_density_2d(aes(fill = is_defnd), geom = "polygon", alpha = 0.2) +
    scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "#1f78b4")) +
    scale_fill_manual(values = c("FALSE" = "gray80", "TRUE" = "#1f78b4")) +
    theme_bw() +
    theme(
      text = element_text(color = "black"),
      axis.text = element_text(size = 14, color = "black"),
      axis.title = element_text(size = 16, color = "black"),
      legend.text = element_text(size = 14, color = "black"),
      legend.title = element_text(size = 16, color = "black")
    )

female_libs <- c(
  "ADER24-F021-KYC-LN-01-DEFND-RNA",
  "ADER24-F022-KYC-LN-01-DEFND-RNA",
  "ADER24-F031-KYC-LN-01-DEFND-RNA",
  "ADER24-F032-KYC-LN-01-DEFND-RNA",
  "ADER24-F081-KYC-LN-01-DEFND-RNA",
  "ADER24-F091-KYC-LN-01-DEFND-RNA",
  "ADER24-F331-KYC-LN-01-DEFND-RNA",
  "ADER24-F332-KYC-LN-01-DEFND-RNA"
)

res$is_female <- res$library_id %in% female_libs

p2 <- res %>%
  ggplot(aes(log10(depth), 1 - zero_prop_chrX, color = is_defnd)) +
  stat_density_2d(aes(fill = is_defnd), geom = "polygon", alpha = 0.2) +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "#1f78b4")) +
  scale_fill_manual(values = c("FALSE" = "gray80", "TRUE" = "#1f78b4")) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1.0),
    labels = c("0", "0.5", "1.0"),
    minor_breaks = seq(0, 1, by = 0.1)
  ) +
  theme_bw() +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    legend.text = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 16, color = "black")
  )
p3 <- res %>%
  filter(is_female == FALSE) %>%
  ggplot(aes(log10(depth), 1 - zero_prop_chrY, color = is_defnd)) +
  stat_density_2d(aes(fill = is_defnd), geom = "polygon", alpha = 0.2) +
  scale_color_manual(values = c("FALSE" = "gray70", "TRUE" = "#1f78b4")) +
  scale_fill_manual(values = c("FALSE" = "gray80", "TRUE" = "#1f78b4")) +
  scale_y_continuous(
    breaks = c(0, 0.5, 1.0),
    labels = c("0", "0.5", "1.0"),
    minor_breaks = seq(0, 1, by = 0.1)
  ) +
  theme_bw() +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    legend.text = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 16, color = "black")
  )



###############################################################################
###############################################################################
# run in rstudio server with NAS mount
# navigate browser to localhost:8888
# SCRATCH1=/mnt/h/scratch
# workdir=/home/rstudio
# docker run -it --rm \
# -p 8888:8787 \
# -e DISABLE_AUTH=true \
# -v /mnt/g/reference:$workdir/reference \
# -v $workdir:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# -v /mnt/h/scratch:$workdir/scratch \
# p4rkerw/sctools:R4.3.2d

df_scaled <- fread(here('scratch/RAID25/chasm/model2_NB/df_scaled.csv'))
df_scaled$is_multiome <- grepl("RAID25", df_scaled$library_id)
chrom_levels <- paste0("chr",c(seq(1:20),"X","Y"))

df_scaled <- df_scaled %>%
  mutate(calledCNA = p_val_adj < 0.05)


df_scaled %>%
  filter(chrom %in% c("chr2","chr12","chrX","chrY")) %>%
  mutate(chrom = factor(chrom, levels = chrom_levels)) %>%
  filter(is_multiome != TRUE) %>%
  ggplot(aes(
    x = centered_sqrt_chrom_frags,
    fill = ade_treatment,
    alpha = calledCNA
  )) +
  
  # abundance-weighted density
  geom_density(aes(y = after_stat(count))) +
  
  facet_wrap(~ sex + chrom, ncol = 3) +
  
  scale_fill_manual(
    values = c(
      "Yes" = "#e31a1c",   # adenine diet = red
      "No"  = "gray70"     # control diet = gray
    )
  ) +
  
  scale_alpha_manual(
    values = c(
      "TRUE"  = 0.8,       # darker for CNA+
      "FALSE" = 0.3        # lighter for CNA–
    )
  ) +
  
  theme_bw() +
  labs(
    fill = "Adenine Diet",
    alpha = "CNA Called"
  ) +
  xlab("Normalized fragment count") +
  ylab("Weighted density (reflects abundance)") +
  coord_cartesian(xlim = c(-0.25, 0.25))


###############################################################################
###############################################################################
# digital pcr for chr12, X, Y, MT
library(dplyr)
library(ggplot2)
library(openxlsx)
library(stringr)
library(openxlsx)
library(stringr)
library(data.table)

df <- fread("scratch/ADER24_dpcr/ADER24_chr1_X_Y_summary.csv")
colnames(df) <- make.names(colnames(df), unique = TRUE)

df <- df %>%
  dplyr::filter(Group != "QCFAIL", Well != "Average") 

meta <- fread("scratch/ADER24_dpcr/ADER24_meta.csv") %>%
  dplyr::mutate(cage_id = substr(Animal.ID, 1, nchar(Animal.ID) - 1),
                sex = SEX,
                time = TIME.MONTHS,
                diet = DIET) %>%
  dplyr::select(cage_id, sex, time, diet)

res.df <- df %>%
  dplyr::filter(grepl("KYC", Sample)) %>%
  dplyr::mutate(cage_id = str_split(Sample, pattern = "[_ ]", simplify=TRUE)[,1]) %>%
  dplyr::mutate(cage_id = substr(cage_id, 1, nchar(cage_id) - 1)) %>%
  dplyr::filter(str_detect(cage_id,"^A|^C")) %>%
  left_join(meta, by = "cage_id", multiple = "all")

target_cols <- colnames(res.df)[grepl("Target", colnames(res.df))]
copy_cols   <- colnames(res.df)[grepl("Copy", colnames(res.df))]

for (i in seq_along(copy_cols)) {
  
  target_val <- res.df %>% pull(target_cols[i]) %>% unique() %>% first()
  
  # Skip if target is empty or NA
  if (is.na(target_val) || target_val == "") next
  
  res.df <- res.df %>%
    rename(!!target_val := !!sym(copy_cols[i]))
}

# chrX copy number plot
library(dplyr)
library(broom)

pvals_chrX <- res.df %>%
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  group_by(sex) %>%
  do(
    broom::tidy(
      wilcox.test(rn7_chrX_Ftx ~ diet_group, data = .)
    )
  ) %>%
  ungroup()
pvals_chrX <- pvals_chrX %>%
  mutate(label = paste0("p = ", signif(p.value, 3)))


dpcr_p1 <- res.df %>%
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  ggplot(aes(x = sex, 
             y = rn7_chrX_Ftx,
             fill = diet_group,
             color = diet_group)) +

  geom_boxplot(
    alpha = 0.7,
    outlier.alpha = 0.3,
    width = 0.4,
    position = position_dodge(width = 0.8)
  ) +

  scale_fill_manual(
    values = c(
      "Adenine" = "#e31a1c",
      "Control" = "gray70"
    )
  ) +
  scale_color_manual(
    values = c(
      "Adenine" = "#e31a1c",
      "Control" = "gray40"
    )
  ) +

  ggtitle("chrX") +
  coord_cartesian(ylim = c(0, 3)) +
  theme_bw() +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black"),
    legend.title = element_text(size = 16, color = "black"),
    legend.text = element_text(size = 14, color = "black"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal"
  ) +
  labs(
    x = NULL,                     # REMOVE "Sex"
    y = "chrX copy number",
    fill = "Diet",
    color = "Diet"
  ) +
  geom_text(
    data = pvals_chrX,
    aes(x = sex, y = 3, label = label),
    inherit.aes = FALSE,
    size = 5
  ) 



#########
# chrY dpcr plot
pvals_chrY <- res.df %>%
  filter(sex == "M") %>%                     # only males
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  do(
    broom::tidy(
      wilcox.test(rn7_chrY_Eif2s3y ~ diet_group, data = .)
    )
  ) %>%
  mutate(label = paste0("p = ", signif(p.value, 3)))

dpcr_p2 <- res.df %>%
  filter(sex == "M") %>% 
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  ggplot(aes(
    x = sex,
    y = rn7_chrY_Eif2s3y,
    fill = diet_group,
    color = diet_group          # <-- ensures adenine never turns gray
  )) +
  
  # Side-by-side boxplots
  geom_boxplot(
    alpha = 0.7,
    outlier.alpha = 0.3,
    width = 0.4,
    position = position_dodge(width = 0.8)
  ) +
  
  scale_fill_manual(
    values = c(
      "Adenine" = "#e31a1c",
      "Control" = "gray70"
    )
  ) +
  scale_color_manual(
    values = c(
      "Adenine" = "#e31a1c",
      "Control" = "gray40"
    )
  ) +
  
  ggtitle("chrY") +
  coord_cartesian(ylim = c(0, 3)) +
  theme_bw() +
  theme(
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black"),
    legend.title = element_text(size = 16, color = "black"),
    legend.text = element_text(size = 14, color = "black"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal"
  ) +
  labs(
    x = NULL,                     # REMOVE "Sex"
    y = "chrY copy number",
    fill = "Diet",
    color = "Diet"
  ) +
  # p-value annotation
  geom_text(
    data = pvals_chrY,
    aes(x = "M", y = 3, label = label),
    inherit.aes = FALSE,
    size = 5
  ) 

library(grid)
library(gtable)
library(gridExtra)

# Put your plots into a list
plots <- list(dpcr_p1, dpcr_p2, dpcr_p3, dpcr_p4)

# Convert each to a gtable
gt <- lapply(plots, ggplotGrob)

# Find the maximum panel width across all plots
maxWidth <- do.call(grid::unit.pmax, lapply(gt, function(x) x$widths))

# Apply the max width to each plot
gt <- lapply(gt, function(x) {
  x$widths <- maxWidth
  x
})

# Arrange with aligned axes
grid.arrange(grobs = gt, ncol = 2)


######
# plot for chr12
df2 <- fread("scratch/ADER24_dPCR/ADER24_chr1_10_12_X_summary.csv")
colnames(df2) <- make.names(colnames(df2), unique = TRUE)

df2 <- df2 %>%
  dplyr::filter(Group != "QCFAIL", Well != "Average") 

res2.df <- df2 %>%
  dplyr::filter(grepl("KYC", Sample)) %>%
  dplyr::mutate(cage_id = str_split(Sample, pattern = "[_ ]", simplify=TRUE)[,1]) %>%
  dplyr::mutate(cage_id = substr(cage_id, 1, nchar(cage_id) - 1)) %>%
  dplyr::filter(str_detect(cage_id,"^A|^C")) %>%
  left_join(meta, by = "cage_id", multiple = "all")

target_cols <- colnames(res2.df)[grepl("Target", colnames(res2.df))]
copy_cols   <- colnames(res2.df)[grepl("Copy", colnames(res2.df))]

for (i in seq_along(copy_cols)) {
  
  target_val <- res2.df %>% pull(target_cols[i]) %>% unique() %>% first()
  
  # Skip if target is empty or NA
  if (is.na(target_val) || target_val == "") next
  
  res2.df <- res2.df %>%
    rename(!!target_val := !!sym(copy_cols[i]))
}

library(dplyr)
library(broom)

pvals_chr12 <- res2.df %>%
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  do(
    broom::tidy(
      wilcox.test(rn7_chr12_Myh11 ~ diet_group, data = .)
    )
  ) %>%
  ungroup() %>%
  mutate(label = paste0("p = ", signif(p.value, 3)))

dpcr_p3 <- res2.df %>%
  mutate(
    diet_group = ifelse(diet == "CONTROL", "Control", "Adenine")
  ) %>%
  ggplot(aes(x = diet_group, 
             y = rn7_chr12_Myh11,
             fill = diet_group,
             color = diet_group)) +

  geom_boxplot(
    alpha = 0.7,
    outlier.alpha = 0.3,
    width = 0.5
  ) +

  scale_fill_manual(values = c("Adenine" = "#e31a1c", "Control" = "gray70")) +
  scale_color_manual(values = c("Adenine" = "#e31a1c", "Control" = "gray40")) +

  ggtitle("chr12") +
  coord_cartesian(ylim = c(0, 3)) +
  theme_bw() +
  theme(
    legend.position = "none",
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black")
  ) +
  labs(
    x = NULL,                     # REMOVE "Diet"
    y = "chr12 Myh11 copy number"
  ) +
  geom_text(
    data = pvals_chr12,
    aes(x = 1.5, y = 3, label = label),
    inherit.aes = FALSE,
    size = 5
  )


####
# chrM mtCN dpcr plots
df3 <- fread("scratch/ader24_mtcn/ADER24_MITO_chr1_chrM_summary.csv") %>%
  as.data.frame() 
colnames(df3) <- make.unique(colnames(df3))

df3 <- df3 %>%
  filter(!(str_detect(Sample, "QCF"))) %>%
  filter(Sample != "EMPTY") %>%
  filter(Well != "Average")

df3 <- df3 %>%
  mutate(is_adenine = str_sub(Sample, 1, 1))

toplot <- df3 %>%
  filter(!(str_detect(Sample, "QCF"))) %>%
  filter(Sample != "EMPTY") %>%
  filter(Well != "Average") %>%
  mutate(is_adenine = factor(str_sub(Sample, 1, 1), levels = c("A","C"))) %>%
  group_by(Sample, is_adenine) %>%
  summarize(
    chr1 = mean(Conc.),
    Nd1  = mean(Conc..1),
    Nd4  = mean(Conc..3),
    .groups = "drop"
  )

pvals_mtcn <- toplot %>%
  do(
    broom::tidy(
      wilcox.test(Nd1/chr1 ~ is_adenine, data = .)
    )
  ) %>%
  mutate(label = paste0("p = ", signif(p.value, 3)))

dpcr_p4 <- toplot %>%
  mutate(
    diet_group = ifelse(is_adenine == "A", "Adenine", "Control")
  ) %>%
  ggplot(aes(
    x = diet_group,
    y = Nd1 / chr1,
    fill = diet_group,
    color = diet_group
  )) +

  geom_boxplot(
    alpha = 0.7,
    outlier.alpha = 0.3,
    width = 0.5
  ) +

  scale_fill_manual(values = c("Adenine" = "#e31a1c", "Control" = "gray70")) +
  scale_color_manual(values = c("Adenine" = "#e31a1c", "Control" = "gray40")) +

  ggtitle("mtCN") +
  theme_bw() +
  theme(
    legend.position = "none",
    text = element_text(color = "black"),
    axis.text = element_text(size = 14, color = "black"),
    axis.title = element_text(size = 16, color = "black"),
    plot.title = element_text(size = 18, face = "bold", color = "black")
  ) +
  labs(
    x = NULL,                     # REMOVE "Diet"
    y = "Nd1 / chr1 (relative mtCN)"
  ) +
  geom_text(
    data = pvals_mtcn,
    aes(
      x = 1.5,
      y = max(toplot$Nd1/toplot$chr1) * 1.05,
      label = label
    ),
    inherit.aes = FALSE,
    size = 5
  )


library(grid)
library(gtable)
library(gridExtra)

# Put your plots into a list
plots <- list(dpcr_p1, dpcr_p2, dpcr_p3, dpcr_p4)

# Convert each to a gtable
gt <- lapply(plots, ggplotGrob)

# Find the maximum panel width across all plots
maxWidth <- do.call(grid::unit.pmax, lapply(gt, function(x) x$widths))

# Apply the max width to each plot
gt <- lapply(gt, function(x) {
  x$widths <- maxWidth
  x
})

# Arrange with aligned axes
grid.arrange(grobs = gt, ncol = 2)






###############################################################################
###############################################################################
# DEGs and gsea for cells with CNA
srat <- readRDS('scratch/RAID25/gex_aggr_prep/step2_anno_40.rds')

library(dplyr)
library(stringr)
library(tibble)
library(Seurat)
                                            
meta <- srat@meta.data %>% rownames_to_column(var = "srat_barcode") %>% select(library_id, srat_barcode, barcode)

# load barcode conversion file
barcode_convert <- fread('reference/barcode_conversion_10Xmultiome.csv')

df_scaled_clean <- df_scaled %>%
  mutate(
    ATAC_bc = str_remove(barcode, "-\\d+$")
  )


df_scaled_clean <- df_scaled_clean %>% left_join(barcode_convert, by = "ATAC_bc")

meta_clean <- meta %>%
  mutate(
    GEX_bc = srat_barcode %>%
      str_remove("^.*_") %>%        # remove prefix (ader24_, raid25_, etc.)
      str_remove("-\\d+$")          # remove numeric suffix
  ) %>%
  mutate(
    library_id = str_remove(library_id, "-[A-Za-z0-9]+$")
  )

merged <- df_scaled_clean %>%
  left_join(meta_clean %>% select(library_id, GEX_bc, srat_barcode),
            by = c("library_id", "GEX_bc"))


test <- merged %>% filter(is_multiome != "TRUE", celltype %in% c("PST","PCT"), ade_treatment == "No", calledCNA == "TRUE") %>%
  pull(srat_barcode) %>% unique()
ref <- merged %>% filter(is_multiome != "TRUE", celltype %in% c("PST","PCT"), ade_treatment == "No", calledCNA == "FALSE") %>%
  pull(srat_barcode) %>% unique()

ref <- ref[!(ref %in% test)]
deg_pt_cna <- FindMarkers(srat, ident.1 = test, ident.2 = ref)

test <- merged %>% filter(is_multiome != "TRUE", celltype %in% c("PST","PCT"), ade_treatment == "Yes", calledCNA == "TRUE") %>%
  pull(srat_barcode) %>% unique()
ref <- merged %>% filter(is_multiome != "TRUE", celltype %in% c("PST","PCT"), ade_treatment == "Yes", calledCNA == "FALSE") %>%
  pull(srat_barcode) %>% unique()

ref <- ref[!(ref %in% test)]
deg_pt_adenine_cna <- FindMarkers(srat, ident.1 = test, ident.2 = ref)

                                            
run_fgsea_hallmark <- function(df) {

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
    title = paste("Hallmark fgsea")
  ) +
  theme_bw(base_size = 14)

  return(df_plot)
}

BiocManager::install(c('msigdbr','org.Rn.eg.db'))
                                            
res <- run_fgsea_hallmark(deg_pt_cna)
ggplot(res, aes(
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
    title = paste("Hallmark fgsea")
  ) +
  theme_bw(base_size = 14)
                                            
###############################################################################
###############################################################################


