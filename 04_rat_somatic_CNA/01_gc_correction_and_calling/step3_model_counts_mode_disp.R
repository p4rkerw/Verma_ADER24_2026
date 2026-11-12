# gc_model variant: args[6] = dispersion grouping, "pooled" (original: 20 expected-depth bins over all chromosomes) or
# "chrom" (20 expected-depth bins within each chromosome, so each chromosome gets its own mean-variance -> phi fit;
# absorbs chromosome-specific excess variance such as chr10/chr12 in DEFND-seq). Otherwise identical to
# model1_calibration/scripts/step3_model_counts_mode_param.R.
# Calibration variant of RAID25-main gex_prep/chasm/model1_NB/step3_model_counts_mode.R (via model1_NB_anno40 copy).
# Changes only: args[4] = output model folder under project/chasm, args[5] = var_cut_off (tail-trim fraction for the
# mean/variance -> dispersion estimate; original 0.03). With var_cut_off = 0 no trimming filter is applied (the original
# strict-inequality filter would still drop each bin's min/max read depths, including zeros).
# Copy of RAID25-main gex_prep/chasm/model1_NB/step3_model_counts_mode.R; only change: output to chasm/model1_NB_anno40
# Rerun 2026-10-13 because the Apr 20 model1_NB run used an older step2_anno.csv (pre-finalized labels, e.g. "PT");
# step2_anno.csv now equals step2_anno_40 (finalized Seurat annotation).
# SCRATCH1=/mnt/h/scratch
# docker run -it --rm \
# --workdir $HOME \
# -v /mnt/h/scratch/RAID25:$HOME/project \
# -v /mnt/z/RAID25:$HOME/RAID25 \
# -v /mnt/z/ADER24:$HOME/ADER24 \
# -v /mnt/g/github_repository/RAID25:$HOME/github \
# -v /mnt/g/reference:$HOME/reference \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/h/scratch" \
# p4rkerw/sctools:R4.3.2 R

suppressMessages ({
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(here)
library(Hmisc)
library(data.table)
})

args <- commandArgs(trailingOnly=TRUE)
library_id_sel <- args[1]
datadir <- args[2]
feature_counts <- args[3]

print(library_id_sel)
print(feature_counts)

# library_id_sel <- "ADER24-M351-KYC-LN-01-DEFND-RNA"
# datadir <- "project/chasm/fragment_counts"
# feature_counts <- "cellx_macs3-aggr_region_5Mb_accessibility_metrics.csv"  

inputdir <- here(datadir, library_id_sel)
model_dir <- args[4]
outputdir <- here("project","chasm",model_dir,library_id_sel)
dir.create(here(outputdir, "plots_mode"), recursive=TRUE)
refdir <- here("reference")

disp_group <- if (length(args) >= 6) args[6] else "pooled"; stopifnot(disp_group %in% c("pooled", "chrom"))
var_cut_off <- as.numeric(args[5]) # original: 3 * 0.01 (remove top and bottom 3% when calculating coverage mean and variance)

# ==============================================================================
# Read data
# ==============================================================================
print(paste0('Reading in data from', here(inputdir, feature_counts)))

# keep depth columns and discard accessibility fraction per chromosome
read_depth <- fread(here(inputdir, feature_counts)) %>%
  select(barcode, matches("depth"))

# read in aggregated gex barcode annotations
bcanno <- fread('project/gex_aggr_prep/step2_anno.csv') 
bcanno <- bcanno %>% filter(str_detect(library_id,library_id_sel))
bcanno$GEX_bc <- str_split(bcanno$barcode, pattern="-", simplify=TRUE)[,1]

# load barcode conversion file
barcode_convert <- fread('reference/barcode_conversion_10Xmultiome.csv')

# convert GEX to ATAC barcodes for cellranger in ADER24 (but not cellranger-arc in RAID25)
if (str_detect(library_id_sel, "ADER24")) {

  bcanno <- bcanno %>%
    left_join(barcode_convert, by = "GEX_bc") %>%
    mutate(barcode = paste0(ATAC_bc, "-1")) %>%
    select(barcode, library_id, celltype)

} else {

  bcanno <- bcanno %>%
    mutate(barcode = paste0(GEX_bc, "-1")) %>%
    select(barcode, library_id, celltype)

}

read_depth <- read_depth %>%
  left_join(bcanno[, c('barcode', 'celltype')], by='barcode')

# ==============================================================================
# Estimate alpha_i
# ==============================================================================
print('Step1: Estimating cell specific factor: library size')
column_sel <- colnames(read_depth)[grepl("chr",colnames(read_depth))]
read_depth$lib_size <- rowSums(read_depth[ , column_sel, with=FALSE], na.rm=TRUE)

png(here(outputdir, "plots_mode",'lib_size_by_celltype.png'),
width=1700, height=900,res = 300)
ggplot(data=read_depth, aes(x=reorder(celltype, lib_size, median), y=lib_size)) +
geom_violin() + 
stat_summary(fun=median, geom="point", size=2, color="red") +
theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
dev.off()

# ==============================================================================
# Estimate beta_i for a given cell type
# ==============================================================================
print('Step2: Estimating region specific factor')

# read in cytoband info for hg38
cytoband <-  colnames(read_depth)[grepl("chr", colnames(read_depth))]

# convert table from wide form to long form
chrom_depth_per_cell <- tidyr::gather(read_depth, 'chrom', 'read_depth', all_of(column_sel), factor_key=TRUE)
# calculate the fraction of reads from each chrom region
chrom_depth_per_cell$beta_i_c <- chrom_depth_per_cell$read_depth / chrom_depth_per_cell$lib_size
# annotate cell type
chrom_depth_per_cell <- merge(chrom_depth_per_cell, bcanno[, c('barcode', 'celltype')], on='barcode')

# compute beta_i_c which is the fraction of reads from a particular chrom region for a specific cell type
# only consider celltype / chromosome groups with at least 20 observations in the library. trim the upper and lower extremes
# sqrt transform beta_i_c and perform kernel density estimate to obtain mode of transformed beta_i_c
# convert this estimate back by squaring it
# center the read_depth for each chromosome in each cell using the mode for that chromosome and celltype (which should have a euploid karyotype)
# if there are too few cells for kernel density estimate fall back to the median for that celltype and chromosome.
# is the mode of sqrt(beta_i_c), squared back to raw scale
beta_i_hat_per_chrom <- chrom_depth_per_cell %>%
  group_by(chrom, celltype) %>%
  summarise(
    beta_i_hat = {
      tryCatch({
        vals <- sqrt(beta_i_c)

        # basic sanity checks
        if (length(vals) < 20 || length(unique(vals)) < 2) {
          NA_real_
        } else {
          # light trimming
          q_lo <- quantile(vals, 0.05, na.rm = TRUE)
          q_hi <- quantile(vals, 0.95, na.rm = TRUE)
          vals_trim <- vals[vals >= q_lo & vals <= q_hi]

          d <- density(vals_trim, adjust = 1.5)
          sqrt_mode <- d$x[which.max(d$y)]
          sqrt_mode^2
        }
      }, error = function(e) NA_real_)
    },
    median = median(beta_i_c),
    .groups = "drop"
  ) %>%
  mutate(
    beta_i_hat = ifelse(is.na(beta_i_hat), median, beta_i_hat)
  )

png(file=here(outputdir, "plots_mode", "region_specific_factor_by_celltype.png"),
width=1700, height=600,res = 300)
ggplot(data = beta_i_hat_per_chrom) +
geom_point(aes(x=factor(chrom, levels=cytoband), y=beta_i_hat, color=celltype),size = 1) +
theme_light()+
theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) 
dev.off()

# add expected region specific factor
chrom_depth_per_cell <- merge(chrom_depth_per_cell, beta_i_hat_per_chrom, on = c('chrom', 'celltype'))

# ==============================================================================
# Estimate gamma_ci 
# ==============================================================================
print('Step3: Estimating copy number factor')
chrom_depth_per_cell$gamma_ci <- chrom_depth_per_cell$read_depth / (chrom_depth_per_cell$lib_size * chrom_depth_per_cell$beta_i_hat)

# ==============================================================================
# Estimate expected depth and examine diff
# ==============================================================================
print('Step4: Examining expected and observed depth')
chrom_depth_per_cell$expected_depth <- chrom_depth_per_cell$lib_size * chrom_depth_per_cell$beta_i_hat
chrom_depth_per_cell$diff_normed2 <- (chrom_depth_per_cell$read_depth - chrom_depth_per_cell$expected_depth) / sqrt(chrom_depth_per_cell$expected_depth)

x <- seq(0, 2000, 5)
y_sqrtx <- sqrt(x) # one copy gain
y_sqrtx_0.5 <- sqrt(x) * 0.5 # two copies gain
y_sqrtx_1.5 <- sqrt(x) * 1.5 # three copies gain
y_sqrtx_neg0.5 <- sqrt(x) * 0.5 * (-1) # one copy loss
y_sqrtx_neg <- sqrt(x) * (-1) # two copies loss
df <- data.frame(x, y_sqrtx, y_sqrtx_0.5, y_sqrtx_1.5, y_sqrtx_neg0.5, y_sqrtx_neg)

png(here(outputdir, "plots_mode", "normalized_residual_CNA_state_plot.png"),width=3000, height=3000,res = 300)
ggplot() +
geom_point(data = chrom_depth_per_cell, aes(x = expected_depth, y = diff_normed2), size=0.5) +
geom_line(data = df, aes(x = x, y = y_sqrtx_0.5, color='y = 0.5 * sqrt(x)')) +
geom_line(data = df, aes(x = x, y = y_sqrtx, color='y = sqrt(x)')) +
geom_line(data = df, aes(x = x, y = y_sqrtx_1.5, color='y = 1.5 * sqrt(x)')) +
geom_line(data = df, aes(x = x, y = y_sqrtx_neg0.5, color='y = -0.5 * sqrt(x)')) +
geom_line(data = df, aes(x = x, y = y_sqrtx_neg, color='y = -1 * sqrt(x)')) +
theme_light() +
theme(legend.position = "none")
dev.off()

# ==============================================================================
# Estimate variance
# ==============================================================================
print('Step5: Grouping cells into bins by expected depth')
# bin size is 5% of the max expected read depth (ie split regions into 20 bins based on read depth)

print('Step6: Merging neighbor bins if the number of regions in bin is < 200')
# regions are assigned to equal sized groups based on depth
# split into 20 groups with at least 200 regions per group
if (disp_group == "pooled") {
chrom_depth_per_cell$read_depth_bin <- Hmisc::cut2(chrom_depth_per_cell$expected_depth, g=20, m=200)

# convert to integer
chrom_depth_per_cell$read_depth_bin <- as.numeric(chrom_depth_per_cell$read_depth_bin)
} else {
chrom_depth_per_cell <- chrom_depth_per_cell %>% group_by(chrom) %>%
  mutate(read_depth_bin = paste(chrom, as.numeric(Hmisc::cut2(expected_depth, g=20, m=200)))) %>% ungroup() %>% as.data.frame()
}

# calculate mean and variance
# remove the top and bottom 3 % of the data to boost signal to noise ratio
mean_variance_df <- chrom_depth_per_cell %>%
group_by(read_depth_bin) %>%
filter(var_cut_off == 0 | (read_depth > quantile(read_depth, var_cut_off) & read_depth < quantile(read_depth, 1 - var_cut_off))) %>% 
summarise(var_read_depth = var(read_depth),
        mean_read_depth = mean(read_depth))

png(here(outputdir,"plots_mode", "mean_vs_var.png"),
width=500, height=500,res = 200)
ggplot() +
geom_point(data = mean_variance_df, aes(x = mean_read_depth, y = var_read_depth), size=0.5) +
geom_abline(slope = 1, intercept = 0, color='red')
dev.off()

# ==============================================================================
# Estimate dispersion
# ==============================================================================
print('Step7: Estimating dispersion')
# var = mean + mean^2 * 1/phi
mean_variance_df$phi <- (mean_variance_df$var_read_depth - mean_variance_df$mean_read_depth) / (mean_variance_df$mean_read_depth^2)
mean_variance_df$phi <- 1 / mean_variance_df$phi

png(here(outputdir, "plots_mode", "mean_vs_phi.png"))
ggplot() +
geom_point(data = mean_variance_df, aes(x = mean_read_depth, y = phi), size=0.5) 
dev.off()

# ==============================================================================
# Negative Binomial Test
# ==============================================================================
print('Step8: Performing Negative Binomial test')
chrom_depth_per_cell <- chrom_depth_per_cell %>% left_join(mean_variance_df, by='read_depth_bin')

# perform neg binom test
# Given expected depth and no CNA, what's the probability of us observing the depth
# H0: No CNA, the observed read depth is the same as the expected depth with dispersion of phi.
# H1: There's CNA, the observed read depth is different from the expected depth.
chrom_depth_per_cell$p_val <- pnbinom(q = chrom_depth_per_cell$read_depth,
                                  mu = chrom_depth_per_cell$lib_size * chrom_depth_per_cell$beta_i_hat,
                                  size = chrom_depth_per_cell$phi)

# if observed depth is greater than expected depth, take the other tail of the cumulative probability (as it's potentially a copy gain)
chrom_depth_per_cell$p_val <- ifelse(chrom_depth_per_cell$read_depth > chrom_depth_per_cell$lib_size * chrom_depth_per_cell$beta_i_hat,
                                 1 - chrom_depth_per_cell$p_val,
                                 chrom_depth_per_cell$p_val)
# chrom_depth_per_cell <- chrom_depth_per_cell[chrom_depth_per_cell$chrom != 'chr22p', ]

png(here(outputdir, "plots_mode", "p_vals.png"), width=4000, height=4500,res = 300)
ggplot() +
geom_histogram(data = chrom_depth_per_cell, aes(x = p_val), bins=100) +
facet_wrap(~factor(chrom, levels=cytoband), scales = "free_y", ncol = 5)
dev.off()

# calculate -log10(p_val)
chrom_depth_per_cell$neg_log10_p <- (-1) * log10(chrom_depth_per_cell$p_val)
# for visualization, modify super large p values
chrom_depth_per_cell$neg_log10_p_mod <- ifelse(is.infinite(chrom_depth_per_cell$neg_log10_p), 32, chrom_depth_per_cell$neg_log10_p)
chrom_depth_per_cell$neg_log10_p_mod <- ifelse(chrom_depth_per_cell$neg_log10_p > 30, 32, chrom_depth_per_cell$neg_log10_p)

png(here(outputdir, "plots_mode", "p_vals_neg_log10_volcano.png"),
width=3500, height=4500,res = 300)
ggplot() +
geom_point(data = chrom_depth_per_cell, aes(x = gamma_ci, y = neg_log10_p_mod), size = 0.1) +
geom_hline(yintercept = (-1) * log10(0.05 / nrow(chrom_depth_per_cell)), color='red', alpha=0.3) + # red line is padj threshold
facet_wrap(~factor(chrom,levels=cytoband), ncol = 5) +
xlim(c(-1, 5))
dev.off()

# FDR control
chrom_depth_per_cell$p_val_adjust <- p.adjust(chrom_depth_per_cell$p_val, 'BH')
sig <- chrom_depth_per_cell[chrom_depth_per_cell$p_val_adjust < 0.01, ] %>% na.omit()
chrom_depth_per_cell$calledCNA <- ifelse(chrom_depth_per_cell$p_val_adjust < 0.05, 'YES', 'NO')

# remove NA
chrom_depth_per_cell <- chrom_depth_per_cell %>% na.omit()

# Visualization
# red significant points are on top
png(here(outputdir, "plots_mode", "normalized_residual_CNA_state_plot_annotated.png"),
width=3000, height=3000,res = 300)
ggplot() +
geom_point(data = chrom_depth_per_cell, aes(x = expected_depth, y = diff_normed2), color='#C9C9C9', alpha=0.5, size=0.1) +
geom_point(data = sig, aes(x = expected_depth, y = diff_normed2), color='red',alpha=0.8, size=0.5) +
geom_line(data = df, aes(x = x, y = y_sqrtx_0.5), color='#FFD1DA') +
geom_line(data = df, aes(x = x, y = y_sqrtx),  color='#FBA1B7') +
geom_line(data = df, aes(x = x, y = y_sqrtx_1.5), color='#DB005B') +
geom_line(data = df, aes(x = x, y = y_sqrtx_neg0.5), color='#8CABFF') +
geom_line(data = df, aes(x = x, y = y_sqrtx_neg), color='#1D5D9B') +
facet_wrap(~celltype, scales = "free_y", ncol = 5) +
theme_light() +
theme(legend.position = "none") +
ggtitle(library_id_sel) +
ylim(c(-25, 25)) +
xlim(c(0,3000)) 
dev.off()


print('Step9: Saving results')
fwrite(chrom_depth_per_cell, here(outputdir, 'chasm_all_mode.csv'), row.names = FALSE)
fwrite(sig, here(outputdir, 'chasm_sig_mode.csv'), row.names = FALSE)
