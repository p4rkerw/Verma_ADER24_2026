# This code is for visualizing the transcript usage/expression of a gene of interest 
# in the bulk long read data. To run this, install the libraries in the docker container
# and load the Rdata file.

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
# BiocManager::install("DRIMSeq")
library(DRIMSeq)
# remotes::install_github("dzhang32/ggtranscript")
library(ggtranscript)

#### Directories ####
proj_dir <- here("~/v/ADER24_LongRead")
data_dir <- here(proj_dir, "data")
meta_dir <- here(proj_dir, "meta")

# Directory for analysis and plots
out_dir <- here(proj_dir, "analysis")

#### Load data ####
load(here(out_dir, "tx_level", "transcript expression and usage data.RData"))


#### Functions to plot ####
# Plot transcript expression for one gene with wald probability testing CKD vs non-CKD
plot_vst_tx_pval <- function(gene, vsd = vsd_tx,
                             .fillby = "CKD",
                             .colorby = "CKD"){
  avail_tx <- rownames(vsd_tx)
  tx_gene <- filter(gtf_model, gene_id == !!gene, type == "transcript") %>%
    pull(transcript_id) %>%
    unique()
  tx <- intersect(tx_gene, avail_tx)
  if(length(tx) == 0){
    stop("No abundantly transcribed transcript found!")
  }
  if(length(tx) == 1){
    vst_exp <- assay(vsd)[tx,] %>%
      t() %>%
      as.data.frame()
    rownames(vst_exp) <- tx
  }else{
    vst_exp <- assay(vsd)[tx,] %>%
      as.data.frame()
  }
  vst <-  vst_exp %>%
    tibble::rownames_to_column("transcript_id") %>%
    filter(transcript_id %in% tx) %>%
    tidyr::pivot_longer(cols = -transcript_id,
                        names_to = "sample_id_full",
                        values_to = "counts") %>%
    left_join(meta) %>%
    left_join(res.df) %>%
    # Recalculate the p value based on the current gene
    mutate(padj2 = p.adjust(pvalue, method = "fdr")) %>%
    group_by(transcript_id) %>%
    mutate(y_pos = min(counts) - 0.05)
  vst %>%
    mutate(age_wks = factor(age_wks)) %>%
    ggplot(aes(x = CKD, y = counts, color = !!sym(.colorby), 
               fill = !!sym(.fillby)))+
    geom_boxplot(alpha = 0.6)+
    geom_point(alpha = 0.9, position = position_dodge(width = 0.75))+
    geom_text(
      # Only report pvalues because we are mostly interested in the DCX isoform and do not want to involve other p-values
      aes(y = y_pos, label = paste0("padj = ", signif(padj2, 3))), 
      x = 1.5, color = "#757471",
      fontface = "italic", family = "sans", inherit.aes = FALSE, alpha = 1, size = 4
    )+
    facet_wrap(vars(transcript_id), scales = "free_y", nrow = 1)+
    ggsci::scale_color_lancet()+
    ggsci::scale_fill_lancet()+
    xlab("Groups")+
    ylab("VST Normalized counts of transcript")+
    ggtitle(paste0("Normalized expressions in bulk long read for ", gene))+
    theme_classic() +
    theme(text = element_text(family = "sans"))
}

# plot transcript usage for one gene with DRIMSeq p value testing CKD vs non-CKD
plot_transcript_usage <- function(gene_of_interest, .colorby = "CKD", .fillby = "CKD") {
  
  gtf_gene <- dplyr::filter(gtf_model, gene_id == !!gene_of_interest)
  
  pvals <- res_dm.t %>%
    dplyr::filter(gene_id == gene_of_interest)
  
  df <- DRIMSeq::counts(dm) %>%
    dplyr::filter(gene_id == gene_of_interest) %>%
    dplyr::select(-gene_id) %>%
    tibble::column_to_rownames("feature_id") %>%
    as.matrix() %>%
    prop.table(margin = 2) %>%
    as.data.frame() %>%
    tibble::rownames_to_column("feature_id") %>%
    tidyr::pivot_longer(
      cols = -feature_id,
      names_to = "sample_id",
      values_to = "proportions"
    ) %>%
    dplyr::mutate(sample_id = stringr::str_replace(sample_id, "\\.", "-")) %>%
    dplyr::left_join(meta_dm) %>%
    dplyr::arrange(-proportions) %>%
    dplyr::left_join(pvals) %>%
    dplyr::mutate(
      feature_id = factor(feature_id, levels = unique(feature_id)),
      age_wks = factor(age_wks)
    ) %>%
    dplyr::group_by(feature_id) %>%
    dplyr::mutate(y_pos = max(proportions) - 0.03) %>%
    dplyr::ungroup()
  
  ggplot(
    df,
    aes(
      x = feature_id, y = proportions,
      fill = !!sym(.fillby), color = !!sym(.colorby)
    )
  ) +
    geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    geom_point(position = position_dodge(width = 0.75)) +
    geom_text(
      aes(
        x = feature_id, y = y_pos,
        label = paste0("p = ", signif(pvalue, 3))
      ),
      inherit.aes = FALSE,
      color = "grey30",
      fontface = "plain",
      family = "Helvetica Light"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(
        angle = 45, hjust = 1, vjust = 1, size = 10
        )
      )+
    theme(text = element_text(family = "sans"))+
    labs(title = paste0("Transcript usage: ", gene_of_interest)) +
    ggsci::scale_color_lancet()+
    ggsci::scale_fill_lancet()
}

# plot transcript structure for one gene

plot_transcript_structure <- function(.gene = "Dclk1"){
  gtf_gene <- filter(gtf_all, gene_id == !!.gene)
  gtf_gene_found <- filter(gtf_model, gene_id == !!.gene) # for transcript found in the data
  
  gtf_gene <- gtf_gene %>%
    mutate(in_data = transcript_id %in% unique(gtf_gene_found$transcript_id))
  
  gene_exons <- gtf_gene %>% dplyr::filter(type == "exon")
  gene_cds <- gtf_gene %>% dplyr::filter(type == "CDS")
  p <- gene_exons %>%
    ggplot(aes(
      xstart = start,
      xend = end,
      y = transcript_id
    )) +
    ggtranscript::geom_range(
      aes(color = in_data, fill = in_data),
      height = 0.25
    )+
    ggtranscript::geom_intron(
      data = to_intron(gene_exons, group_var = "transcript_id"),
      aes(strand = strand), arrow.min.intron.length = 50000
    ) +
    ggtitle(.gene) +
    theme_classic()+
    labs(x = unique(gene_exons$seqnames))+
    ggsci::scale_color_aaas()+
    ggsci::scale_fill_aaas()+
    theme(text = element_text(family = "sans"))
  p
}

# An aggregated plot for transcript expression, transcript usage and transcript structure using functions above
plot_transcript_all <- function(.gene, .fillby = "CKD",.colorby = "CKD"){
  p1 <- plot_vst_tx_pval(gene = .gene, .fillby = .fillby, .colorby = .colorby) +
    labs(title = paste0("Normalized transcript expression: ", .gene))
  p2 <- plot_transcript_usage(gene_of_interest = .gene, .fillby = .fillby, 
                              .colorby = .colorby) + 
    theme(axis.text.x = element_text(
      angle = 90, hjust = 1, vjust = 1, size = 10
    )) +
    coord_flip()+
    labs(title = paste0("Transcript usage: ", .gene), x = NULL)
  
  p3 <- plot_transcript_structure(.gene = .gene) +
    labs(title = paste0("Transcripts: ", .gene), y = NULL)
  p4 <- ggpubr::ggarrange(p2, p1, nrow = 2, labels = c("A","B"))
  ggpubr::ggarrange(p4, p3, ncol = 2, 
                    labels = c(NA,"C")                                        
  ) 
}

#### Test plots ####
plot_transcript_all("Dclk1")
p <- plot_transcript_all("Dclk1")
# cairo_pdf is important for exporting the fonts
ggsave(here(out_dir, "plot", "Dclk1 isoform usage.pdf"), device = cairo_pdf, plot = p, width = 15, height = 8)


