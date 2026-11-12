### Contents  
- [IsoformSwitchAnalyzeR](#IsoformSwitchAnalyzeR)  

analyze isoquant output 

```
SCRATCH1=/mnt/g/scratch
workdir=/home/rstudio

docker run -it --rm \
    -p 8888:8787 \
    -e DISABLE_AUTH=true \
    -v /mnt/s:$workdir/data \
    -v /mnt/g/reference:$workdir/reference \
    -v $workdir:$HOME \
    -v $SCRATCH1:$SCRATCH1 \
    -e SCRATCH1="/mnt/g/scratch" \
    -v /mnt/g/scratch:$workdir/scratch \
    p4rkerw/sctools:R4.3.2 \
    bash -c "R -e \"install.packages('BiocManager'); BiocManager::install(c('DESeq2','apeglm', 'IsoformSwitchAnalyzeR'))\" && /init"

```

```
library(DESeq2)
library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(stringr)
library(ggrepel)
library(IsoformSwitchAnalyzeR)
library(stringr)
library(rtracklayer)

counts_mat <- fread(
  "scratch/RAGE24_ADER24_longread/RAGE24_ADER24.discovered_transcript_grouped_counts.tsv"
)

counts_mat <- counts_mat %>%
  column_to_rownames("gene_id") %>%
  mutate(
    across(
      everything(),
      ~replace_na(.x,0) |> round()
    )
  )

counts_mat <- as.matrix(counts_mat)
```

```
isoform_coldata <- data.frame(
  sampleID = colnames(counts_mat)
) %>%
  mutate(
    condition = case_when(
      str_detect(sampleID,"^ADER24_") ~ "Adenine",
      str_detect(sampleID,"^RAGE24_") ~ "Control",
      TRUE ~ NA_character_
    )
  )

rownames(isoform_coldata) <- isoform_coldata$sampleID

isoform_coldata
```



```
switchList <- importRdata(
  isoformCountMatrix = counts_mat,
  isoformExonAnnoation = "scratch/RAGE24_ADER24_longread/RAGE24_ADER24.transcript_models.gtf",
  designMatrix = isoform_coldata,
  showProgress = TRUE
)
```


```
switchList_filtered <- preFilter(
    switchList,
    geneExpressionCutoff = NULL,
    isoformExpressionCutoff = 0,
    IFcutoff = 0,
    removeSingleIsoformGenes = TRUE
)

keep_genes <- isoform_counts %>%
    filter(n_isoforms > 1) %>%
    pull(gene_id)

switchList_filtered$isoformFeatures <-
    switchList_filtered$isoformFeatures %>%
    filter(gene_id %in% keep_genes)

switchList_filtered$isoformFeatures %>%
     filter(gene_id == "Dclk1")
```

```
switchTest <- isoformSwitchTestSatuRn(
    switchList_filtered,
    alpha = 0.05,
    reduceToSwitchingGenes = FALSE
)
```

```
dclk1_results <- switchTest$isoformFeatures %>%
    filter(gene_id == "Dclk1")
dclk1_results %>%
    dplyr::select(
        isoform_id,
        gene_id,
        gene_name,
        iso_value_1,
        iso_value_2,
        IF1,
        IF2,
        dIF,
        isoform_switch_q_value,
        gene_switch_q_value,
        PTC
    )

```

```
extractSwitchOverlap(
  switchList = switchTest,
  filterForConsequences = FALSE,
  plotGenes = "Dclk1"
)

switchPlot(
  switchTest,
  gene = "Dclk1",
  condition1 = "Control",
  condition2 = "Adenine"
)
```

```
sig_switch_genes <- switchTest$isoformFeatures %>%
    filter(
        gene_switch_q_value < 0.05
    ) %>%
    dplyr::select(
        gene_id,
        gene_name,
        gene_switch_q_value
    ) %>%
    distinct()
```




```

# Read transcript counts. we use discovered transcript
counts_mat <- data.table::fread("scratch/RAGE24_ADER24_longread/RAGE24_ADER24.discovered_transcript_grouped_counts.tsv") %>%
  column_to_rownames("gene_id") %>%
  # in case some transcript count contains fractions:
  dplyr::mutate(across(everything(), ~ replace_na(.x, 0L)|> round()))

coldata <- data.frame(library_id = colnames(counts_mat)) %>%
  mutate(is_adenine = str_detect(library_id, "^ADER24_")) %>%
  column_to_rownames("library_id") 

dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData = coldata,
  design = ~ is_adenine
)

dds <- dds[rowSums(counts(dds)) > 10, ]

dds <- DESeq(dds)
dds <- estimateSizeFactors(dds)

vsd <- vst(dds, blind = TRUE)



res <- results(dds, name = "is_adenineTRUE")

res_ordered <- res[order(res$padj), ]

res_shrunk <- lfcShrink(dds, coef = "is_adenineTRUE", type = "apeglm")

sig <- subset(res_ordered, padj < 0.05)

# Read transcript information
gtf_model.gr <- rtracklayer::import("scratch/RAGE24_ADER24_longread/RAGE24_ADER24.transcript_models.gtf")
gtf_model <- gtf_model.gr %>% as.data.frame() %>% distinct(transcript_id, gene_id) 

res <- results(dds, name = "is_adenineTRUE")
res <- res %>% as.data.frame() %>%
  rownames_to_column(var = "transcript_id") %>%
  left_join(gtf_model[,c("transcript_id","gene_id")], by = "transcript_id")



> res %>% filter(gene_id == "Dclk1")
                    transcript_id baseMean log2FoldChange     lfcSE      stat       pvalue
1                  XM_039103255.2 16.39381       2.679660 0.2458243 10.900713 1.143581e-27
2                  XM_039103257.2 64.87418       2.680566 0.2374694 11.288050 1.503354e-29
3 transcript91448.NC_086020.1.nic 45.20164       4.222153 0.4695184  8.992519 2.416275e-19
          padj gene_id
1 3.303818e-26   Dclk1
2 4.875067e-28   Dclk1
3 3.867927e-18   Dclk1

plotMA(res_shrunk, ylim = c(-5,5))


```


pca adenine vs control
```
pca <- plotPCA(
    vsd,
    intgroup = "is_adenine",
    returnData = TRUE
)

percentVar <- round(
    100 * attr(pca,"percentVar")
)

library(ggforce)

ggplot(pca,
       aes(
           PC1,
           PC2,
           color = is_adenine
       )) +
    geom_mark_ellipse(
        aes(group = is_adenine),
        expand = unit(5, "mm"),
        linewidth = 1
    ) +
    geom_point(size = 5) +
    labs(
        x = paste0("PC1: ", percentVar[1], "%"),
        y = paste0("PC2: ", percentVar[2], "%")
    ) +
    theme_classic(base_size = 14)
```



transcript complexity
```
library(tidyverse)

detected_tx <- data.frame(
    sample = colnames(counts_mat),
    detected_transcripts = colSums(counts_mat > 0)
) %>%
    mutate(
        is_adenine = ifelse(grepl("ADER24", sample, ignore.case=TRUE),
                            "Adenine",
                            "Control")
    )


p_detected <- ggplot(
    detected_tx,
    aes(
        is_adenine,
        detected_transcripts,
        fill=is_adenine
    )
) +
    geom_boxplot(
        width=0.5,
        outlier.shape=NA
    ) +
    geom_jitter(
        width=0.15,
        size=3
    ) +
    theme_classic(base_size=14) +
    labs(
        x="",
        y="Detected transcripts"
    ) +
    theme(
        legend.position="none"
    )

p_detected

```

isoform diversity per gene
```
library(tidyverse)

tx_gene <- gtf_model %>%
    select(transcript_id, gene_id) %>%
    distinct()

detected_long <- counts_mat > 0

detected_long <- detected_long %>%
    as.data.frame() %>%
    rownames_to_column("transcript_id") %>%
    pivot_longer(
        cols = -transcript_id,
        names_to = "library_id",
        values_to = "detected"
    ) %>%
    filter(detected) %>%
    left_join(
        tx_gene,
        by = "transcript_id"
    )

isoform_complexity <- detected_long %>%
    group_by(
        library_id,
        gene_id
    ) %>%
    summarise(
        n_transcripts = n(),
        .groups = "drop"
    ) %>%
    group_by(library_id) %>%
    summarise(
        genes_detected = n(),
        mean_isoforms_per_gene = mean(n_transcripts),
        median_isoforms_per_gene = median(n_transcripts)
    ) %>%
    mutate(
        is_adenine = str_detect(library_id, "^ADER24_")
    )

p_isoform <- ggplot(
    isoform_complexity,
    aes(
        x = is_adenine,
        y = mean_isoforms_per_gene,
        fill = is_adenine
    )
) +
    geom_boxplot(
        width = 0.5,
        outlier.shape = NA
    ) +
    geom_jitter(
        width = 0.15,
        size = 3
    ) +
    scale_x_discrete(
        labels = c(
            "FALSE" = "Control",
            "TRUE" = "Adenine"
        )
    ) +
    theme_classic(base_size = 14) +
    labs(
        x = "",
        y = "Mean transcripts per gene"
    ) +
    theme(
        legend.position = "none"
    )

p_isoform
```


volcano plot with labels for genes that show switch in isoform usage
```
library(tidyverse)
library(DESeq2)
library(ggrepel)
library(ggplot2)

############################################################
# 1. Injured PT gene list
############################################################

injured_pt_genes <- fread('scratch/deg.celltype.csv') %>% filter(cluster == 3, avg_log2FC > 1, p_val_adj < 0.05) %>% pull(gene)


############################################################
# 2. Prepare DESeq2 results
############################################################

res_df <- as.data.frame(res_shrunk) %>%
    rownames_to_column("transcript_id") %>%
    left_join(
        gtf_model %>% distinct(transcript_id, gene_id),
        by="transcript_id"
    ) %>%
    mutate(
        neglog10padj = -log10(padj),
        significance = case_when(
            padj < 0.05 &
                log2FoldChange > 1 ~ "Up",
            padj < 0.05 &
                log2FoldChange < -1 ~ "Down",
            TRUE ~ "NS"
        )
    )


############################################################
# 3. Identify upregulated injured PT transcripts
############################################################

injured_up <- res_df %>%
    filter(
        gene_id %in% injured_pt_genes,
        padj < 0.05,
        log2FoldChange > 1
    )


############################################################
# 4. Identify transcript switching
############################################################

# transcript-gene map
tx_gene <- gtf_model %>%
    select(transcript_id,gene_id) %>%
    distinct()


tx_fraction <- counts_mat %>%
    as.data.frame() %>%
    rownames_to_column("transcript_id") %>%
    left_join(tx_gene, by="transcript_id") %>%
    pivot_longer(
        cols=-c(transcript_id,gene_id),
        names_to="sample",
        values_to="counts"
    ) %>%
    group_by(
        sample,
        gene_id
    ) %>%
    mutate(
        gene_total=sum(counts),
        fraction=counts/gene_total
    ) %>%
    ungroup()


usage_change <- tx_fraction %>%
    mutate(
        condition =
            ifelse(
                grepl("^ADER24_",sample),
                "Adenine",
                "Control"
            )
    ) %>%
    group_by(
        gene_id,
        transcript_id,
        condition
    ) %>%
    summarise(
        mean_fraction=mean(
            fraction,
            na.rm=TRUE
        ),
        .groups="drop"
    ) %>%
    pivot_wider(
        names_from=condition,
        values_from=mean_fraction
    ) %>%
    mutate(
        delta_fraction=Adenine-Control
    )


############################################################
# 5. Genes with transcript switching
############################################################

switch_genes <- usage_change %>%
    filter(
        abs(delta_fraction)>0.2
    ) %>%
    pull(gene_id) %>%
    unique()


############################################################
# 6. Final volcano labels
############################################################

label_genes <- injured_up %>%
    filter(
        gene_id %in% switch_genes
    ) %>%
    distinct(gene_id)


label_genes

############################################################
# Volcano plot with injured PT + transcript switching genes
# highlighted as black points
############################################################

############################################################
# Volcano plot with injured PT + transcript switching genes
# highlighted only if |log2FC| > 1
############################################################

highlight_df <- res_df %>%
    filter(
        gene_id %in% label_genes$gene_id,
        abs(log2FoldChange) > 1,
        padj < 0.05
    )


p <- ggplot(
    res_df,
    aes(
        x = log2FoldChange,
        y = neglog10padj,
        color = significance
    )
) +
    # all transcripts
    geom_point(
        alpha = 0.45,
        size = 1.5
    ) +

    # highlighted injured PT switching transcripts
    geom_point(
        data = highlight_df,
        aes(
            x = log2FoldChange,
            y = neglog10padj
        ),
        color = "black",
        size = 3
    ) +

    geom_vline(
        xintercept = c(-1, 1),
        linetype = "dashed"
    ) +

    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed"
    ) +

    scale_color_manual(
        values = c(
            "NS" = "grey75",
            "Up" = "#D55E00",
            "Down" = "#0072B2"
        )
    ) +

    theme_classic(
        base_size = 14
    ) +

    labs(
        x = "Transcript log2FC (Adenine / Control)",
        y = "-log10 adjusted P value"
    )

p
```

switchList <- importRdata(
  isoformCountMatrix = counts_mat,
  isoformExonAnnoation = "scratch/RAGE24_ADER24_longread/RAGE24_ADER24.transcript_models.gtf",
  designMatrix = designMatrix,
  showProgress = TRUE
)

###############################################################
## Filter low-expression isoforms
###############################################################

switchList_filtered <- preFilter(
  switchAnalyzeRlist = switchList,
  geneExpressionCutoff = 0,
  isoformExpressionCutoff = 0,
  IFcutoff = 0.01,
  removeSingleIsoformGenes = TRUE,
  keepIsoformInAllConditions = FALSE
)

## All Dclk1 isoforms
switchList_filtered$isoformFeatures %>%
  dplyr::filter(gene_id == "Dclk1")

###############################################################
## Differential isoform usage (SatuRn)
###############################################################

switchTest <- isoformSwitchTestSatuRn(
  switchAnalyzeRlist = switchList_filtered,
  reduceToSwitchingGenes = FALSE
)

###############################################################
## Extract all detected switches
###############################################################

switches_genes <- extractTopSwitches(
  switchAnalyzeRlist = switchTest,
  filterForConsequences = FALSE,
  n = Inf
)

# extract aa sequence, mrna sequence and coding exons for novel transcript
gtf_model.gr %>% as.data.frame() %>% filter(transcript_id == "transcript28525.NC_086030.1.nnic")

library(GenomicRanges)
library(Biostrings)
library(ORFik)

exons <- GRanges(
  seqnames = "NC_086030.1",
  ranges = IRanges(
    start = c(20760613, 20761914, 20763365, 20768458, 20770718, 20777995, 20778562, 20780032),
    end   = c(20761024, 20762043, 20763461, 20768562, 20770905, 20778121, 20778631, 20780869)
  ),
  strand = "+"
)

genome <- readDNAStringSet("reference/GCF_036323735.1_GRCr8_genomic.fna")
names(genome) <- sub(" .*", "", names(genome))

exon_seqs <- lapply(seq_along(exons), function(i) {
  chr <- as.character(seqnames(exons)[i])
  subseq(
    genome[[chr]],
    start = start(exons)[i],
    end   = end(exons)[i]
  )
})

transcript_seq <- do.call(c, exon_seqs)
transcript_seq


# Find ORFs
orfs <- findORFs(as.character(transcript_seq))
orfs <- unlist(orfs)
orfs <- orfs[width(orfs) >= 30]

# Longest ORF
best_orf <- orfs[which.max(width(orfs))]

# Extract CDS + protein
cds_seq <- subseq(transcript_seq, start(best_orf), end(best_orf))
protein <- translate(cds_seq)

# extract 5' UTR
orf_start <- start(best_orf)
utr5 <- subseq(transcript_seq, 1, orf_start - 1)
utr5


nm_exons <- GRanges(
  seqnames = "NC_086030.1",
  ranges = IRanges(
    start = c(20759366, 20760368, 20761914, 20763365,
              20768458, 20770718, 20777995, 20780032),
    end   = c(20759582, 20760565, 20762043, 20763461,
              20768562, 20770905, 20778121, 20780288)
  ),
  strand = "+"
)
  
  nm_exon_seqs <- lapply(seq_along(nm_exons), function(i) {
    subseq(genome[["NC_086030.1"]],
           start = start(nm_exons)[i],
           end   = end(nm_exons)[i])
  })
  
  nm_transcript_seq <- do.call(c, nm_exon_seqs)
  nm_transcript_seq
  
  orfs_nm <- findORFs(as.character(nm_transcript_seq))
  
  orfs_nm <- unlist(orfs_nm)
  orfs_nm <- orfs_nm[width(orfs_nm) >= 30]
  
  best_orf_nm <- orfs_nm[which.max(width(orfs_nm))]
  best_orf_nm
  
  
  # CDS
  nm_cds_seq <- subseq(nm_transcript_seq,
                       start(best_orf_nm),
                       end(best_orf_nm))
  
  # Protein
  nm_protein <- translate(nm_cds_seq)
  
  # 5' UTR
  nm_utr5 <- subseq(nm_transcript_seq, 1, start(best_orf_nm) - 1)
  
  

###############################################################
## Export results
###############################################################

write.csv(
  switches,
  "scratch/RAGE24_ADER24_longread/isoform_switches_all.csv",
  row.names = FALSE
)

write.csv(
  sig_switches,
  "scratch/RAGE24_ADER24_longread/isoform_switches_significant.csv",
  row.names = FALSE
)

saveRDS(
  switchList,
  "scratch/RAGE24_ADER24_longread/switchList_satuRn.rds"
)
```

heatmap 
```
############################################################
# Panel D: ComplexHeatmap of top differential transcripts
# Adenine left, Control right with separate dendrograms
############################################################

library(ComplexHeatmap)
library(circlize)
library(grid)
library(tidyverse)


############################################################
# Select top differential transcripts
############################################################

top_transcripts <- res_df %>%
    filter(
        gene_id %in% injured_pt_genes,
        !is.na(padj),
        padj < 0.05,
        abs(log2FoldChange) > 1
    ) %>%
    arrange(padj) %>%
    slice_head(n = 50)


############################################################
# Build heatmap matrix
############################################################

heat_mat <- counts_mat[
    top_transcripts$transcript_id,
]


# log transform
heat_mat <- log2(
    heat_mat + 1
)


# row-scale
heat_mat <- t(
    scale(t(heat_mat))
)


############################################################
# Row metadata
############################################################

row_info <- top_transcripts %>%
    select(
        transcript_id,
        gene_id,
        log2FoldChange,
        padj
    )

rownames(row_info) <- row_info$transcript_id


# label rows with gene + transcript
rownames(heat_mat) <- paste0(
    row_info$gene_id,
    "_",
    row_info$transcript_id
)


############################################################
# Column metadata
############################################################

col_anno <- data.frame(
    Condition = ifelse(
        grepl(
            "^ADER24_",
            colnames(heat_mat)
        ),
        "Adenine",
        "Control"
    )
)

rownames(col_anno) <- colnames(heat_mat)


# enforce order
col_anno$Condition <- factor(
    col_anno$Condition,
    levels = c(
        "Adenine",
        "Control"
    )
)


############################################################
# Reorder samples:
# Adenine first, Control second
############################################################

sample_order <- order(
    col_anno$Condition
)

heat_mat <- heat_mat[, sample_order]

col_anno <- col_anno[
    colnames(heat_mat),
    ,
    drop = FALSE
]


############################################################
# Column annotation
############################################################

ha_col <- HeatmapAnnotation(
    df = col_anno,
    annotation_name_side = "left"
)


############################################################
# Draw heatmap
############################################################

Heatmap(
    heat_mat,
    name = "Z-score",

    top_annotation = ha_col,

    show_row_names = FALSE,
    show_column_names = TRUE,

    # keep transcript dendrogram
    cluster_rows = TRUE,

    # remove condition/sample dendrogram
    cluster_columns = FALSE,

    row_title = "Injured PT transcripts",
    column_title = "Adenine CKD vs Control",

    col = colorRamp2(
        c(-2, 0, 2),
        c(
            "blue",
            "white",
            "red"
        )
    ),

    heatmap_legend_param = list(
        title = "Expression"
    )
)
```


Dclk1 isoform usage
```
library(tidyverse)
library(ggplot2)

# DCLK1 transcripts
dclk1_tx <- gtf_model %>%
    filter(gene_id == "Dclk1") %>%
    distinct(transcript_id)

# normalized counts
norm_counts <- counts(dds, normalized = TRUE)

# keep only DCLK1 transcripts
dclk1_counts <- norm_counts[
    rownames(norm_counts) %in% dclk1_tx$transcript_id,
]

# convert to long format
dclk1_long <- as.data.frame(dclk1_counts) %>%
    rownames_to_column("transcript_id") %>%
    pivot_longer(
        -transcript_id,
        names_to = "sample",
        values_to = "counts"
    ) %>%
    group_by(sample) %>%
    mutate(
        fraction = counts / sum(counts)
    ) %>%
    ungroup() %>%
    mutate(
        Condition = ifelse(
            grepl("^ADER24_", sample),
            "Adenine",
            "Control"
        )
    )

ggplot(
    dclk1_long,
    aes(
        x = sample,
        y = fraction,
        fill = transcript_id
    )
) +
    geom_col() +
    facet_grid(
        ~Condition,
        scales = "free_x",
        space = "free_x"
    ) +
    theme_classic(base_size = 14) +
    theme(
        axis.text.x = element_text(
            angle = 90,
            hjust = 1
        )
    ) +
    labs(
        x = "",
        y = "Fraction of DCLK1 expression",
        fill = "Transcript"
    )
```

Dclk1 abundance
```
############################################################
# Panel C: DCLK1 transcript abundance
############################################################

library(tidyverse)

# DCLK1 transcripts
dclk1_tx <- gtf_model %>%
    filter(gene_id == "Dclk1") %>%
    distinct(transcript_id)

# normalized counts from DESeq2
norm_counts <- counts(
    dds,
    normalized = TRUE
)

# long format
dclk1_df <- norm_counts[
    rownames(norm_counts) %in% dclk1_tx$transcript_id,
] %>%
    as.data.frame() %>%
    rownames_to_column("transcript_id") %>%
    pivot_longer(
        -transcript_id,
        names_to = "sample",
        values_to = "normalized_counts"
    ) %>%
    mutate(
        Condition = ifelse(
            grepl("^ADER24_", sample),
            "Adenine",
            "Control"
        )
    )

ggplot(
    dclk1_df,
    aes(
        x = transcript_id,
        y = normalized_counts,
        fill = Condition
    )
) +
    geom_boxplot(
        position = position_dodge(width = 0.75),
        outlier.shape = NA,
        width = 0.6
    ) +
    geom_point(
        aes(color = Condition),
        position = position_jitterdodge(
            jitter.width = 0.12,
            dodge.width = 0.75
        ),
        size = 2
    ) +
    scale_y_log10() +
    theme_classic(base_size = 14) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1
        ),
        legend.position = "top"
    ) +
    labs(
        x = "DCLK1 transcript",
        y = "Normalized counts (log10)"
    )

#                     transcript_id                      gene_id     start       end strand
#1                   XM_039103255.2                        Dclk1 141782691 141858627      +
#2                   XM_039103257.2                        Dclk1 141567215 141792022      +
#3  transcript91448.NC_086020.1.nic                        Dclk1 141566879 141582594      +
```



