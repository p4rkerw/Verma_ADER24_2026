# 02_deseq2.R ------------------------------------------------------------------

library(tidyverse)
library(fs)
library(DESeq2)
library(ashr)
library(ggrepel)

set.seed(1105)

# 1. Load inputs ---------------------------------------------------------------
project_dir <- "V:/RAID25"
analysis_dir <- fs::path(project_dir, "analysis", "bulk_mRNAseq")
input <- readRDS(fs::path(analysis_dir, "01_import_qc", "rna_inputs.rds"))
output_dir <- fs::path(analysis_dir, "02_deseq2")
qc_dir <- fs::path(output_dir, "QC")
fs::dir_create(c(output_dir, qc_dir))
alpha <- 0.10
comparison <- "DIN_vs_Vehicle"
contrast <- c("treatment", "DIN", "Vehicle")

meta <- input$samples |>
  mutate(treatment = factor(treatment, levels = c("Vehicle", "DIN")),
         sequencing_run = factor(sequencing_run)) |>
  arrange(match(sample_id, colnames(input$txi$counts))) |>
  column_to_rownames("sample_id")
stopifnot(identical(rownames(meta), colnames(input$txi$counts)),
          !anyNA(meta[c("treatment", "sequencing_run")]))
design_matrix <- model.matrix(~ sequencing_run + treatment, data = meta)
stopifnot(qr(design_matrix)$rank == ncol(design_matrix))

# 2. Run-adjusted treatment comparison -----------------------------------------
# tximport estimated counts and effective lengths supply gene-level offsets.
dds <- DESeq2::DESeqDataSetFromTximport(input$txi, colData = meta,
                                       design = ~ sequencing_run + treatment)
keep <- rowSums(DESeq2::counts(dds) >= 10) >= 6
write_csv(tibble(gene_id = rownames(dds), retained = keep) |>
            left_join(input$annotation, by = "gene_id"),
          fs::path(output_dir, "expression_filter.csv"))
dds <- dds[keep, ]
if (nrow(dds) == 0L) stop("No genes pass the expression filter.")
dds <- DESeq2::DESeq(dds, test = "Wald")
result <- DESeq2::results(dds, contrast = contrast, alpha = alpha,
                          pAdjustMethod = "BH")
shrunk <- DESeq2::lfcShrink(dds, contrast = contrast, res = result, type = "ashr")

# P values and signed Wald statistics always come from the unshrunken result.
de_table <- as.data.frame(result) |> rownames_to_column("gene_id") |> as_tibble() |>
  mutate(gene_id, base_mean = baseMean, log2_fold_change = log2FoldChange,
         lfc_se = lfcSE, stat, p_value = pvalue, adjusted_p_value = padj,
         .keep = "none") |>
  left_join(
    as.data.frame(shrunk) |> rownames_to_column("gene_id") |> as_tibble() |>
      mutate(gene_id, shrunken_log2_fold_change = log2FoldChange,
             shrunken_lfc_se = lfcSE, .keep = "none"), by = "gene_id"
  ) |>
  left_join(input$annotation, by = "gene_id") |>
  mutate(comparison = comparison, .before = 1)
write_csv(de_table, fs::path(output_dir, paste0(comparison, "_DESeq2.csv")))

# 3. Normalized expression and sample QC ---------------------------------------
# VST retains run effects for descriptive PCA; the DE model adjusts for run.
vsd <- DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
expression <- SummarizedExperiment::assay(vsd)
write_expression <- function(mat, filename) {
  as.data.frame(mat) |> rownames_to_column("gene_id") |> as_tibble() |>
    left_join(input$annotation, by = "gene_id") |>
    relocate(gene_symbol, ncbi_gene_id, .after = gene_id) |>
    write_csv(fs::path(output_dir, filename))
}
write_expression(DESeq2::counts(dds, normalized = TRUE), "normalized_counts.csv")
write_expression(expression, "vst_counts.csv")

pca <- DESeq2::plotPCA(vsd, intgroup = c("treatment", "sequencing_run"),
                        returnData = TRUE)
percent_variance <- round(100 * attr(pca, "percentVar"), 1)
pca_data <- pca |> as_tibble() |> dplyr::rename(sample_id = name)
pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = treatment,
                                shape = sequencing_run, label = sample_id)) +
  geom_point(size = 3) + geom_text_repel(size = 3, max.overlaps = Inf, seed = 1105) +
  scale_color_manual(values = c(Vehicle = "#0072B2", DIN = "#D55E00")) +
  labs(x = paste0("PC1: ", percent_variance[1], "%"),
       y = paste0("PC2: ", percent_variance[2], "%"),
       color = NULL, shape = "Sequencing run", title = "VST sample PCA") + theme_bw()
ggsave(fs::path(qc_dir, "PCA.png"), pca_plot, width = 8, height = 6)
write_csv(pca_data, fs::path(qc_dir, "PCA_coordinates.csv"))

correlations <- cor(expression, method = "pearson") |> as.data.frame() |>
  rownames_to_column("sample_1") |>
  pivot_longer(-sample_1, names_to = "sample_2", values_to = "correlation")
correlation_plot <- ggplot(correlations, aes(sample_1, sample_2, fill = correlation)) +
  geom_tile(color = "white") + scale_fill_viridis_c(option = "C") +
  labs(x = NULL, y = NULL, fill = "Pearson r", title = "VST sample correlations") +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(fs::path(qc_dir, "sample_correlations.png"), correlation_plot, width = 7, height = 6)
write_csv(correlations, fs::path(qc_dir, "sample_correlations.csv"))

distribution <- as.data.frame(expression) |> rownames_to_column("gene_id") |>
  pivot_longer(-gene_id, names_to = "sample_id", values_to = "vst_expression") |>
  left_join(input$samples |> dplyr::select(sample_id, treatment), by = "sample_id")
distribution_plot <- ggplot(distribution, aes(sample_id, vst_expression, fill = treatment)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c(Vehicle = "#0072B2", DIN = "#D55E00")) +
  labs(x = NULL, y = "VST expression", fill = NULL) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(fs::path(qc_dir, "expression_distributions.png"), distribution_plot,
       width = 8, height = 5)
png(fs::path(qc_dir, "dispersion_plot.png"), width = 1400, height = 1100, res = 180)
DESeq2::plotDispEsts(dds)
invisible(dev.off())

# 4. Reusable results ----------------------------------------------------------
de_results <- set_names(list(list(table = de_table, result = result, shrunk = shrunk)),
                        comparison)
deseq2_results <- list(dds = dds, vsd = vsd, results = de_results,
                       metadata = as_tibble(meta, rownames = "sample_id"),
                       contrast = contrast, alpha = alpha,
                       coefficient_names = DESeq2::resultsNames(dds))
saveRDS(deseq2_results, fs::path(output_dir, "deseq2_results.rds"))
writeLines(capture.output(sessionInfo()), fs::path(output_dir, "sessionInfo.txt"))
