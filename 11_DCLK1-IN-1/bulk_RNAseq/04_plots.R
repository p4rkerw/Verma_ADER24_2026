# 04_plots.R -------------------------------------------------------------------

library(tidyverse)
library(fs)
library(ggrepel)
library(igraph)
library(ggraph)
library(ggh4x)

set.seed(1105)

# 1. Load saved results ---------------------------------------------------------
project_dir <- "V:/RAID25"
analysis_dir <- fs::path(project_dir, "analysis", "bulk_mRNAseq")
deseq2 <- readRDS(fs::path(analysis_dir, "02_deseq2", "deseq2_results.rds"))
gsea <- readRDS(fs::path(analysis_dir, "03_gsea", "gsea_results.rds"))
de_results <- map(deseq2$results, "table")

output_dir <- fs::path(analysis_dir, "04_plots")
volcano_dir <- fs::path(output_dir, "volcano")
ma_dir <- fs::path(output_dir, "MA")
gsea_dir <- fs::path(output_dir, "GSEA")
fs::dir_create(c(output_dir, volcano_dir, ma_dir, gsea_dir))

go_databases <- c("GO_BP", "GO_CC", "GO_MF")
go_labels <- c(GO_BP = "BP", GO_CC = "CC", GO_MF = "MF")
go_colors <- c(BP = "#66C2A5", CC = "#FC8D62", MF = "#8DA0CB")

clean_pathway_labels <- function(x, width = 38) {
  x |> str_remove("^(HALLMARK_|GOBP_|GOCC_|GOMF_|REACTOME_)") |>
    str_replace_all("_", " ") |> str_wrap(width = width)
}

blank_plot <- function(title) {
  ggplot() + annotate("text", x = 0, y = 0, label = "No pathways available") +
    xlim(-1, 1) + ylim(-1, 1) + labs(title = title) + theme_void()
}

go_strip <- function() {
  ggh4x::strip_themed(
    background_y = ggh4x::elem_list_rect(fill = unname(go_colors)),
    text_y = ggh4x::elem_list_text(colour = "white", face = "bold", angle = 0)
  )
}

select_display_gsea <- function(gsea_table, n = 5) {
  gsea_table |> dplyr::filter(!is.na(NES), !is.na(padj)) |>
    group_by(direction) |>
    dplyr::slice_max(abs(NES), n = n, with_ties = FALSE) |>
    ungroup()
}

# 2. Volcano and MA plots -------------------------------------------------------
plot_volcano <- function(result, comparison) {
  plot_data <- result |>
    mutate(
      plot_lfc = shrunken_log2_fold_change,
      y = -log10(pmax(p_value, .Machine$double.xmin)),
      status = case_when(
        !is.na(adjusted_p_value) & adjusted_p_value < 0.1 &
          shrunken_log2_fold_change > 0 ~ "Higher in DIN",
        !is.na(adjusted_p_value) & adjusted_p_value < 0.1 &
          shrunken_log2_fold_change < 0 ~ "Lower in DIN",
        TRUE ~ "Not FDR significant"
      ),
      status = factor(status, levels = c("Lower in DIN",
                                         "Not FDR significant",
                                         "Higher in DIN")),
      label = coalesce(na_if(gene_symbol, ""), gene_id)
    )
  plot_data <- plot_data |> dplyr::filter(is.finite(plot_lfc), is.finite(y))
  labels <- plot_data |> dplyr::filter(is.finite(stat)) |>
    dplyr::slice_max(abs(stat), n = 12, with_ties = FALSE)

  ggplot(plot_data, aes(plot_lfc, y, color = status)) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
    geom_point(alpha = 0.75, size = 1.4) +
    geom_text_repel(data = labels, aes(label = label), size = 3,
                    max.overlaps = Inf, box.padding = 0.4, show.legend = FALSE) +
    scale_color_manual(values = c("Lower in DIN" = "#0072B2",
                                  "Not FDR significant" = "#BDBDBD",
                                  "Higher in DIN" = "#D55E00")) +
    labs(x = "Shrunken log2 fold change", y = expression(-log[10]("Wald P value")),
         title = str_replace_all(comparison, "_", " "), color = NULL,
         caption = "Color: BH FDR < 0.10; labels: largest absolute Wald statistics") +
    theme_bw()
}

plot_ma <- function(result, comparison) {
  plot_data <- result |>
    mutate(significant = !is.na(adjusted_p_value) & adjusted_p_value < 0.1)
  ggplot(plot_data, aes(log10(base_mean + 1), shrunken_log2_fold_change,
                        color = significant)) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_point(alpha = 0.65, size = 1.2) +
    scale_color_manual(values = c(`FALSE` = "#BDBDBD", `TRUE` = "#D55E00")) +
    labs(x = expression(log[10]("mean normalized count + 1")),
         y = "Shrunken log2 fold change",
         title = str_replace_all(comparison, "_", " "), color = "FDR < 0.1") +
    theme_bw()
}

iwalk(de_results, function(result, comparison) {
  volcano <- plot_volcano(result, comparison)
  ggsave(fs::path(volcano_dir, paste0(comparison, "_volcano.png")), volcano,
         width = 7, height = 6)
  ma <- plot_ma(result, comparison)
  ggsave(fs::path(ma_dir, paste0(comparison, "_MA.png")), ma,
         width = 7, height = 5)
})

# 3. GSEA dotplots --------------------------------------------------------------
plot_gsea <- function(gsea_table, comparison, database, n = 5) {
  title <- paste(str_replace_all(comparison, "_", " "), database, sep = "\n")
  plot_data <- select_display_gsea(gsea_table, n) |>
    mutate(pathway = clean_pathway_labels(pathway),
           pathway = fct_reorder(pathway, NES),
           direction = factor(direction, levels = c("Positive", "Negative"),
                              labels = c("Positive NES", "Negative NES")),
           log_fdr = -log10(pmax(padj, .Machine$double.xmin)))
  if (nrow(plot_data) == 0) return(blank_plot(title))

  ggplot(plot_data, aes(NES, pathway, color = NES, size = log_fdr)) +
    geom_point() +
    ggh4x::facet_grid2(rows = vars(direction), scales = "free",
                       independent = "all", render_empty = FALSE) +
    # Keep signed NES labels; stronger negative enrichment lies farther right.
    ggh4x::facetted_pos_scales(x = list(
      direction == "Negative NES" ~ scale_x_reverse()
    )) +
    scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                          midpoint = 0) +
    scale_size_continuous(range = c(2, 7), breaks = scales::breaks_pretty(n = 3),
                          labels = \(x) formatC(10^-x, format = "e", digits = 0)) +
    labs(x = "Normalized enrichment score", y = NULL, color = "NES", size = "FDR",
         title = title,
         subtitle = paste0("Top ", n, " pathways in each direction"),
         caption = "Exploratory selection by |NES|; significance is given by FDR") +
    theme_bw()
}

plot_go_gsea <- function(gsea_by_database, comparison, n = 5) {
  plot_data <- imap_dfr(gsea_by_database[go_databases], function(tab, database)
    select_display_gsea(tab, n) |>
      mutate(database = database, ontology = unname(go_labels[database]))) |>
    mutate(pathway_label = clean_pathway_labels(pathway),
           pathway_key = paste(database, direction, pathway_label, sep = "|||"),
           ontology = factor(ontology, levels = unname(go_labels)),
           direction = factor(direction, levels = c("Positive", "Negative"),
                              labels = c("Positive NES", "Negative NES")),
           log_fdr = -log10(pmax(padj, .Machine$double.xmin)))
  title <- paste(str_replace_all(comparison, "_", " "), "Gene Ontology", sep = "\n")
  if (nrow(plot_data) == 0) return(blank_plot(title))

  pathway_levels <- plot_data |> arrange(NES) |> distinct(pathway_key) |>
    pull(pathway_key)
  plot_data <- plot_data |>
    mutate(pathway_key = factor(pathway_key, levels = pathway_levels))

  ggplot(plot_data, aes(NES, pathway_key, color = NES, size = log_fdr)) +
    geom_point() +
    ggh4x::facet_nested(
      rows = vars(ontology, direction), scales = "free",
      independent = "all", render_empty = FALSE,
      strip = ggh4x::strip_nested(
        background_y = ggh4x::elem_list_rect(
          fill = c(unname(go_colors), rep("#D9D9D9", 6))
        ),
        text_y = ggh4x::elem_list_text(
          colour = c(rep("white", 3), rep("black", 6)),
          face = c(rep("bold", 3), rep("plain", 6)), angle = 90,
          size = 8
        ),
        by_layer_y = FALSE
      )
    ) +
    scale_y_discrete(labels = \(x) str_remove(x, "^.*\\|\\|\\|")) +
    # Keep signed NES labels; stronger negative enrichment lies farther right.
    ggh4x::facetted_pos_scales(x = list(
      direction == "Negative NES" ~ scale_x_reverse()
    )) +
    scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                          midpoint = 0) +
    scale_size_continuous(range = c(2, 7), breaks = scales::breaks_pretty(n = 3),
                          labels = \(x) formatC(10^-x, format = "e", digits = 0)) +
    labs(x = "Normalized enrichment score", y = NULL, color = "NES", size = "FDR",
         title = title,
         subtitle = paste0("Top ", n, " pathways per direction and ontology"),
         caption = "Exploratory selection by |NES|; significance is given by FDR") +
    theme_bw() +
      theme(axis.text.y = element_text(size = 8.5, lineheight = 0.9),
            strip.text.y = element_text(margin = ggplot2::margin(1.5, 1.5, 1.5, 1.5)))
}

walk(names(de_results), function(comparison) {
  comparison_dir <- fs::path(gsea_dir, comparison)
  fs::dir_create(comparison_dir)
  walk(c("Hallmark", "Reactome"), function(database) {
    plot <- plot_gsea(gsea$collapsed[[comparison]][[database]],
                      comparison, database, n = 6)
    ggsave(fs::path(comparison_dir, paste0(database, "_GSEA.png")), plot,
           width = 6, height = 8)
  })
  plot <- plot_go_gsea(gsea$collapsed[[comparison]][go_databases],
                       comparison, n = 6)
  ggsave(fs::path(comparison_dir, "GO_GSEA.png"), plot, width = 9, height = 16)
})

# 4. Cnet-style leading-edge networks ------------------------------------------
plot_gsea_cnet <- function(pathway_data, gene_results, comparison, database) {
  title <- paste(str_replace_all(comparison, "_", " "), database, sep = "\n")
  if (nrow(pathway_data) == 0) return(blank_plot(title))
  if (!"ontology" %in% names(pathway_data))
    pathway_data <- pathway_data |> mutate(ontology = database)

  edges <- pathway_data |> dplyr::select(pathway, direction, leadingEdge) |>
    unnest_longer(leadingEdge, values_to = "gene_id") |>
    dplyr::filter(!is.na(gene_id), gene_id != "") |>
    distinct(pathway, direction, gene_id)
  gene_statistics <- gene_results |>
    dplyr::filter(!is.na(gene_id), !is.na(stat)) |>
    arrange(desc(abs(stat))) |> distinct(gene_id, .keep_all = TRUE) |>
    dplyr::select(gene_id, gene_symbol, stat, shrunken_log2_fold_change)
  edge_statistics <- edges |> left_join(gene_statistics, by = "gene_id") |>
    dplyr::filter(!is.na(stat)) |>
    mutate(directional_stat = if_else(direction == "Positive", stat, -stat))
  if (nrow(edge_statistics) == 0) return(blank_plot(title))

  gene_summary <- edge_statistics |> group_by(gene_id) |>
    summarise(gene_symbol = dplyr::first(gene_symbol),
              n_pathways = n_distinct(pathway), stat = dplyr::first(stat),
              shrunken_log2_fold_change = dplyr::first(shrunken_log2_fold_change),
              .groups = "drop") |>
    arrange(desc(n_pathways), desc(abs(stat)))
  # Include every leading-edge gene from the displayed pathways.
  # A global cap favors genes shared by pathways and can hide distinct programs.
  edges <- edge_statistics |> distinct(pathway, gene_id)

  pathway_nodes <- pathway_data |>
    mutate(label = paste0(clean_pathway_labels(pathway, width = 28),
                          if_else(padj < 0.1, " *", ""))) |>
    mutate(name = pathway, node_type = "Pathway", label,
              ontology = as.character(ontology), pathway_nes = NES,
              gene_stat = NA_real_, n_pathways = NA_integer_, .keep = "none")
  gene_nodes <- gene_summary |>
    mutate(name = gene_id, node_type = "Gene",
              label = coalesce(gene_symbol, gene_id),
              ontology = NA_character_, pathway_nes = NA_real_,
              gene_stat = stat, n_pathways, .keep = "none")
  network <- igraph::graph_from_data_frame(
    edges |> mutate(from = pathway, to = gene_id, .keep = "none"), directed = FALSE,
    # igraph uses the first column as the vertex ID; mutate preserves existing column order.
    vertices = bind_rows(pathway_nodes, gene_nodes) |> relocate(name)
  )

  set.seed(1105)
  # A single force-directed layout keeps pathway hubs close to their genes;
  # extra iterations give the larger components more time to spread naturally.
  plot <- ggraph(network, layout = "fr", grid = "nogrid", niter = 2000) +
    geom_edge_link(color = "grey75", alpha = 0.4, linewidth = 0.35) +
    geom_node_point(data = \(x) dplyr::filter(x, node_type == "Pathway"),
                    aes(fill = pathway_nes, shape = ontology), size = 8,
                    color = "grey20") +
    geom_node_point(data = \(x) dplyr::filter(x, node_type == "Gene"),
                    aes(color = gene_stat, size = n_pathways), alpha = 0.9) +
    geom_node_text(data = \(x) dplyr::filter(x, node_type == "Pathway"),
                   aes(label = label), repel = TRUE, force = 2,
                   box.padding = 0.6, max.iter = 20000, max.overlaps = Inf, seed = 1105,
                   fontface = "bold", size = 3) +
    geom_node_text(data = \(x) dplyr::filter(x, node_type == "Gene", label != ""),
                   aes(label = label), repel = TRUE, force = 1.5,
                   box.padding = 0.2, point.padding = 0.08,
                   max.iter = 20000, max.time = 5, max.overlaps = Inf, seed = 1105,
                   segment.color = "grey80", segment.size = 0.15,
                   size = if (nrow(pathway_data) == 1L) 3 else 2.2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0,
                         limits = if (nrow(pathway_data) == 1L)
                           c(-abs(pathway_data$NES), abs(pathway_data$NES)) else NULL) +
    scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                          midpoint = 0) +
    scale_shape_manual(values = c(BP = 22, CC = 23, MF = 24,
                                  Hallmark = 22, Reactome = 22)) +
    scale_size_continuous(range = c(2, 6), breaks = scales::breaks_width(1)) +
    scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    coord_cartesian(clip = "off") +
    labs(fill = "Pathway NES", shape = "GO ontology", color = "Gene Wald statistic",
         size = "Pathways", title = title,
         subtitle = paste0(nrow(pathway_data),
                           if (nrow(pathway_data) == 1L) " pathway; all " else " pathways; all ",
                           nrow(gene_summary),
                           " unique leading-edge genes labeled"),
         caption = "Exploratory |NES| selection; * pathway FDR < 0.1; gene size: pathway recurrence") +
    theme_void() +
    theme(plot.caption = element_text(hjust = 0),
          plot.margin = margin(15, 25, 15, 25))
  if (database != "GO") plot <- plot + guides(shape = "none")
  attr(plot, "cnet_coverage") <- edges |> count(pathway, name = "displayed_genes") |>
    left_join(pathway_data |> mutate(pathway, leading_edge_genes = lengths(leadingEdge),
                                    .keep = "none"), by = "pathway")
  stopifnot(all(attr(plot, "cnet_coverage")$displayed_genes ==
                  attr(plot, "cnet_coverage")$leading_edge_genes))
  plot
}

iwalk(de_results, function(result, comparison) {
  comparison_dir <- fs::path(gsea_dir, comparison)
  walk(c("Hallmark", "Reactome"), function(database) {
    pathways <- select_display_gsea(gsea$collapsed[[comparison]][[database]], n = 4) |>
      mutate(ontology = database)
    plot <- plot_gsea_cnet(pathways, result, comparison, database)
    ggsave(fs::path(comparison_dir, paste0(database, "_GSEA_cnet.png")), plot,
           width = 24, height = 20, dpi = 200, bg = "white")
    ggsave(fs::path(comparison_dir, paste0(database, "_GSEA_cnet.pdf")), plot,
           width = 24, height = 20, bg = "white")
    print(attr(plot, "cnet_coverage"))
  })

  go_pathways <- imap_dfr(
    gsea$collapsed[[comparison]][go_databases],
    \(tab, database) select_display_gsea(tab, n = 2) |>
      mutate(ontology = unname(go_labels[database]))
  )
  plot <- plot_gsea_cnet(go_pathways, result, comparison, "GO")
  ggsave(fs::path(comparison_dir, "GO_GSEA_cnet.png"), plot,
         width = 28, height = 22, dpi = 200, bg = "white")
  ggsave(fs::path(comparison_dir, "GO_GSEA_cnet.pdf"), plot,
         width = 28, height = 22, bg = "white")
  print(attr(plot, "cnet_coverage"))

  # A focused panel makes the complete EMT leading edge easy to inspect.
  emt <- gsea$full[[comparison]][["Hallmark"]] |>
    dplyr::filter(pathway == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION") |>
    mutate(ontology = "Hallmark")
  if (nrow(emt) > 0L) {
    emt_plot <- plot_gsea_cnet(emt, result, comparison, "Hallmark EMT")
    ggsave(fs::path(comparison_dir, "EMT_leading_edge_cnet.png"), emt_plot,
           width = 14, height = 12, dpi = 250, bg = "white")
    ggsave(fs::path(comparison_dir, "EMT_leading_edge_cnet.pdf"), emt_plot,
           width = 14, height = 12, bg = "white")
    print(attr(emt_plot, "cnet_coverage"))
  }
})

# 5. Raw-NES summaries for DIN versus Vehicle -------------------------------
comparisons <- names(de_results)
plot_nes_heatmap <- function(database, n = 10) {
  selected <- map_dfr(comparisons, \(comparison)
    gsea$collapsed[[comparison]][[database]] |> dplyr::select(pathway, NES)) |>
    group_by(pathway) |>
    summarise(best_nes = max(abs(NES)), .groups = "drop") |>
    dplyr::slice_max(best_nes, n = n, with_ties = FALSE)
  title <- paste(database, "pathways: DIN versus Vehicle")
  if (nrow(selected) == 0) return(blank_plot(title))

  plot_data <- map_dfr(comparisons, \(comparison)
    gsea$full[[comparison]][[database]] |>
      semi_join(selected, by = "pathway") |>
      mutate(comparison = comparison)) |>
    mutate(pathway = clean_pathway_labels(pathway),
           pathway = fct_reorder(pathway, NES, .fun = \(x) max(abs(x))),
           comparison = factor(comparison, levels = comparisons),
           fdr_label = if_else(!is.na(padj) & padj < 0.1, "*", ""))

  ggplot(plot_data, aes(comparison, pathway, fill = NES)) +
    geom_tile(color = "white") +
    geom_text(aes(label = fdr_label), size = 5, fontface = "bold") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL, fill = "Raw NES", title = title,
         caption = "Exploratory |NES| selection; * FDR < 0.1; unscaled NES") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.caption = element_text(hjust = 0))
}

plot_go_nes_heatmap <- function(n = 10) {
  selected <- map_dfr(go_databases, function(database)
    map_dfr(comparisons, \(comparison)
      gsea$collapsed[[comparison]][[database]] |> dplyr::select(pathway, NES)) |>
      group_by(pathway) |>
      summarise(best_nes = max(abs(NES)), .groups = "drop") |>
      dplyr::slice_max(best_nes, n = n, with_ties = FALSE) |>
      mutate(database = database, ontology = unname(go_labels[database]))) |>
    mutate(ontology = factor(ontology, levels = unname(go_labels)),
           pathway_label = clean_pathway_labels(pathway),
           pathway_key = paste(database, pathway_label, sep = "|||"))
  if (nrow(selected) == 0) return(blank_plot("Gene Ontology pathways"))

  pathway_levels <- selected |> arrange(ontology, best_nes) |>
    distinct(pathway_key) |> pull(pathway_key)
  plot_data <- map_dfr(go_databases, function(database) {
    selected_pathways <- selected |>
      dplyr::filter(.data$database == .env$database) |>
      dplyr::select(pathway)
    map_dfr(comparisons, \(comparison)
      gsea$full[[comparison]][[database]] |>
        semi_join(selected_pathways, by = "pathway") |>
        mutate(comparison = comparison, database = database,
               ontology = unname(go_labels[database])))
  }) |>
    mutate(ontology = factor(ontology, levels = unname(go_labels)),
           pathway_label = clean_pathway_labels(pathway),
           pathway_key = factor(paste(database, pathway_label, sep = "|||"),
                                levels = pathway_levels),
           comparison = factor(comparison, levels = comparisons),
           fdr_label = if_else(!is.na(padj) & padj < 0.1, "*", ""))

  ggplot(plot_data, aes(comparison, pathway_key, fill = NES)) +
    geom_tile(color = "white") +
    geom_text(aes(label = fdr_label), size = 5, fontface = "bold") +
    ggh4x::facet_grid2(rows = vars(ontology), scales = "free_y", space = "free_y",
                       strip = go_strip()) +
    scale_y_discrete(labels = \(x) str_remove(x, "^.*\\|\\|\\|")) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Raw NES",
         title = "Gene Ontology pathways: DIN versus Vehicle",
         caption = "Exploratory |NES| selection; * FDR < 0.1; unscaled NES") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          strip.text.y = element_text(angle = 0),
          plot.caption = element_text(hjust = 0))
}

walk(c("Hallmark", "Reactome"), function(database) {
  plot <- plot_nes_heatmap(database)
  ggsave(fs::path(gsea_dir, paste0(database, "_NES_heatmap.png")), plot,
         width = 7, height = 8)
})
go_heatmap <- plot_go_nes_heatmap()
ggsave(fs::path(gsea_dir, "GO_NES_heatmap.png"), go_heatmap,
       width = 8, height = 13)

# 6. Descriptive expression heatmap --------------------------------------------
# Selection is by adjusted P value, whether or not any genes pass FDR < 0.10.
selected_genes <- map_dfr(de_results, \(result)
  result |> dplyr::filter(!is.na(adjusted_p_value)) |>
    dplyr::slice_min(adjusted_p_value, n = 15, with_ties = FALSE) |>
    dplyr::select(gene_id, ncbi_gene_id, gene_symbol, adjusted_p_value)) |>
  distinct(gene_id, .keep_all = TRUE)
expression_matrix <- SummarizedExperiment::assay(deseq2$vsd)[
  selected_genes$gene_id, , drop = FALSE
]
variable <- apply(expression_matrix, 1, sd) > 0
expression_matrix <- expression_matrix[variable, , drop = FALSE]
selected_genes <- selected_genes[variable, ]
write_csv(selected_genes, fs::path(output_dir, "expression_heatmap_genes.csv"))
if (nrow(expression_matrix) > 0L) {
  expression_z <- t(scale(t(expression_matrix)))
  rownames(expression_z) <- make.unique(coalesce(selected_genes$gene_symbol,
                                                selected_genes$gene_id))
  sample_order <- deseq2$metadata |> arrange(treatment, sequencing_run, sample_id) |>
    pull(sample_id)
  expression_data <- expression_z |> as.data.frame() |> rownames_to_column("gene") |>
    pivot_longer(-gene, names_to = "sample_id", values_to = "z_score") |>
    left_join(deseq2$metadata |> dplyr::select(sample_id, treatment), by = "sample_id") |>
    mutate(sample_id = factor(sample_id, levels = sample_order))
  expression_heatmap <- ggplot(expression_data, aes(sample_id, gene, fill = z_score)) +
    geom_tile(color = "white") +
    facet_grid(cols = vars(treatment), scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
    labs(x = NULL, y = NULL, fill = "Row z-score",
         title = "VST expression: genes with the smallest adjusted P values",
         caption = "Descriptive selection; VST values retain sequencing-run effects") +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
} else {
  expression_heatmap <- blank_plot("No variable genes with available adjusted P values")
}
ggsave(fs::path(output_dir, "top_DE_genes_heatmap.png"), expression_heatmap,
       width = 9, height = 8)
writeLines(capture.output(sessionInfo()), fs::path(output_dir, "sessionInfo.txt"))
