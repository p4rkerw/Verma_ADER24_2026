# 03_gsea.R --------------------------------------------------------------------

library(tidyverse)
library(fs)
library(msigdbr)
library(fgsea)
library(GOSemSim)
library(org.Rn.eg.db)
library(igraph)

set.seed(1105)

# 1. Load DESeq2 results --------------------------------------------------------
project_dir <- "V:/RAID25"
analysis_dir <- fs::path(project_dir, "analysis", "bulk_mRNAseq")
deseq2 <- readRDS(fs::path(analysis_dir, "02_deseq2", "deseq2_results.rds"))
de_results <- map(deseq2$results, "table")
output_dir <- fs::path(analysis_dir, "03_gsea")
table_dir <- fs::path(output_dir, "tables")
fs::dir_create(c(output_dir, table_dir))

go_databases <- c("GO_BP", "GO_CC", "GO_MF")

# 2. Prepare and cache rat-mapped MSigDB collections ----------------------------
# Human MSigDB collections translated to rat orthologs, with rat NCBI GeneIDs.
# Reuse this snapshot for reproducible reruns; sessionInfo records package versions.
msig_file <- fs::path(output_dir, "msigdb_rat_snapshot.rds")
if (fs::file_exists(msig_file)) {
  msig_raw <- readRDS(msig_file)
} else {
  msig_raw <- list(
    Hallmark = msigdbr::msigdbr(db_species = "HS", species = "Rattus norvegicus",
                               collection = "H"),
    GO = msigdbr::msigdbr(db_species = "HS", species = "Rattus norvegicus",
                         collection = "C5"),
    Reactome = msigdbr::msigdbr(db_species = "HS", species = "Rattus norvegicus",
                               collection = "C2", subcollection = "CP:REACTOME")
  )
  stopifnot(all(map_lgl(msig_raw, \(x) all(c("ncbi_gene", "db_version") %in% names(x)))))
  saveRDS(msig_raw, msig_file)
}
go_sets <- msig_raw$GO
go_term_map <- go_sets |>
  dplyr::filter(gs_subcollection %in% c("GO:BP", "GO:CC", "GO:MF"),
                !is.na(gs_exact_source), str_detect(gs_exact_source, "^GO:[0-9]+$")) |>
  mutate(pathway = gs_name, go_id = gs_exact_source,
         database = recode(gs_subcollection, `GO:BP` = "GO_BP",
                           `GO:CC` = "GO_CC", `GO:MF` = "GO_MF"), .keep = "none") |>
  distinct()
msig_sets <- list(
  Hallmark = msig_raw$Hallmark,
  GO_BP = go_sets |> dplyr::filter(gs_subcollection == "GO:BP"),
  GO_CC = go_sets |> dplyr::filter(gs_subcollection == "GO:CC"),
  GO_MF = go_sets |> dplyr::filter(gs_subcollection == "GO:MF"),
  Reactome = msig_raw$Reactome
) |>
  map(\(x) x |> dplyr::filter(!is.na(ncbi_gene), ncbi_gene != "") |>
        mutate(pathway = gs_name, ncbi_gene_id = as.character(ncbi_gene),
               .keep = "none") |> distinct())
imap_dfr(msig_raw, \(tab, collection) tibble(collection, db_version = unique(tab$db_version))) |>
  write_csv(fs::path(output_dir, "msigdb_versions.csv"))
iwalk(msig_sets, \(tab, database)
  write_csv(tab, fs::path(output_dir, paste0(database, "_term2gene.csv"))))

# Rank all finite tested genes with a mapped NCBI ID. Where multiple GTF loci
# share an ID, use the highest base mean, breaking ties by GTF ID. Selection is
# independent of significance; retain every locus in the DE tables.
get_rank_mapping <- function(result) {
  eligible <- result |>
    dplyr::filter(is.finite(stat), !is.na(ncbi_gene_id), ncbi_gene_id != "") |>
    arrange(desc(base_mean), gene_id)
  representatives <- eligible |> distinct(ncbi_gene_id, .keep_all = TRUE) |>
    dplyr::select(ncbi_gene_id, representative_gene_id = gene_id)
  eligible |> left_join(representatives, by = "ncbi_gene_id") |>
    mutate(used_for_gsea = gene_id == representative_gene_id)
}

run_gsea <- function(ranks, pathways) {
  fgsea::fgsea(pathways = pathways, stats = ranks,
               minSize = 10, maxSize = 500, scoreType = "std",
               nproc = 1) |>
    as_tibble() |>
    mutate(direction = if_else(NES >= 0, "Positive", "Negative")) |>
    arrange(padj)
}

# Retain a broad candidate pool in each direction for pathway collapsing and
# leading-edge inspection; plotting later uses smaller subsets.
select_top_gsea <- function(gsea, n = 20) {
  gsea |> dplyr::filter(is.finite(NES), !is.na(padj)) |>
    group_by(direction) |>
    slice_max(abs(NES), n = n, with_ties = FALSE) |>
    ungroup() |> arrange(direction, desc(abs(NES)))
}

# 3. Collapse redundant pathways -----------------------------------------------
# GO terms are collapsed separately by direction using Wang semantic similarity.
collapse_go_terms <- function(gsea, database, cutoff = 0.7) {
  candidates <- select_top_gsea(gsea, n = 20) |>
    left_join(go_term_map |> dplyr::filter(.data$database == .env$database),
              by = "pathway")
  if (any(is.na(candidates$go_id)))
    stop("Missing GO identifiers for ", database, "; check msigdbr.")

  sem_data <- GOSemSim::godata("org.Rn.eg.db",
                               ont = str_remove(database, "^GO_"),
                               computeIC = FALSE)
  collapsed <- map(c("Positive", "Negative"), function(direction) {
    terms <- candidates |> dplyr::filter(.data$direction == .env$direction)
    if (nrow(terms) == 0) return(list(
      results = terms,
      mapping = tibble(pathway = character(), direction = character(),
                       representative_pathway = character())
    ))

    go_ids <- terms$go_id
    similarity <- if (length(go_ids) == 1) {
      matrix(1, dimnames = list(go_ids, go_ids))
    } else {
      GOSemSim::mgoSim(go_ids, go_ids, semData = sem_data,
                       measure = "Wang", combine = NULL)
    }
    adjacency <- similarity >= cutoff
    adjacency[is.na(adjacency)] <- FALSE
    diag(adjacency) <- FALSE
    groups <- igraph::components(
      igraph::graph_from_adjacency_matrix(adjacency, mode = "undirected",
                                          diag = FALSE)
    )$membership |>
      enframe("go_id", "semantic_group")

    grouped <- terms |> left_join(groups, by = "go_id")
    representatives <- grouped |> group_by(semantic_group) |>
      arrange(desc(abs(NES)), padj, .by_group = TRUE) |> dplyr::slice(1) |>
      ungroup() |>
      mutate(direction, semantic_group,
                representative_pathway = pathway,
                representative_go_id = go_id, .keep = "none")
    mapping <- grouped |>
      dplyr::select(pathway, go_id, direction, semantic_group) |>
      left_join(representatives,
                by = c("direction", "semantic_group")) |>
      mutate(similarity_to_representative = map2_dbl(
        go_id, representative_go_id,
        \(go, representative) similarity[go, representative]
      ))

    list(
      results = grouped |>
        semi_join(representatives,
                  by = c("direction",
                         "pathway" = "representative_pathway")) |>
        arrange(direction, desc(abs(NES))),
      mapping = mapping
    )
  })

  list(results = map_dfr(collapsed, "results"),
       mapping = map_dfr(collapsed, "mapping"))
}

# Reactome uses fgsea's rank-aware collapsePathways independently in each
# direction. Hallmark is already curated, so every candidate represents itself.
collapse_reactome <- function(gsea, pathways, ranks) {
  candidates <- select_top_gsea(gsea, n = 20)
  collapsed <- map(c("Positive", "Negative"), function(direction) {
    terms <- candidates |> dplyr::filter(.data$direction == .env$direction)
    if (nrow(terms) <= 1) return(list(
      results = terms,
      mapping = terms |>
        mutate(pathway, direction, representative_pathway = pathway, .keep = "none")
    ))

    result <- fgsea::collapsePathways(
      data.table::as.data.table(terms), pathways, ranks,
      pval.threshold = 1, nperm = 1000
    )
    mapping <- tibble(
      pathway = names(result$parentPathways),
      representative_pathway =
        unname(as.character(result$parentPathways))
    ) |>
      mutate(direction = direction,
             representative_pathway =
               coalesce(representative_pathway, pathway))
    main_pathways <- result$mainPathways
    if (length(main_pathways) == 0) main_pathways <- terms$pathway

    list(results = terms |> dplyr::filter(pathway %in% main_pathways),
         mapping = mapping)
  })
  list(results = map_dfr(collapsed, "results"),
       mapping = map_dfr(collapsed, "mapping"))
}

collapse_gsea <- function(gsea, database, pathways, ranks) {
  if (str_starts(database, "GO_"))
    return(collapse_go_terms(gsea, database))
  if (database == "Reactome")
    return(collapse_reactome(gsea, pathways, ranks))

  candidates <- select_top_gsea(gsea, n = 20)
  list(
    results = candidates,
    mapping = candidates |>
      mutate(pathway, direction, representative_pathway = pathway, .keep = "none")
  )
}

write_gsea_table <- function(gsea, gene_statistics, file) {
  gene_lookup <- stats::setNames(gene_statistics$gene_symbol,
                                 gene_statistics$gene_id)
  ncbi_lookup <- stats::setNames(gene_statistics$ncbi_gene_id,
                                 gene_statistics$gene_id)
  gsea |>
    mutate(
      leadingEdge_ncbi_ids = map_chr(leadingEdge,
                                     function(ids) paste(ncbi_lookup[ids], collapse = ";")),
      leadingEdge_gene_symbols = map_chr(leadingEdge, \(ids) {
        symbols <- unname(gene_lookup[ids])
        missing <- is.na(symbols) | symbols == ""
        symbols[missing] <- ids[missing]
        paste(symbols, collapse = ";")
      }),
      leadingEdge = map_chr(leadingEdge, \(ids) paste(ids, collapse = ";"))
    ) |>
    relocate(leadingEdge_gene_symbols, .after = leadingEdge) |>
    write_csv(file)
}

# 4. Run and save GSEA without drawing figures ---------------------------------
gsea_outputs <- imap(de_results, function(result, comparison) {
  comparison_dir <- fs::path(table_dir, comparison)
  fs::dir_create(comparison_dir)
  rank_mapping <- get_rank_mapping(result)
  ranked_genes <- rank_mapping |> dplyr::filter(used_for_gsea) |>
    arrange(desc(stat), gene_id)
  if (nrow(ranked_genes) < 10L) stop("Too few mapped genes for GSEA.")
  ranks <- ranked_genes |> dplyr::select(gene_id, stat) |> deframe()
  write_csv(rank_mapping, fs::path(comparison_dir, "rank_identifier_mapping.csv"))
  write_csv(result |> dplyr::filter(!gene_id %in% ranked_genes$gene_id) |>
              mutate(exclusion_reason = case_when(
                !is.finite(stat) ~ "Non-finite Wald statistic",
                is.na(ncbi_gene_id) | ncbi_gene_id == "" ~ "Missing NCBI GeneID",
                TRUE ~ "Another locus represents this NCBI GeneID")),
            fs::path(comparison_dir, "genes_excluded_from_gsea.csv"))
  write_tsv(enframe(ranks, "gene_id", "stat"),
            fs::path(comparison_dir, "gene_ranks.rnk"), col_names = FALSE)

  gene_statistics <- result |>
    dplyr::select(gene_id, ncbi_gene_id, gene_symbol, base_mean, log2_fold_change, lfc_se,
                  shrunken_log2_fold_change, shrunken_lfc_se, stat, p_value, adjusted_p_value) |>
    distinct(gene_id, .keep_all = TRUE)

  imap(msig_sets, function(term2gene, database) {
    mapped_sets <- term2gene |>
      inner_join(ranked_genes |> dplyr::select(ncbi_gene_id, gene_id), by = "ncbi_gene_id") |>
      distinct(pathway, gene_id)
    pathways <- split(mapped_sets$gene_id, mapped_sets$pathway)
    coverage <- term2gene |> count(pathway, name = "reference_size") |>
      left_join(mapped_sets |> count(pathway, name = "ranked_size"), by = "pathway") |>
      mutate(ranked_size = coalesce(ranked_size, 0L),
             eligible_size = between(ranked_size, 10L, 500L))
    write_csv(coverage, fs::path(comparison_dir, paste0(database, "_mapping_coverage.csv")))
    if (!any(coverage$eligible_size)) stop("No eligible gene sets in ", database)
    gsea <- run_gsea(ranks, pathways)
    collapsed <- collapse_gsea(gsea, database, pathways, ranks)

    write_gsea_table(
      gsea, gene_statistics,
      fs::path(comparison_dir, paste0(database, "_GSEA.csv"))
    )
    write_gsea_table(
      collapsed$results, gene_statistics,
      fs::path(comparison_dir, paste0(database, "_GSEA_collapsed.csv"))
    )
    write_csv(
      collapsed$mapping,
      fs::path(comparison_dir, paste0(database, "_GSEA_pathway_groups.csv"))
    )

    gsea |> dplyr::select(pathway, direction, NES, pval, padj, size, leadingEdge) |>
      unnest_longer(leadingEdge, values_to = "gene_id") |>
      left_join(gene_statistics, by = "gene_id") |>
      write_csv(fs::path(comparison_dir, paste0(database, "_leading_edge_all.csv")))

    # Keep leading-edge genes from the top 20 pathways in each direction and
    # join the DESeq2 statistics used to generate the ranked list.
    select_top_gsea(gsea, n = 20) |>
      left_join(
        collapsed$mapping |>
          dplyr::select(pathway, direction, representative_pathway),
        by = c("pathway", "direction")
      ) |>
      dplyr::select(pathway, representative_pathway, direction,
                    NES, pval, padj, size, leadingEdge) |>
      unnest_longer(leadingEdge, values_to = "gene_id") |>
      left_join(gene_statistics, by = "gene_id") |>
      relocate(gene_id, gene_symbol, .after = representative_pathway) |>
      write_csv(
        fs::path(comparison_dir,
                 paste0(database, "_leading_edge_top20_NES.csv"))
      )

    list(full = gsea, collapsed = collapsed$results,
         pathway_groups = collapsed$mapping)
  })
})

gsea_results <- list(
  msigdb_snapshot = msig_file,
  full = map(gsea_outputs, \(x) map(x, "full")),
  collapsed = map(gsea_outputs, \(x) map(x, "collapsed")),
  pathway_groups = map(gsea_outputs, \(x) map(x, "pathway_groups"))
)
saveRDS(gsea_results, fs::path(output_dir, "gsea_results.rds"))

writeLines(capture.output(sessionInfo()), fs::path(output_dir, "sessionInfo.txt"))
