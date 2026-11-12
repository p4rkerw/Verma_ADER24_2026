# 01_import_qc.R ---------------------------------------------------------------

library(tidyverse)
library(fs)
library(tximport)

set.seed(1105)

# 1. Paths ---------------------------------------------------------------------
# Windows RStudio defaults; use /mnt/v and /mnt/d equivalents in Linux R.
project_dir <- "V:/RAID25"
script_dir <- "D:/<user>/scripts/RAID25/bulk_rnaseq2"
reference_dir <- "D:/<user>/RAGE24/reference/GRCr8"
analysis_dir <- fs::path(project_dir, "analysis", "bulk_mRNAseq")
output_dir <- fs::path(analysis_dir, "01_import_qc")
salmon_dir <- fs::path(project_dir, "processed", "salmon_quant")
gtf_file <- fs::path(reference_dir, "GCF_036323735.1_GRCr8_mt.gtf")
fs::dir_create(output_dir)

# 2. Metadata and sample validation --------------------------------------------
samples <- read_tsv(fs::path(script_dir, "sample_manifest.tsv"),
                    col_types = cols(.default = col_character())) |>
  mutate(treatment = factor(treatment, levels = c("Vehicle", "DIN")),
         sequencing_run = factor(sequencing_run))
stopifnot(nrow(samples) == 12L, !anyDuplicated(samples$sample_id),
          !anyNA(samples[c("sample_id", "treatment", "sequencing_run")]),
          all(table(samples$treatment) == 6L), nlevels(samples$sequencing_run) == 2L)
design_matrix <- model.matrix(~ sequencing_run + treatment, data = samples)
stopifnot(qr(design_matrix)$rank == ncol(design_matrix))

quant_files <- fs::path(salmon_dir, samples$sample_id, "quant.sf") |>
  set_names(samples$sample_id)
stopifnot(all(fs::file_exists(quant_files)), fs::file_exists(gtf_file))
transcript_ids <- map(quant_files, function(file) {
  tab <- read_tsv(file, show_col_types = FALSE)
  stopifnot(all(c("Name", "Length", "EffectiveLength", "TPM", "NumReads") %in%
                  names(tab)), !anyNA(tab$Name), !anyDuplicated(tab$Name))
  values <- as.matrix(tab[c("Length", "EffectiveLength", "TPM", "NumReads")])
  stopifnot(all(is.finite(values)), all(values >= 0))
  sort(tab$Name)
})
stopifnot(all(map_lgl(transcript_ids, identical, transcript_ids[[1]])))

# 3. Exact-reference annotation and gene-level import ---------------------------
# Cache only the annotation; reference size/mtime prevent accidental stale reuse.
# GTF gene_id is the aggregation key. NCBI GeneID is a separate stable identifier.
annotation_file <- fs::path(output_dir, "reference_annotation.rds")
reference_stamp <- list(path = as.character(gtf_file),
                        size = file.info(gtf_file)$size,
                        modified = file.info(gtf_file)$mtime)
if (fs::file_exists(annotation_file)) {
  reference <- readRDS(annotation_file)
  if (!identical(reference$stamp, reference_stamp))
    stop("Reference changed; move reference_annotation.rds aside and rebuild it.")
} else {
  exon_attributes <- read_tsv(
    gtf_file, comment = "#", quote = "",
    col_names = c("seqname", "source", "feature", "start", "end", "score",
                  "strand", "frame", "attributes"),
    col_types = cols_only(feature = col_character(), attributes = col_character())
  ) |>
    dplyr::filter(feature == "exon") |>
    mutate(
      transcript_id = str_match(attributes, 'transcript_id "([^"]+)"')[, 2],
      gene_id = str_match(attributes, 'gene_id "([^"]+)"')[, 2],
      gene_symbol = str_match(attributes, '(?:^|; )gene "([^"]+)"')[, 2],
      ncbi_gene_id = str_match(attributes, "GeneID:([0-9]+)")[, 2],
      .keep = "none"
    ) |>
    distinct()
  stopifnot(!anyNA(exon_attributes[c("transcript_id", "gene_id")]))
  tx2gene <- exon_attributes |> distinct(transcript_id, gene_id)
  annotation <- exon_attributes |>
    distinct(gene_id, gene_symbol, ncbi_gene_id) |>
    mutate(gene_symbol = coalesce(na_if(gene_symbol, ""), gene_id))
  stopifnot(!anyDuplicated(tx2gene$transcript_id), !anyDuplicated(annotation$gene_id))
  reference <- list(stamp = reference_stamp, tx2gene = tx2gene,
                    annotation = annotation)
  saveRDS(reference, annotation_file)
  rm(exon_attributes)
}
tx2gene <- reference$tx2gene
missing_transcripts <- setdiff(transcript_ids[[1]], tx2gene$transcript_id)
if (length(missing_transcripts))
  stop(length(missing_transcripts), " quantified transcripts are absent from the GTF.")

txi <- tximport::tximport(quant_files, type = "salmon", tx2gene = tx2gene,
                           countsFromAbundance = "no")
annotation <- tibble(gene_id = rownames(txi$counts)) |>
  left_join(reference$annotation, by = "gene_id")
stopifnot(identical(colnames(txi$counts), samples$sample_id))
write_csv(annotation, fs::path(output_dir, "gene_annotation.csv"))
write_csv(annotation |> dplyr::filter(is.na(ncbi_gene_id)),
          fs::path(output_dir, "genes_without_ncbi_id.csv"))
write_csv(tx2gene, fs::path(output_dir, "tx2gene.csv"))
as.data.frame(txi$counts) |> rownames_to_column("gene_id") |> as_tibble() |>
  left_join(annotation, by = "gene_id") |>
  relocate(gene_symbol, ncbi_gene_id, .after = gene_id) |>
  write_csv(fs::path(output_dir, "estimated_gene_counts.csv"))

# 4. Compact preprocessing QC --------------------------------------------------
# Optional metrics remain NA when the corresponding report is unavailable.
sample_qc <- map_dfr(samples$sample_id, function(sample_id) {
  info <- jsonlite::read_json(
    fs::path(salmon_dir, sample_id, "aux_info", "meta_info.json"),
    simplifyVector = TRUE
  )
  stopifnot(isTRUE(info$meta_info_complete), isTRUE(info$em_converged),
            length(info$quant_errors) == 0L)
  fastp_file <- fs::path(project_dir, "processed", "fastp_report",
                         paste0(sample_id, ".json"))
  fastp <- if (fs::file_exists(fastp_file))
    jsonlite::read_json(fastp_file, simplifyVector = TRUE) else NULL
  star_file <- fs::path(project_dir, "processed", "STAR_alignment", sample_id,
                        paste0(sample_id, ".Log.final.out"))
  star_lines <- if (fs::file_exists(star_file)) read_lines(star_file) else character()
  unique_line <- star_lines[str_detect(star_lines, fixed("Uniquely mapped reads %"))]
  tibble(
    sample_id,
    fastp_input_reads = fastp$summary$before_filtering$total_reads %||% NA_real_,
    fastp_retained_reads = fastp$summary$after_filtering$total_reads %||% NA_real_,
    fastp_q30_rate = fastp$summary$after_filtering$q30_rate %||% NA_real_,
    star_unique_percent = if (length(unique_line) == 1L)
      parse_number(str_split_fixed(unique_line, fixed("|"), 2)[, 2]) else NA_real_,
    salmon_processed = info$num_processed,
    salmon_mapped = info$num_mapped,
    salmon_percent_mapped = info$percent_mapped,
    salmon_library_type = paste(info$library_types, collapse = ";"),
    salmon_version = info$salmon_version %||% NA_character_
  )
}) |>
  left_join(samples, by = "sample_id") |>
  mutate(gene_count_sum = colSums(txi$counts)[sample_id])
write_csv(samples, fs::path(output_dir, "sample_manifest.csv"))
write_csv(sample_qc, fs::path(output_dir, "sample_qc.csv"))

library_plot <- ggplot(sample_qc, aes(treatment, gene_count_sum, color = treatment)) +
  geom_point(aes(shape = sequencing_run), size = 3,
             position = position_jitter(width = 0.08, seed = 1105)) +
  scale_color_manual(values = c(Vehicle = "#0072B2", DIN = "#D55E00")) +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = "Sum of estimated gene counts", color = NULL,
       shape = "Sequencing run", title = "Library sizes") + theme_bw()
ggsave(fs::path(output_dir, "library_size.png"), library_plot, width = 7, height = 5)

rna_inputs <- list(txi = txi, tx2gene = tx2gene, annotation = annotation,
                   samples = samples, sample_qc = sample_qc,
                   reference = reference_stamp)
saveRDS(rna_inputs, fs::path(output_dir, "rna_inputs.rds"))
writeLines(capture.output(sessionInfo()), fs::path(output_dir, "sessionInfo.txt"))
