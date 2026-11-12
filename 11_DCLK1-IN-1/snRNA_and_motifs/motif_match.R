# Match JASPAR2020 CORE vertebrate motifs (latest version of each) to the ATAC peaks of step3_allCells_chromVAR.rds
# (the object's own chromVAR used the rat-only JASPAR subset: 6 motifs). Genome: GRCr8 RefSeq fasta used for that object.
# Output: v1_working/motif/extract/peak_motif_jaspar_vert.rds (sparse peaks x motifs), motif_names_jaspar_vert.csv
suppressPackageStartupMessages({ library(JASPAR2020); library(TFBSTools); library(motifmatchr); library(Rsamtools); library(GenomicRanges); library(Matrix); library(data.table) })
ex <- "/work/chasm/cna_analysis/v1_working/motif/extract"
pk <- fread(file.path(ex, "peaks.csv"))$peak
m <- regmatches(pk, regexec("^(N[CW])-(.+)-([0-9]+)-([0-9]+)$", pk)); p <- do.call(rbind, m)
gr <- GRanges(paste0(p[, 2], "_", p[, 3]), IRanges(as.integer(p[, 4]), as.integer(p[, 5])))
pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE", tax_group = "vertebrates", all_versions = FALSE))
message(length(pfm), " motifs; ", length(gr), " peaks")
fa <- FaFile("/work/reference_link/GCF_036323735.1_GRCr8_mt.fna")
mm <- matchMotifs(pfm, gr, genome = fa, out = "matches")
M <- as(motifMatches(mm), "CsparseMatrix"); rownames(M) <- pk; colnames(M) <- names(pfm)
saveRDS(M, file.path(ex, "peak_motif_jaspar_vert.rds"))
fwrite(data.table(motif = names(pfm), tf = sapply(pfm, name), family = sapply(pfm, function(x) paste(tags(x)$family, collapse = ";")),
                  n_peaks = colSums(M)), file.path(ex, "motif_names_jaspar_vert.csv"))
message("done: median peaks per motif ", median(colSums(M)))
