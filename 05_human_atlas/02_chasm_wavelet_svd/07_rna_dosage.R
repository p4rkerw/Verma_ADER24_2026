# RNA dosage check of wavelet calls on the 66 multiome libraries (kidney_atlas_99; adapted from RAID25 05/06_rna_dosage*.R).
# Per cell x segment: O = RNA UMIs of genes starting inside the segment (rna_bins/<lib>.rds, 1 Mb gene-start bins);
# E = the cell's total UMIs (chr1-22, X) x the segment's UMI share among ALL cells of the same library x celltype
# (reference includes called cells, so conservative). dev = cn_state_raw - library median (autosomes). Classes:
#   whole-chromosome (single_segment): gain / loss (|dev| >= 1), split by the per-cell z test (|z| >= 3, same direction)
#   sub-chromosomal: loss / gain by size (10-19, 20-49, >= 50 bins) and depth (|dev| 1-1.5, >= 1.5)
#   neutral: |dev| < 0.25 (control). Autosomes chr1-22; chrX reported separately (whole-chromosome only).
# Expected log2 O/E: single-copy loss ~ -1, gain ~ +0.585. Output: calibration/rna_dosage_by_class.csv (per library x class),
# calibration/rna_dosage_summary.csv
suppressPackageStartupMessages({ library(Matrix); library(data.table) })
W <- "/k/wavelet"
out <- list()
for (f in Sys.glob(file.path(W, "rna_bins", "*.rds"))) {
  lib <- sub(".rds", "", basename(f)); cf <- file.path(W, "results", paste0(lib, "_real_cn.csv.gz")); if (!file.exists(cf)) next
  rb <- readRDS(f); M <- rb$M; ct <- rb$celltype; names(ct) <- rownames(M)
  d <- fread(cf); d <- d[n_bins >= 10 | indicator == "single_segment"]
  d[, dev := cn_state_raw - median(cn_state_raw[chrom_name != "chrX"])]
  z <- fread(file.path(W, "ztest", paste0(lib, "_real_z.csv.gz"))); d <- merge(d, z[, .(ID, chrom_name, z)], by = c("ID", "chrom_name"), all.x = TRUE)
  d[, bc := sub("\\.([0-9]+)$", "-\\1", ID)]; d <- d[bc %in% rownames(M)]
  d[, whole := indicator == "single_segment"]
  d[, size := fifelse(whole, "whole", fifelse(n_bins >= 50, ">=50", fifelse(n_bins >= 20, "20-49", "10-19")))]
  d[, cls := fcase(abs(dev) < 0.25, "neutral",
                   whole & dev >= 1, fifelse(z >= 3, "gain z-pass", "gain z-fail"),
                   whole & dev <= -1, fifelse(z <= -3, "loss z-pass", "loss z-fail"),
                   !whole & dev <= -1.5, "loss dev<=-1.5", !whole & dev <= -1, "loss dev -1..-1.5",
                   !whole & dev >= 1.5, "gain dev>=1.5", !whole & dev >= 1, "gain dev 1..1.5", default = NA_character_)]
  d <- d[!is.na(cls)]
  bn <- colnames(M); bchr <- sub("-.*", "", bn); bpos <- as.numeric(sub(".*-", "", bn))
  d[, c("s", "e") := tstrsplit(sub("^chr[0-9XY]+_", "", segment_id), "_", type.convert = TRUE)]
  d[, key := paste(chrom_name, s, e)]
  ref <- rowsum(as.matrix(M), ct[rownames(M)]); ref <- ref / rowSums(ref); tot <- rowSums(M)
  ri <- match(d$bc, rownames(M)); cti <- match(ct[d$bc], rownames(ref))
  O <- numeric(nrow(d)); E <- numeric(nrow(d))
  for (k in unique(d$key)) { ix <- which(d$key == k); p <- strsplit(k, " ")[[1]]
    b <- which(bchr == p[1] & bpos >= as.numeric(p[2]) & bpos < as.numeric(p[3])); if (!length(b)) next
    O[ix] <- rowSums(M[ri[ix], b, drop = FALSE]); E[ix] <- tot[ri[ix]] * rowSums(ref[cti[ix], b, drop = FALSE]) }
  d[, `:=`(O = O, E = E)][, chrset := fifelse(chrom_name == "chrX", "chrX", "autosomes")]
  out[[lib]] <- d[E > 0, .(n = .N, O = sum(O), E = sum(E)), by = .(chrset, size, cls)][, library := lib]
  cat(lib, nrow(d), "\n")
}
R <- rbindlist(out); fwrite(R, file.path(W, "calibration", "rna_dosage_by_class.csv"))
S <- R[, .(n = sum(n), libs = uniqueN(library), log2OE = round(log2(sum(O) / sum(E)), 3),
           lib_median = round(median(log2(O / E)[n >= 5]), 3)), by = .(chrset, size, cls)][order(chrset, size, cls)]
fwrite(S, file.path(W, "calibration", "rna_dosage_summary.csv")); print(S, nrows = 100)
