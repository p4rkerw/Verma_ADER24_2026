# SCRATCH1=/mnt/g/scratch
# docker run -it --rm \
# --workdir $HOME \
# -v /mnt/s:$HOME/ \
# -v /mnt/g/reference:$HOME/reference \
# -v /mnt/h/scratch/RAID25:$HOME/project \
# -v $HOME:$HOME \
# -v $SCRATCH1:$SCRATCH1 \
# -e SCRATCH1="/mnt/c/scratch" \
# -v /mnt/h/scratch:$HOME/scratch \
# p4rkerw/sctools:R4.3.2 R

#######################
count_fragments <- function(fragments, features, cells){
  fragments_in_cells.gr <- fragments[mcols(fragments)[["barcode"]] %in% cells,]
  fragments_in_cells.gr <- sort(sortSeqlevels(fragments_in_cells.gr))
   
  overlapDF <- data.frame(findOverlaps(features, fragments_in_cells.gr, ignore.strand = TRUE, maxgap=-1L, minoverlap=0L, type = "any"))
  overlapDF$name <- mcols(fragments_in_cells.gr)[overlapDF[, 2], "barcode"]
  overlapTDF <- transform(overlapDF, id = match(name, unique(name)))
  sparseM <- Matrix::sparseMatrix(
    i = overlapTDF[, 1],
    j = overlapTDF[, 4],
    x = rep(1, nrow(overlapTDF)),
    dims = c(length(features), length(unique(overlapDF$name))))
  colnames(sparseM) <- unique(overlapDF$name)
  return(sparseM)
}
########################

suppressMessages ({
library(Signac)
library(Seurat)
library(hdf5r)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(here)
library(GenomicRanges)
library(dplyr)
library(future)
library(GenomeInfoDb)  
library(plyranges)
library(data.table)
library(stringr)
})

args <- commandArgs(trailingOnly=TRUE)
library_id_sel <- args[1]
fragment_file <- args[2]
barcode_csv <- args[3]
outputdir <- args[4]

# library_id_sel <- "RAID25-A01-KYC-LN-01"
# fragment_file <- "project/fragment_files/RAID25-A01-KYC-LN-01.fragments.tsv.gz"
# barcode_csv <- "project/gex_aggr_prep/step2_anno.csv"
# outputdir <- "project/chasm/fragment_counts"

print(library_id_sel)
print(fragment_file)
print(barcode_csv)
print(outputdir)

# convert annotations
assembly <- read.table('reference/GCF_036323735.1_GRCr8_assembly_report.txt', sep = "\t", header = FALSE, comment.char = "#")
assembly$seqnames <- str_split(assembly$V1, pattern="_", simplify=TRUE)[,1]

seqlen <- assembly$V9
names(seqlen) <- assembly$V1

regions.gr <- tileGenome(seqlengths = seqlen, tilewidth = 1e6, cut.last.tile.in.chrom = FALSE) %>%
  as_granges() %>%
  keepStandardChromosomes(pruning.mode = "coarse") %>%
  dropSeqlevels(value = "chrM", pruning.mode = 'coarse')

dir.create(here(outputdir, library_id_sel), recursive=TRUE)
outputdir <- here(outputdir, library_id_sel)

# reformat library_id field in barcode annotation csv
barcode <- fread(barcode_csv)
barcode$GEX_bc <- str_split(barcode$barcode, "-", simplify=TRUE)[,1]

# load barcode conversion file
barcode_convert <- fread('reference/barcode_conversion_10Xmultiome.csv')

# convert GEX to ATAC barcodes for cellranger in ADER24 (but not cellranger-arc in RAID25)
if (str_detect(library_id_sel, "ADER24")) {

  barcode <- barcode %>%
    left_join(barcode_convert, by = "GEX_bc") %>%
    mutate(barcode = paste0(ATAC_bc, "-1")) %>%
    select(barcode, library_id, celltype)

} else {

  barcode <- barcode %>%
    mutate(barcode = paste0(GEX_bc, "-1")) %>%
    select(barcode, library_id, celltype)

}

# filter annotations for selected sample
barcode <- barcode %>%
  dplyr::filter(str_detect(library_id,library_id_sel))

# read in fragment file and convert seqnames
fragments <- fread(fragment_file) 
fragments <- fragments[,1:5]
colnames(fragments) <- c('seqnames','start','end','barcode','pcr')
fragments <- fragments %>% left_join(data.frame(seqnames = assembly$V7, new_seqnames = assembly$V1), by = "seqnames")
fragments <- fragments %>% dplyr::mutate(seqnames = new_seqnames) %>% 
    dplyr::select(seqnames, start, end, barcode, pcr) %>%
    na.omit()
fragments.gr <- plyranges::as_granges(fragments)

# count fragments
counts <- count_fragments(fragments = fragments.gr, features = regions.gr, cells = barcode$barcode)
ranges <- paste0(seqnames(regions.gr),"-",ranges(regions.gr))
counts@Dimnames[[1]] <- ranges
saveRDS(counts, here(outputdir, 'cellx_macs3-aggr_1Mb_region.rds'))
