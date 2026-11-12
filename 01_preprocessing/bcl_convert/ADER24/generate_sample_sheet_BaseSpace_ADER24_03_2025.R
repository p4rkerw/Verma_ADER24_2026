# This is the R script to be run on PMACS for batch 03/2025
# Future runs should use fastq_sample_name instead of library_id!
# bsub -Is bash
# module load R/4.3
# R

library(dplyr)
library(here)
library(stringr)
library(readxl)
library(fs)

# Read meta file
df <- read_excel(here("ADER24","ADER_sample_ID_library_meta.xlsx"))
head(df) %>% print(width = Inf)

# For ATAC #
atac_df <- df %>%
  filter(modality == "ATAC") %>%
  dplyr::select(sample_id, library_id, library_type,fastq_sample_name, '10X_index') 

atac_df$`I7 index*` <- gsub("-", "_", atac_df$`10X_index`)

# When there are multiple run folders, we need to create a sample sheet for each of them (so that the outputs are cleaner)
#lane_combinations <- c("L12" = "1,2", "L34" = "3,4", "L56" = "5,6", "L78" = "7,8")
# In 2025 March run, we ran Lane 3,4,5,6 for ATAC and Lane 2 for GEX.
dir_create(here("ADER24","sample_sheets","2025_03"))
lane_combinations <- c("L3456"="3,4,5,6")
for(ind in 1:length(lane_combinations)){
  res <- lapply(seq(1:nrow(atac_df)), function(row) {
    # Each index well has 4 indices, so we need to create 4 additional entries.
    index <- atac_df$`10X_index`[row]
    newindex <- paste0(index, "_", seq(1:4))
    newindex <- gsub("-","_",newindex)
    res <- data.frame(`I7 index*` = newindex)
    res$`Lanes*` <- lane_combinations[ind]
    res$`Sample ID*` <- atac_df$fastq_sample_name[row]
    res$`Barcode Mismatches Index 1*` <- 1
    res$Project <- 'ADER24_03_2025_ATAC'
    return(res)
  }) %>% bind_rows()
  
  res %>%
    dplyr::rename(`I7 index*` = I7.index.) %>%
    dplyr::select(`Lanes*`, `Sample ID*`, `I7 index*`, `Barcode Mismatches Index 1*`, Project) %>%
    write.csv(here("ADER24","sample_sheets","2025_03",paste0("atac_2025_03_template_tobasespace_",names(lane_combinations[ind]),".csv")), row.names = FALSE)
}

# For GEX #
gex_df <- df %>%
  filter(modality == "RNA") %>%
  select(sample_id, fastq_sample_name, library_type, '10X_index') 

gex_df$wellpos <-  stringr::str_split_i(gex_df$`10X_index`,"-",3)
gex_df$wellpos <- sapply(gex_df$wellpos, function(wp){
  row <- str_extract(wp, "[aA-zZ]+")
  col <- sprintf("%02d", as.numeric(str_extract(wp, "[0-9]+")))
  return(paste0(row,col))
})

res <- lapply(seq(1:nrow(gex_df)), function(row){
  # We use lane 2 for GEX
  res <- data.frame(`Lanes*` = "2") 
  res$`Lanes*` <- paste0("2") 
  res$`Sample ID*` <- gex_df$fastq_sample_name[row]
  res$`Well Position*` <- gex_df$wellpos[row]
  res$`Barcode Mismatches Index 1*` <- 1
  res$`Barcode Mismatches Index 2*` <- 1
  res$Project <- 'ADER24_03_2025_GEX'
  return(res)
}) %>% bind_rows()

res %>%
  dplyr::select(`Lanes*`, `Sample ID*`, `Well Position*`, `Barcode Mismatches Index 1*`,
                `Barcode Mismatches Index 2*`, Project) %>%
  write.csv(here("ADER24","sample_sheets","2025_03",paste0("gex_2024_12_template_tobasespace.csv")), row.names = FALSE)

# the files are now ready to be uploaded to the illumina sample sheet creator
# which are subsequently exported as atac_sample_sheet.csv/gex_sample_sheet.csv