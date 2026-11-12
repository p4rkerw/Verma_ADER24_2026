# This is the R script to be run on PMACS for batch 09/2025
# In this run we also sequenced MCIS25 libraries
# Future runs should use fastq_sample_name instead of library_id!
# bsub -Is bash
# module load R/4.3
# R

library(dplyr)
library(here)
library(stringr)
library(readxl)
library(fs)

dat_dir <- here("D:/<user>/scripts/ADER24") # I put the meta data in script folder for compatibility with sample sheets.
sample_sheet_dir <- here(dat_dir,"bclconvert_PMACS","sample_sheets","2025_09")
dir_create(sample_sheet_dir)

# It is easier to combine GEX from two projects into 1 sample sheet and ATAC into 1 sample sheet
# as there was a potential cross-contamination between samples
df1 <- read_excel(here(dat_dir,"ADER_sample_ID_library_meta.xlsx"))
df2 <- read_excel(here(dat_dir,"MCIS_sample_ID_library_meta.xlsx"))

#### 1.ATAC libraries ####

## For ADER
atac_ADER <- df1 %>%
  filter(modality == "ATAC",
         str_detect(sequence_date, "2025_09")) %>%
  dplyr::select(sample_id, library_id, library_type, fastq_sample_name, '10X_index')
atac_ADER$`I7 index*` <- gsub("-", "_", atac_ADER$`10X_index`)

# We ran on lane 1,2,3,4
lane_combinations_ADER <- c("ADER_ATAC"="1,2,3,4")
for(ind in 1:length(lane_combinations_ADER)){ # For loop was a legacy from previous run projects
  res <- lapply(seq(1:nrow(atac_ADER)), function(row) {
    # Each index well has 4 indices, so we need to create 4 additional entries.
    index <- atac_ADER$`10X_index`[row]
    newindex <- paste0(index, "_", seq(1:4))
    newindex <- gsub("-","_",newindex)
    res <- data.frame(`I7 index*` = newindex)
    res$`Lanes*` <- lane_combinations_ADER[ind]
    res$`Sample ID*` <- atac_ADER$fastq_sample_name[row]
    res$`Barcode Mismatches Index 1*` <- 1
    res$Project <- 'ADER24_09_2025_ATAC'
    return(res)
  }) %>% bind_rows()
  res <- res %>%
    dplyr::rename(`I7 index*` = I7.index.) %>%
    dplyr::select(`Lanes*`, `Sample ID*`, `I7 index*`, `Barcode Mismatches Index 1*`, Project)
}
atac_ADER_df <- res

## For MCIS
atac_MCIS <- df2 %>%
  filter(modality == "ATAC",
         str_detect(sequence_date, "2025_09")) %>%
  dplyr::select(sample_id, library_id, library_type,fastq_sample_name, '10X_index')

atac_MCIS$`I7 index*` <- gsub("-", "_", atac_MCIS$`10X_index`)

# We ran on lane 5,6,7,8
lane_combinations_MCIS <- c("MCIS_ATAC"="5,6,7,8")
for(ind in 1:length(lane_combinations_MCIS)){ # For loop was a legacy from previous run projects
  res <- lapply(seq(1:nrow(atac_MCIS)), function(row) {
    # Each index well has 4 indices, so we need to create 4 additional entries.
    index <- atac_MCIS$`10X_index`[row]
    newindex <- paste0(index, "_", seq(1:4))
    newindex <- gsub("-","_",newindex)
    res <- data.frame(`I7 index*` = newindex)
    res$`Lanes*` <- lane_combinations_MCIS[ind]
    res$`Sample ID*` <- atac_MCIS$fastq_sample_name[row]
    res$`Barcode Mismatches Index 1*` <- 1
    res$Project <- 'MCIS25_09_2025_ATAC'
    return(res)
  }) %>% bind_rows()

  res <- res %>%
    dplyr::rename(`I7 index*` = I7.index.) %>%
    dplyr::select(`Lanes*`, `Sample ID*`, `I7 index*`, `Barcode Mismatches Index 1*`, Project)
}
atac_MCIS_df <- res

atac_df_final <- bind_rows(atac_ADER_df, atac_MCIS_df)

write.csv(atac_df_final, here(sample_sheet_dir,
                 paste0("atac_2025_09_template_tobasespace_ADER_MCIS.csv")),
            row.names = FALSE)

#### 2. For GEX libraries ####
## ADER
gex_df <- df1 %>%
  filter(modality == "RNA",
         str_detect(sequence_date, "2025_09")) %>%
  dplyr::select(sample_id, fastq_sample_name, library_type, '10X_index')

# Add index well position information
gex_df$wellpos <-  stringr::str_split_i(gex_df$`10X_index`,"-",3)
gex_df$wellpos <- sapply(gex_df$wellpos, function(wp){
  row <- str_extract(wp, "[aA-zZ]+")
  col <- sprintf("%02d", as.numeric(str_extract(wp, "[0-9]+")))
  return(paste0(row,col))
})

gex_ADER_df <- lapply(seq(1:nrow(gex_df)), function(row){
  # We use lane 1 for ADER 09/2025 GEX 
  res <- data.frame(`Lanes*` = "1")
  res$`Lanes*` <- paste0("1")
  res$`Sample ID*` <- gex_df$fastq_sample_name[row]
  res$`Well Position*` <- gex_df$wellpos[row]
  res$`Barcode Mismatches Index 1*` <- 1
  res$`Barcode Mismatches Index 2*` <- 1
  res$Project <- 'ADER24_09_2025_GEX'
  return(res)
}) %>% 
  bind_rows() %>%
  dplyr::select(`Lanes*`, `Sample ID*`, `Well Position*`, `Barcode Mismatches Index 1*`,
                `Barcode Mismatches Index 2*`, Project)

## MCIS
gex_df <- df2 %>%
  filter(modality == "RNA",
         str_detect(sequence_date, "2025_09")) %>%
  dplyr::select(sample_id, fastq_sample_name, library_type, '10X_index')

# Add index well position information
gex_df$wellpos <-  stringr::str_split_i(gex_df$`10X_index`,"-",3)
gex_df$wellpos <- sapply(gex_df$wellpos, function(wp){
  row <- str_extract(wp, "[aA-zZ]+")
  col <- sprintf("%02d", as.numeric(str_extract(wp, "[0-9]+")))
  return(paste0(row,col))
})

gex_MCIS_df <- lapply(seq(1:nrow(gex_df)), function(row){
  # We use lane 2 for MCIS 09/2025 GEX 
  res <- data.frame(`Lanes*` = "2")
  res$`Lanes*` <- paste0("2")
  res$`Sample ID*` <- gex_df$fastq_sample_name[row]
  res$`Well Position*` <- gex_df$wellpos[row]
  res$`Barcode Mismatches Index 1*` <- 1
  res$`Barcode Mismatches Index 2*` <- 1
  res$Project <- 'MCIS25_09_2025_GEX'
  return(res)
}) %>% 
  bind_rows() %>%
  dplyr::select(`Lanes*`, `Sample ID*`, `Well Position*`, `Barcode Mismatches Index 1*`,
                `Barcode Mismatches Index 2*`, Project)

gex_df_final <- bind_rows(gex_ADER_df,gex_MCIS_df)

write.csv(gex_df_final, here(sample_sheet_dir,
                 paste0("gex_2025_09_template_tobasespace_ADER_MCIS.csv")), row.names = FALSE)


# #### DO NOT use Below ####
# #### 1. ADER24 Sep2025 run ####
# # 8 ADER24 ATAC libraries were mixed evenly and sequenced on 4 lanes ``lane 1-4`` of NovaSeqX 2*150bp flow cell (serial number 235F32LT4)
# # Read meta file
# df <- read_excel(here(dat_dir,"ADER_sample_ID_library_meta.xlsx"))
# head(df) %>% print(width = Inf)
# 
# ## For ATAC 
# atac_df <- df %>%
#   filter(modality == "ATAC",
#          str_detect(sequence_date, "2025_09")) %>%
#   dplyr::select(sample_id, library_id, library_type,fastq_sample_name, '10X_index') 
# 
# atac_df$`I7 index*` <- gsub("-", "_", atac_df$`10X_index`)
# 
# # We ran on lane 1,2,3,4
# lane_combinations <- c("ADER_ATAC"="1,2,3,4")
# for(ind in 1:length(lane_combinations)){
#   res <- lapply(seq(1:nrow(atac_df)), function(row) {
#     # Each index well has 4 indices, so we need to create 4 additional entries.
#     index <- atac_df$`10X_index`[row]
#     newindex <- paste0(index, "_", seq(1:4))
#     newindex <- gsub("-","_",newindex)
#     res <- data.frame(`I7 index*` = newindex)
#     res$`Lanes*` <- lane_combinations[ind]
#     res$`Sample ID*` <- atac_df$fastq_sample_name[row]
#     res$`Barcode Mismatches Index 1*` <- 1
#     res$Project <- 'ADER24_09_2025_ATAC'
#     return(res)
#   }) %>% bind_rows()
#   
#   res %>%
#     dplyr::rename(`I7 index*` = I7.index.) %>%
#     dplyr::select(`Lanes*`, `Sample ID*`, `I7 index*`, `Barcode Mismatches Index 1*`, Project) %>%
#     write.csv(here(sample_sheet_dir,
#                    paste0("atac_2025_09_template_tobasespace_",names(lane_combinations[ind]),".csv")), 
#               row.names = FALSE)
# }
# 
# ## For GEX 
# gex_df <- df %>%
#   filter(modality == "RNA",
#          str_detect(sequence_date, "2025_09")) %>%
#   dplyr::select(sample_id, fastq_sample_name, library_type, '10X_index') 
# 
# # Add index well position information
# gex_df$wellpos <-  stringr::str_split_i(gex_df$`10X_index`,"-",3)
# gex_df$wellpos <- sapply(gex_df$wellpos, function(wp){
#   row <- str_extract(wp, "[aA-zZ]+")
#   col <- sprintf("%02d", as.numeric(str_extract(wp, "[0-9]+")))
#   return(paste0(row,col))
# })
# 
# res <- lapply(seq(1:nrow(gex_df)), function(row){
#   # We use lane 1 for ADER 09/2025 GEX (double check later)
#   res <- data.frame(`Lanes*` = "1") 
#   res$`Lanes*` <- paste0("1") 
#   res$`Sample ID*` <- gex_df$fastq_sample_name[row]
#   res$`Well Position*` <- gex_df$wellpos[row]
#   res$`Barcode Mismatches Index 1*` <- 1
#   res$`Barcode Mismatches Index 2*` <- 1
#   res$Project <- 'ADER24_09_2025_GEX'
#   return(res)
# }) %>% bind_rows()
# 
# res %>%
#   dplyr::select(`Lanes*`, `Sample ID*`, `Well Position*`, `Barcode Mismatches Index 1*`,
#                 `Barcode Mismatches Index 2*`, Project) %>%
#   write.csv(here(sample_sheet_dir,
#                  paste0("gex_2025_09_template_tobasespace.csv")), row.names = FALSE)
# 
# #### 2. MCIS25 Sep2025 run ####
# # 8 MCIS25 ATAC libraries were mixed evenly and sequenced on 4 lanes ``lane 5-8`` of NovaSeqX 2*150bp flow cell (serial number 235F32LT4)
# # Read meta file
# df <- read_excel(here(dat_dir,"MCIS_sample_ID_library_meta.xlsx"))
# head(df) %>% print(width = Inf)
# 
# ## For ATAC 
# atac_df <- df %>%
#   filter(modality == "ATAC",
#          str_detect(sequence_date, "2025_09")) %>%
#   dplyr::select(sample_id, library_id, library_type,fastq_sample_name, '10X_index') 
# 
# atac_df$`I7 index*` <- gsub("-", "_", atac_df$`10X_index`)
# 
# # We ran on lane 5,6,7,8
# lane_combinations <- c("MCIS_ATAC"="5,6,7,8")
# for(ind in 1:length(lane_combinations)){
#   res <- lapply(seq(1:nrow(atac_df)), function(row) {
#     # Each index well has 4 indices, so we need to create 4 additional entries.
#     index <- atac_df$`10X_index`[row]
#     newindex <- paste0(index, "_", seq(1:4))
#     newindex <- gsub("-","_",newindex)
#     res <- data.frame(`I7 index*` = newindex)
#     res$`Lanes*` <- lane_combinations[ind]
#     res$`Sample ID*` <- atac_df$fastq_sample_name[row]
#     res$`Barcode Mismatches Index 1*` <- 1
#     res$Project <- 'MCIS25_09_2025_ATAC'
#     return(res)
#   }) %>% bind_rows()
#   
#   res %>%
#     dplyr::rename(`I7 index*` = I7.index.) %>%
#     dplyr::select(`Lanes*`, `Sample ID*`, `I7 index*`, `Barcode Mismatches Index 1*`, Project) %>%
#     write.csv(here(sample_sheet_dir,
#                    paste0("mcis_atac_2025_09_template_tobasespace_",names(lane_combinations[ind]),".csv")), 
#               row.names = FALSE)
# }
# 
# ## For GEX 
# gex_df <- df %>%
#   filter(modality == "RNA",
#          str_detect(sequence_date, "2025_09")) %>%
#   dplyr::select(sample_id, fastq_sample_name, library_type, '10X_index') 
# 
# # Add index well position information
# gex_df$wellpos <-  stringr::str_split_i(gex_df$`10X_index`,"-",3)
# gex_df$wellpos <- sapply(gex_df$wellpos, function(wp){
#   row <- str_extract(wp, "[aA-zZ]+")
#   col <- sprintf("%02d", as.numeric(str_extract(wp, "[0-9]+")))
#   return(paste0(row,col))
# })
# 
# res <- lapply(seq(1:nrow(gex_df)), function(row){
#   # We use lane 2 for MCIS 09/2025 GEX (double check later)
#   res <- data.frame(`Lanes*` = "2") 
#   res$`Lanes*` <- paste0("2") 
#   res$`Sample ID*` <- gex_df$fastq_sample_name[row]
#   res$`Well Position*` <- gex_df$wellpos[row]
#   res$`Barcode Mismatches Index 1*` <- 1
#   res$`Barcode Mismatches Index 2*` <- 1
#   res$Project <- 'MCIS25_09_2025_GEX'
#   return(res)
# }) %>% bind_rows()
# 
# res %>%
#   dplyr::select(`Lanes*`, `Sample ID*`, `Well Position*`, `Barcode Mismatches Index 1*`,
#                 `Barcode Mismatches Index 2*`, Project) %>%
#   write.csv(here(sample_sheet_dir,
#                  paste0("mcis_gex_2025_09_template_tobasespace.csv")), row.names = FALSE)
# 
# # the files are now ready to be uploaded to the illumina sample sheet creator
# # which are subsequently exported as atac_sample_sheet.csv or gex_sample_sheet.csv