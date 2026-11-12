# This is the R script for batch 03/2026 to run bcl-convert.

library(dplyr)
library(here)
library(stringr)
library(readxl)
library(fs)

dat_dir <- here("D:/<user>/scripts/RAID25") # I put the meta data in script folder for compatibility with sample sheets.
sample_sheet_dir <- here(dat_dir,"bcl_convert","sample_sheets")
dir_create(sample_sheet_dir)

# Read metadata
df <- read_excel(here(dat_dir,"RAID25_sample_ID_library_meta.xlsx"))

# ====================================================
####  1. ATAC libraries ####
# The ATAC samples were sequenced on two flowcells for one lane each.
# We need to generate one csv for each and run bcl-convert seperately.
# ====================================================
# Function to format ATAC csv sheet 
make_atac_sheet <- function(atac, lane_combinations, project = "RAID25_03_2026_ATAC") {
  purrr::imap_dfr(lane_combinations, function(lanes, lane_name) {
    atac %>%
      dplyr::select(fastq_sample_name, `10X_index`) %>%
      
      # Expand each sample into 4 rows because each index well has 4 indices
      tidyr::crossing(rep = 1:4) %>%
      
      # Create output columns
      dplyr::mutate(
        `Sample ID*` = fastq_sample_name,
        `I7 index*` = stringr::str_replace_all(
          paste0(`10X_index`, "_", rep),
          "-",
          "_"
        ),
        `Lanes*` = lanes,
        `Barcode Mismatches Index 1*` = 1,
        Project = project
      ) %>%
      dplyr::select(
        `Lanes*`,
        `Sample ID*`,
        `I7 index*`,
        `Barcode Mismatches Index 1*`,
        Project
      )
  })
}

# For flowcell 23MC7JLT4, ATAC was run on lane 8
atac1 <- df %>%
  filter(
    modality == "ATAC",
    flowcell == "23MC7JLT4"
  ) %>%
  select(sample_id, library_id, library_type, fastq_sample_name, `10X_index`) %>%
  mutate(`I7 index*` = gsub("-", "_", `10X_index`))

# For flowcell 23MC5TLT4, ATAC was run on lane 1
atac2 <- df %>%
  filter(
    modality == "ATAC",
    flowcell == "23MC5TLT4"
  ) %>%
  select(sample_id, library_id, library_type, fastq_sample_name, `10X_index`) %>%
  mutate(`I7 index*` = gsub("-", "_", `10X_index`))

# Make atac sheet for flowcell 23MC5TLT4 lane 8
atac_df1 <- make_atac_sheet(atac1, lane_combinations = c("ATAC" = "8")) # c("ATAC" = "1,2,3")

# Make atac sheet for flowcell 23MC5TLT4 lane 1
atac_df2 <- make_atac_sheet(atac2, lane_combinations = c("ATAC" = "1")) # c("ATAC" = "1,2,3")

write.csv(atac_df1, here(sample_sheet_dir, "atac1_03_2026_template_tobasespace_RAID25.csv"),
          row.names = FALSE)
write.csv(atac_df2, here(sample_sheet_dir, "atac2_03_2026_template_tobasespace_RAID25.csv"),
          row.names = FALSE)


# =======================================================
#### 2. GEX libraries ####
# =======================================================
# function to generate GEX sheet
make_gex_sheet <- function(gex_df, lanes = "2", project = "RAID25_03_2026_GEX") {
  gex_df %>%
    dplyr::mutate(

      `Lanes*` = as.character(lanes),
      
      # Map existing columns to the required sample sheet fields
      `Sample ID*` = fastq_sample_name,
      `Well Position*` = wellpos,
      
      # Set barcode mismatch parameters
      `Barcode Mismatches Index 1*` = 1,
      `Barcode Mismatches Index 2*` = 1,
      
      # Set project name
      Project = project
    ) %>%
    dplyr::select(
      `Lanes*`,
      `Sample ID*`,
      `Well Position*`,
      `Barcode Mismatches Index 1*`,
      `Barcode Mismatches Index 2*`,
      Project
    )
}

# Preprocess gex data
gex <- df %>%
  filter(modality == "RNA") %>%
  select(sample_id, fastq_sample_name, library_type, `10X_index`) %>%
  mutate(
    # Extract the 3rd field from the 10X index string
    wellpos = stringr::str_split_i(`10X_index`, "-", 3),
    
    # Standardize to letter + two-digit number, e.g. A1 -> A01
    wellpos = paste0(
      stringr::str_extract(wellpos, "[A-Za-z]+"),
      sprintf("%02d", as.numeric(stringr::str_extract(wellpos, "[0-9]+")))
    )
  )

gex_df <- make_gex_sheet(gex, lanes = "2", project = "RAID_03_2026_GEX")

write.csv(gex_df, here(sample_sheet_dir, "gex_03_2026_template_tobasespace_RAID25.csv"),
          row.names = FALSE)
