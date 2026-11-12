---
date: 04/16/2025
---
# Intro
This file contains commands to run bcl convert on PMACS.

--Revision note: I1 read cycles should be 10, not 12. Fix in future documents.
# Step 1. Transfer bcl files to PMACS

The data we got from March 2025 sequence had RNA and ATAC sequenced on the same flow cell. We transfer bcl files to my home directory on PMACS to avoid any user-permission issues.
```sh
top_dir=/home/<user>/y/ADER24/BCL/March2025
destination_path=<user>@<hpc-login-node>:/home/<user>/ADER24/bcl/March2025/
rsync -av -m --no-perms --no-group --no-t --no-owner --omit-dir-times --progress --include='**/'  $top_dir/ $destination_path/
```
# Step 2. Install bcl convert
1) Downlod bcl-conert v4.3.13 (Oracle 8) from https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html. 
2) Then follow 10X guide on installing the file: https://kb.10xgenomics.com/hc/en-us/articles/360001618231-How-to-troubleshoot-installing-bcl2fastq-or-bcl-convert. A bcl-convert module can also be loaded but currently on PMACS the version is 3.8.2, which was released in 2021.

```sh
rpm2cpio /home/<user>/wilson_lab/gary/tools/bcl-convert/bcl-convert-4.3.13-2.el8.x86_64.rpm | cpio -idmv
# An installed version is found here:
/home/<user>/wilson_lab/gary/tools/bcl-convert/usr/bin
# Add this line to .bashrc and reopen a session. bcl-convert should be available in commandline.
export PATH="/home/<user>/wilson_lab/gary/tools/bcl-convert/usr/bin:$PATH"
# Check if the correct version is installed
bcl-convert -V
```

# Step 3. Create sample sheets for Bcl Convert
In this step, we will first create a raw sample sheet to upload to Basespace, following the [10x genomics suggestions](https://kb.10xgenomics.com/hc/en-us/articles/23337421472781-How-to-setup-a-10x-Genomics-sample-sheet-in-Illumina-s-BaseSpace-for-demultiplexing). Then, use Basespace to generate a sample sheet for Bcl-Convert. 
## 3.1 Create a local sample sheet to upload to BaseSpace.
1) The formats of sample sheets for ATAC and GEX are different, so we need to create one for each. 
2) When performing dual indexing, all Illumina sequencers read the first index (i7) in the same direction, which is forward.
Note that different illumina sequencers use either the forward (F) or reverse complement (RC) i5 index in the table below:
The Novaseq bcl-convert workflow uses the forward strand workflow (workflow A) for the dual index kit TT set A (GEX)
There is only a single workflow for the single index kit (ATAC)

| Instrument         | Run Setup /                          | Standalone bcl2fastq or BSSH FASTQ Generation | Standalone BCL Convert |
|--------------------|---------------------------------------|-----------------------------------------------|-------------------------|
| MiSeq             | F (LRM, IEM)                         | F                                             | F                       |
| MiniSeq*          | F (LRM, Preptab, IEM)                | RC                                            | RC                      |
| iSeq 100          | F (LRM, IEM)                         | RC                                            | RC                      |
| NextSeq 500/550   | F (LRM, Preptab, IEM)                | RC                                            | RC                      |
| NextSeq 1000/2000 | F (local, BSSH Run Planning)         | RC                                            | F                       |
| NovaSeq 6000      | RC (local), F (BSSH Run Planning)    | RC                                            | RC                      |
| NovaSeq X/X Plus  | F (local, BSSH Run Planning)         | RC                                            | F                       |                                         | F                       |

See this [link](https://basespace.illumina.com/run-planning/run-settings). 

3. Run the script "generate_sample_sheet_BaseSpace_ADER24.R" and we can get the sample sheets to upload onto BaseSpace. 

4. Follow [10x genomics suggestions](https://kb.10xgenomics.com/hc/en-us/articles/23337421472781-How-to-setup-a-10x-Genomics-sample-sheet-in-Illumina-s-BaseSpace-for-demultiplexing) and upload the sample sheets to Basespace to get final sample sheets. Note the following
    - Read Lengths: R1|I1|I2|R2 = 151|10|24|151

### 3.2.1 ATAC
Complete step 4 and save the final sample sheet as "bcl-convert_sample_sheet_atac.csv". For ATAC, according to this guide: https://kb.10xgenomics.com/hc/en-us/articles/360028141971-Can-I-change-the-sequencing-read-length-of-R1N-and-R2N ,10X i5 and i7 in ATAC are read in forward directions. 
- Double-check **OverrideCycles** under "BCLConvert_Settings" that we put the last four bases in index 1 as N.
- Remove SoftwareVersion under "BCLConvert_Settings".

```
[Header],
FileFormatVersion,2
RunName,ADER24-ATAC
InstrumentPlatform,NovaSeqXSeries
IndexOrientation,Forward

[Reads]
Read1Cycles,151
Read2Cycles,151
Index1Cycles,12
Index2Cycles,24

[Sequencing_Settings]
LibraryPrepKits,10xMultiomeATAC

[BCLConvert_Settings]
CreateFastqForIndexReads,1
TrimUMI,0
OverrideCycles,Y151;I8N4;U24;Y151
FastqCompressionFormat,gzip
GenerateFastqcMetrics,true

[BCLConvert_Data]
Lane,Sample_ID,Index,Index2
3,ADER24-F031-KYC-LN-01-DEFND-ATAC-22NKHLLT4,AGCTGACG,na
4,ADER24-F031-KYC-LN-01-DEFND-ATAC-22NKHLLT4,AGCTGACG,na
5,ADER24-F031-KYC-LN-01-DEFND-ATAC-22NKHLLT4,AGCTGACG,na
6,ADER24-F031-KYC-LN-01-DEFND-ATAC-22NKHLLT4,AGCTGACG,na
```

### 3.2.2 GEX
Complete step 4 and save the final sample sheet as "bcl-convert_sample_sheet_gex.csv".
1) For GEX, the second read (i5) in our case is reported as reverse complement, so the first 14 bases for i5 should be ignored as N. 
2) Note we don't need to create index fastq reads here, so **CreateFastqForIndexReads** under  "BCLConvert_Settings" should be 0. 
3) 10X recommend following standard readlength for R2 is 90 basepairs [link](https://kb.10xgenomics.com/hc/en-us/articles/360016221712-Can-I-sequence-longer-than-91-98bp-on-Read-2-for-Single-Cell-3-and-5-Gene-Expression-libraries). However, for our sequencing run, even the last cycle in R2 has greater than 92% of read >=Q30. so we can use all the cycles. R1 reads (cell barcode & UMI) longer than 28 bp will be automatically ignored by Cell Ranger. So we only use the first 28 bp to save disk space. 
4) Remove SoftwareVersion under "BCLConvert_Settings".

Make sure the head of settings are the followings:
```
[Header],
FileFormatVersion,2
RunName,ADER24-GEX-March2025
InstrumentPlatform,NovaSeqXSeries
IndexOrientation,Forward

[Reads]
Read1Cycles,151
Read2Cycles,151
Index1Cycles,12
Index2Cycles,24

[Sequencing_Settings]
LibraryPrepKits,10xMultiomeGeneExpression

[BCLConvert_Settings]
TrimUMI,0
OverrideCycles,U28N123;I10N2;N14I10;Y151
FastqCompressionFormat,gzip
GenerateFastqcMetrics,true

[BCLConvert_Data]
Lane,Sample_ID,Index,Index2
2,ADER24-F031-KYC-LN-01-DEFND-RNA-22NKHLLT4,TTAATACGCG,CACCTCGGGT
2,ADER24-M061-KYC-LN-01-DEFND-RNA-22NKHLLT4,CCTTCTAGAG,AATACAACGA
```
# Step 4. Run bcl-convert on PMACS
The script for running the jobs are as follows:
ATAC:
```sh
bcl_dir="/home/<user>/ADER24/bcl/March2025/"
out_dir="/home/<user>/ADER24/Fastq_ADER24/ATAC"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_03/bcl-convert_sample_sheet_atac.csv"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force
```
GEX:
```sh
bcl_dir="/home/<user>/ADER24/bcl/March2025/"
out_dir="/home/<user>/ADER24/Fastq_ADER24/GEX"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_03/bcl-convert_sample_sheet_gex.csv"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force
```

To submit the jobs:
```sh
script_dir=/project/parkercwlab/gary/scripts/ADER24/bcl_convert/
log_dir=/project/parkercwlab/gary/logs/bclconvert/2025_04_16/
mkdir -p $log_dir
# ATAC
bsub \
-q normal \
-e $log_dir/atac_bcl.log.error \
-o $log_dir/atac_bcl.log.out \
-J bcl_atac \
-n 24 \
-M 200000 \
-R "rusage[mem=200000] span[hosts=1]" \
sh $script_dir/bcl-convert_ATAC_2025_03.sh

# GEX
bsub \
-q normal \
-e $log_dir/gex_bcl.log.error \
-o $log_dir/gex_bcl.log.out \
-J bcl_gex \
-n 12 \
-M 200000 \
-R "rusage[mem=200000] span[hosts=1]" \
sh $script_dir/bcl-convert_GEX_2025_03.sh
```

# Step 5. Oragnize the Fastq files
The Fastq files will be organized into a folder named "Fastq_ADER24" located in the home directory. Within this folder, a separate subfolder will be created for each sample (e.g., ADER24-M05-KYC-LN-01). All Fastq files corresponding to that sample, including both ATAC and GEX data, will be placed together in the respective subfolder.

1. Move Fastq files
```R
# bsub -n 4 -M 10000 -Is bash # Request 4 cores and 10GB memory
# module load R/4.3
# R

library(tidyverse)
library(here)
library(fs)

orig_dir <- "/home/<user>/ADER24/Fastq_ADER24"
extra_file_dir <- "/home/<user>/ADER24/Fastq_ADER24_Extrafiles"

# Find number of samples from sample sheet
sample_sheet <- read_csv("/home/<user>/ADER24/sample_sheets/2025_03/atac_2025_03_template_tobasespace_L3456.csv")
sample_sheet <- sample_sheet %>%
  mutate(sample_id = str_split(`Sample ID*`, "-", simplify = TRUE) %>%
                     apply(1, function(x) paste(x[1:5], collapse = "-")))
sample_ids <- unique(sample_sheet$sample_id)

# Create a directory for each sample
dir_create(here(orig_dir, sample_ids))

# For each Fastq file, identify the sample it belongs to and move it to the corresponding directory
fastq_files_df <- 
  tibble(
    fastq_files = dir_ls(orig_dir, recurse = TRUE, glob = "*.fastq.gz")
  ) %>%
  mutate(
    sample_id = map_chr(fastq_files, function(file) {
      matched_sample <- sample_ids[str_detect(basename(file), sample_ids)]
      if (length(matched_sample) > 0) matched_sample else "Extrafiles"
    }),
    new_path = map2_chr(fastq_files, sample_id, function(file, sample) {
        if(sample != "Extrafiles"){
            new_dir <- path(orig_dir, sample)
            new_file <- path(new_dir, path_file(file))
            return(new_file)  
        } else {
            extrafile_dir <- here("/home/<user>/ADER24/Fastq_ADER24_Extrafiles/22NKHLLT4")
            if(str_detect(file, "GEX")){
                new_file <- path(here(extrafile_dir,"GEX"), path_file(file))
                return(new_file)
            } else if(str_detect(file, "ATAC")){
                new_file <- path(here(extrafile_dir,"ATAC"), path_file(file))
                return(new_file)
            }
        }
    })
  )

write_csv(fastq_files_df, here("ADER24", "fastq_files_routes_rearrangement.csv"))

# Move each file from fastq_files to new_path
# Move each file from fastq_files to new_path using a for loop
for (i in seq_len(nrow(fastq_files_df))) {
  source_file <- fastq_files_df$fastq_files[i]
  destination_file <- fastq_files_df$new_path[i]
  
  # Use fs::file_move to move the file
  file_move(source_file, destination_file)
}
```

2. Move log and reports into Fastq_ADER24_Extrafiles
3. Move both fastq files and extrafiles into shared folder
```sh
# In PMACS command line: bsub -Is bash
# Directories
target_folder=/project/parkercwlab/ADER24
fastq_folder=/home/<user>/ADER24/Fastq_ADER24
extrafile_folder=/home/<user>/ADER24/Fastq_ADER24_Extrafiles

# Move fastq files and extra files to shared folder. This may take a while
mv $fastq_folder $target_folder
mv $extrafile_folder $target_folder
```