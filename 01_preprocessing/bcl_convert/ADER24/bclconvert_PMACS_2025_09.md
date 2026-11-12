---
date: 09/16/2025
---
# Intro
This file contains commands to run bcl convert on PMACS. This run contains Fastq files reads for MCIS25 (4 lanes ATAC, 1 lane of RNA) and ADER24 (4 lanes ATAC, 1 lane of RNA).

# Step1. Transfer bcl files to PMACS
When our data is not expired on BaseSpace, we can use the basespace CLI tool to transfer the bcl files to PMACS.
```sh
# Initiate an interactive session
bsub -n 8 -M 20000 -Is bash

# Install basespace
wget "https://launch.basespace.illumina.com/CLI/latest/amd64-linux/bs" -O $HOME/tools/basespace/bs
chmod u+x $HOME/tools/basespace/bs # make executable
```
Then add following lines to .bash_profile:
```sh
# Source ~/.bashrc for interactive *login* shells (e.g., SSH without a command)
if [ -f "$HOME/.bashrc" ]; then
  case $- in *i*) . "$HOME/.bashrc";; esac
fi
export PATH=$HOME/tools/basespace:$PATH
```

Login to basespace:
```sh
bs auth
```
Use `bs list projects` to find the project ID and download the data.

```sh
# The project ID for ATAC reads is 24182-10-09132025_040350
# Project ID for RNA reads is 24182-10-09152025_023638
ATAC_dir=$HOME/ADER24/BCL/Sep2025/ATAC
RNA_dir=$HOME/ADER24/BCL/Sep2025/RNA
# For local storage on NAS: ATAC_dir=~/y/ADER24/BCL/Sep2025/ATAC # It is faster to download onto PMACS than NAS. We can later transfer from PMACS to NAS using rsync.
# RNA_dir=~/y/ADER24/BCL/Sep2025/RNA
mkdir -p $ATAC_dir
mkdir -p $RNA_dir

bs download project --name=24182-10-09132025_040350 --output=$ATAC_dir -v # Takes within 2 hrs
bs download project --name=24182-10-09152025_023638 --output=$RNA_dir -v # Takes within half an hour
```

# Step 2. Install bcl convert
1) Downlod bcl-conert v4.3.13 (Oracle 8) or v4.4.6 from https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html. We have to log-in with an Illumina account. For now, v4.4.6 is not supported by PMACS since the glibc version is too old--the workaround is to use singularity to run bcl-convert.
2) Then follow 10X guide on installing the file: https://kb.10xgenomics.com/hc/en-us/articles/360001618231-How-to-troubleshoot-installing-bcl2fastq-or-bcl-convert. A bcl-convert module can also be loaded but currently on PMACS the version is 3.8.2, which was released in 2021.

```sh
bsub -n 8 -M 20000 -Is bash
# Download the installation file and then transfer to PMACS

# Install the file
rpm2cpio ~/tools/bcl-convert/bcl-convert-4.4.6/bcl-convert-4.4.6-2.el8.x86_64.rpm | cpio -idmv
# bcl-convert-4.4.6-2.el8.x86_64.rpm
# An installed version is found here:
~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin

# However, PMACS gnu versions are too old. We have to pull singularity and use singularity for bcl-convert-4.4.4
cd ~/images
singularity pull docker://gcc:14.3.0-trixie
singularity shell gcc_14.3.0-trixie.sif

# Add this line to .bashrc and reopen a session. bcl-convert should be available in commandline. Or we should run this with singularity shell.
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

# Check if the correct version is installed
bcl-convert
```

# Step 3. Create sample sheets for Bcl Convert
In this step, we will first create a raw sample sheet to upload to Basespace, following the [10x genomics suggestions](https://kb.10xgenomics.com/hc/en-us/articles/23337421472781-How-to-setup-a-10x-Genomics-sample-sheet-in-Illumina-s-BaseSpace-for-demultiplexing). Then, use Basespace to generate a sample sheet for Bcl-Convert. 

For sequencing (09/2025), we arranged our libraries as follows:
- GEX libraries:
    - 8 ADER24 GEX libraries were mixed evenly and sequenced on ``lane 1`` of NovaSeqX 2*150bp flow cell (serial number 22WFW3LT4)
    - 8 MCIS25 GEX libraries were mixed evenly and sequenced on ``lane 2`` of NovaSeqX 2*150bp flow cell (serial number 22WFW3LT4)
- ATAC libraries:
    - 8 ADER24 ATAC libraries were mixed evenly and sequenced on 4 lanes ``lane 1-4`` of NovaSeqX 2*150bp flow cell (serial number 235F32LT4)
    - 8 MCIS25 ATAC libraries were mixed evenly and sequenced on 4 lanes ``lane 5-8`` of NovaSeqX 2*150bp flow cell (serial number 235F32LT4)

In this batch of run, **ADER-F022 and MCIS25-W49 were probably cross-contaminated. Luckily, all the other libraries are unaffected.** From demux results using the lane assignments above (running bcl-convert separately for ADER24 and MCIS25), we found the following:
- ATAC: some ADER-F022 (5% of normal reads) may be found in ``lane 5-8`` in Unknown barcodes and some MCIS25-W49 (25% of normal reads) were found in ``lane 1-4``.
- GEX: some ADER-F022 (1% of normal reads) may be found in ``lane 2`` in Unknown barcodes and some MCIS25-W49 (30% of normal reads) were found in ``lane 1`` in Unknown barcodes.

The workaround is that:
- In step 3.1, generate a single sample sheet for ATAC (combining ADER24 and MCIS25) and a single sample sheet for GEX (combining ADER24 and MCIS25), still using the original lane assignments.
- In step 3.2, manually edit the lane assignments for ADER-F022 and MCIS-W49 (ATAC to be on lane 1-8 and GEX to be on lane 1-2).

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

## 3.2 Export final sample sheets from BaseSpace
### 3.2.1 ATAC
Complete step 4 and save the final sample sheet as "bcl-convert_sample_sheet_atac.csv". For ATAC, according to this guide: https://kb.10xgenomics.com/hc/en-us/articles/360028141971-Can-I-change-the-sequencing-read-length-of-R1N-and-R2N ,10X i5 and i7 in ATAC are read in forward directions. 

**Things to note:**
1) Double-check **OverrideCycles** under "BCLConvert_Settings" that we put the last two bases in index 1 as N; use Y151 for both R1 and R2.
2) Remove SoftwareVersion under "BCLConvert_Settings".
3) Configure Lanes for ADER24-F022 to be 1-8 and MCIS25-W49 to be 1-8 (Remember to do this for all 4 I7 indices).

The top of the file should look like this:
```
[Header],
FileFormatVersion,2
RunName,ADER_MCIS_ATAC_09-2025
InstrumentPlatform,NovaSeqXSeries
IndexOrientation,Forward
AnalysisLocation,Local

[Reads]
Read1Cycles,151
Read2Cycles,151
Index1Cycles,10
Index2Cycles,24

[Sequencing_Settings]
LibraryPrepKits,10xMultiomeATAC

[BCLConvert_Settings]
CreateFastqForIndexReads,1
TrimUMI,0
OverrideCycles,Y151;I8N2;U24;Y151
FastqCompressionFormat,gzip

[BCLConvert_Data]
Lane,Sample_ID,Index,Index2
1,ADER24-F022-KYC-LN-01-DEFND-ATAC-235F32LT4,AATTGAAC,na
2,ADER24-F022-KYC-LN-01-DEFND-ATAC-235F32LT4,AATTGAAC,na
```
### 3.2.2 GEX
Complete the steps in in `section 3.1`  and save the final sample sheet as "bcl-convert_sample_sheet_gex.csv".

**Things to note:**
1) For GEX, the second read (i5) in our case is reported as reverse complement, so the first 14 bases for i5 should be ignored as N. 
2) 10X recommend following standard readlength for R2 is 90 basepairs [link](https://kb.10xgenomics.com/hc/en-us/articles/360016221712-Can-I-sequence-longer-than-91-98bp-on-Read-2-for-Single-Cell-3-and-5-Gene-Expression-libraries). However, for our sequencing run, even the last cycle in R2 has greater than 92% of read >=Q30. so we can use all the cycles. R1 reads (cell barcode & UMI) longer than 28 bp will be automatically ignored by Cell Ranger. So we only use the first 28 bp to save disk space. 
3) Configure lanes for ADER24-F022 to be 1-2 and MCIS25-W49 to be 1-2.
4) Remove SoftwareVersion under "BCLConvert_Settings".

Make sure the head of settings are the followings:
```json
[Header],
FileFormatVersion,2
RunName,ADER_MCIS_GEX_09-2025
InstrumentPlatform,NovaSeqXSeries
IndexOrientation,Forward
AnalysisLocation,Local

[Reads]
Read1Cycles,151
Read2Cycles,151
Index1Cycles,10
Index2Cycles,24

[Sequencing_Settings]
LibraryPrepKits,10xMultiomeGeneExpression

[BCLConvert_Settings]
TrimUMI,0
OverrideCycles,U28N123;I10;N14I10;Y151
FastqCompressionFormat,gzip
GenerateFastqcMetrics,true

[BCLConvert_Data]
Lane,Sample_ID,Index,Index2
1,ADER24-F022-KYC-LN-01-DEFND-RNA-22WFW3LT4,GAGCAAGGGC,ATTGACTTGG
2,ADER24-F022-KYC-LN-01-DEFND-RNA-22WFW3LT4,GAGCAAGGGC,ATTGACTTGG
1,ADER24-M052-KYC-LN-01-DEFND-RNA-22WFW3LT4,TGTCCCAACG,TCGATGTCCA
1,ADER24-F032-KYC-LN-01-DEFND-RNA-22WFW3LT4,CACAATCCCA,ATATCCACAA
```

# Step 4. Run bcl-convert on PMACS
The individual script for running the jobs are as follows:
ATAC:
```sh
# This script is for running the bcl convert for ATAC on PMACS
bcl_dir="/home/<user>/ADER24/BCL/Sep2025/ATAC/090825-891-XB-fcA-ATAC_8_0_1-mismatch-predem.log+_ds.f853b5f2c7b24390a33c237fdb912235"
out_dir="/home/<user>/ADER24/Fastq/ATAC"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_09/bcl-convert_sample_sheet_atac.csv"
mkdir -p $out_dir

# Add bcl-convert to PATH
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force
```

GEX:
```sh
bcl_dir="/home/<user>/ADER24/BCL/Sep2025/RNA/CopyComplete.txt+_ds.d8bbb1789c6f415289caaaf15873c4d6/"
out_dir="/home/<user>/ADER24/Fastq/GEX"
sample_sheet="/home/<user>/ADER24/sample_sheets/2025_09/bcl-convert_sample_sheet_gex.csv"
mkdir -p $out_dir

# Add bcl-convert to PATH
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --bcl-input-directory $bcl_dir \
--output-directory $out_dir \
--sample-sheet $sample_sheet \
--force
```

To run the scripts, we have to use a singularity wrapper to execute these scripts. Edit the singularity wrapper for each script.
```sh
bsub -n 5 -M 20000 -Is bash

# modify
script_dir=/project/parkercwlab/gary/scripts/ADER24/bcl_convert
mkdir -p "$script_dir/singularity_scripts"

sed "s|<script_dir>|$script_dir/bcl-convert_GEX_2025_09.sh|g" \
  "$script_dir/singularity_wrapper.sh" > "$script_dir/singularity_scripts/singularity_GEX.sh"  

sed "s|<script_dir>|$script_dir/bcl-convert_ATAC_2025_09.sh|g" \
  "$script_dir/singularity_wrapper.sh" > "$script_dir/singularity_scripts/singularity_ATAC.sh" 
```

Then submit the jobs:
```sh
script_dir=/project/parkercwlab/gary/scripts/ADER24/bcl_convert/singularity_scripts
log_dir=/project/parkercwlab/gary/logs/bclconvert/2025_09_22/
mkdir -p $log_dir
# ATAC
bsub \
-q normal \
-e $log_dir/atac_bcl.log.error \
-o $log_dir/atac_bcl.log.out \
-J atac \
-n 30 \
-M 250000 \
-R "rusage[mem=250000] span[hosts=1]" \
sh $script_dir/singularity_ATAC.sh

# GEX
bsub \
-q normal \
-e $log_dir/gex_bcl.log.error \
-o $log_dir/gex_bcl.log.out \
-J gex \
-n 20 \
-M 200000 \
-R "rusage[mem=200000] span[hosts=1]" \
sh $script_dir/singularity_GEX.sh
```

# Step 5. Organize the Fastq files
We will move the Fastq files into seperate folders for ADER24 and MCIS25.
```R
# bsub -n 5 -M 20000 -Is bash # Request 5 cores and 20GB memory
# module load R/4.3
# R

library(tidyverse)
library(here)
library(fs)

proj_dir_ADER24 <- "/home/<user>/ADER24"
proj_dir_MCIS25 <- "/home/<user>/MCIS25"
orig_dir <- "/home/<user>/ADER24/Fastq"
extra_file_dir <- "/home/<user>/ADER24/Fastq_ADER24_Extrafiles" # First move all extra files to ADER, then copy the extra files to MCIS25

# Find number of samples from sample sheet. Assume each sample has one ATAC and one GEX library.
sample_sheet <- read_csv("/home/<user>/ADER24/sample_sheets/2025_09/atac_2025_09_template_tobasespace_ADER_MCIS.csv")
sample_sheet <- sample_sheet %>%
  mutate(sample_id = str_split(`Sample ID*`, "-", simplify = TRUE) %>%
                     apply(1, function(x) paste(x[1:5], collapse = "-")))
sample_ids <- unique(sample_sheet$sample_id)

# Create a directory for each sample
target_dir <- case_when(
  str_detect(sample_ids, "ADER24") ~ here(proj_dir_ADER24,"Fastq_ADER24", sample_ids),
  str_detect(sample_ids, "MCIS25") ~ here(proj_dir_MCIS25,"Fastq_MCIS25", sample_ids)
)
names(target_dir) <- sample_ids
dir_create(target_dir, recurse = TRUE)

# Create directories for extra files
extrafile_GEX_dir <- here("/home/<user>/ADER24/Fastq_ADER24_Extrafiles/22WFW3LT4")
extrafile_ATAC_dir <- here("/home/<user>/ADER24/Fastq_ADER24_Extrafiles/235F32LT4")
dir_create(extrafile_GEX_dir)
dir_create(extrafile_ATAC_dir)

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
        # For samples
        if(sample != "Extrafiles"){
            new_dir <- target_dir[[sample]]
            new_file <- path(new_dir, path_file(file))
            return(new_file)  
        } else {
        # For extra files (undetermined reads)
            if(str_detect(file, "GEX")){
                new_file <- path(here(extrafile_GEX_dir), path_file(file))
                return(new_file)
            } else if(str_detect(file, "ATAC")){
                new_file <- path(here(extrafile_ATAC_dir), path_file(file))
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

2. Copy log and reports into Fastq_ADER24_Extrafiles or Fastq_MCIS25_Extrafiles
```sh
# First we copy everything to ADER24 first (where undetermined read fastqs are)
cp -r /home/<user>/ADER24/Fastq/ATAC/Reports /home/<user>/ADER24/Fastq_ADER24_Extrafiles/235F32LT4
cp -r /home/<user>/ADER24/Fastq/ATAC/Logs /home/<user>/ADER24/Fastq_ADER24_Extrafiles/235F32LT4
cp -r /home/<user>/ADER24/Fastq/GEX/Reports /home/<user>/ADER24/Fastq_ADER24_Extrafiles/22WFW3LT4
cp -r /home/<user>/ADER24/Fastq/GEX/Logs /home/<user>/ADER24/Fastq_ADER24_Extrafiles/22WFW3LT4

# Then we copy all the extra files to MCIS25 for project completeness. 
mkdir -p /home/<user>/MCIS25/Fastq_MCIS25_Extrafiles
cp -r /home/<user>/ADER24/Fastq_ADER24_Extrafiles/* /home/<user>/MCIS25/Fastq_MCIS25_Extrafiles
```

3. (Optional) Move both fastq files and extrafiles for MCIS25 into shared folder
```sh
# In PMACS command line: bsub -n 8 -M 30000 -Is bash
# Directories
target_folder=/project/parkercwlab/MCIS25
fastq_folder=/home/<user>/MCIS25/Fastq_MCIS25
extrafile_folder=/home/<user>/MCIS25/Fastq_MCIS25_Extrafiles

# Move fastq files and extra files to shared folder. This may take a while
mkdir -p $target_folder
rsync -av --info=progress2 $fastq_folder "$target_folder"/
rsync -av --info=progress2 $extrafile_folder "$target_folder"/
```


# Appendix
## A1. Transfer files for local storage
After downloading the data onto PMACS, we can transfer the data to our local NAS storage using `rsync`. 
```sh
# For BCL files
top_dir=<user>@<hpc-login-node>:/home/<user>/ADER24/BCL/Sep2025/
destination_path=/mnt/y/ADER24/BCL/Sep2025/
mkdir -p $destination_path
rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 $top_dir/ $destination_path/

# For Fastq files
top_dir=<user>@<hpc-login-node>:/home/<user>/ADER24/Fastq_ADER24/
destination_path=/mnt/y/ADER24/Fastq_ADER24/
mkdir -p $destination_path
rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 $top_dir/ $destination_path/

# For Fastq extra files
top_dir=<user>@<hpc-login-node>:/home/<user>/ADER24/Fastq_ADER24_Extrafiles/
destination_path=/mnt/y/ADER24/Fastq_ADER24_Extrafiles/
mkdir -p $destination_path
rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 $top_dir/ $destination_path/
```