---
date: 04/03/2026
---
# Intro
This file contains commands to run bcl convert on PMACS. The Fastq files contain 6 rats from RAID25 sutdy, consisting of 2 lanes for ATAC and 1 lane for GEX. The detail of folder name, lane and flowcell information are as follows:

- flowcell 23MC7JLT4 
    - 032226-891-XB-fcA lane8:     ATAC
- flowcell 23MC5TLT4
    - 032226-891-XB-fcB lane1:     ATAC
    - 032226-891-XB-fcB lane2:     GEX


---

# Step 1. Transfer bcl files to PMACS
This part was completed by FileZilla.

# Step 2. Install bcl convert
Here we download the newest version of bcl-convert (v4.4.6 Oracle 8). To run this version of bcl-convert, we need to use singularity as glibc verson on PMACS is very old.

## 2.1. Download bcl convert
```sh
bsub -n 8 -M 20000 -Is bash

# Install the file. Follow 10X guide on installing the file: https://kb.10xgenomics.com/hc/en-us/articles/360001618231-How-to-troubleshoot-installing-bcl2fastq-or-bcl-convert.
rpm2cpio ~/tools/bcl-convert/bcl-convert-4.4.6/bcl-convert-4.4.6-2.el8.x86_64.rpm | cpio -idmv

# An installed version is found here:
~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin

# Add this line to .bashrc and reopen a session. bcl-convert should be available in commandline. Or we should run this with singularity shell.
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

# Pull singularity image
cd ~/images
singularity pull docker://gcc:14.3.0-trixie
singularity shell gcc_14.3.0-trixie.sif
export PATH="~/tools/bcl-convert/bcl-convert-4.4.6/usr/bin:$PATH"

bcl-convert --version
```

# Step 3. Create sample sheets for bcl convert
In this step, we will first create a raw sample sheet to upload to Basespace, following the [10x genomics suggestions](https://kb.10xgenomics.com/hc/en-us/articles/23337421472781-How-to-setup-a-10x-Genomics-sample-sheet-in-Illumina-s-BaseSpace-for-demultiplexing). Then, use Basespace to generate a sample sheet for Bcl-Convert. 

## 3.1 Create a local sample sheet to upload to Basespace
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

3) Run the script "generate_sample_sheet_BaseSpace_ADER24.R" and we can get the sample sheets to upload onto BaseSpace. 

4) Follow [10x genomics suggestions](https://kb.10xgenomics.com/hc/en-us/articles/23337421472781-How-to-setup-a-10x-Genomics-sample-sheet-in-Illumina-s-BaseSpace-for-demultiplexing) and upload the sample sheets to Basespace to get final sample sheets. Note the following
    - Read Lengths: R1|I1|I2|R2 = 151|10|24|151

## 3.2 Export final sample sheets from BaseSpace
### 3.2.1 ATAC
Complete step 3.1 and save the final sample sheet as "bcl-convert_sample_sheet_atac1.csv" and "bcl-convert_sample_sheet_atac2.csv". For ATAC, according to this guide: https://kb.10xgenomics.com/hc/en-us/articles/360028141971-Can-I-change-the-sequencing-read-length-of-R1N-and-R2N ,10X i5 and i7 in ATAC are read in forward directions. 

**Things to note:**
1) Double-check **OverrideCycles** under "BCLConvert_Settings" that we put the last two bases in index 1 as N; use Y151 for both R1 and R2.
2) Remove SoftwareVersion under "BCLConvert_Settings".

The top of the atac_1 should look like this:
```json
[Header],
FileFormatVersion,2
RunName,ATAC1_RAID25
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
GenerateFastqcMetrics,true

[BCLConvert_Data]
Lane,Sample_ID,Index,Index2
8,RAID25-A01-KYC-LN-01-multiome-ATAC-23MC7JLT4,AACGGTCA,na
8,RAID25-A01-KYC-LN-01-multiome-ATAC-23MC7JLT4,CCGAACTC,na
```

### 3.2.2 GEX
Complete the steps in in `section 3.1`  and save the final sample sheet as "bcl-convert_sample_sheet_gex.csv".

**Things to note:**
1) For GEX, the second read (i5) in our case is reported as reverse complement, so the first 14 bases for i5 should be ignored as N. 
2) 10X recommend following standard readlength for R2 is 90 basepairs [link](https://kb.10xgenomics.com/hc/en-us/articles/360016221712-Can-I-sequence-longer-than-91-98bp-on-Read-2-for-Single-Cell-3-and-5-Gene-Expression-libraries). However, for our sequencing run, even the last cycle in R2 has greater than 92% of read >=Q30. so we can use all the cycles. R1 reads (cell barcode & UMI) longer than 28 bp will be automatically ignored by Cell Ranger. So we only use the first 28 bp to save disk space. 
3) Remove SoftwareVersion under "BCLConvert_Settings".

Make sure the top of settings are the followings:
```json
[Header],
FileFormatVersion,2
RunName,GEX_RAID25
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
8,RAID25-F06-KYC-LN-01-multiome-RNA-23MC7JLT4,CCCACCACAA,ACCTCCGCTT
8,RAID25-L12-KYC-LN-01-multiome-RNA-23MC7JLT4,CGGCTGGATG,TGATAAGCAC
```

# Step 4. Run bcl-convert on PMACS
The individual script for running the jobs are as follows:

ATAC: (remember to change the bcl_dir and sample_sheet according to the lane and flowcell information)
```sh
# This script is for running the bcl convert for ATAC on PMACS
bcl_dir=""
out_dir="/home/<user>/RAID25/Fastq/ATAC"
sample_sheet=""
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
bcl_dir="/home/<user>/RAID25/BCL/bcl_deliver_24182-12_032226-891-XB-fcB_L1-2/"
out_dir="/home/<user>/RAID25/Fastq/GEX"
sample_sheet="/home/<user>/RAID25/sample_sheets/bcl-convert_sample_sheet_gex.csv"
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
script_dir=/home/<user>/scripts/RAID25/bcl_convert/
mkdir -p "$script_dir/singularity_scripts"

# Modify ATAC1 script:
sed "s|<script_dir>|$script_dir/bcl-convert_ATAC1_2026_03.sh|g" \
  "$script_dir/singularity_wrapper.sh" > "$script_dir/singularity_scripts/singularity_ATAC1.sh" 

# Modify ATAC2 script:
sed "s|<script_dir>|$script_dir/bcl-convert_ATAC2_2026_03.sh|g" \
  "$script_dir/singularity_wrapper.sh" > "$script_dir/singularity_scripts/singularity_ATAC2.sh" 

# Modify GEX script:
sed "s|<script_dir>|$script_dir/bcl-convert_GEX_2026_03.sh|g" \
  "$script_dir/singularity_wrapper.sh" > "$script_dir/singularity_scripts/singularity_GEX.sh"  
```

Then submit the jobs:
```sh
script_dir=/home/<user>/scripts/RAID25/bcl_convert/singularity_scripts
log_dir=/home/<user>/RAID25/logs/bclconvert/2026_04_03/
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
sh $script_dir/singularity_ATAC1.sh

bsub \
-q normal \
-e $log_dir/atac_bcl.log.error \
-o $log_dir/atac_bcl.log.out \
-J atac \
-n 30 \
-M 250000 \
-R "rusage[mem=250000] span[hosts=1]" \
sh $script_dir/singularity_ATAC2.sh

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