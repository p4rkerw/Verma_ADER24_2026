# Introduction
ADER24 long read data were barcoded with IsoSeq-primers in one batch (3 SMRT cells, 4 samples per cell). The Kinnex library was generated with Kinnex full-length RNA kit. All samples on one flowcell were annealed with the same Kinnex terminal adapter (bcM0001-bM0004).

The ADER24 rats used for long-read sequencing were subjected to 0.25% adenine diet for 4 months or 0.5% adenine diet for 2 months to induce CKD. They arrived in age 10 to 12 weeks, had 1 week quarantine and started adenine diet. By the time of sacrifice, they were around 18 to 20 weeks old (2 month 0.5% adenine) or 26~28 weeks old (4 month 0.25% adenine). The control rats were from RAGE24 study (16 weeks and 30 weeks).

## File formats
- The bam/fastq files have prefixes in format `RAGE24_<rat_id>_<tissue>_longread_<SMRT_cellbarcode>`. For example,
`ADER24_F071_KYC-RL_longread_EA216488`. 
    - The reason for having SMRT cell barcode is to distinguish samples that were sequenced multiple times on different SMRT cells/runs. For rat Q17, we generated two long-read libraries and sequenced twice from KYC-LN. For rat H08, the same long read library was sequenced on two different SMRT cells.
- The final files/sample names should have prefixes in format `ADER24_<rat_id>_<tissue>_longread`. At this stage, different runs are aggregated together.
## Resources
- Example Kinnex full-length RNA data sets
    - [Kinnex full-length RNA data sets](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/)
        - [BrainUHRR project folder](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/DATA-Revio-IDT-BrainUHRR/)
        - [Example Revio run summary pdf](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/DATA-Revio-IDT-BrainUHRR/SL-CCS-KinnexBulkIDTbrain.pdf)
    - [Application note of Kinnex full-length RNA](https://www.pacb.com/wp-content/uploads/Application-note-Kinnex-full-length-RNA-kit-for-isoform-sequencing.pdf) This application note contains a summary for the datasets above. 
- [SMRT Link user guide](https://www.pacb.com/wp-content/uploads/SMRT-Link-v25.2-user-guide.pdf)
- [SMRT Link Kinnex full-length RNA troubleshooting guide](https://www.pacb.com/wp-content/uploads/SMRT-Link-Kinnex-full-length-RNA-troubleshooting-guide.pdf)
    - This one contains filtering criterion and example isoform classifications. 
- [Kinnex workflow](https://pacbio.cn/wp-content/uploads/Technical-overview-Kinnex-kits-for-single-cell-RNA-full-length-RNA-and-16S-rRNA-sequencing.pdf)
    - To understand the Kinnex workflow, it is useful to read the original [MAS-Seq](https://www.nature.com/articles/s41587-023-01815-7) paper (later named Kinnex) 
    - [Single-cell version of Kinnex workflow](https://pacbio.cn/wp-content/uploads/Technical-overview-MAS-Seq-library-preparation-using-MAS-Seq-for-10x-Single-Cell-3-kit.pdf)
- [Kinnex mutiplexing strcuture and primers](https://www.pacb.com/multiplexing/)
- [PacBio BAM format specification](https://pacbiofileformats.readthedocs.io/en/11.0/BAM.html)
    - This one includes explanation of BAM header tags

## Kinnex Full-length RNA Mechanism
Below is a good illustration of what Kinnex library structure is

![alt text](kinnex_bulkRNA_structure.png)

There are 3 kinds of adapter:
- The <span style="color:blue">blue</span> barcode (BC) is the barcode of Kinnex terminal adapter (bcM0001-bcM0004).
- The <span style="color:pink">pink</span> barcode is the IsoSeq primer barcode (bc01-bc12).
- The different color "A", "B", "C", ..."Q" are kinnex (MAS-Seq) adapters. 

The skera segmentation is based on A, B, C, ... Q. 

The 8 adapter primer sequences are (Q is the last one):
```
>A
AGCTTACTTGTGAAGAT
>B
ACTTGTAAGCTGTCTAT
>C
ACTCTGTCAGGTCCGAT
>D
ACCTCCTCCTCCAGAAT
>E
AACCGGACACACTTAGT
>F
AGAGTCCAATTCGCAGT
>G
AATCAAGGCTTAACGGT
>H
ATGTTGAATCCTAGCGT
>Q
AGTAGCTGTGTGCA
```
Another illustration is from the application note:
![alt text](Kinnex_workflow.png)
Again, note the MAS-Seq adapters are fixed.

## General processing steps
1. Generate circular consensus reads (CCS) from subreads: as we know, the PacBio's read unit (ZMW) reads a circular multiple times. We have to generate a consensus read from these subreads. **This step is done on the machine.**
2. Demultiplex Kinnex terminal adapter barcodes (bcM0001-bcM0004): this is done with lima. Admera did not remove barcode from ADER24 raw data (double-check what the company provides!). Usually, this step is done on the machine.
3. Use Skera to segment the reads with MAS-Seq adapters. For Kinnex full-length RNA, the adapter version is v3 (up to 07/2025). **This step is done on the machine usually.**
4. Use lima to demultiplex IsoSeq primer barcodes into individual full-length read (bam or fastq) for each sample.
5. Downstream analysis.

Note: we can confirm these steps by downloading example data from [Kinnex full-length RNA data sets](https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/) and use ```samtools view -H <bam_file>``` to check the BAM header tags.
# Workflow
## 1. Prerequisites
### 1.1 Set up environment
#### Option 1. Singularity (recommended)
Within local, we can build a docker container, and then on PMACS, we need to download the singularity image.
```sh
mkdir -p ~/images
singularity pull -F --dir ~/images docker://<dockerhub-user>/isoseq:1.0.6 # Use <dockerhub-user>/isoseq:1.0.8 for isoquant v3.13.1
# For running singularity in shell, we need to initialize it
# bsub -n 10 -M 100000 -Is bash
# singularity shell ~/images/isoseq_1.0.6.sif
# eval "$(micromamba shell hook --shell bash)"
```

In case R has version issues on PMACS, we can run R in singularity.
```sh
singularity pull -F --dir ~/images docker://rocker/tidyverse:4.6
```
#### Option 2. Run conda/micromamba 
This is the lazy way to run the pipeline. In the following script, however, we will run everything with singularity.
```sh
bsub -Is bash

micromamba create -n isoseq_all
micromamba install -n isoseq_all -c bioconda isoseq lima pbtk pbmm2 pbpigeon
micromamba install -n isoseq_all -c conda-forge -c bioconda python=3.8 isoquant
```
need --overwrite-biosample-names with --bisample-csv together

### 1.2 Define directories and download reference primers
```sh
project_dir=/home/<user>/ADER24/long_read
output_dir=$project_dir/isoseq
data_dir=$project_dir/data
mkdir -p $output_dir

script_dir=/home/<user>/scripts/ADER24/long_read/isoseq

ref_dir=$project_dir/reference
mkdir -p $ref_dir

cd $ref_dir
# Download isoseq primer
wget https://downloads.pacbcloud.com/public/dataset/Kinnex-full-length-RNA/REF-primers/IsoSeq_v2_primers_12.fasta
# the MAS-Seq adapter primer sequences are provided by PacBio technical support

# Download Kinnex barcoded adapter indexes (bcM0001-bcM0004)
wget https://www.pacb.com/wp-content/uploads/Kinnex_barcoded_adapter_indexes.fasta_.zip
unzip Kinnex_barcoded_adapter_indexes.fasta_.zip
```

### 1.3 Prepare reference genome and gtf
The starting gtf and genome are the ones we prepared for cell ranger. Refer to **make_rat_ref.sh** from RAGE24 study. To make those compatible with pigeon, refer to ["How to create a pigeon‐compatible annotation GTF"](https://isoseq.how/classification/pigeon-annotation.html).
```sh
bsub -n 10 -M 80000 -Is bash
module load R/4.3
R
```

```R
library(here)
library(fs)
library(tidyverse)
BiocManager::install("plyranges") # May be prompted to use a personal R library
library(plyranges)
library(future.apply)

plan(multicore, workers = 10) 
options(future.globals.maxSize = 80000 * 1024^2) #For 80 Gb RAM. 

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
ref_dir <- here(project_dir, "reference")
dir_create(here(ref_dir, "pigeon"))

# We modify from the gtf file we used for RAGE24 single-cell data
gtf_raw <- rtracklayer::import(here(ref_dir, "cellranger_filtered_GCF_036323735.1_GRCr8_mt.gtf"))

# We first adjust the gtf format by appending one field and transcript ID format:
gtf <- gtf_raw %>%
  plyranges::mutate(gene_name = gene) %>%
  plyranges::mutate(transcript_id = ifelse(transcript_id == "", yes = NA, no = transcript_id))

#### 1. Edit the genes without a gene entry ####
# All the genes need to have a gene entry.
genes <- unique(gtf$gene_id)

genes_with_gene_type <- plyranges::filter(gtf, type == "gene") %>% as.data.frame() %>% pull(gene_id)

genes_without_gene_type <- genes[!genes %in% genes_with_gene_type]

# Loop through all the genes, if there is no gene name entry, manually create one.
mod_gene_ls<-future_lapply(genes_without_gene_type, function(g){
  g.gr <- plyranges::filter(gtf, gene_id == g)
  biotype <- ifelse(length(unique(g.gr$transcript_biotype))>1,
                    yes = paste0(unique(g.gr$transcript_biotype),collapse = "_"),
                    no = unique(g.gr$transcript_biotype))
  g.entry.gr <- plyranges::filter(g.gr, type == "transcript")
  g.entry.gr <- g.entry.gr[1]%>%
  mutate(
    start = min(start(g.gr)),
    end = max(end(g.gr)),
        type = "gene",
         transcript_id = NA,
         gbkey = "Gene",
         gene_biotype = biotype,
         transcript_biotype = NA)
  final.gr <- append(g.entry.gr, g.gr)
})

# Append the dataframe
mod_gene_GR <- do.call(c, mod_gene_ls)

# Remove the previous entries
gtf2 <- plyranges::filter(gtf, !gene_id %in% genes_without_gene_type)
gtf2 <- c(gtf2, mod_gene_GR) %>%
  plyranges::arrange(seqnames, gene_id)

#### 2. Remove the space in gene_id and gene_name ####
gtf2$gene_id <- gsub(pattern = " ", replacement = "", gtf2$gene_id)
gtf2$gene_name <- gsub(pattern = " ", replacement = "", gtf2$gene_name)

# Export gtf file
rtracklayer::export(gtf2, here(ref_dir, "pigeon",
                              "pigeon_GRCr8_mt.gtf"), format = "gff2")
```
Then we run pigeon prepare to generate pigeon-compatible gtf. There cannot be a '.' in the file names. We will copy the reference genome to the pigeon folder. This step will generate a file ending in sorted.gtf
```sh
ref_dir=/home/<user>/ADER24/long_read/reference
# We copy the fasta file into a different folder, as there cannot be "." in the file name
cp $ref_dir/GCF_036323735.1_GRCr8_mt.fna $ref_dir/pigeon/GRCr8_mt.fa

# Run singularity image
singularity shell ~/images/isoseq_1.0.6.sif
eval "$(micromamba shell hook --shell bash)"
micromamba activate isoseq_all

ref_dir=/home/<user>/ADER24/long_read/reference
pigeon prepare $ref_dir/pigeon/pigeon_GRCr8_mt.gtf \
    $ref_dir/pigeon/GRCr8_mt.fa \
    --log-level INFO
```

## 2. Iso-seq Pipeline
### 2.1 Remove Kinnex terminal adapter barcodes with lima (bcM0001-bcM0004)
In the following codes, we use two scripts to call utilities (segmentation, refinements, etc.) and singularity, respectively.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
# Load required libraries
library(tidyverse)
library(fs)
library(here)
library(readxl)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
data_dir <- here(project_dir,"data")
ccs_dir <- here(data_dir,"0-CCS")

dir_create(ccs_dir)

# Number of threads
num_threads <- 20

# Read metadata
meta <- read_excel(here(project_dir,"meta","meta_ADER24_longread_01_26_2026.xlsx"))

# Build a lookup tables for SMRT cells and long-read libraries
files_df <- tibble(
  ccs_file = dir_ls(path = ccs_dir, glob = "*.bam", type = "file"),
  ccs_file_name = path_file(ccs_file)
) %>%
  mutate(
    pool = str_extract(ccs_file_name, "Pool\\d+")
  )

# edit filenames and directories
meta <- meta %>%
    left_join(files_df, by = c("Pool" = "pool")) %>%
    mutate(
    Kinnex_demux_file = here(ccs_dir, paste0("kinnex_demux_",SMRT_cell_barcode,".bam")))

smrt_cell_info <- meta %>%
    distinct(SMRT_cell_barcode, ccs_file,Kinnex_demux_file)

# Read template scripts
step1_template <- readLines(here(script_dir, "step1_remove_Kinnex.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step1_dir <- here(script_dir,"step1_remove_Kinnex")
dir_create(step1_dir)

# For each SMRT cell, generate step1 segment read script and singularity wrapper script.
for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    # For step_1 script
    s1_script_dir_i <- here(step1_dir, paste0("step1_remove_Kinnex_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    step1_i <- step1_template %>% 
    gsub("<input_bam>", smrt_cell_info_i$ccs_file, ., fixed = TRUE) %>%
    gsub("<output_bam>", smrt_cell_info_i$Kinnex_demux_file, ., fixed = TRUE) %>%
    gsub("<num_threads>", as.character(num_threads), ., fixed = TRUE)
    writeLines(step1_i, s1_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step1_dir, paste0("singularity_wrapper_step1_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    wrapper_i <- wrapper_template %>%
        str_replace(
            "<script_dir>", s1_script_dir_i
        )
    writeLines(wrapper_i, wrapper_dir_i)
}

# For each SMRT cell, submit the a job
log_dir <- here(project_dir, "logs", "step1_remove_Kinnex")
dir_create(log_dir)


for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    wrapper_dir_i <- here(step1_dir, paste0("singularity_wrapper_step1_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("step1_remove_Kinnex_", smrt_cell_info_i$SMRT_cell_barcode,".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("step1_remove_Kinnex_", smrt_cell_info_i$SMRT_cell_barcode,".log.output"))),
    "-J",  shQuote(smrt_cell_info_i$SMRT_cell_barcode),
    "-n",  num_threads,
    "-M",  "70000", #70GB
    "-R",  shQuote("rusage[mem=70000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}

# Update the metadata with file directory information
meta_updated <- meta %>%
    mutate(Kinnex_demux_filename = path_file(Kinnex_demux_file))

write_csv(meta_updated, here(project_dir, "meta","meta_ADER24_longread_post_step1_file_info.csv"))
```
Based on the demux results, we can tell which SMRT cell used which Kinnex terminal adapter barcode. We update
the original metadata file.
table:
| SMRT_cell_barcode | Kinnex_terminal_adapter_barcode |
|-------------------|-------------------------------|
| EA259424          | bcM0002                       |
| EA259461          | bcM0003                       |
| EA281482          | bcM0003                       |

#### 2.1.1 QC the lima primer removal results 
Take a look at the `kinnex_demux_<SMRT_cell_barcode>.lima.summary` file. The main thing to check is the proportion of **reads above all thresholds**. This number will be normally >95%. Another file to examine is `kinnex_demux_<SMRT_cell_barcode>.lima.count`, which contains the number of counts for each barcode. In our case, one barcode should take predominantly all the reads.

Below is a code to analyze the summary files.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```

```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")

# Read metadata
meta <- read_csv(here(project_dir, "meta", "meta_ADER24_longread_post_step1_file_info.csv"))
meta_raw <- readxl::read_excel(here(project_dir, "meta", "meta_ADER24_longread_01_26_2026.xlsx")) 

# Update metadata with Kinnex terminal adapter barcode info
meta <- meta %>%
    left_join(
        meta_raw %>%
        distinct(SMRT_cell_barcode, kinnex_adapter),
        by = "SMRT_cell_barcode"
    )
write_csv(meta, here(project_dir, "meta","meta_ADER24_longread_post_step1_2_file_info.csv"))

# Analyze lima summary files
# lima information for each SMRT cell
lima_info_df <- meta %>%
    distinct(SMRT_cell_barcode, kinnex_adapter) %>%
    mutate(
        lima_summary_file = here(data_dir,"0-CCS", 
            paste0("kinnex_demux_", SMRT_cell_barcode, ".lima.summary"))
    )

# Loop through each SMRT cell and read the lima summary file
lima_summary_df <- lapply(1:nrow(lima_info_df), function(i) {
    smrt_cell_info_i <- lima_info_df[i,]
    SMRT_cell <- smrt_cell_info_i$SMRT_cell_barcode
    lima_summary_file <- smrt_cell_info_i$lima_summary_file
    lines <- read_lines(lima_summary_file, n_max = 3)
    df <- tibble(line = lines) %>%
        separate_wider_delim(line, delim = ":", 
                    names = c("metric","value")) %>%
        mutate(
            metric = str_squish(metric),
            metric = case_when(
                str_detect(metric, "input") ~ "reads_input",
                str_detect(metric, "above") ~ "reads_pass",
                str_detect(metric, "below") ~ "reads_fail",
                .default = metric
            ),
            value = as.numeric(str_extract(value, "^\\s*\\d+")),
            SMRT_cell_barcode = SMRT_cell
            )
}) %>%
    bind_rows() %>%
    pivot_wider(
        id_cols = SMRT_cell_barcode,
        names_from = metric,
        values_from = value
    ) %>%
    mutate(
        percent_pass = reads_pass / reads_input * 100
        )

# Save the lima summary dataframe
write_csv(lima_summary_df, here(data_dir,"QC","1_lima_summary.csv"))
```
| SMRT_cell_barcode | reads_input | reads_pass | reads_fail |      percent_pass |
| ----------------- | ----------: | ---------: | ---------: | ----------------: |
| EA259424          |     8675787 |    8558064 |     117723 | 98.643 |
| EA259461          |     9283040 |    9179461 |     103579 | 98.884 |
| EA281482          |     9306855 |    9221185 |      85670 | 99.079 |

### 2.2 Segment reads with Skera
In this code, we have a wrapper script to run singularity and another script to run skera segmentation. 
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
We configure the library and submit jobs.
```R
# Load required libraries
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
data_dir <- here(project_dir,"data")
ccs_dir <- here(data_dir,"0-CCS")
sread_dir <- here(data_dir, "1-Sreads")

dir_create(sread_dir)

# Number of threads
num_threads <- 20

# Read metadata from previous step
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step1_2_file_info.csv"))

# Edit filenames. For the kinnex-adapter removed ccs files, lima automatically add the adapter name to its end. For example, `kinnex_demux_EA259424.bam` becomes `kinnex_demux_EA281482.bcM0003--bcM0003.bam`. 
meta2 <- meta %>%
    mutate(
        Kinnex_demux_file_bc = str_replace(Kinnex_demux_file, ".bam", paste0(".",kinnex_adapter,"--",kinnex_adapter,".bam")),
        sread_file_prefix = here(sread_dir, paste0("segmented_", SMRT_cell_barcode))
    )

# Distinct the and keep one row per SMRT cell
smrt_cell_info <- meta2 %>%
    distinct(SMRT_cell_barcode, Kinnex_demux_file_bc, sread_file_prefix)

# Read template scripts
step2_template <- readLines(here(script_dir, "step2_segment_read.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step2_dir <- here(script_dir,"step2_segment_read")
dir_create(step2_dir)

# For each SMRT cell, generate step2 segment read script and singularity wrapper script.
for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    # For step_2 segmentation script
    s2_script_dir_i <- here(step2_dir, paste0("step2_segment_read_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    step2_i <- step2_template %>% 
    gsub("<input_bam>", smrt_cell_info_i$Kinnex_demux_file_bc, ., fixed = TRUE) %>%
    gsub("<output_bam>", paste0(smrt_cell_info_i$sread_file_prefix,".bam"), ., fixed = TRUE) %>%
    gsub("<num_threads>", as.character(num_threads), ., fixed = TRUE)
    writeLines(step2_i, s2_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step2_dir, paste0("singularity_wrapper_step2_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    wrapper_i <- wrapper_template %>%
        str_replace(
            "<script_dir>", s2_script_dir_i
        )
    writeLines(wrapper_i, wrapper_dir_i)
}   

# For each SMRT cell, submit the a job
log_dir <- here(project_dir, "logs", "step2_segment_read")
dir_create(log_dir)

for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    wrapper_dir_i <- here(step2_dir, paste0("singularity_wrapper_step2_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("step2_segment_read_", smrt_cell_info_i$SMRT_cell_barcode,".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("step2_segment_read_", smrt_cell_info_i$SMRT_cell_barcode,".log.output"))),
    "-J",  shQuote(smrt_cell_info_i$SMRT_cell_barcode),
    "-n",  num_threads,
    "-M",  "70000", #70GB
    "-R",  shQuote("rusage[mem=70000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}

# Update the metadata with file directory information
meta_updated <- meta2 %>%
    mutate(
    sread_file = paste0(sread_file_prefix,".bam"),
    Kinnex_demux_filename_new = path_file(Kinnex_demux_file_bc),
    sread_filename = path_file(sread_file)
    )

write_csv(meta_updated, here(project_dir, "meta","meta_ADER24_longread_post_step2_file_info.csv"))
```
#### 2.2.1 QC the skera segmentation results 
According to the [Kinnex full-length RNA troubleshooting guide](https://www.pacb.com/wp-content/uploads/SMRT-Link-Kinnex-full-length-RNA-troubleshooting-guide.pdf), we can check the segmentation summary file for each SMRT cell. The summary file is named `*.summary.csv` and contains information about the number of reads, segments, and other metrics. A normal range is provided below:
| Metric                             | Explanation                                  | Typical value                                            |
|------------------------------------|----------------------------------------------|----------------------------------------------------------|
| Reads                              | Number of HiFi reads                         | Depends on sequencing yield                              |
| S‑reads                            | Number of segmented reads                    | Depends on HiFi read yield and concatenation success     |
| Mean Length of S‑reads             | Mean read length of S‑reads                  | Depends on sample type, but typically ~1.5–2 kb          |
| Percent of Reads with Full Arrays  | Percent of HiFi reads with full MAS arrays   | 85–90 %                                                  |
| Mean Array Size                    | Concatenation factor                         | ~7.xx                                                    |

```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```

```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")
qc_dir <- here(data_dir, "QC")
dir_create(qc_dir)

# Read metadata
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step2_file_info.csv"))

smrt_cell_info <- meta %>%
    distinct(SMRT_cell_barcode, sread_file, sread_filename) %>%
    mutate(
        summary_file = here(path_dir(sread_file),
            paste0(path_ext_remove(sread_filename),".summary.csv"))
    )

# Read the summary files
summary_list <- lapply(1:nrow(smrt_cell_info), function(smrt_cell){
    summary_file <- smrt_cell_info$summary_file[smrt_cell]
    summary_df <- read_csv(summary_file, col_names= c("metric", "value"))
})

names(summary_list) <- smrt_cell_info$SMRT_cell_barcode

# Bind dataframes and pivot wider
summary_df <- bind_rows(
  lapply(names(summary_list), function(id) {
    summary_list[[id]] %>% 
      mutate(smrt_cell_id = id)
  })
) %>%
  select(smrt_cell_id, metric, value) %>%
  pivot_wider(
    id_cols   = smrt_cell_id,
    names_from = metric,
    values_from = value
  )

# Save the summary dataframe
write_csv(summary_df, here(qc_dir, "2_segment_summary.csv"))
```
Below is the result:
| smrt_cell_id | Input Reads | Segmented Reads (S-Reads) | Mean Length of S-Reads | Percentage of Reads with Full Array | Mean Array Size (Concatenation Factor) |
|---|---:|---:|---:|---:|---:|
| EA259424 | 8557829 | 65191761 | 2132 | 92.1494 | 7.61779 |
| EA259461 | 9179331 | 69278889 | 1822 | 91.2199 | 7.54727 |
| EA281482 | 9221096 | 71420927 | 1665 | 94.3528 | 7.74538 |

### 2.3 Demultiplex IsoSeq samples with lima
To run lima, we need a CSV listing each biosample name and its barcode pair. Because each SMRT cell requires its own file for correct assignment, we need one CSV per cell. And this still does not allow us to assign the file names. In this step we’ll simply use a single and common IsoSeq primer file for all samples.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
data_dir <- here(project_dir,"data")
sread_dir <- here(data_dir, "1-Sreads")
fl_raw_dir <- here(data_dir, "2-FL_raw")

dir_create(fl_raw_dir)

# Number of threads
num_threads <- 20

# Read metadata from previous step
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step2_file_info.csv"))

# Read template scripts
step3_template <- readLines(here(script_dir,"step3_lima_demux.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step3_dir <- here(script_dir,"step3_lima_demux")
dir_create(step3_dir)

# For each SMRT cell, generate step3 lima demux script and singularity wrapper script.
smrt_cell_info <- meta %>%
    distinct(SMRT_cell_barcode, sread_file) %>%
    mutate(
        # The "raw_file_handle" is the first part of the demultiplexed file name. The other part will be "IsoSeqX_bcxx_5p--IsoSeqX_3p.bam" at the end of the file. xx wil be automatically identified by lima. For example,
        # fl_EA216477.IsoSeqX_bc06_5p--IsoSeqX_3p.bam"
        fl_raw_file_handle = here(fl_raw_dir, SMRT_cell_barcode,paste0("fl_raw_", SMRT_cell_barcode,".bam"))
        )

for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    # Create the output directory for this SMRT cell
    dir_create(here(fl_raw_dir,
    smrt_cell_info_i$SMRT_cell_barcode))

    # For step_3 lima demux script
    s3_script_dir_i <- here(step3_dir, paste0("step3_lima_demux_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    step3_i <- step3_template %>% 
        gsub("<input_bam>", smrt_cell_info_i$sread_file, ., fixed = TRUE) %>%
        gsub("<output_bam>", smrt_cell_info_i$fl_raw_file_handle, ., fixed = TRUE) %>%
        gsub("<num_threads>", as.character(num_threads), ., fixed = TRUE)
    writeLines(step3_i, s3_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step3_dir, paste0("singularity_wrapper_step3_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))
    wrapper_i <- wrapper_template %>%
        str_replace(
            "<script_dir>", s3_script_dir_i
        )
    writeLines(wrapper_i, wrapper_dir_i)
}

# For each SMRT cell, submit the a job
log_dir <- here(project_dir, "logs", "step3_lima_demux")
dir_create(log_dir)

for(i in 1:nrow(smrt_cell_info)) {
    smrt_cell_info_i <- smrt_cell_info[i,]
    wrapper_dir_i <- here(step3_dir, paste0("singularity_wrapper_step3_", smrt_cell_info_i$SMRT_cell_barcode,".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("step3_lima_demux_", smrt_cell_info_i$SMRT_cell_barcode,".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("step3_lima_demux_", smrt_cell_info_i$SMRT_cell_barcode,".log.output"))),
    "-J",  shQuote(smrt_cell_info_i$SMRT_cell_barcode),
    "-n",  num_threads,
    "-M",  "70000", #70GB
    "-R",  shQuote("rusage[mem=70000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}

# Update the metadata with file directory information
meta_updated <- meta %>%
    left_join(smrt_cell_info) %>%
    mutate(
        fl_raw_file_prefix = str_remove(fl_raw_file_handle, ".bam$"),
        fl_raw_file = paste0(fl_raw_file_prefix,".IsoSeqX_",isoseq_cDNA_barcode,"_5p--IsoSeqX_3p.bam")
        )
file_exists(meta_updated$fl_raw_file) # check if file exists

write_csv(meta_updated, here(project_dir, "meta","meta_ADER24_longread_post_step3_file_info.csv"))
```

#### 2.3.1 QC the lima demultiplexing results
Take a look at the <SMRT_cell_barcode>.lima.summary file. The main thing to check is the proportion of **reads above all thresholds**. This number will be normally >95%. For example, for the EA216488 SMRT cell from RAGE24 study, we have:
```
Reads input                    : 67353004
Reads above all thresholds (A) : 65235992
Reads below any threshold  (B) : 2117012
```
This means that 65235992 reads are above all thresholds, which is 96.9% of the total reads.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")
qc_dir <- here(data_dir, "QC")

# Read metadata 
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step3_file_info.csv"))

# Lima information for each SMRT cell
lima_info_df <- meta %>%
    na.omit() %>%
    distinct(SMRT_cell_barcode, fl_raw_file_prefix) %>%
    mutate(
        lima_summary_file = here(path_dir(fl_raw_file_prefix), 
            paste0(path_ext_remove(path_file(fl_raw_file_prefix)), ".lima.summary"))
    )

# Check if lima summary files exist
file_exists(lima_info_df$lima_summary_file)

# Loop through each SMRT cell and read the lima summary file
lima_summary_df <- lapply(1:nrow(lima_info_df), function(i) {
    smrt_cell_info_i <- lima_info_df[i,]
    SMRT_cell <- smrt_cell_info_i$SMRT_cell_barcode
    lima_summary_file <- smrt_cell_info_i$lima_summary_file
    lines <- read_lines(lima_summary_file, n_max = 3)
    df <- tibble(line = lines) %>%
        separate_wider_delim(line, delim = ":", 
                    names = c("metric","value")) %>%
        mutate(
            metric = str_squish(metric),
            metric = case_when(
                str_detect(metric, "input") ~ "reads_input",
                str_detect(metric, "above") ~ "reads_pass",
                str_detect(metric, "below") ~ "reads_fail",
                .default = metric
            ),
            value = as.numeric(str_squish(value)),
            SMRT_cell_barcode = SMRT_cell
            )
}) %>%
    bind_rows() %>%
    pivot_wider(
        id_cols = SMRT_cell_barcode,
        names_from = metric,
        values_from = value
    ) %>%
    mutate(
        percent_pass = reads_pass / reads_input * 100
        )

# Save the lima summary dataframe
write_csv(lima_summary_df, here(qc_dir, "3_lima_demux_summary.csv"))
```
The result is as follows. The percentage of reads above all thresholds is >95% for all three SMRT cells, which indicates a good demultiplexing result.

| SMRT_cell_barcode | reads_input | reads_pass | reads_fail | percent_pass |
|---|---:|---:|---:|---:|
| EA259424 | 65191761 | 63057305 | 2134456 | 96.73 |
| EA259461 | 69278889 | 67378610 | 1900279 | 97.26 |
| EA281482 | 71420927 | 69773308 | 1647619 | 97.69 |

### 2.4 Correct biosample names
In this step, we will re-identity the samples in terms of their filename and biosample tag ("SM") in the bam header. This is useful for the IsoSeq pipeline, which relies on the SM tag to assign reads to samples.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
data_dir <- here(project_dir,"data")
fl_raw_dir <- here(data_dir, "2-FL_raw")
fl_dir <- here(data_dir, "2-FL")
fl_header_dir <- here(fl_raw_dir, "new_headers") # store the new header files
dir_create(fl_dir)
dir_create(fl_header_dir)

# Number of threads 
num_threads <- 20

# Read metadata
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step3_file_info.csv"))

# Add the correct demultiplexed file names
meta_updated <- meta %>%
    mutate(
        fl_filename = paste0("fl_", sample_prefix, "_", SMRT_cell_barcode,".bam"),
        fl_file = here(fl_dir, fl_filename),
        header_file = here(fl_header_dir, 
            paste0("header_", sample_prefix,"_", SMRT_cell_barcode,".sam"))
    )

# Read template scripts
step4_template <- readLines(here(script_dir, "step4_re_ID.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step4_dir <- here(script_dir,"step4_re_ID")
dir_create(step4_dir)

# For each cDNA library (demuxed file), generate step4 re-ID script and singularity wrapper script.
for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]

    # For step_4 re-ID script
    s4_script_dir_i <- here(step4_dir, paste0("step4_re_ID_", str_remove(meta_i$fl_filename, ".bam"),".sh"))
    step4_i <- step4_template %>%
        gsub("<input_bam>", meta_i$fl_raw_file, ., fixed = TRUE) %>%
        gsub("<output_bam>", meta_i$fl_file, ., fixed = TRUE) %>%
        gsub("<new_header>", meta_i$header_file, ., fixed = TRUE) %>%
        gsub("<num_threads>", as.character(num_threads), ., fixed = TRUE) %>%
        gsub("<sample_id>", meta_i$sample_prefix, ., fixed = TRUE)
    writeLines(step4_i, s4_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step4_dir, paste0("singularity_wrapper_step4_", str_remove(meta_i$fl_filename, ".bam"),".sh"))
    wrapper_i <- wrapper_template %>%
        str_replace("<script_dir>", s4_script_dir_i)
    writeLines(wrapper_i, wrapper_dir_i)
}

# For each cDNA library (demuxed file), submit a job
log_dir <- here(project_dir, "logs", "step4_re_ID")
dir_create(log_dir)

for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]
    wrapper_dir_i <- here(step4_dir, paste0("singularity_wrapper_step4_", str_remove(meta_i$fl_filename, ".bam"),".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("step4_re_ID_", str_remove(meta_i$fl_filename, ".bam"),".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("step4_re_ID_", str_remove(meta_i$fl_filename, ".bam"),".log.output"))),
    "-J",  shQuote(meta_i$rat_id),
    "-n",  num_threads,
    "-M",  "50000", #50GB
    "-R",  shQuote("rusage[mem=50000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}

# Save updated metadata
write_csv(meta_updated, here(project_dir, "meta","meta_ADER24_longread_post_step4_file_info.csv"))
```

### 2.5 Refine--remove concatemers (and) poly-A tails
For IsoSeq, we will remove both concatemers and poly-A tails. For IsoQuant, we will only remove concatemers, as IsoQuant expect poly-A tails to be present in the reads--the author says in the github "for more reliable transcript model construction do not trim polyA tails".

When we add `--require-polyA`, isoseq refine will filter out reads that do not have a poly-A tail; for reads with poly-A tails, it will trim the poly-A tails. The length of poly-A tail is set by `--min-polyA-length`, whose default is 20. We use this output for IsoSeq. 

When we omit `--require-polyA`, isoseq refine will not filter out reads that do not have a poly-A tail. It will still try to identify reads with poly-A tails though. We use this output for IsoQuant. Ideally, we should also filter for poly-A tail containing reads without trimming the poly-A tails, but this is not allowed in current isoseq refine. 

```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
data_dir <- here(project_dir,"data")
fl_dir <- here(data_dir, "2-FL")
flnc_dir <- here(data_dir, "3-FLNC")
flnc_polyA_dir <- here(data_dir, "3-FLNC_polyA") # reads containing poly-A tails

dir_create(flnc_dir)
dir_create(flnc_polyA_dir)

# Number of threads
num_threads <- 20

# Read metadata
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step4_file_info.csv"))

# Add the flnc file names and flnc_polyA file names
meta_updated <- meta %>%
    mutate(
        flnc_filename = paste0("flnc_", sample_prefix, "_", SMRT_cell_barcode,".bam"),
        flnc_file = here(flnc_dir, flnc_filename),
        flnc_polyA_filename = paste0("flnc_polyA_", sample_prefix, "_", SMRT_cell_barcode,".bam"),
        flnc_polyA_file = here(flnc_polyA_dir, flnc_polyA_filename)
    )

# Read template scripts
step5_template <- readLines(here(script_dir, "step5_refine.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step5_dir <- here(script_dir,"step5_refine")
dir_create(step5_dir)

# For each cDNA library (demuxed file), generate step5 refine script and singularity wrapper script.
for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]

    # For step_5 refine script
    s5_script_dir_i <- here(step5_dir, paste0("step5_refine_", str_remove(meta_i$fl_filename, ".bam"),".sh"))
    step5_i <- step5_template %>%
        gsub("<input_bam>", meta_i$fl_file, ., fixed = TRUE) %>%
        gsub("<flnc_bam>", meta_i$flnc_file, ., fixed = TRUE) %>%
        gsub("<flnc_polyA_bam>", meta_i$flnc_polyA_file, ., fixed = TRUE) %>%
        gsub("<num_threads>", as.character(num_threads), ., fixed = TRUE)
    writeLines(step5_i, s5_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step5_dir, paste0("singularity_wrapper_step5_", str_remove(meta_i$fl_filename, ".bam"),".sh"))
    wrapper_i <- wrapper_template %>%
        str_replace("<script_dir>", s5_script_dir_i)
    writeLines(wrapper_i, wrapper_dir_i)
}

# For each cDNA library (demuxed file), submit a job
log_dir <- here(project_dir, "logs", "step5_refine")
dir_create(log_dir)

for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]
    wrapper_dir_i <- here(step5_dir, paste0("singularity_wrapper_step5_", str_remove(meta_i$fl_filename, ".bam"),".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("step5_refine_", str_remove(meta_i$fl_filename, ".bam"),".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("step5_refine_", str_remove(meta_i$fl_filename, ".bam"),".log.output"))),
    "-J",  shQuote(meta_i$rat_id),
    "-n",  num_threads,
    "-M",  "50000", #50GB
    "-R",  shQuote("rusage[mem=50000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}

# Save updated metadata
write_csv(meta_updated, here(project_dir, "meta","meta_ADER24_longread_post_step5_file_info.csv"))
```
### 2.5.1 QC summary of the refine step
(to be added)

## 3. IsoQuant Pipeline
We can use the full-length non-concatemer reads containing poly-A tail (flnc-polyA) from IsoSeq step 3 to quantify the transcripts. The reason we do not use the flnc (polyA-trimmed) is that "IsoQuant expect reads to contain polyA tails. For more reliable transcript model construction do not trim polyA tails." See the [IsoQuant documentation](https://ablab.github.io/IsoQuant/data.html).

### A few notes on IsoQuant
- For different pacbio presets, and fl_data, see this [github issue](https://github.com/ablab/IsoQuant/issues/226). In this issue, `fl_pacbio requires known transcripts to be covered by FSM reads to be reported.` where `fl_pacbio` is equal to `--datatype pacbio` plus `fl_data`.
- For quantification inconsistency between transcript_counts and discovered_transcript_counts, see this [github issue](https://github.com/ablab/IsoQuant/issues/248). In RAGE24 case, the DCLK1-S transcript was found in reference based counts but not in the discovered counts. This is likely the result of `fl_data` option, which only counts FSM for known transcripts.
- For model construction and read to isoform matching strategy, see this [github issue](https://github.com/ablab/IsoQuant/issues/299). Since after the first run, we did not find Dclk1-L isoform after transcript discovery stage (but in the reference quantification stage we can clearly see some reads mapping uniquely with full-splice-match to Dclk1-L). This is likely an issue of conservative transcript model construction.
### 3.1 Convert non-concatemer reads to fastq files
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.5
R
```
```R
library(tidyverse)
library(fs)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
isoquant_script_dir <- here(script_dir, "isoquant")

flnc_polyA_dir <- here(data_dir, "3-FLNC_polyA")
fastq_dir <- here(data_dir, "3-FLNC_polyA_fastq")
dir_create(fastq_dir)

# Read metadata
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step5_file_info.csv"))

# Number of threads
num_threads <- 15

# Add the fastq file names
meta_updated <- meta %>%
    mutate(
        flnc_polyA_file_prefix = str_replace(str_remove(flnc_polyA_file, ".bam$"), "3-FLNC_polyA", "3-FLNC_polyA_fastq")
        )

# Read template scripts
step1_template <- readLines(here(isoquant_script_dir, "isoquant_step1_bam2fastq.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step1_dir <- here(isoquant_script_dir,"step1_bam2fastq")
dir_create(step1_dir)

# Modify isoquant step 1 script for each cDNA library
for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]
    # For step_1 script
    s1_script_dir_i <- here(step1_dir, paste0("isoquant_step1_bam2fastq_", meta_i$sample_prefix,"_", meta_i$SMRT_cell_barcode,".sh"))
    step1_i <- step1_template %>% 
        gsub("<input_bam>", meta_i$flnc_polyA_file, ., fixed = TRUE) %>%
        gsub("<output_prefix>", meta_i$flnc_polyA_file_prefix, ., fixed = TRUE) %>%
        gsub("<num_threads>", num_threads, ., fixed = TRUE)
    writeLines(step1_i, s1_script_dir_i)

    # For singularity wrapper script
    wrapper_dir_i <- here(step1_dir, paste0("singularity_wrapper_isoquant_step1_bam2fastq_", meta_i$sample_prefix,"_", meta_i$SMRT_cell_barcode,".sh"))
    wrapper_i <- wrapper_template %>%
        gsub("<script_dir>", s1_script_dir_i, ., fixed = TRUE) 
    writeLines(wrapper_i, wrapper_dir_i)
}

# For each cDNA library, submit a job
log_dir <- here(project_dir, "logs", "isoquant_step1_bam2fastq")
dir_create(log_dir)

for(i in 1:nrow(meta_updated)) {
    meta_i <- meta_updated[i,]
    wrapper_dir_i <- here(step1_dir, paste0("singularity_wrapper_isoquant_step1_bam2fastq_", meta_i$sample_prefix,"_", meta_i$SMRT_cell_barcode,".sh"))

    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(log_dir, paste0("isoquant_step1_bam2fastq_", meta_i$sample_prefix,"_", meta_i$SMRT_cell_barcode,".log.error"))),
    "-o",  shQuote(here(log_dir, paste0("isoquant_step1_bam2fastq_", meta_i$sample_prefix,"_", meta_i$SMRT_cell_barcode,".log.output"))),
    "-J",  shQuote(paste0(meta_i$sample_prefix)),
    "-n",  num_threads,
    "-M",  "40000", #40GB
    "-R",  shQuote("rusage[mem=40000] span[hosts=1]"),
    "sh",  shQuote(wrapper_dir_i) # submit the wrapper script
    )
    cat("Running:\n bsub ", paste(bsub_args, collapse = " "), "\n\n")
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)

    # print LSF's reply
    cat(res, sep = "\n")
}
```

### 3.2 Run IsoQuant
For running the IsoQuant, we use "--transcript_quantification with_ambiguous" option, which counts transcripts as fractions when they are ambiguous. This could take into accounts of DCLK1-S. Also, we have to include RAGE24 samples in the same run as a reference. 

See `isoquant_step2_runIsoquant.sh` and  `isoquant_step2_runIsoquant_sensitive.sh`--we ran IsoQuant twice with two sets of settings. 
1. In their default setting, we were able to uncover Dclk1 S, DCL and novel isoform, which were later validated by qPCR and long-range PCR. However, Dclk1-L was filtered out as IsoQuant tends to be conservative and high-precision. 
2. In the sensitive setting, we allowed some room for error for IsoQuant to recover Dclk1-L, whose presence was validated by western-blot and long-range PCR.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
# or using singularity
# singularity shell ~/images/tidyverse_4.6.sif
# install.packages("here")
```
```R
library(jsonlite)
library(fs)
library(tidyverse)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
isoquant_script_dir <- here(script_dir, "isoquant")
# use sensitive transcript contruction and read-mapping strategy
isoquant_output_dir <- here(data_dir, "IsoQuant-sensitive")

ref_dir <- here(project_dir, "reference", "pigeon")
dir_create(isoquant_output_dir)

# Number of threads
num_threads <- 20

# Read metadata
meta <- read_csv(here(project_dir, "meta","meta_ADER24_longread_post_step5_file_info.csv"))
meta_RAGE <- read_csv(here(project_dir, "meta","meta_RAGE24_longread_post_step3_file_info.csv"))

meta_updated <- meta %>%
    mutate(
        flnc_polyA_fastq_file = str_replace(str_replace(flnc_polyA_file, ".bam", ".fastq.gz"), "3-FLNC_polyA", "3-FLNC_polyA_fastq")
        )
meta_RAGE_updated <- meta_RAGE %>%
    mutate(
        flnc_polyA_fastq_file = str_replace(str_replace(str_replace(flnc_polyA_file, ".bam", ".fastq.gz"), "3-FLNC_polyA", "3-FLNC_polyA_fastq"), "RAGE_longread", "ADER24/long_read")
    )

# Generate the config file
fastq_files <- c(meta_updated$flnc_polyA_fastq_file, meta_RAGE_updated$flnc_polyA_fastq_file)
sample_ids <- c(meta_updated$sample_prefix, meta_RAGE_updated$sample_prefix)

yaml_list <- list(
    list(`data format` = "fastq"),
    list(
        `name` = "RAGE24_ADER24",
        `long read files` =  fastq_files,
        `labels` =  sample_ids
    )
)

write_json(yaml_list, here(isoquant_output_dir, "config.yaml"), pretty = TRUE, auto_unbox = TRUE)

# Read template scripts--for IsoQuant, use sensitive setting.
step2_template <- readLines(here(isoquant_script_dir, "isoquant_step2_runIsoquant_sensitive.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step2_dir <- here(isoquant_script_dir,"step2_runIsoquant")
dir_create(step2_dir)

# Generate step2 runIsoQuant script 
s2_script_dir <- here(step2_dir, "isoquant_step2_runIsoquant.sh")
step2 <- step2_template %>%
    gsub("<config>", here(isoquant_output_dir, "config.yaml"), .,  fixed = TRUE) %>%
    gsub("<output_dir>", isoquant_output_dir, ., fixed = TRUE) %>%
    gsub("<ref_genome>", here(ref_dir,"GRCr8_mt.fa"), ., fixed = TRUE) %>%
    gsub("<ref_gtf>", here(ref_dir,"pigeon_GRCr8_mt.sorted.gtf"), ., fixed = TRUE) %>%
    gsub("<num_threads>", num_threads, ., fixed = TRUE)
writeLines(step2, s2_script_dir)

# Generate singularity wrapper script
wrapper_dir <- here(step2_dir, "singularity_wrapper_isoquant_step2_runIsoquant.sh")
wrapper <- wrapper_template %>%
    gsub("<script_dir>", s2_script_dir, ., fixed = TRUE)
writeLines(wrapper, wrapper_dir)

# Submit the job
log_dir <- here(project_dir, "logs", "isoquant_step2_runIsoquant")
dir_create(log_dir)

# LSF resources
queue <- "rhel9"
memory_mb <- "420000"

bsub_args <- c(
    "-q", queue,
    "-e", here(log_dir, "isoquant_sensitive_step2.log.error"),
    "-o", here(log_dir, "isoquant_sensitive_step2.log.output"),
    "-J", "run_IsoQ",
    "-n", as.character(num_threads),
    "-M", as.character(memory_mb),
    "-R", shQuote(paste0(
        "span[hosts=1] rusage[mem=", memory_mb, "]"
    )),
    "sh", shQuote(wrapper_dir)
)
res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)
cat(res, sep = "\n") # print LSF's reply

# (optional) In case running the R in singularity container, run below:
# Write an LSF submission script
bsub_script <- here(
    step2_dir,
    "bsub_isoquant_step2_runIsoquant.sh"
)

writeLines(
    c(
        "#!/bin/bash",
        paste("#BSUB -q", queue),
        paste("#BSUB -e", here(log_dir, "isoquant_sensitive_step2.log.error")),
        paste("#BSUB -o", here(log_dir, "isoquant_sensitive_step2.log.output")),
        paste("#BSUB -J", "run_IsoQ"),
        paste("#BSUB -n", num_threads),
        paste("#BSUB -M", memory_mb),
        paste0(
            '#BSUB -R "span[hosts=1] rusage[mem=',
            memory_mb,
            ']"'
        ),
        "",
        paste("sh", shQuote(wrapper_dir))
    ),
    bsub_script
)

cat(
    "\nLSF submission script created:\n",
    bsub_script,
    "\n\nSubmit outside Singularity with:\n",
    "bsub < ", bsub_script, "\n",
    sep = ""
)
# Then submit outside singularity:
# bsub < /home/<user>/scripts/ADER24/long_read/isoseq/isoquant/step2_runIsoquant/bsub_isoquant_step2_runIsoquant.sh
``` 
### 3.2.1 Resume run if failed
In case the job failed due to run time limits, we can resume the run.
```sh
bsub -n 5 -M 10000 -Is bash
module load R/4.3
R
```
```R
library(fs)
library(tidyverse)
library(here)

# Directories
project_dir <- "/home/<user>/ADER24/long_read"
data_dir <- here(project_dir,"data")
script_dir <- "/home/<user>/scripts/ADER24/long_read/isoseq"
isoquant_script_dir <- here(script_dir, "isoquant")
isoquant_output_dir <- here(data_dir, "IsoQuant")

# Number of threads
num_threads <- 30

# Read template scripts
step2_resume_template <- readLines(here(isoquant_script_dir, "isoquant_step2_runIsoquant_resume.sh"))
wrapper_template <- readLines(here(script_dir, "singularity_wrapper.sh"))

# Directory for depositing the scripts
step2_resume_dir <- here(isoquant_script_dir,"step2_runIsoquant_resume")
dir_create(step2_resume_dir)

# Generate step2 resume script
s2_resume_script_dir <- here(step2_resume_dir, "isoquant_step2_runIsoquant_resume.sh")
step2_resume <- step2_resume_template %>%
    gsub("<output_dir>", isoquant_output_dir, ., fixed = TRUE) %>%
    gsub("<num_threads>", num_threads, ., fixed = TRUE)
writeLines(step2_resume, s2_resume_script_dir)

# Generate singularity wrapper script
wrapper_dir <- here(step2_resume_dir, "singularity_wrapper_isoquant_step2_runIsoquant_resume.sh")
wrapper <- wrapper_template %>%
    gsub("<script_dir>", s2_resume_script_dir, ., fixed = TRUE)
writeLines(wrapper, wrapper_dir)

# Submit the job
log_dir <- here(project_dir, "logs", "isoquant_step2_runIsoquant_resume")
dir_create(log_dir) 

bsub_args <- c(
    "-q",  "denovo", # Run on denovo queue, which allows > 500 GB memory and >64 CPUs.
    "-e",  shQuote(here(log_dir, "isoquant_step2_resume.log.error")),
    "-o",  shQuote(here(log_dir, "isoquant_step2_resume.log.output")),
    "-J",  "resume",
    # "-n",  num_threads, # The number of threads are disabled for now.
    #"-M",  "500000", #500GB
    #"-R",  shQuote("rusage[mem=700000] span[hosts=1]"),
    #"-R", shQuote("rusage[mem=500000]"),
    "sh",  shQuote(wrapper_dir) # submit the wrapper script
)
res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)
cat(res, sep = "\n") # print LSF's reply
```
### 3.2.2 Run IsoQuant without singularity
Run below script directly when denovo queue is not accepting singularity. The script was saved as `isoquant_step2_runIsoquant2.sh` and can be submitted as `bsub < isoquant_step2_runIsoquant2.sh`.
```sh
#!/bin/bash
#BSUB -q denovo
#BSUB -J run_IsoQ2
#BSUB -o /home/<user>/ADER24/long_read/logs/isoquant_step2_runIsoquant/isoquant_sensitive2.%J.out
#BSUB -e /home/<user>/ADER24/long_read/logs/isoquant_step2_runIsoquant/isoquant_sensitive2.%J.err

set -euo pipefail

# Specified without fl_data (as 5' end may be degraded) and a transcript
# counting strategy to include ambiguous reads by splitting between features
# with equal weights (e.g. when a read is assigned to 2 features
# simultaneously, each feature gets 0.5 counts).
#
# Also specified model_construction_strategy and read-to-isoform
# matching_strategy to be more sensitive.
#
# Note that this script invokes IsoQuant with "isoquant" instead of
# "isoquant.py".

# Inputs and output
config=/home/<user>/ADER24/long_read/data/IsoQuant-sensitive/config.yaml
ref_genome=/home/<user>/ADER24/long_read/reference/pigeon/GRCr8_mt.fa
ref_gtf=/home/<user>/ADER24/long_read/reference/pigeon/pigeon_GRCr8_mt.sorted.gtf
output_dir=/home/<user>/ADER24/long_read/data/IsoQuant-sensitive2
num_threads=80

# Activate the IsoQuant Micromamba environment
export MAMBA_EXE=/home/<user>/.local/bin/micromamba
export MAMBA_ROOT_PREFIX=/home/<user>/micromamba

eval "$("$MAMBA_EXE" shell hook --shell bash)"
micromamba activate IsoQuant

echo "Execution host: $(hostname)"
echo "IsoQuant executable: $(command -v isoquant)"

mkdir -p "$output_dir"
cd "$output_dir"

isoquant \
    -d pacbio_ccs \
    --yaml "$config" \
    --reference "$ref_genome" \
    --genedb "$ref_gtf" \
    --complete_genedb \
    --output "$output_dir" \
    --report_novel_unspliced false \
    --transcript_quantification with_ambiguous \
    --model_construction_strategy sensitive_pacbio \
    --matching_strategy default \
    --count_exons \
    --check_canonical \
    --sqanti_output \
    --threads "$num_threads"
```
PMACS kills the process if it is not finished within 72 hours. so we have to resume with script `isoquant_step2_runIsoquant_sensitive_resume.sh`. Submit it with `bsub < isoquant_step2_runIsoquant_sensitive_resume.sh`
```sh
#!/bin/bash
#BSUB -q denovo
#BSUB -J resume_IsoQ2
#BSUB -o /home/<user>/ADER24/long_read/logs/isoquant_step2_runIsoquant/isoquant_sensitive2_resume.%J.out
#BSUB -e /home/<user>/ADER24/long_read/logs/isoquant_step2_runIsoquant/isoquant_sensitive2_resume.%J.err

set -euo pipefail

output_dir=/home/<user>/ADER24/long_read/data/IsoQuant-sensitive2
num_threads=70

# Activate the IsoQuant Micromamba environment
export MAMBA_EXE=/home/<user>/.local/bin/micromamba
export MAMBA_ROOT_PREFIX=/home/<user>/micromamba

eval "$("$MAMBA_EXE" shell hook --shell bash)"
micromamba activate IsoQuant

echo "Execution host: $(hostname)"
echo "IsoQuant executable: $(command -v isoquant)"

cd "$output_dir"

isoquant \
    --output "$output_dir" \
    --high_memory \
    --threads "$num_threads" \
    --resume
```