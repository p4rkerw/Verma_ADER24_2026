# Intro
The markdown file contains documentation for running cellranger-arc for RAID25.

# References
- Instructions on how to run cellranger-arc: [link](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/specifying-input-fastq-count)

# Step 1. Install cellranger-arc
```sh
# Download cellranger-arc v2.1.0
cd /home/<user>/tools/cellranger-arc
wget -O cellranger-arc-2.1.0.tar.gz "https://cf.10xgenomics.com/releases/cell-arc/cellranger-arc-2.1.0.tar.gz?Expires=1775287880&Key-Pair-Id=APKAI7S6A5RYOXBWRPDA&Signature=ogcuQdm2MvSp-T5LLHQDTljB0MGgZt4tmc4ZiDh3-OVacsn~AR9kG4x5aEC3EIPlGmMLR7zwxAflx2UdUJctMKlkYtOtPlu-~K8NziRbR0coadkE~-20yUFf41VuYdNhLVlXGckBngc9g1YvOdG-pgWJJqjAKkmcfVzuhgv0pcn-mfg9gcVwvWkX8fgCgIIY4ttP6icJPoGxTygYbPPUjJH2XKOUwcpgqZwCtFuGGSrr91wIfq-~jAyFxG0BQsw0rwq~63qL7IlIQVClfLCue~iN78k8TM6nKTT6gcUqJQqkO8PnsdUQAOsrUfWFnyP39ZZjtnDy9cEB5eFlw2kksg__"

# Install cellranger-arc
tar -xzvf cellranger-arc-2.1.0.tar.gz

# Add the following to .bashrc:
export export PATH="~/tools/cellranger-arc/cellranger-arc-2.1.0:$PATH"
```

# Step 2. Create cellranger-arc compatible GRCr8 reference
This part is described in "make_rat_ref.sh". We have already generated the reference and uploaded to wilson lab shared folder.

# Step 3. Generate libraries.csv

An example can look like:
```
fastqs,sample,library_type
flowcell_1,Sample-GA-A1,Chromatin Accessibility
flowcell_2,Sample-GA-A1,Chromatin Accessibility
/home/jdoe/runs/HNGEXSQXXX/outs/fastq_path,example,Gene Expression
/home/jdoe/runs/HNATACSQXX/outs/fastq_path,example,Chromatin Accessibility
```
- The `fastqs` column contains the path to the **directory** containing the demuxed fastq files. For multiple sets of fastq files, just add an additional role and use the same `library_type` value.
- `sample` is the sample_name asigned as `Sample_ID` in the demultiplexing step. Specifically,
    - `[Sample Name]_S1_L00[Lane Number]_[Read Type]_001.fastq.gz` is the format of the fastq file names from bcl-convert. Here, the `sample` value would be `fastq_sample_name` in our library_meta.
- The `library type` is restricted to be either `Gene Expression` or `Chromatin Accessibility`.

```R
# bsub -n 5 -M 10000 -Is bash
# module load R/4.3
# R

library(dplyr)
library(here)
library(stringr)
library(readxl)
library(fs)

dat_dir <- here("/home/<user>/RAID25/") 
libcsv_dir <- here(dat_dir,"cellranger_arc","library_csv")
dir_create(libcsv_dir)

# Directory for outputting the fastq files
fastq_dir <- here(dat_dir, "Fastq")

# Read metadata
df <- read_excel(here(dat_dir,"RAID25_sample_ID_library_meta.xlsx"))

# For each multiome library, generate a library_[sample ID].csv file
lapply(unique(df$sample_id), function(samp_id){
    # ATAC libraries for the sample
    atac <- df %>%
        filter(sample_id == samp_id, modality == "ATAC") %>%
        mutate(fastqs = here(fastq_dir, "ATAC")) %>%
        select(fastqs, sample = fastq_sample_name, library_type = modality) %>%
        mutate(library_type = "Chromatin Accessibility")
    # RNA libraries for the sample
    rna <- df %>%
        filter(sample_id == samp_id, modality == "RNA") %>%
        mutate(fastqs = here(fastq_dir, "GEX")) %>%
        select(fastqs, sample = fastq_sample_name, library_type = modality) %>%
        mutate(library_type = "Gene Expression")
    # Combine and write to csv
    libcsv <- bind_rows(atac, rna)
    write.csv(libcsv, here(libcsv_dir, paste0("library_", samp_id, ".csv")), row.names = FALSE)
})
```

# Step 4. Run cellranger-arc count
For each library, we submit a job. The individual cellranger-arc command looks like:
```sh
sample_id=<sample_id>

cellranger-arc=/home/<user>/tools/cellranger-arc/cellranger-arc-2.1.0/cellranger-arc
reference=/home/<user>/wilson_lab/reference/GRCr8/GRCr8_mt_cellrangerarc
lib_csv=/home/<user>/RAID25/cellranger_arc/library_csv/library_${sample_id}.csv
output_dir=/home/<user>/RAID25/cellranger_arc

cd ${output_dir}

${cellranger-arc} count \
    --id=${sample_id} \
    --reference=${reference} \
    --libraries=${lib_csv} \
    --create-bam=true
```

By default, cellranger-arc will use all the cores available on your system to execute pipeline stages. You can specify a different number of cores to use with the `--localcores` option; for example, `--localcores=16` will limit cellranger-arc to using up to sixteen cores at once. Similarly, `--localmem` will restrict the amount of memory (in GB) used by cellranger-arc. **Here we do not specify these parameters in the command, but we will specify them in the job submission script.**


We use R to supply the parameters and submit the jobs:
```R
# bsub -n 5 -M 10000 -Is bash
# module load R/4.3
# R 

library(dplyr)
library(here)
library(readxl)
library(fs)

dat_dir <- here("/home/<user>/RAID25/") 
script_dir <- here("/home/<user>/scripts/RAID25/cellranger_arc")
log_dir <- here(dat_dir, "logs/cellranger-arc")
dir_create(log_dir)

# Read metadata
df <- read_excel(here(dat_dir,"RAID25_sample_ID_library_meta.xlsx"))

# memory and cores:
num_cores <- 16
mem <- 200000 # in Mb

# Read template script
template <- readLines(here(script_dir, "cellranger-arc_count.sh"))

# For each sample, generate a script and submit a job
dir_create(here(script_dir, "count"))

lapply(unique(df$sample_id), function(samp_id){
    # Generate script content by replacing the placeholder with actual sample ID
    script_content <- str_replace_all(template, "<sample_id>", samp_id)

    # write the script to a file
    script_path <- here(script_dir, "count", paste0("cellranger_arc_count_", samp_id,".sh"))
    writeLines(script_content, script_path)

    # log directory for the sample
    sample_log_dir <- here(log_dir, samp_id)
    dir_create(sample_log_dir)

    # submit the job
    bsub_args <- c(
    "-q",  "normal",
    "-e",  shQuote(here(sample_log_dir, "log.error")),
    "-o",  shQuote(here(sample_log_dir, "log.output")),
    "-J",  shQuote(str_split_i(samp_id,"-",2)),
    "-n",  num_cores,
    "-M",  sprintf("%.0f", mem),
    #"-R",  shQuote("rusage[mem=200000] span[hosts=1]"),
    "-R",  shQuote(paste0("rusage[mem=", sprintf("%.0f", mem), "] span[hosts=1]")),
    "sh",  shQuote(script_path) # submit the wrapper script
    )
    res <- system2("bsub", args = bsub_args, stdout = TRUE, stderr = TRUE)
    cat(res, sep = "\n")
})
```
    
# Step 5. cellranger-arc aggr
Follow the instructions by [10X](https://www.10xgenomics.com/support/software/cell-ranger-arc/latest/analysis/running-pipelines/aggregating-multiple-gem-wells-aggr)

## 5.1 Generate a CSV file for aggregation
4 columns are needed: `library_id`,`atac_fragments`,`per_barcode_metrics`,`gex_molecule_info`.

```R
# bsub -n 5 -M 10000 -Is bash
# module load R/4.3
# R

library(tidyverse)
library(fs)
library(here)
library(readxl)

dat_dir <- here("/home/<user>/RAID25/")
individual_dir <- here(dat_dir, "cellranger_arc")

aggr_dir <- here(dat_dir,"cellranger_arc_aggr")
dir_create(aggr_dir)

# Read metadata
df <- read_excel(here(dat_dir,"RAID25_sample_ID_library_meta.xlsx"))

lib_df <- df %>%
    distinct(sample_id) %>%
    mutate(
            atac_fragments = here(individual_dir, sample_id, "outs/atac_fragments.tsv.gz"),
            per_barcode_metrics = here(individual_dir, sample_id, "outs/per_barcode_metrics.csv"),
            gex_molecule_info = here(individual_dir, sample_id, "outs/gex_molecule_info.h5")) %>%
    rename(library_id = sample_id)

write_csv(lib_df, here(aggr_dir, "library_aggregation.csv"))
```

## 5.2 Run cellranger-arc aggr
The script is below:
```sh
aggr_dir=/home/<user>/RAID25/cellranger_arc_aggr/
reference=/home/<user>/wilson_lab/reference/GRCr8/GRCr8_mt_cellrangerarc

cd $aggr_dir

cellranger-arc aggr \
    --id=RAID25_cellranger_arc_aggr \
    --reference=$reference \
    --csv=$aggr_dir/library_aggregation.csv \
    --normalize=none \
    --localcores=20 \
    --localmem=256
```

To submit the job:
```sh
log_dir=/home/<user>/RAID25/logs/cellranger-arc/aggr
mkdir -p $log_dir

bsub -q normal -J aggr -n 20 -M 200000 \
    -R "rusage[mem=200000] span[hosts=1]" \
    -e $log_dir/log.error \
    -o $log_dir/log.output \
    "sh /home/<user>/scripts/RAID25/cellranger_arc/cellranger-arc_aggr.sh"
```

## 5.3 (Optional) Check website UI for the run
```sh
# At local command line:
ssh -N -L 8888:node169:33097 <user>@<hpc-login-node>

# Then open the serving UI provided by cellranger, for example: 
# http://localhost:8888/?auth=NYmNPzIO-oaPNCRHCvacXjSIIry-1JTG0HhOBvWvUKo

```

# Step 6. Transfer cellranger-arc result to NAS
```sh
# For individual cellranger-arc results
# Transfer everything other than SC_ATAC_GEX_COUNTER_CS, which contains the intermediate files.
from_dir='<user>@<hpc-login-node>:/home/<user>/RAID25/cellranger_arc/'
destination_path='/home/<user>/y/RAID25/cellranger_arc'
mkdir -p "$destination_path"

rsync -rlv --no-owner --no-group --no-perms --no-times --info=progress2 \
  --exclude='**/SC_ATAC_GEX_COUNTER_CS/' \
  --exclude='**/SC_ATAC_GEX_COUNTER_CS/**' \
  "$from_dir" "$destination_path/"


# For the aggregated result
# Transfer everything other than SC_ATAC_GEX_AGGREGATOR_CS, which contains the intermediate files.
from_dir='<user>@<hpc-login-node>:/home/<user>/RAID25/cellranger_arc_aggr/'
destination_path='/home/<user>/y/RAID25/cellranger_arc_aggr'
mkdir -p "$destination_path"

rsync -rlv --no-owner --no-group --no-perms --no-times --progress \
  --exclude='**/SC_ATAC_GEX_AGGREGATOR_CS/' \
  --exclude='**/SC_ATAC_GEX_AGGREGATOR_CS/**' \
  "$from_dir" "$destination_path/"
```