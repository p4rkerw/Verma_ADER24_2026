# Intro
This markdown file contains commands to run cellranger with step1_cellranger_atac_count, step1_cellranger_gex_count, step2_cellranger_aggr_gex, as well as commands to transfer the data back and forth between PMACS and local workstation. 

# Make references
Refer to "make_rat_ref.sh" to make rat references.

# Align 10X Data on PMACS with cellranger and cellranger-atac
```sh
# Check total number of fastq.gz files in Fastq_ADER24/ except the ones in Fastq_ADER24/Extrafiles
find /home/<user>/ADER24/Fastq_ADER24/ -path /home/<user>/ADER24/Fastq_ADER24_Extrafiles -prune -o -type f -name "*.fastq.gz" -print | wc -l # total 162 fastq files
```
## 0. Install cellranger and cellranger-atac
### 0.1 cellranger 9.0.1
```sh
# bsub -n 5 -M 10000 -Is bash
mkdir -p ~/tools/cellranger
cd ~/tools/cellranger
wget -O cellranger-9.0.1.tar.gz "https://cf.10xgenomics.com/releases/cell-exp/cellranger-9.0.1.tar.gz?Expires=1758683900&Key-Pair-Id=APKAI7S6A5RYOXBWRPDA&Signature=AiSAJ0wqa158UgYKR4p-LT~dB7L3gSlgs5qV5mm1-c-ZTCI23c6YX216~fHTsyym6dgwBVvJ6EZhkzlcesPXTjej1REDsTwcCtAfio~1hUrmyoD9Nrk22ZXKgrfCM9svJl-y6Phv2bHzRNv2AiyRwp2SCXvkZYrRmtgOzoVkkzJQsM~zMII1pZaT35GQu7dfGHHi7MjSDLnLCZJufgjfFcF8KEmnfQ3~4zZAcA6TF3aMmUCikZnykVznvUHKqPQMnAhYXUz1BPkR9p2iBXss8SstjhhpzGYBbrdzj1lzM8~FD8KFYSZfN-fGeDpQfoQWacVdu~PjHnZvU14YCsVn6A__"

tar -xzvf cellranger-9.0.1.tar.gz
```
### 0.2 cellranger-atac 2.2.0
```sh
# bsub -n 5 -M 10000 -Is bash
mkdir -p ~/tools/cellranger-atac
cd ~/tools/cellranger-atac

wget -O cellranger-atac-2.2.0.tar.gz "https://cf.10xgenomics.com/releases/cell-atac/cellranger-atac-2.2.0.tar.gz?Expires=1758684111&Key-Pair-Id=APKAI7S6A5RYOXBWRPDA&Signature=AMHrxMtOsXqbDbsHFI9vQpoJrlA23Pub6~3KDSVnk9-DDsnMAw4tEiIoShzcIBKbngclhXy0JccPsyzoK6IJkoewTr2XciGsKzjXC2lBzMmTfhZ1gfMau6OFDx~q5pC672prXC6s-IKjAFO5Z-b4GxDGzw1g0xtAPYeo1oxJdgKJIHjdIovXG0cQ2ezoUAbZR7NH~TzoDV85eg6nl~3n~-zZClWiT1rVWqF-ZhnrHUXZLfjU5Yk9OdD4RoyekMgGZnPv0HCEwDN-L9rkQPcTIdmoYoWvwcmCvbmRQFdgTcadY3LOOobaV6A4lQ8VqnECRhdJiJIM9qNe1xT10QJWHQ__"

tar -xzvf cellranger-atac-2.2.0.tar.gz
```

## 1.1 ATAC/LAND
Refer to [10X cellranger-atac recommendation](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/analysis/different-ways-of-running-cell-ranger-atac). By default, cellranger-atac uses all available cores and 90% of available memory. Use ``--localcores`` and ``--localmem`` in scripts to specify resource usage upper bounds.
```sh
# Extract sample id and library id for ATAC libraries
# Need to install csvkit in conda
in2csv ~/ADER24/ADER_sample_ID_library_meta.xlsx \
| tail -n +2 \
| grep 'ATAC' \
| grep '202509' \
| awk 'NF' \
| csvcut -c 4,8 > /home/<user>/ADER24/library_ids_ATAC.txt

# swap sample_id,library id and cellranger_sample_name. The library_ids should be unique in this file.
script_dir=/project/parkercwlab/gary/scripts/ADER24
mkdir -p $script_dir/cellranger/ATAC
log_dir=/project/parkercwlab/gary/logs/cellranger-atac/2025_09_23/
mkdir -p $log_dir

# Process library_id one by one
while IFS=',' read -r sample_id library_id; do
  echo "Processing Sample ID: $sample_id, Library ID: $library_id"

  # Swap in sample_id and library_id in the script
      # Remove the windows line endings \r
  sed -e "s|<sample_id>|$sample_id|g" \
      -e "s|<library_id>|$library_id|g" \
    "$script_dir/cellranger/step1_cellranger_atac_count.sh" \
    | sed 's/\r$//' \
    > "$script_dir/cellranger/ATAC/${library_id}.step1_cellranger_atac_count.sh"

  # Submit batch job with 20 cores and 250GB RAM
  bsub \
  -q normal \
  -e $log_dir/$library_id.log.error \
  -o $log_dir/$library_id.log.out \
  -J $library_id.cellranger-atac \
  -n 20 \
  -M 250000 \
  -R "rusage[mem=250000] span[hosts=1]" \
  sh $script_dir/cellranger/ATAC/${library_id}.step1_cellranger_atac_count.sh
done < /home/<user>/ADER24/library_ids_ATAC.txt
```
### (Optional) ATAC-UI
Optionally, if we wanted to see the serving UI, we can create an SSH tunnel and open the UI on localhost. For example, after seeing the stdout using bpeek, the UI is at:
``http://node212:39096?auth=MUf_yoIrITngCpmM8XH2l5w3m7FivybmxzixOeuZ8tU``

Then, create a tunnel:
```sh
ssh -N -L 8080:node212:39096 <user>@<hpc-login-node>
```
Open the below link in our browser:
```
http://localhost:8080/?auth=MUf_yoIrITngCpmM8XH2l5w3m7FivybmxzixOeuZ8tU
```

## 1.2 GEX
See [cellranger commands](https://www.10xgenomics.com/support/software/cell-ranger/latest/resources/cr-command-line-arguments#count). By default, cellranger uses all available cores and 90% of available memory. Use ``--localcores`` and ``--localmem`` in scripts to specify resource usage upper bounds.

```sh
# Extract sample id and library id for GEX libraries
# Need to install csvkit in conda
in2csv ~/ADER24/ADER_sample_ID_library_meta.xlsx \
| tail -n +2 \
| grep 'RNA' \
| grep '202509' \
| awk 'NF' \
| csvcut -c 4,8 > /home/<user>/ADER24/library_ids_GEX.txt

# swap sample_id,library id and cellranger_sample_name. The library_ids should be unique in this file.
script_dir=/project/parkercwlab/gary/scripts/ADER24
mkdir -p $script_dir/cellranger/GEX
log_dir=/project/parkercwlab/gary/logs/cellranger/2025_09_23/
mkdir -p $log_dir

# Process library_id one by one
while IFS=',' read -r sample_id library_id; do
  echo "Processing Sample ID: $sample_id, Library ID: $library_id"

  # Swap in sample_id and library_id in the script
      # Remove the windows line endings \r
  sed -e "s|<sample_id>|$sample_id|g" \
      -e "s|<library_id>|$library_id|g" \
    "$script_dir/cellranger/step1_cellranger_gex_count.sh" \
    | sed 's/\r$//' \
    > "$script_dir/cellranger/GEX/${library_id}.step1_cellranger_gex_count.sh"

  # Submit batch job with 20 cores and 200GB RAM
  bsub \
  -q normal \
  -e $log_dir/$library_id.log.error \
  -o $log_dir/$library_id.log.out \
  -J $library_id.cellranger-gex \
  -n 20 \
  -M 200000 \
  -R "rusage[mem=200000] span[hosts=1]" \
  sh $script_dir/cellranger/GEX/${library_id}.step1_cellranger_gex_count.sh
done < /home/<user>/ADER24/library_ids_GEX.txt
```
### (Optional) GEX-UI
Optionally, if we wanted to see the serving UI, we can create an SSH tunnel and open the UI on localhost. For example, after seeing the stdout using bpeek, the UI is at:
``http://node180:43003?auth=XK4UBkrkryd4-nEOpkSd0CYRcqlrpBnycAPcnuOnavQ``

Then, create a tunnel in local bash:
```sh
ssh -N -L 8080:node180:43003 <user>@<hpc-login-node>
```
Open the below link in our browser:
```
http://localhost:8080/?auth=XK4UBkrkryd4-nEOpkSd0CYRcqlrpBnycAPcnuOnavQ
```

## 1.3 Check if cellranger and cellranger-atac jobs ran successfully.
### 1.3.1 ATAC portion check
```sh
failed=/home/<user>/ADER24/library_ids_ATAC_failed.txt
>"$failed"
# Check for each library. Gather all failed library in a file.
while IFS=',' read -r sample_id library_id; do
  libdir=/home/<user>/ADER24/cellranger/$library_id
  if [ -d "$libdir/outs" ]; then
    echo "Cellranger pipeline successful for $library_id."
  else
    echo "The 'outs' directory does not exist in $libdir."
    echo "$sample_id $library_id" >> "$failed" #append to a file
  fi
done < /home/<user>/ADER24/library_ids_ATAC.txt

### Rerun the job on failed ones
script_dir=/project/parkercwlab/gary/scripts/ADER24
log_dir=/project/parkercwlab/gary/logs/cellranger-atac/2025_09_23/
mkdir -p $log_dir
while IFS=' ' read -r sample_id library_id; do
  echo "Processing Sample ID: $sample_id, Library ID: $library_id"
  
  # Submit batch job with 20 cores and 300GB RAM
  bsub \
  -q normal \
  -e $log_dir/$library_id.log.error \
  -o $log_dir/$library_id.log.out \
  -J $library_id.cellranger-atac \
  -n 20 \
  -M 300000 \
  -R "rusage[mem=300000] span[hosts=1]" \
  sh $script_dir/cellranger/ATAC/${library_id}.step1_cellranger_atac_count.sh
done < $failed
```

### 1.3.2 GEX portion check
```sh 
failed=/home/<user>/ADER24/library_ids_GEX_failed.txt
>"$failed"
# Check for each library. Gather all failed library in a file.
while IFS=',' read -r sample_id library_id; do
  libdir=/home/<user>/ADER24/cellranger/$library_id
  if [ -d "$libdir/outs" ]; then
    echo "Cellranger pipeline successful for $library_id."
  else
    echo "The 'outs' directory does not exist in $libdir."
    echo "$sample_id,$library_id" >> "$failed" #append to a file
  fi
done < /home/<user>/ADER24/library_ids_GEX.txt 
### Rerun the job on failed ones
script_dir=/project/parkercwlab/gary/scripts/ADER24
log_dir=/project/parkercwlab/gary/logs/cellranger/2025_09_23/
mkdir -p $log_dir
while IFS=',' read -r sample_id library_id; do
  echo "Processing Sample ID: $sample_id, Library ID: $library_id" 
    # Submit batch job with 20 cores and 300GB RAM
    bsub \
  -q normal \
  -e $log_dir/$library_id.log.error \
  -o $log_dir/$library_id.log.out \
  -J $library_id.cellranger-gex \
  -n 20 \
  -M 300000 \
  -R "rusage[mem=300000] span[hosts=1]" \
  sh $script_dir/cellranger/GEX/${library_id}.step1_cellranger_gex_count.sh
done < $failed
```
## 2. Aggregate GEX libraries with cellranger aggr
```sh
# Generate an aggregation csv
bsub -Is -n 10 -M 100000 bash # Request for memory and CPUs

cellranger_dir="/home/<user>/ADER24/cellranger"
gex_aggr="/home/<user>/ADER24/gex_aggr.csv"

# header
echo "sample_id,molecule_h5" > "$gex_aggr"

# find immediate subfolders whose names contain "RNA"
find "$cellranger_dir" -mindepth 1 -maxdepth 1 -type d -name '*RNA*' -print0 \
| sort -z \
| while IFS= read -r -d '' dir; do
  library_id=$(basename "$dir")
  h5="$dir/outs/molecule_info.h5"   # assuming the standard path/file name
  if [[ -f "$h5" ]]; then
    echo "$library_id,$h5" >> "$gex_aggr"
  else
    echo "WARN: missing molecule_info.h5 for $library_id ($h5)" >&2
  fi
done

# Run cellranger aggr
# create path variables
cellranger=/home/<user>/tools/cellranger/cellranger-9.0.1/cellranger
outputdir=/home/<user>/ADER24

cd /home/<user>/ADER24

# aggregate the output
$cellranger aggr \
--id=cellranger_aggr_gex \
--csv=$gex_aggr \
--normalize="none"
```

# Appendix
## A1. File transfers for cellranger aggr
To run cellranger-aggr, we combine the previous run (03-2025) with this run. Upload all cellranger gex outputs from 03/2025 to PMACS:
```sh
top_dir=/mnt/y/ADER24/cellranger
dest=<user>@<hpc-login-node>:/home/<user>/ADER24/cellranger

rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 \
  --prune-empty-dirs \
  --include='*/' \
  --include='*RNA*/outs/***' \
  --exclude='*' \
  "$top_dir"/ "$dest"/
```
## A2. File transfer: cellranger aggr result
After the cellranger aggr job is done, we can download the result to local workstation:
```sh
top_dir=<user>@<hpc-login-node>:/home/<user>/ADER24/cellranger_aggr_gex
dest=/mnt/y/ADER24/cellranger_aggr_gex

rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 \
  --prune-empty-dirs \
  --include='*/' \
  --include='outs/***' \
  --exclude='*' \
  "$top_dir"/ "$dest"/
```
## A3. File transfer: cellranger and cellranger-atac outputs
```sh
# There are already some cellranger run folders. We use 'ignore-existing' to avoid re-downloading existing folders.
top_dir=<user>@<hpc-login-node>:/home/<user>/ADER24/cellranger
dest=/mnt/y/ADER24/cellranger

rsync -rlpgoD -v -m --no-perms --no-group --no-owner --omit-dir-times --info=progress2 \
  --ignore-existing \
  --prune-empty-dirs \
  --include='*/' \
  --include='outs/***' \
  --exclude='*' \
  "$top_dir"/ "$dest"/
```