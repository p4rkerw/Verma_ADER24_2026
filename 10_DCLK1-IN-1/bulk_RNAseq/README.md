# RAID25 bulk mRNA-seq workflow

This workflow processes paired-end rat RNA-seq reads through **fastp → STAR → Salmon → MultiQC** to generate transcript estimates for gene-level differential-expression analysis.

## Samples and comparison

The dataset contains 12 animals, with six Vehicle samples (A01–F06) and six DCLK1-IN-1 samples (DIN; G07–L12). `sample_manifest.tsv` links animal IDs, treatment, sequencing run and the 24 raw FASTQ filenames.

Sequencing run 1 contains four animals per treatment; run 2 contains two per treatment. Run assignments follow the FASTQ headers. H08 is assigned to run 2, with its original filename retained in the manifest.

The gene-level comparison is **DIN versus Vehicle**, using `~ sequencing_run + treatment`. Positive log2 fold changes indicate higher expression in DIN.

## Software environment

The workflow uses the **raid25_preprocess** conda environment. Create it in WSL/Linux:

```bash
mamba create -n raid25_preprocess \
  --override-channels \
  -c conda-forge -c bioconda \
  --strict-channel-priority \
  fastp star salmon samtools multiqc

mamba activate raid25_preprocess

fastp --version
STAR --version
salmon --version
samtools --version
multiqc --version
```

`environments/raid25_preprocess.yml` records the environment specification. The installed versions verified on 2026-09-20 are:

| Tool | Version |
| --- | --- |
| fastp | 1.3.7 |
| STAR | 2.7.11b |
| Salmon | 2.7.0 |
| samtools | 1.24 |
| MultiQC | 1.35 |

These versions are recorded in `environments/tool_versions.tsv`. Export the resolved environment after installation:

```bash
cd /path/to/data/scripts/RAID25/bulk_rnaseq2

conda env export -n raid25_preprocess \
  > environments/raid25_preprocess.resolved.yml

conda list -n raid25_preprocess --explicit \
  > environments/raid25_preprocess-linux-64.explicit.txt
```

The explicit package file records the exact builds for reproduction on compatible Linux/WSL x86-64 systems.

Each stage sources `00_config.sh`, which loads the conda shell hook and activates the environment. The default environment path is `/path/to/data/tools/miniforge3/envs/raid25_preprocess`. For an environment installed elsewhere, activate it and set:

```bash
export RAID25_PREPROCESS_ENV="$CONDA_PREFIX"
```

`RAID25_CONDA_BASE` overrides the Miniforge installation path when running on another host.

## Inputs and reference

- Raw reads: `/mnt/v/RAID25/raw` (`V:/RAID25/raw` on Windows).
- Sample metadata: `/mnt/v/RAID25/RAID-2025_meta.xlsx`.
- Sequencing QC: `/mnt/v/RAID25/raw/QC summary_260727-0001_8155-0001.csv`.
- Genome FASTA: `/path/to/data/RAGE24/reference/GRCr8/GCF_036323735.1_GRCr8_mt.fna`.
- Annotation GTF: `/path/to/data/RAGE24/reference/GRCr8/GCF_036323735.1_GRCr8_mt.gtf`.

STAR and Salmon use the same full GRCr8 reference with mitochondrial sequence and annotation.

## Run order

Review the paths and resource settings in `00_config.sh`, then run each stage separately in Bash:

```bash
cd /path/to/data/scripts/RAID25/bulk_rnaseq2

bash 00a_fastp.sh
# Review the fastp reports.

bash 00b_star_index.sh
bash 00c_star_align.sh
# Review the STAR alignment summaries.

bash 00d_salmon_quant.sh
bash 00e_multiqc.sh
```

Defaults are 14 threads and a 48 GB memory ceiling for STAR index construction. STAR temporary files use `/tmp` on the Linux filesystem, supporting compressed-read input through FIFOs under WSL. Failed-run temporary files are retained for inspection.

## Processing methods

- **fastp:** paired-end adapter auto-detection and poly-G trimming, with a default minimum poly-G length of 10 bases. Read filtering uses a qualified-base threshold of Q15, a maximum of 40% unqualified bases, a maximum of five Ns and a minimum read length of 15 bases. Per-sample HTML, JSON and log files summarize processing.
- **STAR:** index construction uses `sjdbOverhang=150` for the observed 151-base reads. Alignment uses two-pass mode, `BySJout` filtering, seed **1105** and unsorted genomic BAM output.
- **Salmon:** genome-alignment mode projects the STAR BAM onto transcript models using the matching GTF and FASTA. Library orientation is inferred with `-l A`; sequence and GC bias correction are enabled. The quantification script verifies support for `--annotation` and `--genome` before processing.
- **MultiQC:** combines supported fastp, STAR and Salmon reports into one HTML summary. Salmon logs and library-type summaries remain available with each sample's quantification output.

Salmon's `quant.sf` files retain transcript identifiers, estimated counts and effective lengths. They provide inputs for tximport aggregation to gene-level counts and length offsets using the same annotation.

## Outputs and reruns

Derived files are written under `/mnt/v/RAID25/processed`:

```text
trimmed/          trimmed paired FASTQs
fastp_report/     per-sample HTML, JSON and logs
reference/        STAR genome index
STAR_alignment/   per-sample genomic BAM and alignment logs
salmon_quant/     per-sample quant.sf and Salmon reports
multiqc/          combined HTML report
```

Each stage records its tool version and checks inputs and output locations. Existing per-sample outputs trigger a stop. For a partial rerun, copy the manifest with the samples to process, point `manifest` in `00_config.sh` to that copy, and move incomplete outputs aside. Restore the complete manifest before generating the combined report. Use a fresh `processed_dir` when rerunning with different settings.

## R analysis in RStudio

The four numbered R scripts use Windows paths (`V:/RAID25` and `D:/<user>/...`). Open each script in RStudio, review its paths, and execute the numbered sections in order. Each stage loads the preceding stage's saved RDS and can be opened in a fresh R session.

| Script | Purpose |
| --- | --- |
| `01_import_qc.R` | Validate samples, import Salmon estimates, cache GTF annotation, summarize preprocessing metrics |
| `02_deseq2.R` | Fit the run-adjusted treatment model, export gene statistics and normalized expression, generate sample QC |
| `03_gsea.R` | Cache rat-mapped gene sets, compute enrichment, reduce redundancy, export leading-edge statistics |
| `04_plots.R` | Draw volcano, MA, compact enrichment dotplots, NES heatmaps, leading-edge networks and expression heatmap from saved results |

### Gene import and annotation

The exact GRCr8 GTF used for quantification supplies transcript-to-gene assignments. `tximport` aggregates Salmon estimates with `countsFromAbundance = "no"`; the saved counts and effective lengths are passed together to `DESeqDataSetFromTximport`. `estimated_gene_counts.csv` contains the imported gene-level estimates for inspection.

`gene_id` retains the GTF aggregation key. `ncbi_gene_id` provides the stable NCBI GeneID where available, and `gene_symbol` supplies readable labels. Missing symbols use the GTF identifier for display. Mitochondrial entries lacking NCBI GeneIDs remain in expression analysis and are listed in the annotation-mapping export. 

### Differential expression and QC

The primary model is `~ sequencing_run + treatment`, with Vehicle as reference and the explicit contrast `c("treatment", "DIN", "Vehicle")`. The design matrix is checked for full rank. Genes are retained when DESeq2-imported counts are at least 10 in at least six samples. DESeq2 uses Wald tests, its default independent filtering and outlier handling, and Benjamini–Hochberg adjustment with an FDR threshold of **0.10**.

`log2_fold_change`, `lfc_se`, `stat`, `p_value` and `adjusted_p_value` come from the unshrunken fit. `shrunken_log2_fold_change` and `shrunken_lfc_se` come from `ashr` and are used for fold-change displays. Positive effects indicate higher expression in DIN. 

QC consists of a preprocessing summary, library sizes, VST expression distributions, PCA, sample correlations and a dispersion plot. fastp read totals count individual mates, whereas Salmon processed/mapped totals describe fragments; these metrics retain their tool-specific units. PCA and expression heatmaps use VST values with `blind = FALSE` and retain sequencing-run effects. Treatment inference comes from the run-adjusted model.

### Pathway enrichment

Hallmark, Reactome and GO BP/CC/MF collections are retrieved from the human MSigDB division (`db_species = "HS"`) and translated to rat orthologs (`species = "Rattus norvegicus"`). Rat NCBI GeneIDs connect those sets to the reference annotation. These are ortholog-translated gene sets; their interpretation depends on conservation across species.

The ranked universe consists of retained genes with finite signed, unshrunken Wald statistics and a mapped NCBI GeneID. Where multiple GTF loci share one NCBI ID, the locus with the highest mean normalized expression represents that ID; ties are resolved by GTF ID. Mapping choices and exclusions are exported. `fgsea` uses standard two-sided scoring (`scoreType = "std"`), with 10–500 ranked genes per eligible set. BH adjustment is performed within each collection. Positive NES indicates enrichment toward DIN-upregulated genes; negative NES indicates enrichment toward Vehicle-upregulated genes.

For visualization, the top 20 pathways by absolute NES in each direction form the candidate pool. GO terms are grouped separately by direction using Wang similarity ≥0.7 and connected components; each group is represented by the largest absolute NES, breaking ties by adjusted P value. Reactome uses `fgsea::collapsePathways` separately by direction (`pval.threshold = 1`, `nperm = 1000`); Hallmark candidates represent themselves. Full enrichment results and their original adjusted P values are retained.

Leading-edge exports contain gene symbols, GTF and NCBI identifiers, unshrunken and shrunken fold changes, standard errors, Wald statistics, P values and adjusted P values. Both all-pathway and top-20-per-direction exports are written.

### Figures and interpretation

Volcano plots display shrunken log2 fold change against the unshrunken Wald P value, with color indicating gene FDR <0.10. Axis ranges follow the observed values. Compact dotplots display up to six pathways per direction and collection/GO ontology. Negative-NES panels run from less negative to more negative values from left to right, retaining signed axis labels. NES heatmaps show one DIN-versus-Vehicle column with unscaled NES. Leading-edge networks encode pathway NES, gene Wald statistics and gene recurrence across selected pathways. Each network includes and labels every leading-edge gene from its displayed pathways. Larger PNG and vector PDF versions support inspection of dense networks; a separate EMT network shows all 77 EMT leading-edge genes for this comparison.

Pathway figures select candidates by absolute NES and label this selection as exploratory; pathway FDR determines statistical support. The expression heatmap displays up to 15 variable genes with the smallest available adjusted P values and labels this descriptive selection explicitly.

### R outputs and reruns

Outputs are written under `V:/RAID25/analysis/bulk_mRNAseq`:

```text
01_import_qc/   rna_inputs.rds, annotation cache, sample QC, estimated gene counts
02_deseq2/      deseq2_results.rds, DIN_vs_Vehicle_DESeq2.csv, expression CSVs, QC/
03_gsea/        gene-set snapshot, gsea_results.rds, term-to-gene CSVs, tables/
04_plots/       volcano/, MA/, GSEA/, selected-gene expression heatmap
```

Rerunning a stage replaces its generated tables, RDS and figures. To preserve a previous analysis, choose a new `analysis_dir` consistently in all four scripts. After changing metadata, reference or model settings, rerun affected stages and their downstream stages in order. Move the annotation or gene-set cache aside when intentionally refreshing that source.

## References

- [fastp documentation](https://github.com/OpenGene/fastp).
- [STAR parameters](https://github.com/alexdobin/STAR/blob/master/source/parametersDefault).
- [Salmon genome-alignment quantification](https://combine-lab.github.io/salmon/guides/genome-projection/).
- [tximport gene-level import](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html).
- [DESeq2 methods](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).
- [msigdbr species mapping](https://igordot.github.io/msigdbr/articles/msigdbr-intro.html).
