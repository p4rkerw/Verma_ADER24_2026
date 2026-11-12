# Code for "DCLK1 drives the pro-fibrotic phenotype of injured proximal tubule cells in adenine-induced CKD"

This folder holds the code used for the manuscript dated 2026-11-12. It was compiled from three repositories (ADER24, RAID25, kidney_atlas_99) and from the project analysis folders.

- `MANIFEST.tsv` gives the original location of every file.
- `../compile_code.py` rebuilds this folder.
- Code that was exploratory or superseded, and is not used in the manuscript, was left out.

**Container conventions.** Most scripts were run in Docker images: `p4rkerw/sctools:R4.3.2` / `R4.5.1`, `p4rkerw/cellranger:8.0.1`, `<dockerhub-user>/ragemultiome:1.0.4`, and the scvi-tools image defined in `05_human_atlas/00_*`.

**Paths.** Paths in the scripts are the original local or NAS mounts (`/mnt/h/scratch`, `/mnt/z/...`, `S:/...`). Edit them to your own layout.

## Layout and what each part produces

| Folder | Manuscript content |
|---|---|
| `01_preprocessing/` | BCL conversion and Cell Ranger. ADER24 DEFND-seq uses cellranger + cellranger-atac (GRCr8 + mRatBN7.2 chrM reference, `make_rat_ref.sh`). RAID25 multiome uses cellranger-arc. Also the aggr config. |
| `02_snRNA_integration_annotation/` | Integration of 16 DEFND-seq + 6 multiome libraries: QC, scDblFinder, SCTransform, Harmony, clustering. Final annotation `step2_anno_40`, chromVAR, and CellChat on the joint object. |
| `03_figure1_adenine_snRNA/` | **Fig. 1** and **Supp Figs 1–2**: `figure1.R` (creatinine, kidney/body weight, UMAP, marker dot plot); `ipt_vs_pt.R` (paired IPT vs PT and ITAL vs TAL pseudobulk DESeq2 + fgsea); per-cell-type DE/GSEA by diet and treatment (`factor_de.R`); A01 outlier and relabelling calibration; Dclk1 isoform reads per cell type from the GEX BAMs (`05`–`07`). |
| `04_rat_somatic_CNA/` | **Fig. 2** and **Supp Figs 4–8**. Steps: fragment counts per 1 Mb bin; per-nucleus LOCO GC-LOESS correction and the CHASM chromosome dispersion model (`gc_correct_bins.R`, `step3_model_counts_mode_disp.R`, args `0 chrom`); matched shuffled-bin null; locked call set and RNA validation (`v1_gex`, `build_working_set.py`, `ws_rna_by_model.py`, `celltype_call_validation.py`); diet effects (`diet_celltype_cna.py`); spike-in sensitivity; DEFND vs multiome coverage and variance; rat loss of Y. Figure scripts are in `05_figures/`. |
| `05_human_atlas/` | **Fig. 3** and **Supp Figs 9–10**. Atlas build (SnapATAC2, MultiVI, KPMP projection and label transfer in `step2_multivi.py`; 103 KPMP libraries added by `00`–`04`); CHASM chromosome dispersion on 202 libraries; CHASM wavelet SVD (sub-chromosomal events); burden DE (quality-matched, cis-masked) and cross-species comparison; depth-aware loss of Y; DCLK1 (PT_VCAM1 vs PCT, LOY vs XY); Fig. 3 assembly and IHC panels. `stage*.sh` / `finish.sh` give the run order. |
| `06_human_DEFND-seq/` | **Supp Fig 11**: Preprocessing of the two human DEFND-seq libraries (HK2794, HK3041). Cellranger-arc on GRCh38 / Ensembl 113 was followed by the same Seurat workflow as `02_snRNA_integration_annotation/step1_gex_prep22.R` (QC, scDblFinder, SCTransform, clustering). Only the cluster labels differ; they are in `human_DEFND_cluster_annotation_Dec2024.csv` (cluster → celltype, with marker notes; PT-injured = injured proximal tubule). Downstream: human DEFND-seq bins, calls and RNA support; chrX/chrY/autosome coverage vs atlas; nucleosome-depletion (TSS fraction / FRiP) + LOCO-factor correction; GC bias; variance; loss of Y. |
| `07_xenium_cellchat/` | **Fig. 4**: Proseg segmentation and annotation notebooks (Step0 → Step2), per-rat spatial CellChat with distance constraints, snRNA CellChat per rat (8 v 8 adenine study; 3 v 3 DCLK1-IN-1), Xenium vs snRNA agreement, and Fig. 4G. |
| `08_mtDNA_dPCR_and_in_vitro/` | **Fig. 5**: mtDNA copy number from 3-colour dPCR (Nd1/Nd4/Rpp30), Nd4:Nd1 ratio, composition adjustment, Fig. 5B; western blot lane assignment and DCLK1/GAPDH densitometry (Fig. 5F). |
| `09_long_read/` | **Fig. 6**: Iso-Seq (Kinnex) preprocessing for ADER24 and for the RAGE24 control colony (segment → lima → reID → refine, from the RAGE24 repo). One joint IsoQuant run covers both colonies (`isoquant_step2_runIsoquant.sh`, `--transcript_quantification with_ambiguous`, RAGE24 samples included as reference). Then gene-level DESeq2, Dclk1 isoform quantification, and genome-wide isoform switching (limma diffSplice; marker-category enrichment) with the figure script. |
| `10_GR_translocation_fig7/` | **Fig. 7**: QuPath scripts for DAPI nucleus detection, eGFP-DCLK1 signal measurement, and mCherry-GR compartment/translocation measurement (v8.3). The Quarto notebook `DCLK1_GR_publication_figures.qmd` does the per-cell nuclear GR %, the within-condition Wilcoxon tests and the comparisons against the eGFP backbone (Holm), the construct × treatment interaction models, and the Fig. 7C plots. R session info is included. |
| `11_DCLK1-IN-1/` | **Fig. 8** and **Supp Fig 12**: bulk RNA-seq (fastp/STAR/Salmon → tximport → DESeq2 ~ run + treatment, fgsea, relabelling calibration); IPT2 marker score vs within-IPT2 change; FIB ligands; chromVAR motifs adjusted for FRiP; Fig. 8 composite. |
| `12_explorers/` | **Supplemental Data 1**: explorer builders. The built explorers are in `explorers/` (see `explorers/README.md`); the human explorer includes the human DEFND-seq data under its Dataset menu. |
| `13_supplement/` | Supplementary panels made for this manuscript, figure composition at standardized font size, and the supplement .docx builder. |

## External dependencies (not copied)

- **CHASM** (CHromosomal Alterations in Somatic Mosaicism; PMID 42619971). The wavelet SVD scripts load the CHASM-main R package. The chromosome dispersion model is implemented in `step3_model_counts_mode_disp.R` (rat) and `chasm_chromdisp*.py` (human).
- MSigDB 2024.1, JASPAR2020, Alliance of Genome Resources orthologs, CellChatDB.mouse.

## Not included

- AlphaFold 3 / ChimeraX structural models (Fig. 7A). These were generated interactively on AlphaFold Server, and no model files or scripts are in the project.

Notes:
- Imaging-only panels (MitoSOX, DCLK1 IF/IHC, H&E, westerns) have no analysis code apart from the western densitometry.
- Supp Fig 13 uses plots from the Kidney Interactive Transcriptomics website.
- The Xenium Proseg run script for the slide is `Step0_Proseg_run.sh`.
