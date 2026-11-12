# Working v1 somatic CNA call set (locked 2026-10-14)

Calls: CHASM `model1_gc_untrim_chromdisp` (per-cell leave-one-chromosome-out GC-LOESS corrected 1 Mb bins, untrimmed
dispersion, fit per chromosome), BH `p_val_adjust < 1e-3`, gain if gamma_ci > 1 else loss.

- chrY excluded (female chrY breaks the depth-binned dispersion).
- ADER24 chr10 and chr12: kept in `working_calls.csv.gz` with `reliable = False`, left out of every summary (remaining calls have no RNA support).
- Low-expected-depth autosomal tests kept (they call less, not more).
- Celltype = Seurat step2_anno_40 (ADER24 barcodes converted ATAC->GEX); 145,527 / 145,527 CHASM cells linked.
- Gains have weak RNA support in both studies (~+0.1 log2 vs +0.585 expected): treat gain-driven results with caution.

Files
- `working_calls.csv.gz` - one row per cell x chromosome (chr1-20, X).
- `cell_states.csv.gz` - per cell n_gain / n_loss and state (reliable autosomes) + `cna_state_common` (chr10/12 dropped in both studies).
- `tables/cna_state_by_celltype.csv` - gain only / loss only / both by study view x chromosome set (autosomes, chrX, all) x diet x sex x Seurat celltype.
- `tables/cna_state_by_celltype_by_factor.csv` - the same split by one factor (diet, sex, assay, age, treatment) for side-by-side comparison.
- `tables/chrom_rates.csv`, `tables/celltype_chrom_rates.csv` - % cells called per chromosome.
- `tables/celltype_chrom_enrichment.csv` + `heatmap_celltype_chrom_*.png` - O/E, expected from library x chrom x read-depth bin.
- `tables/library_rates.csv`, `tables/group_tests.csv` (Mann-Whitney), `tables/multivariable_all22.csv` (logit OLS, Freedman-Lane perm).
- `tables/rna_validation_by_chrom.csv` - RNA shift from v1_gex runs on these calls (results_gc_chromdisp_untrim, results_untrim_pooled/model1_gc_untrim_chromdisp).

Rebuild: `python3 scripts/build_working_set.py`, then `explorer/scripts/build_ws_data.py` for the explorer's working-set tab.

## Within-celltype gene expression vs CNA (celltype_de/, scripts/celltype_de.R, docker p4rkerw/sctools:R4.5.1, ~10 min)
- celltype_gene_de_all.csv.gz / _summary.csv: per Seurat celltype, cells with an autosomal call (any / >=1 gain / >=1 loss)
  vs neutral cells of the same celltype and rat; per-rat pseudobulks (>=5 called, >=10 neutral cells; >=3 rats), DESeq2 ~ rat + state, LRT.
  All of a rat's CNA cells of a celltype are pooled regardless of chromosome (chromosome-specific groups are too small);
  cis_frac = share of those cells with a call on the gene's own chromosome. Scopes ADER24, RAID25, joint_excl, joint_incl.
- burden_gene_de_all.csv.gz / _summary.csv, rat_burden.csv: rat burden = % of cells with any autosomal call; per celltype
  per-rat pseudobulk of all cells (>=20 cells, >=5 rats), DESeq2 ~ burden (or ~ study + burden), LRT; log2FC per +1 % burden.
  Between-rat comparison: confounded with diet/sex/treatment.
- dosage_genes_all_celltypes_{all.csv.gz,paired.csv,jobs.csv} (scripts/celltype_dosage_genes.R; CELLTYPE=ALL default or one label):
  per celltype x chromosome x loss/gain, cells called on that chromosome vs fully neutral cells of the same celltype and rat,
  per-rat pseudobulk, size factors from other chromosomes, cis genes only (expected called-cell count >= 10). Testable only
  for FIB, MONO, IPT1, PC, PST, TAL; gains are rarely testable. Explorer: Genes tab, "Dosage-sensitive genes".

## TF motif accessibility vs CNA (motif/, RAID25 only; ADER24 DEFND-seq has no ATAC)
- scripts/motif_extract.R (reads gex_aggr_prep/step3_allCells_chromVAR.rds -> motif/extract/: ATAC counts, peaks, chromVAR,
  meta), motif_match.R (JASPAR2020 CORE vertebrates, 746 motifs -> peak_motif_jaspar_vert.rds; the object's chromVAR had only
  the 6 rat-only motifs), motif_cna.R -> motif_cna_celltype.csv (per celltype + ALL, any/loss/gain), motif_cna_rat.csv.
- Per-cell motif read share without the cell's called chromosomes vs same-rat same-celltype neutral cells (same exclusion);
  per rat x celltype OLS ~ CNA + log2 reads + promoter fraction + GC bias; t-test across rats. CNA cells have fewer reads,
  lower promoter fraction and GC bias; naive/depth-only analyses give thousands of hits that vanish with these covariates
  (full model: 3 motif x celltype hits at padj < 0.05).
- chromVAR on the 746 motifs (scripts/motif_chromvar.R -> motif/chromvar_jaspar_vert_{z,dev}.rds; 50 GC/accessibility-matched
  background iterations, all 68,206 RAID25 cells, ~30 min) and the same CNA comparison on its z-scores
  (motif_cna_chromvar.R -> motif/motif_cna_chromvar_celltype.csv; depth / + promoter / + GC bias). chromVAR uses all peaks
  (called chromosomes not excluded). Agrees with the read-share score in direction (rho 0.75) but calls more motifs
  significant (88 at the full level), mostly KLF/SP and CTCF up, homeobox down, largely in TAL gain cells.
- TF motif dosage per celltype (scripts/motif_dosage.R -> motif/motif_dosage_celltype.csv, motif_dosage_jobs.csv; explorer
  datasets ws_motif_dosage*): chromatin counterpart of celltype_dosage_genes.R. Per celltype x chromosome x loss/gain, called
  vs fully neutral cells of the same celltype and rat, per-rat ATAC pseudobulks, reads in each motif's peaks on the called
  chromosome, DESeq2 ~ rat + state with three normalizations: absolute (size factors from other chromosomes), relative
  (all peaks on the called chromosome), chromosome-specific (relative minus the motif's relative change on the other
  chromosomes; state:region LRT). "all" = inverse-variance combination over chromosomes. Caveats: RAID25 CHASM calls come
  from the same ATAC fragments, so absolute = the call itself (loss peaks median log2FC -3.3, i.e. ~10% of reads left);
  gain calls (CHASM obs/exp +1.6) show NO rise in peak reads (median ~0), so the extra fragments are off-peak. Gain
  relative/chromosome-specific hits track motif peak GC (Spearman -0.6 to -0.8: AT-rich up). Loss chromosome-specific
  hits (MONO 79, FIB 33, ~no GC trend) = the cell's own identity motifs down (MONO ETS/SPIB/ELF, FIB C/EBP) and
  other-celltype motifs up (HNF1A/B in both), i.e. the reads left on a lost chromosome are largely ambient background.
- TF motif vs rat CNA burden (scripts/motif_burden.R -> motif/motif_burden.csv): per rat x celltype mean chromVAR z
  (all cells, and neutral cells only) ~ burden across the 6 RAID25 rats, with and without mean promoter fraction.
  Burden tracks rat-level nuclear quality (r with promoter fraction 0.63-0.88) and treatment; MONO ~300 and LYMPH ~220
  motifs at padj < 0.05 unadjusted (p-value inflation 50%+), 0 after promoter adjustment; FIB 0 either way; IPT1 2-3
  after adjustment (DBP down, EMX2 up). No burden-associated motif survives quality adjustment.
- IPT1 gain-cell follow-up (scripts/ipt1_gain_followup.R, ipt1_gain_matched.R -> ipt1_gain/): RAID25 IPT1 gain-only cells
  (329, 220 from G07) vs neutral IPT1 of the same rat. Gain cells have low FRiP (peak reads / all CHASM 1 Mb fragments;
  0.52 vs 0.63; gain-call rate 4.1% in the lowest FRiP quintile vs 0.07% in the highest), fewer RNA UMIs, and weak RNA
  dosage support (+0.085 log2 O/E). Raw chromVAR: HNF4 -0.99 z, HNF1 -1.14, AP-1 +0.54. Matched on FRiP, ATAC reads,
  promoter fraction, RNA UMIs: HNF4 -0.31 z (6/6 rats, p 0.008), AP-1 +0.31 (6/6, p 0.005), KLF/SP +0.15; HNF1 n.s.
  RNA: AP-1/IEG module +0.29 (6/6, p 0.006), Lrp2 -0.26, PT-identity module and Hnf4a/Hnf1a ~0 after matching, injury
  module (Havcr1, Vcam1, Lcn2...) ~0. Loss cells show no AP-1/HNF4 shift after FRiP adjustment. Not replicated in ADER24
  RNA (43 cells). Gains spread over all chromosomes (not clonal). ~2/3 of the chromatin shift is nuclear quality; a small
  residual AP-1-up / HNF4-motif-down state remains, not accompanied by injury-marker or Hnf4a RNA changes.
- Study-factor DE / GSEA / motifs per celltype (scripts/factor_de.R, factor_motif.R -> factor_de/; explorer in
  /mnt/h/scratch/RAID25/celltype_explorer). DCLK1-IN-1 vs vehicle: ~no DEGs, no motifs beyond chance; vehicle rat A01 has 2-3x
  ribosomal reads (drives ribosome/translation pathways; see treatment_noA01). Robust pathways: FIB EMT/ECM down, IPT1 cell
  cycle down / complement up, IPT2 TNFa-NFkB up, MONO IFNg down.
- DCLK1-IN-1 snRNA DE "too conservative?" (scripts/treatment_de_diagnostics.R -> factor_de/treatment_diagnostics*.csv):
  edgeR QL and limma-voom with sample quality weights also give 0 DEGs in every celltype (% p<0.05 1.6-5%); the real 3 v 3
  split ranks 5-10 of the 10 possible splits; RAID25 BCV is no higher than ADER24 control rats. Not a method problem: the
  per-gene effect is below rat-to-rat variation at n = 3 per arm. limma/edgeR installed in /mnt/h/scratch/RAID25/Rlib_extra.
- Bulk RNA-seq (scripts/bulk_de.R -> factor_de/bulk_*.csv): 12 kidneys (veh A01-F06, DIN G07-L12), Salmon (GRCr8 index,
  Ensembl 114 transcripts) -> tximport -> DESeq2 ~ run + treatment. 47 DEGs padj<0.05 (fibrosis/ECM down: Tgfb2/3, Postn,
  Cthrc1, Thbs1, Twist2, Sfrp4, Sox11), but edgeR QL 0 FDR and 26% of run-balanced relabellings give as much signal.
  GSEA: OXPHOS / fatty acid up, cell cycle / EMT / collagen down. Bulk agrees best with snRNA without rat A01 (FIB, IPT1/2,
  TL, PCT; NES rho ~0.4 FIB, IPT1). DIN arm has somewhat higher mito read share (OXPHOS caveat).
- Cell-type identity (scripts/celltype_identity.R): each celltype vs the rat's other cells, ~ rat + group, 22 rats; motifs paired.
- CNA pathways (scripts/cna_gsea.R -> celltype_de/cna_gsea.csv.gz; cna_burden_adjusted.R -> burden_adjusted_*.csv.gz):
  GSEA (signed z from the LRT p, Hallmark/Reactome/GO:BP) on within-celltype CNA vs neutral DE (all genes and trans-only:
  cis_frac < 0.05) and on burden DE, with a low-UMI neutral-cell quality control (quality_control_de.csv.gz; quality_flag).
  Unadjusted burden pathways mirror diet/age (ADER24: rho -0.51/-0.33) and DCLK1-IN-1 (RAID25: rho 0.67) -> use the
  factor-adjusted burden (ADER24 ~ diet+sex+age+burden is reliable; RAID25 ~ treatment+burden has df 3 and is not).
  Findings: IPT2 interferon alpha/beta up in CNA cells in both studies (controls n.s.); ADER24 translation sets up in CNA
  cells not explained by UMI; RAID25 translation/OXPHOS up in CNA cells = low-UMI quality pattern; ADER24 adjusted burden:
  higher-burden rats have lower IFN-alpha/gamma, TNFa/NF-kB, p53, apoptosis responses across 8-12 celltypes.
