# ADER24 mtDNA copy number by dPCR (analysis 2026-11-02)
Input: ../ADER24_MITO_chr1_chrM_summary.csv (chr1 Rpp30 reference; mtDNA Nd1, NCR, Nd4). Scripts: mtcn_analysis.py (parse step inline in
the session; long table mtcn_long.csv). Outputs: mtcn_by_animal.csv (79 rats), mtcn_tests.csv.
- mtCN = 2 x mean mtDNA concentration / Rpp30 concentration, pooled over each rat's PASS wells. The three mt targets agree (CV 3%); Rpp30
  has only ~27 positive partitions per well (0.1 ng input), so the reference carries most of the per-rat noise (9 rats < 30 pooled positives;
  excluding them changes nothing).
- Controls ~950-1,700 mtDNA copies per diploid genome; adenine ~125-450 (0.13-0.25x of time-matched controls, every comparison p <= 0.001;
  pooled 0.17x, p = 5e-22; within-plate 0.19x). Dose-dependent at 1 month (0.5% and 0.75% both ~0.13x). Controls decline with age (2 mo
  0.64x, 4 mo 0.51x of 1 mo). mtCN vs serum creatinine rho -0.67 (adenine only -0.37).
- The Rpp30 reference concentration is similar in both arms (3.2 vs 2.8 copies/uL); the drop is in mtDNA itself.
- 16 rats overlap the snRNA/snATAC ADER24 set; dPCR vs the snATAC mtDNA index: Spearman 0.49 (p = 0.05).

## Composition adjustment (mtcn_composition.py -> mtcn_composition_summary.csv, _by_rat.csv, oxphos_weights.csv)
16 dPCR rats with snRNA (ADER24 0.25% adenine, 2 + 4 mo, 4 v 4 each). Bulk mtCN = sum p_c m_c; composition-only fold F computed under
four per-cell-type mtDNA weightings (equal / snRNA nuclear OXPHOS expression / literature-style tiers / extreme: only healthy PT+TAL+DCT).
Overall observed 0.23x; adjusted 0.24x (OXPHOS), 0.36x (tiers, p = 0.008), 0.76x (extreme bound, ns). 4 months: adjusted 0.13 / 0.18 /
0.33x (all p <= 0.003) -> per-cell loss robust to any weighting. 2 months: not separable (n = 4 v 4; M351 outlier).

## Update 2026-11-02: well QC
Wells whose three mtDNA targets disagree > 2-fold are dropped (6 wells, all _QCF reruns). A22M351 C3 had Nd4 saturated (19,978 / 20,000
partitions) with Nd1 = 0 / NCR = 1, which had made M351 (0.25%, 2 mo) look control-like (2,618); its good well gives ~175.
Updated: 2 mo 0.20x (was 0.25x), 4 mo 0.14x, 1 mo 0.14 / 0.13x, pooled 0.155x (p = 2e-29); creatinine rho -0.73.
Composition-adjusted (tiers) 0.25x overall, 0.37x at 2 mo (p = 0.005), 0.17x at 4 mo; extreme bound 0.53x overall (p = 0.01), 0.89x at
2 mo (ns), 0.32x at 4 mo (p = 0.003). Figure: RAID25/figures/mtdna_dpcr/ (B uses Nd1 + Nd4 only, within 1.5% of the 3-target value).

## Target ratios / deletion heteroplasmy (mt_target_ratios.py -> mt_target_ratios_by_animal.csv, mt_target_ratio_tests.csv)
Nd4/Nd1: replicate SD 1.2% (log2 0.017); no adenine effect (pooled +1.2%, p = 0.35; with saturation covariate p = 0.65); no rat >= 10% low.
NCR/Nd1: NCR missing from the 4-month Rat2 plate and the reruns (14 rats); ~4-6% below Nd1 elsewhere; the one significant result (4 mo,
+30%, p = 0.035) rests on one control (C04M061, -0.47) on a plate where NCR reads low for everyone. Not informative.
