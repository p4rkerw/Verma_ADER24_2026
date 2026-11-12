# Somatic CNA explorers (Supplemental Data 1)

Each explorer is one self-contained HTML file. Download it and open it in a browser (double-click); no server is needed.
d3 is loaded from cdnjs, so the first open needs an internet connection.

| Explorer | File | Size | Call sets |
|---|---|---|---|
| Rat (ADER24 DEFND-seq + RAID25 multiome) | `rat_somatic_cna_explorer/rat_somatic_cna_explorer.html` | 10 MB | CHASM chromosome dispersion (adjusted P < 0.001; manuscript call set); original CHASM for comparison; RAID25 wavelet sub-chromosomal segments |
| Human (kidney atlas, 202 libraries; human DEFND-seq, 2 donors) | `human_somatic_cna_explorer/human_somatic_cna_explorer.html` | 25 MB | Atlas: CHASM chromosome dispersion, CHASM wavelet SVD, original CHASM; depth-aware loss of Y. DEFND-seq (Dataset menu, kept separate from the atlas): depletion-corrected chromosome dispersion losses (final), uncorrected chromosome dispersion, wavelet SVD; coverage vs atlas, variability, spike-in sensitivity, RNA support, loss of Y |

Builders:
- `12_explorers/somatic_cna_explorer/build_standalone_final.py` (rat)
- `12_explorers/somatic_cna_explorer/build_html_final.py` + `defnd_tab.py` (human; adds the DEFND-seq dataset)

Exploratory call models (v2/v3, padj 0.05, and chaotic-nuclei exclusion) were left out of these builds.
