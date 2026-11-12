"""Figure: RNA dosage support of SVD wavelet calls by cell type (kidney_atlas_99; calibration/rna_dosage_celltype_summary_svd.csv
from 07b with RES=results_svd TWL=1.0 TWG=0.75 TSL=1.25 TSG=1.0 TEST=both). Median-free pooled log2 O/E (sum O / sum E) per cell type x
call class, autosomes; reference lines = single-copy expectation (loss -1, gain +0.585) and 0 (neutral).
Output: figures/rna_dosage_by_celltype_svd.png/.svg"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "/mnt/h/scratch/kidney_atlas_202/scripts"); from style import INK, INK2, GRID
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"
s = pd.read_csv(f"{W}/calibration/rna_dosage_celltype_summary_svd.csv"); s = s[s.chrset == "autosomes"]
lab = {"loss whole z-pass": "whole chromosome", "loss sub >=20Mb": "sub-chromosomal ≥ 20 Mb",
       "gain whole z-pass": "whole chromosome", "gain sub >=50Mb dev>=1.5": "sub-chromosomal ≥ 50 Mb"}
order = s[s.cls == "loss whole z-pass"].sort_values("log2OE").celltype.tolist()
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none"})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.4), sharey=True, gridspec_kw={"wspace": 0.08})
col = {"whole chromosome": "#2a6f97", "sub-chromosomal ≥ 20 Mb": "#a9d6e5", "sub-chromosomal ≥ 50 Mb": "#a9d6e5"}
for ax, o, ref, xl in [(axes[0], "loss", -1, (-1.6, 0.2)), (axes[1], "gain", 0.585, (-0.2, 0.9))]:
    y = np.arange(len(order))
    for k, (cls, off) in enumerate([(f"{o} whole z-pass", -0.16), ([c for c in lab if c.startswith(o) and "sub" in c][0], 0.16)]):
        t = s[s.cls == cls].set_index("celltype").reindex(order)
        ax.hlines(y + off, 0, t.log2OE, color=GRID, lw=0.8, zorder=1)
        ax.scatter(t.log2OE, y + off, s=22, color=col[lab[cls]], edgecolor=INK, linewidth=0.4, zorder=3, label=f"{lab[cls]}")
        for yi, (v, n) in enumerate(zip(t.log2OE, t.n)):
            if pd.notna(v): ax.text(xl[0] + 0.02 if o == "loss" else xl[1] - 0.02, yi + off, f"{n:,}", fontsize=4.6, color=INK2, va="center", ha="left" if o == "loss" else "right")
    ax.axvline(0, color=INK2, lw=0.6); ax.axvline(ref, color=INK, lw=0.8, ls="--")
    ax.text(ref, len(order) - 0.05, "1 copy lost" if o == "loss" else "1 copy gained", fontsize=6, ha="center", color=INK)
    ax.set_xlim(*xl); ax.set_xlabel("RNA log2 observed / expected"); ax.set_title({"loss": "Losses", "gain": "Gains"}[o], loc="left", fontsize=8.5)
    for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2, fontsize=6, title="call class (grey numbers = n cell × segment)", title_fontsize=6)
axes[0].set_yticks(np.arange(len(order)), order); axes[0].set_ylim(-0.7, len(order) + 0.3)
fig.suptitle("RNA dosage support of somatic CNA calls by cell type (kidney_atlas_99, 66 multiome libraries; SVD wavelet, whole-chromosome calls z + NB)\n"
             "expected = cell's UMIs × segment UMI share in the same library × cell type; neutral segments ≈ 0 in every cell type",
             x=0.01, ha="left", fontsize=7, y=1.0)
for e in ("png", "svg"): fig.savefig(f"{W}/figures/rna_dosage_by_celltype_svd.{e}", dpi=300, bbox_inches="tight")
