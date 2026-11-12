"""Figure 2 bottom panel (2026-11-09): call-level cis-chromosome RNA log2 O/E per cell type (v1_working/tables/celltype_call_validation_rna.csv),
ADER24 (DEFND-seq) and RAID25 (multiome) side by side, losses and gains, 95% CI; cell types with >= 40 called cell x chromosomes in a study.
Matches the Results text (FIB / MONO: -1.19 / -0.96 DEFND-seq, -0.84 / -1.01 multiome). Output: figD_celltype_call_rna_by_study.svg/png"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
LOSS, GAIN, MUTED = "#2a78d6", "#e34948", "#8a8984"
d = pd.read_csv("/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/tables/celltype_call_validation_rna.csv")
d = d[(d.n_called_cell_chroms >= 40) & (d.celltype != "ALL")]
order = d[d.state == "loss"].groupby("celltype").log2_oe.mean().sort_values().index.tolist()
order += [c for c in d.celltype.unique() if c not in order]
fig, ax = plt.subplots(figsize=(7.2, 2.8)); MK = {"ADER24": "o", "RAID25": "^"}; DX = {("ADER24", "loss"): -0.27, ("RAID25", "loss"): -0.09, ("ADER24", "gain"): 0.09, ("RAID25", "gain"): 0.27}
for _, r in d.iterrows():
    x = order.index(r.celltype) + DX[(r.study, r.state)]; col = LOSS if r.state == "loss" else GAIN
    ax.plot([x, x], [r.ci_lo, r.ci_hi], color=col, lw=0.9, alpha=0.7)
    ax.scatter(x, r.log2_oe, marker=MK[r.study], s=np.sqrt(r.n_called_cell_chroms) * 3, color=col, edgecolor="white", lw=0.5, zorder=3)
ax.axhline(-1, color=LOSS, ls="--", lw=1); ax.axhline(np.log2(1.5), color=GAIN, ls="--", lw=1); ax.axhline(0, color=MUTED, lw=0.8)
ax.set_xticks(range(len(order)), order); ax.set_xlim(-0.6, len(order) - 0.4)
ax.set_ylabel("Cis-chromosome RNA log2 O/E\n(called nuclei vs neutral, same cell type)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=LOSS, label="Loss"), Line2D([], [], marker="o", ls="", color=GAIN, label="Gain"),
                   Line2D([], [], marker="o", ls="", color=MUTED, label="ADER24 (DEFND-seq)"), Line2D([], [], marker="^", ls="", color=MUTED, label="RAID25 (multiome)"),
                   Line2D([], [], ls="--", color=MUTED, label="Expected (½ or 3/2 copies)")], loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, fontsize=7, frameon=False)
fig.text(0.01, -0.03, "Point = pooled log2 O/E with 95% CI; area ∝ √(called nucleus × chromosome pairs); cell types with ≥ 40 calls in a study.", fontsize=7, color=MUTED)
fig.tight_layout()
for e in ("svg", "png"): fig.savefig(f"figD_celltype_call_rna_by_study.{e}", dpi=300, bbox_inches="tight")
print(order)
