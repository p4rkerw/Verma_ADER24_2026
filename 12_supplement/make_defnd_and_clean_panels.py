"""(1) Human DEFND-seq depletion-corrected loss calls (kidney_atlas_99/human_defnd/bin_qc/fix_scores.csv, fix_celltype.csv): calling variants vs the
matched null and RNA support; corrected (method C) loss rate per cell type. (2) Copies of source plots with their old internal panel letters
("E ", "H ", "G ") removed from the title line (white-out of the first glyph). Output: panels/*.png. 2026-11-09"""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
Q = "/mnt/h/scratch/kidney_atlas_99/human_defnd/bin_qc"; S = pd.read_csv(f"{Q}/fix_scores.csv").set_index("method")
NM = {"M0": "None", "A": "Depletion\ncovariate", "B": "LOCO\nfactors", "C": "Both\n(final)"}
fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.8)); x = np.arange(4); m = ["M0", "A", "B", "C"]
ax[0].bar(x - 0.2, S.loc[m, "pct_nuclei_loss"], 0.4, color="#2a73d9", label="Real"); ax[0].bar(x + 0.2, S.loc[m, "pct_nuclei_loss_null"], 0.4, color="#bbb", label="Shuffled-bin null")
ax[0].set_xticks(x, [NM[k] for k in m], fontsize=7.5); ax[0].set_ylabel("% nuclei with ≥ 1 autosomal loss"); ax[0].legend(frameon=False, fontsize=7)
for lab_, col, mk in [("loss_rna", "#1f1e1b", "o"), ("loss_rna_lowGC", "#2a73d9", "s"), ("loss_rna_flagged", "#e0474c", "^")]:
    ax[1].plot(x, S.loc[m, lab_], marker=mk, color=col, label={"loss_rna": "all losses", "loss_rna_lowGC": "low-GC chromosomes", "loss_rna_flagged": "GC-rich chromosomes"}[lab_])
ax[1].axhline(-1, ls="--", color="#2a73d9", lw=0.8); ax[1].axhline(0, color="#999", lw=0.8); ax[1].set_xticks(x, [NM[k] for k in m], fontsize=7.5)
ax[1].set_ylabel("Cis RNA log2 O/E of called losses"); ax[1].legend(frameon=False, fontsize=7); fig.supxlabel("Correction applied before calling", fontsize=8.5)
fig.tight_layout(); fig.savefig("panels/human_defnd_correction.png", dpi=300); plt.close(fig)
C = pd.read_csv(f"{Q}/fix_celltype.csv"); C = C[(C.method == "C") & (C.nuclei >= 100)].sort_values("loss_pct")
fig, a = plt.subplots(figsize=(3.0, 2.8)); a.barh(range(len(C)), C.loss_pct, color="#2a73d9"); a.set_yticks(range(len(C)), C.celltype, fontsize=7.5)
a.set_xlabel("% nuclei with a loss (corrected)"); fig.tight_layout(); fig.savefig("panels/human_defnd_celltype.png", dpi=300); plt.close(fig)
def strip_letter(src, dst):
    im = Image.open(src).convert("RGB"); g = np.asarray(im.convert("L")) < 128
    rows = np.where(g.any(1))[0]; top = rows[0]; bot = top
    while bot + 1 < g.shape[0] and g[bot + 1].any(): bot += 1
    cols = np.where(g[top:bot + 1].any(0))[0]; c0 = cols[0]; c1 = c0
    while c1 + 1 < g.shape[1] and (g[top:bot + 1, c1 + 1:c1 + 4].any()): c1 += 1   # glyph run (gap > 3 px ends it)
    a = np.asarray(im).copy(); a[max(0, top - 2):bot + 3, max(0, c0 - 2):c1 + 3] = 255; Image.fromarray(a).save(dst); return (top, bot, c0, c1)
R = "/mnt/h/scratch/RAID25/figures"
for s, d in [(f"{R}/figure3_cellchat/fig3E_LR_per_rat.png", "panels/cellchat_LR_per_rat.png"), (f"{R}/figure3_cellchat/fig3H_FIB_IPT2_pathways_per_rat.png", "panels/cellchat_pathways_per_rat.png"),
             (f"{R}/figure6_RAID25_updates/fig6G_motif_accessibility.png", "panels/din1_motif_accessibility.png")]:
    print(d, strip_letter(s, d))
print(C.to_string(index=False))
