"""Figure 3G-style chart (Xenium FIB <-> IPT2 CellChat, CKD vs control) for the ADER24 snRNA (DEFND-seq) data:
adenine diet vs control diet. Per-rat CellChat (ader24_xenium/scripts/13_ader24_sn_cellchat_per_rat.R; 8 control, 8 adenine
rats; step2_anno_40 Seurat celltypes; CellChatDB.mouse, truncatedMean 0.1, min.cells 10).
Pathway probability per rat = netP prob if pval < 0.05 in that rat, else 0. Pathways shown: significant in >= 8 of the 16 rats
for that direction (FIB -> IPT2, IPT2 -> FIB). Bar = log2((mean adenine + eps) / (mean control + eps)); dots = each rat's
log2((rat + eps) / (mean control + eps)), so control rats scatter around 0. eps = 1e-4.
Dark bar = Mann-Whitney adenine vs control (per-rat probabilities, 8 v 8) BH FDR < 0.05 within the direction.
† = not significant in any control rat.
Output: /mnt/h/scratch/RAID25/figures/ADER24_snRNA_cellchat_FIB_IPT2_adenine_vs_control.png/.svg, stats CSV alongside.
"""
import time, numpy as np, pandas as pd, matplotlib, matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P = "/mnt/h/scratch/RAID25/ader24_xenium/results/sn_ader24_per_rat"; O = "/mnt/h/scratch/RAID25/figures"
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
INK, GRID = "#0b0b0b", "#e4e3df"; C_VEH, C_DIN = "#8a8984", "#eb6834"   # control grey, adenine/CKD orange (as Fig 3G)
EPS, MIN_RATS, LIM = 1e-4, 8, 5.0   # x-axis fixed at +/- LIM; rat dots beyond it are drawn as arrowheads at the edge
libs = pd.read_csv(f"{P}/libraries.csv"); libs["rat"] = libs.library.str.extract(r"ADER24-([MF]\d{3})")[0]
VEH = libs.rat[libs.arm == "control"].tolist(); DIN = libs.rat[libs.arm == "adenine"].tolist(); RATS = VEH + DIN
n = pd.concat([pd.read_csv(f"{P}/netP_{l}.csv.gz").assign(rat=r) for l, r in zip(libs.library, libs.rat)])
n.loc[n.pval >= 0.05, "prob"] = 0
DIRS = [("FIB", "IPT2"), ("IPT2", "FIB")]
plt.rcParams.update({"font.size": 12.5, "axes.edgecolor": "#8a8984", "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
D = {}; STATS = []
for s, t in DIRS:
    d = n[(n.source == s) & (n.target == t)].pivot_table(index="pathway_name", columns="rat", values="prob", aggfunc="sum").reindex(columns=RATS).fillna(0)
    D[(s, t)] = d[(d > 0).sum(1) >= MIN_RATS]
h = max(len(d) for d in D.values())
fig, axes = plt.subplots(1, 2, figsize=(12.6, 1.8 + 0.42 * h), sharex=True)
lim = 0
for ax, (s, t) in zip(axes, DIRS):
    d = D[(s, t)]; vm = d[VEH].mean(1)
    L = np.log2(d[RATS].add(EPS).div(vm + EPS, axis=0)); bar = np.log2((d[DIN].mean(1) + EPS) / (vm + EPS))
    pv = pd.Series({p: mannwhitneyu(d.loc[p, DIN], d.loc[p, VEH], alternative="two-sided").pvalue for p in d.index})
    fdr = pd.Series(multipletests(pv, method="fdr_bh")[1], index=pv.index)
    STATS.append(pd.DataFrame({"direction": f"{s}->{t}", "pathway": d.index, "control_mean": vm, "adenine_mean": d[DIN].mean(1),
                               "log2_adenine_vs_control": bar, "n_sig_control": (d[VEH] > 0).sum(1), "n_sig_adenine": (d[DIN] > 0).sum(1),
                               "mw_p": pv, "fdr_bh": fdr}))
    order = bar.sort_values().index; L, bar, d = L.loc[order], bar.loc[order], d.loc[order]
    for i, p in enumerate(order):
        ax.barh(i, bar[p], height=0.62, color="#b9b8b3" if fdr[p] < 0.05 else GRID, zorder=1)
        for rats, col, dy in [(VEH, C_VEH, -0.13), (DIN, C_DIN, 0.13)]:
            v = L.loc[p, rats].to_numpy(); inn = np.abs(v) <= LIM
            ax.scatter(v[inn], [i + dy] * inn.sum(), s=36, color=col, edgecolor="white", lw=0.6, zorder=3)
            for x in v[~inn]: ax.scatter(np.sign(x) * (LIM - 0.15), i + dy, s=46, marker=">" if x > 0 else "<", color=col, zorder=3)
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.set_yticks(range(len(order)), [f"{p} †" if d.loc[p, VEH].max() == 0 else p for p in order]); ax.set_ylim(-0.6, len(order) - 0.4)
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"{s} → {t}", fontsize=14, color=INK, loc="left", pad=20)
    ax.set_xlabel("log2 (adenine / control mean)\ncommunication probability")
    lim = max(lim, np.nanmax(np.abs(L.values)))
for ax in axes:
    ax.set_xlim(-LIM, LIM); ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(2))
    ax.text(0.02, 1.0, "← lower with adenine", transform=ax.transAxes, fontsize=10.1, color=INK, va="bottom")
    ax.text(0.98, 1.0, "higher with adenine →", transform=ax.transAxes, fontsize=10.1, color=INK, va="bottom", ha="right")
axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color=C_VEH, markersize=7, label="control rat"),
                        Line2D([], [], marker="o", ls="", color=C_DIN, markersize=7, label="adenine rat"),
                        plt.Rectangle((0, 0), 1, 1, color="#b9b8b3", label="bar = adenine mean, Mann-Whitney FDR < 0.05"),
                        plt.Rectangle((0, 0), 1, 1, color=GRID, label="bar = adenine mean, FDR ≥ 0.05"),
                        Line2D([], [], marker=">", ls="", color="#52514e", markersize=7, label=f"rat beyond ±{LIM:g} (usually not detected in that rat)")],
               frameon=False, fontsize=10.9, loc="upper center", bbox_to_anchor=(1.12, -0.05 - 0.6 / (1.8 + 0.42 * h)), ncol=2)
fig.suptitle("CellChat FIB ↔ IPT2 pathways in ADER24 snRNA-seq (DEFND-seq), adenine relative to control diet\n"
             f"(per-rat CellChat, {len(VEH)} control vs {len(DIN)} adenine rats; 0 = control mean; pathways significant in ≥ {MIN_RATS} of {len(RATS)} rats; pseudocount 1e-4; † = absent in all controls)",
             x=0.01, ha="left", fontsize=14, color=INK)
fig.subplots_adjust(left=0.13, right=0.98, wspace=0.5, top=1 - 1.5 / (1.8 + 0.42 * h), bottom=2.1 / (1.8 + 0.42 * h))
for e in ("png", "svg"):
    for _ in range(5):
        try: fig.savefig(f"{O}/ADER24_snRNA_cellchat_FIB_IPT2_adenine_vs_control.{e}", dpi=300, bbox_inches="tight"); break
        except OSError: time.sleep(2)
pd.concat(STATS).to_csv(f"{O}/ADER24_snRNA_cellchat_FIB_IPT2_adenine_vs_control_stats.csv", index=False)
print({k: len(v) for k, v in D.items()})
for (s, t), d in D.items():
    vm = d[VEH].mean(1); b = np.log2((d[DIN].mean(1) + EPS) / (vm + EPS))
    cons = (d[DIN].min(1) > d[VEH].max(1)) | (d[DIN].max(1) < d[VEH].min(1))
    print(f"{s}->{t}: up {int((b > 0).sum())}, down {int((b < 0).sum())}, consistent {list(d.index[cons])}")
