"""Human supplementary panels (2026-11-09): DEFND-seq vs multiome chrX / chrY coverage density (from 05_supp.py), CHASM chromosome dispersion
vs CHASM wavelet SVD loss prevalence per cell type (kidney_atlas_202), and loss of Y per cell type (loy/prevalence_celltype.csv). Output: panels/*.png"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import gaussian_kde
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
K = "/mnt/h/scratch/kidney_atlas_202"; F = f"{K}/figures/fig_human_cna"; BLUE, GRAY = "#2a73d9", "#8a8984"
C = pd.read_csv(f"{F}/coverage_per_nucleus.csv.gz")
gx, gy = np.meshgrid(np.linspace(2.8, 5.4, 220), np.linspace(0, 1.02, 220))
def dens(ax, d, col):
    d = d[np.isfinite(d.iloc[:, 1])]
    if len(d) > 20000: d = d.sample(20000, random_state=1)
    k = gaussian_kde(d.values.T, bw_method=0.18); z = k(np.vstack([gx.ravel(), gy.ravel()])).reshape(gx.shape)
    zs = np.sort(z.ravel())[::-1]; cm = np.cumsum(zs) / zs.sum(); lev = sorted({zs[np.searchsorted(cm, p)] for p in np.arange(0.1, 1.0, 0.1)})
    ax.contourf(gx, gy, z, levels=lev + [z.max()], colors=[col], alpha=0.18); ax.contour(gx, gy, z, levels=lev, colors=[col], linewidths=0.9)
for chrom, ylab, fn in [("chrX_cov", "chrX coverage proportion", "human_cov_chrX"), ("chrY_cov", "chrY coverage proportion", "human_cov_chrY")]:
    fig, a = plt.subplots(figsize=(3.2, 3.0))
    for assay, col in [("Multiome", GRAY), ("DEFND-seq", BLUE)]:
        dens(a, C[(C.assay == assay) & ((C.sex == "male") if chrom == "chrY_cov" else True)][["log10_frag", chrom]], col)
    a.set_xlim(2.8, 5.4); a.set_ylim(0, 1.02); a.set_xlabel("Log10 fragments per nucleus"); a.set_ylabel(ylab); a.grid(color="#eee"); a.set_axisbelow(True)
    a.set_title("all nuclei" if chrom == "chrX_cov" else "XY nuclei", fontsize=9, color="#555")
    a.legend(handles=[Patch(facecolor=BLUE, alpha=.3, edgecolor=BLUE, label="DEFND-seq"), Patch(facecolor=GRAY, alpha=.3, edgecolor=GRAY, label="Multiome")], loc="lower right", fontsize=7, frameon=False)
    fig.tight_layout(); fig.savefig(f"panels/{fn}.png", dpi=300); plt.close(fig)
# call-set comparison: % nuclei with >= 1 autosomal loss per cell type
cd = pd.read_csv(f"{K}/chasm_chromosome_dispersion/by_celltype.csv").set_index("celltype").loss
cb = pd.read_csv(f"{K}/burden_de/data/cell_burden.csv.gz", usecols=["celltype", "n_loss"]); sv = cb.groupby("celltype").n_loss.apply(lambda v: 100 * (v > 0).mean())
d = pd.DataFrame({"cd": cd, "svd": sv}).dropna().sort_values("cd")
fig, a = plt.subplots(figsize=(3.6, 3.6)); y = np.arange(len(d))
a.barh(y - 0.2, d.cd, 0.4, color=BLUE, label="CHASM chromosome dispersion\n(whole chromosomes)"); a.barh(y + 0.2, d.svd, 0.4, color=GRAY, label="CHASM wavelet SVD\n(whole + sub-chromosomal)")
a.set_yticks(y, d.index, fontsize=7.5); a.set_xlabel("% nuclei with ≥ 1 autosomal loss"); a.legend(fontsize=6.5, frameon=False, loc="lower center", bbox_to_anchor=(0.4, 1.0), ncol=1)
fig.tight_layout(); fig.savefig("panels/human_callset_loss_by_celltype.png", dpi=300); plt.close(fig)
# LOY per cell type
L = pd.read_csv(f"{K}/loy/prevalence_celltype.csv"); L = L[L.celltype != "ALL"].sort_values("loy_est_pct")
fig, a = plt.subplots(figsize=(3.4, 3.6)); y = np.arange(len(L))
a.errorbar(L.loy_est_pct, y, xerr=[L.loy_est_pct - L.lo, L.hi - L.loy_est_pct], fmt="o", color="#7a5195", ms=4, lw=1)
a.axvline(8.33, color="#999", ls="--", lw=0.8); a.set_yticks(y, L.celltype, fontsize=7.5); a.set_xlabel("Loss of Y, % of male nuclei (95% CI)")
fig.tight_layout(); fig.savefig("panels/human_loy_by_celltype.png", dpi=300); plt.close(fig)
print(d.round(2).to_string())
