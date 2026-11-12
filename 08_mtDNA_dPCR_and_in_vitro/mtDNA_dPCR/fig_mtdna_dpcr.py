"""ADER24 kidney mtDNA copy number (dPCR), adenine vs control (2026-11-02).
A: assay schematic, drawn as a 3-colour assay (user request): two mtDNA amplicons on the 16.3 kb circular rat mtDNA (Nd1 VIC, Nd4 Cy5) and the
   single-copy nuclear reference Rpp30 on chr1 (FAM; 2 copies per diploid genome). QuantStudio Absolute Q, ~20,000 partitions per well.
   Positive partitions per dye -> Poisson copies/uL; mtDNA CN = 2 x mean(Nd1, Nd4) / Rpp30. (The plates also carried an NCR/ABY amplicon;
   it is left out here, and B is recomputed from Nd1 + Nd4 only to match.) Gene positions approximate (ND1 ~2.7-3.7 kb, ND4 ~10.2-11.6 kb).
B: mtDNA copies per diploid genome per rat, by time point and adenine dose (bar = mean, dots = rats; adenine / time-matched control fold and
   p from OLS log2 mtCN ~ adenine + sex). Data: H:/scratch/ader24_mtcn/analysis/mtcn_by_animal.csv, mtcn_tests.csv.
The 0.5-month 0.75% group (no time-matched controls on the plates) is left out of B (n = 67 rats).
Previous versions: fig_mtdna_dpcr_v1_with_percell.py (per-cell panel), fig_mtdna_dpcr_v3_with_scr_panel.py (no 0.5-mo group + creatinine panel)."""
import sys, numpy as np, pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Arc, Rectangle, FancyArrowPatch
sys.path.insert(0, "/mnt/h/scratch/RAID25/figures/figures_final/scripts")
from style import *
D = "/mnt/h/scratch/ader24_mtcn/analysis"; O = "/mnt/h/scratch/RAID25/figures/mtdna_dpcr"
import statsmodels.formula.api as smf
A = pd.read_csv(f"{D}/mtcn_by_animal.csv", index_col=0)
# B recomputed from Nd1 + Nd4 only (same pooling as mtcn_analysis.py: PASS wells, partition-weighted per animal)
L = pd.read_csv(f"{D}/mtcn_long.csv"); w = L[(L.well != "Average") & (L.qc == "PASS")].copy(); w["animal"] = w["sample"].str.split("_").str[0]
_c = w[w.target.str.contains("chrM")].groupby(["run", "sample", "well"]).conc.agg(lambda v: v.max() / max(v.min(), 0.01))   # same well QC as mtcn_analysis.py
w = w[~w.set_index(["run", "sample", "well"]).index.isin(_c[_c > 2].index)]
pw = w.pivot_table(index=["animal", "run", "well", "total"], columns="target", values="conc").reset_index()
pw["mt"] = pw[["rn7_chrM_Nd1", "rn7_chrM_Nd4"]].mean(1)
agg = pw.groupby("animal").apply(lambda x: 2 * np.average(x.mt, weights=x.total) / np.average(x.rn7_chr1_Rpp30, weights=x.total), include_groups=False)
A["mtcn_all3"] = A.mtcn; A["mtcn"] = agg.reindex(A.index); A["l2"] = np.log2(A.mtcn); A["ade"] = A.dose > 0
A = A[A.time != 0.5]   # 0.75% at 0.5 mo has no time-matched controls
T = []
for (t, d) in [(1.0, "0.5% ADENINE"), (1.0, "0.75% ADENINE"), (2.0, "0.25% ADENINE"), (4.0, "0.25% ADENINE")]:
    x = A[(A.time == t) & A.diet.isin(["CONTROL", d])]; f = smf.ols("l2 ~ ade + sex", x).fit()
    T.append(dict(time=t, diet=d, fold=2 ** f.params["ade[T.True]"], p_ols=f.pvalues["ade[T.True]"]))
T = pd.DataFrame(T); print(T.round(4).to_string(index=False)); print("Nd1+Nd4 vs 3-target mtCN, median ratio:", round((A.mtcn / A.mtcn_all3).median(), 3))
DYE = {"Rpp30": "#2a78d6", "Nd1": "#1baf7a", "Nd4": "#c2185b"}
setup(); fig = plt.figure(figsize=(180 * mm, 82 * mm))

# ---------------- A: schematic ----------------
a = fig.add_axes([0.0, 0.0, 0.42, 0.95]); a.set_xlim(0, 100); a.set_ylim(0, 100); a.set_aspect("equal"); a.axis("off")
a.text(4, 96, "Three-colour dPCR on whole-kidney DNA", fontsize=7.5, color=INK, va="top")
# cell outline
a.add_patch(FancyBboxPatch((3, 44), 94, 46, boxstyle="round,pad=0,rounding_size=8", fc="#f6f5f2", ec=MUTED, lw=0.6))
# nucleus with chr1
a.add_patch(Ellipse((25, 64), 36, 30, fc="#eceaf6", ec="#8f88c9", lw=0.7)); a.text(25, 77.5, "nucleus", ha="center", fontsize=6, color="#6a62b0")
for dy in (-3.2, 3.2):   # two homologues of chr1 (acrocentric: centromere at the left end)
    a.add_patch(FancyBboxPatch((11, 63 + dy - 1.4), 28, 2.8, boxstyle="round,pad=0,rounding_size=1.4", fc="#cfcbe8", ec="#8f88c9", lw=0.5))
    a.add_patch(Rectangle((29.5, 63 + dy - 1.4), 2.2, 2.8, fc=DYE["Rpp30"], lw=0))
a.text(13, 56.5, "chr1 x 2", fontsize=5.8, color="#6a62b0")
a.annotate("Rpp30 (FAM)\n2 copies / diploid genome", xy=(31, 59.6), xytext=(17, 47.5), fontsize=5.8, color=DYE["Rpp30"], ha="left",
           arrowprops=dict(arrowstyle="-|>", color=DYE["Rpp30"], lw=0.6, mutation_scale=5))
# mitochondrion with circular mtDNA
a.add_patch(Ellipse((72, 66), 38, 26, fc="#fbeee6", ec="#d9895f", lw=0.7)); a.text(72, 80.5, "mitochondria", ha="center", fontsize=6, color="#b8502a")
cx, cy, r = 72, 66, 8.5
a.add_patch(Circle((cx, cy), r, fill=False, ec=INK2, lw=0.9)); a.text(cx, cy, "mtDNA\n16.3 kb\n100s-1000s\ncopies/cell", ha="center", va="center", fontsize=4.8, color=INK2)
def ang(kb): return 90 - kb / 16.313 * 360
for g, (s0, s1), lab, xt in [("Nd1", (2.74, 3.69), "Nd1 (VIC)", (93, 84)), ("Nd4", (10.18, 11.55), "Nd4 (Cy5)", (88, 47))]:
    a.add_patch(Arc((cx, cy), 2 * r, 2 * r, theta1=ang(s1), theta2=ang(s0), color=DYE[g], lw=3.2))
    m = np.deg2rad(ang((s0 + s1) / 2)); p = (cx + r * np.cos(m), cy + r * np.sin(m))
    a.annotate(lab, xy=p, xytext=xt, fontsize=5.8, color=DYE[g], ha="center",
               arrowprops=dict(arrowstyle="-|>", color=DYE[g], lw=0.6, mutation_scale=5, shrinkA=1, shrinkB=1.5))
# arrow down to partitions
a.add_patch(FancyArrowPatch((50, 43), (50, 37.5), arrowstyle="-|>", mutation_scale=7, color=INK2, lw=0.8))
a.text(53, 40.5, "partition (~20,000 / well, 0.1 ng DNA)", fontsize=5.6, color=INK2, va="center")
# partition grid: mostly mtDNA-positive, rare Rpp30
rng = np.random.default_rng(3); nx, ny, s = 26, 8, 2.1; x0, y0 = 4, 15
for i in range(nx):
    for j in range(ny):
        u = rng.random(); c = "white"
        if u < 0.018: c = DYE["Rpp30"]
        elif u < 0.17: c = DYE["Nd1"]
        elif u < 0.32: c = DYE["Nd4"]
        a.add_patch(Rectangle((x0 + i * s, y0 + j * s), s * 0.86, s * 0.86, fc=c, ec="#c9c7c1", lw=0.25))
a.text(x0 + nx * s + 2, y0 + ny * s - 1, "count positive\npartitions per dye", fontsize=5.6, color=INK2, va="top")
a.text(x0 + nx * s + 2, y0 + 7, "Poisson\n-> copies / uL", fontsize=5.6, color=INK2, va="top")
fig.canvas.draw(); rend = fig.canvas.get_renderer(); xx = 4
for txt, col, bold in [("mtDNA CN  =  2 x mean(", INK, False), ("Nd1", DYE["Nd1"], True), (", ", INK, False), ("Nd4", DYE["Nd4"], True), (")  /  ", INK, False), ("Rpp30", DYE["Rpp30"], True)]:
    t = a.text(xx, 9.5, txt, fontsize=6.6, color=col, va="center", fontweight="bold" if bold else "normal")
    bb = t.get_window_extent(renderer=rend).transformed(a.transData.inverted()); xx = bb.x1 + 0.4
a.text(4, 3.5, "= mtDNA copies per diploid nuclear genome", fontsize=5.8, color=MUTED, va="center")

# ---------------- B: bars ----------------
order = [(1.0, "CONTROL"), (1.0, "0.5% ADENINE"), (1.0, "0.75% ADENINE"), (2.0, "CONTROL"), (2.0, "0.25% ADENINE"),
         (4.0, "CONTROL"), (4.0, "0.25% ADENINE")]
xs = [0, 1, 2, 3.4, 4.4, 5.8, 6.8]
ax = fig.add_axes([0.5, 0.24, 0.48, 0.64]); grid_y(ax); rows = []
for x, (t, d) in zip(xs, order):
    v = A[(A.time == t) & (A.diet == d)].mtcn.values; c = C_CTRL if d == "CONTROL" else C_CKD
    ax.bar(x, v.mean(), width=0.72, color=c, alpha=0.3, lw=0)
    ax.scatter(x + np.linspace(-0.2, 0.2, len(v)), v, s=8, color=c, edgecolor="white", lw=0.4, zorder=3)
    rows.append(dict(time_months=t, diet=d, n=len(v), mean=v.mean(), median=np.median(v)))
ax.set_xticks(xs, ["Ctrl", "0.5%", "0.75%", "Ctrl", "0.25%", "Ctrl", "0.25%"])
for xc, lab in [(1, "1 mo"), (3.9, "2 mo"), (6.3, "4 mo")]:
    ax.text(xc, -0.13, lab, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7, color=INK)
ymax = A.mtcn.max(); ax.set_ylim(0, ymax * 1.32); ax.set_xlim(-0.7, 7.4)
def fmt(p): return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
for (t, d, x0_, x1_, lvl) in [(1.0, "0.5% ADENINE", 0, 1, 0), (1.0, "0.75% ADENINE", 0, 2, 1), (2.0, "0.25% ADENINE", 3.4, 4.4, 0), (4.0, "0.25% ADENINE", 5.8, 6.8, 0)]:
    r_ = T[(T.time == t) & (T.diet == d)].iloc[0]; top = A[(A.time == t) & A.diet.isin(["CONTROL", d])].mtcn.max()
    pbracket(ax, x0_, x1_, top + ymax * (0.05 + 0.1 * lvl), f"{r_.fold:.2f}x, {fmt(r_.p_ols)}", fs=5.6)
ax.set_ylabel("mtDNA copies per diploid genome"); ax.set_title(f"Kidney mtDNA copy number (Nd1 + Nd4), n = {len(A)} rats", color=INK)
letter(fig, 0.005, 0.99, "A"); letter(fig, 0.445, 0.99, "B")
for e in ["png", "svg"]: fig.savefig(f"{O}/fig_mtdna_dpcr.{e}", dpi=300)
pd.DataFrame(rows).round(2).to_csv(f"{O}/fig_mtdna_dpcr_groups.csv", index=False); print("saved")
