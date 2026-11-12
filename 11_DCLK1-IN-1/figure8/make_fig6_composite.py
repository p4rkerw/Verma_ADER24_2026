"""Figure 6 (RAID25: DCLK1-IN-1 vs vehicle in adenine CKD), redrawn as one harmonized composite (A4 width 180 mm).
A  design schematic + kidney photos (images extracted from the original figure6_RAID25.svg -> assets/)
B  body weight during dosing (mean ± SEM, thin lines = rats); linear mixed model BW ~ day * group + (1 | rat)
C  serum creatinine at endpoint; D  bilateral kidney weight / body weight (day 6); Mann-Whitney (as in the original)
   (RAID-2025_BW_KD.xlsx)
E  bulk RNA-seq Hallmark GSEA (12 kidneys; FDR < 0.05)
F  Hallmark NES matrix: bulk, IPT2, FIB (snRNA 3 v 3, with and without vehicle rat A01); rows = bulk FDR < 0.05 or robust
   in IPT2/FIB snRNA (FDR < 0.05 with and without A01)
G  IPT2 (injured PT) marker program: per-kidney bulk score and per-marker bulk vs within-IPT2 snRNA log2FC
H  ligand expression between FIB and IPT2 (Xenium CKD-defined interactions): FIB -> IPT2 ligands (snRNA within FIB) and
   IPT2 -> FIB ligands (snRNA within IPT2), each with bulk log2FC
Output: figure6_RAID25_redrawn.png/.svg/.pdf (this folder)
"""
import time, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from PIL import Image
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf

R = "/mnt/h/scratch/RAID25"; F = f"{R}/chasm/cna_analysis/v1_working/factor_de"; X = f"{R}/ader24_xenium"; O = f"{R}/figures/figure6_RAID25_updates"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
C_VEH, C_DIN, UP, DN, C_SN, C_BULK = "#2a78d6", "#1baf7a", "#e34948", "#2a78d6", "#6250d6", "#8a8984"
DIV = LinearSegmentedColormap.from_list("div", ["#184f95", "#6da7ec", "#f0efec", "#ee8a7f", "#b8302f"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5,
                     "ytick.labelsize": 6.5, "axes.edgecolor": MUTED, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.fontsize": 6.5, "svg.fonttype": "none", "pdf.fonttype": 42})
mm = 1 / 25.4
fig = plt.figure(figsize=(180 * mm, 252 * mm))
def letter(ax, s, dx=-0.0, dy=0.0):
    ax.text(dx, 1 + dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
def box(ax): ax.grid(axis="y", color=GRID, lw=0.4); ax.set_axisbelow(True)
VEH, DIN = ["A01", "B02", "C03", "D04", "E05", "F06"], ["G07", "H08", "I09", "J10", "K11", "L12"]

# ---------- A ----------
axA = fig.add_axes([0.05, 0.855, 0.93, 0.135]); axA.axis("off"); axA.set_xlim(0, 100); axA.set_ylim(0, 30)
rat = Image.open(f"{O}/assets/img0.png"); axA.imshow(rat, extent=(0, 13, 6, 21), zorder=1)
axA.text(6.5, 3.5, "12 male rats", ha="center", fontsize=7)
steps = [(15, 31, "0.5% adenine diet", "4 weeks"), (32, 46, "control diet", "2 weeks"), (47, 63, "vehicle (DMSO) or\nDCLK1-IN-1 10 mg/kg", "6 doses / 2 weeks")]
for a, b, t1, t2 in steps:
    axA.annotate("", xy=(b, 13.5), xytext=(a, 13.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0, mutation_scale=8))
    axA.text((a + b) / 2, 15.2, t1, ha="center", va="bottom", fontsize=7); axA.text((a + b) / 2, 11.8, t2, ha="center", va="top", fontsize=6.5, color=INK2)
veh = Image.open(f"{O}/assets/img2.jpg"); din = Image.open(f"{O}/assets/img1.jpg").crop((195, 335, 405, 492))
for x0, im, lab, col in [(65, veh, "Vehicle (n = 6)", C_VEH), (83, din, "DCLK1-IN-1 (n = 6)", C_DIN)]:
    axA.imshow(im, extent=(x0, x0 + 16.5, 3, 25.5), aspect="auto", zorder=1)
    axA.add_patch(Rectangle((x0, 3), 16.5, 22.5, fill=False, ec=col, lw=1.6))
    axA.text(x0 + 8.25, 27, lab, ha="center", fontsize=7.5, color=INK, fontweight="bold")
letter(axA, "A", dx=0.0, dy=-0.05)

# ---------- B-D ----------
ph = pd.read_excel(f"{R}/RAID-2025_BW_KD.xlsx"); ph["grp"] = np.where(ph.Group == "DMSO", "Vehicle", "DCLK1-IN-1")
days = [f"BW_g_D{i}" for i in range(1, 7)]
axB = fig.add_axes([0.08, 0.67, 0.38, 0.14])
long = ph.melt(id_vars=["animal_id", "grp"], value_vars=days, var_name="day", value_name="bw"); long["day"] = long.day.str[-1].astype(int)
for (rid, grp), d in long.groupby(["animal_id", "grp"]): axB.plot(d.day, d.bw, color=C_VEH if grp == "Vehicle" else C_DIN, lw=0.4, alpha=0.3)
for grp, col, off in [("Vehicle", C_VEH, -0.06), ("DCLK1-IN-1", C_DIN, 0.06)]:
    s = long[long.grp == grp].groupby("day").bw.agg(["mean", "sem"])
    axB.errorbar(s.index + off, s["mean"], yerr=s["sem"], color=col, lw=1.4, marker="o", ms=3.2, capsize=1.8, elinewidth=0.8, label=grp)
long["din"] = (long.grp == "DCLK1-IN-1").astype(int)
mfit = smf.mixedlm("bw ~ day * din", long, groups=long.animal_id).fit(); p_int = mfit.pvalues["day:din"]
axB.set_xlabel("dosing day"); axB.set_ylabel("body weight (g)"); axB.set_xticks(range(1, 7)); box(axB)
axB.legend(frameon=False, loc="lower left"); axB.set_title("Body weight during dosing", loc="left")
axB.text(0.98, 0.97, f"mean ± SEM; day × treatment\nmixed model p = {p_int:.2f}", transform=axB.transAxes, ha="right", va="top", fontsize=6.3, color=INK2)
letter(axB, "B", dx=-0.12, dy=0.03)
for k, (col_, ylab, ttl, lt) in enumerate([("endpoint_serum_creatinine_mg_dL", "creatinine (mg/dL)", "Serum creatinine", "C"),
                                           ("kw_bw", "kidney / body weight (%)", "Kidney weight", "D")]):
    ph["kw_bw"] = ph.bilateral_kidney_weight_gr / ph.BW_g_D6 * 100
    ax = fig.add_axes([0.58 + k * 0.23, 0.67, 0.16, 0.14])
    for j, (grp, col) in enumerate([("Vehicle", C_VEH), ("DCLK1-IN-1", C_DIN)]):
        v = ph[ph.grp == grp][col_]
        ax.bar(j, v.mean(), width=0.6, color=col, alpha=0.3); ax.errorbar(j, v.mean(), yerr=v.sem(), color=col, capsize=2, lw=0.9)
        ax.scatter(j + np.linspace(-0.14, 0.14, len(v)), v, s=11, color=col, edgecolor="white", lw=0.4, zorder=3)
    p = mannwhitneyu(ph[ph.grp == "Vehicle"][col_], ph[ph.grp == "DCLK1-IN-1"][col_]).pvalue
    ax.set_xticks([0, 1], ["Vehicle", "DCLK1-IN-1"]); ax.set_ylabel(ylab); box(ax)
    ax.set_title(ttl, loc="left"); letter(ax, lt, dx=-0.3, dy=0.03)
    ax.text(0.5, 0.97, f"Mann–Whitney p = {p:.2f}", transform=ax.transAxes, ha="center", va="top", fontsize=6.3, color=INK2)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.12)

# ---------- E (bulk NES bars) + F (snRNA dot matrix), shared pathway rows ----------
nice = lambda p: p.replace("HALLMARK_", "").replace("_", " ").replace("EPITHELIAL MESENCHYMAL TRANSITION", "EMT").title() \
    .replace("Tnfa", "TNFα").replace("Nfkb", "NF-κB").replace("Il6 Jak Stat3", "IL6–JAK–STAT3").replace("Emt", "EMT").replace("Myc", "MYC") \
    .replace("Kras", "KRAS").replace("Uv ", "UV ").replace("Reactive Oxygen Species Pathway", "ROS Pathway").replace("Via", "via")
bg = pd.read_csv(f"{F}/bulk_gsea.csv.gz"); bh = bg[(bg.analysis == "bulk_6v6") & (bg.collection == "Hallmark")]
sg = pd.read_csv(f"{F}/gsea.csv.gz"); sg = sg[(sg.contrast == "treatment") & (sg.collection == "Hallmark")]
s0 = pd.read_csv(f"{F}/gsea_noA01.csv.gz"); s0 = s0[s0.collection == "Hallmark"]
COLS = [("IPT2", sg[sg.celltype == "IPT2"]), ("FIB", sg[sg.celltype == "FIB"])]   # all 6 rats
M = {k: d.set_index("pathway") for k, d in COLS}; B_ = bh.set_index("pathway")
rows = set(bh[bh.padj < 0.05].pathway)   # rows = bulk FDR < 0.05; snRNA columns show whether IPT2 / FIB move the same way
order = sorted(rows, key=lambda p: -B_.NES.get(p, 0))
y0, h0 = 0.375, 0.195
axE = fig.add_axes([0.2, y0, 0.12, h0])
for i, p in enumerate(order):
    r = B_.loc[p]; axE.barh(i, r.NES, color=UP if r.NES > 0 else DN, height=0.66)
axE.set_yticks(range(len(order)), [nice(p) for p in order]); axE.set_ylim(len(order) - 0.5, -0.5)
axE.axvline(0, color=INK, lw=0.6); axE.set_xlim(-3.5, 3.5); axE.set_xticks([-3, 0, 3]); axE.grid(axis="x", color=GRID, lw=0.4); axE.set_axisbelow(True)
axE.set_xlabel("bulk NES"); axE.set_title("Bulk RNA-seq\n(12 kidneys)", loc="center", fontsize=7)
letter(axE, "E", dx=-1.35, dy=0.05)
axF = fig.add_axes([0.335, y0, 0.075, h0]); nrm = TwoSlopeNorm(0, -3, 3)
for j, (k, _) in enumerate(COLS):
    for i, p in enumerate(order):
        if p not in M[k].index: continue
        r = M[k].loc[p]
        axF.scatter(j, i, s=4 + 9 * min(-np.log10(max(r.padj, 1e-6)), 6), c=[DIV(nrm(np.clip(r.NES, -3, 3)))], edgecolor=INK if r.padj < 0.05 else "none", lw=0.6)
axF.set_xticks(range(len(COLS)), [k for k, _ in COLS], fontsize=6.5); axF.xaxis.tick_top(); axF.set_yticks([])
axF.set_xlim(-0.6, len(COLS) - 0.4); axF.set_ylim(len(order) - 0.5, -0.5)
[s_.set_visible(False) for s_ in axF.spines.values()]; axF.tick_params(length=0)
axF.set_title("snRNA\n(3 v 3 rats)", loc="center", fontsize=7, pad=3); letter(axF, "F", dx=0.02, dy=0.09)
cax = fig.add_axes([0.345, y0 - 0.032, 0.055, 0.005]); cb = fig.colorbar(plt.cm.ScalarMappable(cmap=DIV, norm=nrm), cax=cax, orientation="horizontal")
cb.ax.tick_params(labelsize=5.8, length=2); cb.outline.set_linewidth(0.5); cb.set_ticks([-2, 0, 2]); cax.set_title("NES", fontsize=6.2, pad=2)
for v, lab in [(1.3, "FDR 0.05"), (3, "1e-3"), (6, "≤ 1e-6")]: axF.scatter([], [], s=4 + 9 * v, color=MUTED, label=lab)
axF.scatter([], [], s=25, facecolor="white", edgecolor=INK, lw=0.6, label="FDR < 0.05")
fig.legend(*axF.get_legend_handles_labels(), frameon=False, loc="upper left", bbox_to_anchor=(0.325, y0 - 0.043), ncol=2,
           labelspacing=0.5, handletextpad=0.2, columnspacing=0.6, fontsize=5.8)
fig.text(0.02, y0 - 0.092, "E–F: Hallmark GSEA, DCLK1-IN-1 vs vehicle; pathways at bulk FDR < 0.05. F: the same pathways in IPT2 and FIB snRNA pseudobulk (all 6 rats); color = direction.",
         fontsize=6, color=INK2)

# ---------- G IPT2 marker program shift ----------
# IPT2 markers = identity markers (IPT2 vs other nuclei, 22 rats) with IPT2 the highest-expressing celltype (results/ipt2_markers_din1.csv,
# 11_ipt2_markers_din1.py). Left: per-kidney bulk IPT2 marker score (mean z of log2 TPM across the 12 kidneys, markers with mean TPM >= 1),
# Welch t. Right: each IPT2 marker's bulk log2FC (12 kidneys) vs its log2FC within IPT2 nuclei (snRNA pseudobulk, 3 v 3).
from scipy.stats import ttest_ind
im = pd.read_csv(f"{X}/results/ipt2_markers_din1.csv").dropna(subset=["bulk_lfc", "sn_lfc"])
tpm = pd.read_csv(f"{F}/bulk_tpm_symbol.csv.gz").set_index("symbol")
top = [g_ for g_ in im[im.margin_vs_next > 0].gene if g_ in tpm.index and tpm.loc[g_].mean() >= 1]
lt = np.log2(tpm.loc[top] + 1); zz = lt.sub(lt.mean(1), axis=0).div(lt.std(1) + 1e-9, axis=0); score = zz.mean(0)
axG1 = fig.add_axes([0.5, y0 + 0.01, 0.09, h0 - 0.04])
for j, (grp_, col) in enumerate([(VEH, C_VEH), (DIN, C_DIN)]):
    v = score[grp_]; axG1.bar(j, v.mean(), width=0.62, color=col, alpha=0.3)
    axG1.scatter(j + np.linspace(-0.15, 0.15, len(v)), v, s=11, color=col, edgecolor="white", lw=0.4, zorder=3)
pG = ttest_ind(score[DIN], score[VEH], equal_var=False).pvalue
axG1.axhline(0, color=INK, lw=0.6); axG1.set_xticks([0, 1], ["Vehicle", "DCLK1-\nIN-1"], fontsize=5.5); box(axG1)
axG1.set_ylabel(f"IPT2 marker score (bulk, {len(top)} genes)"); axG1.set_xlim(-0.6, 1.6)
yl = axG1.get_ylim(); axG1.set_ylim(yl[0], yl[1] + 0.35)
axG1.plot([0, 1], [yl[1] + 0.12, yl[1] + 0.12], color=INK2, lw=0.6); axG1.text(0.5, yl[1] + 0.15, f"p = {pG:.3f}", ha="center", va="bottom", fontsize=6.2, color=INK2)
axG1.set_title("per kidney", loc="left", pad=3, fontsize=7); letter(axG1, "G", dx=-0.75, dy=0.06)
axG2 = fig.add_axes([0.685, y0 + 0.01, 0.29, h0 - 0.04])
axG2.scatter(im.bulk_lfc, im.sn_lfc.clip(-2.5, 2), s=5, color="#b9b8b3", lw=0, zorder=2)
hi = im[(im.bulk_p < 0.01) & (im.sn_p < 0.05) & (np.sign(im.bulk_lfc) == np.sign(im.sn_lfc))]
axG2.scatter(hi.bulk_lfc, hi.sn_lfc, s=10, color=C_SN, lw=0, zorder=3)
OFFS = {"Tead2": (3, 3), "Car3": (-4, 4), "Lama1": (4, -6), "Ect2": (-4, -9), "Draxin": (3, 2), "Ano5": (3, 2), "Scn5a": (4, -9), "Flnc": (3, -7)}
for r in hi.sort_values("bulk_p").head(8).itertuples():
    o = OFFS.get(r.gene, (3, 2)); axG2.annotate(r.gene, (r.bulk_lfc, r.sn_lfc), xytext=o, textcoords="offset points", fontsize=5.8, ha="right" if o[0] < 0 else "left")
axG2.axhline(0, color=INK, lw=0.6); axG2.axvline(0, color=INK, lw=0.6)
mb, ms = im.bulk_lfc.median(), im.sn_lfc.median()
axG2.axvline(mb, color=UP, lw=1, ls="--"); axG2.axhline(ms, color=UP, lw=1, ls="--")
axG2.set_xlim(-1.9, 0.9); axG2.set_ylim(-2.6, 2.0); axG2.grid(color=GRID, lw=0.4); axG2.set_axisbelow(True)
axG2.text(mb - 0.04, 1.9, f"bulk median {mb:+.2f}", color=UP, fontsize=5.8, ha="right", va="top", bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85))
axG2.text(-1.85, ms + 0.1, f"within-IPT2 median {ms:+.2f}", color=UP, fontsize=5.8, ha="left", va="bottom", bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.85))
axG2.set_xlabel("bulk log2FC (12 kidneys)"); axG2.set_ylabel("log2FC within IPT2 nuclei (3 v 3)")
axG2.set_title(f"per IPT2 marker (n = {len(im)})", loc="left", pad=3, fontsize=7)

# ---------- H ligands between FIB and IPT2 ----------
de = pd.read_csv(f"{F}/de_all.csv.gz", low_memory=False); de = de[de.contrast == "treatment"]
bd = pd.read_csv(f"{F}/bulk_de.csv.gz").dropna(subset=["symbol"]).sort_values("pvalue").drop_duplicates("symbol").set_index("symbol")
fl = pd.read_csv(f"{X}/results/sn_compare/fib_ligands_din1_targets.csv"); fl = fl[fl.target == "IPT2"].drop_duplicates("ligand")
fi = pd.read_csv(f"{X}/results/cellchat/focus_interactions.csv"); ii = fi[(fi.source == "IPT2") & (fi.target == "FIB")].copy()
ii["ligand"] = ii.interaction_name_2.str.split(" ").str[0]
st = ii.groupby("ligand").agg(up=("up_in_adenine", "any"), dn=("down_in_adenine", "any"), pathway=("pathway_name", "first")).reset_index()
def snv(g, ct):
    r = de[(de.gene == g) & (de.celltype == ct)]; return (r.log2FoldChange.iloc[0], r.pvalue.iloc[0]) if len(r) else (np.nan, np.nan)
H1 = pd.DataFrame([dict(ligand=r.ligand, pathway=r.pathway, sn=r.fib_lfc, snp=r.fib_p, bk=r.bulk_lfc, bkp=r.bulk_p, mark="▲") for r in fl.itertuples()])
H2 = pd.DataFrame([dict(ligand=r.ligand, pathway=r.pathway, sn=snv(r.ligand, "IPT2")[0], snp=snv(r.ligand, "IPT2")[1],
                        bk=bd.log2FoldChange.get(r.ligand, np.nan), bkp=bd.pvalue.get(r.ligand, np.nan), mark="▲" if r.up else ("▼" if r.dn else ""))
                   for r in st.itertuples()])
for k, (H, ttl, src, lt) in enumerate([(H1, "FIB → IPT2 ligands (snRNA within FIB)", "FIB", "H"), (H2, "IPT2 → FIB ligands (snRNA within IPT2)", "IPT2", "")]):
    H = H.sort_values("sn", ascending=False).reset_index(drop=True)
    ax = fig.add_axes([0.1 + k * 0.48, 0.058, 0.36, 0.19])
    for i, r in H.iterrows():
        ax.barh(i - 0.19, r.sn, height=0.36, color=C_SN, label=f"snRNA, within {src} (3 v 3)" if i == 0 else None)
        ax.barh(i + 0.19, r.bk, height=0.36, color=C_BULK, label="bulk (12 kidneys)" if i == 0 else None)
        for v, pv, dy in [(r.sn, r.snp, -0.19), (r.bk, r.bkp, 0.19)]:
            if pv < 0.05: ax.text(v + (0.03 if v >= 0 else -0.03), i + dy, "*", ha="left" if v >= 0 else "right", va="center", fontsize=8)
    ax.set_yticks(range(len(H)), [f"{r.ligand} {r.mark}".strip() for r in H.itertuples()]); ax.set_ylim(len(H) - 0.4, -0.6)
    ax.axvline(0, color=INK, lw=0.6); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
    ax.set_xlabel("log2FC, DCLK1-IN-1 vs vehicle"); ax.set_xlim(-1.2, 0.7)
    ax.set_title(ttl, loc="left")
    if lt: letter(ax, lt, dx=-0.17, dy=0.03)
fig.legend(handles=[Rectangle((0, 0), 1, 1, color=C_SN, label="snRNA, within the sending celltype (3 v 3 rats)"),
                    Rectangle((0, 0), 1, 1, color=C_BULK, label="bulk RNA-seq (12 kidneys)")], frameon=False, ncol=2, fontsize=6.5,
           loc="lower left", bbox_to_anchor=(0.1, 0.258))
fig.text(0.1, 0.004, "H: ligands of FIB ↔ IPT2 interactions detected on Xenium in CKD; ▲ gained in adenine vs control, ▼ lost. * p < 0.05.",
         fontsize=6, color=INK2)
for e_ in ("png", "svg", "pdf"):
    for _ in range(5):
        try: fig.savefig(f"{O}/figure6_RAID25_redrawn.{e_}", dpi=400); break
        except OSError: time.sleep(2)
print("wrote figure6_RAID25_redrawn; body weight day x treatment p =", round(p_int, 3))
print(H2.round(3).to_string(index=False))
