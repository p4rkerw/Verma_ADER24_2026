"""[04_main_chromdisp.py, 2026-11-09: manuscript Figure 3; panels a and c use the CHASM chromosome dispersion calls (kidney_atlas_202/chasm_chromosome_dispersion);
 panel b (burden GSEA) stays on the CHASM wavelet SVD call set, as stated in the text]
Main human somatic CNA / DCLK1 figure (2026-11-06; user layout):
a: log2 O/E of nuclei with any CNA, cell type group x chromosome, kidney_atlas_202 (default SVD call set) [was panel d]
b: Hallmark GSEA for somatic CNA burden (quality-matched burden DE, burden_de/results_matched/gsea_hallmark.csv): NES, dot = FDR < 0.05
c: RNA dosage by chromosome (atlas multiome, whole-chromosome calls) [was panel e]
d: DCLK1 pseudobulk CPM per library (RNA store): PT_VCAM1 vs PCT (paired); PT (PCT+PST) Control vs CKD vs AKI (needle biopsies); FIB_VSMC_MC
   Control vs CKD vs AKI (needle biopsies); adventitial (cl6) vs interstitial (cl2) fibroblasts (paired); >= 20 nuclei per library x group
e: DCLK1 IHC (human kidney, 2 samples with clean IgG; sample SH24-37937 excluded: its IgG stains as much as DCLK1): tubules, interstitium, IgG
Output: figure_human_CNA_DCLK1_main.svg/png/pdf (+ copy in RAID25/figures as figure2_human_atlas_somatic_CNA_main)."""
import os, shutil, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon, mannwhitneyu
O = os.path.dirname(os.path.abspath(__file__)); K = "/mnt/h/scratch/kidney_atlas_202"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "svg.fonttype": "none", "axes.linewidth": 0.8})
LOSS, GAIN = "#2a73d9", "#e0474c"; W, Hh = 8.5, 11.69; fig = plt.figure(figsize=(W, Hh))
ax_ = lambda x, y, w, h: fig.add_axes([x / W, y / Hh, w / W, h / Hh])
def lab(x, y, s): fig.text(x / W, y / Hh, s.upper(), fontsize=12, fontweight="bold", fontfamily=["Arial", "Helvetica", "DejaVu Sans"], va="top")   # manuscript style: capital Arial Bold 12 pt
cmap = LinearSegmentedColormap.from_list("cna", [LOSS, "#f1efed", GAIN]); cmap.set_bad("#dcdad6")
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
# ---- a
t = pd.read_csv(f"{O}/oe_celltype_chrom_chromdisp.csv")   # atlas cell types (06_oe_celltype.py)
order = t.groupby("celltype").log2_oe.mean().sort_values(ascending=False).index.tolist(); M = t.pivot(index="celltype", columns="chrom", values="log2_oe").reindex(index=order, columns=CH)
LY = pd.read_csv(f"{O}/loy_oe_celltype.csv").set_index("celltype").log2_oe.reindex(order)   # loss of Y: library-adjusted log2 O/E, XY nuclei
Mv = np.c_[M.values, np.full(len(order), np.nan), LY.values]                              # gap column, then Y
a = ax_(0.95, 8.25, 3.05, 2.95); im = a.imshow(np.ma.masked_invalid(Mv), cmap=cmap, vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
a.add_patch(matplotlib.patches.Rectangle((len(CH) - 0.5, -0.5), 1, len(order), facecolor="white", edgecolor="none", zorder=2))
a.set_xticks(list(range(len(CH))) + [len(CH) + 1], [c.replace("chr", "") for c in CH] + ["Y"], fontsize=5.5); a.set_yticks(range(len(order)), order, fontsize=7)
a.set_xlabel("Chromosome (Y = loss of Y, XY nuclei)")
a.set_title(f"Somatic CNA, kidney atlas (CHASM chromosome dispersion)\n(202 libraries, {int(t.groupby('celltype').n.first().sum()):,} nuclei)", fontsize=8.5)
for s in a.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, cax=ax_(4.1, 8.45, 0.09, 2.5)); cb.ax.tick_params(labelsize=6); cb.set_label("log2 O/E CNA nuclei\n(same library, chrom, depth bin)", fontsize=6)
lab(0.1, 11.55, "a")
# ---- b
G = pd.read_csv(f"{K}/burden_de/results_matched/gsea_hallmark.csv"); ov = G[G.celltype == "OVERALL"]
nsig = G[(G.padj < 0.05) & (G.celltype != "OVERALL")].groupby("pathway").size()
paths = ov[ov.padj < 0.05].sort_values("NES", ascending=False).pathway.head(14).tolist(); paths += [p for p in nsig[nsig >= 4].index if p not in paths]
cols = ["OVERALL"] + sorted([c for c in G.celltype.unique() if c != "OVERALL"], key=lambda c: -(G[(G.celltype == c) & G.pathway.isin(paths)].NES.mean()))
N = G.pivot(index="pathway", columns="celltype", values="NES").reindex(index=paths, columns=cols); Q = G.pivot(index="pathway", columns="celltype", values="padj").reindex(index=paths, columns=cols)
b = ax_(6.35, 8.25, 1.85, 2.95); im2 = b.imshow(N.values, cmap=cmap, vmin=-2.5, vmax=2.5, aspect="auto", interpolation="nearest")
yy, xx = np.where(Q.values < 0.05); b.scatter(xx, yy, s=4, color="#1f1e1b", lw=0)
b.set_yticks(range(len(paths)), [p.replace("HALLMARK_", "").replace("_", " ").lower() for p in paths], fontsize=6)
b.set_xticks(range(len(cols)), [c if c != "OVERALL" else "ALL (meta)" for c in cols], fontsize=5.5, rotation=90)
b.set_title("Hallmark pathways vs somatic CNA burden\n(quality-matched DE; CHASM wavelet SVD calls)", fontsize=8.5)
for s in b.spines.values(): s.set_visible(False)
cb2 = fig.colorbar(im2, cax=ax_(8.3, 8.45, 0.09, 2.5)); cb2.ax.tick_params(labelsize=6); cb2.set_label("NES (dot: FDR < 0.05)", fontsize=6.5)
lab(4.75, 11.55, "b")
# ---- c
P = pd.read_csv(f"{O}/dosage_by_chrom_chromdisp.csv"); c = ax_(0.95, 6.25, 7.1, 1.15); xs = {c_: i for i, c_ in enumerate(CH)}
for ty, col, off in [("loss", LOSS, -0.12), ("gain", GAIN, 0.12)]:
    for _, r in P[P.type == ty].iterrows():
        sig = r.padj < 0.05; c.scatter(xs[r.chrom_name] + off, r["mean"], s=22, facecolor=col if sig else "white", edgecolor=col, lw=1, zorder=3)
c.axhline(0, color="#888", lw=0.8); c.axhline(-1, color=LOSS, ls="--", lw=1); c.axhline(np.log2(1.5), color=GAIN, ls="--", lw=1)
c.set_xticks(range(len(CH)), [x.replace("chr", "") for x in CH]); c.set_ylabel("Mean RNA log2 shift,\ncis-chromosome genes"); c.set_xlabel("Chromosome", labelpad=1)
c.spines[["top", "right"]].set_visible(False); c.grid(axis="y", color="#eee"); c.set_xlim(-0.7, len(CH) - 0.3)
c.legend(handles=[Line2D([], [], marker="o", ls="", color=LOSS, label="Loss nuclei"), Line2D([], [], marker="o", ls="", color=GAIN, label="Gain nuclei"),
                  Line2D([], [], marker="o", ls="", mfc="white", mec="#777", label="padj ≥ 0.05"), Line2D([], [], ls="--", color="#777", label="Expected (½ or 3/2 copies)")],
         ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.98), frameon=False, fontsize=7)
lab(0.1, 7.75, "c")
# ---- d
D = pd.read_csv(f"{O}/dclk1_pseudobulk.csv"); D = D[D.n >= 20].copy(); D["cpm"] = 1e6 * D.dclk1 / D.tot
meta = pd.read_csv(f"{K}/data/local_copies/clinical_meta.csv"); meta["lib2"] = meta.library_id.astype(str)
kp = pd.read_csv("/mnt/z/KPMP_snATAC_multiome/metadata/prepared_packages.csv").drop_duplicates("package").set_index("package")
meta["needle"] = meta.lib2.isin(kp.index[kp["Sample Type"] == "Percutaneous Needle Biopsy"]); D = D.merge(meta[["lib2", "tissue_category", "needle"]], on="lib2", how="left")
l2 = lambda v: np.log2(v + 1)
fp = lambda p: f"{p:.2f}" if p >= 0.01 else f"{p:.0e}"
def paired_panel(ax, g1, g2, n1, n2, col, title):
    w = D[D.group.isin([g1, g2])].pivot(index="lib2", columns="group", values="cpm").dropna(); lr = l2(w[g1]) - l2(w[g2])
    for _, r in w.iterrows(): ax.plot([0, 1], [l2(r[g2]), l2(r[g1])], color="#bbb", lw=0.5, zorder=1)
    ax.scatter(np.zeros(len(w)) + np.random.default_rng(1).uniform(-.06, .06, len(w)), l2(w[g2]), s=6, color="#8a8984", zorder=2)
    ax.scatter(np.ones(len(w)) + np.random.default_rng(2).uniform(-.06, .06, len(w)), l2(w[g1]), s=6, color=col, zorder=2)
    ax.set_xticks([0, 1], [n2, n1]); ax.set_xlim(-0.4, 1.4); ax.set_title(f"{title}\n{len(w)} libraries, paired p = {fp(wilcoxon(lr).pvalue)}", fontsize=7)
def cat_panel(ax, g, col, title):
    x = D[(D.group == g) & D.needle] if g != "PT" else None
    if g == "PT":
        y = D[D.group.isin(["PCT", "PST"]) & D.needle].groupby(["lib2", "tissue_category"]).agg(d=("dclk1", "sum"), t=("tot", "sum")).reset_index(); y["cpm"] = 1e6 * y.d / y.t; x = y
    cats = ["Control", "CKD", "AKI"]; vals = [l2(x[x.tissue_category == k].cpm).values for k in cats]
    bp = ax.boxplot(vals, positions=range(3), widths=0.55, showfliers=False, patch_artist=True, medianprops=dict(color="#1f1e1b"))
    for p_, cc in zip(bp["boxes"], ["#d9d7d2", col, col]): p_.set_facecolor(cc); p_.set_alpha(0.55)
    for i, v in enumerate(vals): ax.scatter(i + np.random.default_rng(i).uniform(-.12, .12, len(v)), v, s=5, color="#555", zorder=3)
    ps = [mannwhitneyu(vals[i], vals[0]).pvalue for i in (1, 2)]
    ax.set_xticks(range(3), [f"{k}\n(n={len(v)})" for k, v in zip(cats, vals)], fontsize=6); ax.set_title(f"{title}\nvs Control: CKD {fp(ps[0])}, AKI {fp(ps[1])}", fontsize=6.8)
specs = [("pair", "PT_VCAM1", "PCT", "PT_VCAM1", "PCT", "#c2410c", "Injured (PT_VCAM1) vs healthy PT"),
         ("cat", "PT", None, None, None, "#c2410c", "PT (PCT+PST), needle biopsies"),
         ("cat", "FIB_VSMC_MC", None, None, None, "#7a5195", "FIB/VSMC/MC, needle biopsies")]   # adventitial vs interstitial subpanel dropped (user)
for i, sp in enumerate(specs):
    ax = ax_(0.95 + i * 2.55, 3.95, 1.85, 1.45)
    if sp[0] == "pair": paired_panel(ax, sp[1], sp[2], sp[3], sp[4], sp[5], sp[6])
    else: cat_panel(ax, sp[1], sp[5], sp[6])
    ax.spines[["top", "right"]].set_visible(False); ax.tick_params(labelsize=6)
    if i == 0: ax.set_ylabel("DCLK1, log2(CPM + 1)\n(pseudobulk per library)", fontsize=7)
lab(0.1, 5.85, "d")
# ---- e: co-registered DCLK1 / IgG isotype serial sections, user-selected regions (ihc/04_register_boxes.py; identical field, size, orientation)
import csv
REG = {r["box"]: r for r in csv.DictReader(open(f"{O}/ihc/boxes/registration.csv"))}
pairs = [("KYCM_Tubules_0", "Sample 1"), ("TN_Tubules_1", "Sample 2")]
for r, (bid, samp) in enumerate(pairs):
    um = float(REG[bid]["size_um"])
    for cidx, k in enumerate(["DCLK1", "IgG"]):
        img = plt.imread(f"{O}/ihc/boxes/{bid}_{k}.jpg"); ax = ax_(1.05 + r * 3.55 + cidx * 1.72, 1.55, 1.65, 1.65); ax.imshow(img); ax.set_xticks([]); ax.set_yticks([])
        n = img.shape[1]; L = 100 / um * n; ax.plot([n * 0.95 - L, n * 0.95], [n * 0.94, n * 0.94], color="white", lw=2.2)
        ax.set_title(("DCLK1" if k == "DCLK1" else "IgG isotype") + f"\n{samp}", fontsize=7.5)
fig.text(1.05 / W, 1.32 / Hh, "Co-registered serial sections (identical fields, user-selected regions); DAB with hematoxylin; scale bars 100 µm (field 893 and 435 µm).\n"
         "A third sample is not shown: its IgG isotype control stains tubules and stroma as strongly as DCLK1 (non-specific).", fontsize=6.3, color="#555", va="top")
lab(0.1, 3.55, "e")
for e in ("svg", "png", "pdf"): fig.savefig(f"{O}/figure_human_CNA_DCLK1_main_chromdisp.{e}", dpi=300, bbox_inches="tight", pad_inches=0.1)
for e in ("svg", "png"): shutil.copy(f"{O}/figure_human_CNA_DCLK1_main_chromdisp.{e}", f"/mnt/h/scratch/RAID25/manuscript/figures_fixed_2026-11-09/figure3_human_atlas_somatic_CNA_main.{e}")
print("saved")
