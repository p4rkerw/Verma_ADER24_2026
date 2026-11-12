"""New supplementary panels for the 2026-11-12 manuscript (Supplemental Figs 1, 4, 5, 8, 9, 13).
Writes PNGs to ./panels. Sources are listed per panel."""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.stats import spearmanr
for f in ("arial.ttf", "arialbd.ttf"):
    fm.fontManager.addfont(f"/mnt/c/Windows/Fonts/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
R = "/mnt/h/scratch/RAID25"; H = "/mnt/h/scratch"; O = os.path.join(os.path.dirname(os.path.abspath(__file__)), "panels")
os.makedirs(O, exist_ok=True)
BLUE, RED, GREY = "#2b6cb0", "#c0392b", "#9aa0a6"
def save(fig, n): fig.savefig(f"{O}/{n}.png", dpi=300, bbox_inches="tight"); plt.close(fig); print(n)

# ---- S1: ITAL vs TAL (paired pseudobulk, ADER24; manuscript/checks/ipt_vs_pt.R)
de = pd.read_csv(f"{R}/manuscript/checks/ipt_vs_pt_de.csv.gz"); de = de[de.contrast == "ITAL_vs_TAL"].dropna(subset=["padj"])
gs = pd.read_csv(f"{R}/manuscript/checks/ipt_vs_pt_gsea.csv"); gs = gs[(gs.contrast == "ITAL_vs_TAL") & (gs.padj < 0.05)].sort_values("NES")
fig, ax = plt.subplots(figsize=(3.2, 3.0))
y = -np.log10(de.padj.clip(lower=1e-50)); sig = de.padj < 0.05
ax.scatter(de.log2FoldChange[~sig], y[~sig], s=2, c=GREY, lw=0, rasterized=True)
ax.scatter(de.log2FoldChange[sig], y[sig], s=2, c=np.where(de.log2FoldChange[sig] > 0, RED, BLUE), lw=0, rasterized=True)
lab = {"Dclk1": (-40, 18), "Umod": (4, 3), "Slc12a1": (4, 3), "Tgfb2": (4, 3), "Cd44": (6, 10), "Spp1": (6, -12)}
for g in lab:
    r = de[de.gene == g]
    if len(r):
        r = r.iloc[0]; yy = -np.log10(max(r.padj, 1e-50))
        ax.scatter(r.log2FoldChange, yy, s=10, facecolor="none", edgecolor="k", lw=0.6)
        ax.annotate(g, (r.log2FoldChange, yy), xytext=lab[g], textcoords="offset points", fontsize=7, fontstyle="italic", arrowprops=dict(arrowstyle="-", lw=0.4),
                    fontweight="bold" if g == "Dclk1" else "normal")
ax.axvline(0, c="k", lw=0.4, ls=":"); ax.set_xlim(-8, 8)
ax.set_xlabel("log2 fold change, ITAL vs TAL"); ax.set_ylabel("−log10 adjusted P")
ax.set_title(f"ITAL vs TAL (13 rats; {sig.sum():,} genes FDR < 0.05)", fontsize=8)
save(fig, "S1A_ital_volcano")
fig, ax = plt.subplots(figsize=(3.6, 4.2))
lbl = gs.pathway.str.replace("HALLMARK_", "").str.replace("_", " ").str.lower().str.replace("tnfa", "TNFα").str.replace("nfkb", "NF-κB") \
    .str.replace("epithelial mesenchymal transition", "EMT").str.replace("p53", "p53").str.replace("il6 jak stat3", "IL6–JAK–STAT3") \
    .str.replace("il2 stat5", "IL2–STAT5").str.replace("myc", "MYC").str.replace("kras", "KRAS").str.replace("uv", "UV") \
    .str.replace("tgf beta", "TGF-β").str.replace("wnt beta catenin", "WNT–β-catenin").str.replace(" v1", " V1").str.replace(" dn", " down")
ax.barh(range(len(gs)), gs.NES, color=np.where(gs.NES > 0, RED, BLUE), height=0.7)
ax.set_yticks(range(len(gs))); ax.set_yticklabels(lbl, fontsize=7); ax.axvline(0, c="k", lw=0.5)
ax.set_xlabel("NES (Hallmark, ITAL vs TAL)"); ax.set_title("Pathways at FDR < 0.05", fontsize=8)
save(fig, "S1B_ital_gsea")

# ---- S4: rat chrY RNA in LOY nuclei (chasm/chrY_rat; explorer data_ws)
W = f"{R}/chasm/explorer/data_ws"
rc = pd.read_csv(f"{W}/ws_chry_rna_call.csv"); rc = rc[rc.call.isin(["XY", "LOY", "GOY"])]
fig, ax = plt.subplots(figsize=(3.0, 2.6)); w = 0.36
for i, (st, col) in enumerate([("ADER24", BLUE), ("RAID25", "#6b7280")]):
    x = rc[rc.study == st].set_index("call").reindex(["XY", "LOY", "GOY"])
    xs = np.arange(3) + (i - 0.5) * w
    ax.bar(xs, x.log2_obs_exp, w, color=col, label={"ADER24": "DEFND-seq (ADER24)", "RAID25": "Multiome (RAID25)"}[st])
    ax.errorbar(xs, x.log2_obs_exp, yerr=[x.log2_obs_exp - x.lo, x.hi - x.log2_obs_exp], fmt="none", ecolor="k", lw=0.6, capsize=1.5)
    for xx, n in zip(xs, x.n): ax.text(xx, 0.08, f"{int(n):,}", ha="center", fontsize=6, rotation=90, va="bottom")
ax.axhline(0, c="k", lw=0.5); ax.set_xticks(range(3)); ax.set_xticklabels(["XY", "Loss of Y", "Gain of Y"])
ax.set_ylabel("chrY RNA, log2 observed / expected"); ax.legend(frameon=False, fontsize=7, loc="upper right"); ax.set_ylim(-1.0, 0.9)
save(fig, "S4A_rat_chrY_rna_by_call")
rr = pd.read_csv(f"{W}/ws_chry_rna_ratio.csv")
fig, ax = plt.subplots(figsize=(3.0, 2.6))
for st, col in [("ADER24", BLUE), ("RAID25", "#6b7280")]:
    x = rr[rr.study == st].sort_values("dna_bin_mid")
    ax.errorbar(x.dna_bin_mid, x.log2_obs_exp, yerr=[x.log2_obs_exp - x.lo, x.hi - x.log2_obs_exp], marker="o", ms=3, lw=0.8, color=col, capsize=1.5,
                label={"ADER24": "DEFND-seq", "RAID25": "Multiome"}[st])
ax.axhline(0, c="k", lw=0.5); ax.set_xlabel("chrY DNA, log2 observed / expected (bin midpoint)"); ax.set_ylabel("chrY RNA, log2 observed / expected")
ax.legend(frameon=False, fontsize=7)
save(fig, "S4B_rat_chrY_rna_vs_dna")

# ---- S5: rat LOY by cell type (relative to the study-wide called rate among testable male nuclei)
ct = pd.read_csv(f"{W}/ws_chry_celltype.csv")
fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.2), sharey=False)
for ax, (st, ttl) in zip(axes, [("ADER24", "DEFND-seq (ADER24)"), ("RAID25", "Multiome (RAID25)")]):
    x = ct[(ct.study == st) & (ct.n_testable >= 100) & (ct.celltype != "ALL")].copy()
    tot = (x.loy_called_pct * x.n_testable).sum() / x.n_testable.sum()
    allx = ct[(ct.study == st) & (ct.celltype != "ALL")]; tot = (allx.loy_called_pct * allx.n_testable).sum() / allx.n_testable.sum()
    x["oe"] = x.loy_called_pct / tot; x = x.sort_values("oe")
    ax.barh(x.celltype, np.log2(x.oe.clip(lower=1 / 16)), color=np.where(x.oe > 1, RED, BLUE), height=0.7)
    ax.axvline(0, c="k", lw=0.5); ax.set_xlabel("log2 LOY rate / all male nuclei"); ax.set_title(f"{ttl}; LOY {tot:.2f}% called", fontsize=8)
    ax.tick_params(axis="y", labelsize=6.5)
save(fig, "S5_rat_loy_by_celltype")

# ---- S8: rat DEFND-seq vs multiome chromosome-level variability and GC
gc = pd.read_csv(f"{R}/chasm/gc_model/gc_per_bin_exact.csv").groupby("chrom").gc.mean()
sp = pd.read_csv(f"{R}/chasm/defnd_fix/variance/chrom_spread_rat_by_chrom.csv").set_index("chrom"); sp["gc"] = gc.reindex(sp.index) * 100
rho = spearmanr(sp.gc, sp.ratio_DEFND_vs_Multiome)[0]
fig, ax = plt.subplots(figsize=(3.0, 2.7))
ax.scatter(sp.gc, sp.ratio_DEFND_vs_Multiome, s=14, c=np.where(sp.index.isin(["chr10", "chr12"]), RED, "k"))
for c, r in sp.iterrows(): ax.annotate(c.replace("chr", ""), (r.gc, r.ratio_DEFND_vs_Multiome), xytext=(3, 1), textcoords="offset points", fontsize=6.5)
ax.axhline(1, c=GREY, lw=0.6, ls="--"); ax.set_xlabel("Chromosome GC content (%)"); ax.set_ylabel("Copy-number SD, DEFND-seq / multiome")
ax.set_title(f"Spearman ρ = {rho:.2f}", fontsize=8)
save(fig, "S8A_rat_variance_vs_gc")
lb = pd.read_csv(f"{R}/chasm/defnd_fix/variance/chrom_spread_rat_by_library.csv")
fig, ax = plt.subplots(figsize=(3.0, 2.7))
for i, (col, ttl) in enumerate([("real_excess_sd", "all chromosomes"), ("real_excl1012_excess_sd", "excluding chr10, 12")]):
    for j, (a, c) in enumerate([("DEFND-seq", BLUE), ("Multiome", "#6b7280")]):
        v = lb[lb.assay == a][col]; xx = i * 2.6 + j
        ax.scatter(np.full(len(v), xx) + np.random.default_rng(1).uniform(-0.15, 0.15, len(v)), v, s=9, c=c, alpha=0.8)
        ax.hlines(v.median(), xx - 0.3, xx + 0.3, color="k", lw=1); ax.text(xx, v.max() + 0.03, f"{v.median():.2f}", ha="center", fontsize=6.5)
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels(["DEFND", "Multiome", "DEFND", "Multiome"])
ax.text(0.5, -0.22, "all chromosomes", transform=ax.get_xaxis_transform(), ha="center", fontsize=7)
ax.text(3.1, -0.22, "excl. chr10, 12", transform=ax.get_xaxis_transform(), ha="center", fontsize=7)
ax.set_ylabel("Excess copy-number SD per library\n(no-call nuclei, above counting noise)")
save(fig, "S8B_rat_excess_sd_by_library")

# ---- S9: human sub-chromosomal losses >= 20 Mb, cis RNA (kidney_atlas_202/wavelet/calibration)
rd = pd.read_csv(f"{H}/kidney_atlas_202/wavelet/calibration/rna_dosage_celltype_summary_svd.csv")
rd = rd[(rd.chrset == "autosomes") & rd.cls.isin(["loss sub >=20Mb", "loss whole z-pass"])]
pv = rd.pivot(index="celltype", columns="cls", values="log2OE").sort_values("loss sub >=20Mb")
nn = rd[rd.cls == "loss sub >=20Mb"].set_index("celltype").n
fig, ax = plt.subplots(figsize=(3.6, 3.4)); yy = np.arange(len(pv))
ax.barh(yy + 0.2, pv["loss sub >=20Mb"], 0.4, color=BLUE, label="sub-chromosomal loss ≥ 20 Mb")
if "loss whole z-pass" in pv: ax.barh(yy - 0.2, pv["loss whole z-pass"], 0.4, color="#93c5fd", label="whole-chromosome loss")
ax.set_yticks(yy); ax.set_yticklabels([f"{c} ({nn.get(c, 0):,})" for c in pv.index], fontsize=6.5)
ax.axvline(-1, c="k", lw=0.6, ls="--"); ax.axvline(0, c="k", lw=0.5)
ax.set_xlabel("cis RNA, log2 observed / expected"); ax.legend(frameon=False, fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 1.0))
save(fig, "S9_human_subchrom_rna")

# ---- S13: mouse adenine snRNA (MAID26/single_cell/tables)
M = f"{H}/MAID26/single_cell/tables"
dm = pd.read_csv(f"{M}/dclk1_expression_per_mouse.csv"); dm = dm[dm.group.isin(["control", "adenine"])]
order = ["healthy PT", "IPT", "FIB", "MYOFIB"]
fig, axes = plt.subplots(1, 2, figsize=(5.6, 2.6))
for ax, (col, yl) in zip(axes, [("pct_pos", "Dclk1+ nuclei (%)"), ("CPM", "Dclk1 counts per million")]):
    for i, t in enumerate(order):
        for j, (g, c) in enumerate([("control", GREY), ("adenine", RED)]):
            v = dm[(dm.type == t) & (dm.group == g)][col]
            if not len(v): continue
            xx = i + (j - 0.5) * 0.36
            ax.bar(xx, v.mean(), 0.34, color=c, alpha=0.5, label=g if i == 0 else None)
            ax.scatter(np.full(len(v), xx), v, s=7, c=c, edgecolor="k", lw=0.3, zorder=3)
    ax.set_xticks(range(len(order))); ax.set_xticklabels(["PT", "IPT", "FIB", "MYOFIB"]); ax.set_ylabel(yl)
axes[0].legend(frameon=False, fontsize=7)
save(fig, "S13A_mouse_dclk1_per_mouse")
mk = pd.read_csv(f"{M}/celltype_markers_all.csv"); mk = mk[mk.gene.isin(["Dclk1", "Dcdc2a"])]
pv = mk.pivot(index="cell_type", columns="gene", values="pct_in") * 100
pv = pv.loc[pv.max(axis=1).sort_values().index]
fig, ax = plt.subplots(figsize=(3.2, 4.0)); yy = np.arange(len(pv))
ax.barh(yy + 0.2, pv.Dclk1, 0.4, color=RED, label="Dclk1"); ax.barh(yy - 0.2, pv.Dcdc2a, 0.4, color="#6d28d9", label="Dcdc2a")
ax.set_yticks(yy); ax.set_yticklabels(pv.index, fontsize=6.5); ax.set_xlabel("Nuclei expressing (%), all mice")
ax.legend(frameon=False, fontsize=7, loc="lower right")
save(fig, "S13B_mouse_dclk1_dcdc2a_by_celltype")
