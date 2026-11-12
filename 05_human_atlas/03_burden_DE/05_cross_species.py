"""Hallmark pathways associated with somatic CNA in both human (kidney_atlas_99) and rat (RAID25 v1), by matched cell type.
Human: burden_de/results_matched/gsea_hallmark.csv (quality-matched burden dose, cis-masked; 16 cell types).
Rat A (primary, quality-matched, same idea as human): chasm/cna_analysis/v1_working/celltype_de/quality_matched/gsea.csv.gz,
  model matched, ranking all, RP genes included, scope joint_excl (FIB, MONO, IPT1, IPT2; loss cells vs matched neutral).
Rat B (all cell types, unmatched): celltype_de/cna_gsea.csv.gz, analysis cna_any (CNA cells vs neutral), ranking all, scope
  joint_excl; flagged when the same pathway also moves the same way in the rat quality_lowUMI analysis (low- vs high-UMI
  neutral cells, padj < 0.05), i.e. the rat signal may be nucleus quality.
Cell type pairs (rat -> human): PCT, PST, IPT1/IPT2/IPT3 -> PT_VCAM1, TAL/ITAL -> TAL, DCT1, DCT2/PC -> DCT2_PC, ICA, ICB, PODO,
  PEC, ENDO, FIB -> FIB_VSMC_MC, MONO, LYMPH -> TCELL.
Shared = padj < 0.05 in both, same NES sign; trend = nominal p < 0.05 in both, same sign.
Outputs: burden_de/cross_species/shared_pathways.csv, pair_concordance.csv; figures/cross_species_hallmark.png/.svg"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
sys.path.insert(0, "/mnt/h/scratch/kidney_atlas_202/scripts"); from style import DIV, INK, INK2, GRID
K = "/mnt/h/scratch/kidney_atlas_202/burden_de"; RT = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/celltype_de"
RES = os.environ.get("RES", "results_matched"); FS = "_nochaos" if "nochaos" in RES else ""
H = pd.read_csv(f"{K}/{RES}/gsea_hallmark.csv")[["celltype", "pathway", "NES", "pval", "padj"]]
qa = pd.read_csv(f"{RT}/quality_matched/gsea.csv.gz", low_memory=False)
qa = qa[(qa.collection == "Hallmark") & (qa.model == "matched") & (qa.ranking == "all") & (qa.rp_genes == "included") & (qa.scope == "joint_excl")]
qa = qa[["celltype", "pathway", "NES", "pval", "padj"]].assign(rat_set="matched")
cb = pd.read_csv(f"{RT}/cna_gsea.csv.gz", low_memory=False); cb = cb[(cb.collection == "Hallmark") & (cb.ranking == "all") & (cb.scope == "joint_excl")]
ql = cb[cb.analysis == "quality_lowUMI"][["celltype", "pathway", "NES", "padj"]].rename(columns={"NES": "NES_lowUMI", "padj": "padj_lowUMI"})
cb = cb[cb.analysis == "cna_any"][["celltype", "pathway", "NES", "pval", "padj"]].assign(rat_set="cna_any")
R = pd.concat([qa, cb]).merge(ql, on=["celltype", "pathway"], how="left")
PAIRS = {"PCT": "PCT", "PST": "PST", "IPT1": "PT_VCAM1", "IPT2": "PT_VCAM1", "IPT3": "PT_VCAM1", "TAL": "TAL", "ITAL": "TAL", "DCT1": "DCT1",
         "DCT2": "DCT2_PC", "PC": "DCT2_PC", "ICA": "ICA", "ICB": "ICB", "PODO": "PODO", "PEC": "PEC", "ENDO": "ENDO", "FIB": "FIB_VSMC_MC",
         "MONO": "MONO", "LYMPH": "TCELL"}
R["human_ct"] = R.celltype.map(PAIRS); R = R.dropna(subset=["human_ct"]).rename(columns={"celltype": "rat_ct"})
X = R.merge(H.rename(columns={"celltype": "human_ct", "NES": "NES_h", "pval": "p_h", "padj": "padj_h"}), on=["human_ct", "pathway"])
X["same_dir"] = np.sign(X.NES) == np.sign(X.NES_h)
X["shared"] = X.same_dir & (X.padj < 0.05) & (X.padj_h < 0.05); X["trend"] = X.same_dir & (X.pval < 0.05) & (X.p_h < 0.05)
X["rat_quality_flag"] = (X.padj_lowUMI < 0.05) & (np.sign(X.NES_lowUMI) == np.sign(X.NES))
X.to_csv(f"{K}/cross_species/all_pairs{FS}.csv", index=False)
S = X[X.shared | X.trend].sort_values(["rat_set", "human_ct", "rat_ct", "padj"])
S.to_csv(f"{K}/cross_species/shared_pathways{FS}.csv", index=False)
C = X.groupby(["rat_set", "rat_ct", "human_ct"]).apply(lambda d: pd.Series({"n_pathways": len(d), "spearman_NES": spearmanr(d.NES, d.NES_h)[0],
      "n_shared_fdr": int(d.shared.sum()), "n_trend": int(d.trend.sum()), "n_opposite_fdr": int(((~d.same_dir) & (d.padj < 0.05) & (d.padj_h < 0.05)).sum())}), include_groups=False).reset_index()
C.to_csv(f"{K}/cross_species/pair_concordance{FS}.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print(C.round(3).to_string(index=False))
print(S[["rat_set", "rat_ct", "human_ct", "pathway", "NES", "padj", "NES_h", "padj_h", "shared", "rat_quality_flag"]].round(4).to_string(index=False))
# figure: pathways shared (FDR both) in >= 1 pair; columns = pairs with >= 1 shared; cells show human | rat NES as split squares
X["hit"] = X.shared | X.trend
F = X[X.pathway.isin(X[X.hit].pathway.unique())].copy()
F["pair"] = F.rat_set.map({"matched": "", "cna_any": ""}) + F.rat_ct + " / " + F.human_ct + np.where(F.rat_set == "matched", " (matched)", "")
pairs = F[F.hit].pair.value_counts().index.tolist(); F = F[F.pair.isin(pairs)]
pw = F[F.hit].groupby("pathway").size().sort_values(ascending=False).index.tolist()
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none"})
fig, ax = plt.subplots(figsize=(0.55 * len(pairs) + 2.6, 0.24 * len(pw) + 1.6))
cmap = plt.get_cmap(DIV) if isinstance(DIV, str) else DIV; nrm = matplotlib.colors.Normalize(-2.5, 2.5)
for j, p in enumerate(pairs):
    for i, w in enumerate(pw):
        r = F[(F.pair == p) & (F.pathway == w)]
        if not len(r): continue
        r = r.iloc[0]
        ax.add_patch(plt.Rectangle((j - 0.45, i - 0.4), 0.45, 0.8, color=cmap(nrm(r.NES_h))))
        ax.add_patch(plt.Rectangle((j, i - 0.4), 0.45, 0.8, color=cmap(nrm(r.NES)), hatch="////" if r.rat_quality_flag else None, ec=INK2 if r.rat_quality_flag else None, lw=0))
        if r.shared: ax.add_patch(plt.Rectangle((j - 0.45, i - 0.4), 0.9, 0.8, fill=False, ec=INK, lw=1.0))
        elif r.trend: ax.add_patch(plt.Rectangle((j - 0.45, i - 0.4), 0.9, 0.8, fill=False, ec=INK, lw=0.8, ls=(0, (2, 1.5))))
ax.set_xlim(-0.6, len(pairs) - 0.4); ax.set_ylim(len(pw) - 0.5, -0.5)
ax.set_xticks(range(len(pairs)), pairs, rotation=60, ha="right"); ax.set_yticks(range(len(pw)), [w.replace("HALLMARK_", "").replace("_", " ").lower().capitalize() for w in pw])
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
sm = matplotlib.cm.ScalarMappable(norm=nrm, cmap=cmap); cbar = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.02); cbar.set_label("NES (+ = up with somatic CNA)"); cbar.outline.set_linewidth(0.4)
ax.set_title("Hallmark pathways associated with somatic CNA in both human and rat, by cell type\n"
             "each cell: left = human (kidney_atlas_99, burden dose, quality-matched), right = rat (v1, CNA vs neutral; '(matched)' = quality-matched loss cells)\n"
             "solid box = FDR < 0.05 in both, same direction; dashed = nominal p < 0.05 in both, same direction; hatched = rat pathway also moves with low UMI in neutral cells (possible quality effect)",
             loc="left", fontsize=6.3)
for e in ("png", "svg"): fig.savefig(f"{K}/figures/cross_species_hallmark{FS}.{e}", dpi=300, bbox_inches="tight")
