"""Figures for the quality-matched somatic CNA burden DE (kidney_atlas_99; results_matched/).
(1) gsea_hallmark_heatmap: Hallmark NES (fgsea on the burden Wald statistic) per cell type + OVERALL (meta z); pathways with
    padj < 0.05 in >= 1 column; dot = padj < 0.05.
(2) deg_counts: genes at FDR < 0.05 up / down per cell type.
(3) top_deg_heatmap: log2FC per burden step for the top genes per cell type (top 4 up + 4 down by Wald statistic among FDR < 0.05,
    cell types with >= 25 DEGs, plus OVERALL top 6 up / 6 down); ribosomal-protein and mitochondrial genes are excluded from
    the selection (residual nucleus-quality signal); * = FDR < 0.05 in that cell type.
Outputs: burden_de/figures/*.png/.svg"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "/mnt/h/scratch/kidney_atlas_202/scripts"); from style import DIV, INK, INK2, GRID
K = "/mnt/h/scratch/kidney_atlas_202/burden_de"; R = f"{K}/" + os.environ.get("RES", "results_matched"); F = f"{K}/figures"; FS = "_nochaos" if "nochaos" in os.environ.get("RES", "") else ""   # 2026-10-24: chaotic-excluded run
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none"})
D = pd.read_csv(f"{R}/de_all_celltypes.csv.gz"); M = pd.read_csv(f"{R}/de_overall_meta.csv.gz"); G = pd.read_csv(f"{R}/gsea_hallmark.csv")
D["padj"] = D.padj.fillna(1)
cnt = D[D.padj < 0.05].assign(dir=lambda x: np.where(x.log2FoldChange > 0, "up", "down")).groupby(["celltype", "dir"]).size().unstack(fill_value=0)
cnt = cnt.reindex(sorted(D.celltype.unique())).fillna(0); cnt["tot"] = cnt.sum(1); cnt = cnt.sort_values("tot", ascending=False)
ORDER = cnt.index.tolist()
SUB = "matched pseudobulk DESeq2 (~ library + stratum + nucleus quality + burden dose), cis-masked; burden = autosomal CNA events per cell (0 / 1 / 2+)"
# ---- (1) GSEA heatmap
cols = ["OVERALL"] + ORDER
G["pathway"] = G.pathway.str.replace("HALLMARK_", "").str.replace("_", " ").str.lower().str.capitalize()
sig = G[G.padj < 0.05].pathway.unique()
N = G[G.pathway.isin(sig)].pivot(index="pathway", columns="celltype", values="NES").reindex(columns=cols)
P = G[G.pathway.isin(sig)].pivot(index="pathway", columns="celltype", values="padj").reindex(columns=cols)
N = N.loc[N.fillna(0).mean(1).sort_values(ascending=False).index]; P = P.loc[N.index]
fig, ax = plt.subplots(figsize=(7.6, 0.17 * len(N) + 1.6))
im = ax.imshow(N.values, cmap=DIV, vmin=-2.6, vmax=2.6, aspect="auto")
ax.imshow(np.where(N.isna().values, 1, np.nan), cmap=matplotlib.colors.ListedColormap([GRID]), aspect="auto")
yy, xx = np.where(P.values < 0.05); ax.scatter(xx, yy, s=5, color=INK, marker="o", linewidths=0)
ax.set_xticks(range(len(cols)), cols, rotation=60, ha="right"); ax.set_yticks(range(len(N)), N.index, fontsize=6)
ax.axvline(0.5, color="white", lw=2); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02); cb.set_label("NES (+ = up with CNA burden)"); cb.outline.set_linewidth(0.4)
ax.set_title("Hallmark pathways associated with somatic CNA burden (kidney_atlas_99 multiome)\n" + "dot = FDR < 0.05; grey = not testable; columns ordered by number of DEGs\n" + SUB, loc="left", fontsize=6.5)
for e in ("png", "svg"): fig.savefig(f"{F}/gsea_hallmark_heatmap{FS}.{e}", dpi=300, bbox_inches="tight")
plt.close(fig)
# ---- (2) DEG counts
fig, ax = plt.subplots(figsize=(4.2, 3.4))
y = np.arange(len(ORDER))[::-1]
ax.barh(y, cnt.up, color="#b5473a", height=0.7, label="up with burden"); ax.barh(y, -cnt.down, color="#2a6f97", height=0.7, label="down with burden")
for yi, (u, d) in zip(y, zip(cnt.up, cnt.down)):
    ax.text(u + 8, yi, f"{int(u)}", va="center", fontsize=5.5, color=INK2); ax.text(-d - 8, yi, f"{int(d)}", va="center", ha="right", fontsize=5.5, color=INK2)
ax.set_yticks(y, ORDER); ax.axvline(0, color=INK2, lw=0.6); ax.set_xlabel("genes at FDR < 0.05")
xm = max(cnt.up.max(), cnt.down.max()) * 1.25; ax.set_xlim(-xm, xm)
for s in ["top", "right"]: ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=6, loc="lower right")
ax.set_title(f"Burden-associated DEGs per cell type\noverall meta-analysis: {((M.padj < 0.05) & (M.lfc_meta > 0)).sum()} up, "
             f"{((M.padj < 0.05) & (M.lfc_meta < 0)).sum()} down (FDR < 0.05)", loc="left", fontsize=7)
for e in ("png", "svg"): fig.savefig(f"{F}/deg_counts{FS}.{e}", dpi=300, bbox_inches="tight")
plt.close(fig)
# ---- (3) top DEG heatmap
excl = lambda g: g.str.match(r"^(RP[LS]\d|RPLP|MT-|MRP[LS])")
cts = cnt[cnt.tot >= 25].index.tolist(); genes = []
mo = M[(M.padj < 0.05) & ~excl(M.gene)]
genes += mo[mo.lfc_meta > 0].sort_values("z", ascending=False).gene.head(6).tolist() + mo[mo.lfc_meta < 0].sort_values("z").gene.head(6).tolist()
for ct in cts:
    x = D[(D.celltype == ct) & (D.padj < 0.05) & ~excl(D.gene)]
    genes += x[x.log2FoldChange > 0].sort_values("stat", ascending=False).gene.head(4).tolist() + x[x.log2FoldChange < 0].sort_values("stat").gene.head(4).tolist()
genes = list(dict.fromkeys(genes))
L = D[D.gene.isin(genes)].pivot(index="gene", columns="celltype", values="log2FoldChange").reindex(columns=cts)
Q = D[D.gene.isin(genes)].pivot(index="gene", columns="celltype", values="padj").reindex(columns=cts)
mm = M.set_index("gene").reindex(genes); L.insert(0, "OVERALL", mm.lfc_meta.reindex(L.index)); Q.insert(0, "OVERALL", mm.padj.reindex(Q.index))
L = L.reindex(genes); Q = Q.reindex(genes)
fig, ax = plt.subplots(figsize=(0.42 * L.shape[1] + 1.6, 0.13 * len(L) + 1.4))
im = ax.imshow(L.values, cmap=DIV, vmin=-0.6, vmax=0.6, aspect="auto")
ax.imshow(np.where(L.isna().values, 1, np.nan), cmap=matplotlib.colors.ListedColormap([GRID]), aspect="auto")
yy, xx = np.where(Q.values < 0.05); ax.scatter(xx, yy, s=4, color=INK, linewidths=0)
ax.set_xticks(range(L.shape[1]), L.columns, rotation=60, ha="right"); ax.set_yticks(range(len(L)), L.index, fontsize=5.2)
ax.axvline(0.5, color="white", lw=2); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("log2FC per burden step"); cb.outline.set_linewidth(0.4)
ax.set_title("Top somatic CNA burden-associated genes by cell type\n(top 6 up / 6 down overall, top 4 / 4 per cell type with ≥ 25 DEGs; ribosomal / mito genes excluded;\n"
             "dot = FDR < 0.05; grey = not tested)", loc="left", fontsize=6.5)
for e in ("png", "svg"): fig.savefig(f"{F}/top_deg_heatmap{FS}.{e}", dpi=300, bbox_inches="tight")
print(len(N), "pathways;", len(genes), "genes;", cts)
