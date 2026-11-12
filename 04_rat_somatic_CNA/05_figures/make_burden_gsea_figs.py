"""Per-celltype GSEA for somatic CNA burden (rat-level). Source: chasm/cna_analysis/v1_working/celltype_de/burden_adjusted_gsea.csv.gz
(cna_burden_adjusted.R: per celltype, per-rat pseudobulk DESeq2 ~ covariates + burden, burden = % of the rat's cells with any
autosomal call; ADER24 covariates diet + sex + age (16 rats, the reliable model); joint_excl = both studies, chr10/12 excluded;
RAID25 ~ treatment + burden has 3 residual df and is shown only in the CSV). DESeq2 Wald test on the burden term; fgsea
(minSize 15, maxSize 500) on genes ranked by the signed Wald statistic, rat genes mapped to human orthologs (MSigDB 2024.1).
Pseudobulk = ALL cells of the celltype per rat (>= 20 cells; celltypes need >= 8 rats), not split by CNA status.
NES > 0 = pathway higher in cells of higher-burden rats.
Figures: A_hallmark_dotplot_ADER24, B_hallmark_dotplot_joint (all celltypes x Hallmarks with FDR < 0.05 in >= 2 celltypes),
C_PT_IPT_top_pathways (PCT, PST, IPT1-3: top Hallmark/Reactome/GO:BP up and down, ADER24)."""
import sys, textwrap, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "/mnt/h/scratch/RAID25/figures/figures_final/scripts")
from style import DIV, INK, INK2, GRID
O = "/mnt/h/scratch/RAID25/figures/cna_review/burden_gsea"
g = pd.read_csv("/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/celltype_de/burden_adjusted_gsea.csv.gz")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
CT_ORDER = ["PCT", "PST", "IPT1", "IPT2", "IPT3", "PEC", "PODO", "TL", "TAL", "ITAL", "DCT1", "DCT2", "PC", "ICA", "ICB",
            "ENDO", "LEC", "MES", "FIB", "MONO", "LYMPH", "PLASMA"]
nice = lambda p: p.replace("HALLMARK_", "").replace("_", " ").title().replace("Tnfa", "TNFα").replace("Nfkb", "NF-κB").replace("Il2", "IL2").replace("Il6", "IL6").replace("Jak", "JAK").replace("Stat", "STAT").replace("Kras", "KRAS").replace("Mtorc1", "mTORC1").replace("Myc", "MYC").replace("E2F", "E2F").replace("G2M", "G2M").replace("Dna", "DNA").replace("Uv", "UV").replace("Pi3K", "PI3K").replace("Akt", "AKT").replace("Mtor", "mTOR").replace("Tgf", "TGF").replace("Ifn", "IFN").replace("Reactive Oxygen Species", "ROS").replace("Epithelial Mesenchymal Transition", "EMT").replace("Oxidative Phosphorylation", "OXPHOS")
def dotplot(scope, fn, title):
    h = g[(g.scope == scope) & (g.collection == "Hallmark")]
    keep = h[h.padj < 0.05].groupby("pathway").size(); keep = keep[keep >= 2].index
    h = h[h.pathway.isin(keep)]
    m = h.pivot(index="pathway", columns="celltype", values="NES"); q = h.pivot(index="pathway", columns="celltype", values="padj")
    cts = [c for c in CT_ORDER if c in m.columns]; m, q = m[cts], q[cts]
    m = m.loc[m.mean(1).sort_values().index]; q = q.loc[m.index]
    fig, ax = plt.subplots(figsize=(0.3 * len(cts) + 2.6, 0.2 * len(m) + 1.4))
    yy, xx = np.meshgrid(range(len(m)), range(len(cts)), indexing="ij")
    size = np.clip(-np.log10(q.values.astype(float)), 0, 6) * 14 + 4
    sc = ax.scatter(xx.ravel(), yy.ravel(), s=size.ravel(), c=m.values.ravel(), cmap=DIV, vmin=-3, vmax=3, edgecolor="none")
    sig = (q.values < 0.05).ravel()
    ax.scatter(xx.ravel()[sig], yy.ravel()[sig], s=size.ravel()[sig] + 6, facecolor="none", edgecolor=INK, lw=0.6)
    ax.set_xticks(range(len(cts)), cts, rotation=90); ax.set_yticks(range(len(m)), [nice(p) for p in m.index])
    for i in (4.5,): ax.axvline(i, color=GRID, lw=0.6)
    ax.set_xlim(-0.6, len(cts) - 0.4); ax.set_ylim(-0.6, len(m) - 0.4); ax.grid(color=GRID, lw=0.3); ax.set_axisbelow(True)
    cb = fig.colorbar(sc, ax=ax, fraction=0.03, pad=0.02); cb.set_label("NES (higher in high-burden rats →)")
    for v in (0.05, 1e-3, 1e-6): ax.scatter([], [], s=min(6, -np.log10(v)) * 14 + 4, color="#8a8984", label=f"FDR {v:g}")
    ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.12, 0.25), fontsize=6, title="dot size", title_fontsize=6)
    ax.set_title(title, loc="left", fontsize=8)
    fig.tight_layout(); [fig.savefig(f"{O}/{fn}.{e}", dpi=300) for e in ("png", "svg")]; plt.close(fig)
    return m
mA = dotplot("ADER24", "A_hallmark_dotplot_ADER24", "Hallmark GSEA vs rat CNA burden, ADER24 (16 rats; ~ diet + sex + age + burden)\nringed = FDR < 0.05; pathways with FDR < 0.05 in ≥ 2 cell types")
mB = dotplot("joint_excl", "B_hallmark_dotplot_joint", "Hallmark GSEA vs rat CNA burden, ADER24 + RAID25 (22 rats)\nringed = FDR < 0.05; pathways with FDR < 0.05 in ≥ 2 cell types")
# C: PT / IPT top pathways (ADER24)
PT = ["PCT", "PST", "IPT1", "IPT2", "IPT3"]; N = 6
fig, axes = plt.subplots(len(PT), 1, figsize=(6.4, 2.0 * len(PT)))
for ax, ct in zip(axes, PT):
    x = g[(g.scope == "ADER24") & (g.celltype == ct) & (g.padj < 0.05)].copy()
    x["lab"] = x.collection.str[0] + ": " + x.pathway.str.replace(r"^(HALLMARK|REACTOME|GOBP)_", "", regex=True).str.replace("_", " ").str.lower()
    x = x.sort_values("NES"); x = pd.concat([x.head(N), x[x.NES > 0].tail(N)]).drop_duplicates("pathway")
    x["lab"] = x.lab.map(lambda s: textwrap.shorten(s, 62, placeholder="…"))
    ax.barh(range(len(x)), x.NES, color=["#2b6cb0" if v < 0 else "#c8553d" for v in x.NES], height=0.7)
    ax.set_yticks(range(len(x)), x.lab, fontsize=5.8); ax.axvline(0, color=INK, lw=0.6)
    n = (g[(g.scope == "ADER24") & (g.celltype == ct)].padj < 0.05).sum()
    ax.set_title(f"{ct}  ({n} gene sets at FDR < 0.05; top {N} each direction)", loc="left", fontsize=7.5)
    ax.set_xlabel("NES" if ct == PT[-1] else ""); ax.grid(axis="x", color=GRID, lw=0.4); ax.set_axisbelow(True)
fig.suptitle("Proximal tubule: gene sets associated with rat CNA burden (ADER24, adjusted for diet, sex, age)\nH = Hallmark, R = Reactome, G = GO:BP; red = higher in high-burden rats", x=0.01, ha="left", fontsize=8)
fig.tight_layout(); [fig.savefig(f"{O}/C_PT_IPT_top_pathways_ADER24.{e}", dpi=300) for e in ("png", "svg")]; plt.close(fig)
# summary table
s = g[(g.padj < 0.05)].groupby(["scope", "collection", "celltype"]).agg(n_sig=("pathway", "size"), n_up=("NES", lambda v: (v > 0).sum())).reset_index()
s.to_csv(f"{O}/burden_gsea_sig_counts.csv", index=False)
print(s[(s.collection == "Hallmark")].pivot(index="celltype", columns="scope", values="n_sig").fillna(0).astype(int).to_string())
