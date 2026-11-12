"""Cell type CNA burden by disease category (Control / CKD / AKI; clinical_meta.xlsx tissue_category), kidney_atlas_99 wavelet calls
(RNA-supported classes, as 08_celltype_enrichment.py).
(1) Donor-level depth-adjusted burden: expected per cell x chromosome = call rate of the same assay (modality) x chromosome x
    depth decile (deciles of cell total 1 Mb counts within modality) over ALL libraries; per library x cell type
    O/E = sum(calls) / sum(expected) (libraries with >= 20 cells of the type). Unlike (2), this keeps between-donor differences,
    so categories can be compared. Mann-Whitney CKD vs Control and AKI vs Control per cell type (donor = unit), BH within outcome.
(2) Within-library relative enrichment (expected from the same library x chromosome x depth decile, as 08), pooled per category.
Outputs: calibration/disease_burden_by_library.csv, disease_burden_tests.csv, disease_relative_enrichment.csv,
figures/disease_celltype_burden_heatmap.png/.svg"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, "/mnt/h/scratch/kidney_atlas_202/scripts"); from style import DIV, INK, INK2
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"
s = open(f"{W}/scripts/08_celltype_enrichment.py").read(); s = s[:s.index("ncell = A.drop_duplicates")].replace("print(lib, len(cells), flush=True)", "pass")
exec(s)                                                  # builds A: library, ID, celltype, depth, dbin, chrom_name, loss, gain
meta = pd.read_excel("/mnt/h/scratch/kidney_atlas_202/data/local_copies/clinical_meta.xlsx")[["library_id", "modality", "tissue_category", "sex", "age"]]
A = A.merge(meta.rename(columns={"library_id": "library"}), on="library", how="left")
cell = A.drop_duplicates(["library", "ID"])[["library", "ID", "modality", "depth"]].copy()
cell["gdbin"] = cell.groupby("modality").depth.transform(lambda d: pd.qcut(d.rank(method="first"), 10, labels=False))
A = A.merge(cell[["library", "ID", "gdbin"]], on=["library", "ID"])
CATS = ["Control", "CKD", "AKI"]; rows, rel = [], []
for o in ["loss", "gain"]:
    A["pg"] = A.groupby(["modality", "chrom_name", "gdbin"])[o].transform("mean")
    A["pl"] = A.groupby(["library", "chrom_name", "dbin"])[o].transform("mean")
    g = A.groupby(["library", "tissue_category", "modality", "celltype"]).agg(obs=(o, "sum"), expg=("pg", "sum"), expl=("pl", "sum"), n=("ID", "nunique")).reset_index()
    g = g[g.n >= 20]; g["OE"] = (g.obs + 0.5) / (g.expg + 0.5); g["outcome"] = o; rows.append(g)
    r = g.groupby(["tissue_category", "celltype"])[["obs", "expl"]].sum(); r["OE_within_library"] = r.obs / r.expl; r["outcome"] = o; rel.append(r.reset_index())
L = pd.concat(rows); L.to_csv(f"{W}/calibration/disease_burden_by_library{SUF}.csv", index=False)
pd.concat(rel).to_csv(f"{W}/calibration/disease_relative_enrichment{SUF}.csv", index=False)
T = []
for (o, ct), x in L.groupby(["outcome", "celltype"]):
    row = dict(outcome=o, celltype=ct)
    for c in CATS: v = x[x.tissue_category == c].OE; row[f"n_{c}"] = len(v); row[f"median_{c}"] = v.median()
    for c in ["CKD", "AKI"]:
        a, b = x[x.tissue_category == c].OE, x[x.tissue_category == "Control"].OE
        row[f"p_{c}_vs_Control"] = mannwhitneyu(a, b).pvalue if len(a) >= 3 and len(b) >= 3 else np.nan
        row[f"log2_{c}_vs_Control"] = np.log2(a.median() / b.median()) if len(a) and len(b) else np.nan
    T.append(row)
T = pd.DataFrame(T)
for o in ["loss", "gain"]:
    for c in ["CKD", "AKI"]:
        m = (T.outcome == o) & T[f"p_{c}_vs_Control"].notna(); T.loc[m, f"fdr_{c}_vs_Control"] = multipletests(T.loc[m, f"p_{c}_vs_Control"], method="fdr_bh")[1]
T.to_csv(f"{W}/calibration/disease_burden_tests{SUF}.csv", index=False)
order = pd.read_csv(f"{W}/calibration/celltype_enrichment_overall{SUF}.csv", index_col=0).sort_values("loss", ascending=False).index.tolist()
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none"})
fig, axes = plt.subplots(1, 2, figsize=(8.6, 5.6), gridspec_kw={"wspace": 0.55})
for ax, o in zip(axes, ["loss", "gain"]):
    t = T[T.outcome == o].set_index("celltype").reindex(order)
    M = np.log2(t[[f"median_{c}" for c in CATS]].values.astype(float))
    im = ax.imshow(M, cmap=DIV, vmin=-1.5, vmax=1.5, aspect="auto")
    for i, ct in enumerate(order):
        for j, c in enumerate(CATS):
            v = t.loc[ct, f"median_{c}"]; star = ""
            if c != "Control":
                q = t.loc[ct, f"fdr_{c}_vs_Control"]; star = "**" if q < 0.01 else ("*" if q < 0.05 else ("·" if t.loc[ct, f"p_{c}_vs_Control"] < 0.05 else ""))
            if pd.notna(v): ax.text(j, i, f"{v:.2f}{star}", ha="center", va="center", fontsize=5.6, color=INK)
    ax.set_xticks(range(3), [f"{c}\n(n={int(t[f'n_{c}'].max())})" for c in CATS]); ax.set_yticks(range(len(order)), order)
    ax.set_title({"loss": "Losses", "gain": "Gains"}[o], loc="left", fontsize=8.5)
cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02); cb.set_label("log2 median donor O/E (depth-adjusted, vs all donors)")
fig.suptitle("Somatic CNA burden by cell type and disease category (kidney_atlas_99; per-donor depth-adjusted O/E, median per category)\n"
             "values = median O/E; * FDR < 0.05, ** FDR < 0.01, · nominal p < 0.05 (Mann-Whitney vs Control; donors = units)", x=0.01, ha="left", fontsize=7.5, y=1.02)
for e in ("png", "svg"): fig.savefig(f"{W}/figures/disease_celltype_burden_heatmap{SUF}.{e}", dpi=300, bbox_inches="tight")
pd.set_option("display.width", 250)
print(L.drop_duplicates("library").groupby(["tissue_category", "modality"]).size())
print(T.round(3).to_string(index=False))
