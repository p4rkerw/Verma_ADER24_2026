"""DCLK1-IN-1 vs vehicle across all proximal-tubule celltypes (PCT, PST, IPT1, IPT2, IPT3), RAID25 snRNA.
Uses existing per-celltype pseudobulk DE / fgsea / motif results (v1_working/factor_de: treatment and treatment_noA01;
diet = ADER24 adenine vs control) and per-cell celltype labels (v1_working/cell_states.csv.gz).
1. Composition: per-rat fraction of nuclei (of all, and of PT), Welch t vehicle vs DIN1 (+ without A01).
2. DE: genes at FDR < 0.1, % p < 0.05, permutation rank of the real split.
3. Shared response: Spearman of DIN1 log2FC between PT types; DIN1 log2FC vs adenine log2FC per type.
4. Adenine injury axis: per type, genes adenine-up / adenine-down (padj < 0.01, |lfc| > 1); mean DIN1 log2FC and
   sign test (fraction moving opposite to adenine), all rats and without A01.
5. Marker panel (identity, injury, IEG/NF-kB, YAP, cycle, Dclk1).
6. GSEA: pathways FDR < 0.05 with and without A01, same sign; pathways shared by >= 2 PT types.
7. Motifs: chromVAR motif deviations at padj < 0.1.
Outputs: results/pt_din1/*.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind, spearmanr, binomtest

R = "/mnt/h/scratch/RAID25"; V = f"{R}/chasm/cna_analysis/v1_working"; F = f"{V}/factor_de"
O = f"{R}/ader24_xenium/results/pt_din1"; os.makedirs(O, exist_ok=True)
PT = ["PCT", "PST", "IPT1", "IPT2", "IPT3"]
VEH, DIN = ["A01", "C03", "F06"], ["G07", "I09", "L12"]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)

# ---- 1. composition
cs = pd.read_csv(f"{V}/cell_states.csv.gz", usecols=["study", "library", "bc", "celltype"])
cs = cs[cs.study == "RAID25"].drop_duplicates(["library", "bc"])
cs["rat"] = cs.library.str.extract(r"RAID25-([A-Z]\d\d)")[0]
ct = pd.crosstab(cs.rat, cs.celltype)
frac_all = ct.div(ct.sum(1), axis=0)[PT] * 100
frac_pt = ct[PT].div(ct[PT].sum(1), axis=0) * 100
rows = []
for name, fr in [("% of all nuclei", frac_all), ("% of PT nuclei", frac_pt)]:
    for c in PT + (["all PT"] if name == "% of all nuclei" else []):
        x = fr.sum(1) if c == "all PT" else fr[c]
        v, d = x[VEH], x[DIN]; v2 = x[[r for r in VEH if r != "A01"]]
        rows.append(dict(measure=name, celltype=c, **{r: round(x[r], 2) for r in VEH + DIN},
                         veh_mean=v.mean(), din_mean=d.mean(), ratio=d.mean() / v.mean(),
                         p=ttest_ind(d, v, equal_var=False).pvalue, p_noA01=ttest_ind(d, v2, equal_var=False).pvalue))
comp = pd.DataFrame(rows); comp.to_csv(f"{O}/composition.csv", index=False)
print("== composition (Welch t, 3 v 3)\n", comp.round(3).to_string(index=False))

# ---- 2. DE summary
de = pd.read_csv(f"{F}/de_all.csv.gz"); de = de[de.celltype.isin(PT)]
dn = pd.read_csv(f"{F}/de_all_noA01.csv.gz"); dn = dn[dn.celltype.isin(PT)]
tr, ad = de[de.contrast == "treatment"], de[de.contrast == "diet"]
diag = pd.read_csv(f"{F}/treatment_diagnostics.csv").set_index("celltype")
summ = []
for c in PT:
    a, b = tr[tr.celltype == c], dn[dn.celltype == c]
    hits = a[a.padj < 0.1].sort_values("padj")
    summ.append(dict(celltype=c, n_cells=a.n_cells.iloc[0], n_genes=len(a), pct_p05=100 * (a.pvalue < 0.05).mean(),
                     n_fdr10=len(hits), n_fdr10_noA01=int((b.padj < 0.1).sum()),
                     perm_rank_of_10=diag.loc[c, "perm_rank_pct_p05"],
                     hits=";".join(f"{g}({l:+.2f})" for g, l in zip(hits.gene, hits.log2FoldChange)),
                     hits_noA01=";".join(b[b.padj < 0.1].gene)))
summ = pd.DataFrame(summ); summ.to_csv(f"{O}/de_summary.csv", index=False)
print("\n== DE (DIN1 vs vehicle)\n", summ.round(2).to_string(index=False))

# ---- 3. shared response
L = tr.pivot_table(index="gene", columns="celltype", values="log2FoldChange")[PT]
Ln = dn.pivot_table(index="gene", columns="celltype", values="log2FoldChange")[PT]
cor = L.corr("spearman"); corn = Ln.corr("spearman")
print("\n== Spearman of DIN1 log2FC between PT types (upper = all rats; lower = without A01)")
m = cor.copy()
for i in range(5):
    for j in range(i): m.iloc[i, j] = corn.iloc[i, j]
print(m.round(2).to_string())
m.to_csv(f"{O}/lfc_correlation_between_types.csv")

# ---- 4. adenine injury axis
A = ad.pivot_table(index="gene", columns="celltype", values="log2FoldChange")[PT]
Aq = ad.pivot_table(index="gene", columns="celltype", values="padj", dropna=False)[PT].reindex(A.index)
ax = []
for c in PT:
    rho, rho_n = (pd.concat([A[c], X[c]], axis=1).dropna().corr("spearman").iloc[0, 1] for X in (L, Ln))
    for sgn, lab in [(1, "adenine-up"), (-1, "adenine-down")]:
        g = A.index[((Aq[c] < 0.01) & (sgn * A[c] > 1)).to_numpy()]
        for nm, X in [("all", L), ("noA01", Ln)]:
            x = X[c].reindex(g).dropna()
            opp = int((np.sign(x) == -sgn).sum())
            ax.append(dict(celltype=c, set=lab, rats=nm, n=len(x), mean_din_lfc=x.mean(),
                           frac_reversed=opp / len(x) if len(x) else np.nan,
                           p_sign=binomtest(opp, len(x)).pvalue if len(x) else np.nan,
                           rho_din_vs_adenine_allgenes=rho if nm == "all" else rho_n))
ax = pd.DataFrame(ax); ax.to_csv(f"{O}/adenine_axis.csv", index=False)
print("\n== DIN1 on adenine-defined genes (padj<0.01, |lfc|>1 in ADER24 adenine vs control, same celltype)")
print(ax.round(3).to_string(index=False))

# ---- 5. marker panel
MK = {"PT identity": ["Lrp2", "Slc34a1", "Hnf4a", "Slc5a2", "Slc22a6", "Cubn"],
      "injury / failed repair": ["Havcr1", "Lcn2", "Vcam1", "Cd44", "Sox9", "Krt20", "Spp1", "Cdkn1a", "Dcdc2a"],
      "IEG / NF-kB": ["Fos", "Junb", "Egr1", "Atf3", "Nfkbia", "Tnfaip3", "Socs3", "Cxcl1"],
      "YAP/TAZ": ["Ccn1", "Ccn2", "Ankrd1", "Amotl2"],
      "cycle": ["Mki67", "Top2a"], "target": ["Dclk1"]}
mk = []
for grp, gs in MK.items():
    for g in gs:
        r = dict(group=grp, gene=g)
        for c in PT:
            a = tr[(tr.celltype == c) & (tr.gene == g)]; b = dn[(dn.celltype == c) & (dn.gene == g)]
            d = ad[(ad.celltype == c) & (ad.gene == g)]
            r[f"{c}_lfc"] = a.log2FoldChange.iloc[0] if len(a) else np.nan
            r[f"{c}_p"] = a.pvalue.iloc[0] if len(a) else np.nan
            r[f"{c}_lfc_noA01"] = b.log2FoldChange.iloc[0] if len(b) else np.nan
            r[f"{c}_adenine_lfc"] = d.log2FoldChange.iloc[0] if len(d) else np.nan
        mk.append(r)
mk = pd.DataFrame(mk); mk.to_csv(f"{O}/marker_panel.csv", index=False)
print("\n== marker panel: DIN1 log2FC (p) per type")
show = mk[["group", "gene"]].copy()
for c in PT:
    show[c] = [f"{l:+.2f} ({p:.2g})" if pd.notna(l) else "" for l, p in zip(mk[f"{c}_lfc"], mk[f"{c}_p"])]
print(show.to_string(index=False))

# ---- 6. GSEA
gs = pd.read_csv(f"{F}/gsea.csv.gz"); gn = pd.read_csv(f"{F}/gsea_noA01.csv.gz")
key = ["collection", "pathway", "celltype"]
g = gs[(gs.contrast == "treatment") & gs.celltype.isin(PT)].merge(
    gn[gn.celltype.isin(PT)][key + ["NES", "padj"]], on=key, how="left", suffixes=("", "_noA01"))
g["robust"] = (g.padj < 0.05) & (g.padj_noA01 < 0.05) & (np.sign(g.NES) == np.sign(g.NES_noA01))
gcount = g.groupby("celltype").apply(lambda x: pd.Series(dict(
    fdr05=int((x.padj < 0.05).sum()), robust_up=int((x.robust & (x.NES > 0)).sum()),
    robust_down=int((x.robust & (x.NES < 0)).sum())))).reindex(PT)
print("\n== GSEA pathways (FDR<0.05; robust = also FDR<0.05 without A01, same sign)\n", gcount.to_string())
rob = g[g.robust].copy(); rob["dir"] = np.where(rob.NES > 0, "up", "down")
rob[key + ["NES", "padj", "NES_noA01", "padj_noA01", "leading_edge"]].sort_values(["celltype", "NES"]).to_csv(
    f"{O}/gsea_robust.csv", index=False)
sh = rob.groupby(["collection", "pathway", "dir"]).agg(n_types=("celltype", "nunique"),
                                                     types=("celltype", lambda s: ",".join(sorted(s))),
                                                     mean_NES=("NES", "mean")).reset_index()
sh = sh.sort_values(["n_types", "mean_NES"], ascending=[False, True]); sh.to_csv(f"{O}/gsea_shared.csv", index=False)
print("\n== robust pathways shared by >= 2 PT types\n", sh[sh.n_types >= 2].round(2).to_string(index=False))
for c in PT:
    x = rob[rob.celltype == c].sort_values("NES")
    if len(x):
        print(f"\n-- {c} robust ({len(x)}): down:", "; ".join(x[x.NES < 0].pathway.head(12)),
              "\n   up:", "; ".join(x[x.NES > 0].sort_values("NES", ascending=False).pathway.head(12)))

# ---- 7. motifs
mo = pd.read_csv(f"{F}/motif_treatment.csv"); mo = mo[mo.celltype.isin(PT)]
print("\n== chromVAR motifs (padj<0.1 / padj_frip<0.1)")
for c in PT:
    x = mo[mo.celltype == c]
    s1 = x[x.padj < 0.1]; s2 = x[x.padj_frip < 0.1]
    print(c, len(x), "tested;", len(s1), "padj<0.1;", len(s2), "FRiP-adjusted padj<0.1;",
          "top:", "; ".join(f"{t}({e:+.2f},{p:.2g})" for t, e, p in zip(x.sort_values('p').tf.head(5),
                                                                        x.sort_values('p').effect.head(5),
                                                                        x.sort_values('p').p.head(5))))
mo.to_csv(f"{O}/motifs_pt.csv", index=False)
