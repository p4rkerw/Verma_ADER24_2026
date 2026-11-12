"""Cell-type-composition-adjusted mtDNA copy number (2026-11-02).
Bulk mtCN per diploid genome = sum_c p_c x m_c (p_c = share of nuclei of cell type c; m_c = mtDNA copies per cell of type c). If adenine
changed only composition (m_c fixed), bulk mtCN would change by F = sum_c p_c,ade w_c / sum_c p_c,ctl w_c, with w_c = relative mtDNA per cell.
Composition-adjusted (per-cell) fold = observed fold / F.
p_c: snRNA nuclei per rat, all cell types (ADER24, 16 rats = the dPCR-overlap rats, step2_anno_40 labels; v1_working/cell_states.csv.gz).
w_c (unknown in vivo), four scenarios:
  W0 equal: every cell type the same (composition can explain nothing).
  W1 OXPHOS: control-rat snRNA expression of nuclear-encoded OXPHOS / mito-biogenesis genes (Ndufa/b/s/v, Sdha-d, Uqcr*, Cox4-8, Atp5*,
     Cycs, Tfam, Ppargc1a), CPM summed, mean of control F and M (factor_de/expr_groups.csv.gz). Nuclear transcripts, so not ambient mtRNA.
  W2 literature-style tiers: PCT/PST/DCT1/DCT2/TAL/ITAL 1.0; IPT1/IPT2/IPT3 0.5; PC/ICA/ICB/TL/PEC/PODO 0.4; ENDO/FIB/MES/MONO/LYMPH/PLASMA 0.15.
  W3 extreme bound: only healthy PCT/PST/TAL/DCT carry mtDNA (all others 0) = the most composition could possibly explain.
Per rat: comp_factor = sum p_c w_c / mean over control rats of the same time point; adjusted mtCN = observed / comp_factor.
Outputs: mtcn_composition_by_rat.csv, mtcn_composition_summary.csv, oxphos_weights.csv"""
import pandas as pd, numpy as np, re, statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu
D = "/mnt/h/scratch/ader24_mtcn/analysis"; V = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working"
r = pd.read_csv(f"{V}/diet_celltype/rat_celltype_rates.csv")   # rat metadata only (its per-celltype rows cover 8 types)
cs = pd.read_csv(f"{V}/cell_states.csv.gz", usecols=["study", "library", "bc", "celltype", "chrom_set", "handling"])
cs = cs[(cs.study == "ADER24") & (cs.chrom_set == cs.chrom_set.iloc[0]) & (cs.handling == cs.handling.iloc[0])].drop_duplicates(["library", "bc"])
cs["rat"] = cs.library.str.split("-").str[1]
P = pd.crosstab(cs.rat, cs.celltype); print("nuclei per rat (all 21 cell types):", P.sum(1).median()); P = P.div(P.sum(1), axis=0)
e = pd.read_csv(f"{V}/factor_de/expr_groups.csv.gz")
pat = re.compile(r"^(Nduf[abscv]\d+|Sdh[abcd]|Uqcr\w*|Cox(4i1|5a|5b|6a1|6b1|6c|7a2|7b|7c|8a)|Atp5\w+|Cycs|Tfam|Ppargc1a)$")
ox = e[e.gene.str.match(pat)]; print("OXPHOS genes:", ox.gene.nunique())
w1 = ox.groupby("celltype")[["ADER24 control F", "ADER24 control M"]].sum().mean(1); w1 = w1 / w1.max(); w1.round(3).to_csv(f"{D}/oxphos_weights.csv")
print("W1 OXPHOS weights:", w1.sort_values(ascending=False).round(2).to_dict())
tiers = {**{c: 1.0 for c in ["PCT", "PST", "DCT1", "DCT2", "TAL", "ITAL"]}, **{c: .5 for c in ["IPT1", "IPT2", "IPT3"]},
         **{c: .4 for c in ["PC", "ICA", "ICB", "TL", "PEC", "PODO"]}, **{c: .15 for c in ["ENDO", "FIB", "MES", "MONO", "LYMPH", "PLASMA", "LEC"]}}
W = {"W0_equal": pd.Series(1.0, index=P.columns), "W1_oxphos": w1.reindex(P.columns).fillna(w1.median()),
     "W2_tiers": pd.Series(tiers).reindex(P.columns).fillna(.4), "W3_healthy_PT_TAL_DCT_only": pd.Series({c: float(c in ["PCT", "PST", "TAL", "DCT1", "DCT2"]) for c in P.columns})}
m = r.drop_duplicates("rat").set_index("rat")[["diet", "sex", "TIME.MONTHS", "serum_creatinine"]].rename(columns={"TIME.MONTHS": "time"})
A = pd.read_csv(f"{D}/mtcn_by_animal.csv", index_col=0); A["rat"] = A.index.str[-4:]; A = A.set_index("rat")[["mtcn"]]
X = m.join(A); X["ade"] = X.diet == "adenine"
grp = {"healthy PT (PCT+PST)": ["PCT", "PST"], "injured PT (IPT1-3)": ["IPT1", "IPT2", "IPT3"], "TAL+ITAL": ["TAL", "ITAL"], "DCT": ["DCT1", "DCT2"],
       "FIB+MES": ["FIB", "MES"], "immune (MONO+LYMPH+PLASMA)": ["MONO", "LYMPH", "PLASMA"]}
comp = pd.DataFrame({k: P[[c for c in v if c in P]].sum(1) for k, v in grp.items()})
print("composition, median % of nuclei:"); print((100 * comp.join(X.ade).groupby("ade").median()).round(1).T.to_string())
rows, S = [], []
for name, w in W.items():
    s = (P * w).sum(1); X[f"s_{name}"] = s
    for t in sorted(X.time.unique()):
        k = X.time == t; X.loc[k, f"F_{name}"] = s[k] / s[k & ~X.ade].mean()
    X[f"adj_{name}"] = X.mtcn / X[f"F_{name}"]
    for t in sorted(X.time.unique()) + ["all"]:
        k = (X.time == t) if t != "all" else pd.Series(True, index=X.index)
        c, a = X[k & ~X.ade], X[k & X.ade]
        obs = np.exp(np.log(a.mtcn).mean() - np.log(c.mtcn).mean()); F = np.exp(np.log(a[f"F_{name}"]).mean() - np.log(c[f"F_{name}"]).mean())
        f = smf.ols(f"np.log2(adj_{name}) ~ ade" + (" + C(time)" if t == "all" else ""), X[k]).fit()
        S.append(dict(weights=name, time=t, n_ctl=len(c), n_ade=len(a), observed_fold=obs, composition_fold=F, adjusted_fold=2 ** f.params["ade[T.True]"],
                      p_adjusted=f.pvalues["ade[T.True]"], pct_of_drop_explained=100 * np.log(F) / np.log(obs)))
S = pd.DataFrame(S); S.round(4).to_csv(f"{D}/mtcn_composition_summary.csv", index=False); X.round(4).to_csv(f"{D}/mtcn_composition_by_rat.csv")
pd.set_option("display.width", 250); print(S.round(3).to_string(index=False))
