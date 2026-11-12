"""LOY: RNA check (multiome) and associations with age / disease / modality (2026-10-27). Run after 01_loy_model.py (calls fixed; RNA not used there).
RNA: per nucleus chrY_umi = UMIs of 13 male-specific chrY genes (02_rna_chrY.R); expected = nUMI x chrY share among XY-called nuclei of the same
library x celltype (>= 20; else library). lo = log2((chrY_umi + .5) / (expected + .5)). Reference for complete absence: female nuclei of the same
celltype against the male XY share (expected ~ all-zero, so lo is the floor reachable at that depth).
1. lo and % nuclei with zero chrY UMIs by call (LOY / XY / indeterminate / low depth) and for females; by posterior bin (dose).
2. Calibration: OLS lo ~ posterior(LOY) over all male multiome nuclei (clustered by library) -> shift of a nucleus fully assigned to LOY, vs the
   female floor at matched depth -> RNA-implied real fraction of the DNA posterior.
3. Associations, male libraries: library LOY estimate (all celltypes) vs age (Spearman), tissue category (Mann-Whitney vs Control), modality; WLS on
   logit(LOY) ~ age + CKD + AKI + modality (weights = nuclei). Per celltype (library x celltype estimates with >= 100 nuclei): Spearman with age and
   Mann-Whitney CKD / AKI vs Control, BH across celltypes.
Outputs (loy/): rna_by_call.csv, rna_by_posterior.csv, rna_calibration.csv, assoc_library.csv, assoc_model.csv, assoc_celltype.csv"""
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr, mannwhitneyu
from statsmodels.stats.multitest import multipletests
from scipy.special import logit
K = "/mnt/h/scratch/kidney_atlas_202"; O = f"{K}/loy"; pd.set_option("display.width", 220)
L = pd.read_csv(f"{O}/loy_calls.csv.gz"); R = pd.read_csv(f"{O}/data/rna_chrY.csv.gz", usecols=["cell", "nUMI", "chrY_umi", "XIST"])
C = pd.read_csv(f"{O}/data/cells.csv.gz", usecols=["barcode", "lib", "celltype", "sex_inferred", "modality"])
M = L[L.modality == "multi"].merge(R, left_on="barcode", right_on="cell")
ref = M[M.call == "XY"].groupby(["lib", "celltype"]).agg(u=("chrY_umi", "sum"), t=("nUMI", "sum"), n=("nUMI", "size"))
refl = M[M.call == "XY"].groupby("lib").agg(u=("chrY_umi", "sum"), t=("nUMI", "sum"))
M["sh"] = M.set_index(["lib", "celltype"]).index.map((ref.u / ref.t).where(ref.n >= 20)); M["sh"] = M.sh.fillna(M.lib.map(refl.u / refl.t))
M["exp"] = M.nUMI * M.sh; M = M.dropna(subset=["exp"]); M["lo"] = np.log2((M.chrY_umi + .5) / (M.exp + .5)); print("male multiome nuclei with RNA:", len(M))
F = C[(C.sex_inferred == "female") & (C.modality == "multi")].merge(R, left_on="barcode", right_on="cell")
ctsh = M[M.call == "XY"].groupby("celltype").apply(lambda g: g.chrY_umi.sum() / g.nUMI.sum(), include_groups=False)
F["exp"] = F.nUMI * F.celltype.map(ctsh); F = F.dropna(subset=["exp"]); F["lo"] = np.log2((F.chrY_umi + .5) / (F.exp + .5))
def summ(g): return pd.Series({"n": len(g), "mean_lo": g.lo.mean(), "median_lo": g.lo.median(), "zero_chrY_umi_pct": 100 * (g.chrY_umi == 0).mean(), "median_expected_umi": g.exp.median(),
                               "XIST_pos_pct": 100 * (g.XIST > 0).mean()})
T = pd.concat([M.groupby("call").apply(summ, include_groups=False).reset_index(), summ(F).to_frame().T.assign(call="female (no Y)")])
# depth-matched comparison: LOY vs XY vs female within expected-UMI bins
M["ebin"] = pd.cut(M.exp, [0, 2, 5, 10, 20, 1e9]); F["ebin"] = pd.cut(F.exp, [0, 2, 5, 10, 20, 1e9])
DM = pd.concat([M[M.call.isin(["LOY", "XY"])].groupby(["ebin", "call"], observed=True).apply(summ, include_groups=False).reset_index(),
                F.groupby("ebin", observed=True).apply(summ, include_groups=False).reset_index().assign(call="female (no Y)")])
T.round(4).to_csv(f"{O}/rna_by_call.csv", index=False); DM.round(4).to_csv(f"{O}/rna_by_call_depth.csv", index=False)
print("== RNA chrY log2 O/E by DNA call (multiome)"); print(T.round(3).to_string(index=False)); print(DM.round(3).to_string(index=False))
M["pbin"] = pd.cut(M.post, [-.001, .01, .1, .5, .9, .99, 1.0001])
PB = M.groupby("pbin", observed=True).apply(summ, include_groups=False).reset_index(); PB.round(4).to_csv(f"{O}/rna_by_posterior.csv", index=False)
print("== by posterior P(LOY), all male multiome nuclei"); print(PB.round(3).to_string(index=False))
f = sm.OLS(M.lo, sm.add_constant(M[["post"]].assign(lexp=np.log(M.exp + .5)))).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(M.lib)[0]})
fl = sm.OLS(pd.concat([M[M.call == "XY"].lo, F.lo]).reset_index(drop=True), sm.add_constant(pd.DataFrame({"female": np.r_[np.zeros((M.call == "XY").sum()), np.ones(len(F))],
                                                                                         "lexp": np.log(np.r_[M[M.call == "XY"].exp, F.exp] + .5)}))).fit()
cal = pd.DataFrame([dict(term="shift per unit P(LOY) (male multiome nuclei)", estimate=f.params["post"], ci_lo=f.conf_int().loc["post", 0], ci_hi=f.conf_int().loc["post", 1]),
                    dict(term="female vs XY floor (no Y at all), depth-adjusted", estimate=fl.params["female"], ci_lo=fl.conf_int().loc["female", 0], ci_hi=fl.conf_int().loc["female", 1])])
cal = pd.concat([cal, pd.DataFrame([dict(term="RNA-implied real fraction of DNA LOY posterior", estimate=cal.estimate[0] / cal.estimate[1], ci_lo=np.nan, ci_hi=np.nan)])])
cal.round(4).to_csv(f"{O}/rna_calibration.csv", index=False); print(cal.round(3).to_string(index=False))
# ---- associations
PL = pd.read_csv(f"{O}/prevalence_library.csv"); PL = PL[PL.n_nuclei >= 300].copy()
meta = pd.read_excel(f"{K}/data/local_copies/clinical_meta.xlsx")[["library_id", "donor"]].rename(columns={"library_id": "lib"}); PL = PL.merge(meta, on="lib", how="left")
A = [dict(test="age (Spearman)", n=PL.age.notna().sum(), stat=spearmanr(PL.age, PL.loy_est_pct, nan_policy="omit")[0], p=spearmanr(PL.age, PL.loy_est_pct, nan_policy="omit")[1])]
for cat in ["CKD", "AKI"]:
    a, b = PL[PL.tissue_category == cat].loy_est_pct, PL[PL.tissue_category == "Control"].loy_est_pct
    A.append(dict(test=f"{cat} vs Control (Mann-Whitney)", n=f"{len(a)} / {len(b)}", stat=a.median() - b.median(), p=mannwhitneyu(a, b).pvalue))
a, b = PL[PL.modality == "multi"].loy_est_pct, PL[PL.modality == "atac"].loy_est_pct
A.append(dict(test="multiome vs snATAC (Mann-Whitney)", n=f"{len(a)} / {len(b)}", stat=a.median() - b.median(), p=mannwhitneyu(a, b).pvalue))
pd.DataFrame(A).to_csv(f"{O}/assoc_library.csv", index=False); print("== library level (male libraries)"); print(pd.DataFrame(A).round(4).to_string(index=False))
X = PL.dropna(subset=["age"]).copy(); yv = logit(np.clip(X.loy_est_pct / 100, 1e-3, .999))
Xm = sm.add_constant(pd.DataFrame({"age_per_10y": X.age / 10, "CKD": (X.tissue_category == "CKD").astype(float), "AKI": (X.tissue_category == "AKI").astype(float), "snATAC": (X.modality == "atac").astype(float)}))
fm = sm.WLS(yv, Xm, weights=X.n_nuclei).fit()
MM = pd.DataFrame({"term": fm.params.index, "odds_ratio": np.exp(fm.params.values), "ci_lo": np.exp(fm.conf_int()[0].values), "ci_hi": np.exp(fm.conf_int()[1].values), "p": fm.pvalues.values, "n_libraries": len(X)})
MM.to_csv(f"{O}/assoc_model.csv", index=False); print(MM.round(4).to_string(index=False))
P2 = pd.read_csv(f"{O}/prevalence_libct.csv"); P2 = P2[P2.n_nuclei >= 100].merge(PL[["lib", "age", "tissue_category", "modality"]], on="lib")
rows = []
for ct, g in P2.groupby("celltype"):
    if len(g) < 8: continue
    ga = g.dropna(subset=["age"])
    if len(ga) >= 6: r_ = spearmanr(ga.age, ga.loy_est_pct); rows.append(dict(celltype=ct, test="age (Spearman)", n=len(ga), stat=r_[0], p=r_[1]))
    for cat in ["CKD", "AKI"]:
        a, b = g[g.tissue_category == cat].loy_est_pct, g[g.tissue_category == "Control"].loy_est_pct
        if len(a) >= 3 and len(b) >= 3: rows.append(dict(celltype=ct, test=f"{cat} vs Control", n=f"{len(a)} / {len(b)}", stat=a.median() - b.median(), p=mannwhitneyu(a, b).pvalue))
AC = pd.DataFrame(rows); AC["padj"] = np.nan
for t, g in AC.groupby("test"): AC.loc[g.index, "padj"] = multipletests(g.p, method="fdr_bh")[1]
AC.to_csv(f"{O}/assoc_celltype.csv", index=False); print("== per celltype"); print(AC[AC.p < .05].round(4).to_string(index=False))
