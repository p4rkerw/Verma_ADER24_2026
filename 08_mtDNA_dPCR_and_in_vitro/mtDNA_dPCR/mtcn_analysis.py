"""ADER24 mtDNA copy number by dPCR (2026-11-02). Input: ../ADER24_MITO_chr1_chrM_summary.csv (QuantStudio Absolute Q; FAM chr1 Rpp30 reference,
three mtDNA targets Nd1 / NCR / Nd4). Per animal: mtCN = 2 x mean mtDNA concentration (3 targets) / Rpp30 concentration, each pooled over the
animal's PASS wells (partition-weighted); WARNING wells dropped. Rpp30 has only ~27 positive partitions per well (Poisson CV ~19%), so the
reference dominates the error: animals with < 30 pooled Rpp30 positives are flagged. Sample -> animal = first token of Sample (C04F012_KYC ->
C04F012; _QCF reruns pooled with the original). Metadata: RAID25/ADER24_meta.csv (96 rats; diet x time is a staggered design).
Diet effects are tested against time-matched controls (log mtCN, Mann-Whitney + OLS ~ diet + sex within each time point) and in one OLS
~ group(diet x time) + sex; run (plate) is checked as a confounder. Outputs: mtcn_by_animal.csv, mtcn_tests.csv"""
import pandas as pd, numpy as np, statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu, spearmanr
D = "/mnt/h/scratch/ader24_mtcn"
L = pd.read_csv(f"{D}/analysis/mtcn_long.csv"); w = L[(L.well != "Average") & (L.qc == "PASS")].copy()
w["animal"] = w["sample"].str.split("_").str[0]
# well QC (added 2026-11-02): drop wells whose three mtDNA targets disagree > 2-fold (6 wells, all _QCF reruns; e.g. A22M351 C3 had Nd4
# saturated in 19,978 / 20,000 partitions with Nd1 = 0, which had made M351 look control-like). Concordant near-saturated wells are kept.
w["is_mt"] = w.target.str.contains("chrM")
_c = w[w.is_mt].groupby(["run", "sample", "well"]).conc.agg(lambda v: v.max() / max(v.min(), 0.01))
_bad = _c[_c > 2].index; print("wells dropped (mt targets disagree > 2-fold):", list(_bad))
w = w[~w.set_index(["run", "sample", "well"]).index.isin(_bad)]
g = w.groupby(["animal", "run", "well"])
per_well = w.pivot_table(index=["animal", "run", "well", "total"], columns="target", values="conc").reset_index()
mt_cols = [c for c in per_well.columns if "chrM" in str(c)]
per_well["mt"] = per_well[mt_cols].mean(1); per_well["ref"] = per_well["rn7_chr1_Rpp30"]
pos = w[w.target == "rn7_chr1_Rpp30"].groupby("animal").pos.sum()
A = per_well.groupby("animal").apply(lambda x: pd.Series({"mt": np.average(x.mt, weights=x.total), "ref": np.average(x.ref, weights=x.total),
        "wells": len(x), "runs": ";".join(sorted(x.run.unique())),
        "nd1_ncr_nd4_cv": np.std([np.average(x[c], weights=x.total) for c in mt_cols]) / np.mean([np.average(x[c], weights=x.total) for c in mt_cols])}), include_groups=False)
A["rpp30_pos"] = pos; A["mtcn"] = 2 * A.mt / A.ref; A["log2_mtcn"] = np.log2(A.mtcn); A["low_ref"] = A.rpp30_pos < 30
A["ref_cv"] = 1 / np.sqrt(A.rpp30_pos)
m = pd.read_csv("/mnt/h/scratch/RAID25/ADER24_meta.csv").rename(columns={"Animal.ID": "animal", "SEX": "sex", "DIET": "diet", "TIME.MONTHS": "time"})
A = A.join(m.set_index("animal")[["sex", "diet", "time", "serum_creatinine", "kidney_weight"]], how="left")
A["dose"] = A.diet.str.extract(r"([0-9.]+)%")[0].astype(float).fillna(0); A["adenine"] = A.dose > 0
A["group"] = A.diet.str.replace("% ADENINE", "%", regex=False) + "_" + A.time.astype(str) + "mo"
A.round(4).to_csv(f"{D}/analysis/mtcn_by_animal.csv")
print("animals:", len(A), "no metadata:", A.diet.isna().sum(), list(A.index[A.diet.isna()]), "low Rpp30 (<30 pos):", A.low_ref.sum())
B = A.dropna(subset=["diet"])
pd.set_option("display.width", 250)
print(B.groupby(["time", "diet"]).agg(n=("mtcn", "size"), median_mtcn=("mtcn", "median"), iqr_lo=("mtcn", lambda v: v.quantile(.25)), iqr_hi=("mtcn", lambda v: v.quantile(.75)),
      creat=("serum_creatinine", "median")).round(1).to_string())
# runs vs groups (confounding)
print(pd.crosstab(B.runs, B.group).to_string())
T = []
for t, s in B.groupby("time"):
    c = s[~s.adenine]
    for d, a in s[s.adenine].groupby("diet"):
        x = pd.concat([c, a]); f = smf.ols("log2_mtcn ~ adenine + sex", x).fit()
        T.append(dict(time=t, diet=d, n_ctl=len(c), n_ade=len(a), ctl_median=c.mtcn.median(), ade_median=a.mtcn.median(), fold=2 ** f.params["adenine[T.True]"],
                      p_ols=f.pvalues["adenine[T.True]"], p_mw=mannwhitneyu(a.log2_mtcn, c.log2_mtcn).pvalue))
T = pd.DataFrame(T); print(T.round(4).to_string(index=False))
f = smf.ols("log2_mtcn ~ C(time) + dose + sex", B).fit(); print("pooled ~ time + dose(% adenine) + sex: fold per 0.25% adenine =", round(2 ** (f.params["dose"] * .25), 3), "p =", f.pvalues["dose"])
f2 = smf.ols("log2_mtcn ~ C(time) + adenine + sex", B).fit(); print("pooled ~ time + adenine + sex: fold =", round(2 ** f2.params["adenine[T.True]"], 3), "p =", f2.pvalues["adenine[T.True]"], "; sex M fold", round(2 ** f2.params["sex[T.M]"], 3), f2.pvalues["sex[T.M]"])
fc = smf.ols("log2_mtcn ~ C(time) + sex", B[~B.adenine]).fit(); print("controls: time effects", (2 ** fc.params).round(3).to_dict(), fc.pvalues.round(4).to_dict())
r = spearmanr(B.serum_creatinine, B.mtcn, nan_policy="omit"); print("mtCN vs serum creatinine, all rats: rho", round(r[0], 3), "p", r[1])
ra = B[B.adenine]; r2 = spearmanr(ra.serum_creatinine, ra.mtcn, nan_policy="omit"); print("adenine rats only: rho", round(r2[0], 3), "p", r2[1])
fr = smf.ols("log2_mtcn ~ C(time) + adenine + sex", B[~B.low_ref]).fit(); print("excluding low-Rpp30 animals: adenine fold", round(2 ** fr.params["adenine[T.True]"], 3), "p", fr.pvalues["adenine[T.True]"])
T.round(4).to_csv(f"{D}/analysis/mtcn_tests.csv", index=False)
