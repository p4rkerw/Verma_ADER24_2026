"""mtDNA target ratios as a deletion / heteroplasmy readout (2026-11-02).
Per PASS well (same well QC as mtcn_analysis.py: wells with mtDNA targets > 2-fold apart dropped): Nd4/Nd1 (major-arc deletions in rodents
typically remove ND4 but keep ND1, so Nd4/Nd1 < 1 = deleted molecules) and NCR/Nd1 (control region / D-loop; 7S DNA and D-loop copy number
relative to the genome body). Per animal: partition-weighted mean of log2 ratios; adenine vs time-matched control (OLS ~ adenine + sex);
association with mtDNA CN and with partition saturation (Poisson correction gets imprecise near saturation).
Outputs: mt_target_ratios_by_animal.csv, mt_target_ratio_tests.csv"""
import pandas as pd, numpy as np, statsmodels.formula.api as smf
from scipy.stats import spearmanr
D = "/mnt/h/scratch/ader24_mtcn/analysis"
L = pd.read_csv(f"{D}/mtcn_long.csv"); w = L[(L.well != "Average") & (L.qc == "PASS")].copy(); w["animal"] = w["sample"].str.split("_").str[0]
p = w.pivot_table(index=["animal", "run", "sample", "well", "total"], columns="target", values=["conc", "pos"]).reset_index()
c = p["conc"]; mt = c[["rn7_chrM_Nd1", "rn7_chrM_NCR", "rn7_chrM_Nd4"]]
p["mt_ratio"] = mt.max(1) / mt.min(1).clip(lower=0.01); p = p[p.mt_ratio <= 2].copy(); c = p["conc"]
p["l_nd4_nd1"] = np.log2(c.rn7_chrM_Nd4 / c.rn7_chrM_Nd1); p["l_ncr_nd1"] = np.log2(c.rn7_chrM_NCR / c.rn7_chrM_Nd1)
p["sat"] = p["pos"][["rn7_chrM_Nd1", "rn7_chrM_Nd4", "rn7_chrM_NCR"]].max(1) / p["total"]
p.columns = ["_".join([x for x in col if x]) if isinstance(col, tuple) else col for col in p.columns]
print("wells:", len(p), "| well-level log2 Nd4/Nd1 SD", round(p.l_nd4_nd1.std(), 3), "NCR/Nd1 SD", round(p.l_ncr_nd1.std(), 3))
print("within-animal replicate SD (Nd4/Nd1):", round(p.groupby("animal").l_nd4_nd1.std().median(), 3), "(NCR/Nd1):", round(p.groupby("animal").l_ncr_nd1.std().median(), 3))
print("saturation vs ratio: Nd4/Nd1 rho", spearmanr(p.sat, p.l_nd4_nd1).statistic.__round__(2), "NCR/Nd1 rho", spearmanr(p.sat, p.l_ncr_nd1).statistic.__round__(2))
A = p.groupby("animal").apply(lambda x: pd.Series({"l_nd4_nd1": np.average(x.l_nd4_nd1, weights=x.total), "l_ncr_nd1": np.average(x.l_ncr_nd1, weights=x.total),
                                                  "sat": x.sat.max(), "wells": len(x)}), include_groups=False)
M = pd.read_csv(f"{D}/mtcn_by_animal.csv", index_col=0)[["sex", "diet", "time", "dose", "mtcn", "serum_creatinine"]]
A = A.join(M); A["ade"] = A.dose > 0; A.round(4).to_csv(f"{D}/mt_target_ratios_by_animal.csv")
pd.set_option("display.width", 250)
print(A.groupby(["time", "diet"])[["l_nd4_nd1", "l_ncr_nd1"]].agg(["median", "std"]).round(3).to_string())
R = []
for t, d in [(1.0, "0.5% ADENINE"), (1.0, "0.75% ADENINE"), (2.0, "0.25% ADENINE"), (4.0, "0.25% ADENINE")]:
    x = A[(A.time == t) & A.diet.isin(["CONTROL", d])]
    for v in ["l_nd4_nd1", "l_ncr_nd1"]:
        f = smf.ols(f"{v} ~ ade + sex", x).fit()
        R.append(dict(time=t, diet=d, ratio=v, diff_log2=f.params["ade[T.True]"], pct=100 * (2 ** f.params["ade[T.True]"] - 1), p=f.pvalues["ade[T.True]"]))
x = A[A.time != 0.5]
for v in ["l_nd4_nd1", "l_ncr_nd1"]:
    f = smf.ols(f"{v} ~ ade + C(time) + sex", x).fit(); R.append(dict(time="pooled", diet="any adenine", ratio=v, diff_log2=f.params["ade[T.True]"], pct=100 * (2 ** f.params["ade[T.True]"] - 1), p=f.pvalues["ade[T.True]"]))
    f2 = smf.ols(f"{v} ~ ade + C(time) + sex + sat", x).fit(); R.append(dict(time="pooled + saturation", diet="any adenine", ratio=v, diff_log2=f2.params["ade[T.True]"], pct=100 * (2 ** f2.params["ade[T.True]"] - 1), p=f2.pvalues["ade[T.True]"]))
    print(v, "vs mtCN rho", spearmanr(A[v], A.mtcn).statistic.__round__(2), "| within adenine", spearmanr(A[A.ade][v], A[A.ade].mtcn).statistic.__round__(2), "| within control", spearmanr(A[~A.ade][v], A[~A.ade].mtcn).statistic.__round__(2))
R = pd.DataFrame(R); R.round(4).to_csv(f"{D}/mt_target_ratio_tests.csv", index=False); print(R.round(4).to_string(index=False))
print("animals with Nd4/Nd1 < -0.15 log2 (~10% deleted):", list(A.index[A.l_nd4_nd1 - A.l_nd4_nd1.median() < -0.15]))
