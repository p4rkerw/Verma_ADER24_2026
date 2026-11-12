"""PT_VCAM1 DCLK1 in LOY vs XY nuclei, kidney_atlas_202 multiome (loy/loy_calls.csv.gz; same tests as kidney_atlas_99/dclk1/03_vcam1_loy_dclk1.py). 2026-11-09"""
import pandas as pd, numpy as np, statsmodels.formula.api as smf
d = pd.read_csv("dclk1_cells.csv.gz"); d = d[d.celltype == "PT_VCAM1"]
L = pd.read_csv("../loy/loy_calls.csv.gz", usecols=["barcode", "call"]).rename(columns={"barcode": "cell"})
d = d.merge(L, on="cell"); d = d[d.call.isin(["LOY", "XY"])].copy()
d["loy"] = (d.call == "LOY").astype(int); d["pos"] = (d.DCLK1 > 0).astype(int); d["cpm"] = 1e6 * d.DCLK1 / d.total; d["lt"] = np.log10(d.total)
g = d.groupby("call").agg(nuclei=("cell", "size"), libraries=("library", "nunique"), pct_dclk1=("pos", lambda v: 100 * v.mean()), mean_cpm=("cpm", "mean"), median_umi=("total", "median"))
print(g.round(2).to_string()); g.round(3).to_csv("vcam1_loy_dclk1.csv")
x = d[d.groupby("library").pos.transform("sum") > 0]
m = smf.logit("pos ~ loy + lt + C(library)", x).fit(disp=0, method="newton", maxiter=200); ci = np.exp(m.conf_int().loc["loy"])
print(f"logistic DCLK1+ ~ LOY + depth + library: OR {np.exp(m.params['loy']):.2f} (95% CI {ci[0]:.2f}-{ci[1]:.2f}), p = {m.pvalues['loy']:.2g}, n = {len(x)}")
