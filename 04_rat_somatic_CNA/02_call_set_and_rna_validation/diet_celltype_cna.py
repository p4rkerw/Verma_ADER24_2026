"""ADER24: does adenine diet increase the fraction of cells carrying a somatic CNA, overall and in FIB, MONO, IPT2?
Unit = rat (8 control vs 8 adenine, 0.25% adenine, 2 and 4 months). Locked v1 working calls (reliable chromosomes only:
chr1-20 + X, ADER24 chr10/12 excluded). Per rat x celltype: % cells with >= 1 call (any / loss / gain), median DNA depth.
Tests: (1) Mann-Whitney 8 v 8 on per-rat %; (2) cell-level GEE logistic, clustered by rat: call ~ adenine + log2 depth
(+ sex + months), which adjusts for read depth (calls depend on depth and adenine libraries differ in depth).
Output: diet_celltype/{rat_celltype_rates.csv, diet_tests.csv}"""
import numpy as np, pandas as pd, statsmodels.api as sm, statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
W = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working"
c = pd.read_csv(f"{W}/working_calls.csv.gz", usecols=["study", "library", "bc", "celltype", "diet", "sex", "chrom", "read_depth", "state", "reliable"])
c = c[(c.study == "ADER24") & c.reliable]
cell = c.groupby(["library", "bc", "celltype", "diet", "sex"]).agg(depth=("read_depth", "sum"), loss=("state", lambda s: (s == "loss").any()),
                                                                     gain=("state", lambda s: (s == "gain").any())).reset_index()
cell["any"] = cell.loss | cell.gain
meta = pd.read_csv("/mnt/h/scratch/RAID25/ADER24_meta.csv"); meta["rat"] = meta["Animal.ID"].str[-4:]
cell["rat"] = cell.library.str.extract(r"ADER24-([MF]\d{3})")[0]
cell = cell.merge(meta[["rat", "TIME.MONTHS", "serum_creatinine"]], on="rat")
cell["adenine"] = (cell.diet == "adenine").astype(int); cell["l2depth"] = np.log2(cell.depth.clip(lower=1))
CTS = ["ALL", "FIB", "MONO", "IPT2", "IPT1", "PCT", "PST", "TAL", "ENDO"]
rates, tests = [], []
for ct in CTS:
    x = cell if ct == "ALL" else cell[cell.celltype == ct]
    r = x.groupby(["rat", "diet", "sex", "TIME.MONTHS", "serum_creatinine"]).agg(n_cells=("any", "size"), pct_any=("any", "mean"),
          pct_loss=("loss", "mean"), pct_gain=("gain", "mean"), median_depth=("depth", "median")).reset_index()
    for k in ["pct_any", "pct_loss", "pct_gain"]: r[k] *= 100
    r.insert(0, "celltype", ct); rates.append(r)
    for m in ["any", "loss", "gain"]:
        a, b = r[r.diet == "adenine"][f"pct_{m}"], r[r.diet == "control"][f"pct_{m}"]
        p_mw = mannwhitneyu(a, b, alternative="two-sided").pvalue
        res = {}
        for lab, f in [("depth", f"{m} ~ adenine + l2depth"), ("depth_sex_age", f"{m} ~ adenine + l2depth + C(sex) + C(Q('TIME.MONTHS'))")]:
            try:
                g = smf.gee(f, groups="rat", data=x.assign(**{m: x[m].astype(int)}), family=sm.families.Binomial(), cov_struct=sm.cov_struct.Exchangeable()).fit()
                res[lab] = (np.exp(g.params["adenine"]), g.pvalues["adenine"])
            except Exception as e: res[lab] = (np.nan, np.nan)
        tests.append(dict(celltype=ct, metric=m, n_cells_control=int(r[r.diet == "control"].n_cells.sum()), n_cells_adenine=int(r[r.diet == "adenine"].n_cells.sum()),
                          median_pct_control=b.median(), median_pct_adenine=a.median(), p_mannwhitney=p_mw,
                          OR_adenine_depthadj=res["depth"][0], p_gee_depthadj=res["depth"][1],
                          OR_adenine_depth_sex_age=res["depth_sex_age"][0], p_gee_depth_sex_age=res["depth_sex_age"][1],
                          median_depth_control=r[r.diet == "control"].median_depth.median(), median_depth_adenine=r[r.diet == "adenine"].median_depth.median()))
R = pd.concat(rates); T = pd.DataFrame(tests)
for col in ["p_mannwhitney", "p_gee_depthadj", "p_gee_depth_sex_age"]:
    T[col.replace("p_", "fdr_")] = np.nan
    for m, i in T.groupby("metric").groups.items():
        v = T.loc[i, col]; ok = v.notna(); T.loc[v[ok].index, col.replace("p_", "fdr_")] = multipletests(v[ok], method="fdr_bh")[1]
R.to_csv(f"{W}/diet_celltype/rat_celltype_rates.csv", index=False); T.to_csv(f"{W}/diet_celltype/diet_tests.csv", index=False)
pd.set_option("display.width", 250)
print(T[["celltype", "metric", "n_cells_control", "n_cells_adenine", "median_pct_control", "median_pct_adenine", "p_mannwhitney",
         "OR_adenine_depthadj", "p_gee_depthadj", "OR_adenine_depth_sex_age", "p_gee_depth_sex_age"]].round(3).to_string(index=False))
