"""Spike-in sensitivity of the locked v1 call set (CHASM model1_gc_untrim_chromdisp, padj < 1e-3) for one- and two-copy changes,
RAID25 and ADER24 (2026-10-26).
For every reliable, neutral cell x chromosome (chr1-20, X) of the working set (annotated cells; ADER24 chr10/12 excluded as unreliable):
  observed reads x (CHASM read_depth, GC-corrected, rounded), expected mu (expected_depth), NB size phi (CHASM per chromosome x
  depth-bin dispersion), library size L = sum of the cell's chromosome reads.
  one-copy loss: x' = Binomial(x, 0.5); one-copy gain: x' = x + Binomial(x, 0.5); two-copy loss: x' = Binomial(x, 0.0) = 0 (complete
  loss, e.g. male chrX); two-copy gain: x' = x + Binomial(x, 1) = 2x. The cell's expected depth follows its new library size
  (mu' = mu x (L - x + x') / L). One-sided p exactly as CHASM cn_test_nb: P(X <= x') if x' < mu', else 1 - P(X <= x').
  Called = p below the library's BH cut-off (largest real p with p_val_adjust < 1e-3 in that library; the handful of spiked tests
  barely moves BH ranks) and in the simulated direction.
Check: recomputed p for the unmodified data must match CHASM's p_val (printed).
Outputs: v1_working/tables/spikein_power.csv (study x change x group), spikein_power_by_chrom.csv, spikein_power_by_celltype.csv"""
import glob, os, numpy as np, pandas as pd
from scipy.stats import nbinom
C = "/mnt/h/scratch/RAID25/chasm"; W = f"{C}/cna_analysis/v1_working"; T = f"{W}/tables"; rng = np.random.default_rng(2026)
wc = pd.read_csv(f"{W}/working_calls.csv.gz", usecols=["study", "library", "bc", "celltype", "chrom", "state", "reliable"])
CHR = [f"chr{i}" for i in range(1, 21)] + ["chrX"]
def chasm_p(x, mu, size):
    p = size / (size + mu); cdf = nbinom.cdf(x, size, p)
    return np.where(x > mu, 1 - cdf, cdf)
rows, check = [], []
for f in sorted(glob.glob(f"{C}/model1_gc_untrim_chromdisp/*/chasm_all_mode.csv")):
    lib = f.split("/")[-2]
    d = pd.read_csv(f, usecols=["chrom", "barcode", "lib_size", "read_depth", "expected_depth", "phi", "p_val", "p_val_adjust"])
    d["chrom"] = d.chrom.str.replace("_depth", "", regex=False); d["bc"] = d.barcode.str.split("-").str[0]
    sig = d[d.p_val_adjust < 1e-3]; pstar = sig.p_val.max() if len(sig) else 1e-3 / len(d)
    d = d[d.chrom.isin(CHR)].merge(wc[wc.library == lib][["bc", "chrom", "celltype", "state", "reliable", "study"]], on=["bc", "chrom"])
    s = d.sample(min(len(d), 3000), random_state=1); check.append(pd.DataFrame({"lib": lib, "mine": chasm_p(s.read_depth.values, s.expected_depth.values, s.phi.values), "chasm": s.p_val.values}))
    d = d[(d.state == "neutral") & d.reliable].copy()
    L = d.groupby("bc").read_depth.transform("sum").values; x = np.round(d.read_depth.values).astype(int); mu = d.expected_depth.values; ph = d.phi.values
    for name, sgn, add in [("1-copy loss", -1, None), ("1-copy gain", 1, 0.5), ("2-copy loss", -1, "zero"), ("2-copy gain", 1, 1.0)]:
        if add is None: x2 = rng.binomial(x, 0.5)
        elif add == "zero": x2 = np.zeros_like(x)
        else: x2 = x + rng.binomial(x, add)
        mu2 = mu * (L - x + x2) / L
        p = chasm_p(x2, mu2, ph); called = (p < pstar) & (np.sign(x2 - mu2) == sgn)
        rows.append(pd.DataFrame({"study": d.study.values, "library": lib, "celltype": d.celltype.values, "chrom": d.chrom.values, "change": name, "called": called,
                                  "depth": d.read_depth.values, "lib_size": L, "ratio": 2 * x2 / mu2}))
    print(lib, len(d), f"p* = {pstar:.2e}", flush=True)
ck = pd.concat(check); ok = np.isclose(ck.mine, ck.chasm, rtol=1e-3, atol=1e-6).mean()
print(f"p-value reproduction: {100 * ok:.1f}% of sampled tests match CHASM p_val (median |diff| {np.median(np.abs(ck.mine - ck.chasm)):.2e})")
R = pd.concat(rows, ignore_index=True)
R["depth_q"] = R.groupby("study").lib_size.transform(lambda v: pd.qcut(v.rank(method="first"), 4, labels=["Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"]))
def summ(g): return pd.Series({"n_tests": len(g), "sensitivity_pct": 100 * g.called.mean(), "median_reads_on_chrom": g.depth.median()})
S = pd.concat([R.groupby(["study", "change"]).apply(summ, include_groups=False).reset_index().assign(group="all"),
               R.groupby(["study", "change", "depth_q"], observed=True).apply(summ, include_groups=False).reset_index().rename(columns={"depth_q": "group"})])
S.to_csv(f"{T}/spikein_power.csv", index=False)
R.groupby(["study", "change", "chrom"]).apply(summ, include_groups=False).reset_index().to_csv(f"{T}/spikein_power_by_chrom.csv", index=False)
R.groupby(["study", "change", "celltype"]).apply(summ, include_groups=False).reset_index().to_csv(f"{T}/spikein_power_by_celltype.csv", index=False)
pd.set_option("display.width", 200)
print(S.round(2).to_string(index=False))
CT = R.groupby(["study", "change", "celltype"]).called.mean().mul(100).round(1).unstack("change")
print(CT.to_string())
