"""Somatic chrY copy number in the rat studies (ADER24, RAID25) (2026-10-27): loss of Y (LOY) and gain of Y (GOY) per male nucleus.
Same design as the human LOY model (kidney_atlas_99/loy/scripts/01_loy_model.py) plus a gain component. DNA only; RNA (03) validates.
Input: GC-corrected CHASM chromosome depths per nucleus (model1_gc_untrim_chromdisp/<lib>/chasm_all_mode.csv, rounded; chrY_depth = reads on chrY).
(2026-10-27: raw counts made chrY track each cell's GC bias - chrY is the most AT-rich chromosome, 38.9% GC - so its correlation with each chromosome
followed that chromosome's GC content (chrX +0.42, chr10 -0.51 in ADER24) and the "present" distribution was ~2x too wide; the raw-count run, whose
gain estimates were absorbed overdispersion, is kept in raw_counts_run/.)
nuclei / celltypes = v1 working set; sex per library from the chrY share (male 2.6e-3 to 1.6e-2, female 4e-5 to 3e-4).
Per male nucleus: y = chrY reads, T = all reads. Components (NB, size k per library by moments on confident Y-present nuclei):
  present NB(mu1 = T s1), s1 = posterior-weighted chrY share of Y-present nuclei of the same library x celltype (library if < 30 nuclei);
  loss    NB(mu0 = T s0), s0 = pooled female chrY share (ADER24 females; the only females);
  gain    NB(2 mu1)  (one extra Y).
Mixture weights per library x celltype (EM, iterated with s1 / k) -> posteriors. Calls: testable = mu1 >= 8; LOY = P(loss) >= 0.9, GOY = P(gain) >= 0.9,
XY = P(present) >= 0.9; else indeterminate. Prevalence = maximum-likelihood mixture weights per group (all depths). Simulation recovery: every male
nucleus redrawn from the present model, a known fraction from the loss or gain model, re-estimated. Null check for gains: within confidently-XY
nuclei the observed upper tail vs the NB model (PIT).
Outputs (chrY_rat/): calls.csv.gz, prevalence_libct.csv, prevalence_library.csv, prevalence_celltype.csv, recovery.csv, depth.csv, sex_check.csv"""
import glob, os, numpy as np, pandas as pd
from scipy.stats import nbinom
from scipy.optimize import minimize
C = "/mnt/h/scratch/RAID25/chasm"; O = f"{C}/chrY_rat"; rng = np.random.default_rng(41); pd.set_option("display.width", 220)
COMP = ["loss", "present", "gain"]
wc = pd.read_csv(f"{C}/cna_analysis/v1_working/working_calls.csv.gz", usecols=["library", "bc", "celltype", "diet", "sex"]).drop_duplicates(["library", "bc"])
lib = pd.read_csv(f"{C}/explorer/data/libraries.csv")[["library", "study", "sex", "diet", "treatment", "rat"]]
rows = []
for f in sorted(glob.glob(f"{C}/model1_gc_untrim_chromdisp/*/chasm_all_mode.csv")):
    l = f.split("/")[-2]; d = pd.read_csv(f, usecols=["chrom", "barcode", "read_depth"])
    w = d.pivot_table(index="barcode", columns="chrom", values="read_depth", aggfunc="sum").fillna(0).round()
    rows.append(pd.DataFrame({"library": l, "bc": w.index.str.split("-").str[0], "T": w.sum(1).values, "y": w["chrY_depth"].values, "x": w["chrX_depth"].values}))
D = pd.concat(rows).merge(wc[["library", "bc", "celltype"]], on=["library", "bc"]).merge(lib, on="library")
S = D.groupby("library").agg(study=("study", "first"), sex_meta=("sex", "first"), n=("y", "size"), y=("y", "sum"), T=("T", "sum"), x=("x", "sum")).reset_index()
S["chrY_share"] = S.y / S["T"]; S["chrX_share"] = S.x / S["T"]; S["genotype"] = np.where(S.chrY_share > 1e-3, "XY", "XX"); S["agrees"] = (S.genotype == "XY") == (S.sex_meta == "M")
S.sort_values("chrY_share").to_csv(f"{O}/sex_check.csv", index=False); print(S[["library", "sex_meta", "genotype", "chrY_share", "agrees"]].to_string(index=False))
s0 = D[D.library.isin(S[S.genotype == "XX"].library)].pipe(lambda g: g.y.sum() / g["T"].sum()); print("female background chrY share:", s0)
M = D[D.library.isin(S[S.genotype == "XY"].library)].copy().reset_index(drop=True); M["mu0"] = M["T"] * s0
P = np.tile([.01, .98, .01], (len(M), 1))
def nbl(y, mu, k): return nbinom.logpmf(y, k, k / (k + mu))
for it in range(8):
    w = P[:, 1]
    g = M.assign(wy=w * M.y, wT=w * M["T"], w=w).groupby(["library", "celltype"]).agg(wy=("wy", "sum"), wT=("wT", "sum"), n=("w", "size"))
    gl = M.assign(wy=w * M.y, wT=w * M["T"]).groupby("library").agg(wy=("wy", "sum"), wT=("wT", "sum"))
    M["s1"] = M.set_index(["library", "celltype"]).index.map((g.wy / g.wT).where(g.n >= 30)).values; M["s1"] = M.s1.fillna(M.library.map(gl.wy / gl.wT))
    M["mu1"] = M["T"] * M.s1
    ok = (P[:, 1] > .95) & (M.mu1 >= 5); kk = {}
    for lb, gg in M[ok].groupby("library"):
        v = ((gg.y - gg.mu1) ** 2 - gg.mu1).sum() / (gg.mu1 ** 2).sum(); kk[lb] = 1 / max(v, 1e-3)
    M["k"] = M.library.map(kk)
    L = np.column_stack([nbl(M.y, M.mu0, M.k), nbl(M.y, M.mu1, M.k), nbl(M.y, 2 * M.mu1, M.k)])
    pri = pd.DataFrame(P, columns=COMP).assign(library=M.library, celltype=M.celltype).groupby(["library", "celltype"])[COMP].transform("mean").clip(1e-4, None).values if it else np.tile([.01, .98, .01], (len(M), 1))
    A = L + np.log(pri); A -= A.max(1, keepdims=True); P = np.exp(A); P /= P.sum(1, keepdims=True)
    print("iter", it, "mean P loss %.4f gain %.4f; median k %.1f" % (P[:, 0].mean(), P[:, 2].mean(), np.median(list(kk.values()))), flush=True)
for i, c in enumerate(COMP): M[f"p_{c}"] = P[:, i]; M[f"l_{c}"] = L[:, i]
M["testable"] = M.mu1 >= 8
M["call"] = np.select([~M.testable, M.p_loss >= .9, M.p_gain >= .9, M.p_present >= .9], ["low depth", "LOY", "GOY", "XY"], "indeterminate")
M["ratio"] = (M.y + .5) / (M.mu1 + .5)
M.drop(columns=[f"l_{c}" for c in COMP]).round(5).to_csv(f"{O}/calls.csv.gz", index=False); print(M.groupby("study").call.value_counts().unstack().to_string())
def mle(Lm):
    Lm = np.asarray(Lm, float)
    if len(Lm) < 30: return [np.nan] * 3
    m = Lm.max(1, keepdims=True); E = np.exp(Lm - m)
    def f(t): p = np.exp(np.r_[t, 0]); p /= p.sum(); return -np.log(E @ p[[0, 2, 1]] + 1e-300).sum()   # t = log-odds of loss, gain vs present
    r = minimize(f, [-4, -4], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-6, "maxiter": 2000}); p = np.exp(np.r_[r.x, 0]); p /= p.sum()
    return [100 * p[0], 100 * p[2], 100 * p[1]]   # loss, present, gain (%)
LC = [f"l_{c}" for c in COMP]
def prev(g):
    lo, pr, ga = mle(g[LC].values); t = g[g.testable]
    return pd.Series({"n_nuclei": len(g), "n_testable": len(t), "loy_est_pct": lo, "goy_est_pct": ga, "loy_called_pct": 100 * (t.call == "LOY").mean() if len(t) else np.nan,
                      "goy_called_pct": 100 * (t.call == "GOY").mean() if len(t) else np.nan})
M.groupby(["study", "library", "celltype"]).apply(prev, include_groups=False).reset_index().to_csv(f"{O}/prevalence_libct.csv", index=False)
PL = M.groupby(["study", "library", "rat", "diet", "treatment"]).apply(prev, include_groups=False).reset_index(); PL.to_csv(f"{O}/prevalence_library.csv", index=False); print(PL.round(2).to_string(index=False))
PC = pd.concat([M.groupby(["study", "celltype"]).apply(prev, include_groups=False).reset_index(), M.groupby("study").apply(prev, include_groups=False).reset_index().assign(celltype="ALL")])
boot = []
for st, gs in M.groupby("study"):
    libs = gs.library.unique(); by = {l: g for l, g in gs.groupby("library")}
    for b in range(100):
        s = pd.concat([by[l] for l in rng.choice(libs, len(libs))]); e = mle(s[LC].values); boot.append(dict(study=st, b=b, loy=e[0], goy=e[2]))
B = pd.DataFrame(boot).groupby("study").agg(loy_lo=("loy", lambda v: v.quantile(.025)), loy_hi=("loy", lambda v: v.quantile(.975)), goy_lo=("goy", lambda v: v.quantile(.025)), goy_hi=("goy", lambda v: v.quantile(.975))).reset_index()
PC = PC.merge(B.assign(celltype="ALL"), on=["study", "celltype"], how="left"); PC.to_csv(f"{O}/prevalence_celltype.csv", index=False); print(PC.round(2).to_string(index=False))
rc = []
for st, g in M.groupby("study"):
    g = g.sample(min(len(g), 60000), random_state=1); mu1, mu0, k = g.mu1.values, g.mu0.values, g.k.values
    for kind, mult in [("loss", None), ("gain", 2.0)]:
        for fr in [0, .01, .02, .05, .1]:
            y = rng.negative_binomial(k, k / (k + mu1)); m_ = rng.random(len(y)) < fr; mm = mu0[m_] if kind == "loss" else 2 * mu1[m_]
            y[m_] = rng.negative_binomial(k[m_], k[m_] / (k[m_] + mm)); Lm = np.column_stack([nbl(y, mu0, k), nbl(y, mu1, k), nbl(y, 2 * mu1, k)]); e = mle(Lm)
            rc.append(dict(study=st, injected=kind, injected_pct=100 * fr, est_loy_pct=e[0], est_goy_pct=e[2]))
R = pd.DataFrame(rc); R.to_csv(f"{O}/recovery.csv", index=False); print(R.round(2).to_string(index=False))
M["depth_bin"] = pd.cut(M.mu1, [0, 8, 20, 50, 100, 1e9], right=False, labels=["<8", "8-20", "20-50", "50-100", ">=100"])
DP = M.groupby(["study", "depth_bin"], observed=True).apply(lambda g: pd.Series({"n": len(g), **dict(zip(["loy_est_pct", "present", "goy_est_pct"], mle(g[LC].values)))}), include_groups=False).reset_index()
DP.drop(columns="present").to_csv(f"{O}/depth.csv", index=False); print(DP.round(2).to_string(index=False))
# PIT upper tail of confidently-XY nuclei: heavier than NB -> apparent gains may be overdispersion, not copies
X = M[(M.call == "XY")]; lo = np.where(X.y > 0, nbinom.cdf(X.y - 1, X.k, X.k / (X.k + X.mu1)), 0); hi = nbinom.cdf(X.y, X.k, X.k / (X.k + X.mu1))
pit = lo + rng.random(len(X)) * (hi - lo); print("PIT deciles (XY-called nuclei):", np.round(np.histogram(pit, np.linspace(0, 1, 11))[0] / len(pit) * 10, 2))
