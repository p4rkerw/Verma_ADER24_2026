"""Why GC-rich chromosomes are problematic in DEFND-seq (2026-10-31).
1. Per-nucleus GC slope (raw 1 Mb bins, atlas kept bins): slope of log2((O + 1) / (E + 1)) on bin GC, E = library bin profile x nucleus total
   (weights E). Spread across nuclei (SD, 5-95% range) in the 2 DEFND libraries vs the 99 atlas libraries (up to 1,000 nuclei each).
2. Does it survive GC correction? CHASM chromosome dispersion model gamma (GC-corrected chromosome counts) per nucleus x chromosome:
   Spearman(raw GC slope, gamma) per chromosome, DEFND vs a 12-library atlas sample.
3. Are the calls on GC-rich chromosomes (chr15/16/17/19/20/22) in nuclei with extreme GC slopes? Slope percentile of called nuclei.
Outputs: gc_bias/slope_by_library.csv, residual_coupling.csv, calls_vs_slope.csv"""
import os, numpy as np, pandas as pd, scipy.io as sio
from scipy.stats import spearmanr
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; O = f"{H}/gc_bias"; rng = np.random.default_rng(3)
src = open(f"{H}/chasm_chromosome_dispersion/chasm_chromdisp.py").read(); exec(src[:src.index("SUM, RNA, BYC, BYCT")])
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values
gcv = B.gc.values[keep]; chrom = B.chrom.values[keep]; gcc = B.groupby("chrom").gc.mean()
def slopes(M):
    M = M[:, keep].astype(float); prof = M.sum(0) / M.sum(); E = M.sum(1)[:, None] * prof[None, :]; y = np.log2((M + 1) / (E + 1)); w = E
    xm = (w * gcv).sum(1) / w.sum(1); ym = (w * y).sum(1) / w.sum(1)
    return ((w * (gcv - xm[:, None]) * (y - ym[:, None])).sum(1) / (w * (gcv - xm[:, None]) ** 2).sum(1))
rows, sl = [], {}
for ds, W in [("DEFND", f"{H}/wavelet"), ("atlas", f"{K}/wavelet")]:
    for f in sorted(os.listdir(f"{W}/bins_raw")):
        if not f.endswith(".mtx.gz"): continue
        lib = f[:-7]; M = sio.mmread(f"{W}/bins_raw/{f}").T.tocsr(); cells = open(f"{W}/bins_raw/{lib}_cells.txt").read().split()[:M.shape[0]]
        idx = np.arange(M.shape[0]) if M.shape[0] <= 1000 else np.sort(rng.choice(M.shape[0], 1000, replace=False))
        s = slopes(M[idx].toarray()); sl[(ds, lib)] = pd.Series(s, index=[cells[i].replace("-", ".") for i in idx])
        rows.append(dict(dataset=ds, library=lib, n=len(s), sd=s.std(), p05=np.quantile(s, .05), p95=np.quantile(s, .95), median=np.median(s)))
S = pd.DataFrame(rows); S.to_csv(f"{O}/slope_by_library.csv", index=False)
print(S.groupby("dataset")[["sd", "p05", "p95", "median"]].describe().T.round(2).loc[(slice(None), ["50%", "min", "max"]), :].to_string())
print(S[S.dataset == "DEFND"].round(2).to_string(index=False)); print("DEFND SD above % of atlas libs:", [round(100 * (S[S.dataset == "atlas"].sd < v).mean()) for v in S[S.dataset == "DEFND"].sd])
# residual coupling after correction
atlas_libs = S[S.dataset == "atlas"].sort_values("sd").library.values[np.linspace(0, len(S[S.dataset == "atlas"]) - 1, 12).astype(int)]
cr, cv = [], []
for ds, W, libs in [("DEFND", f"{H}/wavelet", S[S.dataset == "DEFND"].library.values), ("atlas", f"{K}/wavelet", atlas_libs)]:
    for lib in libs:
        c = ctab(W, lib); d = pd.read_csv(f"{W}/chrom_counts/{lib}_real.csv.gz", usecols=["ID", "chrom_name", "count"]).merge(c[["ID", "celltype", "barcode"]], on="ID")
        m = model(d); s = sl[(ds, lib)]; m = m[m.ID.isin(s.index)].copy(); m["slope"] = m.ID.map(s)
        for ch, g in m.groupby("chrom_name"):
            cr.append(dict(dataset=ds, library=lib, chrom=ch, gc=gcc[ch], rho=spearmanr(g.slope, g.gamma).statistic))
        m["pct"] = m.slope.rank(pct=True); m["gcrich"] = m.chrom_name.isin(["chr15", "chr16", "chr17", "chr19", "chr20", "chr22"])
        for st in ["loss", "gain"]:
            for gr in [True, False]:
                v = m[(m[st]) & (m.gcrich == gr)].pct
                cv.append(dict(dataset=ds, library=lib, state=st, gc_rich=gr, n=len(v), median_slope_pct=v.median(), pct_in_outer_10pct=100 * ((v < .1) | (v > .9)).mean() if len(v) else np.nan))
C = pd.DataFrame(cr); C.to_csv(f"{O}/residual_coupling.csv", index=False); V = pd.DataFrame(cv); V.to_csv(f"{O}/calls_vs_slope.csv", index=False)
pd.set_option("display.width", 250)
P = C.groupby(["dataset", "chrom"]).agg(gc=("gc", "first"), rho=("rho", "median")).reset_index().pivot(index=["chrom"], columns="dataset", values="rho").join(gcc.rename("gc")).sort_values("gc")
print(P.round(2).to_string()); print("corr(chrom GC, rho):", P[["gc", "DEFND"]].corr().iloc[0, 1].round(2), "DEFND;", P[["gc", "atlas"]].corr().iloc[0, 1].round(2), "atlas")
print(V.groupby(["dataset", "state", "gc_rich"]).agg(n=("n", "sum"), median_slope_pct=("median_slope_pct", "median"), outer10=("pct_in_outer_10pct", "median")).round(2).to_string())
