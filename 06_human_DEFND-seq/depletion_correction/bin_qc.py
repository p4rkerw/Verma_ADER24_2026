"""Extra variability in human DEFND-seq: problem 1 Mb bins and corrections (2026-10-31).
Input: GC-corrected 1 Mb bins (atlas step 1 output) exported to bin_qc/mtx (export_bins.R): DEFND HK2794/HK3041 and 10 atlas Multiome
reference libraries (atlas_ref_libs.txt).
1. Bin diagnostics per library: E = nucleus total x celltype bin share (>= 30 nuclei, else library); excess variance of bin b =
   (1.4826 MAD(O/E))^2 - median(1/E) (robust, Poisson removed); bias loading = Spearman of log2((O+1)/(E+1)) with the nucleus GC slope (raw).
   DEFND bin excess = mean of the 2 libraries; atlas = median of 10. Flag = top 10 / 20% DEFND excess.
2. Corrections, scored with the CHASM chromosome dispersion model on real and matched null (same transform applied to the null matrix):
   M0 all bins (current); M1 drop top 10% / 20% excess bins; M2 LOCO technical-factor removal: for target chromosome c, SVD of the centred
   log-ratio matrix on bins NOT on c, top k nucleus scores (k = 2, 5, 10), regress chromosome c's bins on them, divide counts by 2^fit
   (a real event on c cannot shape the factors); M3 = M1 (10%) + M2 (k = 5).
   Scores: no-call CN (2 x gamma) SD and IQR, null SD, % nuclei with a call (real / null), loss RNA log2 O/E (all, low-GC, flagged GC-rich),
   % of losses on flagged GC-rich chromosomes, gain RNA.
Outputs: bin_qc/bin_metrics.csv, method_scores.csv, flagged_bins_top10.csv"""
import numpy as np, pandas as pd, scipy.io as sio
from scipy.stats import spearmanr
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; Q = f"{H}/bin_qc"; X_ = f"{Q}/mtx"
src = open(f"{H}/chasm_chromosome_dispersion/chasm_chromdisp.py").read(); exec(src[:src.index("SUM, RNA, BYC, BYCT")])
DEF = ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"]; REF = open(f"{Q}/atlas_ref_libs.txt").read().split()
FLAGCH = ["chr11", "chr15", "chr16", "chr17", "chr19", "chr20", "chr22"]
gcb = pd.read_csv(f"{K}/wavelet/bins_1mb.csv")
def load(lib, run, W):
    M = sio.mmread(f"{X_}/{lib}_{run}.mtx").T.toarray().astype(float); bins = open(f"{X_}/{lib}_bins.txt").read().split(); cells = open(f"{X_}/{lib}_cells.txt").read().split()
    c = ctab(W, lib); ct = c.set_index("barcode").celltype.reindex(cells).fillna(".lib").values
    return M, bins, cells, ct
def expected(M, ct):
    E = np.zeros_like(M); tot = M.sum(1)
    for k in np.unique(ct):
        j = ct == k if (ct == k).sum() >= 30 else np.ones(len(ct), bool); p = M[j].sum(0) / M[j].sum(); E[ct == k] = tot[ct == k, None] * p[None, :]
    return E
def binfo(bins):
    b = pd.DataFrame([x.split("_") for x in bins], columns=["chrom", "start", "end", "arm"]); b["start"] = b.start.astype(int)
    return b.merge(gcb[["chrom", "start", "gc"]], on=["chrom", "start"], how="left")
def gc_slope(L, gc, E):
    w = E; xm = (w * gc).sum(1) / w.sum(1); ym = (w * L).sum(1) / w.sum(1)
    return (w * (gc - xm[:, None]) * (L - ym[:, None])).sum(1) / (w * (gc - xm[:, None]) ** 2).sum(1)
# 1. diagnostics
rows = []
for lib, W in [(l, f"{H}/wavelet") for l in DEF] + [(l, f"{K}/wavelet") for l in REF]:
    M, bins, cells, ct = load(lib, "real", W); E = expected(M, ct); bi = binfo(bins); R = M / np.maximum(E, 1e-9)
    mad = 1.4826 * np.median(np.abs(R - np.median(R, 0)), 0); ex = mad ** 2 - np.median(1 / np.maximum(E, 1e-9), 0)
    L = np.log2((M + 1) / (E + 1)); sl = gc_slope(L, bi.gc.values[None, :], E)
    rho = np.array([spearmanr(L[:, j], sl).statistic for j in range(L.shape[1])])
    rows.append(bi.assign(library=lib, dataset="DEFND" if lib in DEF else "atlas", excess=ex, bias_rho=rho, mean_E=E.mean(0)))
    print(lib, flush=True)
D = pd.concat(rows); D.to_csv(f"{Q}/bin_metrics_by_library.csv.gz", index=False)
agg = D.groupby(["chrom", "start", "arm", "gc", "dataset"]).agg(excess=("excess", "median"), bias_rho=("bias_rho", "median")).reset_index().pivot_table(index=["chrom", "start", "arm", "gc"], columns="dataset", values=["excess", "bias_rho"]).reset_index()
agg.columns = ["_".join([c for c in col if c]) for col in agg.columns]; agg["ratio"] = agg.excess_DEFND / agg.excess_atlas.clip(lower=1e-4)
agg["flag10"] = agg.excess_DEFND >= agg.excess_DEFND.quantile(.9); agg["flag20"] = agg.excess_DEFND >= agg.excess_DEFND.quantile(.8)
agg.to_csv(f"{Q}/bin_metrics.csv", index=False); agg[agg.flag10].sort_values("excess_DEFND", ascending=False).to_csv(f"{Q}/flagged_bins_top10.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 100)
print("median excess DEFND {:.4f} atlas {:.4f}; corr(excess_DEFND, gc) {:.2f}; corr(excess_DEFND, |bias_rho|) {:.2f}".format(agg.excess_DEFND.median(), agg.excess_atlas.median(), agg[["excess_DEFND", "gc"]].corr(method="spearman").iloc[0, 1], spearmanr(agg.excess_DEFND, agg.bias_rho_DEFND.abs()).statistic))
print(agg.groupby("chrom").agg(n=("flag10", "size"), flag10=("flag10", "sum"), excess=("excess_DEFND", "median"), atlas=("excess_atlas", "median"), gc=("gc", "mean")).sort_values("gc").round(4).to_string())
print(agg.sort_values("excess_DEFND", ascending=False).head(15).round(3).to_string(index=False))
# 2. corrections
def chrom_counts(M, bins, keep):
    ch = np.array([b.split("_")[0] for b in bins]); return {c: M[:, (ch == c) & keep].sum(1) for c in np.unique(ch)}
def loco(M, bins, E, k):
    ch = np.array([b.split("_")[0] for b in bins]); L = np.log2((M + 1) / (E + 1)); L = L - L.mean(0); out = M.copy()
    for c in np.unique(ch):
        o = ch != c; U, s, Vt = np.linalg.svd(L[:, o], full_matrices=False); S = U[:, :k]
        beta, *_ = np.linalg.lstsq(S, L[:, ch == c], rcond=None); out[:, ch == c] = M[:, ch == c] / 2 ** (S @ beta)
    return out
rna = rna_table("DEFND")
def score(name, prep):
    res = {}
    for run in ["real", "null"]:
        parts = []
        for lib in DEF:
            M, bins, cells, ct = load(lib, run, f"{H}/wavelet"); Mc, keep = prep(M, bins, ct)
            cc = chrom_counts(Mc, bins, keep); ids = [x.replace("-", ".") for x in cells]
            d = pd.DataFrame([(i, c, v) for c, arr in cc.items() for i, v in zip(ids, arr)], columns=["ID", "chrom_name", "count"]).merge(ctab(f"{H}/wavelet", lib)[["ID", "celltype", "barcode"]], on="ID")
            m = model(d); m["library"] = lib; parts.append(m.merge(ctab(f"{H}/wavelet", lib)[["ID", "barcode"]], on="ID"))
        res[run] = pd.concat(parts, ignore_index=True)
    Rr, Nn = res["real"], res["null"]; Rr = Rr.merge(rna, on=["library", "barcode", "chrom_name"], how="left")
    au = Rr.chrom_name != "chrX"; called = Rr[au].groupby(["library", "ID"]).apply(lambda g: (g.loss | g.gain).any(), include_groups=False).rename("called"); Rr = Rr.join(called, on=["library", "ID"])
    g = Rr[~Rr.called & Rr.umi.notna()].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
    Rr = Rr.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"]); Rr["rna"] = np.log2((Rr.umi + .5) / (Rr.total * Rr.sh + .5))
    nc = Rr[au & ~Rr.loss & ~Rr.gain]; nn = Nn[Nn.chrom_name != "chrX"]; L = Rr[au & Rr.loss]; Gn = Rr[au & Rr.gain]; fl = L.chrom_name.isin(FLAGCH)
    pn = lambda x: 100 * x[x.chrom_name != "chrX"].groupby(["library", "ID"]).apply(lambda g: (g.loss | g.gain).any(), include_groups=False).mean()
    return dict(method=name, nocall_cn_sd=2 * nc.gamma.std(), nocall_cn_iqr=2 * (nc.gamma.quantile(.75) - nc.gamma.quantile(.25)), null_cn_sd=2 * nn.gamma.std(),
                pct_nuclei_called=pn(Rr), pct_nuclei_called_null=pn(Nn), losses=len(L), gains=len(Gn), loss_rna=L.rna.median(), loss_rna_lowGC=L[~fl].rna.median(),
                loss_rna_flagged=L[fl].rna.median(), pct_losses_flagged=100 * fl.mean(), pct_losses_rna_below_m05=100 * (L.rna < -.5).mean(), gain_rna=Gn.rna.median())
fl10 = set(zip(agg[agg.flag10].chrom, agg[agg.flag10].start)); fl20 = set(zip(agg[agg.flag20].chrom, agg[agg.flag20].start))
def keepmask(bins, S): return np.array([(b.split("_")[0], int(b.split("_")[1])) not in S for b in bins])
METH = {"M0 all bins": lambda M, b, ct: (M, np.ones(len(b), bool)),
        "M1 drop top 10% bins": lambda M, b, ct: (M, keepmask(b, fl10)), "M1 drop top 20% bins": lambda M, b, ct: (M, keepmask(b, fl20)),
        "M2 LOCO factors k=2": lambda M, b, ct: (loco(M, b, expected(M, ct), 2), np.ones(len(b), bool)),
        "M2 LOCO factors k=5": lambda M, b, ct: (loco(M, b, expected(M, ct), 5), np.ones(len(b), bool)),
        "M2 LOCO factors k=10": lambda M, b, ct: (loco(M, b, expected(M, ct), 10), np.ones(len(b), bool)),
        "M3 drop 10% + LOCO k=5": lambda M, b, ct: (loco(M, b, expected(M, ct), 5), keepmask(b, fl10))}
S = []
for nm, f in METH.items(): S.append(score(nm, f)); print(nm, flush=True); pd.DataFrame(S).round(3).to_csv(f"{Q}/method_scores.csv", index=False)
print(pd.DataFrame(S).round(3).to_string(index=False))
