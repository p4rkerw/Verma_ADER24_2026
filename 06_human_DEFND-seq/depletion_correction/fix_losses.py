"""DEFND loss-only calling with depletion / technical-factor correction and a null-calibrated threshold (2026-10-31).
Counts: GC-corrected 1 Mb bins (bin_qc/mtx, real + matched null) summed per chromosome after one of:
  M0 none; A depletion covariate: per library x chromosome, log2((count + 1) / (E + 1)) (E = nucleus total x celltype chromosome share) regressed on the
  nucleus's TSS fraction and FRiP (cellranger singlecell.csv; nucleosome/gc_vs_accessibility.csv), count divided by 2^fit;
  B LOCO technical factors k = 10 (bin level, as bin_qc.py); C = B then A.
Model: CHASM chromosome dispersion (chasm_chromdisp.py model()); LOSS calls only (gamma < 1), threshold = the largest padj cut in {1e-3 ... 1e-12} at which
the matched null has <= 0.3% of nuclei with an autosomal loss. Scores: % nuclei with a loss (real / null), losses, RNA log2 O/E (all, flagged GC-rich,
low-GC), chromosomes with significant cis RNA drop (Mann-Whitney vs neutral, BH, >= 3 calls), % losses on flagged chromosomes, trans RNA,
no-call CN SD, celltype loss rates. Output: bin_qc/fix_scores.csv, fix_calls_<method>.csv.gz, fix_celltype.csv"""
import numpy as np, pandas as pd, scipy.io as sio
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; Q = f"{H}/bin_qc"
exec(open(f"{Q}/bin_qc.py").read().split("# 1. diagnostics")[0])           # load(), expected(), binfo(), model(), ctab(), rna_table() ...
exec("def loco" + open(f"{Q}/bin_qc.py").read().split("def loco")[1].split("rna = rna_table")[0])   # loco(), chrom_counts()
acc = pd.read_csv(f"{H}/nucleosome/gc_vs_accessibility.csv").set_index(["library", "barcode"])
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
def counts(lib, run, method):
    M, bins, cells, ct = load(lib, run, f"{H}/wavelet"); E = expected(M, ct)
    if method in ("B", "C"): M = loco(M, bins, E, 10)
    ch = np.array([b.split("_")[0] for b in bins]); C = pd.DataFrame({c: M[:, ch == c].sum(1) for c in np.unique(ch)}, index=cells)
    if method in ("A", "C"):
        tot = C.sum(1); cov = acc.loc[lib].reindex(cells)[["TSS_frac", "FRiP"]].fillna(acc.loc[lib][["TSS_frac", "FRiP"]].median())
        Xd = np.c_[np.ones(len(C)), cov.values]
        for c in C.columns:
            sh = pd.Series(C[c].values / tot.values, index=cells).groupby(ct).transform("median").values
            y = np.log2((C[c].values + 1) / (tot.values * sh + 1)); b, *_ = np.linalg.lstsq(Xd, y, rcond=None); C[c] = C[c].values / 2 ** (Xd @ b - (Xd @ b).mean())
    ids = [x.replace("-", ".") for x in cells]; d = C.set_axis(ids).reset_index(names="ID").melt(id_vars="ID", var_name="chrom_name", value_name="count")
    c_ = ctab(f"{H}/wavelet", lib); m = model(d.merge(c_[["ID", "celltype", "barcode"]], on="ID")); m["library"] = lib; return m.merge(c_[["ID", "barcode"]], on="ID")
rna = rna_table("DEFND"); FLAG = ["chr11", "chr15", "chr16", "chr17", "chr19", "chr20", "chr22"]; LIBS = ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"]
S, CT = [], []
for meth in ["M0", "A", "B", "C"]:
    R = pd.concat([counts(l, "real", meth) for l in LIBS], ignore_index=True); N = pd.concat([counts(l, "null", meth) for l in LIBS], ignore_index=True)
    au, aun = R.chrom_name != "chrX", N.chrom_name != "chrX"
    rate = lambda X, a, t: 100 * X[a & (X.gamma < 1) & (X.padj < t)].groupby(["library", "ID"]).size().shape[0] / X[["library", "ID"]].drop_duplicates().shape[0]
    thr = None
    for t in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12]:
        if rate(N, aun, t) <= 0.3: thr = t; break
    R["lossc"] = (R.gamma < 1) & (R.padj < thr); N["lossc"] = (N.gamma < 1) & (N.padj < thr)
    R = R.merge(rna, on=["library", "barcode", "chrom_name"], how="left")
    called = R[au].groupby(["library", "ID"]).lossc.any().rename("called"); R = R.join(called, on=["library", "ID"])
    g = R[~R.called & R.umi.notna()].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
    R = R.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"]); R["rna"] = np.log2((R.umi + .5) / (R.total * R.sh + .5))
    L = R[au & R.lossc]; fl = L.chrom_name.isin(FLAG)
    tr = R.merge(L[["library", "ID"]].drop_duplicates(), on=["library", "ID"]); tr = tr[~tr.lossc & (tr.chrom_name != "chrX")].rna.median()
    pv = []
    for c, x in R[au].groupby("chrom_name"):
        v = x.loc[x.lossc, "rna"].dropna(); n0 = x.loc[~x.called, "rna"].dropna()
        if len(v) >= 3: pv.append((c, v.median(), mannwhitneyu(v, n0).pvalue))
    P = pd.DataFrame(pv, columns=["chrom", "med", "p"]); P["padj"] = multipletests(P.p, method="fdr_bh")[1] if len(P) else []
    nc = R[au & ~R.lossc]
    S.append(dict(method=meth, padj_threshold=thr, pct_nuclei_loss=rate(R, au, thr), pct_nuclei_loss_null=rate(N, aun, thr), losses=len(L), losses_HK2794=int((L.library == LIBS[0]).sum()),
                  loss_rna=L.rna.median(), loss_rna_lowGC=L[~fl].rna.median(), loss_rna_flagged=L[fl].rna.median(), pct_losses_flagged=100 * fl.mean(),
                  pct_losses_rna_below_m05=100 * (L.rna < -.5).mean(), trans_rna=tr, chroms_tested=len(P), chroms_supported=int(((P.padj < .05) & (P.med < 0)).sum()),
                  nocall_cn_sd=2 * nc.gamma.std(), null_cn_sd=2 * N[aun].gamma.std(), loss_cn_median=2 * L.gamma.median()))
    L.drop(columns=["sh"]).to_csv(f"{Q}/fix_calls_{meth}.csv.gz", index=False)
    ct = R[au].groupby(["celltype", "library", "ID"]).lossc.any().groupby("celltype").agg(nuclei="size", loss_pct="mean"); ct["loss_pct"] *= 100; ct["method"] = meth; CT.append(ct.reset_index())
    print(meth, "done", flush=True); pd.DataFrame(S).round(4).to_csv(f"{Q}/fix_scores.csv", index=False)
pd.concat(CT).round(2).to_csv(f"{Q}/fix_celltype.csv", index=False)
pd.set_option("display.width", 250); print(pd.DataFrame(S).round(3).T.to_string())
C2 = pd.concat(CT); print(C2[C2.nuclei >= 100].pivot_table(index="celltype", columns="method", values="loss_pct").round(2).sort_values("C", ascending=False).to_string())
