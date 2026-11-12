"""chrX and chrY 1 Mb bin coverage: human DEFND-seq vs Multiome (2026-10-31).
Bins: atlas kept autosome/chrX bins (as 03_coverage.py) + the 22 male-specific chrY bins used for loss of Y (loy/bins_used.csv keep).
chrY counts: DEFND from wavelet/bins_raw/<lib>_chrY_bins.csv.gz; Multiome from the in-house atlas fragment files with local tabix
(S:/cellranger_multi_counts/<lib>/outs/atac_fragments.tsv.gz; the atlas tile matrices have no chrY), 2 insertions per fragment, annotated nuclei only.
Male comparison: HK2794 vs the 5 male in-house Multiome libraries (090922Nx, 091422Nx, 1-27Nx, A2, AJDV174). chrX also vs all Multiome (03_coverage.py).
Metric: bins covered per nucleus (count and % of the region), observed and with every nucleus thinned (multivariate hypergeometric over all
bins incl. chrY) to 4,000 and 10,000 insertions. Output: coverage/sexchrom_coverage.csv"""
import numpy as np, pandas as pd, scipy.io as sio, pysam
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; rng = np.random.default_rng(11)
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values; chrom = B.chrom.values[keep]
yb = pd.read_csv(f"{H}/loy/bins_used.csv", index_col=0); ykeep = yb.index[yb.keep].values; yidx = {b: i for i, b in enumerate(ykeep)}
nA = (chrom != "chrX").sum(); nX = (chrom == "chrX").sum(); nY = len(ykeep)
def chrY_from_frag(lib, cells):
    tb = pysam.TabixFile(f"/mnt/s/cellranger_multi_counts/{lib}/outs/atac_fragments.tsv.gz"); ci = {c: i for i, c in enumerate(cells)}; Y = np.zeros((len(cells), nY), np.int64)
    for row in tb.fetch("chrY"):
        f = row.split("\t"); i = ci.get(f[3])
        if i is None: continue
        for pos in (int(f[1]), int(f[2]) - 1):
            j = yidx.get((pos // 1_000_000) * 1_000_000)
            if j is not None: Y[i, j] += 1
    return Y
def summarise(lib, assay, sex, M):
    out = []
    for tag, D in [("observed", None), ("thin4000", 4000), ("thin10000", 10000)]:
        X = M if D is None else np.array([rng.multivariate_hypergeometric(r, D) for r in M[M.sum(1) >= D]])
        if len(X) < 20: continue
        P = X > 0; a, x, y = P[:, :nA], P[:, nA:nA + nX], P[:, nA + nX:]
        out.append(dict(library=lib, assay=assay, sex=sex, depth=tag, nuclei=len(X), median_insertions=np.median(X.sum(1)), auto_bins=a.sum(1).mean(), auto_pct=100 * a.mean(),
                        chrX_bins=x.sum(1).mean(), chrX_pct=100 * x.mean(), chrY_bins=y.sum(1).mean() if sex == "male" else np.nan, chrY_pct=100 * y.mean() if sex == "male" else np.nan,
                        chrY_insertions=np.median(X[:, nA + nX:].sum(1)) if sex == "male" else np.nan))
    return out
order = np.r_[np.where(chrom != "chrX")[0], np.where(chrom == "chrX")[0]]
rows = []
for lib, sex in [("HK2794-KYC-LN-01", "male"), ("HK3041-KYC-LN-01", "female")]:
    M = sio.mmread(f"{H}/wavelet/bins_raw/{lib}.mtx.gz").T.toarray()[:, keep][:, order]; cells = open(f"{H}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    y = pd.read_csv(f"{H}/wavelet/bins_raw/{lib}_chrY_bins.csv.gz"); y = y[y.chrY_bin_start.isin(ykeep)]
    Y = y.pivot_table(index="barcode", columns="chrY_bin_start", values="insertions", aggfunc="sum").reindex(index=cells, columns=ykeep).fillna(0).values.astype(np.int64)
    rows += summarise(lib, "DEFND-seq", sex, np.c_[M, Y]); print(lib, flush=True)
for lib in ["090922Nx", "091422Nx", "1-27Nx", "A2", "AJDV174"]:
    M = sio.mmread(f"{K}/wavelet/bins_raw/{lib}.mtx.gz").T.tocsr(); cells = open(f"{K}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    idx = np.sort(rng.choice(M.shape[0], min(1500, M.shape[0]), replace=False)); cells = [cells[i] for i in idx]
    X = M[idx].toarray()[:, keep][:, order]; Y = chrY_from_frag(lib, cells); rows += summarise(lib, "Multiome (in-house)", "male", np.c_[X, Y]); print(lib, flush=True)
R = pd.DataFrame(rows); R.to_csv(f"{H}/coverage/sexchrom_coverage.csv", index=False)
pd.set_option("display.width", 250); print(f"bins: autosomes {nA}, chrX {nX}, chrY {nY}"); print(R.round(1).to_string(index=False))
