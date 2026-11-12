"""Does the per-nucleus GC bias in human DEFND-seq reflect incomplete nucleosome depletion? (2026-10-31)
Per annotated nucleus: GC slope (raw 1 Mb bins, as gc_bias.py) vs cellranger per-barcode metrics (outs/singlecell.csv): FRiP = peak_region_fragments /
passed_filters, TSS fraction, promoter / enhancer / DNase-sensitive fractions, duplicate rate, mito fraction; plus fragments per nucleus.
Reasoning: a nucleus whose nucleosomes were not stripped behaves more like ATAC (reads concentrated in open chromatin: higher FRiP / TSS fraction).
Spearman per library; slope deciles. Also celltype means. Output: nucleosome/gc_vs_accessibility.csv, by_decile.csv"""
import numpy as np, pandas as pd, scipy.io as sio
from scipy.stats import spearmanr
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; O = f"{H}/nucleosome"; Z = "/mnt/z/human_DEFND/cellranger_refEnsembl113"
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values; gcv = B.gc.values[keep]
rows = []
for lib in ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"]:
    M = sio.mmread(f"{H}/wavelet/bins_raw/{lib}.mtx.gz").T.toarray()[:, keep].astype(float); cells = open(f"{H}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    ct = open(f"{H}/wavelet/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(cells)]
    prof = M.sum(0) / M.sum(); E = M.sum(1)[:, None] * prof[None, :]; y = np.log2((M + 1) / (E + 1)); w = E
    xm = (w * gcv).sum(1) / w.sum(1); ym = (w * y).sum(1) / w.sum(1); sl = (w * (gcv - xm[:, None]) * (y - ym[:, None])).sum(1) / (w * (gcv - xm[:, None]) ** 2).sum(1)
    sc = pd.read_csv(f"{Z}/{lib}/{lib}-DEFND-ATAC/outs/singlecell.csv").set_index("barcode").reindex(cells)
    pf = sc.passed_filters
    d = pd.DataFrame({"library": lib, "barcode": cells, "celltype": ct, "gc_slope": sl, "fragments": pf, "FRiP": sc.peak_region_fragments / pf, "TSS_frac": sc.TSS_fragments / pf,
                      "promoter_frac": sc.promoter_region_fragments / pf, "enhancer_frac": sc.enhancer_region_fragments / pf, "DNase_frac": sc.DNase_sensitive_region_fragments / pf,
                      "dup_rate": sc.duplicate / sc.total, "mito_frac": sc.mitochondrial / sc.total})
    rows.append(d)
D = pd.concat(rows); D.to_csv(f"{O}/gc_vs_accessibility.csv", index=False)
pd.set_option("display.width", 220)
for lib, d in D.groupby("library"):
    print(lib, " ".join(f"{c} rho={spearmanr(d.gc_slope, d[c], nan_policy='omit').statistic:+.2f}" for c in ["FRiP", "TSS_frac", "promoter_frac", "enhancer_frac", "DNase_frac", "fragments", "dup_rate", "mito_frac"]))
    d = d.assign(dec=pd.qcut(d.gc_slope.rank(method="first"), 10, labels=False) + 1)
    t = d.groupby("dec").agg(gc_slope=("gc_slope", "median"), FRiP=("FRiP", "median"), TSS=("TSS_frac", "median"), frags=("fragments", "median"), dup=("dup_rate", "median")); print(t.round(3).to_string())
c = D.groupby("celltype").agg(n=("gc_slope", "size"), slope=("gc_slope", "median"), FRiP=("FRiP", "median")); print(c[c.n >= 50].sort_values("slope").round(3).to_string())
