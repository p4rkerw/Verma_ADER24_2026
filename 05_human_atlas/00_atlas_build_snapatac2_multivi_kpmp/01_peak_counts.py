"""Aggregate-region counts for the new KPMP libraries (2026-11-04), matching the atlas cellx_macs3-aggr_peak.rds input
(655,101 fixed 501 bp regions, incl. 801 on chrY; list = rownames of the atlas matrix, data/peaks_655101.txt.gz).
SnapATAC2 make_peak_matrix(counting_strategy="fragment") on the fragments stored in each library's 10 kb-tile h5ad
(each fragment counted once per region it overlaps; reproduces the atlas totals within 2-4% when checked on raw fragments).
Cells: label-transfer kept nuclei only. Outputs peaks/<lib>.mtx.gz (regions x cells), peaks/<lib>_cells.txt,
peaks/<lib>_chrom.csv (per-cell counts per chromosome, chr1-22, X, Y; the LOY input).
usage: 01_peak_counts.py <h5ad dir> <labels csv or 'none'> <lib> [lib...]"""
import sys, os, gzip, numpy as np, pandas as pd, snapatac2 as snap, scipy.io as sio, scipy.sparse as sp
H, LAB, libs = sys.argv[1], sys.argv[2], sys.argv[3:]; O = "/k/peaks"; os.makedirs(O, exist_ok=True)
pk = pd.read_csv("/k/data/peaks_655101.txt.gz", header=None)[0]
bed = "/tmp/regions.bed"
if not os.path.exists(bed):
    x = pk.str.extract(r"^(chr[^-]+)-(\d+)-(\d+)$"); x.to_csv(bed, sep="\t", header=False, index=False)
chrom = pk.str.split("-").str[0].values; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
lab = pd.read_csv(LAB) if LAB != "none" else None
for lib in libs:
    if os.path.exists(f"{O}/{lib}_chrom.csv"): continue
    a = snap.read(f"{H}/{lib}_single-nuc_expression_matrix.h5ad", backed="r")
    bc = np.array(a.obs_names); 
    if lab is not None:
        L = lab[lab["sample"].str.replace("_multi", "", regex=False) == lib]; L = L[L.celltype != "FILTER"]
        keep = set(L.barcode.str.split("_").str[0])
    else: keep = set(bc)
    idx = np.where(np.isin(bc, list(keep)))[0]
    m = snap.pp.make_peak_matrix(a, peak_file=bed, counting_strategy="fragment", inplace=False)
    a.close()
    X = m.X[idx] if not sp.issparse(m.X) else m.X.tocsr()[idx]; X = sp.csr_matrix(X)
    names = np.array(m.var_names); bc = bc[idx]
    assert len(names) == len(pk)
    with gzip.open(f"{O}/{lib}.mtx.gz", "wb") as f: sio.mmwrite(f, X.T.tocsr().astype(np.int32))
    open(f"{O}/{lib}_cells.txt", "w").write("\n".join(bc) + "\n")
    cv = pd.Series(names).str.replace(r"[:-].*", "", regex=True).values
    C = pd.DataFrame({c: np.asarray(X[:, np.where(cv == c)[0]].sum(1)).ravel() for c in CH}); C.insert(0, "barcode", bc)
    C.to_csv(f"{O}/{lib}_chrom.csv", index=False); print(lib, X.shape, "total", int(X.sum()), "chrY", int(C.chrY.sum()), flush=True)
