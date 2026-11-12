"""RNA counts of the new KPMP libraries for the per-library RNA store (2026-11-04): annotation/kpmp_multi_h5ad/<pkg>_multi.h5ad
(RNA = first 36,601 features, atlas gene space), label-transfer kept nuclei only -> data/rna_mtx/<pkg>.mtx.gz (genes x cells),
<pkg>_barcodes.txt, <pkg>_celltype.txt; genes.txt once. Converted to rds by 03_rna_store.R."""
import os, gzip, h5py, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
A = "/mnt/z/KPMP_snATAC_multiome/annotation"; O = "/mnt/h/scratch/kidney_atlas_202/data/rna_mtx"; os.makedirs(O, exist_ok=True); NG = 36601
lab = pd.read_csv("/mnt/h/scratch/kidney_atlas_202/data/labels_new.csv.gz"); lab = lab[lab.celltype != "FILTER"]
lab["pkg"] = lab["sample"].str.replace("_multi", "", regex=False); lab["bc"] = lab.barcode.str.split("_").str[0]
for pkg, L in sorted(lab.groupby("pkg")):
    if os.path.exists(f"{O}/{pkg}_celltype.txt"): continue
    h = h5py.File(f"{A}/kpmp_multi_h5ad/{pkg}_multi.h5ad", "r"); v = h["var"]; o = h["obs"]
    if not os.path.exists(f"{O}/genes.txt"): open(f"{O}/genes.txt", "w").write("\n".join(t.decode() for t in v[v.attrs["_index"]][:NG]) + "\n")
    cb = np.array([b.decode().split("_")[0] for b in o[o.attrs["_index"]][:]])
    X = sp.csr_matrix((h["X"]["data"][:], h["X"]["indices"][:], h["X"]["indptr"][:]), shape=tuple(h["X"].attrs["shape"]))[:, :NG]; h.close()
    ct = L.set_index("bc").celltype; k = np.isin(cb, ct.index); X = X[k]; cb = cb[k]
    with gzip.open(f"{O}/{pkg}.mtx.gz", "wb") as f: sio.mmwrite(f, X.T.tocsc().astype(np.int32))
    open(f"{O}/{pkg}_barcodes.txt", "w").write("\n".join(cb) + "\n"); open(f"{O}/{pkg}_celltype.txt", "w").write("\n".join(ct.loc[cb].values) + "\n")
    print(pkg, X.shape, flush=True)
