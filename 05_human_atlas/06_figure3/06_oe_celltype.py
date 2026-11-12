"""Panel a by atlas cell type (no grouping; 2026-11-06, user): log2 O/E of nuclei with any CNA per atlas cell type x chromosome (kidney_atlas_202,
default call set; expected = same library x chromosome x depth decile), and loss of Y per atlas cell type (library-adjusted log2 O/E of the LOY
model estimates, XY nuclei). Outputs oe_celltype_chrom.csv, loy_oe_celltype.csv"""
import os, glob, gzip, numpy as np, pandas as pd, scipy.io as sio
K = "/mnt/h/scratch/kidney_atlas_202"; O = os.path.dirname(os.path.abspath(__file__)); CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
rows = []
for f in sorted(glob.glob(f"{K}/wavelet/bins_raw/*.mtx.gz")):
    lib = os.path.basename(f)[:-7]; bc = open(f"{K}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    with gzip.open(f, "rb") as h: d = np.asarray(sio.mmread(h).sum(0)).ravel()
    rows.append(pd.DataFrame({"library": lib, "ID": [b.replace("-", ".") for b in bc], "depth": d}))
A = pd.concat(rows).merge(pd.read_csv(f"{K}/burden_de/data/cell_burden.csv.gz", usecols=["library", "ID", "celltype"]), on=["library", "ID"])
A["dbin"] = A.groupby("library").depth.transform(lambda d: pd.qcut(d.rank(method="first"), 10, labels=False))
E = pd.read_csv(f"{K}/burden_de/data/events.csv.gz", usecols=["library", "ID", "chrom_name"]).drop_duplicates(); hit = set(zip(E.library, E.ID, E.chrom_name)); out = []
for c in CH:
    x = A.copy(); x["y"] = [(a, b, c) in hit for a, b in zip(x.library, x.ID)]; x["e"] = x.groupby(["library", "dbin"]).y.transform("mean")
    g = x.groupby("celltype").agg(n=("y", "size"), o=("y", "sum"), e=("e", "sum")).reset_index(); g["chrom"] = c; out.append(g)
T = pd.concat(out); T["log2_oe"] = np.log2((T.o + 0.5) / (T.e + 0.5)); T.to_csv(f"{O}/oe_celltype_chrom.csv", index=False)
C = pd.read_csv(f"{K}/loy/prevalence_libct.csv").merge(pd.read_csv(f"{K}/loy/prevalence_library.csv")[["lib", "loy_est_pct"]].rename(columns={"loy_est_pct": "lib_pct"}), on="lib")
C["o"] = C.n_nuclei * C.loy_est_pct / 100; C["e"] = C.n_nuclei * C.lib_pct / 100
G = C.groupby("celltype").agg(n=("n_nuclei", "sum"), o=("o", "sum"), e=("e", "sum"), libs=("lib", "nunique")).reset_index(); G["log2_oe"] = np.log2((G.o + 0.5) / (G.e + 0.5)); G["pct"] = 100 * G.o / G.n
G.to_csv(f"{O}/loy_oe_celltype.csv", index=False); print(sorted(T.celltype.unique())); print(G.round(2).sort_values("log2_oe", ascending=False).to_string(index=False))
