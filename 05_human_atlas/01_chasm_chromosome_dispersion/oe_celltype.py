"""Depth-adjusted observed/expected CNA nuclei per cell type (and cell type x chromosome), CHASM chromosome dispersion calls, kidney_atlas_202.
Expected = rate in the same library x chromosome x depth decile (depth = GC-corrected autosomal + X count). Outputs oe_celltype.csv, oe_celltype_chrom.csv. 2026-11-09"""
import glob, os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
K = "/mnt/h/scratch/kidney_atlas_202"; W = f"{K}/wavelet"; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
def dep(lib):
    d = pd.read_csv(f"{W}/chrom_counts/{lib}_real.csv.gz", usecols=["ID", "chrom_name", "count"]); d = d[d.chrom_name.isin(CH)]
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    c = pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "celltype": ct})
    return c.merge(d.groupby("ID")["count"].sum().rename("depth").reset_index(), on="ID").assign(library=lib.replace("_single-nuc_expression_matrix", ""))
libs = sorted(os.path.basename(f)[:-len("_real.csv.gz")] for f in glob.glob(f"{W}/chrom_counts/*_real.csv.gz"))
with ProcessPoolExecutor(10) as ex: A = pd.concat(ex.map(dep, libs))
A["dbin"] = A.groupby("library").depth.transform(lambda d: pd.qcut(d.rank(method="first"), 10, labels=False))
C = pd.read_csv("atlas202_calls.csv.gz", usecols=["library", "ID", "chrom_name", "loss", "gain"])
out = []; tot = []
for typ in ["loss", "gain", "any"]:
    E = C if typ == "any" else C[C[typ]]
    for c in CH:
        hit = set(zip(E[E.chrom_name == c].library, E[E.chrom_name == c].ID)); x = A.copy(); x["y"] = [(a, b) in hit for a, b in zip(x.library, x.ID)]
        x["e"] = x.groupby(["library", "dbin"]).y.transform("mean")
        g = x.groupby("celltype").agg(n=("y", "size"), o=("y", "sum"), e=("e", "sum")).reset_index(); g["chrom"] = c; g["type"] = typ; out.append(g)
T = pd.concat(out); T["log2_oe"] = np.log2((T.o + 0.5) / (T.e + 0.5)); T.to_csv("oe_celltype_chrom.csv", index=False)
S = T[T.chrom != "chrX"].groupby(["type", "celltype"]).agg(o=("o", "sum"), e=("e", "sum")).reset_index(); S["oe"] = S.o / S.e
S.to_csv("oe_celltype.csv", index=False); print(S.pivot(index="celltype", columns="type", values="oe").sort_values("loss", ascending=False).round(2).to_string())
