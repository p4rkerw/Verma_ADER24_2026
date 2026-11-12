"""Per-cell metadata for the ADER24 Xenium slide (0054014; Xenium Prime 5K mouse panel; proseg segmentation).
Source: Roy Chen's step2_xenium_adata_filt.h5ad (copied from Z:/ADER24/Xenium_Analysis_RC/checkpoints to data/).
Cell types = the user's 14 labels: Leiden (24 clusters) -> celltype map from /mnt/h/scratch/ader24_xenium.ipynb, cell [3];
checked against /mnt/h/scratch/xenium_celltypes.csv (exported from the same map).
Rats: F031, M061 control (Treatment None); M112, F081 adenine.
Output: data/meta.csv.gz (cell index, rat, treatment, sex, x, y [um], celltype, ct2 = Roy's finer labels, total_counts)"""
import h5py, numpy as np, pandas as pd
F = "/mnt/h/scratch/RAID25/ader24_xenium/data/step2_xenium_adata_filt.h5ad"
f = h5py.File(F, "r"); o = f["obs"]
def col(n):
    g = o[n]
    if isinstance(g, h5py.Group):
        c = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]]); return c[g["codes"][:]]
    v = g[:]; return np.array([x.decode() for x in v]) if v.dtype.kind in "SO" else v
m = pd.DataFrame({k: col(k) for k in ["cell_id", "original_cell_id", "rat_id", "Treatment", "Sex", "x", "y", "leiden", "ct2", "total_counts"]})
mp = {0: "PCT", 1: "PCT", 2: "PCT", 3: "IPT1", 4: "PST", 5: "IPT3", 6: "ENDO", 7: "VSMC", 8: "LYMPH", 9: "MONO", 10: "MONO", 11: "MONO", 12: "PST",
      13: "MONO", 14: "ENDO", 15: "PODO", 16: "PEC", 17: "FIB", 18: "FIB", 19: "TAL", 20: "IPT2", 21: "IPT2", 22: "TAL", 23: "DCT_CD"}
m["celltype"] = m.leiden.astype(int).map(mp)
chk = pd.read_csv("/mnt/h/scratch/xenium_celltypes.csv").rename(columns={"group": "csv_celltype"})
j = m.merge(chk, left_on="original_cell_id", right_on="cell_id", how="left", suffixes=("", "_csv"))
print("matched to csv:", j.csv_celltype.notna().sum(), "of", len(m), "; agreement:", (j.celltype == j.csv_celltype)[j.csv_celltype.notna()].mean())
m["group"] = np.where(m.Treatment == "Adenine", "Adenine", "Control")
m.drop(columns=["leiden"]).to_csv("/mnt/h/scratch/RAID25/ader24_xenium/data/meta.csv.gz", index=False)
print(pd.crosstab(m.celltype, m.rat_id)); print(m.groupby("rat_id")[["x", "y"]].agg(["min", "max"]).round(0))
print(pd.crosstab(m.ct2, m.celltype).loc[:, ["FIB", "IPT1", "IPT2", "IPT3", "MONO"]].pipe(lambda d: d[d.sum(1) > 500]))
