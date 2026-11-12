"""Top up-regulated genes in Xenium injured PT (IPT1+IPT2+IPT3) vs (a) all other cells, (b) healthy PT (PCT+PST).
ADER24 Xenium (4 rats), counts layer. Per rat x group pseudobulk CPM; log2FC = mean log2(CPM+1) IPT minus reference across
the 4 rats; consistency = number of rats with log2FC > 0; detection = % of IPT cells with >= 1 count.
Ranked by log2FC among genes detected in >= 10% of IPT cells. Output: results/ipt_markers_xenium.csv"""
import h5py, numpy as np, pandas as pd, scipy.sparse as sp
f = h5py.File("data/step2_xenium_adata_filt.h5ad", "r"); C = f["layers"]["counts"]
M = sp.csr_matrix((C["data"][:], C["indices"][:], C["indptr"][:]), shape=tuple(C.attrs["shape"]))
v = f["var"]; genes = np.array([x.decode() if isinstance(x, bytes) else x for x in v[v.attrs["_index"]][:]])
meta = pd.read_csv("data/meta.csv.gz", low_memory=False)
ipt = meta.celltype.isin(["IPT1", "IPT2", "IPT3"]).to_numpy(); hpt = meta.celltype.isin(["PCT", "PST"]).to_numpy()
out = {}
for ref_name, ref in [("all_other", ~ipt), ("healthy_PT", hpt)]:
    l = []
    for r in meta.rat_id.unique():
        rr = (meta.rat_id == r).to_numpy()
        a = np.asarray(M[ipt & rr].sum(0)).ravel(); b = np.asarray(M[ref & rr].sum(0)).ravel()
        l.append(np.log2(a / a.sum() * 1e6 + 1) - np.log2(b / b.sum() * 1e6 + 1))
    L = np.vstack(l); out[ref_name] = (L.mean(0), (L > 0).sum(0))
det = np.asarray((M[ipt] > 0).mean(0)).ravel() * 100
detr = np.asarray((M[hpt] > 0).mean(0)).ravel() * 100
d = pd.DataFrame({"gene": genes, "pct_IPT": det, "pct_healthyPT": detr,
                  "lfc_vs_all": out["all_other"][0], "rats_up_vs_all": out["all_other"][1],
                  "lfc_vs_healthyPT": out["healthy_PT"][0], "rats_up_vs_healthyPT": out["healthy_PT"][1]})
d.to_csv("results/ipt_markers_xenium.csv", index=False)
k = d[d.pct_IPT >= 10]
pd.set_option("display.width", 200)
print(f"IPT cells {ipt.sum():,}; healthy PT {hpt.sum():,}; other {(~ipt).sum():,}")
for c in ["lfc_vs_all", "lfc_vs_healthyPT"]:
    print(f"\n== top 10 by {c}"); print(k.sort_values(c, ascending=False).head(10).round(2).to_string(index=False))
