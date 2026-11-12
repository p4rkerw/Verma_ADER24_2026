"""Step 0: 1 Mb bin counts per cell from the snapATAC2 10 kb tile matrices (S:/kidney_atlas_99/kidney_10k_h5ad_output/
<library>.h5ad; X = cells x 303,114 tiles of Tn5 insertion counts, genome-wide incl. non-peak reads).
Tiles are summed into 1 Mb bins [k*1e6, (k+1)*1e6) per chromosome (chr1-22, chrX; chrY dropped, as in the rat workflow).
Cells: annotated barcodes only (filtered_annotations.csv). Also computes per-bin GC (and N fraction) from the GRCh38
primary assembly, and the pooled count per bin across all libraries (used to drop gap/centromere bins in step 1).
Outputs: bins_raw/<lib>.mtx.gz (bins x cells, MatrixMarket), bins_raw/<lib>_cells.txt, bins_raw/<lib>_celltype.txt,
         bins_1mb.csv (bin, chrom, start, end, gc, n_frac, pooled_count)"""
import os, gzip, h5py, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
S = "/mnt/s/kidney_atlas_99/kidney_10k_h5ad_output"; W = "/mnt/h/scratch/kidney_atlas_202/wavelet"
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
A = pd.read_csv("/mnt/s/kidney_atlas_99/adata_mvi_model100/annotated_h5ad/filtered_annotations.csv")
A["library"] = A["sample"].str.replace(r"_(multi|atac)$", "", regex=True); A["bc"] = A.barcode.str.split("_").str[0]
libs = sorted(os.listdir(f"{S}/chasm"))
fn = {l: (f"{S}/{l}.h5ad" if os.path.exists(f"{S}/{l}.h5ad") else f"{S}/{l}_single-nuc_expression_matrix.h5ad") for l in libs}
# tile -> bin map from the first library (all share the same 303,114 tiles)
h = h5py.File(fn[libs[0]], "r"); v = h["var"]; tiles = np.array([t.decode() for t in v[v.attrs["_index"]][:]]); h.close()
tc = np.array([t.split(":")[0] for t in tiles]); ts = np.array([int(t.split(":")[1].split("-")[0]) for t in tiles])
keep_t = np.isin(tc, CH)
binname = np.array([f"{c}-{(s // 1_000_000) * 1_000_000}" for c, s in zip(tc, ts)])
bins = pd.DataFrame({"chrom": tc[keep_t], "start": (ts[keep_t] // 1_000_000) * 1_000_000}).drop_duplicates()
bins["chrom"] = pd.Categorical(bins.chrom, CH, ordered=True); bins = bins.sort_values(["chrom", "start"]).reset_index(drop=True)
bins["end"] = bins.start + 1_000_000; bins["bin"] = bins.chrom.astype(str) + "-" + bins.start.astype(str)
bidx = pd.Series(range(len(bins)), index=bins.bin)
rows = np.where(keep_t)[0]; T = sp.csr_matrix((np.ones(len(rows)), (rows, bidx[binname[rows]].values)), shape=(len(tiles), len(bins)))
pooled = np.zeros(len(bins))
for lib in libs:
    out = f"{W}/bins_raw/{lib}.mtx.gz"
    h = h5py.File(fn[lib], "r"); o = h["obs"]; bc = np.array([b.decode() for b in o[o.attrs["_index"]][:]])
    X = sp.csr_matrix((h["X"]["data"][:], h["X"]["indices"][:], h["X"]["indptr"][:]), shape=tuple(h["X"].attrs["shape"])); h.close()
    ann = A[A.library == lib].set_index("bc").celltype
    k = np.isin(bc, ann.index); X = X[k]; bc = bc[k]
    M = (X @ T).T.tocsr().astype(np.int64)            # bins x cells
    pooled += np.asarray(M.sum(1)).ravel()
    if not os.path.exists(out):
        with gzip.open(out, "wb") as f: sio.mmwrite(f, M)
        open(f"{W}/bins_raw/{lib}_cells.txt", "w").write("\n".join(bc) + "\n")
        open(f"{W}/bins_raw/{lib}_celltype.txt", "w").write("\n".join(ann.loc[bc].values) + "\n")
    print(lib, M.shape, flush=True)
bins["pooled_count"] = pooled
# GC per bin from GRCh38 primary assembly (Ensembl names 1..22, X)
gc = {}; seq = []; name = None
def flush(name, seq):
    if name is None or f"chr{name}" not in CH: return
    s = "".join(seq).upper(); n = len(s)
    for st in range(0, n, 1_000_000):
        w = s[st:st + 1_000_000]; acgt = sum(w.count(b) for b in "ACGT")
        gc[f"chr{name}-{st}"] = ((w.count("G") + w.count("C")) / acgt if acgt else np.nan, 1 - acgt / max(len(w), 1))
with gzip.open("/mnt/g/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz", "rt") as f:
    for line in f:
        if line.startswith(">"):
            flush(name, seq); name = line[1:].split()[0]; seq = []
        elif f"chr{name}" in CH: seq.append(line.strip())
    flush(name, seq)
bins["gc"] = bins.bin.map(lambda b: gc.get(b, (np.nan, 1))[0]); bins["n_frac"] = bins.bin.map(lambda b: gc.get(b, (np.nan, 1))[1])
bins.to_csv(f"{W}/bins_1mb.csv", index=False); print(bins.describe())
