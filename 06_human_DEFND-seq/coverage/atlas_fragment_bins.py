"""1 Mb bin insertion counts incl. chrY for the kidney_atlas_99 libraries, from the fragments stored in the snapATAC2 h5ads
(S:/kidney_atlas_99/kidney3000/<lib>.h5ad, obsm/fragment_paired: CSR, column = absolute genome start in uns/reference_sequences order, data = length)
(2026-10-31). Insertions = fragment start and end - 1. Bins = atlas kept autosome/chrX bins (wavelet/bins_1mb.csv) + the 22 male-specific chrY bins
(human_defnd/loy/bins_used.csv). Nuclei: annotated barcodes (wavelet/bins_raw/<lib>_cells.txt), up to 1,000 per library (seed 5).
Output: coverage/atlas_bins/<lib>.npz (counts nuclei x [autosome+chrX kept bins in atlas order | chrY bins], barcodes)"""
import os, sys, h5py, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; O = f"{H}/coverage/atlas_bins"; os.makedirs(O, exist_ok=True); S = "/mnt/s/kidney_atlas_99/kidney3000"
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values; KB = B[keep].reset_index(drop=True)
yb = pd.read_csv(f"{H}/loy/bins_used.csv", index_col=0); ykeep = yb.index[yb.keep].values
key = {(c, s // 1_000_000): i for i, (c, s) in enumerate(zip(KB.chrom, KB.start))}; nK = len(KB)
for j, s in enumerate(ykeep): key[("chrY", s // 1_000_000)] = nK + j
NB = nK + len(ykeep)
def run(lib):
    out = f"{O}/{lib}.npz"
    if os.path.exists(out): return
    fn = f"{S}/{lib}.h5ad" if os.path.exists(f"{S}/{lib}.h5ad") else f"{S}/{lib}_single-nuc_expression_matrix.h5ad"; h = h5py.File(fn, "r"); o = h["obs"]; bc = np.array([b.decode() for b in o[o.attrs["_index"]][:]])
    cells = set(open(f"{K}/wavelet/bins_raw/{lib}_cells.txt").read().split()); rows = np.where(np.isin(bc, list(cells)))[0]
    if len(rows) == 0:
        b2 = np.array([x.split("_")[0] if "_" in x else x for x in bc]); rows = np.where(np.isin(b2, list(cells)))[0]
    rng = np.random.default_rng(5); rows = np.sort(rng.choice(rows, min(1000, len(rows)), replace=False))
    rs = h["uns"]["reference_sequences"]; names = [x.decode() for x in rs["reference_seq_name"][:]]; lens = rs["reference_seq_length"][:].astype(np.int64)
    off = np.r_[0, np.cumsum(lens)[:-1]]
    # bin lookup table per chromosome: bin index for each Mb, -1 if not kept
    tab = np.full(int(np.ceil(lens.sum() / 1e6)) + len(names) + 2, -1, np.int64); gstart = []  # global Mb index = chrom offset in Mb units
    mboff = {}; acc = 0
    for nm, L in zip(names, lens):
        mboff[nm] = acc; nmb = int(np.ceil(L / 1e6))
        for k in range(nmb):
            if (nm, k) in key: tab[acc + k] = key[(nm, k)]
        acc += nmb
    fp = h["obsm"]["fragment_paired"]; ip = fp["indptr"][:]
    M = np.zeros((len(rows), NB), np.int64)
    for i, r in enumerate(rows):
        a, b = ip[r], ip[r + 1]; g = fp["indices"][a:b]; ln = fp["data"][a:b].astype(np.int64)
        ci = np.searchsorted(off, g, side="right") - 1; pos = g - off[ci]
        cm = np.array([mboff[n] for n in names])[ci]
        for p in (pos, pos + ln - 1):
            t = tab[cm + p // 1_000_000]; t = t[t >= 0]; M[i] += np.bincount(t, minlength=NB)
    np.savez_compressed(out, M=M, barcodes=bc[rows]); h.close(); print(lib, len(rows), flush=True)
if __name__ == "__main__":
    from multiprocessing import Pool
    libs = [f[:-7] for f in sorted(os.listdir(f"{K}/wavelet/bins_raw")) if f.endswith(".mtx.gz")]
    libs = [l for l in libs if os.path.exists(f"{S}/{l}.h5ad") or os.path.exists(f"{S}/{l}_single-nuc_expression_matrix.h5ad")]; print(len(libs), "libraries", flush=True)
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as p: p.map(run, libs)
    print("DONE", flush=True)
