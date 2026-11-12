"""1 Mb bin coverage per nucleus: human DEFND-seq (2 libraries) vs the kidney_atlas_99 libraries (2026-10-30).
Metric (as the rat bin_qc/coverage analysis): per nucleus and chromosome, % of the chromosome's 1 Mb bins with >= 1 Tn5 insertion; averaged over
nuclei of a library. Bins = atlas step-1 kept bins (N fraction < 0.5, pooled atlas count >= 20% of the median bin; chr1-22, chrX).
Observed depth, and every nucleus binomially thinned to D insertions (D = 4,000: every atlas nucleus has >= 4,205; D = 10,000 on nuclei that
have it), so the assays are compared at equal depth. Atlas sex = sex_inferred (loy/sex_check.csv, from chrY); DEFND HK2794 male, HK3041
female (clinical, checked against chrX/chrY share). Modality = multiome / atac. chrY: DEFND only (atlas bins have no chrY).
Output: human_defnd/coverage/coverage_by_library.csv, coverage_summary.csv"""
import os, gzip, numpy as np, pandas as pd, scipy.io as sio
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; O = f"{H}/coverage"; os.makedirs(O, exist_ok=True); rng = np.random.default_rng(7)
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = (B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median()); chrom = B.chrom.values
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
sx = pd.read_csv(f"{K}/loy/sex_check.csv").set_index("lib")
mod = pd.read_csv(f"{K}/wavelet/calibration/disease_burden_by_library_svd.csv")[["library", "modality"]].drop_duplicates()
mod["library"] = mod.library.str.replace("_single-nuc_expression_matrix", "", regex=False); mod = mod.set_index("library").modality
def cover(M):   # M nuclei x bins (kept bins), returns % covered per chromosome (nuclei x chroms)
    P = M > 0; return pd.DataFrame({c: 100 * P[:, kc[c]].mean(1) for c in CH})
kc = {c: np.where(chrom[keep] == c)[0] for c in CH}
def thin(M, D):
    tot = M.sum(1); ok = tot >= D; X = M[ok]
    T = np.zeros_like(X)
    for i in range(X.shape[0]): T[i] = rng.multivariate_hypergeometric(X[i], D) if X[i].sum() > D else X[i]
    return T
rows = []
def run(lib, M, sex, modality, study):
    M = M[:, keep.values].astype(np.int64)
    for tag, X in [("observed", M), ("thin4000", thin(M, 4000)), ("thin10000", thin(M, 10000))]:
        if len(X) < 20: continue
        c = cover(X).mean(); c["autosomes"] = cover(X)[CH[:-1]].values.mean() if False else np.average(c[CH[:-1]].values, weights=[len(kc[x]) for x in CH[:-1]])
        rows.append(dict(library=lib, study=study, modality=modality, sex=sex, depth=tag, n_nuclei=len(X), median_insertions=float(np.median(X.sum(1))), **c.to_dict()))
for f in sorted(os.listdir(f"{K}/wavelet/bins_raw")):
    if not f.endswith(".mtx.gz"): continue
    lib = f[:-7]; l2 = lib.replace("_single-nuc_expression_matrix", "")
    M = sio.mmread(f"{K}/wavelet/bins_raw/{f}").T.toarray()
    if len(M) > 3000: M = M[rng.choice(len(M), 3000, replace=False)]
    sex = sx.sex_inferred.get(l2, sx.sex_inferred.get(lib, "?")); run(l2, M, sex, mod.get(l2, "?"), "atlas"); print(l2, flush=True)
for lib, sex in [("HK2794-KYC-LN-01", "male"), ("HK3041-KYC-LN-01", "female")]:
    M = sio.mmread(f"{H}/wavelet/bins_raw/{lib}.mtx.gz").T.toarray(); run(lib, M, sex, "DEFND-seq", "DEFND")
R = pd.DataFrame(rows); R.to_csv(f"{O}/coverage_by_library.csv", index=False)
S = R.groupby(["modality", "sex", "depth"])[["n_nuclei", "median_insertions", "autosomes", "chrX"] + CH[:-1]].median().reset_index(); S.to_csv(f"{O}/coverage_summary.csv", index=False)
pd.set_option("display.width", 250); print(S[["modality", "sex", "depth", "n_nuclei", "median_insertions", "autosomes", "chrX", "chr1", "chr19", "chr21", "chr22"]].round(1).to_string(index=False))
