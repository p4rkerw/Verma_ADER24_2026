"""chrX / chrY / autosome 1 Mb bin coverage, human DEFND-seq vs ALL atlas libraries (2026-10-31), from coverage/atlas_bins/<lib>.npz
(atlas_fragment_bins.py: fragments stored in S:/kidney_atlas_99/kidney3000 h5ads; up to 1,000 annotated nuclei per library; kept autosome/chrX
bins + 22 male-specific chrY bins). DEFND rows from sexchrom_coverage.csv (same bins). Sex = loy/sex_check.csv sex_inferred; modality multi/atac.
Bins covered per nucleus at observed depth and with nuclei thinned to 4,000 and 10,000 insertions. Output: coverage/sexchrom_coverage_all.csv, _summary.csv"""
import os, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K}/human_defnd"; rng = np.random.default_rng(13)
B = pd.read_csv(f"{K}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values; ch = B.chrom.values[keep]
isA, isX = ch != "chrX", ch == "chrX"; nK = keep.sum()
sx = pd.read_csv(f"{K}/loy/sex_check.csv").set_index("lib")
rows = []
for f in sorted(os.listdir(f"{H}/coverage/atlas_bins")):
    lib = f[:-4]; z = np.load(f"{H}/coverage/atlas_bins/{f}"); M = z["M"]; sex = sx.sex_inferred.get(lib, "?"); mod = sx.modality.get(lib, "?")
    for tag, D in [("observed", None), ("thin4000", 4000), ("thin10000", 10000)]:
        X = M if D is None else np.array([rng.multivariate_hypergeometric(r, D) for r in M[M.sum(1) >= D]])
        if len(X) < 20: continue
        P = X > 0
        rows.append(dict(library=lib, assay=mod, sex=sex, depth=tag, nuclei=len(X), median_insertions=np.median(X.sum(1)),
                         auto_pct=100 * P[:, :nK][:, isA].mean(), chrX_pct=100 * P[:, :nK][:, isX].mean(), chrY_pct=100 * P[:, nK:].mean() if sex == "male" else np.nan,
                         chrY_per10k=1e4 * np.median(X[:, nK:].sum(1) / X.sum(1)) if sex == "male" else np.nan))
A = pd.DataFrame(rows); d = pd.read_csv(f"{H}/coverage/sexchrom_coverage.csv"); d = d[d.assay == "DEFND-seq"].assign(assay="DEFND-seq")
d["chrY_per10k"] = np.where(d.sex == "male", 1e4 * d.chrY_insertions / d.median_insertions, np.nan)
A = pd.concat([A, d[["library", "assay", "sex", "depth", "nuclei", "median_insertions", "auto_pct", "chrX_pct", "chrY_pct", "chrY_per10k"]]], ignore_index=True)
A.to_csv(f"{H}/coverage/sexchrom_coverage_all.csv", index=False)
S = A.groupby(["assay", "sex", "depth"]).agg(libs=("library", "size"), auto=("auto_pct", "median"), chrX=("chrX_pct", "median"), chrX_min=("chrX_pct", "min"), chrX_max=("chrX_pct", "max"),
                                             chrY=("chrY_pct", "median"), chrY_min=("chrY_pct", "min"), chrY_max=("chrY_pct", "max"), chrY_per10k=("chrY_per10k", "median")).reset_index()
S.round(1).to_csv(f"{H}/coverage/sexchrom_coverage_all_summary.csv", index=False)
pd.set_option("display.width", 250); print(S.round(1).to_string(index=False))
for sex in ["male", "female"]:
    for t in ["thin10000", "thin4000"]:
        a = A[(A.assay == "multi") & (A.sex == sex) & (A.depth == t)]; dd = A[(A.assay == "DEFND-seq") & (A.sex == sex) & (A.depth == t)]
        for r in ["auto_pct", "chrX_pct"] + (["chrY_pct"] if sex == "male" else []):
            print(sex, t, r, "DEFND {:.1f} vs multiome median {:.1f} -> {:.2f}x; above {:.0f}% of {} libs".format(dd[r].iloc[0], a[r].median(), dd[r].iloc[0] / a[r].median(), 100 * (a[r] < dd[r].iloc[0]).mean(), len(a)))
