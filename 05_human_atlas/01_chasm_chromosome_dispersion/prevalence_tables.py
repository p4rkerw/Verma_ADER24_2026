"""Prevalence tables for the CHASM chromosome dispersion call set (atlas202_calls.csv.gz; padj < 1e-3, whole chromosomes, chr1-22 + X), in the
same layout as chasm_original/scripts/02_prevalence_orig.py so the explorer Prevalence tab can switch call sets (sub-chromosomal columns are 0:
the model calls whole chromosomes only). Denominator = all annotated nuclei. Outputs tables/*_chromdisp.csv. 2026-11-09"""
import os, glob, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_202"; W = f"{K}/wavelet"; T = f"{K}/chasm_chromosome_dispersion/tables"; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
meta = pd.read_excel(f"{K}/data/local_copies/clinical_meta.xlsx")[["library_id", "tissue_category", "modality"]]
meta["lib2"] = meta.library_id.astype(str).str.replace("_single-nuc_expression_matrix", "", regex=False)
SX = pd.read_csv(f"{K}/loy/sex_check.csv")[["lib", "sex_inferred"]].rename(columns={"lib": "lib2", "sex_inferred": "sex"})
cells = []
for f in sorted(glob.glob(f"{W}/bins_raw/*_cells.txt")):
    lib = os.path.basename(f)[:-len("_cells.txt")]; bc = open(f).read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    cells.append(pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "celltype": ct, "lib2": lib.replace("_single-nuc_expression_matrix", "")}))
C = pd.concat(cells).merge(meta[["lib2", "tissue_category", "modality"]], on="lib2", how="left").merge(SX, on="lib2", how="left")
X = pd.read_csv(f"{K}/chasm_chromosome_dispersion/atlas202_calls.csv.gz", usecols=["library", "ID", "chrom_name", "loss", "gain"]).rename(columns={"library": "lib2"})
X["any"] = X.loss | X.gain; X = X.merge(C[["lib2", "ID", "celltype", "tissue_category", "sex"]], on=["lib2", "ID"])
pd.DataFrame({"library": C.lib2.unique()}).assign(n_annotated=C.groupby("lib2").size().values, n_tested=C.groupby("lib2").size().values).to_csv(f"{T}/coverage_chromdisp.csv", index=False)
def table(Cs, Xs, extra):
    rows = []
    for cat in ["ALL", "Control", "CKD", "AKI"]:
        Cc, Xc = (Cs, Xs) if cat == "ALL" else (Cs[Cs.tissue_category == cat], Xs[Xs.tissue_category == cat]); nc = Cc.groupby("celltype").size()
        g = Xc.groupby(["celltype", "chrom_name"])[["loss", "gain", "any"]].sum()
        for ct in nc.index:
            for ch in CH:
                l, gn, a = (int(v) for v in g.loc[(ct, ch)]) if (ct, ch) in g.index else (0, 0, 0)
                rows.append(dict(celltype=ct, chrom=ch, tissue_category=cat, **extra, n_cells=int(nc[ct]), n_loss=l, n_gain=gn, n_loss_whole=l, n_gain_whole=gn,
                                 n_any=a, n_any_whole=a, n_loss_sub=0, n_gain_sub=0, n_any_sub=0))
    P = pd.DataFrame(rows)
    for k in ["loss", "gain", "loss_whole", "gain_whole", "any", "any_whole", "loss_sub", "gain_sub", "any_sub"]: P[f"pct_{k}"] = 100 * P[f"n_{k}"] / P.n_cells.where(P.n_cells > 0)
    return P
table(C, X, {}).to_csv(f"{T}/prevalence_celltype_chrom_chromdisp.csv", index=False)
pd.concat([table(C[C.sex == s], X[X.sex == s], {"sex": s}) for s in ["male", "female"]]).to_csv(f"{T}/prevalence_celltype_chrom_sex_chromdisp.csv", index=False)
anyc = X[X.chrom_name != "chrX"].groupby(["lib2", "ID"])[["loss", "gain", "any"]].any().reset_index()
L = C.merge(anyc, on=["lib2", "ID"], how="left").fillna({"loss": False, "gain": False, "any": False}).rename(columns={"lib2": "library"})
L = L.groupby(["library", "celltype", "tissue_category", "modality", "sex"], dropna=False).agg(n=("ID", "size"), pct_any_loss=("loss", "mean"), pct_any_gain=("gain", "mean"), pct_any_any=("any", "mean")).reset_index()
L[["pct_any_loss", "pct_any_gain", "pct_any_any"]] *= 100; L.to_csv(f"{T}/prevalence_library_celltype_chromdisp.csv", index=False)
print(len(C), "nuclei;", round((L.pct_any_any * L.n).sum() / L.n.sum(), 2), "% any autosomal;", round((L.pct_any_loss * L.n).sum() / L.n.sum(), 2), "% loss")
