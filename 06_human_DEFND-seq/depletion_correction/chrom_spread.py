"""Per-library spread of whole-chromosome copy estimates, DEFND-seq vs atlas Multiome / snATAC (2026-11-02).
Same input as the CHASM chromosome dispersion model: GC-corrected chromosome counts (wavelet/chrom_counts/<lib>_{real,null}.csv.gz) and the
model's expected depth (chasm_chromdisp.model: cell lib size x mode chromosome share of the same celltype). CN = 2 x observed/expected.
Per library, over autosomal nucleus x chromosome tests that were NOT called (padj >= 1e-3):
  sd_cn (plain SD), rsd_cn (IQR/1.349), poisson_sd (SD expected from counting alone = 2 x sqrt(mean 1/expected)),
  excess_sd = sqrt(max(var_cn - poisson_var, 0)) = spread beyond counting noise; the same for the shuffled-bin null.
Also excess SD per chromosome (pooled within assay). Output: variance/chrom_spread_by_library.csv, chrom_spread_by_chrom.csv"""
import os, glob, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_99"; O = f"{K}/human_defnd/variance"
src = open(f"{K}/human_defnd/chasm_chromosome_dispersion/chasm_chromdisp.py").read(); exec(src[:src.index("def ctab")]); O = f"{K}/human_defnd/variance"  # the exec redefines O
_s = pd.read_csv("/mnt/s/kidney_atlas_99/adata_mvi_model100/annotated_h5ad/filtered_annotations.csv", usecols=["sample"])["sample"].unique()
assay = {x.rsplit("_", 1)[0]: ("Multiome" if x.endswith("_multi") else "snATAC") for x in _s}   # libraries.csv assay column is unreliable
def ctab(W, lib):
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    return pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "celltype": ct})
rows, chrom_rows = [], []
for ds, W in [("DEFND", f"{K}/human_defnd/wavelet"), ("atlas", f"{K}/wavelet")]:
    for f in sorted(glob.glob(f"{W}/chrom_counts/*_real.csv.gz")):
        lib = os.path.basename(f)[:-len("_real.csv.gz")]; c = ctab(W, lib); short = lib.replace("_single-nuc_expression_matrix", "")
        a = "DEFND-seq" if ds == "DEFND" else assay.get(short, "?")
        rec = dict(library=short, assay=a)
        for run in ["real", "null"]:
            d = pd.read_csv(f"{W}/chrom_counts/{lib}_{run}.csv.gz", usecols=["ID", "chrom_name", "count"]).merge(c, on="ID")
            m = model(d); m = m[(m.chrom_name != "chrX") & m.expected.notna() & (m.expected > 0)]
            nc = m[~(m.loss | m.gain)]; cn = 2 * nc["count"] / nc.expected; pv = 4 * (1 / nc.expected).mean()
            q = cn.quantile([.25, .75]).values
            rec.update({f"{run}_nuclei": nc.ID.nunique(), f"{run}_median_expected": nc.expected.median(), f"{run}_sd_cn": cn.std(), f"{run}_rsd_cn": (q[1] - q[0]) / 1.349,
                        f"{run}_poisson_sd": np.sqrt(pv), f"{run}_excess_sd": np.sqrt(max(cn.var() - pv, 0))})
            if run == "real":
                g = nc.assign(cn=cn, pv=4 / nc.expected).groupby("chrom_name").agg(var=("cn", "var"), pv=("pv", "mean"), n=("cn", "size")).reset_index()
                g["library"], g["assay"] = short, a; chrom_rows.append(g)
        rows.append(rec); print(ds, short, a, round(rec["real_sd_cn"], 3), round(rec["real_excess_sd"], 3), flush=True)
L = pd.DataFrame(rows); L.round(4).to_csv(f"{O}/chrom_spread_by_library.csv", index=False)
C = pd.concat(chrom_rows); C["excess_var"] = (C["var"] - C.pv).clip(lower=0)
B = C.groupby(["assay", "chrom_name"]).apply(lambda g: np.sqrt(np.median(g.excess_var)), include_groups=False).unstack(0)
B = B.reindex([f"chr{i}" for i in range(1, 23)]); B.round(4).to_csv(f"{O}/chrom_spread_by_chrom.csv")
pd.set_option("display.width", 250)
print(L.groupby("assay")[[c for c in L.columns if c.startswith(("real_", "null_"))]].median().round(3).T.to_string())
print(L[L.assay == "DEFND-seq"].round(3).T.to_string()); print(B.round(3).to_string())
