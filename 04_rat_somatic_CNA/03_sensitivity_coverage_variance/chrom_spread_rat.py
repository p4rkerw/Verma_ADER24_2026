"""Rat version of kidney_atlas_99/human_defnd/variance/chrom_spread.py (2026-11-02): spread of whole-chromosome copy estimates,
ADER24 DEFND-seq (16 libraries) vs RAID25 Multiome (6), from the locked v1 CHASM chromosome dispersion run
(chasm/model1_gc_untrim_chromdisp/<lib>/chasm_all_mode.csv: GC-corrected chromosome read_depth and expected_depth) and its shuffled-bin null
(model1_null1Mb_gc_untrim_chromdisp). CN = 2 x read_depth / expected_depth over autosomal tests without a call (p_val_adjust >= 1e-3).
Per library: SD, robust SD (IQR/1.349), counting-noise SD = 2 x sqrt(mean 1/expected), excess SD beyond counting; per chromosome: excess SD
pooled per study (median of library excess variances). chr10/12 are kept in the per-chromosome table but excluded from the per-library
summaries ("excl1012") as in the locked call set; both versions reported.
Outputs: chrom_spread_rat_by_library.csv, chrom_spread_rat_by_chrom.csv"""
import os, glob, numpy as np, pandas as pd
C = "/mnt/h/scratch/RAID25/chasm"; O = f"{C}/defnd_fix/variance"
AUTO = [f"chr{i}" for i in range(1, 21)]
rows, crow = [], []
for lib in sorted(os.listdir(f"{C}/model1_gc_untrim_chromdisp")):
    study = lib.split("-")[0]; rec = dict(library=lib, study=study, assay="DEFND-seq" if study == "ADER24" else "Multiome")
    for run, d in [("real", "model1_gc_untrim_chromdisp"), ("null", "model1_null1Mb_gc_untrim_chromdisp")]:
        f = f"{C}/{d}/{lib}/chasm_all_mode.csv"
        if not os.path.exists(f): continue
        m = pd.read_csv(f, usecols=["chrom", "barcode", "read_depth", "expected_depth", "p_val_adjust"])
        m["chrom"] = m.chrom.str.replace("_depth", "", regex=False); m = m[m.chrom.isin(AUTO) & (m.expected_depth > 0)]
        nc = m[m.p_val_adjust >= 1e-3].assign(cn=lambda x: 2 * x.read_depth / x.expected_depth, pv=lambda x: 4 / x.expected_depth)
        for tag, sub in [("", nc), ("_excl1012", nc[~nc.chrom.isin(["chr10", "chr12"])])]:
            pv = sub.pv.mean(); q = sub.cn.quantile([.25, .75]).values
            rec.update({f"{run}{tag}_sd_cn": sub.cn.std(), f"{run}{tag}_rsd_cn": (q[1] - q[0]) / 1.349, f"{run}{tag}_poisson_sd": np.sqrt(pv),
                        f"{run}{tag}_excess_sd": np.sqrt(max(sub.cn.var() - pv, 0))})
        rec[f"{run}_nuclei"] = nc.barcode.nunique(); rec[f"{run}_median_expected"] = nc.expected_depth.median()
        if run == "real":
            g = nc.groupby("chrom").agg(var=("cn", "var"), pv=("pv", "mean")).reset_index(); g["library"], g["assay"] = lib, rec["assay"]; crow.append(g)
    rows.append(rec); print(lib, round(rec.get("real_sd_cn", np.nan), 3), flush=True)
L = pd.DataFrame(rows); L.round(4).to_csv(f"{O}/chrom_spread_rat_by_library.csv", index=False)
G = pd.concat(crow); G["ev"] = (G["var"] - G.pv).clip(lower=0)
B = G.groupby(["assay", "chrom"]).ev.median().pipe(np.sqrt).unstack(0).reindex(AUTO); B["ratio_DEFND_vs_Multiome"] = B["DEFND-seq"] / B["Multiome"]
gc = pd.read_csv(f"{C}/gc_model/gc_per_bin_exact.csv"); print(gc.columns.tolist()[:8])
B.round(4).to_csv(f"{O}/chrom_spread_rat_by_chrom.csv"); pd.set_option("display.width", 250)
print(L.groupby("assay")[[c for c in L.columns if c.startswith(("real", "null"))]].median().round(3).T.to_string())
print(B.round(3).to_string())
