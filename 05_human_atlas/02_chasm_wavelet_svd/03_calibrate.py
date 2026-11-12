"""Real vs matched-null calibration of wavelet segment CN calls (kidney_atlas_99; adapted from RAID25 model_wavelet_1mb_gc
scripts/03_calibrate.py). Libraries with both runs finished. dev = cn_state_raw - library median (per run); loss dev <= -thr,
gain dev >= thr; empirical FDR = null / real counts of cell x segments, by segment size (bins = Mb) and whole vs sub-chromosomal.
Autosomes chr1-22; chrX reported separately. Outputs: calibration/calls_real_vs_null.csv, calibration/whole_chrom_cn_raw.csv"""
import glob, os, numpy as np, pandas as pd
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"; O = f"{W}/calibration"
RES = os.environ.get("RES", "results"); SUF = os.environ.get("SUF", "")   # 2026-10-23: results_svd / _svd
libs = [os.path.basename(f).replace("_null_done.txt", "") for f in glob.glob(f"{W}/{RES}/*_null_done.txt") if os.path.exists(f.replace("_null_", "_real_"))]
segs = []
for lib in libs:
    for run in ["real", "null"]:
        d = pd.read_csv(f"{W}/{RES}/{lib}_{run}_cn.csv.gz", usecols=["ID", "chrom_name", "cn_state_raw", "n_bins", "indicator"])
        d["lib"], d["run"] = lib, run; segs.append(d)
S = pd.concat(segs, ignore_index=True)
S["auto"] = S.chrom_name != "chrX"
S["dev"] = S.cn_state_raw - S.groupby(["lib", "run"]).cn_state_raw.transform("median")
S["size"] = pd.cut(S.n_bins, [0, 9, 19, 49, 1e9], labels=["5-9Mb", "10-19Mb", "20-49Mb", ">=50Mb"])
S["whole"] = np.where(S.indicator == "single_segment", "whole_chrom", "sub_chrom")
print(len(libs), "libraries;", S.groupby("run").ID.nunique().to_dict(), "cells")
base = S[(S.indicator == "single_segment") & S.auto].groupby("run").cn_state_raw.describe(percentiles=[.05, .5, .95])
print(base[["5%", "50%", "95%", "max"]].round(2)); base.to_csv(f"{O}/whole_chrom_cn_raw{SUF}.csv")
out = []
for thr in [0.5, 0.75, 1.0, 1.25, 1.5]:
    for dirn, m in [("loss", S.dev <= -thr), ("gain", S.dev >= thr)]:
        for chrset, cm in [("autosomes", S.auto), ("chrX", ~S.auto)]:
            g = S[m & cm].groupby(["whole", "size", "run"], observed=False).size().unstack("run").reindex(columns=["real", "null"]).fillna(0)
            g["thr"], g["dir"], g["chrom_set"] = thr, dirn, chrset; out.append(g.reset_index())
T = pd.concat(out); T["fdr"] = (T.null / T.real).round(3); T.to_csv(f"{O}/calls_real_vs_null{SUF}.csv", index=False)
pd.set_option("display.width", 200)
print(T[(T.thr == 1.0) & (T.chrom_set == "autosomes")].to_string(index=False))
print(T[(T.thr == 1.5) & (T.chrom_set == "autosomes")].to_string(index=False))
# per cell: fraction of cells with >= 1 loss segment >= 20 Mb (sub-chrom) or whole-chrom loss, real vs null
for thr in [1.0, 1.5]:
    c = S[S.auto & (S.dev <= -thr) & (S.n_bins >= 20)].groupby(["run", "whole"]).apply(lambda z: z[["lib", "ID"]].drop_duplicates().shape[0], include_groups=False)
    tot = S.groupby("run").apply(lambda z: z[["lib", "ID"]].drop_duplicates().shape[0], include_groups=False)
    print(f"thr {thr}: cells with >=20 Mb loss:", (c / tot.reindex(c.index.get_level_values(0)).values * 100).round(2).to_dict())
