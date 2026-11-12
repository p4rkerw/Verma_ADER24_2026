"""Two result sets for whole-chromosome (single_segment) calls, autosomes (chr1-22):
  original : dev = cn_state_raw - library median; loss dev <= -thr, gain dev >= thr (as in 03_calibrate.py)
  z-tested : the same calls that ALSO pass the per-cell z test (05_wholechrom_ztest.R) in the same direction, |z| >= z_cut
For each set: real and null counts, empirical FDR = null / real, and % of cells with >= 1 call; z_cut chosen as the smallest
value on a grid giving null/real <= 0.05 for whole-chromosome gains (and reported for a fixed grid).
Outputs: calibration/wholechrom_ztest_grid.csv, calibration/wholechrom_two_sets.csv, calibration/wholechrom_calls_{original,ztested}.csv.gz"""
import glob, os, numpy as np, pandas as pd
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"; O = f"{W}/calibration"
libs = [os.path.basename(f).replace("_null_z.csv.gz", "") for f in glob.glob(f"{W}/ztest/*_null_z.csv.gz") if os.path.exists(f.replace("_null_", "_real_"))]
rows = []
for lib in libs:
    for run in ["real", "null"]:
        d = pd.read_csv(f"{W}/results/{lib}_{run}_cn.csv.gz", usecols=["ID", "chrom_name", "cn_state_raw", "n_bins", "indicator"])
        d["dev"] = d.cn_state_raw - d.cn_state_raw.median()
        d = d[(d.indicator == "single_segment") & (d.chrom_name != "chrX")]
        z = pd.read_csv(f"{W}/ztest/{lib}_{run}_z.csv.gz")
        d = d.merge(z, on=["ID", "chrom_name"], how="left"); d["lib"], d["run"] = lib, run; rows.append(d)
D = pd.concat(rows, ignore_index=True); print(len(libs), "libraries;", D.z.isna().mean().round(4), "missing z")
ncell = D.groupby("run").apply(lambda x: x[["lib", "ID"]].drop_duplicates().shape[0], include_groups=False)
grid = []
for thr in [1.0, 1.5]:
    for dirn in ["gain", "loss"]:
        base = (D.dev >= thr) if dirn == "gain" else (D.dev <= -thr)
        for zc in [0, 2, 3, 4, 5, 6, 8, 10]:
            m = base & ((D.z >= zc) if dirn == "gain" else (D.z <= -zc))
            c = D[m].groupby("run").size().reindex(["real", "null"]).fillna(0)
            grid.append(dict(dev_thr=thr, dir=dirn, z_cut=zc, real=int(c.real), null=int(c.null), fdr=c.null / max(c.real, 1)))
G = pd.DataFrame(grid); G.to_csv(f"{O}/wholechrom_ztest_grid.csv", index=False)
pd.set_option("display.width", 200); print(G.round(3).to_string(index=False))
zc_gain = G[(G.dir == "gain") & (G.dev_thr == 1.0) & (G.fdr <= 0.05)].z_cut.min()
zc_loss = G[(G.dir == "loss") & (G.dev_thr == 1.0) & (G.fdr <= 0.05)].z_cut.min()
zc = max(zc_gain if pd.notna(zc_gain) else 10, zc_loss if pd.notna(zc_loss) else 0)
print("z cut (smallest giving FDR <= 0.05 for dev >= 1 whole-chromosome gains and losses):", zc)
out = []
for name, extra in [("original", lambda x, s: True), ("z-tested", lambda x, s: (x.z >= zc) if s > 0 else (x.z <= -zc))]:
    for dirn, s in [("gain", 1), ("loss", -1)]:
        m = ((D.dev >= 1.0) if s > 0 else (D.dev <= -1.0)) & extra(D, s)
        sel = D[m]; c = sel.groupby("run").size().reindex(["real", "null"]).fillna(0)
        cells = sel.groupby("run").apply(lambda x: x[["lib", "ID"]].drop_duplicates().shape[0], include_groups=False).reindex(["real", "null"]).fillna(0)
        out.append(dict(result_set=name, dir=dirn, z_cut=zc if name == "z-tested" else None, real_calls=int(c.real), null_calls=int(c.null),
                        fdr=round(c.null / max(c.real, 1), 4), pct_cells_real=round(100 * cells.real / ncell.real, 3), pct_cells_null=round(100 * cells.null / ncell.null, 3)))
        sel[sel.run == "real"][["lib", "ID", "chrom_name", "cn_state_raw", "dev", "z"]].assign(direction=dirn).to_csv(
            f"{O}/wholechrom_calls_{name.replace('-', '')}_{dirn}.csv.gz", index=False)
T = pd.DataFrame(out); T.to_csv(f"{O}/wholechrom_two_sets.csv", index=False); print(T.to_string(index=False))
