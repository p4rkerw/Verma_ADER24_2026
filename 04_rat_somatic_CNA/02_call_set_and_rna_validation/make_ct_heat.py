"""Celltype x chromosome heatmap data for the explorer Prevalence tab (2026-10-27) -> explorer/data_ws/ws_ct_heat<S>.csv.
Call states per cell x chromosome: v1 = working_calls.csv.gz; other call models replace the state exactly as build_working_set.py (CALLS):
v2 / v3 (padj < 1e-3), v2p05 / v3p05 (padj < 0.05, direction from the model residual), <model>seg (+ RAID25 wavelet segmental losses).
Chaotic cells excluded for the __nochaos variants. All chromosomes kept (ADER24 chr10/12 flagged, reliable = False) so the page can toggle them.
Study views: ADER24, RAID25, both (pooled). Library x celltype groups with >= 20 cells. Per study x celltype x chromosome x outcome (cna / gain / loss):
  n_cells, obs (called cells), pct (= obs / n_cells), exp (expected calls: rate of the same library x chromosome x read-depth bin), OE = obs / exp,
  excess_pct = 100 (obs - exp) / n_cells, frac_rats_up (share of rats with obs > exp), share_of_calls (% of the celltype's calls of that outcome that
  fall on this chromosome, over the chromosomes in view; recomputed per chr10/12 setting: share_incl / share_excl).
chrY (loss of Y) rows are appended afterwards by add_chrY_heat.py - rerun it after this script."""
import os, sys, glob, numpy as np, pandas as pd
W = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working"; C = "/mnt/h/scratch/RAID25/chasm"; E = f"{C}/explorer/data_ws"
MODELS = sys.argv[1:] or ["v1", "v2", "v2p05", "v3", "v3p05"]
base = pd.read_csv(f"{W}/working_calls.csv.gz", usecols=["study", "library", "bc", "celltype", "chrom", "read_depth_bin", "gamma_ci", "p_val_adjust", "state", "reliable"])
fl = pd.read_csv(f"{W}/chaotic_cells.csv")[["library", "bc"]].assign(chaotic=True)
base = base.merge(fl, on=["library", "bc"], how="left"); base["chaotic"] = base.chaotic.fillna(False).astype(bool)
def states(m):
    c = base.copy(); seg = m.endswith("seg"); m0 = m[:-3] if seg else m
    if m0 == "v1p05":   # v1 at padj < 0.05
        c["state"] = np.select([(c.p_val_adjust < .05) & (c.gamma_ci > 1), (c.p_val_adjust < .05) & (c.gamma_ci < 1)], ["gain", "loss"], "neutral")
    elif m0 in ("v1dc", "v1dcp05"):   # corrected losses-only model (chasm/defnd_fix/build_v1dc_calls.py)
        t = pd.read_csv(f"{C}/defnd_fix/v1dc_tests.csv.gz"); thr = pd.read_csv(f"{C}/defnd_fix/v1dc_thresholds.csv").set_index("study").threshold
        cut = 0.05 if m0 == "v1dcp05" else t.library.str[:6].map(thr); t["s2"] = np.where((t.gamma < 1) & (t.padj < cut), "loss", "neutral")
        c = c.merge(t[["library", "bc", "chrom", "s2"]], on=["library", "bc", "chrom"], how="left"); c["state"] = c.s2.fillna("neutral"); c = c.drop(columns="s2")
    elif m0 != "v1":
        b = m0[:2]; src = {"v2": f"{C}/model_v2_loco/calls_real.csv.gz", "v3": f"{C}/model_v3_nb/tests_real.csv.gz"}[b]
        if m0.endswith("p05"):
            a = pd.read_csv(src, usecols=["library", "bc", "chrom", "padj"] + (["e"] if b == "v2" else ["y", "mu"]))
            up = a.e > 0 if b == "v2" else a.y > a["mu"]; a["s2"] = np.where(a.padj < .05, np.where(up, "gain", "loss"), "neutral")
        else: a = pd.read_csv(src, usecols=["library", "bc", "chrom", "state"]).rename(columns={"state": "s2"})
        c = c.merge(a[["library", "bc", "chrom", "s2"]], on=["library", "bc", "chrom"], how="left"); c["state"] = c.s2.fillna("neutral"); c = c.drop(columns="s2")
    if seg:
        ad = []
        for f in sorted(glob.glob(f"{C}/model_wavelet_1mb_gc/results/RAID25-*_real_cn.csv.gz")):
            d = pd.read_csv(f, usecols=["ID", "chrom_name", "cn_state_raw", "indicator", "n_bins"]); d["dev"] = d.cn_state_raw - d.cn_state_raw.median()
            d = d[d.chrom_name.isin([f"chr{i}" for i in range(1, 21)]) & (d.indicator != "single_segment") & (d.n_bins >= 20) & (d.dev <= -1.5)]
            ad.append(pd.DataFrame({"library": os.path.basename(f).replace("_real_cn.csv.gz", ""), "bc": d.ID.str.replace(r"\.[0-9]+$", "", regex=True).str.split("-").str[0], "chrom": d.chrom_name}))
        ad = pd.concat(ad).drop_duplicates().assign(_s=1); c = c.merge(ad, on=["library", "bc", "chrom"], how="left"); c.loc[c._s == 1, "state"] = "loss"; c = c.drop(columns="_s")
    c["gain"] = (c.state == "gain").astype(int); c["loss"] = (c.state == "loss").astype(int); c["cna"] = c.gain + c.loss
    return c
for m in MODELS:
    c0 = states(m)
    for nochaos in [False, True]:
        c = c0[~c0.chaotic] if nochaos else c0
        n = c[c.chrom == "chr1"].groupby(["library", "celltype"]).size(); keep = n[n >= 20].index
        c = c[c.set_index(["library", "celltype"]).index.isin(keep)]
        rows = []
        for o in ["cna", "gain", "loss"]:
            pe = c.groupby(["library", "chrom", "read_depth_bin"])[o].transform("mean")
            g = c.assign(pe=pe).groupby(["study", "library", "celltype", "chrom", "reliable"]).agg(n=(o, "size"), obs=(o, "sum"), exp=("pe", "sum")).reset_index()
            g["up"] = g.obs > g.exp
            g = pd.concat([g, g.assign(study="both")])
            s = g.groupby(["study", "celltype", "chrom"]).agg(n_cells=("n", "sum"), obs=("obs", "sum"), exp=("exp", "sum"), n_rats=("library", "nunique"),
                                                            frac_rats_up=("up", "mean"), reliable=("reliable", "all")).reset_index()
            s["outcome"] = o; rows.append(s)
        H = pd.concat(rows)
        H["pct"] = 100 * H.obs / H.n_cells; H["OE"] = np.where(H.exp >= 1, H.obs / H.exp.clip(lower=1e-9), np.nan); H["excess_pct"] = 100 * (H.obs - H.exp) / H.n_cells
        tot_in = H.groupby(["study", "celltype", "outcome"]).obs.transform("sum")
        tot_ex = H.assign(o2=np.where(H.chrom.isin(["chr10", "chr12"]), 0, H.obs)).groupby(["study", "celltype", "outcome"]).o2.transform("sum")
        H["share_incl"] = 100 * H.obs / tot_in.replace(0, np.nan); H["share_excl"] = np.where(H.chrom.isin(["chr10", "chr12"]), np.nan, 100 * H.obs / tot_ex.replace(0, np.nan))
        H = H.round(4); H["key"] = H[["study", "outcome", "celltype", "chrom"]].astype(str).agg("|".join, axis=1)
        S = ("" if m == "v1" else f"__{m}") + ("__nochaos" if nochaos else "")
        H.to_csv(f"{E}/ws_ct_heat{S}.csv", index=False); print(m, nochaos, len(H), flush=True)
