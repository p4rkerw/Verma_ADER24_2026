"""Flag 'chaotic / partial' cells in the locked v1 call set (2026-10-26), with the kidney_atlas_99 criteria: any reliable chromosome with
normalized ratio (2 x gamma_ci) >= 8, or >= 5 of the 20 autosomes called (> 25% of autosomes). ADER24 chr10/12 (unreliable) are ignored.
Output: v1_working/chaotic_cells.csv (study, library, bc, celltype, reason, n_calls, max_ratio)."""
import pandas as pd, numpy as np
W = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working"
wc = pd.read_csv(f"{W}/working_calls.csv.gz", usecols=["study", "library", "bc", "celltype", "chrom", "gamma_ci", "state", "reliable"])
wc = wc[(wc.chrom != "chrY") & wc.reliable]; wc["r"] = 2 * wc.gamma_ci; wc["called"] = wc.state != "neutral"
g = wc.groupby(["study", "library", "bc", "celltype"]).agg(max_ratio=("r", "max"), n_calls=("called", "sum"),
      n_auto=("called", lambda s: int(s[wc.loc[s.index, "chrom"] != "chrX"].sum()))).reset_index()
g["ratio8"] = g.max_ratio >= 8; g["auto5"] = g.n_auto >= 5
F = g[g.ratio8 | g.auto5].copy(); F["reason"] = np.select([F.ratio8 & F.auto5, F.ratio8], ["ratio>=8 and >=5 autosomes", "ratio>=8"], ">=5 autosomes")
F[["study", "library", "bc", "celltype", "reason", "n_calls", "max_ratio"]].to_csv(f"{W}/chaotic_cells.csv", index=False)
tot = g.groupby("study").size(); called = g[g.n_calls > 0].groupby("study").size()
for st in ["ADER24", "RAID25"]:
    f = F[F.study == st]
    print(f"{st}: {len(f):,} flagged = {100*len(f)/tot[st]:.2f}% of cells, {100*len(f)/called[st]:.1f}% of called cells, {100*f.n_calls.sum()/g[g.study==st].n_calls.sum():.1f}% of calls; {f.reason.value_counts().to_dict()}")
