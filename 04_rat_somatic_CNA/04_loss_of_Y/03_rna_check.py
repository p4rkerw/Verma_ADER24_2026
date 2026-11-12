"""RNA check of the rat chrY calls (02_chrY_model.py; RNA not used there) (2026-10-27). chrY RNA = UMIs of 9 single-copy chrY genes (Zfy1, Kdm5d,
Kdm5dl1, Uba1y, Ube1y1, Eif2s3y, Uty, Ddx3y, Usp9y; 01_rna_chrY.R). Expected = total UMIs x chrY share among XY-called nuclei of the same library x
celltype (>= 20; else library). Rat nuclei carry ~1 chrY UMI each, so effects are read from pooled ratios: per group sum(chrY UMI) / sum(expected)
(log2), with a library bootstrap CI; female nuclei (ADER24 F) = no-Y floor (ratio of their chrY UMIs to the male expectation).
1. By call (LOY / GOY / XY / indeterminate / low depth) per study.  2. Dose: by DNA log2 ratio bin of the nucleus (y / mu1), deep nuclei (mu1 >= 20):
   if the broad DNA spread were copy number, RNA would follow it (a doubled Y -> +1 log2).
Outputs (chrY_rat/): rna_by_call.csv, rna_by_dna_ratio.csv"""
import numpy as np, pandas as pd
C = "/mnt/h/scratch/RAID25/chasm"; O = f"{C}/chrY_rat"; rng = np.random.default_rng(5); pd.set_option("display.width", 200)
M = pd.read_csv(f"{O}/calls.csv.gz", usecols=["library", "study", "bc", "celltype", "y", "mu1", "call", "p_loss", "p_gain"])
R = pd.read_csv(f"{O}/data/rna_chrY.csv.gz", usecols=["library", "bc", "total", "chrY_umi", "Xist"])
M = M.merge(R, on=["library", "bc"])
ref = M[M.call == "XY"].groupby(["library", "celltype"]).agg(u=("chrY_umi", "sum"), t=("total", "sum"), n=("total", "size"))
refl = M[M.call == "XY"].groupby("library").agg(u=("chrY_umi", "sum"), t=("total", "sum"))
M["sh"] = M.set_index(["library", "celltype"]).index.map((ref.u / ref.t).where(ref.n >= 20)); M["sh"] = M.sh.fillna(M.library.map(refl.u / refl.t)); M["exp"] = M.total * M.sh
F = R[R.library.str.contains("-F")].copy(); F["study"] = "ADER24"
F["exp"] = F.total * M[(M.study == "ADER24") & (M.call == "XY")].pipe(lambda g: g.chrY_umi.sum() / g.total.sum())
def ratio(g, B=200):
    r = np.log2((g.chrY_umi.sum() + .5) / (g.exp.sum() + .5)); libs = g.library.unique(); by = {l: x for l, x in g.groupby("library")}; bs = []
    for _ in range(B):
        s = pd.concat([by[l] for l in rng.choice(libs, len(libs))]); bs.append(np.log2((s.chrY_umi.sum() + .5) / (s.exp.sum() + .5)))
    return pd.Series({"n": len(g), "chrY_umi": g.chrY_umi.sum(), "expected": g.exp.sum(), "log2_obs_exp": r, "lo": np.quantile(bs, .025), "hi": np.quantile(bs, .975),
                      "xist_pos_pct": 100 * (g.Xist > 0).mean()})
T = pd.concat([M.groupby(["study", "call"]).apply(ratio, include_groups=False).reset_index(), ratio(F).to_frame().T.assign(study="ADER24", call="female (no Y)")])
T.round(3).to_csv(f"{O}/rna_by_call.csv", index=False); print("== RNA chrY log2 obs/exp by DNA call (expected: LOY ~ female floor, GOY ~ +1, XY ~ 0)"); print(T.round(3).to_string(index=False))
D = M[M.mu1 >= 20].copy(); D["dna_log2"] = np.log2((D.y + .5) / (D.mu1 + .5)); D["bin"] = pd.cut(D.dna_log2, [-10, -3, -2, -1, -.5, 0, .5, 1, 1.5, 10])
DR = D.groupby(["study", "bin"], observed=True).apply(ratio, include_groups=False).reset_index(); DR["dna_bin_mid"] = DR["bin"].map(lambda b: b.mid)
DR.round(3).to_csv(f"{O}/rna_by_dna_ratio.csv", index=False); print("== RNA vs DNA chrY ratio (deep nuclei, mu1 >= 20)"); print(DR.round(3).to_string(index=False))
