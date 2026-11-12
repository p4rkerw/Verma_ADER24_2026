"""Loss of chromosome Y (LOY) per nucleus, depth-aware (2026-10-27). Replaces the trough threshold of step6_loy.R (loy_annotations.csv, kept
unchanged on the NAS), whose LOY calls were mostly nuclei with zero chrY fragments by chance (LOY 29.5% in the shallowest decile vs 8.5% at
median depth).
Input: per-nucleus ATAC fragments in peaks per chromosome (S:/kidney_atlas_99/kidney_10k_h5ad_output/chasm/<lib>/cellx_macs3-aggr_peak_chromosome.csv,
copied to loy/data/chrom_counts/), annotated nuclei (data/local_copies/filtered_annotations.csv), clinical metadata (sex, age, disease).
1. Sex per library from the pooled chrY share of fragments (bimodal: male ~8.5e-4, female ~7e-5) vs the clinical sex.
2. Per male nucleus (inferred male libraries): y = chrY fragments, T = all peak fragments.
   Y present: y ~ NB(mu1 = T s1, size k), s1 = chrY share of Y-present nuclei of the same library x celltype (posterior-weighted, iterated;
   library share when < 30 nuclei). Y absent: y ~ NB(mu0 = T s0, size k), s0 = background chrY share of female nuclei of the same modality
   (mis-mapped / X-transposed reads, ~8% of the male share). k per library by moments on confidently Y-present nuclei with mu1 >= 5.
   Prior pi = LOY fraction per library x celltype (EM) -> posterior P(LOY).
3. Calls: testable = mu1 >= 8 (a Y-present nucleus then has < 0.1% chance of looking like the background); LOY = testable & posterior >= 0.9;
   XY = testable & posterior <= 0.1; else indeterminate; not testable = "low depth" (no call).
4. Prevalence without calling: EM weight pi per group (all male nuclei, any depth; the likelihood carries the depth) for library x celltype,
   library, celltype, and pooled; recovery check: LOY injected (y redrawn from the Y-absent model) into confidently XY nuclei at 0/2/5/10/20%,
   re-estimated with the same s1, s0, k.
Outputs (loy/): data/cells.csv.gz (all nuclei incl. female), sex_check.csv, loy_calls.csv.gz (male nuclei: posterior, call), prevalence_libct.csv,
prevalence_library.csv, prevalence_celltype.csv, recovery.csv, power_by_depth.csv, old_vs_new.csv"""
import os, glob, shutil, numpy as np, pandas as pd
from scipy.stats import nbinom
K = "/mnt/h/scratch/kidney_atlas_202"; O = f"{K}/loy"; D = f"{O}/data/chrom_counts"; os.makedirs(D, exist_ok=True)
SRC = "/mnt/s/kidney_atlas_99/kidney_10k_h5ad_output/chasm"; rng = np.random.default_rng(31)
for d in glob.glob(f"{SRC}/*/cellx_macs3-aggr_peak_chromosome.csv"):
    t = f"{D}/{d.split('/')[-2]}.csv"
    if not os.path.exists(t): shutil.copy(d, t)
ann = pd.read_csv(f"{K}/data/local_copies/filtered_annotations.csv")
ann["bc"] = ann.barcode.str.split("_").str[0]; ann["lib"] = ann["sample"].str.replace(r"_(multi|atac)$", "", regex=True); ann["modality"] = ann["sample"].str.extract(r"_(multi|atac)$")[0]
meta = pd.read_excel(f"{K}/data/local_copies/clinical_meta.xlsx")[["library_id", "donor", "modality", "age", "sex", "tissue_category"]].rename(columns={"library_id": "lib", "sex": "sex_meta", "modality": "modality_meta"})
rows = []
for f in glob.glob(f"{D}/*.csv"):
    x = pd.read_csv(f); x.columns = [c.strip() for c in x.columns]; ch = [c for c in x.columns if c.startswith("chr")]
    rows.append(pd.DataFrame({"lib": os.path.basename(f)[:-4], "bc": x.barcode, "T": x[ch].sum(1), "y": x.chrY, "xfr": x.chrX}))
X = pd.concat(rows)
C = ann.merge(X, on=["lib", "bc"]).merge(meta, on="lib", how="left")
print("annotated nuclei linked:", len(C), "of", len(ann))
# 1. sex per library
S = C.groupby("lib").agg(n=("y", "size"), y=("y", "sum"), T=("T", "sum"), xfr=("xfr", "sum"), sex_meta=("sex_meta", "first"), modality=("modality", "first")).reset_index()
S["chrY_share"] = S.y / S["T"]; S["chrX_share"] = S.xfr / S["T"]
S["sex_inferred"] = np.where(S.chrY_share > 3e-4, "male", "female")   # bimodal gap: female max 1.7e-4, male min 3.7e-4 (sex_check.csv)
S["agrees"] = np.where(S.sex_meta.isna(), "no clinical sex", np.where(S.sex_meta == S.sex_inferred, "yes", "NO"))
# 2026-10-27 (user): sex is assigned from chrY presence alone, independent of the clinical sex -> clinical_meta.xlsx column `genotype`
# (XY / XX). The two clinically female snATAC libraries with ~half the male chrY share (SAMN32081194, SAMN27505541) are therefore XY.
S.sort_values("chrY_share").to_csv(f"{O}/sex_check.csv", index=False)
print(S.groupby(["sex_inferred", "agrees"]).size().to_string()); print("chrY share range by inferred sex:", S.groupby("sex_inferred").chrY_share.agg(["min", "max"]).to_dict())
C = C.merge(S[["lib", "sex_inferred"]], on="lib"); C[["barcode", "sample", "lib", "bc", "modality", "celltype", "T", "y", "xfr", "sex_meta", "sex_inferred", "age", "tissue_category"]].to_csv(f"{O}/data/cells.csv.gz", index=False)
# 2. model on male nuclei
s0 = C[C.sex_inferred == "female"].groupby("modality").apply(lambda g: g.y.sum() / g["T"].sum(), include_groups=False).to_dict(); print("background chrY share (female):", s0)
M = C[C.sex_inferred == "male"].copy().reset_index(drop=True)
M["s0"] = M.modality.map(s0); M["mu0"] = M["T"] * M.s0
M["post"] = 0.01; M["k"] = 20.0
for it in range(6):
    w = 1 - M.post
    g = M.assign(wy=w * M.y, wT=w * M["T"], w=w).groupby(["lib", "celltype"]).agg(wy=("wy", "sum"), wT=("wT", "sum"), n=("w", "size"))
    gl = M.assign(wy=w * M.y, wT=w * M["T"]).groupby("lib").agg(wy=("wy", "sum"), wT=("wT", "sum"))
    s1 = (g.wy / g.wT).where(g.n >= 30); M["s1"] = M.set_index(["lib", "celltype"]).index.map(s1).values
    M["s1"] = M.s1.fillna(M.lib.map(gl.wy / gl.wT))
    M["mu1"] = M["T"] * M.s1
    ok = (M.post < .05) & (M.mu1 >= 5)
    kk = {}
    for lb, gg in M[ok].groupby("lib"):
        v = ((gg.y - gg.mu1) ** 2 - gg.mu1).sum() / (gg.mu1 ** 2).sum(); kk[lb] = 1 / max(v, 1e-3)   # 1/size by moments
    M["k"] = M.lib.map(kk).fillna(np.median(list(kk.values())))
    l1 = nbinom.logpmf(M.y, M.k, M.k / (M.k + M.mu1)); l0 = nbinom.logpmf(M.y, M.k, M.k / (M.k + M.mu0))
    pi = M.groupby(["lib", "celltype"]).post.transform("mean").clip(1e-4, .9999) if it else pd.Series(.05, index=M.index)
    a = np.log(pi) + l0; b = np.log(1 - pi) + l1; M["post"] = 1 / (1 + np.exp(np.clip(b - a, -700, 700)))
    print("iter", it, "mean posterior LOY %.4f" % M.post.mean(), "median k %.1f" % np.median(list(kk.values())), flush=True)
M["l1"], M["l0"] = l1, l0
M["testable"] = M.mu1 >= 8
M["call"] = np.select([~M.testable, M.post >= .9, M.post <= .1], ["low depth", "LOY", "XY"], "indeterminate")
M[["barcode", "sample", "lib", "modality", "celltype", "T", "y", "mu1", "mu0", "k", "post", "testable", "call"]].round(5).to_csv(f"{O}/loy_calls.csv.gz", index=False)
print(M.call.value_counts().to_string())
# 3. prevalence by EM (all male nuclei, depth carried by the likelihood)
from scipy.optimize import minimize_scalar
def em(l1, l0):
    """maximum-likelihood LOY fraction p of the two-component mixture (direct 1-D optimisation; plain EM stalls when nuclei carry little
    information each, which under-estimated injected LOY by 25-45%)"""
    l1 = np.asarray(l1, float); l0 = np.asarray(l0, float)
    if len(l1) < 30: return np.nan
    m = np.maximum(l1, l0); a1, a0 = np.exp(l1 - m), np.exp(l0 - m)
    f = lambda t: -np.sum(np.log((1 - 1 / (1 + np.exp(-t))) * a1 + 1 / (1 + np.exp(-t)) * a0 + 1e-300))
    r = minimize_scalar(f, bounds=(-12, 6), method="bounded", options={"xatol": 1e-6}); return 100 / (1 + np.exp(-r.x))
def prev(g):
    t = g[g.testable]
    return pd.Series({"n_nuclei": len(g), "n_testable": len(t), "loy_est_pct": em(g.l1.values, g.l0.values), "loy_called_pct_of_testable": 100 * (t.call == "LOY").mean() if len(t) else np.nan,
                      "indeterminate_pct_of_testable": 100 * (t.call == "indeterminate").mean() if len(t) else np.nan})
M = M.merge(meta[["lib", "donor"]], on="lib", how="left")
PL = M.groupby(["lib", "celltype"]).apply(prev, include_groups=False).reset_index(); PL.to_csv(f"{O}/prevalence_libct.csv", index=False)
PB = M.groupby(["lib", "modality", "age", "tissue_category"], dropna=False).apply(prev, include_groups=False).reset_index(); PB.to_csv(f"{O}/prevalence_library.csv", index=False)
PC = M.groupby("celltype").apply(prev, include_groups=False).reset_index()
boot = []
libs = M.lib.unique(); bylib = {l: g for l, g in M.groupby("lib")}
for b_ in range(100):   # library bootstrap CI per celltype
    s = pd.concat([bylib[l] for l in rng.choice(libs, len(libs))]); boot.append(s.groupby("celltype").apply(lambda g: em(g.l1.values, g.l0.values), include_groups=False))
B = pd.concat(boot, axis=1); PC["lo"] = PC.celltype.map(B.quantile(.025, axis=1)); PC["hi"] = PC.celltype.map(B.quantile(.975, axis=1))
PC = pd.concat([PC, pd.DataFrame([{"celltype": "ALL", **prev(M).to_dict()}])]); PC.to_csv(f"{O}/prevalence_celltype.csv", index=False)
print(PC.round(2).to_string(index=False))
# 4. recovery (simulation): every male nucleus's y redrawn from the fitted Y-present model NB(mu1, k), then a known fraction redrawn from the
#    Y-absent model NB(mu0, k), re-estimated with the same s1, s0, k. (Injecting into confidently-XY nuclei instead removes their chance zeros and
#    biases recovery low.) Separately: the same estimator within PCT by depth bin (real data), so depth is not confounded with celltype.
rc = []
for mod, g in M.groupby("modality"):
    g = g.sample(min(len(g), 80000), random_state=1); mu1, mu0, k_ = g.mu1.values, g.mu0.values, g.k.values
    for fr in [0, .02, .05, .1, .2]:
        y = rng.negative_binomial(k_, k_ / (k_ + mu1)); m_ = rng.random(len(y)) < fr; y[m_] = rng.negative_binomial(k_[m_], k_[m_] / (k_[m_] + mu0[m_]))
        l1 = nbinom.logpmf(y, k_, k_ / (k_ + mu1)); l0 = nbinom.logpmf(y, k_, k_ / (k_ + mu0)); post = 1 / (1 + np.exp(np.clip(np.log(.95) + l1 - np.log(.05) - l0, -700, 700)))
        rc.append(dict(modality=mod, injected_pct=100 * fr, estimated_pct=em(l1, l0), called_pct_of_testable=100 * ((post >= .9) & (mu1 >= 8)).sum() / max((mu1 >= 8).sum(), 1),
                       called_xy_false_loy_pct=100 * ((post >= .9) & (mu1 >= 8) & ~m_).sum() / max(((mu1 >= 8) & ~m_).sum(), 1)))
R = pd.DataFrame(rc); R.to_csv(f"{O}/recovery.csv", index=False); print(R.round(2).to_string(index=False))
# 5. power and calls by depth (expected chrY fragments)
M["depth_bin"] = pd.cut(M.mu1, [0, 2, 4, 8, 12, 20, 1e9], right=False, labels=["<2", "2-4", "4-8", "8-12", "12-20", ">=20"])
P = M.groupby("depth_bin", observed=True).apply(lambda g: pd.Series({"n": len(g), "loy_est_pct": em(g.l1.values, g.l0.values), "called_loy_pct": 100 * (g.call == "LOY").mean(),
     "zero_frag_pct": 100 * (g.y == 0).mean(), "p_zero_if_present_pct": 100 * nbinom.pmf(0, g.k, g.k / (g.k + g.mu1)).mean()}), include_groups=False).reset_index()
P.to_csv(f"{O}/power_by_depth.csv", index=False); print(P.round(2).to_string(index=False))
PP = M[M.celltype == "PCT"].groupby("depth_bin", observed=True).apply(lambda g: pd.Series({"n": len(g), "loy_est_pct": em(g.l1.values, g.l0.values)}), include_groups=False).reset_index()
PP.to_csv(f"{O}/depth_check_pct.csv", index=False); print("PCT only:"); print(PP.round(2).to_string(index=False))
# 6. vs the step6_loy.R annotation
old = pd.read_csv("/mnt/s/kidney_atlas_99/adata_mvi_model100/annotated_h5ad/loy_annotations.csv", usecols=["barcode", "genotype"])
ov = M.merge(old, on="barcode", how="left"); T = pd.crosstab(ov.genotype.fillna("not in old"), ov.call); T.to_csv(f"{O}/old_vs_new.csv"); print(T.to_string())
