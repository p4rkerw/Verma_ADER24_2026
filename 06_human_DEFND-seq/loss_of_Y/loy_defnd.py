"""Loss of Y in the male human DEFND-seq library HK2794 (2026-10-31), atlas loss-of-Y approach (kidney_atlas_99/loy) adapted to DEFND insertions.
chrY counts: Tn5 insertions per nucleus in male-specific chrY 1 Mb bins (wavelet/bins_raw/<lib>_chrY_bins.csv.gz). Bins kept = MSY bins whose
background in the female library HK3041 is < 5% of the male share (drops the X-transposed region, centromere / repeat bins at 3-6, 10-11, 26, 56 Mb).
Per male nucleus: y = chrY insertions (kept bins), T = autosome + chrX insertions.
  Y present: y ~ NB(T s1_ct, k); s1_ct = chrY share of Y-present nuclei of the same celltype (posterior-weighted, iterated; library share if < 30 nuclei)
  Y absent : y ~ NB(T s0, k);   s0 = background share in the female DEFND library (same bins, same assay)
  k = NB size from method of moments on y / (T s1) among nuclei with P(present) > 0.9; prior per celltype (EM).
Calls: LOY posterior >= 0.9, XY <= 0.1, else indeterminate (all nuclei have >= 8 expected chrY insertions). Prevalence = EM mixture fraction.
RNA: chrY UMIs (Ensembl 114 chrY genes, ambiguous names dropped; rna_chrom_umis.csv.gz) vs expected = total UMIs x chrY share of XY nuclei of the
same celltype; log2 (obs + 0.5) / (exp + 0.5); female HK3041 nuclei with the male XY shares as the absent floor.
Outputs: loy/loy_calls.csv, loy_summary.csv, loy_by_celltype.csv, rna_by_call.csv, bins_used.csv"""
import numpy as np, pandas as pd
from scipy.stats import nbinom
H = "/mnt/h/scratch/kidney_atlas_99/human_defnd"; O = f"{H}/loy"; M, F = "HK2794-KYC-LN-01", "HK3041-KYC-LN-01"
def load(lib):
    y = pd.read_csv(f"{H}/wavelet/bins_raw/{lib}_chrY_bins.csv.gz"); s = pd.read_csv(f"{H}/wavelet/bins_raw/{lib}_cell_stats.csv"); s = s[s.insertions_bins >= 4000]
    return y, s
ym, sm = load(M); yf, sf = load(F)
bm = ym.groupby("chrY_bin_start").insertions.sum() / sm.insertions_bins.sum(); bf = yf.groupby("chrY_bin_start").insertions.sum() / sf.insertions_bins.sum()
bins = pd.DataFrame({"male_share": bm, "female_share": bf}).fillna(0); bins["ratio"] = bins.female_share / bins.male_share.replace(0, np.nan)
bins["keep"] = (bins.ratio < 0.05) & (bins.male_share > 0); bins.to_csv(f"{O}/bins_used.csv")
kb = bins.index[bins.keep]
def ycount(y, s):
    v = y[y.chrY_bin_start.isin(kb)].groupby("barcode").insertions.sum(); s = s.copy(); s["y"] = s.barcode.map(v).fillna(0); s["T"] = s.insertions_bins; return s
D = ycount(ym, sm); Fm = ycount(yf, sf); s0 = Fm.y.sum() / Fm["T"].sum()
ct = D.celltype; big = ct.map(ct.value_counts()) >= 30; D["grp"] = np.where(big, ct, "__lib__")
post = np.full(len(D), 0.95); prior = pd.Series(0.9, index=D.grp.unique())
for it in range(50):
    w = post; s1 = (D.assign(w=w).groupby("grp").apply(lambda g: (g.w * g.y).sum() / (g.w * g["T"]).sum(), include_groups=False))
    s1["__lib__"] = (w * D.y).sum() / (w * D["T"]).sum(); mu1 = D["T"] * D.grp.map(s1); mu0 = D["T"] * s0
    pres = post > 0.9; r = D.y[pres] / mu1[pres]; v = r.var(); m = r.mean(); k = max(1.0, m ** 2 / max(v - m / mu1[pres].mean(), 1e-6))
    l1 = nbinom.logpmf(D.y, k, k / (k + mu1)); l0 = nbinom.logpmf(D.y, k, k / (k + mu0)); pr = D.grp.map(prior).values
    new = 1 / (1 + np.exp(np.log(1 - pr + 1e-12) + l0 - np.log(pr + 1e-12) - l1))
    prior = pd.Series(new, index=D.index).groupby(D.grp).mean().clip(0.5, 0.9999)
    if np.max(np.abs(new - post)) < 1e-6: break
    post = new
D["p_loy"] = 1 - post; D["mu_present"] = mu1; D["call"] = np.select([D.p_loy >= 0.9, D.p_loy <= 0.1], ["LOY", "XY"], "indeterminate")
D["y_ratio"] = D.y / mu1
D.to_csv(f"{O}/loy_calls.csv", index=False)
summ = dict(nuclei=len(D), bins_kept=len(kb), k=k, s1_lib=s1["__lib__"], s0_female=s0, median_expected_chrY=mu1.median(), pct_LOY_called=100 * (D.call == "LOY").mean(),
            pct_indeterminate=100 * (D.call == "indeterminate").mean(), prevalence_mixture=100 * D.p_loy.mean(), iterations=it)
pd.Series(summ).to_csv(f"{O}/loy_summary.csv")
bc = D.groupby("celltype").agg(nuclei=("call", "size"), loy_called=("call", lambda v: 100 * (v == "LOY").mean()), prevalence=("p_loy", lambda v: 100 * v.mean())).reset_index()
bc.round(2).to_csv(f"{O}/loy_by_celltype.csv", index=False)
# RNA
rna = pd.read_csv(f"{H}/data/rna_chrom_umis.csv.gz"); conv = pd.read_csv("/mnt/z/human_DEFND/gex_aggr_prep/atac_conv_gex_aggr_anno.csv", usecols=["barcode_gex", "library_id_gex", "barcode_atac"])
rna = rna.merge(conv, left_on="cell", right_on="barcode_gex")
rm = rna[rna.library_id_gex.str.startswith(M)].merge(D[["barcode", "call", "p_loy"]], left_on="barcode_atac", right_on="barcode")
sh = rm[rm.call == "XY"].groupby("celltype").apply(lambda g: g.chrY.sum() / g.total.sum(), include_groups=False); shl = rm[rm.call == "XY"].chrY.sum() / rm[rm.call == "XY"].total.sum()
rm["exp"] = rm.total * rm.celltype.map(sh).fillna(shl); rm["l2"] = np.log2((rm.chrY + .5) / (rm.exp + .5))
rf = rna[rna.library_id_gex.str.startswith(F)].copy(); rf["exp"] = rf.total * rf.celltype.map(sh).fillna(shl); rf["l2"] = np.log2((rf.chrY + .5) / (rf.exp + .5)); rf["call"] = "female (HK3041)"
R = pd.concat([rm[["call", "chrY", "exp", "l2"]], rf[["call", "chrY", "exp", "l2"]]])
rb = R.groupby("call").agg(n=("l2", "size"), chrY_umi=("chrY", "sum"), expected=("exp", "sum"), median_log2=("l2", "median"), pct_zero=("chrY", lambda v: 100 * (v == 0).mean())).reset_index()
rb["pooled_log2"] = np.log2(rb.chrY_umi / rb.expected); rb.round(3).to_csv(f"{O}/rna_by_call.csv", index=False)
pd.set_option("display.width", 200); print(pd.Series(summ).round(5).to_string()); print(bc.round(1).sort_values("prevalence", ascending=False).to_string(index=False)); print(rb.round(3).to_string(index=False))
print("kept bins (Mb):", list((kb // 1_000_000).astype(int)))
