"""Somatic CNA calls for the two human DEFND-seq libraries with the final kidney_atlas_99 rule (2026-10-30), plus RNA validation.
Inputs (this folder, produced by the atlas scripts unchanged): results_svd/<lib>_<run>_cn.csv.gz (02_wavelet_1mb.R, NORM=svd), ztest/ (05),
chrom_counts/ (11). NB chromosome test = atlas 12_nb_vs_z.py nb_test (celltype share, robust untrimmed per-chromosome dispersion, two-sided,
BH within library x run). Final rule (atlas run_svd_downstream.sh): whole-chromosome loss dev <= -1.0 & z <= -3 & NB padj < 0.01 (gamma < 1);
gain dev >= 0.75 & z >= 3 & NB padj < 0.01 (gamma > 1); sub-chromosomal loss >= 20 Mb dev <= -1.25; gain >= 50 Mb dev >= 1.0. Matched shuffled-bin
null run through the same steps. Optional depth floor: expected count >= 200 (depth_floor/README.md).
RNA (same nuclei, DEFND-seq RNA): log2 O/E UMIs on the called chromosome vs neutral nuclei of the same library x celltype x chromosome (>= 20).
Outputs: human_defnd/results/calls_whole.csv.gz, calls_sub.csv.gz, summary.csv, rna_by_class.csv, rate_by_celltype.csv"""
import os, numpy as np, pandas as pd
from scipy.stats import nbinom
from statsmodels.stats.multitest import multipletests
H = "/mnt/h/scratch/kidney_atlas_99/human_defnd"; W = f"{H}/wavelet"; O = f"{H}/results"; os.makedirs(O, exist_ok=True)
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; LIBS = ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"]
def ctab(lib):
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    return pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "barcode_atac": bc, "celltype": ct})
def nb_test(d):
    d = d[d.chrom_name.isin(CH)].copy(); d["count"] = d["count"].round(); d["s"] = d["count"] / d.lib_size
    n = d.groupby("celltype").ID.transform("nunique"); d["grp"] = np.where(n >= 20, d.celltype, "__lib__")
    d = d.join(d.groupby(["grp", "chrom_name"]).s.median().rename("share"), on=["grp", "chrom_name"])
    d["share"] = d.share / d.groupby("ID").share.transform("sum"); d["mu"] = d.lib_size * d.share
    def inv_phi(g):
        uu = g["count"] / g.mu; mad = 1.4826 * np.median(np.abs(uu - np.median(uu))); return max(1e-4, mad ** 2 - np.median(1 / g.mu))
    d = d.join(d.groupby("chrom_name").apply(inv_phi, include_groups=False).rename("inv_phi"), on="chrom_name")
    r = 1 / d.inv_phi; p = r / (r + d.mu)
    d["p_nb"] = np.minimum(1, 2 * np.minimum(nbinom.cdf(d["count"], r, p), nbinom.sf(d["count"] - 1, r, p)))
    d["padj_nb"] = multipletests(d.p_nb, method="fdr_bh")[1]; d["gamma"] = d["count"] / d.mu; return d
W_, S_ = {}, {}
for run in ["real", "null"]:
    wl, sl = [], []
    for lib in LIBS:
        c = ctab(lib); cc = pd.read_csv(f"{W}/chrom_counts/{lib}_{run}.csv.gz").merge(c, on="ID"); nb = nb_test(cc)
        s = pd.read_csv(f"{W}/results_svd/{lib}_{run}_cn.csv.gz"); s["dev"] = s.cn_state_raw - s.loc[s.chrom_name != "chrX", "cn_state_raw"].median()
        whole = s[(s.indicator == "single_segment") & s.chrom_name.isin(CH)].drop_duplicates(["ID", "chrom_name"])
        z = pd.read_csv(f"{W}/ztest/{lib}_{run}_z.csv.gz", usecols=["ID", "chrom_name", "z"])
        x = nb.merge(z, on=["ID", "chrom_name"], how="left").merge(whole[["ID", "chrom_name", "dev"]], on=["ID", "chrom_name"], how="left")
        x["library"] = lib; x["loss"] = x.dev.notna() & (x.dev <= -1.0) & (x.z <= -3) & (x.padj_nb < .01) & (x.gamma < 1)
        x["gain"] = x.dev.notna() & (x.dev >= 0.75) & (x.z >= 3) & (x.padj_nb < .01) & (x.gamma > 1); wl.append(x)
        sub = s[(s.indicator != "single_segment") & s.chrom_name.isin(CH)].copy(); sub = sub.merge(c[["ID", "celltype", "barcode_atac"]], on="ID")
        sub["Mb"] = sub.n_bins; sub["type"] = np.where((sub.Mb >= 20) & (sub.dev <= -1.25), "loss", np.where((sub.Mb >= 50) & (sub.dev >= 1.0), "gain", ""))
        sub["library"] = lib; sl.append(sub[sub.type != ""])
    W_[run] = pd.concat(wl, ignore_index=True); S_[run] = pd.concat(sl, ignore_index=True)
R, N = W_["real"], W_["null"]; R.to_csv(f"{O}/calls_whole.csv.gz", index=False); S_["real"].to_csv(f"{O}/calls_sub.csv.gz", index=False)
# per nucleus summaries
def per_nucleus(Wx, Sx):
    a = Wx[Wx.chrom_name != "chrX"].groupby(["library", "ID", "celltype"]).agg(wl=("loss", "any"), wg=("gain", "any"), lib_size=("lib_size", "first")).reset_index()
    s = Sx[Sx.chrom_name != "chrX"].groupby(["library", "ID"]).agg(sl=("type", lambda v: (v == "loss").any()), sg=("type", lambda v: (v == "gain").any())).reset_index()
    a = a.merge(s, on=["library", "ID"], how="left").fillna({"sl": False, "sg": False}); a[["sl", "sg"]] = a[["sl", "sg"]].astype(bool)
    a["any_loss"] = a.wl | a.sl; a["any_gain"] = a.wg | a.sg; a["any"] = a.any_loss | a.any_gain; return a
PR, PN = per_nucleus(R, S_["real"]), per_nucleus(N, S_["null"])
rows = []
for lib in LIBS + ["both"]:
    r = PR if lib == "both" else PR[PR.library == lib]; n = PN if lib == "both" else PN[PN.library == lib]
    rw = R if lib == "both" else R[R.library == lib]; nw = N if lib == "both" else N[N.library == lib]; au = rw.chrom_name != "chrX"; aun = nw.chrom_name != "chrX"
    rows.append(dict(library=lib, nuclei=len(r), median_insertions=r.lib_size.median(),
                     pct_nuclei_any=100 * r["any"].mean(), pct_nuclei_any_null=100 * n["any"].mean(), pct_nuclei_loss=100 * r.any_loss.mean(), pct_nuclei_gain=100 * r.any_gain.mean(),
                     pct_nuclei_whole_loss=100 * r.wl.mean(), pct_nuclei_whole_gain=100 * r.wg.mean(), pct_nuclei_sub_loss=100 * r.sl.mean(), pct_nuclei_sub_gain=100 * r.sg.mean(),
                     whole_loss_tests_pct=100 * rw[au].loss.mean(), whole_loss_null_pct=100 * nw[aun].loss.mean(), whole_gain_tests_pct=100 * rw[au].gain.mean(), whole_gain_null_pct=100 * nw[aun].gain.mean(),
                     chrX_loss_pct=100 * rw[~au].loss.mean(), chrX_gain_pct=100 * rw[~au].gain.mean()))
Sm = pd.DataFrame(rows); Sm.round(4).to_csv(f"{O}/summary.csv", index=False)
# RNA
rna = pd.read_csv(f"{H}/data/rna_chrom_umis.csv.gz"); conv = pd.read_csv("/mnt/z/human_DEFND/gex_aggr_prep/atac_conv_gex_aggr_anno.csv", usecols=["barcode_gex", "library_id_gex", "barcode_atac"])
conv["library"] = conv.library_id_gex.str.replace("-DEFND-RNA", "", regex=False); rna = rna.drop(columns=["library", "celltype"]).merge(conv, left_on="cell", right_on="barcode_gex")
rl = rna.melt(id_vars=["library", "barcode_atac", "total"], value_vars=CH, var_name="chrom_name", value_name="umi")
X = R.merge(rl, on=["library", "barcode_atac", "chrom_name"], how="left")
sb = S_["real"][["library", "ID", "chrom_name", "type", "Mb"]].drop_duplicates(["library", "ID", "chrom_name", "type"])
X = X.merge(sb[sb.type == "loss"][["library", "ID", "chrom_name"]].assign(sub_loss=True), on=["library", "ID", "chrom_name"], how="left").merge(
    sb[sb.type == "gain"][["library", "ID", "chrom_name"]].assign(sub_gain=True), on=["library", "ID", "chrom_name"], how="left")
X[["sub_loss", "sub_gain"]] = X[["sub_loss", "sub_gain"]].fillna(False).astype(bool)
X["neutral"] = ~(X.loss | X.gain | X.sub_loss | X.sub_gain)
g = X[X.neutral & X.umi.notna()].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
X = X.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"]); X["rna"] = np.log2((X.umi + .5) / (X.total * X.sh + .5))
rr = []
for cls in ["loss", "gain", "sub_loss", "sub_gain", "neutral"]:
    for au, tag in [(X.chrom_name != "chrX", "autosomes"), (X.chrom_name == "chrX", "chrX")]:
        v = X.loc[X[cls] & au, "rna"].dropna(); rr.append(dict(chroms=tag, cls=cls, n=len(v), log2OE_median=v.median() if len(v) else np.nan, log2OE_mean=v.mean() if len(v) else np.nan))
RR = pd.DataFrame(rr); RR.round(3).to_csv(f"{O}/rna_by_class.csv", index=False)
X[~X.neutral].drop(columns=["sh"]).to_csv(f"{O}/called_with_rna.csv.gz", index=False)
ct = PR.groupby(["library", "celltype"]).agg(nuclei=("ID", "size"), any=("any", "mean"), loss=("any_loss", "mean"), gain=("any_gain", "mean")).reset_index()
ct[["any", "loss", "gain"]] *= 100; ct.round(2).to_csv(f"{O}/rate_by_celltype.csv", index=False)
bych = R.groupby(["library", "chrom_name"]).agg(loss=("loss", "sum"), gain=("gain", "sum")).reset_index(); bych.to_csv(f"{O}/whole_calls_by_chrom.csv", index=False)
pd.set_option("display.width", 250); print(Sm.round(3).T.to_string()); print(RR.round(3).to_string(index=False))
print(ct[ct.nuclei >= 50].sort_values(["library", "any"], ascending=[True, False]).round(1).to_string(index=False))
print(bych[(bych.loss + bych.gain) > 0].to_string(index=False))
