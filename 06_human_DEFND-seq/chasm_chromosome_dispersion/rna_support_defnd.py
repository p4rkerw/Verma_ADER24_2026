"""RNA support for the CHASM chromosome dispersion calls in human DEFND-seq (2026-10-31), the rat ws_rna_validation analysis adapted to 2 libraries.
Model and RNA O/E from chasm_chromdisp.py (functions reused). Per nucleus x chromosome RNA log2 O/E = UMIs on the chromosome vs expected from
neutral nuclei (no autosomal call) of the same library x celltype (>= 20).
Tests per chromosome: loss-called (and gain-called) nucleus x chromosome O/E vs the neutral nuclei's O/E on the same chromosome (Mann-Whitney,
BH across chromosomes); per-library medians. Trans control: the same called nuclei on all OTHER chromosomes (should be ~0). Also by chromosome
GC, by celltype and by depth tertile. Reference: the 99 atlas libraries with the same model (by_chrom_atlas.csv).
Outputs: rna_support_by_chrom.csv, rna_support_summary.csv"""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
src = open("/mnt/h/scratch/kidney_atlas_99/human_defnd/chasm_chromosome_dispersion/chasm_chromdisp.py").read(); exec(src[:src.index("SUM, RNA, BYC, BYCT")])
W = DS["DEFND"]; libs = ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"]; R = []
for lib in libs:
    c = ctab(W, lib); d = pd.read_csv(f"{W}/chrom_counts/{lib}_real.csv.gz", usecols=["ID", "chrom_name", "count"]).merge(c[["ID", "celltype", "barcode"]], on="ID")
    m = model(d); m["library"] = lib; R.append(m.merge(c[["ID", "barcode"]], on="ID"))
R = pd.concat(R, ignore_index=True).merge(rna_table("DEFND"), on=["library", "barcode", "chrom_name"], how="left")
called = R[R.chrom_name != "chrX"].groupby(["library", "ID"]).apply(lambda g: (g.loss | g.gain).any(), include_groups=False).rename("called")
R = R.join(called, on=["library", "ID"]); R["neutral"] = ~R.called
g = R[R.neutral & R.umi.notna()].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
R = R.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"]); R["rna"] = np.log2((R.umi + .5) / (R.total * R.sh + .5))
B = pd.read_csv("/mnt/h/scratch/kidney_atlas_99/wavelet/bins_1mb.csv"); gc = B.groupby("chrom").gc.mean(); R["gc"] = R.chrom_name.map(gc)
rows = []
for ch, x in R.groupby("chrom_name"):
    neu = x.loc[x.neutral, "rna"].dropna()
    for st in ["loss", "gain"]:
        v = x.loc[x[st], "rna"].dropna()
        p = mannwhitneyu(v, neu).pvalue if len(v) >= 3 else np.nan
        rows.append(dict(chrom=ch, gc=round(gc[ch], 3), state=st, n=len(v), median_log2=v.median() if len(v) else np.nan, neutral_median=neu.median(), p=p,
                         **{f"median_{l[:6]}": x.loc[x[st] & (x.library == l), "rna"].median() for l in libs}, **{f"n_{l[:6]}": int((x[st] & (x.library == l)).sum()) for l in libs}))
T = pd.DataFrame(rows); T["padj"] = np.nan
for st in ["loss", "gain"]:
    k = (T.state == st) & T.p.notna(); T.loc[k, "padj"] = multipletests(T.loc[k, "p"], method="fdr_bh")[1]
T["supported"] = (T.padj < 0.05) & np.where(T.state == "loss", T.median_log2 < 0, T.median_log2 > 0)
A = pd.read_csv("by_chrom_atlas.csv").set_index("chrom_name"); T["atlas_median"] = [A.loc[c, f"rna_{s}"] for c, s in zip(T.chrom, T.state)]
T.round(4).to_csv("rna_support_by_chrom.csv", index=False)
# trans control, GC, celltype, depth
ln = R[R.loss & (R.chrom_name != "chrX")][["library", "ID"]].drop_duplicates(); L = R.merge(ln.assign(_l=1), on=["library", "ID"])
cis = L[L.loss].rna.dropna(); trans = L[~L.loss & ~L.gain & (L.chrom_name != "chrX")].rna.dropna()
rows = [dict(group="loss nuclei: cis (called chromosome)", n=len(cis), median_log2=cis.median()), dict(group="loss nuclei: trans (other chromosomes)", n=len(trans), median_log2=trans.median())]
au = R.chrom_name != "chrX"
for lab, m in [("GC < 0.41", R.gc < .41), ("GC 0.41-0.43", (R.gc >= .41) & (R.gc < .43)), ("GC >= 0.43", R.gc >= .43)]:
    for st in ["loss", "gain"]:
        v = R.loc[au & m & R[st], "rna"].dropna(); rows.append(dict(group=f"{st}, {lab}", n=len(v), median_log2=v.median(), pct_below_minus05=100 * (v < -.5).mean() if st == "loss" else np.nan))
R["dt"] = pd.qcut(R.lib_size, 3, labels=["low", "mid", "high"])
for t in ["low", "mid", "high"]:
    v = R.loc[au & R.loss & (R.dt == t), "rna"].dropna(); rows.append(dict(group=f"loss, depth tertile {t}", n=len(v), median_log2=v.median()))
for ct, x in R[au & R.loss].groupby("celltype"):
    v = x.rna.dropna()
    if len(v) >= 10: rows.append(dict(group=f"loss, celltype {ct}", n=len(v), median_log2=v.median()))
S = pd.DataFrame(rows); S.round(3).to_csv("rna_support_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(T[["chrom", "gc", "state", "n", "median_log2", "padj", "supported", "median_HK2794", "median_HK3041", "atlas_median"]].round(3).sort_values(["state", "gc"]).to_string(index=False))
print(T.groupby("state").supported.agg(["sum", "size"])); print(S.round(3).to_string(index=False))
