"""[kidney_atlas_202 copy, 2026-11-09: all 202 libraries (99 atlas + 103 KPMP); dataset key "atlas202"; parallel per library]
CHASM chromosome dispersion model (the RAID25 locked call set: chasm model1_gc_untrim_chromdisp, padj < 1e-3) applied to human data (2026-10-31).
Faithful Python port of chasm/gc_model/scripts/step3_model_counts_mode_disp.R with args var_cut_off = 0, disp_group = "chrom":
  read depth = GC-corrected chromosome counts (per-cell LOCO LOESS on 1 Mb bins, the same correction as the rat; here wavelet/chrom_counts,
    chr1-22 + chrX), lib_size = sum over chromosomes;
  beta_i_hat per chromosome x celltype = mode of sqrt(depth/lib_size) (Gaussian KDE, bw.nrd0 x 1.5, values trimmed to the 5-95% quantiles;
    >= 20 nuclei and >= 2 distinct values, else the median);
  expected = lib_size x beta_i_hat; gamma = depth / expected;
  dispersion per chromosome: nuclei split into expected-depth groups (Hmisc::cut2 g = 20, m = 200 -> min(20, n // 200) quantile groups),
    untrimmed mean / variance, phi = mean^2 / (var - mean) (groups with var <= mean give no test, as na.omit in the R);
  p = one-sided NB tail in the direction of the deviation (R: pnbinom, upper = 1 - P(X <= x)); BH within library; call padj < 1e-3,
    gain if gamma > 1 else loss.
Run on the matched shuffled-bin null (chrom_counts/*_null) identically. RNA check: log2 O/E UMIs on the called chromosome vs neutral nuclei of
the same library x celltype x chromosome (>= 20).
Datasets: human DEFND-seq (human_defnd/wavelet) and the 99 kidney_atlas_99 libraries (wavelet/).
Outputs: human_defnd/chasm_chromosome_dispersion/<dataset>_calls.csv.gz, summary.csv, rna.csv, by_chrom.csv, by_celltype.csv"""
import os, glob, sys, numpy as np, pandas as pd
from scipy.stats import nbinom
from statsmodels.stats.multitest import multipletests
K = "/mnt/h/scratch/kidney_atlas_202"; O = f"{K}/chasm_chromosome_dispersion"; CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
DS = {"atlas202": f"{K}/wavelet"}
def mode_sqrt(v):
    s = np.sqrt(v)
    if len(s) < 20 or len(np.unique(s)) < 2: return np.nan
    lo, hi = np.quantile(s, [.05, .95]); t = s[(s >= lo) & (s <= hi)]
    sd = t.std(ddof=1); iqr = np.subtract(*np.quantile(t, [.75, .25])); lo_ = min(sd, iqr / 1.34) or sd or abs(t[0]) or 1
    bw = 0.9 * lo_ * len(t) ** -0.2 * 1.5
    g = np.linspace(t.min() - 3 * bw, t.max() + 3 * bw, 512); d = np.exp(-0.5 * ((g[:, None] - t[None, :]) / bw) ** 2).sum(1)
    return g[d.argmax()] ** 2
def model(d):
    d = d[d.chrom_name.isin(CH)].copy(); d["lib_size"] = d.groupby("ID")["count"].transform("sum"); d["beta"] = d["count"] / d.lib_size
    bh = d.groupby(["chrom_name", "celltype"]).beta.agg(mode=lambda v: mode_sqrt(v.values), med="median")
    bh["beta_hat"] = bh["mode"].fillna(bh.med); d = d.join(bh.beta_hat, on=["chrom_name", "celltype"])
    d["expected"] = d.lib_size * d.beta_hat; d["gamma"] = d["count"] / d.expected
    def grp(x):
        g = max(1, min(20, len(x) // 200)); return pd.qcut(x.rank(method="first"), g, labels=False)
    d["dbin"] = d.groupby("chrom_name").expected.transform(grp)
    mv = d.groupby(["chrom_name", "dbin"])["count"].agg(m="mean", v="var"); mv["phi"] = np.where(mv.v > mv.m, mv.m ** 2 / (mv.v - mv.m), np.nan)
    d = d.join(mv.phi, on=["chrom_name", "dbin"]); y = d["count"].round()
    p = d.phi / (d.phi + d.expected); lo = nbinom.cdf(y, d.phi, p)
    d["p"] = np.where(y > d.expected, 1 - lo, lo); ok = d.p.notna()
    d["padj"] = np.nan; d.loc[ok, "padj"] = multipletests(d.loc[ok, "p"], method="fdr_bh")[1]
    d["loss"] = (d.padj < 1e-3) & (d.gamma < 1); d["gain"] = (d.padj < 1e-3) & (d.gamma > 1)
    return d[["ID", "chrom_name", "celltype", "count", "lib_size", "expected", "gamma", "phi", "p", "padj", "loss", "gain"]]
def ctab(W, lib):
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    return pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "barcode": bc, "celltype": ct})
def rna_table(ds):
    if ds == "DEFND":
        r = pd.read_csv(f"{K}/human_defnd/data/rna_chrom_umis.csv.gz").drop(columns=["library", "celltype"])
        conv = pd.read_csv("/mnt/z/human_DEFND/gex_aggr_prep/atac_conv_gex_aggr_anno.csv", usecols=["barcode_gex", "library_id_gex", "barcode_atac"])
        conv["library"] = conv.library_id_gex.str.replace("-DEFND-RNA", "", regex=False)
        r = r.merge(conv, left_on="cell", right_on="barcode_gex").rename(columns={"barcode_atac": "barcode"})
    else:
        r = pd.read_csv(f"{K}/data/rna_chrom_umis.csv.gz", usecols=["library", "barcode", "total"] + CH)
    return r.melt(id_vars=["library", "barcode", "total"], value_vars=CH, var_name="chrom_name", value_name="umi")
def one_lib(W, lib):
    c = ctab(W, lib); r = []
    for run in ("real", "null"):
        d = pd.read_csv(f"{W}/chrom_counts/{lib}_{run}.csv.gz", usecols=["ID", "chrom_name", "count"]).merge(c[["ID", "celltype", "barcode"]], on="ID")
        m = model(d); m["library"] = lib.replace("_single-nuc_expression_matrix", ""); m = m.merge(c[["ID", "barcode"]], on="ID"); r.append(m)
    print(lib, flush=True); return r
SUM, RNA, BYC, BYCT = [], [], [], []
for ds in sys.argv[1:] or ["atlas202"]:
    W = DS[ds]; libs = sorted(os.path.basename(f)[:-len("_real.csv.gz")] for f in glob.glob(f"{W}/chrom_counts/*_real.csv.gz"))
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(10) as ex: out = list(ex.map(one_lib, [W] * len(libs), libs))
    res = {"real": [o[0] for o in out], "null": [o[1] for o in out]}
    R = pd.concat(res["real"], ignore_index=True); N = pd.concat(res["null"], ignore_index=True)
    rl = rna_table(ds); R = R.merge(rl, on=["library", "barcode", "chrom_name"], how="left")
    R["neutral"] = ~R.groupby(["library", "ID"]).apply(lambda g: (g.loss | g.gain)[g.chrom_name != "chrX"].any(), include_groups=False).reindex(pd.MultiIndex.from_frame(R[["library", "ID"]])).values
    g = R[R.neutral & R.umi.notna()].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
    R = R.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"]); R["rna"] = np.log2((R.umi + .5) / (R.total * R.sh + .5))
    R[R.loss | R.gain].to_csv(f"{O}/{ds}_calls.csv.gz", index=False)
    au, aun = R.chrom_name != "chrX", N.chrom_name != "chrX"
    nuc = R[au].groupby(["library", "ID"]).agg(l=("loss", "any"), g=("gain", "any")); nucn = N[aun].groupby(["library", "ID"]).agg(l=("loss", "any"), g=("gain", "any"))
    for lib in sorted(R.library.unique()) + ["ALL"]:
        r = R if lib == "ALL" else R[R.library == lib]; n = N if lib == "ALL" else N[N.library == lib]
        nr = nuc if lib == "ALL" else nuc.loc[lib]; nn = nucn if lib == "ALL" else nucn.loc[lib]
        ra, na = r[r.chrom_name != "chrX"], n[n.chrom_name != "chrX"]
        SUM.append(dict(dataset=ds, library=lib, nuclei=len(nr), pct_nuclei_any=100 * (nr.l | nr.g).mean(), pct_nuclei_any_null=100 * (nn.l | nn.g).mean(),
                        pct_nuclei_loss=100 * nr.l.mean(), pct_nuclei_gain=100 * nr.g.mean(), loss_tests_pct=100 * ra.loss.mean(), loss_null_pct=100 * na.loss.mean(),
                        gain_tests_pct=100 * ra.gain.mean(), gain_null_pct=100 * na.gain.mean(),
                        rna_loss=ra.loc[ra.loss, "rna"].median(), n_rna_loss=int(ra.loc[ra.loss, "rna"].notna().sum()), rna_gain=ra.loc[ra.gain, "rna"].median(), n_rna_gain=int(ra.loc[ra.gain, "rna"].notna().sum()),
                        rna_loss_chrX=r.loc[(r.chrom_name == "chrX") & r.loss, "rna"].median(), rna_gain_chrX=r.loc[(r.chrom_name == "chrX") & r.gain, "rna"].median()))
    b = R.groupby("chrom_name").agg(tests=("loss", "size"), loss=("loss", "sum"), gain=("gain", "sum"), rna_loss=("rna", lambda v: v[R.loc[v.index, "loss"]].median()), rna_gain=("rna", lambda v: v[R.loc[v.index, "gain"]].median())).reset_index()
    b["dataset"] = ds; BYC.append(b)
    ct = R[au].groupby(["library", "celltype", "ID"]).agg(l=("loss", "any"), g=("gain", "any")).groupby("celltype").agg(nuclei=("l", "size"), loss=("l", "mean"), gain=("g", "mean")).reset_index()
    ct[["loss", "gain"]] *= 100; ct["dataset"] = ds; BYCT.append(ct)
S = pd.DataFrame(SUM); S.round(4).to_csv(f"{O}/summary.csv", index=False); pd.concat(BYC).round(4).to_csv(f"{O}/by_chrom.csv", index=False); pd.concat(BYCT).round(3).to_csv(f"{O}/by_celltype.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
print(S[S.library.isin(["ALL", "HK2794-KYC-LN-01", "HK3041-KYC-LN-01"])].round(3).T.to_string())
print(pd.concat(BYC).round(3).to_string(index=False))
