"""Whole-chromosome significance: NB chromosome test vs within-cell z test, on NORM=svd wavelet segments (2026-10-23).
NB test (CHASM cn_test_nb, with the calibration fixes from the model1 review): per library x run, counts = GC-corrected
1 Mb bins summed per chromosome (11_chrom_counts.R, the same input as the wavelet and z test);
  mu = lib_size x share, share = median count/lib_size over cells of the same cell type (>= 20 cells, else library);
  dispersion per library x chromosome, robust and untrimmed: 1/phi = (1.4826 MAD(y/mu))^2 - median(1/mu) (floor 1e-4);
  two-sided p = 2 min(P(Y <= y), P(Y >= y)); BH within library x run; gamma = y/mu, CN_nb = 2 gamma.
Rules for whole-chromosome (single_segment) calls on chr1-22 (chrX reported separately), gain shown; loss mirrored:
  dev        : SVD dev >= t                                  (no test)
  dev+z      : dev >= t & z >= 3                              (current rule)
  dev+NB     : dev >= t & NB padj < q & gamma > 1
  CHASM-NB   : NB padj < q & round(2 gamma) > 2               (package merge_calls behaviour; no dev)
  dev+z+NB   : both tests
Scores: real % of cell x chrom, matched-null %, FDR = null/real, RNA log2 O/E (multiome; vs neutral cells of the same
library x cell type x chromosome), call rate in the lowest vs highest depth decile.
Outputs: calibration/nb_vs_z_grid.csv, nb_cells/<lib>_<run>_nb.csv.gz"""
import os, glob, numpy as np, pandas as pd
from scipy.stats import nbinom
from statsmodels.stats.multitest import multipletests
W = os.environ.get("W", "/mnt/h/scratch/kidney_atlas_202/wavelet"); K = os.path.dirname(W); RES = os.environ.get("RES", "results_svd")
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; os.makedirs(f"{W}/nb_cells", exist_ok=True)
libs = sorted(os.path.basename(f)[:-len("_null_done.txt")] for f in glob.glob(f"{W}/{RES}/*_null_done.txt"))
def ctab(lib):
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    return pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "celltype": ct})
def nb_test(d):
    d = d[d.chrom_name.isin(CH)].copy(); d["count"] = d["count"].round()
    d["s"] = d["count"] / d.lib_size
    n = d.groupby("celltype").ID.transform("nunique")
    d["grp"] = np.where(n >= 20, d.celltype, "__lib__")
    sh = d.groupby(["grp", "chrom_name"]).s.median().rename("share")
    lib_sh = d.groupby("chrom_name").s.median().rename("lib_share")
    d = d.join(sh, on=["grp", "chrom_name"]).join(lib_sh, on="chrom_name")
    d["share"] = d.share / d.groupby("ID").share.transform("sum")
    d["mu"] = d.lib_size * d.share; u = d["count"] / d.mu
    def inv_phi(g):
        uu = g["count"] / g.mu; mad = 1.4826 * np.median(np.abs(uu - np.median(uu)))
        return max(1e-4, mad ** 2 - np.median(1 / g.mu))
    ip = d.groupby("chrom_name").apply(inv_phi).rename("inv_phi"); d = d.join(ip, on="chrom_name")
    r = 1 / d.inv_phi; p = r / (r + d.mu)
    lo = nbinom.cdf(d["count"], r, p); hi = nbinom.sf(d["count"] - 1, r, p)
    d["p_nb"] = np.minimum(1, 2 * np.minimum(lo, hi)); d["padj_nb"] = multipletests(d.p_nb, method="fdr_bh")[1]
    d["gamma"] = d["count"] / d.mu
    return d[["ID", "chrom_name", "padj_nb", "gamma", "inv_phi", "lib_size"]]
rows = {"real": [], "null": []}
for lib in libs:
    c = ctab(lib)
    for run in ["real", "null"]:
        of = f"{W}/nb_cells/{lib}_{run}_nb.csv.gz"
        if os.path.exists(of): nb = pd.read_csv(of)
        else:
            cc = pd.read_csv(f"{W}/chrom_counts/{lib}_{run}.csv.gz").merge(c, on="ID")
            nb = nb_test(cc); nb.to_csv(of, index=False)
        s = pd.read_csv(f"{W}/{RES}/{lib}_{run}_cn.csv.gz", usecols=["ID", "chrom_name", "cn_state_raw", "indicator"])
        s["dev"] = s.cn_state_raw - s.loc[s.chrom_name != "chrX", "cn_state_raw"].median()
        s = s[(s.indicator == "single_segment") & s.chrom_name.isin(CH)].drop_duplicates(["ID", "chrom_name"])
        z = pd.read_csv(f"{W}/ztest/{lib}_{run}_z.csv.gz", usecols=["ID", "chrom_name", "z"])
        x = nb.merge(c, on="ID").merge(z, on=["ID", "chrom_name"], how="left").merge(s[["ID", "chrom_name", "dev"]], on=["ID", "chrom_name"], how="left")
        x["whole"] = x.dev.notna(); x["library"] = lib
        x["dbin"] = pd.qcut(x.lib_size.rank(method="first"), 10, labels=False)
        rows[run].append(x)
    print(lib, flush=True)
R = pd.concat(rows["real"], ignore_index=True); N = pd.concat(rows["null"], ignore_index=True)
# RNA (chromosome-level, multiome libraries)
rna = pd.read_csv(f"{K}/data/rna_chrom_umis.csv.gz").melt(id_vars=["library", "barcode", "total"], value_vars=CH, var_name="chrom_name", value_name="umi")
rna["ID"] = rna.barcode.str.replace("-", ".", regex=False); rna = rna.rename(columns={"library": "lib2"})
R["lib2"] = R.library.str.replace("_single-nuc_expression_matrix", "", regex=False)
R = R.merge(rna[["lib2", "ID", "chrom_name", "total", "umi"]], on=["lib2", "ID", "chrom_name"], how="left")
def rules(x, o, t, q):
    sg = 1 if o == "gain" else -1; wd = x.whole & (sg * x.dev >= t)
    zp = sg * x.z >= 3; nbp = (x.padj_nb < q) & (sg * (x.gamma - 1) > 0)
    chasm = x.whole & (x.padj_nb < q) & (sg * (np.round(2 * x.gamma) - 2) > 0)
    return {"dev": wd, "dev+z": wd & zp, "dev+NB": wd & nbp, "CHASM-NB": chasm, "dev+z+NB": wd & zp & nbp}
def rna_oe(x, called):
    m = x.umi.notna(); y = x[m].copy(); y["c"] = called[m].values
    g = y[~y.c].groupby(["library", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("umi", "size")); g = g[g.n >= 20]
    y = y.join((g.u / g.t).rename("sh"), on=["library", "celltype", "chrom_name"])
    v = np.log2((y.umi + 0.5) / (y.total * y.sh + 0.5))[y.c]; return v.median(), int(v.notna().sum())
out = []
for o in ["gain", "loss"]:
    for t in [0.5, 0.75, 1.0]:
        for q in [1e-2, 1e-3]:
            rr, nn = rules(R, o, t, q), rules(N, o, t, q)
            for k in rr:
                if k == "CHASM-NB" and t != 0.5: continue
                if k in ("dev", "dev+z") and q != 1e-2: continue
                for chs, tag in [("auto", R.chrom_name != "chrX"), ("chrX", R.chrom_name == "chrX")]:
                    nm = (N.chrom_name != "chrX") if chs == "auto" else (N.chrom_name == "chrX")
                    c = rr[k] & tag; real = c[tag].mean(); null = nn[k][nm].mean()
                    med, nr = rna_oe(R[tag], c[tag])
                    dl = R[tag & (R.dbin == 0)].index; dh = R[tag & (R.dbin == 9)].index
                    out.append(dict(outcome=o, rule=k, dev_t=t if k != "CHASM-NB" else np.nan, nb_q=q if "NB" in k else np.nan, chroms=chs,
                                    real_pct=100 * real, null_pct=100 * null, FDR=null / real if real else np.nan, rna_log2OE=med, n_rna=nr,
                                    pct_low_depth=100 * c[dl].mean(), pct_high_depth=100 * c[dh].mean()))
G = pd.DataFrame(out); G.to_csv(f"{W}/calibration/nb_vs_z_grid.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200); print(G.round(4).to_string(index=False))
R.drop(columns=["umi", "total"]).to_pickle(f"{W}/calibration/nb_z_cells_real.pkl")
