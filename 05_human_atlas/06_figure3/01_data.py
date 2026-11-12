"""Data for the human somatic CNA figure (layout of RAID25 figure2_ADER24_RAID25_somatic_CNA; 2026-11-06). Writes tables to this folder.
(a) per-nucleus coverage: log10 fragments (insertions / 2) and chrX / chrY coverage proportion (fraction of the chromosome's kept 1 Mb bins with >= 1
    insertion; chrY = the 22 male-specific bins used for LOY, XY nuclei only). DEFND-seq: human_defnd HK2794 (XY) + HK3041 (XX); Multiome: atlas
    multiome libraries (human_defnd/coverage/atlas_bins, up to 1,000 annotated nuclei per library), sex from loy/sex_check.csv.
(b) log2 O/E of nuclei with any called CNA (loss or gain, whole or sub-chromosomal; default CHASM wavelet SVD rule) per cell-type group x chromosome;
    expected = rate of the same library x chromosome x depth decile. Human DEFND-seq (2 libraries; results/calls_whole + calls_sub) and kidney_atlas_202
    (202 libraries). Cell types mapped to shared groups (DEFND labels in brackets).
(c) RNA dosage, kidney_atlas_202 multiome: whole-chromosome loss / gain calls, log2 O/E of the chromosome's RNA UMIs vs CNA-free nuclei of the same
    library x cell type x chromosome (>= 20); per chromosome (mean, one-sample Wilcoxon, BH) and per cell type (median)."""
import os, glob, gzip, numpy as np, pandas as pd, scipy.io as sio
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests
K99 = "/mnt/h/scratch/kidney_atlas_99"; H = f"{K99}/human_defnd"; K = "/mnt/h/scratch/kidney_atlas_202"; O = os.path.dirname(os.path.abspath(__file__))
B = pd.read_csv(f"{K99}/wavelet/bins_1mb.csv"); keep = ((B.n_frac < 0.5) & B.gc.notna() & (B.pooled_count >= 0.2 * B.pooled_count.median())).values; ch = B.chrom.values[keep]; isX = ch == "chrX"; nK = keep.sum()
yb = pd.read_csv(f"{H}/loy/bins_used.csv", index_col=0); ykeep = yb.index[yb.keep].values
sx = pd.read_csv(f"{K}/loy/sex_check.csv").set_index("lib")
# (a) coverage
rows = []
for lib, sex in [("HK2794-KYC-LN-01", "male"), ("HK3041-KYC-LN-01", "female")]:
    M = sio.mmread(f"{H}/wavelet/bins_raw/{lib}.mtx.gz").T.toarray()[:, keep]; cells = open(f"{H}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    y = pd.read_csv(f"{H}/wavelet/bins_raw/{lib}_chrY_bins.csv.gz"); y = y[y.chrY_bin_start.isin(ykeep)]
    Y = y.pivot_table(index="barcode", columns="chrY_bin_start", values="insertions", aggfunc="sum").reindex(index=cells, columns=ykeep).fillna(0).values
    tot = M.sum(1) + Y.sum(1)
    rows.append(pd.DataFrame({"assay": "DEFND-seq", "library": lib, "sex": sex, "log10_frag": np.log10(tot / 2), "chrX_cov": (M[:, isX] > 0).mean(1), "chrY_cov": (Y > 0).mean(1) if sex == "male" else np.nan}))
for f in sorted(glob.glob(f"{H}/coverage/atlas_bins/*.npz")):
    lib = os.path.basename(f)[:-4]
    if sx.modality.get(lib) != "multi": continue
    z = np.load(f); M = z["M"]; sex = sx.sex_inferred.get(lib)
    rows.append(pd.DataFrame({"assay": "Multiome", "library": lib, "sex": sex, "log10_frag": np.log10(M.sum(1) / 2), "chrX_cov": (M[:, :nK][:, isX] > 0).mean(1),
                              "chrY_cov": (M[:, nK:] > 0).mean(1) if sex == "male" else np.nan}))
C = pd.concat(rows); C.to_csv(f"{O}/coverage_per_nucleus.csv.gz", index=False)
print(C.groupby(["assay", "sex"]).agg(n=("log10_frag", "size"), frag=("log10_frag", "median"), x=("chrX_cov", "median"), y=("chrY_cov", "median")).round(3).to_string())
# (b) O/E heatmaps
GRP = {"PCT": "PT", "PST": "PT", "PT": "PT", "PT_VCAM1": "PT injured", "PT-injured": "PT injured", "TL": "TL", "TAL": "TAL", "aTAL": "TAL", "dTAL": "TAL",
       "DCT1": "DCT", "DCT": "DCT", "DCT2_PC": "CNT/PC", "CNT": "CNT/PC", "PC": "CNT/PC", "ICA": "IC-A", "IC-A": "IC-A", "ICB": "IC-B", "IC-B": "IC-B",
       "PODO": "PODO", "POD": "PODO", "PEC": "PEC", "ENDO": "ENDO", "EC": "ENDO", "FIB_VSMC_MC": "FIB/VSMC", "FIB": "FIB/VSMC", "VSMC_P": "FIB/VSMC",
       "MONO": "MONO/MAC", "MAC": "MONO/MAC", "DC": "MONO/MAC", "TCELL": "T", "T": "T", "BCELL": "B", "B": "B", "PL": "B"}
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
def oe_table(cells, ev, tag):   # cells: library, ID, group, depth ; ev: library, ID, chrom_name (any call)
    cells = cells.copy(); cells["dbin"] = cells.groupby("library").depth.transform(lambda d: pd.qcut(d.rank(method="first"), 10, labels=False))
    hit = set(zip(ev.library, ev.ID, ev.chrom_name)); out = []
    for c in CH:
        x = cells.copy(); x["y"] = [(a, b, c) in hit for a, b in zip(x.library, x.ID)]; x["e"] = x.groupby(["library", "dbin"]).y.transform("mean")
        g = x.groupby("group").agg(n=("y", "size"), o=("y", "sum"), e=("e", "sum")).reset_index(); g["chrom"] = c; out.append(g)
    T = pd.concat(out); T["log2_oe"] = np.log2((T.o + 0.5) / (T.e + 0.5)); T["dataset"] = tag; return T
dw = pd.read_csv(f"{H}/results/calls_whole.csv.gz", usecols=["ID", "chrom_name", "lib_size", "celltype", "library", "loss", "gain"])
ds = pd.read_csv(f"{H}/results/calls_sub.csv.gz", usecols=["ID", "chrom_name", "library"])
dc = dw.drop_duplicates(["library", "ID"])[["library", "ID", "celltype", "lib_size"]].rename(columns={"lib_size": "depth"}); dc["group"] = dc.celltype.map(GRP)
dev = pd.concat([dw[dw.loss | dw.gain][["library", "ID", "chrom_name"]], ds])
T1 = oe_table(dc[dc.group.notna()], dev, "Human DEFND-seq")
rows = []
for f in sorted(glob.glob(f"{K}/wavelet/bins_raw/*.mtx.gz")):
    lib = os.path.basename(f)[:-7]; bc = open(f"{K}/wavelet/bins_raw/{lib}_cells.txt").read().split()
    with gzip.open(f, "rb") as h: d = np.asarray(sio.mmread(h).sum(0)).ravel()
    rows.append(pd.DataFrame({"library": lib, "ID": [b.replace("-", ".") for b in bc], "depth": d}))
ac = pd.concat(rows).merge(pd.read_csv(f"{K}/burden_de/data/cell_burden.csv.gz", usecols=["library", "ID", "celltype"]), on=["library", "ID"]); ac["group"] = ac.celltype.map(GRP)
E = pd.read_csv(f"{K}/burden_de/data/events.csv.gz", usecols=["library", "ID", "chrom_name", "type", "scope"])
T2 = oe_table(ac, E, "Kidney atlas (202 libraries)")
pd.concat([T1, T2]).to_csv(f"{O}/oe_group_chrom.csv", index=False)
# (c) RNA dosage, atlas 202 multiome, whole-chromosome calls
rna = pd.read_csv(f"{K}/data/rna_chrom_umis.csv.gz"); rna["ID"] = rna.barcode.str.replace("-", ".", regex=False); rna["lib2"] = rna.library.astype(str)
ac["lib2"] = ac.library.str.replace("_single-nuc_expression_matrix", "", regex=False)
R = ac[["lib2", "library", "ID", "celltype"]].merge(rna[["lib2", "ID", "total"] + CH], on=["lib2", "ID"]).melt(id_vars=["lib2", "library", "ID", "celltype", "total"], value_vars=CH, var_name="chrom_name", value_name="umi")
W1 = E[E.scope == "whole"].drop_duplicates(["library", "ID", "chrom_name"])[["library", "ID", "chrom_name", "type"]]
R = R.merge(W1, on=["library", "ID", "chrom_name"], how="left"); anyc = set(zip(E.library, E.ID)); R["neutral"] = [(a, b) not in anyc for a, b in zip(R.library, R.ID)]
ref = R[R.neutral].groupby(["lib2", "celltype", "chrom_name"]).agg(u=("umi", "sum"), t=("total", "sum"), n=("ID", "size")); ref = ref[ref.n >= 20]
R = R.join((ref.u / ref.t).rename("sh"), on=["lib2", "celltype", "chrom_name"]); R["lo"] = np.log2((R.umi + .5) / (R.total * R.sh + .5))
X = R[R.type.notna() & R.lo.notna()]
pc = X.groupby(["chrom_name", "type"]).lo.agg(n="size", mean="mean", median="median").reset_index()
pc["p"] = [wilcoxon(X[(X.chrom_name == c) & (X.type == t)].lo).pvalue for c, t in zip(pc.chrom_name, pc.type)]; pc["padj"] = multipletests(pc.p, method="fdr_bh")[1]
pc.to_csv(f"{O}/dosage_by_chrom.csv", index=False)
pct = X.groupby(["celltype", "type"]).lo.agg(n="size", median="median", mean="mean").reset_index(); pct.to_csv(f"{O}/dosage_by_celltype.csv", index=False)
print(pc.groupby("type")[["mean", "median"]].median().round(3)); print(pct.round(2).to_string(index=False))
