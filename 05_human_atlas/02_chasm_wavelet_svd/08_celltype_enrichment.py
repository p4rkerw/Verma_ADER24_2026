"""Depth-adjusted cell type x chromosome enrichment of wavelet CNA calls (kidney_atlas_99; same design as the rat locked-set
heatmap in chasm/cna_analysis/v1_working/scripts/build_working_set.py).
Calls per cell x chromosome (autosomes + chrX), using the RNA-supported classes (WAVELET_RESULTS.md):
  loss = whole-chromosome segment dev <= -1 with z <= -3, OR a sub-chromosomal segment >= 20 bins (20 Mb) with dev <= -1
  gain = whole-chromosome segment dev >= 1 with z >= 3,  OR a sub-chromosomal segment >= 50 bins with dev >= 1.5
  (dev = cn_state_raw - library median over autosomal segments)
Expected: each cell's call probability = call rate of its library x chromosome x depth decile (cell total 1 Mb counts,
deciles within library); summed over the cells of a cell type. O/E pooled over libraries with >= 20 cells of that cell type.
Outputs: calibration/celltype_chrom_enrichment.csv, calibration/celltype_enrichment_overall.csv,
figures/celltype_chrom_enrichment_heatmap.png/.svg"""
import glob, gzip, os, sys, numpy as np, pandas as pd, scipy.io as sio, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, "/mnt/h/scratch/kidney_atlas_202/scripts"); from style import DIV, INK, INK2
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"; os.makedirs(f"{W}/figures", exist_ok=True)
# 2026-10-23 parameters (defaults = original rrpca run): RES results dir, TW whole-chrom |dev|, TSL / TSG sub-chrom loss / gain
# |dev|, TEST whole-chromosome test (z, nb, both), SUF output suffix
RES = os.environ.get("RES", "results"); TW = float(os.environ.get("TW", 1)); TSL = float(os.environ.get("TSL", 1)); TSG = float(os.environ.get("TSG", 1.5))
TEST = os.environ.get("TEST", "z"); SUF = os.environ.get("SUF", "")
CHAOS = os.environ.get("CHAOS", "include")   # "exclude": drop flagged chaotic / partial nuclei (burden_de/data/chaotic_nuclei.csv)
FLAG = set(map(tuple, pd.read_csv("/mnt/h/scratch/kidney_atlas_202/burden_de/data/chaotic_nuclei.csv")[["library", "ID"]].values)) if CHAOS == "exclude" else set()
TWL = float(os.environ.get("TWL", TW)); TWG = float(os.environ.get("TWG", TW))   # separate whole-chrom loss / gain |dev|
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]; MIN = 20
rows = []
for f in sorted(glob.glob(f"{W}/bins_raw/*.mtx.gz")):
    lib = os.path.basename(f)[:-7]
    with gzip.open(f, "rb") as h: depth = np.asarray(sio.mmread(h).sum(0)).ravel()
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    cells = pd.DataFrame({"ID": [b.replace("-", ".") for b in bc], "celltype": ct, "depth": depth})
    cells["dbin"] = pd.qcut(cells.depth.rank(method="first"), 10, labels=False)
    d = pd.read_csv(f"{W}/{RES}/{lib}_real_cn.csv.gz", usecols=["ID", "chrom_name", "cn_state_raw", "n_bins", "indicator"])
    d["dev"] = d.cn_state_raw - d.loc[d.chrom_name != "chrX", "cn_state_raw"].median()
    z = pd.read_csv(f"{W}/ztest/{lib}_real_z.csv.gz", usecols=["ID", "chrom_name", "z"]); d = d.merge(z, on=["ID", "chrom_name"], how="left")
    whole = d.indicator == "single_segment"
    if TEST != "z":
        nb = pd.read_csv(f"{W}/nb_cells/{lib}_real_nb.csv.gz", usecols=["ID", "chrom_name", "padj_nb", "gamma"]); d = d.merge(nb, on=["ID", "chrom_name"], how="left")
    tl = {"z": d.z <= -3, "nb": (d.padj_nb < 1e-2) & (d.gamma < 1)} if TEST != "z" else {"z": d.z <= -3}
    tg = {"z": d.z >= 3, "nb": (d.padj_nb < 1e-2) & (d.gamma > 1)} if TEST != "z" else {"z": d.z >= 3}
    tl = tl["z"] & tl["nb"] if TEST == "both" else tl[TEST]; tg = tg["z"] & tg["nb"] if TEST == "both" else tg[TEST]
    d["loss"] = (whole & (d.dev <= -TWL) & tl) | (~whole & (d.n_bins >= 20) & (d.dev <= -TSL))
    d["gain"] = (whole & (d.dev >= TWG) & tg) | (~whole & (d.n_bins >= 50) & (d.dev >= TSG))
    a = d.groupby(["ID", "chrom_name"])[["loss", "gain"]].any().reset_index()
    full = pd.MultiIndex.from_product([cells.ID, CH], names=["ID", "chrom_name"]).to_frame(index=False)
    a = full.merge(a, on=["ID", "chrom_name"], how="left").fillna(False).merge(cells, on="ID")
    a["library"] = lib
    if FLAG: a = a[[(lib, i) not in FLAG for i in a.ID]]
    rows.append(a); print(lib, len(cells), flush=True)
A = pd.concat(rows, ignore_index=True); A[["loss", "gain"]] = A[["loss", "gain"]].astype(bool); A["any"] = A.loss | A.gain
ncell = A.drop_duplicates(["library", "ID"]).groupby(["library", "celltype"]).size(); keep = ncell[ncell >= MIN].index
out = []
for o in ["loss", "gain", "any"]:
    A["p"] = A.groupby(["library", "chrom_name", "dbin"])[o].transform("mean")
    g = A.groupby(["library", "celltype", "chrom_name"]).agg(obs=(o, "sum"), exp=("p", "sum")).reset_index()
    g = g[g.set_index(["library", "celltype"]).index.isin(keep)]
    s = g.groupby(["celltype", "chrom_name"]).agg(obs=("obs", "sum"), exp=("exp", "sum"), n_libs=("library", "nunique")).reset_index()
    s["OE"] = s.obs / s.exp; s.insert(0, "outcome", o); out.append(s)
E = pd.concat(out); E.to_csv(f"{W}/calibration/celltype_chrom_enrichment{SUF}.csv", index=False)
ov = E.groupby(["outcome", "celltype"])[["obs", "exp"]].sum(); ov["OE"] = ov.obs / ov.exp
ov = ov.reset_index().pivot(index="celltype", columns="outcome", values="OE"); ov.to_csv(f"{W}/calibration/celltype_enrichment_overall{SUF}.csv")
order = ov.sort_values("loss", ascending=False).index.tolist()
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none"})
fig = plt.figure(figsize=(12.5, 5.2))
for k, o in enumerate(["loss", "gain"]):
    ax = fig.add_axes([0.07 + k * 0.45, 0.14, 0.33, 0.74])
    m = E[E.outcome == o].pivot(index="celltype", columns="chrom_name", values="OE").reindex(index=order, columns=CH)
    L = np.log2(m.clip(lower=0.25)).clip(-2, 2)
    im = ax.imshow(L.values, cmap=DIV, vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(len(CH)), [c.replace("chr", "") for c in CH], fontsize=6); ax.set_yticks(range(len(order)), order if k == 0 else [])
    ax.tick_params(length=0); [s_.set_visible(False) for s_ in ax.spines.values()]
    ax.set_xlabel("chromosome"); ax.set_title({"loss": "Losses", "gain": "Gains"}[o], loc="left", fontsize=8.5)
    axo = fig.add_axes([0.07 + k * 0.45 + 0.335, 0.14, 0.02, 0.74])
    v = np.log2(ov.loc[order, o].values).clip(-2, 2)
    axo.imshow(v[:, None], cmap=DIV, vmin=-2, vmax=2, aspect="auto"); axo.set_xticks([0], ["all"], fontsize=6); axo.set_yticks([])
    for i, val in enumerate(ov.loc[order, o].values): axo.text(0, i, f"{val:.2f}", ha="center", va="center", fontsize=5.2, color=INK)
    [s_.set_visible(False) for s_ in axo.spines.values()]
cax = fig.add_axes([0.94, 0.3, 0.012, 0.4]); cb = fig.colorbar(im, cax=cax); cb.set_label("log2 observed / expected"); cb.outline.set_linewidth(0.4)
fig.suptitle("kidney_atlas_99 (99 libraries, 449,576 cells): somatic CNA enrichment by cell type and chromosome, wavelet calls\n"
             "expected from the same library x chromosome x depth decile; losses = whole-chromosome (z-tested) or ≥ 20 Mb; gains = whole-chromosome (z-tested) or ≥ 50 Mb (dev ≥ 1.5); 'all' = pooled over chromosomes",
             x=0.01, ha="left", fontsize=8)
for e in ("png", "svg"): fig.savefig(f"{W}/figures/celltype_chrom_enrichment_heatmap{SUF}.{e}", dpi=300, bbox_inches="tight")
pd.set_option("display.width", 200); print(ov.sort_values("loss", ascending=False).round(2).to_string())
