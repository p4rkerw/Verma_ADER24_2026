# Fragment-distribution data for the explorer's "Fragment distributions" tab (2026-10-26; same design as the kidney_atlas_99 explorer).
# Value per cell x chromosome = 2 x CHASM gamma_ci (observed / expected chromosome depth; expected = the cell's library size x the
# chromosome share of the same celltype in the same library, GC corrected), from the locked call set model1_gc_untrim_chromdisp,
# centred per library x celltype x chromosome (cn = 2 gamma - median + 2; library-wide median for groups < 20 cells) so a neutral
# chromosome sits at 2. Linear read ratio (not squared): one-copy loss ~ 1, gain ~ 3. Classes from v1_working/working_calls.csv
# (state neutral / loss / gain; whole-chromosome calls); null = the matched shuffled-bin run model1_null1Mb_gc_untrim_chromdisp
# (same cells, bins shuffled into pseudo-chromosomes), celltypes from the working-call barcodes. chrY excluded.
# Histograms: [0, 8), 0.05 bins (outside values in the edge bins), per study x celltype (and ALL) x chromosome x class.
# Output: data_ws/ws_ratio_hist.csv (study, celltype, chrom, cls, n, counts = ';'-joined bin counts) and ws_ratio_hist_edges.csv
import glob, os, numpy as np, pandas as pd
C = "/mnt/h/scratch/RAID25/chasm"; O = f"{C}/explorer/data_ws"
EDGES = np.arange(0, 8.0001, 0.05); CHR = [f"chr{i}" for i in range(1, 21)] + ["chrX"]
wc = pd.read_csv(f"{C}/cna_analysis/v1_working/working_calls.csv.gz", usecols=["study", "library", "bc", "celltype", "chrom", "gamma_ci", "state"])
wc = wc[wc.chrom.isin(CHR)]
SFX = "__nochaos" if os.environ.get("CHAOS", "include") == "exclude" else ""   # exclude flagged chaotic / partial cells (v1_working/chaotic_cells.csv)
if SFX:
    fl = pd.read_csv(f"{C}/cna_analysis/v1_working/chaotic_cells.csv")[["library", "bc"]].assign(_f=1)
    wc = wc.merge(fl, on=["library", "bc"], how="left"); wc = wc[wc._f.isna()].drop(columns="_f")
def centre(d):
    d = d.copy(); d["v"] = 2 * d.gamma_ci
    ml = d.groupby("chrom").v.transform("median"); mc = d.groupby(["celltype", "chrom"]).v.transform("median"); nc = d.groupby(["celltype", "chrom"]).v.transform("size")
    d["cn"] = d.v - np.where(nc >= 20, mc, ml) + 2; return d
H = {}
def add(study, ct, ch, cls, v):
    h = np.histogram(np.clip(v, 0, 7.9999), EDGES)[0]
    for a in (ct, "ALL"):
        k = (study, a, ch, cls); H[k] = H.get(k, 0) + h
for lib, d in wc.groupby("library"):
    st = d.study.iloc[0]; d = centre(d)
    for (ct, ch, cls), g in d.groupby(["celltype", "chrom", "state"]): add(st, ct, ch, cls, g.cn.values)
    f = f"{C}/model1_null1Mb_gc_untrim_chromdisp/{lib}/chasm_all_mode.csv"
    if os.path.exists(f):
        n = pd.read_csv(f, usecols=["chrom", "barcode", "gamma_ci"]); n["chrom"] = n.chrom.str.replace("_depth", "", regex=False); n["bc"] = n.barcode.str.replace(r"-\d+$", "", regex=True)
        n = n[n.chrom.isin(CHR)].merge(d[["bc", "celltype"]].drop_duplicates(), on="bc"); n = centre(n)
        for (ct, ch), g in n.groupby(["celltype", "chrom"]): add(st, ct, ch, "null", g.cn.values)
    print(lib, len(d), flush=True)
rows = [dict(study=k[0], celltype=k[1], chrom=k[2], cls=k[3], n=int(h.sum()), counts=";".join(map(str, h.astype(int)))) for k, h in H.items()]
pd.DataFrame(rows).sort_values(["study", "celltype", "chrom", "cls"]).to_csv(f"{O}/ws_ratio_hist{SFX}.csv", index=False)
pd.DataFrame({"edge": np.round(EDGES, 3)}).to_csv(f"{O}/ws_ratio_hist_edges.csv", index=False)
R = pd.DataFrame(rows); print(R[R.celltype == "ALL"].groupby(["study", "cls"]).n.sum())
