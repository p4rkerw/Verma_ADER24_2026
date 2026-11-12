"""Explorer datasets for the rat chrY tab (2026-10-27) -> chasm/explorer/data_ws/ws_chry_*.csv.
Also computes the chrY-vs-chromosome coupling table: per male library, nuclei with >= 20 chrY reads, log2 of each chromosome's share vs the
library x celltype median share; correlation of chrY with every other chromosome, raw (model1_raw_untrim_chromdisp) and GC-corrected
(model1_gc_untrim_chromdisp) counts; median over libraries per study, with the chromosome's GC% (bin_qc/results/gc_by_chrom.csv; chrY 38.9% from
gc_model/gc_per_bin_exact.csv) -> chrY_rat/chrY_coupling.csv. Also: correlation of the chrY ratio with each cell's GC slope (gc_model cell fits)."""
import glob, numpy as np, pandas as pd
C = "/mnt/h/scratch/RAID25/chasm"; O = f"{C}/chrY_rat"; E = f"{C}/explorer/data_ws"
def key(d, cols): d = d.copy(); d["key"] = d[cols].astype(str).agg("|".join, axis=1); return d
gcc = pd.read_csv(f"{C}/bin_qc/results/gc_by_chrom.csv").set_index("chrom")["GC%"]
lib = pd.read_csv(f"{C}/explorer/data/libraries.csv")[["library", "sex"]]
wc = pd.read_csv(f"{C}/cna_analysis/v1_working/working_calls.csv.gz", usecols=["library", "bc", "celltype"]).drop_duplicates(["library", "bc"])
rows, gs = [], []
for run, folder in [("raw", "model1_raw_untrim_chromdisp"), ("GC corrected", "model1_gc_untrim_chromdisp")]:
    for l in lib[lib.sex == "M"].library:
        d = pd.read_csv(f"{C}/{folder}/{l}/chasm_all_mode.csv", usecols=["chrom", "barcode", "read_depth"])
        w = d.pivot_table(index="barcode", columns="chrom", values="read_depth", aggfunc="sum").fillna(0); w.columns = [c.replace("_depth", "") for c in w.columns]
        w["bc"] = w.index.str.split("-").str[0]; w = w.merge(wc[wc.library == l][["bc", "celltype"]], on="bc")
        ch = [c for c in w.columns if c.startswith("chr")]; T = w[ch].sum(1); w = w[w.chrY >= 20]
        sh = w[ch].div(T[w.index], axis=0); lr = np.log2(sh / sh.groupby(w.celltype).transform("median")).replace([np.inf, -np.inf], np.nan)
        for c in ch:
            if c != "chrY": rows.append(dict(run=run, study=l[:6], library=l, chrom=c, r=lr.chrY.corr(lr[c])))
        g = pd.read_csv(f"{C}/gc_model/results/cell_gc_fit/{l}.csv.gz"); g["bc"] = g.barcode.str.split("-").str[0]
        s = w[["bc"]].merge(g[["bc", "gc_slope_raw"]], on="bc", how="left")
        gs.append(dict(run=run, study=l[:6], library=l, r_chrY_gcslope=pd.Series(lr.chrY.values).corr(pd.Series(s.gc_slope_raw.values)), r_chrX_gcslope=pd.Series(lr.chrX.values).corr(pd.Series(s.gc_slope_raw.values))))
CP = pd.DataFrame(rows).groupby(["run", "study", "chrom"]).r.median().reset_index(); CP["gc_pct"] = CP.chrom.map(gcc); CP = CP.round(4)
CP.to_csv(f"{O}/chrY_coupling.csv", index=False); key(CP, ["run", "study", "chrom"]).to_csv(f"{E}/ws_chry_coupling.csv", index=False)
GS = pd.DataFrame(gs).groupby(["run", "study"])[["r_chrY_gcslope", "r_chrX_gcslope"]].median().reset_index().round(3); GS.to_csv(f"{O}/chrY_gcslope.csv", index=False); key(GS, ["run", "study"]).to_csv(f"{E}/ws_chry_gcslope.csv", index=False)
print(CP[CP.chrom == "chrX"].to_string(index=False)); print(GS.to_string(index=False))
PC = pd.read_csv(f"{O}/prevalence_celltype.csv").round(3); key(PC, ["study", "celltype"]).to_csv(f"{E}/ws_chry_celltype.csv", index=False)
PL = pd.read_csv(f"{O}/prevalence_library.csv").round(3); key(PL, ["library"]).to_csv(f"{E}/ws_chry_library.csv", index=False)
RC = pd.read_csv(f"{O}/rna_by_call.csv").round(3); key(RC, ["study", "call"]).to_csv(f"{E}/ws_chry_rna_call.csv", index=False)
RD = pd.read_csv(f"{O}/rna_by_dna_ratio.csv").round(3); RD["bin"] = RD["bin"].astype(str); key(RD, ["study", "bin"]).to_csv(f"{E}/ws_chry_rna_ratio.csv", index=False)
RE = pd.read_csv(f"{O}/recovery.csv").round(3); key(RE, ["study", "injected", "injected_pct"]).to_csv(f"{E}/ws_chry_recovery.csv", index=False)
DP = pd.read_csv(f"{O}/depth.csv").round(3); key(DP, ["study", "depth_bin"]).to_csv(f"{E}/ws_chry_depth.csv", index=False)
print("done")
