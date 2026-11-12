# Are the CNA calls in a given celltype (default FIB) real? Locked working set (model1_gc_untrim_chromdisp, padj < 1e-3),
# autosomes, ADER24 without chr10/12. Four checks per study x celltype:
#  A. RNA dosage on the called chromosome: pooled over library x chrom, observed RNA UMI on the called chromosome in called
#     cells vs expected from neutral cells of the same library x celltype (v1_gex chrom_dosage_pseudobulk_lib_celltype.csv,
#     same model and threshold). log2 O/E; ~-1 = full single-copy loss, ~+0.58 = full single-copy gain. Library bootstrap CI.
#  B. Shuffled-bin null (model1_null1Mb_gc_untrim_chromdisp): call rate per celltype where every call is false.
#  C. Noise vs the model: Pearson residuals (obs - exp) / sqrt(exp + exp^2 / phi) with phi from CHASM's dispersion fit,
#     which is pooled over all celltypes in the library. Robust SD > 1 (or more |z| > 3 than other celltypes) = the celltype
#     is noisier than the model assumes, so it would collect extra calls.
#  D. Called vs neutral cells of the celltype: RNA depth, doublet score, mito %, ATAC library size.
# Output: v1_working/tables/celltype_call_validation*.csv
import glob, os, sys, numpy as np, pandas as pd
CH = "/mnt/h/scratch/RAID25/chasm"; W = f"{CH}/cna_analysis/v1_working"; T = f"{W}/tables"
PB = f"{CH}/cna_analysis/v1_gex/results_gc_chromdisp_untrim/padj0.001"
AUTO = [f"chr{i}" for i in range(1, 21)]
def ok_chrom(study, c): return c in AUTO and not (study == "ADER24" and c in ("chr10", "chr12"))
rng = np.random.default_rng(1)

# ---- A. RNA dosage ----
pb = pd.concat([pd.read_csv(f"{PB}/{s}/chrom_dosage_pseudobulk_lib_celltype.csv") for s in ("ADER24", "RAID25")])
pb = pb[[ok_chrom(s, c) for s, c in zip(pb.study, pb.chrom)] & (pb.n_neutral >= 10)]
pb["ref"] = pb.umi_neutral / pb.total_neutral
rows = []
def oe(d, st):
    o, e = d[f"umi_{st}"].sum(), (d[f"total_{st}"] * d.ref).sum(); return np.log2(o / e) if o > 0 and e > 0 else np.nan
for (s, ct), g in pb.groupby(["study", "celltype"]):
    for st in ("loss", "gain"):
        gg = g[g[f"n_{st}"] > 0]
        if gg[f"n_{st}"].sum() < 10: continue
        libs = gg.library.unique(); bs = []
        for _ in range(500):
            pick = rng.choice(libs, len(libs)); bs.append(oe(pd.concat([gg[gg.library == l] for l in pick]), st))
        rows.append(dict(study=s, celltype=ct, state=st, n_called_cell_chroms=int(gg[f"n_{st}"].sum()), n_libraries=len(libs),
                         log2_oe=oe(gg, st), ci_lo=np.nanpercentile(bs, 2.5), ci_hi=np.nanpercentile(bs, 97.5)))
A = pd.DataFrame(rows)
allct = [dict(study=s, celltype="ALL", state=st, n_called_cell_chroms=int(g[f"n_{st}"].sum()), n_libraries=g.library.nunique(), log2_oe=oe(g[g[f"n_{st}"] > 0], st))
         for s, g in pb.groupby("study") for st in ("loss", "gain")]
A = pd.concat([A, pd.DataFrame(allct)], ignore_index=True)
A.round(3).to_csv(f"{T}/celltype_call_validation_rna.csv", index=False)
# per chromosome for the focus celltype
FOC = sys.argv[1] if len(sys.argv) > 1 else "FIB"
pc = [dict(study=s, chrom=c, state=st, n_called=int(g[f"n_{st}"].sum()), log2_oe=oe(g[g[f"n_{st}"] > 0], st))
      for (s, c), g in pb[pb.celltype == FOC].groupby(["study", "chrom"]) for st in ("loss", "gain") if g[f"n_{st}"].sum() >= 5]
pd.DataFrame(pc).round(3).to_csv(f"{T}/celltype_call_validation_rna_{FOC}_by_chrom.csv", index=False)

# ---- B + C. null call rates and residual noise per celltype ----
def load(model):
    out = []
    for f in sorted(glob.glob(f"{CH}/{model}/*/chasm_all_mode.csv")):
        lib = f.split("/")[-2]; s = lib[:6]
        d = pd.read_csv(f, usecols=["celltype", "chrom", "barcode", "read_depth", "expected_depth", "phi", "p_val_adjust", "gamma_ci"])
        d["chrom"] = d.chrom.str.replace("_depth", ""); d = d[[ok_chrom(s, c) for c in d.chrom]]
        d["study"] = s; d["library"] = lib; out.append(d)
    return pd.concat(out, ignore_index=True)
real, null = load("model1_gc_untrim_chromdisp"), load("model1_null1Mb_gc_untrim_chromdisp")
def stats(d, tag):
    v = d.expected_depth + d.expected_depth ** 2 / d.phi.where(d.phi > 0, np.inf)
    d = d.assign(z=(d.read_depth - d.expected_depth) / np.sqrt(v), call=d.p_val_adjust < 1e-3)
    f = lambda g: pd.Series({f"{tag}_n_tests": len(g), f"{tag}_pct_called": 100 * g.call.mean(),
                             f"{tag}_robust_sd_z": 1.4826 * np.median(np.abs(g.z - g.z.median())), f"{tag}_pct_abs_z_gt3": 100 * (g.z.abs() > 3).mean()})
    a = d.groupby(["study", "celltype"]).apply(f).reset_index()
    b = d.groupby("study").apply(f).reset_index().assign(celltype="ALL")
    return pd.concat([a, b], ignore_index=True)
BC = stats(real, "real").merge(stats(null, "null"), on=["study", "celltype"])
for s in ("ADER24", "RAID25"):
    m = BC.study == s; base = BC[m & (BC.celltype == "ALL")].iloc[0]
    for c in ("real_pct_called", "null_pct_called", "real_robust_sd_z", "real_pct_abs_z_gt3"):
        BC.loc[m, c + "_vs_all"] = BC.loc[m, c] / base[c]
BC.round(4).to_csv(f"{T}/celltype_call_validation_noise.csv", index=False)

# ---- D. QC of called vs neutral cells in the focus celltype ----
cs = pd.read_csv(f"{W}/cell_states.csv.gz").query("chrom_set == 'autosomes' and handling == 'reliable'")
wc = pd.read_csv(f"{W}/working_calls.csv.gz", usecols=["library", "bc", "rna_bc"]).drop_duplicates()
md = pd.read_csv(f"{CH}/cna_analysis/v1_gex/extract/meta.csv", usecols=["barcode", "library_id", "nCount_RNA", "nFeature_RNA", "percent.mt", "scDblFinder.score"])
md["library"] = md.library_id.str.replace(r"-2[A-Z0-9]+$", "", regex=True); md["rna_bc"] = md.barcode.str.split("-").str[0]
lib = pd.concat([pd.read_csv(f, usecols=["barcode", "lib_size"]).drop_duplicates().assign(library=f.split("/")[-2])
                 for f in glob.glob(f"{CH}/model1_gc_untrim_chromdisp/*/chasm_all_mode.csv")])
lib["bc"] = lib.barcode.str.replace("-1$", "", regex=True)
q = cs.merge(wc, on=["library", "bc"]).merge(md, on=["library", "rna_bc"]).merge(lib[["library", "bc", "lib_size"]], on=["library", "bc"])
q["called"] = q.cna_state != "neutral"
D = q.groupby(["study", "celltype", "called"])[["nCount_RNA", "nFeature_RNA", "percent.mt", "scDblFinder.score", "lib_size"]].median().reset_index()
D.round(3).to_csv(f"{T}/celltype_call_validation_qc.csv", index=False)

pd.set_option("display.width", 250)
print("A. RNA log2 O/E on called chromosome\n", A[A.celltype.isin([FOC, "ALL"])].round(3).to_string(index=False))
print("\nA'. all celltypes, loss\n", A[A.state == "loss"].sort_values(["study", "log2_oe"]).round(2).to_string(index=False))
print("\nB/C. noise\n", BC[["study", "celltype", "real_pct_called", "null_pct_called", "real_robust_sd_z", "real_pct_abs_z_gt3", "real_pct_called_vs_all", "null_pct_called_vs_all", "real_robust_sd_z_vs_all"]].sort_values(["study", "real_pct_called"], ascending=[True, False]).round(3).to_string(index=False))
print("\nD. QC", FOC, "\n", D[D.celltype == FOC].to_string(index=False))
print("\nFIB by chrom\n", pd.DataFrame(pc).round(2).to_string(index=False))
