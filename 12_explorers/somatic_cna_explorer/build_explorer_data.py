# Assemble the tidy tables behind the somatic CNA explorer (chasm/explorer/data/*.csv).
# Models (CHASM v1; celltype = Seurat step2_anno_40 annotation for every summary):
#   trimmed_original      model1_NB_anno40              (3% tail-trimmed dispersion; superseded)
#   uncorrected           model1_calib_real_untrim      (untrimmed dispersion)
#   uncorrected_no10_12   model1_calib_real_untrim_no10_12 (chr10/12 reads removed from library size)
#   gc                    model1_gc_untrim              (per-cell LOCO GC-LOESS corrected bins)
#   gc_chromdisp          model1_gc_untrim_chromdisp    (GC corrected + per-chromosome dispersion)
#   uncorrected_chromdisp model1_raw_untrim_chromdisp   (per-chromosome dispersion only)
#   v2 / v3               model_v2_loco / model_v3_nb    (LOCO factor model / NB model; states written by cna_analysis/v1_gex/cna_states_model_v{2,3}_*.csv.gz)
import pandas as pd, numpy as np, os, glob
from scipy.stats import mannwhitneyu, spearmanr
R = "/mnt/h/scratch/RAID25"; C = f"{R}/chasm"; V = f"{C}/cna_analysis/v1_gex"; OUT = f"{C}/explorer/data"
os.makedirs(OUT, exist_ok=True)
MODELS = {"trimmed_original": "model1_NB_anno40", "uncorrected": "model1_calib_real_untrim",
          "uncorrected_no10_12": "model1_calib_real_untrim_no10_12", "gc": "model1_gc_untrim",
          "gc_chromdisp": "model1_gc_untrim_chromdisp", "uncorrected_chromdisp": "model1_raw_untrim_chromdisp",
          "v2": "model_v2_loco", "v3": "model_v3_nb"}   # 2026-10-27: v2 LOCO factor / v3 NB (gamma_ci = read ratio / 2, p_val_adjust = model padj)
THR = [0.05, 1e-3, 1e-6]
CHR = [f"chr{i}" for i in range(1, 21)] + ["chrX"]

# ---- libraries ----
sex = pd.read_csv(f"{C}/model1_calibration/results/library_sex_from_chrY.csv").rename(columns={"f": "sex"})
md = pd.read_csv(f"{V}/extract/meta.csv", usecols=["barcode", "library_id", "celltype", "is_adenine", "is_vehicle", "is_din1"])
md["library"] = md.library_id.str.replace(r"-2[A-Z0-9]+$", "", regex=True); md["bc"] = md.barcode.str.split("-").str[0]
lib = md.groupby("library").agg(is_adenine=("is_adenine", "max"), is_vehicle=("is_vehicle", "max"), is_din1=("is_din1", "max"), n_cells_rna=("bc", "size")).reset_index()
lib = lib.merge(sex, on="library")
lib["study"] = lib.library.str[:6]; lib["assay"] = np.where(lib.study == "ADER24", "DEFND-seq", "10x Multiome")
lib["diet"] = np.where(lib.is_adenine, "adenine", "control")
lib["treatment"] = np.select([lib.is_vehicle == 1, lib.is_din1 == 1], ["vehicle", "DCLK1-IN-1"], "none")
lib["rat"] = lib.library.str.split("-").str[1]
lib = lib[["library", "study", "assay", "rat", "sex", "diet", "treatment", "n_cells_rna"]]
lib.to_csv(f"{OUT}/libraries.csv", index=False)

# ---- per-cell states for every model -> prevalence by library x Seurat celltype x chrom ----
conv = pd.read_csv(f"{R}/barcode_conversion_10Xmultiome.csv"); a2g = dict(zip(conv.ATAC_bc, conv.GEX_bc))
ct_map = md.set_index(["library", "bc"]).celltype
prev, anycna = [], []
for m, folder in MODELS.items():
    f = f"{V}/cna_states_{folder}.csv.gz"
    d = pd.read_csv(f, usecols=["chrom", "gamma_ci", "p_val_adjust", "library", "bc"])
    d = d[d.chrom.isin(CHR)]
    d["rna_bc"] = np.where(d.library.str.startswith("ADER24"), d.bc.map(a2g), d.bc)
    d["celltype"] = ct_map.reindex(pd.MultiIndex.from_arrays([d.library, d.rna_bc])).values
    d = d[d.celltype.notna()]
    for t in THR:
        call = d.p_val_adjust < t
        d["gain"] = call & (d.gamma_ci > 1); d["loss"] = call & (d.gamma_ci < 1)
        g = d.groupby(["library", "celltype", "chrom"]).agg(n=("gain", "size"), gain=("gain", "sum"), loss=("loss", "sum")).reset_index()
        g["model"] = m; g["padj"] = t; prev.append(g)
        # per-cell "any autosomal CNA", with and without chr10/12 (chrX excluded: sex-dependent copy number)
        auto = d[d.chrom != "chrX"]
        for lab, sub in [("all_autosomes", auto), ("excl_chr10_12", auto[~auto.chrom.isin(["chr10", "chr12"])])]:
            c = sub.assign(any=sub.gain | sub.loss).groupby(["library", "celltype", "bc"])["any"].max().reset_index()
            h = c.groupby(["library", "celltype"]).agg(n_cells=("any", "size"), n_any=("any", "sum")).reset_index()
            h["model"] = m; h["padj"] = t; h["chrom_set"] = lab; anycna.append(h)
    print("states", m, len(d))
prev = pd.concat(prev); anycna = pd.concat(anycna)
LM = lib.set_index("library")
def pct(df, a, b): df[f"pct_{a}"] = 100 * df[a] / df[b]; return df
# chromosome level, by study and diet ("all" = both diets)
pv = prev.join(LM[["study", "diet", "sex"]], on="library")
pc = pd.concat([pv.groupby(["model", "padj", "study", "chrom"])[["n", "gain", "loss"]].sum().reset_index().assign(diet="all"),
                pv.groupby(["model", "padj", "study", "diet", "chrom"])[["n", "gain", "loss"]].sum().reset_index()])
pc = pct(pct(pc, "gain", "n"), "loss", "n"); pc["key"] = pc.model + "|" + pc.padj.astype(str) + "|" + pc.study + "|" + pc.diet + "|" + pc.chrom
pc.to_csv(f"{OUT}/prev_chrom.csv", index=False)
# celltype x chromosome, by study
pt = pv.groupby(["model", "padj", "study", "celltype", "chrom"])[["n", "gain", "loss"]].sum().reset_index()
pct(pct(pt, "gain", "n"), "loss", "n").to_csv(f"{OUT}/prev_celltype.csv", index=False)
# library x chromosome
pl = prev.groupby(["model", "padj", "library", "chrom"])[["n", "gain", "loss"]].sum().reset_index()
pct(pct(pl, "gain", "n"), "loss", "n").to_csv(f"{OUT}/prev_library.csv", index=False)
# any autosomal CNA: per library, and headline per study (and diet)
al = anycna.groupby(["model", "padj", "chrom_set", "library"])[["n_cells", "n_any"]].sum().reset_index()
pct(al, "n_any", "n_cells").rename(columns={"pct_n_any": "pct_any"}).to_csv(f"{OUT}/any_cna_library.csv", index=False)
ah = anycna.join(LM[["study", "diet"]], on="library")
ah = pd.concat([ah.groupby(["model", "padj", "chrom_set", "study"])[["n_cells", "n_any"]].sum().reset_index().assign(diet="all"),
                ah.groupby(["model", "padj", "chrom_set", "study", "diet"])[["n_cells", "n_any"]].sum().reset_index()])
ah = pct(ah, "n_any", "n_cells").rename(columns={"pct_n_any": "pct_any"})
ah["key"] = ah.model + "|" + ah.padj.astype(str) + "|" + ah.chrom_set + "|" + ah.study + "|" + ah.diet
ah.to_csv(f"{OUT}/any_cna_summary.csv", index=False)

# ---- group tests (library level): diet within ADER24 (sexes pooled and per sex), sex within ADER24, assay (adenine rats),
#      RAID25 treatment. Metric: % cells with call per library (chrom-level and any-autosomal).
L = lib.set_index("library")
def lib_rates(df, val, n):
    r = df.groupby(["model", "padj", "library"])[[val, n]].sum().reset_index(); r["pct"] = 100 * r[val] / r[n]; return r.join(L, on="library")
tests = []
def run_tests(r, measure, chrom):
    for (m, t), x in r.groupby(["model", "padj"]):
        comps = [("diet (ADER24, F+M)", x[x.study == "ADER24"], "diet", "control", "adenine"),
                 ("diet (ADER24, F)", x[(x.study == "ADER24") & (x.sex == "F")], "diet", "control", "adenine"),
                 ("diet (ADER24, M)", x[(x.study == "ADER24") & (x.sex == "M")], "diet", "control", "adenine"),
                 ("sex (ADER24, all diets)", x[x.study == "ADER24"], "sex", "F", "M"),
                 ("sex (ADER24 control)", x[(x.study == "ADER24") & (x.diet == "control")], "sex", "F", "M"),
                 ("assay (adenine male rats)", x[(x.diet == "adenine") & (x.sex == "M")], "assay", "DEFND-seq", "10x Multiome"),
                 ("treatment (RAID25)", x[x.study == "RAID25"], "treatment", "vehicle", "DCLK1-IN-1")]
        for name, y, col, g1, g2 in comps:
            a, b = y[y[col] == g1].pct, y[y[col] == g2].pct
            p = mannwhitneyu(a, b).pvalue if len(a) > 1 and len(b) > 1 else np.nan
            tests.append({"model": m, "padj": t, "measure": measure, "chrom": chrom, "comparison": name, "group1": g1, "group2": g2,
                          "n1": len(a), "n2": len(b), "median1": a.median(), "median2": b.median(), "diff": a.median() - b.median(), "p_mannwhitney": p})
for cs in ["all_autosomes", "excl_chr10_12"]:
    run_tests(lib_rates(anycna[anycna.chrom_set == cs], "n_any", "n_cells"), "any CNA", cs)
for ch in CHR:
    for s in ["gain", "loss"]:
        run_tests(lib_rates(prev[prev.chrom == ch], s, "n"), s, ch)
tests = pd.DataFrame(tests)
tests["p_adj_bh_within"] = np.nan
for k, g in tests.groupby(["model", "padj", "measure", "comparison"]):
    p = g.p_mannwhitney.values; ok = ~np.isnan(p)
    if ok.sum():
        o = np.argsort(p[ok]); q = p[ok][o] * ok.sum() / np.arange(1, ok.sum() + 1); q = np.minimum.accumulate(q[::-1])[::-1]
        adj = np.empty(ok.sum()); adj[o] = np.minimum(q, 1); v = np.full(len(p), np.nan); v[ok] = adj; tests.loc[g.index, "p_adj_bh_within"] = v
tests.to_csv(f"{OUT}/group_tests.csv", index=False)

# ---- RNA dose-response and genes (expression runs per model) ----
EXPR = {"trimmed_original": None, "uncorrected": ("results_untrim", "results_untrim_pooled/all_chroms"),
        "uncorrected_no10_12": (None, "results_untrim_pooled/no_chr10_12"),
        "gc": ("results_gc_untrim", "results_untrim_pooled/model1_gc_untrim"),
        "gc_chromdisp": ("results_gc_chromdisp_untrim", "results_untrim_pooled/model1_gc_untrim_chromdisp"),
        "v2": ("results_model_v2_loco", "results_untrim_pooled/model_v2_loco"), "v3": ("results_model_v3_nb", "results_untrim_pooled/model_v3_nb")}
def tag(t): return {0.05: "padj0.05", 1e-3: "padj0.001", 1e-6: "padj0.000001"}[t]
dose_ct, dose_pool, libstate, genes, cistrans, cellsum = [], [], [], [], [], []
for m, v in EXPR.items():
    if v is None: continue
    ct_dir, pool_dir = v
    for t in THR:
        if ct_dir and os.path.exists(f"{V}/{ct_dir}/{tag(t)}/dose_response_all_scopes.csv"):
            dose_ct.append(pd.read_csv(f"{V}/{ct_dir}/{tag(t)}/dose_response_all_scopes.csv").assign(model=m))
            for sc in ["RAID25", "ADER24", "joint"]:
                base = f"{V}/{ct_dir}/{tag(t)}/{sc}"
                if os.path.exists(f"{base}/gene_de_cna_vs_neutral_sig.csv"):
                    g = pd.read_csv(f"{base}/gene_de_cna_vs_neutral_sig.csv"); g = g[g.padj < 0.05]
                    genes.append(g.assign(model=m, padj_thr=t, scope=sc, analysis="library x celltype pseudobulk"))
                    cistrans.append(pd.read_csv(f"{base}/gene_de_cis_trans_summary.csv").assign(model=m, padj_thr=t, scope=sc, analysis="library x celltype pseudobulk"))
                if os.path.exists(f"{base}/chrom_dosage_cell_level_summary.csv"):
                    cellsum.append(pd.read_csv(f"{base}/chrom_dosage_cell_level_summary.csv").assign(model=m, padj_thr=t, scope=sc))
        if pool_dir and os.path.exists(f"{V}/{pool_dir}/{tag(t)}/pooled_dose_response_all_scopes.csv"):
            dose_pool.append(pd.read_csv(f"{V}/{pool_dir}/{tag(t)}/pooled_dose_response_all_scopes.csv").assign(model=m))
            for sc in ["RAID25", "ADER24", "joint"]:
                base = f"{V}/{pool_dir}/{tag(t)}/{sc}"
                if os.path.exists(f"{base}/pooled_library_chrom_state.csv"):
                    libstate.append(pd.read_csv(f"{base}/pooled_library_chrom_state.csv").assign(model=m, padj_thr=t, scope=sc))
                if os.path.exists(f"{base}/pooled_gene_de_all.csv.gz"):
                    g = pd.read_csv(f"{base}/pooled_gene_de_all.csv.gz"); g = g[g.padj < 0.05]
                    genes.append(g.assign(model=m, padj_thr=t, scope=sc, analysis="library-pooled, composition matched"))
                    cistrans.append(pd.read_csv(f"{base}/pooled_gene_de_cis_trans_summary.csv").assign(model=m, padj_thr=t, scope=sc, analysis="library-pooled, composition matched"))
pd.concat(dose_ct).to_csv(f"{OUT}/dose_celltype.csv", index=False)
pd.concat(dose_pool).to_csv(f"{OUT}/dose_pooled.csv", index=False)
ls_ = pd.concat(libstate); ls_ = ls_[ls_.scope != "joint"]; ls_.to_csv(f"{OUT}/library_chrom_rna.csv", index=False)
gcols = ["model", "analysis", "padj_thr", "scope", "cna_chrom", "cna_state", "gene", "gene_chrom", "cis", "log2FoldChange", "padj", "baseMean"]
pd.concat(genes)[gcols].to_csv(f"{OUT}/genes.csv", index=False)
pd.concat(cistrans).to_csv(f"{OUT}/cis_trans.csv", index=False)
pd.concat(cellsum).to_csv(f"{OUT}/cell_level_rna.csv", index=False)

# ---- calibration ----
old = pd.read_csv(f"{C}/model1_calibration/results/null_calibration.csv")
old = old[old.null.str.startswith("shuffled")].assign(study=lambda x: x.null.str[-6:])
old = pd.DataFrame({"model": old.run.map({"C_null_trim": "null5Mb_trimmed", "D_null_untrim": "null5Mb_uncorrected"}), "study": old.study,
                    "n_tests": old.n_tests, "obs_exp_p0.001": old["obs/exp p<0.001 (one-sided, exp=2a)"],
                    "pct_called_padj0.05": old["% called padj<0.05"], "pct_called_padj0.001": old["% called padj<0.001"], "pct_called_padj1e-06": old["% called padj<1e-06"]})
new = pd.read_csv(f"{C}/gc_model/results/null_calibration_gc.csv")
new = new[new.model != "null5Mb_uncorrected"]
pd.concat([old, new[old.columns]]).to_csv(f"{OUT}/null_calibration.csv", index=False)
pd.read_csv(f"{C}/gc_model/results/gc_slope_auc_by_model.csv").to_csv(f"{OUT}/gc_slope_auc.csv", index=False)

# ---- GC ----
pd.read_csv(f"{C}/bin_qc/results/gc_by_chrom.csv").assign(GC_pct=lambda x: x["GC%"]).drop(columns="GC%").to_csv(f"{OUT}/gc_by_chrom.csv", index=False)
b = pd.read_csv(f"{C}/gc_model/results/bin_metrics_1Mb_summary_exactgc.csv")
b[["study", "chrom", "start", "disp", "gc"]].to_csv(f"{OUT}/bin_dispersion_gc.csv", index=False)
pd.read_csv(f"{C}/gc_model/results/chrom_spread_raw_vs_gc.csv").to_csv(f"{OUT}/chrom_spread.csv", index=False)
sl = pd.concat([pd.read_csv(f).assign(library=os.path.basename(f).replace(".csv.gz", "")) for f in glob.glob(f"{C}/gc_model/results/cell_gc_fit/*.csv.gz")])
sl = sl[sl.celltype != ".library"]
sl.groupby("library").agg(median_abs_slope_raw=("gc_slope_raw", lambda x: x.abs().median()), median_abs_slope_corrected=("gc_slope_corrected", lambda x: x.abs().median()),
                          sd_slope_raw=("gc_slope_raw", "std"), n_cells=("barcode", "size")).reset_index().to_csv(f"{OUT}/gc_slope_by_library.csv", index=False)

for f in sorted(glob.glob(f"{OUT}/*.csv")): print(f"{os.path.getsize(f)/1e6:7.2f} MB  {os.path.basename(f)}")

# ---- unique row keys for tables in the page ----
KEYS = {"group_tests": ("id", ["model", "padj", "measure", "chrom", "comparison"]), "dose_pooled": ("key", ["model", "padj", "scope", "chrom"]),
        "dose_celltype": ("key", ["model", "padj", "scope", "chrom"]), "cis_trans": ("key", ["model", "analysis", "padj_thr", "scope", "cna_chrom", "cna_state"]),
        "genes": ("id", ["model", "analysis", "padj_thr", "scope", "cna_chrom", "cna_state", "gene"]), "null_calibration": ("key", ["model", "study"]),
        "gc_slope_auc": ("key", ["model", "study", "chrom", "state"])}
for name, (k, cols) in KEYS.items():
    f = f"{OUT}/{name}.csv"; d = pd.read_csv(f, dtype={c: str for c in ["padj", "padj_thr"]})
    d[k] = d[cols].astype(str).agg("|".join, axis=1)
    dup = d[k].duplicated().sum()
    if dup: print("WARNING duplicate keys", name, dup); d = d[~d[k].duplicated()]
    d.to_csv(f, index=False)
for f in sorted(glob.glob(f"{OUT}/*.csv")): print(f"{os.path.getsize(f)/1e6:7.2f} MB  {os.path.basename(f)}")

# ---- pooled-study rows for the "both studies" options ----
import subprocess; subprocess.run(["python3", "-I", f"{C}/explorer/scripts/add_joint_scopes.py"], check=True)
