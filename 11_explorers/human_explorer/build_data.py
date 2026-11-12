"""kidney_atlas_202 (99 atlas + 103 new KPMP libraries, 2026-11-04): explorer/data.json. Adds LOY summaries for the Prevalence tab
(loy_ct_cat, loy_disease, loy_ptv) and dataset counts (meta). Originally: Build explorer data for the kidney_atlas_99 somatic CNA explorer, from the final SVD call set
analyses. Each dataset is built twice when available: all nuclei ("<name>") and with flagged chaotic / partial nuclei excluded
("<name>__nochaos"; burden_de/data/chaotic_nuclei.csv, CHAOS=exclude runs with _nochaos outputs). Missing inputs are skipped and
the page reports them as unavailable.
Sources (suffix "" / "_nochaos"):
  figures/tables/prevalence_celltype_chrom, prevalence_library_celltype, rna_dosage_chrom (.csv), ratio_hist (.json)
  wavelet/calibration/rna_dosage_celltype_summary_svd, disease_burden_tests_svd, ptvcam1_vs_pct_allchrom_svd (.csv)
  burden_de/results_matched[ _nochaos]/de_all_celltypes.csv.gz, de_overall_meta.csv.gz, gsea_hallmark.csv, onco_tsg_enrichment.csv
  burden_de/cross_species/all_pairs.csv; burden_de/chrom_de[ _nochaos]/ (06_chrom_celltype_de.R); motif/assoc[ _nochaos]/ (chromVAR)
  OncoKB cancerGeneList.tsv"""
import os, glob, json, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_202"; X = f"{K}/explorer"; T = f"{K}/figures/tables"; CAL = f"{K}/wavelet/calibration"; B = f"{K}/burden_de"
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
r2 = lambda v, n=3: None if v is None or (isinstance(v, float) and not np.isfinite(v)) else round(float(v), n)
def recs(df, cols, nd=3):
    out = []
    for row in df[cols].itertuples(index=False):
        out.append([r2(v, nd) if isinstance(v, (float, np.floating)) else (int(v) if isinstance(v, (np.integer,)) else (bool(v) if isinstance(v, np.bool_) else v)) for v in row])
    return out
def pack(df, cols, nd=3, names=None): return {"cols": names or cols, "rows": recs(df, cols, nd)}
D = {"chroms": CH}
ok = pd.read_csv("/mnt/h/scratch/RAID25/reference_downloads/oncokb/cancerGeneList.tsv", sep="\t")
D["oncokb"] = dict(zip(ok["Hugo Symbol"], ok["Gene Type"].fillna("")))
P0 = pd.read_csv(f"{T}/prevalence_celltype_chrom.csv")
D["celltypes"] = P0[P0.tissue_category == "ALL"].groupby("celltype").n_cells.first().sort_values(ascending=False).index.tolist()
built = {}
def put(name, sfx, val):
    if val is not None: D[name + ("__nochaos" if sfx else "")] = val; built.setdefault(name, []).append("excluded" if sfx else "all")
rd = lambda path: pd.read_csv(path) if os.path.exists(path) else None
for sfx in ["", "_nochaos"]:
    P = rd(f"{T}/prevalence_celltype_chrom{sfx}.csv")
    if P is not None:
        pc = ["celltype", "chrom", "cat", "n_cells", "n_loss", "n_gain", "n_any", "n_loss_whole", "n_gain_whole", "n_any_whole", "n_loss_sub", "n_gain_sub", "n_any_sub",
              "pct_loss", "pct_gain", "pct_any", "pct_loss_whole", "pct_gain_whole", "pct_any_whole", "pct_loss_sub", "pct_gain_sub", "pct_any_sub", "oe_loss", "oe_gain", "oe_any"]
        put("prevalence", sfx, pack(P.rename(columns={"tissue_category": "cat"}), pc))
    L = rd(f"{T}/prevalence_library_celltype{sfx}.csv")
    if L is not None and "sex" not in L.columns: L["sex"] = None
    if L is not None: put("lib_prev", sfx, pack(L.rename(columns={"tissue_category": "cat"}), ["library", "celltype", "cat", "modality", "sex", "n", "pct_any_loss", "pct_any_gain", "pct_any_any"], 2))
    PSX = rd(f"{T}/prevalence_celltype_chrom_sex{sfx}.csv")
    if PSX is not None: put("prevalence_sex", sfx, pack(PSX.rename(columns={"tissue_category": "cat"}), ["celltype", "chrom", "cat", "sex", "n_cells", "n_loss", "n_gain", "n_any", "n_loss_whole", "n_gain_whole", "n_any_whole", "n_loss_sub", "n_gain_sub", "n_any_sub",
              "pct_loss", "pct_gain", "pct_any", "pct_loss_whole", "pct_gain_whole", "pct_any_whole", "pct_loss_sub", "pct_gain_sub", "pct_any_sub"]))
    R = rd(f"{T}/rna_dosage_chrom{sfx}.csv")
    if R is not None: put("rna_chrom", sfx, pack(R.rename(columns={"chrom_name": "chrom", "size": "n"}), ["chrom", "cls", "n", "median"]))
    if os.path.exists(f"{T}/ratio_hist{sfx}.json"): put("ratio_hist", sfx, json.load(open(f"{T}/ratio_hist{sfx}.json")))
    RC = rd(f"{CAL}/rna_dosage_celltype_summary_svd{sfx}.csv")
    if RC is not None:
        RC["cls"] = RC.cls.replace({"gain sub >=50Mb dev>=1.5": "gain sub-chromosomal (>= 50 Mb)", "loss sub >=20Mb": "loss sub-chromosomal (>= 20 Mb)", "gain whole z-pass": "gain whole chromosome", "loss whole z-pass": "loss whole chromosome"})
        put("rna_celltype", sfx, pack(RC, ["chrset", "celltype", "cls", "n", "libs", "log2OE"]))
    DT = rd(f"{CAL}/disease_burden_tests_svd{sfx}.csv")
    if DT is not None:
        put("disease", sfx, pack(DT, ["outcome", "celltype", "n_Control", "median_Control", "n_CKD", "median_CKD", "n_AKI", "median_AKI", "log2_CKD_vs_Control", "p_CKD_vs_Control", "fdr_CKD_vs_Control", "log2_AKI_vs_Control", "p_AKI_vs_Control", "fdr_AKI_vs_Control"]))
    PV = rd(f"{CAL}/ptvcam1_vs_pct_allchrom_svd{sfx}.csv")
    if PV is not None: put("ptvcam1", sfx, pack(PV, ["outcome", "chrom", "n_libs", "median_log2", "lo", "hi", "frac_VCAM1_higher", "p", "fdr", "pct_PCT", "pct_PT_VCAM1"]))
    BR = f"{B}/results_matched{sfx}"
    if os.path.exists(f"{BR}/de_overall_meta.csv.gz"):
        BD = pd.read_csv(f"{BR}/de_all_celltypes.csv.gz"); BM = pd.read_csv(f"{BR}/de_overall_meta.csv.gz")
        BM2 = BM.rename(columns={"lfc_meta": "log2FoldChange", "z": "stat"}).assign(celltype="OVERALL", baseMean=np.nan)
        A = pd.concat([BM2[["gene", "chrom", "celltype", "baseMean", "log2FoldChange", "stat", "pvalue", "padj"]], BD[["gene", "chrom", "celltype", "baseMean", "log2FoldChange", "stat", "pvalue", "padj"]]])
        put("burden", sfx, pack(A.dropna(subset=["log2FoldChange"]), ["gene", "chrom", "celltype", "baseMean", "log2FoldChange", "stat", "pvalue", "padj"], 4,
                                names=["gene", "chrom", "celltype", "baseMean", "lfc", "stat", "p", "padj"]))
        put("burden_gsea", sfx, pack(pd.read_csv(f"{BR}/gsea_hallmark.csv"), ["celltype", "pathway", "NES", "padj", "size", "leadingEdge"]))
        OT = rd(f"{BR}/onco_tsg_enrichment.csv")
        if OT is not None: put("onco_enrich", sfx, pack(OT, ["celltype", "test", "n_role_hits", "n_role_tested", "n_sig", "n_tested", "odds_ratio", "p_fisher", "median_stat_role", "median_stat_other", "p_mannwhitney"], 4))
    CS = None   # 2026-11-05 (user): no rat vs human pathway comparison in the explorer
    if CS is not None: put("cross_species", sfx, pack(CS, ["rat_set", "rat_ct", "human_ct", "pathway", "NES", "padj", "NES_h", "padj_h", "shared", "trend", "rat_quality_flag"],
                                                     names=["rat_set", "rat_ct", "human_ct", "pathway", "NES_rat", "padj_rat", "NES_h", "padj_h", "shared", "trend", "rat_quality_flag"]))
    CD = f"{B}/chrom_de{sfx}"
    if os.path.exists(f"{CD}/contrasts.csv"):
        C = pd.read_csv(f"{CD}/contrasts.csv"); put("chrom_contrasts", sfx, pack(C, list(C.columns)))
        top, track = {}, {}
        for f in glob.glob(f"{CD}/de/*.csv.gz"):
            tag = os.path.basename(f)[:-7]; d = pd.read_csv(f).dropna(subset=["pvalue"]); d["padj"] = d.padj.fillna(1)
            t = pd.concat([d[~d.is_cis].nsmallest(250, "pvalue"), d[d.is_cis].nsmallest(80, "pvalue")])
            top[tag] = recs(t, ["gene", "chrom_gene", "is_cis", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"], 4)
            track[tag] = recs(d[d.is_cis & (d.baseMean >= 5)].sort_values("start"), ["gene", "start", "log2FoldChange", "padj"], 3)
        put("chrom_top", sfx, {"cols": ["gene", "chrom", "is_cis", "baseMean", "lfc", "lfcSE", "p", "padj"], "data": top})
        put("chrom_track", sfx, {"cols": ["gene", "start", "lfc", "padj"], "data": track})
        put("chrom_gsea", sfx, pack(pd.read_csv(f"{CD}/gsea_hallmark_trans.csv"), ["celltype", "chrom", "dir", "pathway", "NES", "padj"]))
    MA = f"{K}/motif/assoc{sfx}"
    if os.path.exists(f"{MA}/motif_burden.csv"):
        MB = pd.read_csv(f"{MA}/motif_burden.csv"); put("motif_burden", sfx, pack(MB, list(MB.columns), 4))
# ---- loss of chromosome Y (loy/scripts/01_loy_model.py, 03_rna_and_assoc.py; 2026-10-27): no chaotic-excluded variant
LY = f"{K}/loy"
if os.path.exists(f"{LY}/prevalence_celltype.csv"):
    for nm, f, nd in [("loy_celltype", "prevalence_celltype", 3), ("loy_library", "prevalence_library", 3), ("loy_power", "power_by_depth", 3), ("loy_recovery", "recovery", 3),
                      ("loy_rna_call", "rna_by_call", 3), ("loy_rna_depth", "rna_by_call_depth", 3), ("loy_rna_post", "rna_by_posterior", 3), ("loy_rna_cal", "rna_calibration", 3),
                      ("loy_assoc_lib", "assoc_library", 12), ("loy_assoc_model", "assoc_model", 12), ("loy_assoc_ct", "assoc_celltype", 12), ("loy_sex", "sex_check", 6), ("loy_libct", "prevalence_libct", 3)]:
        t = pd.read_csv(f"{LY}/{f}.csv")
        for c in t.columns:
            if str(t[c].dtype) in ("category", "interval") or t[c].map(type).eq(pd.Interval).any(): t[c] = t[c].astype(str)
        put(nm, "", pack(t.astype({c: str for c in t.columns if t[c].dtype == object}), list(t.columns), nd))
    t = pd.read_csv(f"{LY}/old_vs_new.csv"); put("loy_oldnew", "", pack(t, list(t.columns), 0))

# ---- original CHASM call set (chasm_original/, EmiliaCXY repo as published; Prevalence tab main heatmap + bar chart only, toggle "Call set")
OT = f"{K}/chasm_original/tables"
if os.path.exists(f"{OT}/prevalence_celltype_chrom_orig.csv"):
    po = pd.read_csv(f"{OT}/prevalence_celltype_chrom_orig.csv").rename(columns={"tissue_category": "cat"})
    pc = ["celltype", "chrom", "cat", "n_cells", "n_loss", "n_gain", "n_any", "n_loss_whole", "n_gain_whole", "n_any_whole", "n_loss_sub", "n_gain_sub", "n_any_sub",
          "pct_loss", "pct_gain", "pct_any", "pct_loss_whole", "pct_gain_whole", "pct_any_whole", "pct_loss_sub", "pct_gain_sub", "pct_any_sub"]
    D["orig_prevalence"] = pack(po, pc)
    D["orig_prevalence_sex"] = pack(pd.read_csv(f"{OT}/prevalence_celltype_chrom_sex_orig.csv").rename(columns={"tissue_category": "cat"}), pc[:3] + ["sex"] + pc[3:])
    D["orig_lib_prev"] = pack(pd.read_csv(f"{OT}/prevalence_library_celltype_orig.csv").rename(columns={"tissue_category": "cat"}), ["library", "celltype", "cat", "modality", "sex", "n", "pct_any_loss", "pct_any_gain", "pct_any_any"], 2)
    cv = pd.read_csv(f"{OT}/coverage_orig.csv"); D["orig_meta"] = {"n_libraries": int(len(cv)), "n_tested": int(cv.n_tested.sum()), "n_annotated": int(cv.n_annotated.sum())}
# ---- CHASM chromosome dispersion call set (chasm_chromosome_dispersion/, the manuscript call set; Prevalence main heatmap + bar chart, "Call set") 2026-11-09
CT_ = f"{K}/chasm_chromosome_dispersion/tables"
if os.path.exists(f"{CT_}/prevalence_celltype_chrom_chromdisp.csv"):
    D["cd_prevalence"] = pack(pd.read_csv(f"{CT_}/prevalence_celltype_chrom_chromdisp.csv").rename(columns={"tissue_category": "cat"}), pc)
    D["cd_prevalence_sex"] = pack(pd.read_csv(f"{CT_}/prevalence_celltype_chrom_sex_chromdisp.csv").rename(columns={"tissue_category": "cat"}), pc[:3] + ["sex"] + pc[3:])
    D["cd_lib_prev"] = pack(pd.read_csv(f"{CT_}/prevalence_library_celltype_chromdisp.csv").rename(columns={"tissue_category": "cat"}), ["library", "celltype", "cat", "modality", "sex", "n", "pct_any_loss", "pct_any_gain", "pct_any_any"], 2)
    s_ = pd.read_csv(f"{K}/chasm_chromosome_dispersion/summary.csv").set_index("library").loc["ALL"]
    D["cd_meta"] = {"n_libraries": int(len(pd.read_csv(f"{CT_}/coverage_chromdisp.csv"))), "n_annotated": int(s_.nuclei), "real_pct": round(float(s_.pct_nuclei_any), 2), "null_pct": round(float(s_.pct_nuclei_any_null), 2)}
# ---- kidney_atlas_202 additions (2026-11-04): LOY inside the Prevalence tab, dataset counts
from scipy import stats as _st
META = pd.read_excel(f"{K}/data/local_copies/clinical_meta.xlsx")[["library_id", "tissue_category", "modality", "dataset", "sex", "age"]]
META["lib"] = META.library_id.astype(str).str.replace("_single-nuc_expression_matrix", "", regex=False)
CB = pd.read_csv(f"{K}/burden_de/data/cell_burden.csv.gz", usecols=["library"]); CB["lib"] = CB.library.str.replace("_single-nuc_expression_matrix", "", regex=False)
nl = CB.groupby("lib").size().rename("n").reset_index().merge(META, on="lib", how="left")
D["meta"] = {"n_libraries": int(len(nl)), "n_nuclei": int(nl.n.sum()), "by_dataset": nl.groupby("dataset").n.agg(["size", "sum"]).astype(int).reset_index().values.tolist(),
             "by_modality": nl.groupby("modality").size().astype(int).to_dict(), "by_category": nl.groupby("tissue_category").size().astype(int).to_dict()}
if os.path.exists(f"{LY}/prevalence_libct.csv"):
    LC = pd.read_csv(f"{LY}/prevalence_libct.csv").merge(META[["lib", "tissue_category"]], on="lib", how="left")
    LC["k"] = LC.loy_est_pct / 100 * LC.n_nuclei
    rows = []
    for cat in ["ALL", "Control", "CKD", "AKI"]:
        d = LC if cat == "ALL" else LC[LC.tissue_category == cat]
        for ct, g in list(d.groupby("celltype")) + [("ALL", d)]:
            rows.append([ct, cat, int(g.n_nuclei.sum()), 100 * g.k.sum() / g.n_nuclei.sum() if g.n_nuclei.sum() else None, int(g.lib.nunique())])
    D["loy_ct_cat"] = {"cols": ["celltype", "cat", "n_male", "loy_pct", "n_libs"], "rows": [[a, b, c, r2(v), e] for a, b, c, v, e in rows]}
    # per-donor (library) LOY by cell type and disease category, libraries x cell type with >= 50 male nuclei; MWU vs Control, BH per category
    d = LC[LC.n_nuclei >= 50]; rows = []
    for ct, g in list(d.groupby("celltype")) + [("ALL", pd.read_csv(f"{LY}/prevalence_library.csv").query("n_nuclei >= 300").rename(columns={"tissue_category": "_tc"}).merge(META[["lib", "tissue_category"]], on="lib"))]:
        r = {"celltype": ct}
        for cat in ["Control", "CKD", "AKI"]:
            v = g[g.tissue_category == cat].loy_est_pct; r[f"n_{cat}"] = int(len(v)); r[f"median_{cat}"] = v.median() if len(v) else None
        c0 = g[g.tissue_category == "Control"].loy_est_pct
        for cat in ["CKD", "AKI"]:
            v = g[g.tissue_category == cat].loy_est_pct
            r[f"p_{cat}_vs_Control"] = _st.mannwhitneyu(v, c0).pvalue if len(v) >= 3 and len(c0) >= 3 else None
        rows.append(r)
    LD = pd.DataFrame(rows)
    for cat in ["CKD", "AKI"]:
        p = LD[f"p_{cat}_vs_Control"]; m = p.notna(); LD[f"fdr_{cat}_vs_Control"] = None
        if m.any(): LD.loc[m, f"fdr_{cat}_vs_Control"] = _st.false_discovery_control(p[m].astype(float))
    D["loy_disease"] = pack(LD, list(LD.columns), 4)
    # PT_VCAM1 vs PCT LOY, paired per library (>= 20 male nuclei of each): log2((PT_VCAM1 % + 0.5) / (PCT % + 0.5)); median, bootstrap CI, Wilcoxon
    w = LC[LC.celltype.isin(["PT_VCAM1", "PCT"]) & (LC.n_nuclei >= 20)].pivot(index="lib", columns="celltype", values="loy_est_pct").dropna()
    if len(w) >= 5:
        lr = np.log2((w.PT_VCAM1 + .5) / (w.PCT + .5)); rng = np.random.default_rng(7); bs = [np.median(rng.choice(lr.values, len(lr))) for _ in range(2000)]
        D["loy_ptv"] = {"chrom": "chrY", "n_libs": int(len(w)), "median_log2": r2(lr.median()), "lo": r2(np.percentile(bs, 2.5)), "hi": r2(np.percentile(bs, 97.5)),
                        "frac_VCAM1_higher": r2((lr > 0).mean()), "p": r2(_st.wilcoxon(lr).pvalue, 6), "pct_PCT": r2(w.PCT.median()), "pct_PT_VCAM1": r2(w.PT_VCAM1.median())}
json.dump(D, open(f"{X}/data.json", "w"), separators=(",", ":"))
for k, v in built.items(): print(f"{k:16s} {v}")
print("MB:", round(os.path.getsize(f"{X}/data.json") / 1e6, 1))
