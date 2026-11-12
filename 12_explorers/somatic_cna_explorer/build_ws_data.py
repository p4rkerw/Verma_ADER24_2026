# Explorer datasets for the locked working v1 call set (cna_analysis/v1_working/tables -> explorer/data_ws/ws_*.csv), each with a row key.
import pandas as pd, numpy as np, os
CHAOS = os.environ.get("CHAOS", "include")   # exclude (2026-10-26): chaotic-cell-excluded tables -> ws_*__nochaos.csv (Prevalence-tab datasets only)
CALLS = os.environ.get("CALLS", "v1")         # v2 | v3 (2026-10-27): tables built with that model's calls -> ws_*__v2[__nochaos].csv
S = ("" if CALLS == "v1" else f"__{CALLS}") + ("__nochaos" if CHAOS == "exclude" else "")
T = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/tables" + ("" if CALLS == "v1" else f"_{CALLS}") + ("_nochaos" if CHAOS == "exclude" else ""); OUT = "/mnt/h/scratch/RAID25/chasm/explorer/data_ws"
def key(d, cols, k="key"): d[k] = d[cols].astype(str).agg("|".join, axis=1); assert not d[k].duplicated().any(), cols; return d
key(pd.read_csv(f"{T}/cna_state_by_celltype.csv"), ["study", "chrom_set", "diet", "sex", "celltype"]).round(3).to_csv(f"{OUT}/ws_state_celltype{S}.csv", index=False)
key(pd.read_csv(f"{T}/cna_state_by_celltype_by_factor.csv"), ["study", "chrom_set", "diet", "sex", "factor", "level", "celltype"]).round(3).to_csv(f"{OUT}/ws_state_factor{S}.csv", index=False)
key(pd.read_csv(f"{T}/library_rates.csv"), ["library", "chrom_set", "handling"]).round(3).to_csv(f"{OUT}/ws_library{S}.csv", index=False)
key(pd.read_csv(f"{T}/group_tests.csv"), ["chrom_set", "handling", "comparison", "metric"]).to_csv(f"{OUT}/ws_group_tests{S}.csv", index=False)
key(pd.read_csv(f"{T}/multivariable_all22.csv"), ["chrom_set", "handling", "metric", "term"]).to_csv(f"{OUT}/ws_multivariable{S}.csv", index=False)
e = pd.read_csv(f"{T}/celltype_chrom_enrichment.csv")   # outcome cna = any call (gain or loss)
key(e, ["study", "outcome", "celltype", "chrom"]).round(4).to_csv(f"{OUT}/ws_enrichment{S}.csv", index=False)
key(pd.read_csv(f"{T}/chrom_rates.csv"), ["study", "diet", "sex", "chrom"]).round(4).to_csv(f"{OUT}/ws_chrom_rates{S}.csv", index=False)
if not S: key(pd.read_csv(f"{T}/rna_validation_by_chrom.csv"), ["scope", "chrom"]).to_csv(f"{OUT}/ws_rna_validation.csv", index=False)
if CHAOS == "exclude": raise SystemExit   # gene / motif datasets have no chaotic-excluded version; per call model they are <id>__<model> (2026-10-26)
CT = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/celltype_de" + ("" if CALLS == "v1" else f"_{CALLS}")   # within-celltype DE, CNA vs neutral cells (scripts/celltype_de.R)
if os.path.exists(f"{CT}/celltype_gene_de_all.csv.gz"):
    g = pd.read_csv(f"{CT}/celltype_gene_de_all.csv.gz"); g = g[g.padj < 0.05]
    g = g[["scope", "celltype", "comparison", "gene", "gene_chrom", "log2FoldChange", "padj", "baseMean", "cis_frac", "n_libraries", "n_cna_cells", "n_neutral_cells"]]
    g = g.assign(log2FoldChange=g.log2FoldChange.round(3), baseMean=g.baseMean.round(1), cis_frac=g.cis_frac.round(4), padj=g.padj.map(lambda v: float(f"{v:.3g}")))
    key(g, ["scope", "celltype", "comparison", "gene"]).to_csv(f"{OUT}/ws_ct_genes{S}.csv", index=False)
    key(pd.read_csv(f"{CT}/celltype_gene_de_summary.csv"), ["scope", "celltype", "comparison"]).to_csv(f"{OUT}/ws_ct_genes_summary{S}.csv", index=False)
if os.path.exists(f"{CT}/burden_gene_de_all.csv.gz"):   # genes vs rat-level CNA burden, per celltype
    g = pd.read_csv(f"{CT}/burden_gene_de_all.csv.gz"); g = g[g.padj < 0.05]
    g = g[["scope", "celltype", "gene", "gene_chrom", "log2FoldChange", "lfc_range", "padj", "baseMean", "n_libraries", "n_cells", "burden_min", "burden_max"]]
    g = g.assign(log2FoldChange=g.log2FoldChange.round(4), lfc_range=g.lfc_range.round(3), baseMean=g.baseMean.round(1),
                 burden_min=g.burden_min.round(2), burden_max=g.burden_max.round(2), padj=g.padj.map(lambda v: float(f"{v:.3g}")))
    key(g, ["scope", "celltype", "gene"]).to_csv(f"{OUT}/ws_burden_genes{S}.csv", index=False)
    key(pd.read_csv(f"{CT}/burden_gene_de_summary.csv").round(2), ["scope", "celltype"]).to_csv(f"{OUT}/ws_burden_genes_summary{S}.csv", index=False)
if os.path.exists(f"{CT}/dosage_genes_all_celltypes_paired.csv"):   # chromosome-matched dosage genes (scripts/celltype_dosage_genes.R)
    d = pd.read_csv(f"{CT}/dosage_genes_all_celltypes_paired.csv")
    for st in ("loss", "gain"):   # loss-only call sets (v1dc) have no gain columns
        for c in ["log2FoldChange", "pvalue", "padj_cis", "baseMean", "n_rats", "n_cis_cells"]:
            if f"{c}_{st}" not in d: d[f"{c}_{st}"] = np.nan
    sig = lambda c: d[c].lt(0.05).fillna(False)
    both = d.log2FoldChange_loss.lt(0) & d.log2FoldChange_gain.gt(0)
    d = d[sig("padj_cis_loss") | sig("padj_cis_gain") | (both & (d.pvalue_loss.lt(0.05) | d.pvalue_gain.lt(0.05)))]
    for c in [c for c in d.columns if c.startswith(("log2FoldChange", "baseMean"))]: d[c] = d[c].round(3)
    for c in [c for c in d.columns if c.startswith(("pvalue", "padj"))]: d[c] = d[c].map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v)
    key(d, ["scope", "celltype", "gene"]).to_csv(f"{OUT}/ws_dosage_genes{S}.csv", index=False)
    j = pd.read_csv(f"{CT}/dosage_genes_all_celltypes_jobs.csv")
    j = j.groupby(["celltype", "scope", "state"]).agg(n_chroms=("chrom", "size"), n_cis_cells=("n_cis_cells", "sum"), n_genes=("n_genes", "sum"),
                                                     median_lfc=("median_lfc", "median"), n_sig=("n_sig", "sum")).reset_index().round(3)
    key(j, ["celltype", "scope", "state"]).to_csv(f"{OUT}/ws_dosage_genes_summary{S}.csv", index=False)
MO = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/motif" + ("" if CALLS == "v1" else f"_{CALLS}")   # TF motif accessibility vs CNA (scripts/motif_cna.R), RAID25 only
if os.path.exists(f"{MO}/motif_cna_celltype.csv"):
    m = pd.read_csv(f"{MO}/motif_cna_celltype.csv")
    cols = ["comparison", "celltype", "motif", "tf", "family", "n_peaks", "n_rats", "n_cna_cells", "frac_rats_same_sign"]
    for suf in ["", "_nogc", "_noprom", "_naive"]: cols += [f"mean_effect{suf}", f"p{suf}", f"padj{suf}"]
    m = m.loc[m.p.notna(), cols].copy()   # celltypes with < 3 rats have no test
    if os.path.exists(f"{MO}/motif_cna_chromvar_celltype.csv"):   # chromVAR z-score version (scripts/motif_chromvar.R, motif_cna_chromvar.R)
        cv = pd.read_csv(f"{MO}/motif_cna_chromvar_celltype.csv")[["comparison", "celltype", "motif"] + [f"{a}_{b}" for b in ("cvg", "cvp", "cvd") for a in ("mean_effect", "p", "padj")]]
        m = m.merge(cv, on=["comparison", "celltype", "motif"], how="left")
    for c in [c for c in m.columns if c.startswith("mean_effect")]: m[c] = m[c].round(4)
    for c in [c for c in m.columns if c.startswith("p")]: m[c] = m[c].map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v)
    m["frac_rats_same_sign"] = m.frac_rats_same_sign.round(2)
    key(m, ["comparison", "celltype", "motif"]).to_csv(f"{OUT}/ws_motif{S}.csv", index=False)
    q = pd.read_csv(f"{MO}/motif_cna_rat.csv").drop_duplicates(["comparison", "library", "celltype"])
    wm = lambda d, c: np.average(d[c], weights=d.n_cna)
    agg = lambda d: pd.Series({"n_rats": d.library.nunique(), "n_cna_cells": d.n_cna.sum(), "n_neutral_cells": d.n_neutral.sum(),
        **{f"{v}_{g}": wm(d, f"{v}_{g}") for v in ["prom_frac", "gc_bias", "log2_reads"] for g in ["cna", "neutral"]}})
    qa = q.groupby(["comparison", "celltype"]).apply(agg, include_groups=False).reset_index()
    qb = q.groupby("comparison").apply(agg, include_groups=False).reset_index().assign(celltype="ALL")
    key(pd.concat([qb, qa]).round(4), ["comparison", "celltype"]).to_csv(f"{OUT}/ws_motif_qc{S}.csv", index=False)
if os.path.exists(f"{MO}/motif_dosage_celltype.csv"):   # TF motif dosage on the called chromosome per celltype (scripts/motif_dosage.R)
    from scipy.stats import spearmanr
    d = pd.read_csv(f"{MO}/motif_dosage_celltype.csv")
    d = d[(d.chrom == "all") | d.p_rel.lt(0.05) | d.p_cis.lt(0.05)].copy()   # every all-chromosome row; per-chromosome rows nominal on rel or cis
    cols = ["celltype", "state", "chrom", "motif", "tf", "family", "motif_peak_gc", "n_peaks", "n_chrom", "frac_chrom_same_sign_cis", "chrom_lfc", "n_rats", "n_cis_cells"]
    for e in ("abs", "rel", "cis"): cols += [f"lfc_{e}", f"p_{e}", f"padj_{e}"]
    d = d[cols]
    for c in ["motif_peak_gc", "frac_chrom_same_sign_cis", "chrom_lfc"] + [f"lfc_{e}" for e in ("abs", "rel", "cis")]: d[c] = d[c].round(3)
    for c in [c for c in d.columns if c.startswith(("p_", "padj_"))]: d[c] = d[c].map(lambda v: float(f"{v:.3g}") if pd.notna(v) else v)
    key(d, ["celltype", "state", "chrom", "motif"]).to_csv(f"{OUT}/ws_motif_dosage{S}.csv", index=False)
    full = pd.read_csv(f"{MO}/motif_dosage_celltype.csv"); al = full[full.chrom == "all"]; j = pd.read_csv(f"{MO}/motif_dosage_jobs.csv")
    rows = []
    for (ct, st), g in al.groupby(["celltype", "state"]):
        jj = j[(j.celltype == ct) & (j.state == st)]
        r = {"celltype": ct, "state": st, "n_chroms": len(jj), "n_cis_cells": int(jj.n_cis_cells.sum()), "n_rats": int(jj.n_rats.max()), "chrom_lfc": jj.chrom_lfc.median()}
        for e in ("abs", "rel", "cis"):
            r[f"n_sig_{e}"] = int((g[f"padj_{e}"] < 0.05).sum()); r[f"n_up_{e}"] = int(((g[f"padj_{e}"] < 0.05) & (g[f"lfc_{e}"] > 0)).sum())
            r[f"rho_gc_{e}"] = spearmanr(g[f"lfc_{e}"], g.motif_peak_gc, nan_policy="omit")[0]
            r[f"n_sig_chrom_{e}"] = int(jj[f"n_sig_{e}"].sum())
        rows.append(r)
    key(pd.DataFrame(rows).round(3), ["celltype", "state"]).to_csv(f"{OUT}/ws_motif_dosage_summary{S}.csv", index=False)
for f in sorted(os.listdir(OUT)): print(f"{os.path.getsize(f'{OUT}/{f}')/1e3:8.1f} KB  {f}")
