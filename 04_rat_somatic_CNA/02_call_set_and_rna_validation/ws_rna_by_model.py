"""RNA support by chromosome for each call model (2026-10-27) -> explorer/data_ws/ws_rna_validation__<model>.csv, same layout as the v1 table written
by build_working_set.py (cell-level shift + p adj from 03_cna_expression_untrim.R, pooled library dose response from 04_pooled_library.R).
v2 / v3 use padj0.001 results, v2p05 / v3p05 padj0.05, from cna_analysis/v1_gex/results_model_v{2,3}_* and results_untrim_pooled/model_v{2,3}_*.
Models without an expression run (wavelet add-on call sets) are skipped; the page then shows the panel as unavailable."""
import os, pandas as pd
V = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_gex"; E = "/mnt/h/scratch/RAID25/chasm/explorer/data_ws"
UNRELIABLE = {("ADER24", "chr10"), ("ADER24", "chr12")}
for m, run, pool, thr in [("v1p05", "gc_chromdisp_untrim", "model1_gc_untrim_chromdisp", "padj0.05"), ("v2", "model_v2_loco", "model_v2_loco", "padj0.001"), ("v2p05", "model_v2_loco", "model_v2_loco", "padj0.05"),
                          ("v3", "model_v3_nb", "model_v3_nb", "padj0.001"), ("v3p05", "model_v3_nb", "model_v3_nb", "padj0.05"),
                          ("v1dc", "model_v1dc", "model_v1dc", "padj0.001"), ("v1dcp05", "model_v1dc", "model_v1dc", "padj0.05")]:
    cf = [f"{V}/results_{run}/{thr}/{s}/chrom_dosage_cell_level_summary.csv" for s in ["ADER24", "RAID25", "joint"]]
    P = f"{V}/results_untrim_pooled/{pool}/{thr}/pooled_dose_response_all_scopes.csv"
    if not all(os.path.exists(f) for f in cf) or not os.path.exists(P): print("missing", m); continue
    cl = pd.concat([pd.read_csv(f).assign(scope=s) for f, s in zip(cf, ["ADER24", "RAID25", "joint"])])
    cl["cell_log2_shift"] = cl.median_log2_cna - cl.median_log2_neutral
    cl = cl.pivot_table(index=["scope", "chrom"], columns="state", values=["n_cna", "cell_log2_shift", "p_adj"]).reset_index()
    cl.columns = ["scope", "chrom"] + [f"cell_{b}_{a.replace('cell_', '')}" for a, b in cl.columns[2:]]
    po = pd.read_csv(P)[["scope", "chrom", "n_libs_loss", "n_libs_gain", "mean_rel_loss", "p_loss_t_adj", "mean_rel_gain", "p_gain_t_adj", "slope_per_copy", "p_slope_adj"]]
    po = po.rename(columns={c: f"pooled_{c}" for c in po.columns if c not in ("scope", "chrom")})
    rv = cl.merge(po, on=["scope", "chrom"], how="outer"); rv["reliable"] = [(s, ch) not in UNRELIABLE for s, ch in zip(rv.scope, rv.chrom)]
    rv = rv[rv.chrom != "chrY"]; rv["key"] = rv.scope + "|" + rv.chrom; rv.to_csv(f"{E}/ws_rna_validation__{m}.csv", index=False); print(m, len(rv))
