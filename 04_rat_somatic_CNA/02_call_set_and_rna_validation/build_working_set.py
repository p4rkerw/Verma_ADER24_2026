# Working v1 somatic CNA call set (locked 2026-10-14) and its downstream summaries.
# Calls: CHASM model1_gc_untrim_chromdisp (per-cell LOCO GC-LOESS corrected 1 Mb bins, untrimmed, per-chromosome
#        dispersion), p_val_adjust < 1e-3, direction from gamma_ci.
# Exclusions: chrY dropped (female chrY breaks the depth-binned dispersion). ADER24 chr10 and chr12 calls are kept in the
#        call table but flagged reliable=False (no RNA support under any model) and left out of every summary rate.
#        Low-expected-depth autosomal tests are kept: they call less often, not more (underpowered, not false calls).
# Celltype = finalized Seurat annotation (step2_anno_40 -> v1_gex/extract/meta.csv); ADER24 barcodes converted ATAC->GEX.
import glob, os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

R = "/mnt/h/scratch/RAID25"; C = f"{R}/chasm"; V = f"{C}/cna_analysis/v1_gex"
MODEL = "model1_gc_untrim_chromdisp"; PADJ = 1e-3
OUT = f"{C}/cna_analysis/v1_working"
# CHAOS=exclude (2026-10-26): drop flagged chaotic / partial cells (chaotic_cells.csv, scripts/flag_chaotic.py) after the call table is
# written; summaries go to tables_nochaos/ (working_calls.csv.gz itself is unchanged; RNA validation is not recomputed)
CHAOS = os.environ.get("CHAOS", "include"); SFX = "_nochaos" if CHAOS == "exclude" else ""
# CALLS=v2|v3 (2026-10-27): replace the v1 call state with the v2 LOCO factor-model / v3 NB calls (padj < 1e-3) for the same cells and
# chromosomes (depth bins, celltypes and exclusions unchanged), summaries to tables_<calls>[_nochaos]/
CALLS = os.environ.get("CALLS", "v1"); CSFX = "" if CALLS == "v1" else f"_{CALLS}"
T = f"{OUT}/tables{CSFX}{SFX}"; os.makedirs(T, exist_ok=True)
CHR = [f"chr{i}" for i in range(1, 21)] + ["chrX"]; AUTO = CHR[:-1]
UNRELIABLE = {("ADER24", "chr10"), ("ADER24", "chr12")}
MIN_CELLS = 20   # library x celltype groups for O/E enrichment
rng = np.random.default_rng(1)

# ---- libraries ----
lib = pd.read_csv(f"{C}/explorer/data/libraries.csv")
age = pd.read_csv(f"{C}/cna_analysis/v1/v1_library_level_cna_rates.csv", usecols=["library_id", "age"]).rename(columns={"library_id": "library", "age": "age_months"})
lib = lib.merge(age, on="library"); L = lib.set_index("library")

# ---- calls ----
rows = []
for f in sorted(glob.glob(f"{C}/{MODEL}/*/chasm_all_mode.csv")):
    d = pd.read_csv(f, usecols=["chrom", "barcode", "read_depth", "expected_depth", "read_depth_bin", "gamma_ci", "p_val_adjust"])
    d["library"] = f.split("/")[-2]; rows.append(d)
c = pd.concat(rows, ignore_index=True)
c["chrom"] = c.chrom.str.replace("_depth", "", regex=False); c["read_depth_bin"] = c.read_depth_bin.str.split(" ").str[-1].astype(int)
c = c[c.chrom.isin(CHR)].copy()
c["study"] = c.library.str[:6]; c["bc"] = c.barcode.str.split("-").str[0]
conv = pd.read_csv(f"{R}/barcode_conversion_10Xmultiome.csv"); a2g = dict(zip(conv.ATAC_bc, conv.GEX_bc))
c["rna_bc"] = np.where(c.study == "ADER24", c.bc.map(a2g), c.bc)
md = pd.read_csv(f"{V}/extract/meta.csv", usecols=["barcode", "library_id", "celltype"])
md["library"] = md.library_id.str.replace(r"-2[A-Z0-9]+$", "", regex=True); md["rna_bc"] = md.barcode.str.split("-").str[0]
n0 = c.groupby(["library", "bc"]).ngroups
c = c.merge(md[["library", "rna_bc", "celltype"]], on=["library", "rna_bc"])
print(f"cells linked to Seurat: {c.groupby(['library', 'bc']).ngroups}/{n0}")
c["state"] = np.select([(c.p_val_adjust < PADJ) & (c.gamma_ci > 1), (c.p_val_adjust < PADJ) & (c.gamma_ci < 1)], ["gain", "loss"], "neutral")
c["reliable"] = [(s, ch) not in UNRELIABLE for s, ch in zip(c.study, c.chrom)]
SEG = CALLS.endswith("seg"); CALLS0 = CALLS[:-3] if SEG else CALLS   # <model>seg (2026-10-26): + RAID25 wavelet sub-chromosomal loss add-on
if CALLS0 == "v1p05":   # v1 locked model at padj < 0.05 (2026-10-27)
    c["state"] = np.select([(c.p_val_adjust < 0.05) & (c.gamma_ci > 1), (c.p_val_adjust < 0.05) & (c.gamma_ci < 1)], ["gain", "loss"], "neutral")
    print("v1p05 calls:", c.state.value_counts().to_dict())
elif CALLS0 in ("v1dc", "v1dcp05"):
    # v1dc (2026-11-01): CHASM chromosome dispersion + depletion covariate + LOCO technical factors, LOSSES ONLY (chasm/defnd_fix/build_v1dc_calls.py);
    # v1dc = per-study null-calibrated padj cut (v1dc_thresholds.csv), v1dcp05 = padj < 0.05. No gain calls.
    t = pd.read_csv(f"{C}/defnd_fix/v1dc_tests.csv.gz"); thr = pd.read_csv(f"{C}/defnd_fix/v1dc_thresholds.csv").set_index("study").threshold
    cut = 0.05 if CALLS0 == "v1dcp05" else t.library.str[:6].map(thr)
    t["alt_state"] = np.where((t.gamma < 1) & (t.padj < cut), "loss", "neutral")
    c = c.merge(t[["library", "bc", "chrom", "alt_state"]], on=["library", "bc", "chrom"], how="left"); c["state"] = c.alt_state.fillna("neutral"); c = c.drop(columns="alt_state")
    print(f"{CALLS0} calls:", c.state.value_counts().to_dict())
elif CALLS0 != "v1":
    # CALLS = v2 / v3 (model's own padj < 1e-3 states) or v2p05 / v3p05 (padj < 0.05, direction from the model's residual)
    base = CALLS0[:2]; src = {"v2": f"{C}/model_v2_loco/calls_real.csv.gz", "v3": f"{C}/model_v3_nb/tests_real.csv.gz"}[base]
    if CALLS0.endswith("p05"):
        alt = pd.read_csv(src, usecols=["library", "bc", "chrom", "padj"] + (["e"] if base == "v2" else ["y", "mu"]))
        up = alt.e > 0 if base == "v2" else alt.y > alt["mu"]
        alt["alt_state"] = np.where(alt.padj < 0.05, np.where(up, "gain", "loss"), "neutral"); alt = alt[["library", "bc", "chrom", "alt_state"]]
    else:
        alt = pd.read_csv(src, usecols=["library", "bc", "chrom", "state"]).rename(columns={"state": "alt_state"})
    c = c.merge(alt, on=["library", "bc", "chrom"], how="left"); c["state"] = c.alt_state.fillna("neutral"); c = c.drop(columns="alt_state")
    print(f"{CALLS0} calls:", c.state.value_counts().to_dict())
if SEG:
    # RAID25 wavelet add-on (model_wavelet_1mb_gc/WAVELET_RESULTS.md section 5): a sub-chromosomal wavelet segment on chr1-20 with >= 20 bins and
    # dev = cn_state_raw - library median <= -1.5 turns a neutral (or gain) cell x chromosome of the base model into a loss. ADER24 unchanged
    # (its wavelet-only losses have no RNA support).
    import glob as _g
    ad = []
    for f in sorted(_g.glob(f"{C}/model_wavelet_1mb_gc/results/RAID25-*_real_cn.csv.gz")):
        d = pd.read_csv(f, usecols=["ID", "chrom_name", "cn_state_raw", "indicator", "n_bins"]); d["dev"] = d.cn_state_raw - d.cn_state_raw.median()
        d = d[d.chrom_name.isin([f"chr{i}" for i in range(1, 21)]) & (d.indicator != "single_segment") & (d.n_bins >= 20) & (d.dev <= -1.5)]
        ad.append(pd.DataFrame({"library": f.split("/")[-1].replace("_real_cn.csv.gz", ""), "bc": d.ID.str.replace(r"\.[0-9]+$", "", regex=True).str.split("-").str[0], "chrom": d.chrom_name}))
    ad = pd.concat(ad).drop_duplicates().assign(_seg=1)
    c = c.merge(ad, on=["library", "bc", "chrom"], how="left"); n_add = int(((c._seg == 1) & (c.state != "loss")).sum())
    c.loc[c._seg == 1, "state"] = "loss"; c = c.drop(columns="_seg"); print(f"wavelet add-on: {n_add} cell x chromosomes set to loss;", c.state.value_counts().to_dict())
c = c.join(L[["diet", "sex"]], on="library")
c["gain"] = (c.state == "gain").astype(int); c["loss"] = (c.state == "loss").astype(int); c["cna"] = c.gain + c.loss
if CHAOS != "exclude":   # working_calls{CSFX}: per cell x chromosome states of the chosen call model (v1 file unchanged by other models)
    c[["study", "library", "bc", "rna_bc", "celltype", "diet", "sex", "chrom", "read_depth", "expected_depth", "read_depth_bin",
       "gamma_ci", "p_val_adjust", "state", "reliable"]].to_csv(f"{OUT}/working_calls{CSFX}.csv.gz", index=False)
if CHAOS == "exclude":
    fl = pd.read_csv(f"{OUT}/chaotic_cells.csv")[["library", "bc"]].assign(_f=1)
    c = c.merge(fl, on=["library", "bc"], how="left"); c = c[c._f.isna()].drop(columns="_f").reset_index(drop=True)
    print("after chaotic exclusion:", c.groupby(["library", "bc"]).ngroups, "cells")

# ---- per-cell CNA state for each chromosome set x chr10/12 handling ----
# chrom_set: autosomes (chr1-20), chrX, all (chr1-20 + X). chrY is never used.
# handling:  reliable = flagged ADER24 chr10/12 dropped (ADER24 without chr10/12, RAID25 all) - the per-study default
#            excl     = chr10/12 dropped in both studies (same chromosomes everywhere; used for cross-assay comparisons)
#            incl     = every chromosome in both studies, flagged ADER24 chr10/12 calls included (comparison only)
SETS = {"autosomes": AUTO, "chrX": ["chrX"], "all": CHR}
HANDLING = {"reliable": c.reliable, "excl": ~c.chrom.isin(["chr10", "chr12"]), "incl": pd.Series(True, index=c.index)}
states = []
for cs, chroms in SETS.items():
    for h, keep_h in HANDLING.items():
        g = c[c.chrom.isin(chroms) & keep_h].groupby(["study", "library", "bc", "celltype", "diet", "sex"]).agg(n_gain=("gain", "sum"), n_loss=("loss", "sum")).reset_index()
        g["chrom_set"] = cs; g["handling"] = h; states.append(g)
cs_all = pd.concat(states, ignore_index=True)
cs_all["cna_state"] = np.select([(cs_all.n_gain > 0) & (cs_all.n_loss > 0), cs_all.n_gain > 0, cs_all.n_loss > 0], ["gain_and_loss", "gain_only", "loss_only"], "neutral")
cs_all.to_csv(f"{OUT}/cell_states{CSFX}{SFX}.csv.gz", index=False)
for k in ["neutral", "gain_only", "loss_only", "gain_and_loss"]: cs_all[f"pct_{k}"] = (cs_all.cna_state == k).astype(float)
cs_all["pct_any_cna"] = (cs_all.cna_state != "neutral").astype(float); cs_all["pct_any_gain"] = (cs_all.n_gain > 0).astype(float); cs_all["pct_any_loss"] = (cs_all.n_loss > 0).astype(float)
PCT = ["pct_neutral", "pct_gain_only", "pct_loss_only", "pct_gain_and_loss", "pct_any_cna", "pct_any_gain", "pct_any_loss"]

# ---- cell state by celltype: study view x chromosome set x diet x sex ----
# study views: ADER24 / RAID25 use handling=reliable; joint (incl|excl chr10/12) pool both studies with handling incl|excl
views = pd.concat([cs_all[cs_all.handling == "reliable"],
                   cs_all[cs_all.handling == "incl"].assign(study="joint (incl chr10/12)"),
                   cs_all[cs_all.handling == "excl"].assign(study="joint (excl chr10/12)")], ignore_index=True)
v = pd.concat([views, views.assign(celltype="ALL")]); v = pd.concat([v, v.assign(diet="all")]); v = pd.concat([v, v.assign(sex="all")])
t = v.groupby(["study", "chrom_set", "diet", "sex", "celltype"]).agg(n_libraries=("library", "nunique"), n_cells=("bc", "size"), **{p: (p, "mean") for p in PCT}).reset_index()
t[PCT] = 100 * t[PCT]
t.to_csv(f"{T}/cna_state_by_celltype.csv", index=False)
del v

# ---- same, split by one factor at a time ("compare by" in the explorer): diet, sex, assay, age, treatment ----
# Rolled up from cell-count sums so every diet/sex filter x celltype (incl. ALL) combination is available.
views = views.merge(lib[["library", "assay", "age_months", "treatment"]], on="library")
views["age_months"] = views.age_months.astype(str) + " mo"
FACTORS = {"diet": "diet", "sex": "sex", "assay": "assay", "age": "age_months", "treatment": "treatment"}
dodge = []
for fname, fcol in FACTORS.items():
    base = views.assign(level=views[fcol]).groupby(["study", "chrom_set", "diet", "sex", "level", "celltype"]).agg(n_cells=("bc", "size"), **{p: (p, "sum") for p in PCT}).reset_index()
    for roll in [[], ["celltype"], ["diet"], ["sex"], ["celltype", "diet"], ["celltype", "sex"], ["diet", "sex"], ["celltype", "diet", "sex"]]:
        keys = [k for k in ["study", "chrom_set", "diet", "sex", "level", "celltype"] if k not in roll]
        r = base.groupby(keys)[["n_cells"] + PCT].sum().reset_index()
        for k in roll: r[k] = "ALL" if k == "celltype" else "all"
        dodge.append(r.assign(factor=fname))
dodge = pd.concat(dodge, ignore_index=True)
dodge[PCT] = 100 * dodge[PCT].div(dodge.n_cells, axis=0)
dodge = dodge[["study", "chrom_set", "diet", "sex", "factor", "level", "celltype", "n_cells"] + PCT]
dodge.to_csv(f"{T}/cna_state_by_celltype_by_factor.csv", index=False)

# ---- chromosome rates by study x diet x sex (study = joint: both pooled; reliable=False where any pooled call is flagged) ----
cd = pd.concat([c, c.assign(diet="all")]); cd = pd.concat([cd, cd.assign(sex="all")])
cr = cd.groupby(["study", "diet", "sex", "chrom", "reliable"]).agg(n_cells=("state", "size"), n_gain=("gain", "sum"), n_loss=("loss", "sum")).reset_index()
crj = cd.groupby(["diet", "sex", "chrom"]).agg(n_cells=("state", "size"), n_gain=("gain", "sum"), n_loss=("loss", "sum"), reliable=("reliable", "all")).reset_index().assign(study="joint")
cr = pd.concat([cr, crj[cr.columns]]); del cd
cr["pct_gain"] = 100 * cr.n_gain / cr.n_cells; cr["pct_loss"] = 100 * cr.n_loss / cr.n_cells
cr.to_csv(f"{T}/chrom_rates.csv", index=False)
ct = c[c.reliable].groupby(["study", "celltype", "chrom"]).agg(n_cells=("state", "size"), n_gain=("gain", "sum"), n_loss=("loss", "sum")).reset_index()
ct["pct_gain"] = 100 * ct.n_gain / ct.n_cells; ct["pct_loss"] = 100 * ct.n_loss / ct.n_cells
ct.to_csv(f"{T}/celltype_chrom_rates.csv", index=False)

# ---- library rates: library x chromosome set x handling ----
lr = cs_all.groupby(["library", "chrom_set", "handling"]).agg(n_cells=("bc", "size"), pct_any=("pct_any_cna", "mean"), pct_any_gain=("pct_any_gain", "mean"), pct_any_loss=("pct_any_loss", "mean")).reset_index()
lr[["pct_any", "pct_any_gain", "pct_any_loss"]] *= 100
lr = lr.merge(lib, on="library")
lr.to_csv(f"{T}/library_rates.csv", index=False)

# ---- group tests (library level, Mann-Whitney) per chromosome set x handling ----
# handling=reliable mixes chromosome sets across studies, so the cross-assay comparison there uses excl instead.
tests = []
COMPS = [("diet (ADER24, F+M)", lambda y: y.study == "ADER24", "diet", "control", "adenine"),
         ("diet (ADER24, F)", lambda y: (y.study == "ADER24") & (y.sex == "F"), "diet", "control", "adenine"),
         ("diet (ADER24, M)", lambda y: (y.study == "ADER24") & (y.sex == "M"), "diet", "control", "adenine"),
         ("sex (ADER24, all diets)", lambda y: y.study == "ADER24", "sex", "F", "M"),
         ("sex (ADER24 control)", lambda y: (y.study == "ADER24") & (y.diet == "control"), "sex", "F", "M"),
         ("sex (ADER24 adenine)", lambda y: (y.study == "ADER24") & (y.diet == "adenine"), "sex", "F", "M"),
         ("age (ADER24, all diets)", lambda y: y.study == "ADER24", "age_months", 2, 4),
         ("assay (adenine males)", lambda y: (y.diet == "adenine") & (y.sex == "M"), "assay", "DEFND-seq", "10x Multiome"),
         ("treatment (RAID25)", lambda y: y.study == "RAID25", "treatment", "vehicle", "DCLK1-IN-1")]
for (cs, h), y0 in lr.groupby(["chrom_set", "handling"]):
    for name, sel, col, g1, g2 in COMPS:
        hh = "excl" if (h == "reliable" and name.startswith("assay")) else h
        y = lr[(lr.chrom_set == cs) & (lr.handling == hh)]; y = y[sel(y)]
        for m in ["pct_any", "pct_any_gain", "pct_any_loss"]:
            a, b = y[y[col] == g1][m], y[y[col] == g2][m]
            tests.append({"chrom_set": cs, "handling": h, "handling_used": hh, "comparison": name, "metric": m, "group1": g1, "group2": g2, "n1": len(a), "n2": len(b),
                          "median1": a.median(), "median2": b.median(), "diff_median": b.median() - a.median(),
                          "p_mannwhitney": mannwhitneyu(a, b).pvalue if len(a) > 1 and len(b) > 1 else np.nan})
pd.DataFrame(tests).to_csv(f"{T}/group_tests.csv", index=False)

# ---- multivariable, all 22 libraries: OLS on logit(rate) ~ sex + assay + adenine + age, Freedman-Lane permutation p ----
def logit(p): p = np.clip(p / 100, 1e-4, 1 - 1e-4); return np.log(p / (1 - p))
def tstats(Xm, y):
    b, *_ = np.linalg.lstsq(Xm, y, rcond=None); r = y - Xm @ b; df = len(y) - Xm.shape[1]
    s2 = (r @ r) / df; se = np.sqrt(np.diag(s2 * np.linalg.inv(Xm.T @ Xm))); return b, b / se
mv = []
for (cs, h), y0 in lr.groupby(["chrom_set", "handling"]):
    y0 = y0.sort_values("library")
    X = pd.DataFrame({"intercept": 1.0, "sex_M": (y0.sex == "M").astype(float), "assay_Multiome": (y0.assay == "10x Multiome").astype(float),
                      "adenine": (y0.diet == "adenine").astype(float), "age_4mo": (y0.age_months == 4).astype(float)})
    Xm = X.values
    for m in ["pct_any", "pct_any_gain", "pct_any_loss"]:
        y = logit(y0[m].values); b, t_ = tstats(Xm, y)
        for j, term in enumerate(X.columns):
            if term == "intercept": continue
            Xr = np.delete(Xm, j, axis=1); br, *_ = np.linalg.lstsq(Xr, y, rcond=None); fit = Xr @ br; res = y - fit
            null = np.array([tstats(Xm, fit + rng.permutation(res))[1][j] for _ in range(2000)])
            mv.append({"chrom_set": cs, "handling": h, "metric": m, "term": term, "odds_ratio": np.exp(b[j]), "t": t_[j],
                       "p_perm": (1 + (np.abs(null) >= abs(t_[j])).sum()) / 2001, "n_libraries": len(y)})
pd.DataFrame(mv).to_csv(f"{T}/multivariable_all22.csv", index=False)

# ---- celltype x chromosome enrichment: O/E, expected from library x chrom x read-depth bin ----
ncell = c[c.chrom == "chr1"].groupby(["library", "celltype"]).size().rename("n_cells").reset_index()
keep = ncell[ncell.n_cells >= MIN_CELLS].set_index(["library", "celltype"]).index
out = []   # expected is within library x chrom, so flagged chromosomes do not affect the others
for o in ["cna", "gain", "loss"]:
    p_exp = c.groupby(["library", "chrom", "read_depth_bin"])[o].transform("mean")
    g = c.assign(p_exp=p_exp).groupby(["study", "library", "celltype", "chrom"]).agg(obs=(o, "sum"), exp=("p_exp", "sum")).reset_index()
    g = g[g.set_index(["library", "celltype"]).index.isin(keep) & (g.exp > 0)]
    g["log2oe"] = np.log2((g.obs + 0.5) / (g.exp + 0.5)); g["up"] = g.obs > g.exp
    rel = np.array([(st, ch) not in UNRELIABLE for st, ch in zip(g.study, g.chrom)])
    g = pd.concat([g[rel], g.assign(study="joint")])   # per study: reliable only; joint: both studies, all chromosomes
    s = g.groupby(["study", "celltype", "chrom"]).agg(n_libs=("library", "nunique"), obs=("obs", "sum"), exp=("exp", "sum"),
                                                     mean_log2oe=("log2oe", "mean"), frac_libs_up=("up", "mean")).reset_index()
    s["OE"] = s.obs / s.exp; s.insert(1, "outcome", o); out.append(s)
enr = pd.concat(out); enr = enr[enr.exp >= 1]; enr.to_csv(f"{T}/celltype_chrom_enrichment.csv", index=False)
for study, g in enr[enr.study != "joint"].groupby("study"):
    fig, axes = plt.subplots(1, 2, figsize=(19.5, 8.5), gridspec_kw={"wspace": 0.12})
    for ax, o in zip(axes, ["gain", "loss"]):
        m = g[g.outcome == o].pivot(index="celltype", columns="chrom", values="OE").reindex(columns=CHR)
        m = np.log2(m.replace(0, np.nan)); m = m.loc[m.mean(axis=1).sort_values(ascending=False).index]
        im = ax.imshow(m.values, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("d", ["#2b6cb0", "#f2f2f2", "#c8553d"]), vmin=-1.5, vmax=1.5, aspect="auto")
        ax.set_yticks(range(len(m)), m.index); ax.set_xticks(range(len(CHR)), [x[3:] for x in CHR]); ax.set_title(f"{o.capitalize()}: O/E (log2)", loc="left")
    fig.colorbar(im, ax=axes, shrink=0.7, label="log2(O/E)")
    fig.suptitle(f"{study}: working v1 calls (GC + per-chrom dispersion, padj<1e-3), Seurat celltypes", x=0.01, ha="left")
    fig.savefig(f"{OUT}/heatmap_celltype_chrom_{study}{CSFX}{SFX}.png", dpi=100, bbox_inches="tight"); plt.close(fig)

# ---- RNA validation for this call set (from the v1_gex expression runs on the same calls) ----
if CHAOS == "exclude" or CALLS != "v1":
    print("RNA validation not recomputed for this variant"); raise SystemExit
P = f"{V}/results_untrim_pooled/{MODEL}/padj0.001/pooled_dose_response_all_scopes.csv"
cl = pd.concat([pd.read_csv(f"{V}/results_gc_chromdisp_untrim/padj0.001/{s}/chrom_dosage_cell_level_summary.csv").assign(scope=s) for s in ["ADER24", "RAID25", "joint"]])
cl["cell_log2_shift"] = cl.median_log2_cna - cl.median_log2_neutral
cl = cl.pivot_table(index=["scope", "chrom"], columns="state", values=["n_cna", "cell_log2_shift", "p_adj"]).reset_index()
cl.columns = ["scope", "chrom"] + [f"cell_{b}_{a.replace('cell_', '')}" for a, b in cl.columns[2:]]
po = pd.read_csv(P)[["scope", "chrom", "n_libs_loss", "n_libs_gain", "mean_rel_loss", "p_loss_t_adj", "mean_rel_gain", "p_gain_t_adj", "slope_per_copy", "p_slope_adj"]]
po = po.rename(columns={c_: f"pooled_{c_}" for c_ in po.columns if c_ not in ("scope", "chrom")})
rv = cl.merge(po, on=["scope", "chrom"], how="outer")
rv["reliable"] = [(s, ch) not in UNRELIABLE for s, ch in zip(rv.scope, rv.chrom)]
rv[rv.chrom != "chrY"].to_csv(f"{T}/rna_validation_by_chrom.csv", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
print(t[(t.celltype == "ALL") & (t.diet == "all") & (t.sex == "all")].round(2).to_string(index=False))
