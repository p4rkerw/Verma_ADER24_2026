"""Compare spatial Xenium CellChat (ADER24: adenine M112/F081, control F031/M061) with single-nucleus CellChat
(gex_aggr_prep/step5_cellchat.rds; RAID25 multiome, all adenine-fed: Vehicle and DCLK1-IN-1 [DIN1]).
Like-for-like: Xenium adenine vs snRNA Vehicle (both untreated adenine kidneys). snRNA restricted to the categories run on Xenium
(Secreted, ECM-Receptor, Cell-Cell Contact) and to L-R pairs whose genes are all on the Xenium panel (lr_panel_coverage.csv).
Shared cell types: FIB, IPT1, IPT2, MONO, LYMPH, PCT, PST, TAL, ENDO, PEC, PODO (IPT3 excluded: on Xenium it is a control-rat PST cluster).
Xenium interaction = significant (p < 0.05) in both adenine rats, prob = mean (rescaled to scale.distance 1). snRNA = significant (p < 0.05).
Outputs (results/sn_compare/): pair_agreement.csv (per directed pair: n L-R each, overlap, Jaccard, Spearman over the union),
  pathway_agreement_focus.csv, lr_focus_comparison.csv, din1_vs_adenine_axis.csv; figures/sn_vs_xenium_*.png"""
import pandas as pd, numpy as np, re, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
W = "/mnt/h/scratch/RAID25/ader24_xenium"; C = f"{W}/results/sn_compare"; R = f"{W}/results/cellchat"
RATS = {"F031": "Control", "M061": "Control", "M112": "Adenine", "F081": "Adenine"}
SHARED = ["FIB", "IPT1", "IPT2", "MONO", "LYMPH", "PCT", "PST", "TAL", "ENDO", "PEC", "PODO"]; FOCUS = ["FIB", "IPT1", "IPT2", "MONO"]
cov = pd.read_csv(f"{C}/lr_panel_coverage.csv"); okLR = set(cov[cov.all_in_panel & cov.annotation.isin(["Secreted Signaling", "ECM-Receptor", "Cell-Cell Contact"])].interaction_name)
SD = {r: float(re.findall(r"scale.distance used: ([0-9.]+)", open(f"{R}/logs/{r}.log").read())[-1]) for r in RATS}
x = pd.concat([pd.read_csv(f"{R}/net_{r}.csv.gz").assign(rat=r) for r in RATS]); x["prob"] = x.prob * x.rat.map(SD) / 1.0; x = x[x.pval < 0.05]
key = ["source", "target", "interaction_name", "interaction_name_2", "pathway_name"]
xw = x.pivot_table(index=key, columns="rat", values="prob").reindex(columns=list(RATS)).fillna(0).reset_index()
xw["xen_adenine"] = np.where((xw.M112 > 0) & (xw.F081 > 0), (xw.M112 + xw.F081) / 2, 0); xw["xen_control"] = np.where((xw.F031 > 0) & (xw.M061 > 0), (xw.F031 + xw.M061) / 2, 0)
sn = {g: pd.read_csv(f"{C}/sn_net_{g}.csv.gz") for g in ["Vehicle", "DIN1"]}
for g in sn: s = sn[g]; sn[g] = s[(s.pval < 0.05) & s.interaction_name.isin(okLR)][key + ["prob"]].rename(columns={"prob": f"sn_{g}"})
M = xw[key + ["xen_adenine", "xen_control"]].merge(sn["Vehicle"], on=key, how="outer").merge(sn["DIN1"], on=key, how="outer").fillna(0)
M = M[M.source.isin(SHARED) & M.target.isin(SHARED)]
M.to_csv(f"{C}/lr_all_shared_types.csv.gz", index=False)
rows = []
for (a, b), g in M.groupby(["source", "target"]):
    X, S = g.xen_adenine > 0, g.sn_Vehicle > 0; u = X | S
    rho = spearmanr(g.xen_adenine[u], g.sn_Vehicle[u])[0] if u.sum() >= 5 else np.nan
    rows.append((a, b, X.sum(), S.sum(), (X & S).sum(), (X & S).sum() / max(u.sum(), 1), rho, g.xen_adenine.sum(), g.sn_Vehicle.sum()))
A = pd.DataFrame(rows, columns=["source", "target", "n_xenium_adenine", "n_sn_vehicle", "n_both", "jaccard", "spearman_union", "xen_strength", "sn_strength"]); A.to_csv(f"{C}/pair_agreement.csv", index=False)
# expected overlap if the two sets were independent draws from the L-R pairs tested for that cell-type pair (union of pairs significant in any set)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
print("== global: Spearman of directed-pair strength across the 11 shared types:", round(spearmanr(A.xen_strength, A.sn_strength)[0], 3), "(n pairs", len(A), ")")
print("   overall L-R-by-pair overlap: Xenium adenine", (M.xen_adenine > 0).sum(), "| snRNA vehicle", (M.sn_Vehicle > 0).sum(), "| both", ((M.xen_adenine > 0) & (M.sn_Vehicle > 0)).sum())
print("\n== focus pairs"); print(A[A.source.isin(FOCUS) & A.target.isin(FOCUS)].round(3).to_string(index=False))
# pathway level for focus pairs
P = M[M.source.isin(FOCUS) & M.target.isin(FOCUS)].groupby(["source", "target", "pathway_name"])[["xen_adenine", "xen_control", "sn_Vehicle", "sn_DIN1"]].sum().reset_index()
P["where"] = np.select([(P.xen_adenine > 0) & (P.sn_Vehicle > 0), P.xen_adenine > 0, P.sn_Vehicle > 0], ["both", "xenium_only", "snRNA_only"], "neither (control/DIN1 only)")
P.to_csv(f"{C}/pathway_agreement_focus.csv", index=False)
print("\n== focus-pair pathways in adenine kidneys: both / Xenium only / snRNA only (top by strength)")
for (a, b), g in P.groupby(["source", "target"]):
    f = lambda w, col: ", ".join(g[g["where"] == w].sort_values(col, ascending=False).pathway_name.head(8))
    print(f"{a}->{b}\n   both: {f('both', 'xen_adenine')}\n   Xenium only: {f('xenium_only', 'xen_adenine')}\n   snRNA only: {f('snRNA_only', 'sn_Vehicle')}")
# disease axis vs drug: focus-pair pathways changed with adenine on Xenium (both adenine rats > both control rats, or below), and their DIN1/Vehicle ratio in snRNA
xp = x[x.source.isin(FOCUS) & x.target.isin(FOCUS)].groupby(["rat", "source", "target", "pathway_name"]).prob.sum().unstack("rat").reindex(columns=list(RATS)).fillna(0)
up = xp[["M112", "F081"]].min(1) > xp[["F031", "M061"]].max(1); dn = xp[["M112", "F081"]].max(1) < xp[["F031", "M061"]].min(1)
xp["adenine_change"] = np.select([up, dn], ["up", "down"], "none"); xp["log2_ade_ctrl"] = np.log2((xp[["M112", "F081"]].mean(1) + 1e-3) / (xp[["F031", "M061"]].mean(1) + 1e-3))
D = xp.reset_index().merge(P[["source", "target", "pathway_name", "sn_Vehicle", "sn_DIN1"]], how="left").fillna({"sn_Vehicle": 0, "sn_DIN1": 0})
D["log2_din1_vehicle"] = np.log2((D.sn_DIN1 + 1e-3) / (D.sn_Vehicle + 1e-3)); D.to_csv(f"{C}/din1_vs_adenine_axis.csv", index=False)
d = D[(D.adenine_change != "none") & ((D.sn_Vehicle > 0) | (D.sn_DIN1 > 0))]
print("\n== pathways changed by adenine on Xenium (focus pairs) and present in snRNA: does DCLK1-IN-1 move them back?")
for ch in ["up", "down"]:
    t = d[d.adenine_change == ch]
    if len(t): print(f" adenine-{ch}: n = {len(t)}; DIN1 moves opposite in {((np.sign(t.log2_din1_vehicle) == (-1 if ch == 'up' else 1)) & (t.log2_din1_vehicle.abs() > 0.26)).sum()}, same direction in {((np.sign(t.log2_din1_vehicle) == (1 if ch == 'up' else -1)) & (t.log2_din1_vehicle.abs() > 0.26)).sum()}, little change (<1.2x) in {(t.log2_din1_vehicle.abs() <= 0.26).sum()}")
print(d.sort_values("log2_ade_ctrl", ascending=False)[["source", "target", "pathway_name", "adenine_change", "log2_ade_ctrl", "sn_Vehicle", "sn_DIN1", "log2_din1_vehicle"]].round(3).head(40).to_string(index=False))
# figures
fig, ax = plt.subplots(1, 2, figsize=(14, 6))
ax[0].scatter(A.sn_strength, A.xen_strength, s=12, color="grey"); F = A[A.source.isin(FOCUS) & A.target.isin(FOCUS)]
ax[0].scatter(F.sn_strength, F.xen_strength, s=25, color="#E97A4A")
for r in F.itertuples(): ax[0].annotate(f"{r.source}>{r.target}", (r.sn_strength, r.xen_strength), fontsize=7)
ax[0].set_xscale("symlog", linthresh=0.01); ax[0].set_yscale("symlog", linthresh=0.01); ax[0].set_xlabel("snRNA Vehicle (RAID25) strength"); ax[0].set_ylabel("Xenium adenine (ADER24) strength")
ax[0].set_title(f"directed pair strength, panel-matched L-R (rho {spearmanr(A.xen_strength, A.sn_strength)[0]:.2f})", fontsize=10)
F2 = F.sort_values("jaccard"); ax[1].barh(range(len(F2)), F2.jaccard, color="#2C5AA0"); ax[1].set_yticks(range(len(F2))); ax[1].set_yticklabels([f"{a}>{b} (X {x}, sn {s}, both {o})" for a, b, x, s, o in zip(F2.source, F2.target, F2.n_xenium_adenine, F2.n_sn_vehicle, F2.n_both)], fontsize=8)
ax[1].set_xlabel("Jaccard overlap of significant L-R pairs"); ax[1].set_title("focus pairs: L-R overlap, Xenium adenine vs snRNA vehicle", fontsize=10)
plt.tight_layout(); plt.savefig(f"{W}/figures/sn_vs_xenium_agreement.png", dpi=130)
