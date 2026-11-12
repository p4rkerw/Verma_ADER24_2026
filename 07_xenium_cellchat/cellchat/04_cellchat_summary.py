"""Summarise per-rat spatial CellChat results (results/cellchat/net_<rat>.csv.gz, netP_<rat>.csv.gz from 02_cellchat_rat.R).
Focus cell types: FIB, IPT1, IPT2, MONO (+ LYMPH, PCT/PST as references). Rats: control F031, M061; adenine M112, F081.
1) Directed cell-type pair strength = sum of significant L-R probabilities (pval < 0.05) per rat -> results/cellchat/pair_strength.csv
2) L-R interactions for the focus pairs: present (p < 0.05) in each rat, mean prob per group; 'consistent' = significant in both rats of a group;
   'up_in_adenine' / 'down_in_adenine' = both adenine rats above / below both control rats (prob 0 if not significant).
   -> results/cellchat/focus_interactions.csv
3) Pathway level (netP) for focus pairs -> results/cellchat/focus_pathways.csv
   Probabilities are rescaled to a common scale.distance of 1 (exact; see the comment in the code).
4) Figures: figures/cellchat_pair_strength.png, figures/cellchat_focus_top_LR.png"""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
W = "/mnt/h/scratch/RAID25/ader24_xenium"; R = f"{W}/results/cellchat"
RATS = {"F031": "Control", "M061": "Control", "M112": "Adenine", "F081": "Adenine"}
FOCUS = ["FIB", "IPT1", "IPT2", "MONO"]
net = pd.concat([pd.read_csv(f"{R}/net_{r}.csv.gz").assign(rat=r, group=g) for r, g in RATS.items()])
netP = pd.concat([pd.read_csv(f"{R}/netP_{r}.csv.gz").assign(rat=r, group=g) for r, g in RATS.items()])
# scale.distance differs by rat (02 steps it up until CellChat accepts it). P.spatial = 1 / (distance * scale.distance) multiplies every
# probability (and its bootstrap null), so p-values are unaffected and probabilities rescale exactly: put all rats on scale.distance 1.
import re
SD = {r: float(re.findall(r"scale.distance used: ([0-9.]+)", open(f"{R}/logs/{r}.log").read())[-1]) for r in RATS}; print("scale.distance by rat:", SD)
for df in (net, netP): df["prob"] = df.prob * df.rat.map(SD) / 1.0
net = net[net.pval < 0.05]; netP = netP[netP.pval < 0.05]
S = net.groupby(["rat", "group", "source", "target"]).agg(strength=("prob", "sum"), n_LR=("prob", "size")).reset_index(); S.to_csv(f"{R}/pair_strength.csv", index=False)
def wide(df, keys, val="prob"):
    w = df.pivot_table(index=keys, columns="rat", values=val, aggfunc="sum").reindex(columns=list(RATS)).fillna(0)
    c, a = w[["F031", "M061"]], w[["M112", "F081"]]
    w["mean_control"], w["mean_adenine"] = c.mean(1), a.mean(1)
    w["sig_both_control"], w["sig_both_adenine"] = (c > 0).all(1), (a > 0).all(1)
    w["up_in_adenine"] = a.min(1) > c.max(1); w["down_in_adenine"] = a.max(1) < c.min(1)
    w["log2_ade_vs_ctrl"] = np.log2((w.mean_adenine + 1e-4) / (w.mean_control + 1e-4))
    return w.reset_index()
f = net[net.source.isin(FOCUS) & net.target.isin(FOCUS)]
FI = wide(f, ["source", "target", "interaction_name_2", "pathway_name", "annotation"]); FI.to_csv(f"{R}/focus_interactions.csv", index=False)
fp = netP[netP.source.isin(FOCUS) & netP.target.isin(FOCUS)]
FP = wide(fp, ["source", "target", "pathway_name"]); FP.to_csv(f"{R}/focus_pathways.csv", index=False)
# console summary
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 400)
SW = S.pivot_table(index=["source", "target"], columns="rat", values="strength").reindex(columns=list(RATS)).fillna(0)
print("== directed pair strength (sum of significant L-R probabilities)"); print(SW.loc[[(a, b) for a in FOCUS for b in FOCUS if (a, b) in SW.index]].round(3))
for g in ["adenine", "control"]:
    print(f"\n== top pathways per focus pair, significant in both {g} rats")
    t = FP[FP[f"sig_both_{g}"]].sort_values(f"mean_{g}", ascending=False).groupby(["source", "target"]).head(6)
    print(t.groupby(["source", "target"]).apply(lambda x: ", ".join(f"{p} {v:.3f}" for p, v in zip(x.pathway_name, x[f"mean_{g}"]))).to_string())
print("\n== pathways up in adenine (both adenine rats > both control rats), focus pairs")
print(FP[FP.up_in_adenine].sort_values("mean_adenine", ascending=False).groupby(["source", "target"]).head(8).groupby(["source", "target"]).apply(lambda x: ", ".join(x.pathway_name)).to_string())
print("\n== pathways down in adenine, focus pairs")
print(FP[FP.down_in_adenine].sort_values("mean_control", ascending=False).groupby(["source", "target"]).head(8).groupby(["source", "target"]).apply(lambda x: ", ".join(x.pathway_name)).to_string())
# figures
CT = sorted(set(S.source) | set(S.target))
fig, ax = plt.subplots(1, 3, figsize=(20, 6.5)); mats = {}
for k, g in enumerate(["Control", "Adenine"]):
    M = S[S.group == g].groupby(["source", "target"]).strength.sum().div(2).unstack().reindex(index=CT, columns=CT).fillna(0); mats[g] = M
    im = ax[k].imshow(M.values, cmap="viridis"); ax[k].set_xticks(range(len(CT))); ax[k].set_xticklabels(CT, rotation=90); ax[k].set_yticks(range(len(CT))); ax[k].set_yticklabels(CT)
    ax[k].set_xlabel("receiver"); ax[k].set_ylabel("sender"); ax[k].set_title(f"{g}: signaling strength (mean of 2 rats)"); plt.colorbar(im, ax=ax[k], shrink=0.7)
D = np.log2((mats["Adenine"] + 0.01) / (mats["Control"] + 0.01))
im = ax[2].imshow(D.values, cmap="RdBu_r", vmin=-4, vmax=4); ax[2].set_xticks(range(len(CT))); ax[2].set_xticklabels(CT, rotation=90); ax[2].set_yticks(range(len(CT))); ax[2].set_yticklabels(CT)
ax[2].set_title("log2 Adenine / Control"); plt.colorbar(im, ax=ax[2], shrink=0.7); plt.tight_layout(); plt.savefig(f"{W}/figures/cellchat_pair_strength.png", dpi=130)
pairs = [(a, b) for a in FOCUS for b in FOCUS if a != b] + [("FIB", "FIB"), ("MONO", "MONO")]
fig, axes = plt.subplots(4, 4, figsize=(22, 22)); axes = axes.ravel()
for ax, (a, b) in zip(axes, pairs):
    t = FI[(FI.source == a) & (FI.target == b) & (FI.sig_both_adenine | FI.sig_both_control)]
    t = t.assign(mx=t[["mean_control", "mean_adenine"]].max(1)).sort_values("mx", ascending=False).head(12)[::-1]
    y = np.arange(len(t)); ax.barh(y - 0.2, t.mean_control, 0.4, label="Control", color="#B8D86B"); ax.barh(y + 0.2, t.mean_adenine, 0.4, label="Adenine", color="#2C5AA0")
    ax.set_yticks(y); ax.set_yticklabels([f"{i} ({p})" for i, p in zip(t.interaction_name_2, t.pathway_name)], fontsize=7); ax.set_title(f"{a} -> {b}", fontsize=10); ax.tick_params(axis="x", labelsize=7)
axes[0].legend(fontsize=8)
for ax in axes[len(pairs):]: ax.axis("off")
plt.tight_layout(); plt.savefig(f"{W}/figures/cellchat_focus_top_LR.png", dpi=110)
