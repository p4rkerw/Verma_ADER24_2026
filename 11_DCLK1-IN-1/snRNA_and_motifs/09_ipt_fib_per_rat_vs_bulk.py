"""IPT <-> FIB communication per rat (RAID25 snRNA, 08_sn_cellchat_per_rat.R) vs bulk RNA-seq (12 kidneys).
Pairs: IPT1/IPT2/IPT3 -> FIB, FIB -> IPT1/IPT2/IPT3 (each direction kept separate by IPT subtype).
Per rat, prob = CellChat communication probability (0 if not computed); 'sig' = pval < 0.05 in that rat.
Kept: L-R x pair significant in >= 2 of the 6 rats.
Rat-level test: Welch t-test on log2(prob + 1e-4), DIN1 (G07/I09/L12) vs vehicle (A01/C03/F06); also without A01
(vehicle outlier, 2-3x ribosomal reads). 'consistent' = all 3 DIN1 rats on the same side of all 3 vehicle rats.
Bulk: ligand / receptor gene log2FC and p from factor_de/bulk_de.csv.gz (complexes: subunit with the smallest p).
Outputs: results/sn_per_rat/ipt_fib_per_rat.csv, ipt_fib_vs_bulk.csv; figures/ipt_fib_per_rat_vs_bulk.png
"""
import glob, os, re, time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import ttest_ind, spearmanr

R = "/mnt/h/scratch/RAID25"; W = f"{R}/ader24_xenium"; P = f"{W}/results/sn_per_rat"
F = f"{R}/chasm/cna_analysis/v1_working/factor_de"
IPT = ["IPT1", "IPT2", "IPT3"]
EPS = 1e-4

libs = pd.read_csv(f"{P}/libraries.csv")
libs["rat"] = libs.library.str.extract(r"RAID25-([A-Z]\d\d)")[0]
ARM = dict(zip(libs.rat, libs.arm))
VEH = [r for r in libs.rat if ARM[r] == "Vehicle"]; DIN = [r for r in libs.rat if ARM[r] == "DIN1"]
rows = []
for l, rat in zip(libs.library, libs.rat):
    n = pd.read_csv(f"{P}/net_all_{l}.csv.gz")
    n = n[((n.source.isin(IPT)) & (n.target == "FIB")) | ((n.source == "FIB") & (n.target.isin(IPT)))]
    rows.append(n.assign(rat=rat))
n = pd.concat(rows)
key = ["source", "target", "interaction_name", "interaction_name_2", "pathway_name", "annotation"]
prob = n.pivot_table(index=key, columns="rat", values="prob", aggfunc="sum").reindex(columns=VEH + DIN).fillna(0)
sig = n.assign(s=n.pval < 0.05).pivot_table(index=key, columns="rat", values="s", aggfunc="max").reindex(columns=VEH + DIN)
sig = sig.fillna(False).astype(bool)
keep = sig.sum(axis=1) >= 2
prob, sig = prob[keep], sig[keep]
lp = np.log2(prob + EPS)


def stats(cols_v, cols_d):
    t, p = ttest_ind(lp[cols_d], lp[cols_v], axis=1, equal_var=False)
    lfc = lp[cols_d].mean(axis=1) - lp[cols_v].mean(axis=1)
    cons = (lp[cols_d].min(axis=1) > lp[cols_v].max(axis=1)) | (lp[cols_d].max(axis=1) < lp[cols_v].min(axis=1))
    return lfc, p, cons


df = prob.copy()
df.columns = [f"prob_{c}" for c in df.columns]
df["n_sig_veh"] = sig[VEH].sum(axis=1); df["n_sig_din"] = sig[DIN].sum(axis=1)
df["cc_log2fc"], df["cc_p"], df["cc_consistent"] = stats(VEH, DIN)
df["cc_log2fc_noA01"], df["cc_p_noA01"], df["cc_consistent_noA01"] = stats([r for r in VEH if r != "A01"], DIN)
df = df.reset_index()

# bulk
b = pd.read_csv(f"{F}/bulk_de.csv.gz").dropna(subset=["symbol", "pvalue"]).sort_values("pvalue").drop_duplicates("symbol")
B = {s.lower(): (l, p, q) for s, l, p, q in zip(b.symbol, b.log2FoldChange, b.pvalue, b.padj)}


def side(s):
    gs = [g.strip() for g in re.sub(r"[()]", "", s).split("+") if g.strip()]
    hits = [(g, *B[g.lower()]) for g in gs if g.lower() in B]
    return min(hits, key=lambda h: h[2]) if hits else (None, np.nan, np.nan, np.nan)


lr = df.interaction_name_2.str.split(" - ", n=1, expand=True)
L = lr[0].apply(side); Rc = lr[1].apply(side)
df[["bulk_lig_gene", "bulk_lig_lfc", "bulk_lig_p", "bulk_lig_padj"]] = pd.DataFrame(L.tolist(), index=df.index)
df[["bulk_rec_gene", "bulk_rec_lfc", "bulk_rec_p", "bulk_rec_padj"]] = pd.DataFrame(Rc.tolist(), index=df.index)
df["direction"] = np.select([df.source == "FIB"], ["FIB->IPT"], "IPT->FIB")
lig_drives = df.bulk_lig_p.fillna(1) <= df.bulk_rec_p.fillna(1)
df["bulk_gene"] = np.where(lig_drives, df.bulk_lig_gene, df.bulk_rec_gene)
df["bulk_lfc"] = np.where(lig_drives, df.bulk_lig_lfc, df.bulk_rec_lfc)
df["bulk_p"] = np.where(lig_drives, df.bulk_lig_p, df.bulk_rec_p)
df["bulk_padj"] = np.where(lig_drives, df.bulk_lig_padj, df.bulk_rec_padj)
agree = np.sign(df.bulk_lfc) == np.sign(df.cc_log2fc)
df["call"] = np.select(
    [(df.cc_p < 0.05) & (df.bulk_p < 0.05) & agree,
     (df.cc_p < 0.05) & (df.bulk_p < 0.05) & ~agree,
     (df.cc_p < 0.05),
     (df.bulk_p < 0.05) & agree & df.cc_consistent],
    ["both, same direction", "both, opposite", "per-rat CellChat only", "bulk + consistent per-rat trend"], "")
df = df.sort_values(["call", "cc_p"], ascending=[False, True])
df.to_csv(f"{P}/ipt_fib_vs_bulk.csv", index=False)

print(f"rats: vehicle {VEH}, DIN1 {DIN}; IPT<->FIB L-R x pairs kept (sig in >=2 rats): {len(df)}")
print(df.groupby("direction").size().to_string())
print("\ncalls:"); print(df.call.value_counts().to_string())
sel = df[df.call != ""]
show = ["direction", "source", "target", "interaction_name", "cc_log2fc", "cc_p", "cc_consistent", "cc_p_noA01",
        "bulk_gene", "bulk_lfc", "bulk_p", "call"]
pd.set_option("display.width", 260)
print(sel[show].round(3).to_string(index=False))
m = df.dropna(subset=["bulk_lfc"])
print("\nSpearman per-rat CellChat log2FC vs bulk log2FC of driving gene: %.2f (n=%d)" % (spearmanr(m.cc_log2fc, m.bulk_lfc)[0], len(m)))

# ---- figure
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
COL = {"both, same direction": "#0b0b0b", "per-rat CellChat only": "#2a78d6",
       "bulk + consistent per-rat trend": "#eb6834", "both, opposite": "#e87ba4"}
fig, axes = plt.subplots(1, 2, figsize=(9.6, 5.0), sharey=True)
for ax, d in zip(axes, ("IPT->FIB", "FIB->IPT")):
    x = df[(df.direction == d) & df.bulk_lfc.notna()]
    bg = x[x.call == ""]
    ax.scatter(bg.bulk_lfc, bg.cc_log2fc.clip(-6, 6), s=7, color=GRID, zorder=1)
    for c, col in COL.items():
        y = x[x.call == c]
        ax.scatter(y.bulk_lfc, y.cc_log2fc.clip(-6, 6), s=26, color=col, edgecolor="white", lw=0.5, zorder=3)
    lab = x[x.call != ""].sort_values("cc_log2fc", ascending=False).reset_index(drop=True)
    # label column in the upper-left corner with leader lines (labels would overlap at shared bulk x)
    x0 = ax.get_xlim()[0] if False else x.bulk_lfc.min() - 0.05
    ys = [5.6 - 0.42 * k for k in range(len(lab))]
    for r, yl in zip(lab.itertuples(), ys):
        ax.annotate(f"{r.source}>{r.target} {r.interaction_name}", xy=(r.bulk_lfc, max(-6, min(6, r.cc_log2fc))),
                    xytext=(x0, yl), textcoords="data", fontsize=5.5, color=COL.get(r.call, INK2), va="center", ha="left",
                    arrowprops=dict(arrowstyle="-", color=COL.get(r.call, INK2), lw=0.4, alpha=0.6, shrinkA=0, shrinkB=3))
    ax.set_ylim(-6.3, 6.3)
    ax.axhline(0, color=MUTED, lw=0.8); ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_title(d.replace("->", " → "), color=INK, fontsize=9)
    ax.set_xlabel("Bulk RNA-seq log2FC (ligand or receptor gene with smaller p)")
    ax.spines[["top", "right"]].set_visible(False); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
axes[0].set_ylabel("Per-rat CellChat log2FC, DIN1 vs vehicle\n(mean of 3 vs 3 rats; clipped ±6)")
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=f"{k} (n={(df.call == k).sum()})") for k, c in COL.items()] +
           [Line2D([], [], marker="o", ls="", color=GRID, label="other")],
           loc="upper center", ncol=5, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 1.04))
fig.tight_layout()
fig.text(0.01, -0.05, "RAID25 snRNA CellChat run per rat (vehicle A01/C03/F06, DCLK1-IN-1 G07/I09/L12); L-R x pairs significant in >= 2 rats. "
         "CellChat: Welch t on log2(prob), p < 0.05. Bulk: 12 kidneys, p < 0.05.\n'bulk + consistent per-rat trend' = bulk p < 0.05 "
         "and all 3 DIN1 rats beyond all 3 vehicle rats in the same direction. Every coloured point is labelled.",
         fontsize=6.5, color=MUTED)
for ext in ("png", "svg"):
    out = f"{W}/figures/ipt_fib_per_rat_vs_bulk.{ext}"
    for _ in range(5):
        try:
            fig.savefig(out, dpi=300, bbox_inches="tight"); break
        except OSError:
            time.sleep(2)
    else:
        out = out.replace(f".{ext}", f"_new.{ext}"); fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)
