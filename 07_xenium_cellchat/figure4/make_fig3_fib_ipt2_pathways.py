"""Figure 3 add-on panels: the specific pathways between FIB and IPT2 (ADER24 Xenium, control F031/M061 vs CKD M112/F081).
H  Pathway strength per rat, FIB -> IPT2 and IPT2 -> FIB (CellChat netP, common scale.distance; 0 = not significant).
I  Ligand / receptor expression behind those pathways: % of cells expressing and mean log-normalized expression in FIB
   and IPT2, per group (mean of the 2 rats). Genes = ligands and receptor subunits of the significant FIB<->IPT2 L-R pairs.
J  Spatial: in the densest FIB-IPT2 field of one control (M061) and one CKD (M112) section, ligand-expressing senders,
   receptor-expressing receivers and sender-receiver pairs within 25 um, for COLLAGEN (FIB Col1a1/Col1a2 -> IPT2
   Itga1/Itgb1) and PDGF (IPT2 Pdgfa -> FIB Pdgfra/Pdgfrb). Counts = pairs per 1,000 cells in the whole section.
Inputs: ader24_xenium/results/cellchat/net_<rat>.csv.gz, netP_<rat>.csv.gz, logs (scale.distance); data/meta.csv.gz;
        data/step2_xenium_adata_filt.h5ad (X = log-normalized). Outputs: fig3H/I/J_*.png/.svg (this folder).
"""
import re, time, matplotlib.ticker, numpy as np, pandas as pd, h5py, scipy.sparse as sp, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree

X = "/mnt/h/scratch/RAID25/ader24_xenium"; R = f"{X}/results/cellchat"; O = "/mnt/h/scratch/RAID25/figures/figure3_cellchat"
CTRL, CKD = ["F031", "M061"], ["M112", "F081"]; RATS = CTRL + CKD; GRP = {r: ("Control" if r in CTRL else "CKD") for r in RATS}
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
C_CTRL, C_CKD, C_FIB, C_IPT2 = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
SEQ = LinearSegmentedColormap.from_list("seq", ["#f0efec", "#b7d3f6", "#5598e7", "#1c5cab", "#0d366b"])
plt.rcParams.update({"font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
def save(fig, name):
    for e in ("png", "svg"):
        for _ in range(5):
            try: fig.savefig(f"{O}/{name}.{e}", dpi=300, bbox_inches="tight"); break
            except OSError: time.sleep(2)
        else: fig.savefig(f"{O}/{name}_new.{e}", dpi=300, bbox_inches="tight")
    plt.close(fig); print("wrote", name)

SD = {r: float(re.findall(r"scale.distance used: ([0-9.]+)", open(f"{R}/logs/{r}.log").read())[-1]) for r in RATS}
net = pd.concat([pd.read_csv(f"{R}/net_{r}.csv.gz").assign(rat=r) for r in RATS]); net["prob"] *= net.rat.map(SD)
netP = pd.concat([pd.read_csv(f"{R}/netP_{r}.csv.gz").assign(rat=r) for r in RATS]); netP["prob"] *= netP.rat.map(SD)
net, netP = net[net.pval < 0.05], netP[netP.pval < 0.05]
DIRS = [("FIB", "IPT2"), ("IPT2", "FIB")]

# ---------- H. pathway strength per rat ----------
fig, axes = plt.subplots(1, 2, figsize=(9.4, 5.2))
for ax, (s, t) in zip(axes, DIRS):
    d = netP[(netP.source == s) & (netP.target == t)].pivot_table(index="pathway_name", columns="rat", values="prob", aggfunc="sum")
    d = d.reindex(columns=RATS).fillna(0); d = d[d.max(1) > 0]
    d["c"], d["k"] = d[CTRL].mean(1), d[CKD].mean(1); d = d.sort_values("k")
    for i, (p, r) in enumerate(d.iterrows()):
        up, dn = r[CKD].min() > r[CTRL].max(), r[CKD].max() < r[CTRL].min()
        ax.plot([r.c, r.k], [i, i], color=INK if (up or dn) else GRID, lw=1.2, zorder=1)
        ax.scatter(r[CTRL], [i, i], s=20, color=C_CTRL, edgecolor="white", lw=0.5, zorder=3)
        ax.scatter(r[CKD], [i, i], s=20, color=C_CKD, edgecolor="white", lw=0.5, zorder=3)
        if up or dn: ax.text(1.02, i, "▲ all 4 rats" if up else "▼ all 4 rats", transform=ax.get_yaxis_transform(), fontsize=6.5, color=INK2, va="center")
    ax.set_yticks(range(len(d)), d.index); ax.set_xscale("symlog", linthresh=1e-4); ax.set_xlim(left=0)
    ax.set_xlabel("Pathway communication probability (dot = rat)"); ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"{s} → {t}", fontsize=9, color=INK, loc="left")
axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color=C_CTRL, label="Control rat"), Line2D([], [], marker="o", ls="", color=C_CKD, label="CKD rat"),
                        Line2D([], [], color=INK, label="black line = all CKD beyond all controls")], frameon=False, fontsize=7,
               loc="upper center", bbox_to_anchor=(1.1, -0.12), ncol=3)
fig.suptitle("H  Pathways between FIB and IPT2, per rat", x=0.01, ha="left", fontsize=9.5, color=INK)
fig.subplots_adjust(left=0.09, right=0.9, wspace=0.62, top=0.88, bottom=0.17); save(fig, "fig3H_FIB_IPT2_pathways_per_rat")

# ---------- H2. same pathways centred on the controls: log2(rat / control mean) ----------
# Bar = log2((mean CKD + eps) / (mean control + eps)); dots = each rat's log2((rat + eps) / (mean control + eps)), so the control
# rats scatter around 0. eps = 1e-5 (about the 5th percentile of significant FIB<->IPT2 pathway probabilities) keeps
# pathways that are absent (0) in controls finite; their bars mean "from essentially none".
EPS = 1e-5
_rc = plt.rc_context({"font.size": 12.5, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})   # black text, font 1.56x the default panels
_rc.__enter__()
fig, axes = plt.subplots(1, 2, figsize=(12.6, 7.0), sharex=True)
lim = 0
for ax, (s, t) in zip(axes, DIRS):
    d = netP[(netP.source == s) & (netP.target == t)].pivot_table(index="pathway_name", columns="rat", values="prob", aggfunc="sum")
    d = d.reindex(columns=RATS).fillna(0); d = d[d.max(1) > 0]
    cm = d[CTRL].mean(1)
    L = np.log2((d[RATS].add(EPS)).div(cm + EPS, axis=0))
    bar = np.log2((d[CKD].mean(1) + EPS) / (cm + EPS))
    order = bar.sort_values().index; L, bar, d = L.loc[order], bar.loc[order], d.loc[order]
    for i, p in enumerate(order):
        up, dn = d.loc[p, CKD].min() > d.loc[p, CTRL].max(), d.loc[p, CKD].max() < d.loc[p, CTRL].min()
        ax.barh(i, bar[p], height=0.62, color="#b9b8b3" if (up or dn) else "#e4e3df", zorder=1)
        ax.scatter(L.loc[p, CTRL], [i - 0.12] * 2, s=36, color=C_CTRL, edgecolor="white", lw=0.6, zorder=3)
        ax.scatter(L.loc[p, CKD], [i + 0.12] * 2, s=36, color=C_CKD, edgecolor="white", lw=0.6, zorder=3)
    ax.axvline(0, color=INK2, lw=0.9, zorder=2)
    ax.set_yticks(range(len(order)), [f"{p} †" if d.loc[p, CTRL].max() == 0 else p for p in order]); ax.set_ylim(-0.6, len(order) - 0.4)
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(f"{s} → {t}", fontsize=14.04, color=INK, loc="left", pad=16)
    ax.set_xlabel("log2 (CKD / control mean)")
    lim = max(lim, np.nanmax(np.abs(L.values)))
lim = np.ceil(lim) + 0.5
for ax in axes:
    ax.set_xlim(-lim, lim); ax.xaxis.set_major_locator(matplotlib.ticker.MultipleLocator(4 if lim > 6 else 2))
    ax.text(0.02, 1.0, "← lower in CKD", transform=ax.transAxes, fontsize=10.14, color=INK, va="bottom")
    ax.text(0.98, 1.0, "higher in CKD →", transform=ax.transAxes, fontsize=10.14, color=INK, va="bottom", ha="right")
axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color=C_CTRL, label="Control rat"), Line2D([], [], marker="o", ls="", color=C_CKD, label="CKD rat"),
                        plt.Rectangle((0, 0), 1, 1, color="#b9b8b3", label="bar = CKD mean, all 4 rats agree"),
                        plt.Rectangle((0, 0), 1, 1, color="#e4e3df", label="bar = CKD mean, rats overlap")],
               frameon=False, fontsize=10.92, loc="upper center", bbox_to_anchor=(1.12, -0.15), ncol=2)
fig.suptitle("H  Pathways between FIB and IPT2 in CKD, relative to controls\n(0 = control mean; pseudocount 1e-5; † = not detected in either control)",
             x=0.01, ha="left", fontsize=14.82, color=INK)
fig.subplots_adjust(left=0.12, right=0.98, wspace=0.45, top=0.82, bottom=0.25); save(fig, "fig3H_FIB_IPT2_pathways_log2fc")
_rc.__exit__(None, None, None)

# ---------- expression for I and J ----------
keep_p = ["COLLAGEN", "LAMININ", "FN1", "PDGF", "GAS", "THBS", "SPP1", "HGF", "NCAM", "MK", "APP", "IGF", "SEMA3", "TGFb", "NOTCH"]
lr = net[[(a, b) in DIRS for a, b in zip(net.source, net.target)]]
lr = lr[lr.pathway_name.isin(keep_p)].drop_duplicates(["source", "target", "pathway_name", "ligand", "receptor"])
f = h5py.File(f"{X}/data/step2_xenium_adata_filt.h5ad", "r")
v = f["var"]; names = np.array([x.decode() if isinstance(x, bytes) else x for x in v[v.attrs["_index"]][:]])
gl = {}
for r in lr.itertuples():
    for g in [r.ligand] + str(r.receptor).split("_"):
        g = g[0].upper() + g[1:] if g else g
        if g in names: gl.setdefault((r.pathway_name, r.source, r.target), {"L": set(), "R": set()})["L" if g == r.ligand or g == r.ligand.capitalize() else "R"].add(g)
genes = sorted({g for d in gl.values() for k in d for g in d[k]} | {"Col1a1", "Col1a2", "Itga1", "Itgb1", "Pdgfa", "Pdgfra", "Pdgfrb"})
col = {g: int(np.where(names == g)[0][0]) for g in genes if g in names}
Xg = f["X"]; shape = Xg.attrs["shape"]
M = sp.csr_matrix((Xg["data"][:], Xg["indices"][:], Xg["indptr"][:]), shape=tuple(shape))[:, list(col.values())].toarray()
E = pd.DataFrame(M, columns=list(col))
meta = pd.read_csv(f"{X}/data/meta.csv.gz", low_memory=False).rename(columns={"rat_id": "rat"})
assert len(meta) == len(E), (len(meta), len(E))
E["rat"], E["celltype"] = meta.rat.to_numpy(), meta.celltype.to_numpy()

# ---------- I. ligand / receptor dot plot ----------
rows = []   # (pathway, direction, role, gene)
for (p, s, t), d in sorted(gl.items(), key=lambda kv: (kv[0][1] != "FIB", kv[0][0])):
    for g in sorted(d["L"]): rows.append((p, f"{s}→{t}", "ligand", g, s))
    for g in sorted(d["R"] - d["L"]): rows.append((p, f"{s}→{t}", "receptor", g, t))
rows = pd.DataFrame(rows, columns=["pathway", "dir", "role", "gene", "cell"]).drop_duplicates(["dir", "pathway", "gene", "role"])
sub = E[E.celltype.isin(["FIB", "IPT2"])]
stat = []
for (rat, ct), x in sub.groupby(["rat", "celltype"]):
    for g in col: stat.append((rat, ct, g, (x[g] > 0).mean() * 100, x[g].mean()))
st = pd.DataFrame(stat, columns=["rat", "celltype", "gene", "pct", "mean"]); st["group"] = st.rat.map(GRP)
st = st.groupby(["group", "celltype", "gene"])[["pct", "mean"]].mean().reset_index()
COLS = [("FIB", "Control"), ("FIB", "CKD"), ("IPT2", "Control"), ("IPT2", "CKD")]
fig, ax = plt.subplots(figsize=(5.6, 0.22 * len(rows) + 1.6))
vmax = st["mean"].quantile(0.98)
for i, r in enumerate(rows.itertuples()):
    for j, (ct, g) in enumerate(COLS):
        q = st[(st.celltype == ct) & (st.group == g) & (st.gene == r.gene)]
        if not len(q): continue
        ax.scatter(j, i, s=4 + 1.6 * q.pct.iloc[0], c=[SEQ(float(min(q["mean"].iloc[0] / vmax, 1.0)))], edgecolor=INK if ct == r.cell else "none",
                   lw=0.8, zorder=3)
ax.set_yticks(range(len(rows)), [f"{g}  ({'L' if ro == 'ligand' else 'R'})" for g, ro in zip(rows.gene, rows.role)], fontsize=7)
ax.set_xticks(range(4), [f"{c}\n{g}" for c, g in COLS]); ax.xaxis.tick_top(); ax.invert_yaxis()
ax.set_xlim(-0.6, 3.6); ax.axvline(1.5, color=GRID, lw=1)
prev = None
for i, r in enumerate(rows.itertuples()):
    lab = f"{r.dir}  {r.pathway}"
    if lab != prev:
        ax.axhline(i - 0.5, color=GRID, lw=0.8); ax.text(3.75, i, lab, fontsize=7, color=INK, va="center", fontweight="bold"); prev = lab
sm = plt.cm.ScalarMappable(cmap=SEQ, norm=plt.Normalize(0, vmax)); cb = fig.colorbar(sm, ax=ax, shrink=0.25, pad=0.32, anchor=(0, 1))
cb.set_label(f"mean log-normalized expression (capped at {vmax:.2f})", fontsize=7)
for pct in (10, 50, 90): ax.scatter([], [], s=4 + 1.6 * pct, color=MUTED, label=f"{pct}% of cells")
ax.scatter([], [], s=40, facecolor="white", edgecolor=INK, label="ringed = the cell type\nthat sends/receives")
ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.32, 0.62), labelspacing=1.2)
ax.set_title("I  Ligands (L) and receptors (R) of the FIB ↔ IPT2 pathways (mean of 2 rats per group)", fontsize=8.5, color=INK, loc="left", pad=30)
for s_ in ax.spines.values(): s_.set_visible(False)
ax.tick_params(length=0)
save(fig, "fig3I_FIB_IPT2_LR_expression")

# ---------- J. spatial maps of signaling-capable contacts ----------
PW = [("COLLAGEN", "FIB", ["Col1a1", "Col1a2"], "IPT2", ["Itga1", "Itgb1"]), ("PDGF", "IPT2", ["Pdgfa"], "FIB", ["Pdgfra", "Pdgfrb"])]
xy = meta[["x", "y"]].to_numpy()
fig, axes = plt.subplots(2, 2, figsize=(9.0, 9.4))
for c_i, rat in enumerate(["M061", "M112"]):
    m = (meta.rat == rat).to_numpy()
    fi, ii = m & (meta.celltype == "FIB").to_numpy(), m & (meta.celltype == "IPT2").to_numpy()
    t = cKDTree(xy[fi]); has = np.array([len(p) > 0 for p in t.query_ball_point(xy[ii], 25)])
    pts = xy[ii][has]; cen = pts[np.argmax(cKDTree(pts).query_ball_point(pts, 200, return_length=True))]
    inwin = m & (np.abs(xy[:, 0] - cen[0]) < 200) & (np.abs(xy[:, 1] - cen[1]) < 200)
    for r_i, (pw, snd, lg, rcv, rc) in enumerate(PW):
        ax = axes[r_i, c_i]
        S = m & (meta.celltype == snd).to_numpy() & (E[lg].sum(1) > 0).to_numpy()
        Rr = m & (meta.celltype == rcv).to_numpy() & (E[rc] > 0).all(1).to_numpy() if len(rc) > 1 and pw == "COLLAGEN" else \
             m & (meta.celltype == rcv).to_numpy() & (E[rc].sum(1) > 0).to_numpy()
        tr = cKDTree(xy[Rr]); prs = tr.query_ball_point(xy[S], 25); npair = sum(len(p) for p in prs)
        per1k = npair / m.sum() * 1000
        ax.scatter(xy[inwin, 0], xy[inwin, 1], s=1.5, color="#d9d8d3", lw=0)
        sw, rw = S & inwin, Rr & inwin
        for (x0, y0), nb in zip(xy[sw], cKDTree(xy[rw]).query_ball_point(xy[sw], 25) if rw.sum() else []):
            for j in nb: ax.plot([x0, xy[rw][j, 0]], [y0, xy[rw][j, 1]], color=INK2, lw=0.3, alpha=0.55, zorder=2)
        ax.scatter(xy[sw, 0], xy[sw, 1], s=8, color=C_FIB if snd == "FIB" else C_IPT2, lw=0, zorder=3, label=f"{snd} expressing {'/'.join(lg)}")
        ax.scatter(xy[rw, 0], xy[rw, 1], s=8, facecolor="white", edgecolor=C_IPT2 if rcv == "IPT2" else C_FIB, lw=0.8, zorder=3,
                   label=f"{rcv} expressing {'+'.join(rc) if pw == 'COLLAGEN' else '/'.join(rc)}")
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); [s_.set_visible(False) for s_ in ax.spines.values()]
        ax.plot([cen[0] - 190, cen[0] - 90], [cen[1] - 192] * 2, color=INK, lw=1.5); ax.text(cen[0] - 140, cen[1] - 184, "100 µm", ha="center", fontsize=6.5)
        ax.set_title(f"{pw}: {snd} → {rcv}, {GRP[rat]} ({rat})\nsender–receiver pairs ≤ 25 µm: {per1k:.1f} per 1,000 cells (whole section)",
                     fontsize=7.5, color=INK, loc="left")
        if c_i == 0: ax.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6.5, loc="lower right", markerscale=1.5)
fig.suptitle("J  Where COLLAGEN (FIB→IPT2) and PDGF (IPT2→FIB) signaling can occur: ligand+ senders, receptor+ receivers, pairs within 25 µm",
             x=0.01, ha="left", fontsize=9, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.965)); save(fig, "fig3J_spatial_COLLAGEN_PDGF")
