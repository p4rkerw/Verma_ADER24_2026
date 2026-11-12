"""Figure 4 (long-read): isoform switching in CKD vs control and its relation to injured-PT expression; Pdgfa and Dclk1 isoforms.
Inputs: results/switch/dtu_transcripts.csv.gz, dtu_genes.csv (08_isoform_switching.R; ADER24 adenine vs RAGE24 young controls,
  ~ ckd + sex + log intron-retention); data counts/meta; data/structures/pdgfra_dclk1_exons.gtf (IsoQuant extended annotation);
  snRNA: v1_working/factor_de/de_all_celltype.csv.gz (celltype identity, 22 rats), de_all.csv.gz (ADER24 diet = adenine vs control
  per celltype), expr_groups.csv.gz; snrna/results/dclk1_by_celltype.csv (Dclk1 alpha vs kinase per celltype).
snRNA gene categories (hierarchical): injured-PT marker (IPT1/IPT2/IPT3 identity log2FC > 1, padj < 0.05) > healthy-PT marker
  (PCT/PST) > other-celltype marker > no marker. Flags: adenine-induced in injured PT (ADER24 diet DE in IPT1 or IPT2, log2FC > 1,
  padj < 0.05), adenine-repressed (log2FC < -1).
Test: logistic regression switching ~ category + mean log2CPM (long read) + log(number of tested transcripts); OR vs "no marker".
Outputs: results/switch/switch_vs_snrna.csv, switch_enrichment.csv; /mnt/h/scratch/RAID25/figures/figure4_longread/fig4*.png/.svg
"""
import re, time, collections, numpy as np, pandas as pd, matplotlib, statsmodels.formula.api as smf
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import fisher_exact

L = "/mnt/h/scratch/RAID25/ader24_longread"; F = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/factor_de"
O = "/mnt/h/scratch/RAID25/figures/figure4_longread"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
C_CTRL, C_CKD, C_GAIN, C_LOSS = "#2a78d6", "#eb6834", "#e34948", "#2a78d6"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})
def save(fig, name):
    for e in ("png", "svg"):
        for _ in range(5):
            try: fig.savefig(f"{O}/{name}.{e}", dpi=300, bbox_inches="tight"); break
            except OSError: time.sleep(2)
    plt.close(fig); print("wrote", name)

tx = pd.read_csv(f"{L}/results/switch/dtu_transcripts.csv.gz", low_memory=False); genes = pd.read_csv(f"{L}/results/switch/dtu_genes.csv")
tx["switching"] = tx.switching.fillna(False).astype(bool)
genes["switching"] = genes.switching.fillna(False).astype(bool)   # 5 genes with no reads in one group have undefined isoform fractions

# ---------- snRNA categories ----------
idt = pd.read_csv(f"{F}/de_all_celltype.csv.gz", usecols=["gene", "log2FoldChange", "padj", "celltype"])
mk = idt[(idt.padj < 0.05) & (idt.log2FoldChange > 1)]
ipt = set(mk[mk.celltype.isin(["IPT1", "IPT2", "IPT3"])].gene); hpt = set(mk[mk.celltype.isin(["PCT", "PST"])].gene)
oth = set(mk[~mk.celltype.isin(["IPT1", "IPT2", "IPT3", "PCT", "PST"])].gene)
de = pd.read_csv(f"{F}/de_all.csv.gz", usecols=["gene", "log2FoldChange", "padj", "contrast", "celltype"], low_memory=False)
dd = de[(de.contrast == "diet") & de.celltype.isin(["IPT1", "IPT2"]) & (de.padj < 0.05)]
ind, rep = set(dd[dd.log2FoldChange > 1].gene), set(dd[dd.log2FoldChange < -1].gene)
ipt2_lfc = idt[idt.celltype == "IPT2"].set_index("gene").log2FoldChange
sn_genes = set(idt.gene)
g = genes[genes.gene.isin(sn_genes)].copy()
g["category"] = np.select([g.gene.isin(ipt), g.gene.isin(hpt), g.gene.isin(oth)],
                          ["injured-PT marker", "healthy-PT marker", "other-celltype marker"], "no marker")
g["adenine_IPT"] = np.select([g.gene.isin(ind), g.gene.isin(rep)], ["induced", "repressed"], "unchanged")
g["ipt2_identity_lfc"] = g.gene.map(ipt2_lfc); g["log_ntx"] = np.log(g.n_tx); g["sw"] = g.switching.astype(int)
g.to_csv(f"{L}/results/switch/switch_vs_snrna.csv", index=False)
print(f"genes tested {len(genes)}; matched to snRNA {len(g)}; switching {g.sw.sum()} ({100 * g.sw.mean():.1f}%)")
CATS = ["injured-PT marker", "healthy-PT marker", "other-celltype marker", "no marker"]
rows = []
fit = smf.logit("sw ~ C(category, Treatment('no marker')) + mean_logCPM + log_ntx", g).fit(disp=0)
for c in CATS[:-1]:
    k = f"C(category, Treatment('no marker'))[T.{c}]"; ci = fit.conf_int().loc[k]
    rows.append(dict(term=c, n=int((g.category == c).sum()), pct_switch=100 * g[g.category == c].sw.mean(),
                     OR_adj=np.exp(fit.params[k]), lo=np.exp(ci[0]), hi=np.exp(ci[1]), p_adj=fit.pvalues[k]))
rows.append(dict(term="no marker", n=int((g.category == "no marker").sum()), pct_switch=100 * g[g.category == "no marker"].sw.mean(),
                 OR_adj=1, lo=np.nan, hi=np.nan, p_adj=np.nan))
fit2 = smf.logit("sw ~ C(adenine_IPT, Treatment('unchanged')) + mean_logCPM + log_ntx", g).fit(disp=0)
for c in ["induced", "repressed"]:
    k = f"C(adenine_IPT, Treatment('unchanged'))[T.{c}]"; ci = fit2.conf_int().loc[k]
    rows.append(dict(term=f"adenine-{c} in injured PT", n=int((g.adenine_IPT == c).sum()), pct_switch=100 * g[g.adenine_IPT == c].sw.mean(),
                     OR_adj=np.exp(fit2.params[k]), lo=np.exp(ci[0]), hi=np.exp(ci[1]), p_adj=fit2.pvalues[k]))
rows.append(dict(term="adenine-unchanged in injured PT", n=int((g.adenine_IPT == "unchanged").sum()),
                 pct_switch=100 * g[g.adenine_IPT == "unchanged"].sw.mean(), OR_adj=1, lo=np.nan, hi=np.nan, p_adj=np.nan))
enr = pd.DataFrame(rows); enr.to_csv(f"{L}/results/switch/switch_enrichment.csv", index=False)
pd.set_option("display.width", 200); print(enr.round(3).to_string(index=False))

# ---------- 4A volcano ----------
t = tx.dropna(subset=["fdr"]).copy(); t["nl"] = -np.log10(t.fdr.clip(lower=1e-30))
fig, ax = plt.subplots(figsize=(6.2, 5.0))
bg = t[~t.switching]; ax.scatter(bg.dIF, bg.nl, s=3, color="#cfcec9", lw=0, rasterized=True)
for sgn, col, lab in [(1, C_GAIN, "gained in CKD"), (-1, C_LOSS, "lost in CKD")]:
    s = t[t.switching & (np.sign(t.dIF) == sgn)]
    ax.scatter(s.dIF, s.nl, s=5, color=col, lw=0, label=f"{lab} (n = {len(s):,})", rasterized=True)
ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls="--"); [ax.axvline(v, color=MUTED, lw=0.7, ls="--") for v in (-0.1, 0.1)]
lab = t[t.switching].assign(sc=lambda d: d.nl * d.dIF.abs()).sort_values("sc", ascending=False).drop_duplicates("gene").head(12)
for r in lab.itertuples(): ax.annotate(r.gene, (r.dIF, r.nl), xytext=(4 if r.dIF > 0 else -4, 2), textcoords="offset points",
                                       fontsize=8, ha="left" if r.dIF > 0 else "right", color=INK)
for gname in ["Pdgfa", "Dclk1"]:
    for r in t[t.gene == gname].itertuples():
        ax.scatter(r.dIF, r.nl, s=28, facecolor="none", edgecolor=INK, lw=1, zorder=4)
    r = t[t.gene == gname].sort_values("dIF", key=abs).iloc[-1]
    ax.annotate(gname, (r.dIF, r.nl), xytext=(6, 6), textcoords="offset points", fontsize=8.5, fontweight="bold")
ax.set_xlabel("Δ isoform fraction (CKD − control)"); ax.set_ylabel("−log10 FDR (isoform usage)")
ax.legend(frameon=False, fontsize=8.5, loc="upper left"); ax.set_title(
    f"A  Isoform switching in CKD: {g.sw.sum():,} of {len(g):,} genes ({100 * g.sw.mean():.0f}%)\n(FDR < 0.05 and |ΔIF| ≥ 0.1; 12 adenine vs 12 age-matched control rats)",
    loc="left", fontsize=10, color=INK)
save(fig, "fig4A_switch_volcano")

# ---------- 4B composition of gained vs lost isoforms ----------
def cat(r):
    if r.ir: return "intron retention"
    s = str(r.structural_category)
    return {"full-splice_match (reference)": "reference", "full-splice_match": "reference", "incomplete-splice_match": "5'/3' fragment",
            "novel_in_catalog": "novel (known junctions)", "novel_not_in_catalog": "novel (new junctions)"}.get(s, "other")
t["iso"] = [cat(r) for r in t.itertuples()]
ORDER = ["reference", "novel (known junctions)", "novel (new junctions)", "intron retention", "5'/3' fragment", "other"]
COLS = ["#b9b8b3", "#86b6ef", "#2a78d6", "#e34948", "#eda100", "#e4e3df"]
grp = {"all tested": t, "lost in CKD": t[t.switching & (t.dIF < 0)], "gained in CKD": t[t.switching & (t.dIF > 0)]}
fig, ax = plt.subplots(figsize=(6.4, 2.8))
for i, (k, d) in enumerate(grp.items()):
    fr = d.iso.value_counts(normalize=True).reindex(ORDER).fillna(0) * 100; left = 0
    for c, col in zip(ORDER, COLS):
        ax.barh(i, fr[c], left=left, color=col, edgecolor="white", lw=1.5, height=0.62, label=c if i == 0 else None)
        if fr[c] >= 7: ax.text(left + fr[c] / 2, i, f"{fr[c]:.0f}", ha="center", va="center", fontsize=8, color=INK)
        left += fr[c]
    ax.text(101, i, f"n = {len(d):,}", va="center", fontsize=8.5)
ax.set_yticks(range(3), list(grp)); ax.set_xlim(0, 100); ax.set_xlabel("% of transcripts")
ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.32))
ax.set_title("B  Which isoforms CKD gains or loses (IsoQuant structural class)", loc="left", fontsize=10, color=INK)
save(fig, "fig4B_switch_isoform_classes")

# ---------- 4B2 same composition, split by whether the gene is expressed in injured PT (snRNA) ----------
eg = pd.read_csv(f"{F}/expr_groups.csv.gz")
ipt_expr = set(eg[eg.celltype.isin(["IPT1", "IPT2"]) & (eg[["ADER24 adenine F", "ADER24 adenine M"]].mean(1) >= 3)].gene)
SETS = [("injured-PT marker genes", t[t.gene.isin(ipt)]),
        ("expressed in injured PT", t[t.gene.isin(ipt_expr) & t.gene.isin(sn_genes)]),
        ("not expressed in injured PT", t[~t.gene.isin(ipt_expr) & t.gene.isin(sn_genes)])]
fig, ax = plt.subplots(figsize=(7.4, 5.0)); yl, yi, y = [], [], 0
for si, (sname, ts) in enumerate(SETS):
    ax.text(0, y - 0.62, sname, fontsize=9.5, fontweight="bold", va="center")
    rows3 = [("all tested", ts), ("lost in CKD", ts[ts.switching & (ts.dIF < 0)]), ("gained in CKD", ts[ts.switching & (ts.dIF > 0)])]
    for k, d in rows3:
        fr = d.iso.value_counts(normalize=True).reindex(ORDER).fillna(0) * 100; left = 0
        for c, col in zip(ORDER, COLS):
            ax.barh(y, fr[c], left=left, color=col, edgecolor="white", lw=1.5, height=0.66, label=c if (si == 0 and k == "all tested") else None)
            if fr[c] >= 7: ax.text(left + fr[c] / 2, y, f"{fr[c]:.0f}", ha="center", va="center", fontsize=8, color=INK)
            left += fr[c]
        ngen = d.gene.nunique(); ax.text(101, y, f"{len(d):,} tx / {ngen:,} genes", va="center", fontsize=8)
        yl.append(k); yi.append(y); y += 1
    y += 1.1
ax.set_yticks(yi, yl); ax.set_ylim(y - 1.0, -1.1); ax.set_xlim(0, 100); ax.set_xlabel("% of transcripts")
ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.12))
ax.set_title("B  Isoform classes gained or lost in CKD, by expression in injured PT (snRNA)\n"
             "(injured-PT marker: IPT1-3 vs other nuclei log2FC > 1; expressed: IPT1/IPT2 log2CPM ≥ 3 in adenine kidneys)",
             loc="left", fontsize=9.5, color=INK)
save(fig, "fig4B2_switch_isoform_classes_injured_PT")
for sname, ts in SETS:
    sw = ts[ts.switching]; print(f"{sname}: {ts.gene.nunique()} genes, switching genes {sw.gene.nunique()} ({100 * sw.gene.nunique() / ts.gene.nunique():.1f}%); "
                                f"IR among gained {100 * sw[sw.dIF > 0].ir.mean():.1f}%, lost {100 * sw[sw.dIF < 0].ir.mean():.1f}%, all {100 * ts.ir.mean():.1f}%")

# ---------- 4C switching vs snRNA category ----------
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.6), gridspec_kw={"width_ratios": [1, 1.1]})
e = enr.iloc[::-1].reset_index(drop=True)
ax = axes[0]
for i, r in e.iterrows():
    ax.barh(i, r.pct_switch, color=C_CKD if "injured" in r.term and r.term != "adenine-unchanged in injured PT" else "#b9b8b3", height=0.6)
    ax.text(r.pct_switch + 0.5, i, f"{r.pct_switch:.0f}%  (n = {r.n:,})", va="center", fontsize=8.5)
ax.set_yticks(range(len(e)), e.term); ax.set_xlabel("% of genes with an isoform switch"); ax.set_xlim(0, e.pct_switch.max() * 1.55)
ax.axhline(2.5, color=GRID, lw=1)
ax = axes[1]
for i, r in e.iterrows():
    if np.isnan(r.lo): ax.scatter(1, i, marker="|", s=80, color=MUTED); ax.text(1.03, i, "reference", fontsize=8, va="center", color=INK2); continue
    ax.plot([r.lo, r.hi], [i, i], color=INK, lw=1.4); ax.scatter(r.OR_adj, i, s=36, color=C_CKD if r.p_adj < 0.05 else "#8a8984", zorder=3)
    ax.text(r.hi * 1.04, i, f"OR {r.OR_adj:.2f}, p = {r.p_adj:.1g}", va="center", fontsize=8.5)
ax.axvline(1, color=MUTED, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_yticks([]); ax.axhline(2.5, color=GRID, lw=1)
ax.set_xlabel("odds ratio of switching (adjusted for expression\nand number of isoforms)"); ax.set_xlim(0.4, 6)
ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"]); ax.minorticks_off()
fig.suptitle("C  PT genes (injured and healthy markers) and genes repressed in injured PT switch isoforms more often",
             x=0.01, ha="left", fontsize=10, color=INK)
fig.tight_layout(); save(fig, "fig4C_switch_vs_injured_PT")

# ---------- 4C2 the same for fibroblasts ----------
# FIB marker = FIB identity log2FC > 1, padj < 0.05 (22 rats); other-celltype marker = marker of any other celltype and not FIB;
# adenine-induced / -repressed in FIB = ADER24 snRNA diet DE in FIB, |log2FC| > 1, padj < 0.05. Same logistic model as 4C.
fibm = set(mk[mk.celltype == "FIB"].gene); othm = set(mk[mk.celltype != "FIB"].gene) - fibm
df_ = de[(de.contrast == "diet") & (de.celltype == "FIB") & (de.padj < 0.05)]
f_ind, f_rep = set(df_[df_.log2FoldChange > 1].gene), set(df_[df_.log2FoldChange < -1].gene)
h = g.copy()
h["cat_f"] = np.select([h.gene.isin(fibm), h.gene.isin(othm)], ["fibroblast marker", "other-celltype marker"], "no marker")
h["ade_f"] = np.select([h.gene.isin(f_ind), h.gene.isin(f_rep)], ["induced", "repressed"], "unchanged")
rows_f = []
for var, ref, lab in [("cat_f", "no marker", "{}"), ("ade_f", "unchanged", "adenine-{} in FIB")]:
    fm = smf.logit(f"sw ~ C({var}, Treatment('{ref}')) + mean_logCPM + log_ntx", h).fit(disp=0)
    levels = ["fibroblast marker", "other-celltype marker", "no marker"] if var == "cat_f" else ["induced", "repressed", "unchanged"]
    for c in levels:
        r = dict(term=lab.format(c), n=int((h[var] == c).sum()), pct_switch=100 * h[h[var] == c].sw.mean(), OR_adj=1.0, lo=np.nan, hi=np.nan, p_adj=np.nan)
        if c != ref:
            k = f"C({var}, Treatment('{ref}'))[T.{c}]"; ci = fm.conf_int().loc[k]
            r.update(OR_adj=np.exp(fm.params[k]), lo=np.exp(ci[0]), hi=np.exp(ci[1]), p_adj=fm.pvalues[k])
        rows_f.append(r)
ef = pd.DataFrame(rows_f); ef.to_csv(f"{L}/results/switch/switch_enrichment_FIB.csv", index=False); print(ef.round(3).to_string(index=False))
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.3), gridspec_kw={"width_ratios": [1, 1.1]})
e = ef.iloc[::-1].reset_index(drop=True)
ax = axes[0]
for i, r in e.iterrows():
    hl = ("fibroblast" in r.term) or ("FIB" in r.term and "unchanged" not in r.term)
    ax.barh(i, r.pct_switch, color="#1baf7a" if hl else "#b9b8b3", height=0.6)
    ax.text(r.pct_switch + 0.5, i, f"{r.pct_switch:.0f}%  (n = {r.n:,})", va="center", fontsize=8.5)
ax.set_yticks(range(len(e)), e.term); ax.set_xlabel("% of genes with an isoform switch"); ax.set_xlim(0, e.pct_switch.max() * 1.55)
ax.axhline(2.5, color=GRID, lw=1)
ax = axes[1]
for i, r in e.iterrows():
    if np.isnan(r.lo): ax.scatter(1, i, marker="|", s=80, color=MUTED); ax.text(1.03, i, "reference", fontsize=8, va="center", color=INK2); continue
    ax.plot([r.lo, r.hi], [i, i], color=INK, lw=1.4); ax.scatter(r.OR_adj, i, s=36, color="#1baf7a" if r.p_adj < 0.05 else "#8a8984", zorder=3)
    ax.text(r.hi * 1.04, i, f"OR {r.OR_adj:.2f}, p = {r.p_adj:.1g}", va="center", fontsize=8.5)
ax.axvline(1, color=MUTED, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_yticks([]); ax.axhline(2.5, color=GRID, lw=1)
ax.set_xlabel("odds ratio of switching (adjusted for expression\nand number of isoforms)"); ax.set_xlim(0.4, 6)
ax.set_xticks([0.5, 1, 2, 4], ["0.5", "1", "2", "4"]); ax.minorticks_off()
sig = ef[ef.p_adj < 0.05].term.tolist()
fig.suptitle("C2  Fibroblast marker genes switch isoforms less often; genes adenine represses in FIB switch more", x=0.01, ha="left", fontsize=10, color=INK)
fig.tight_layout(); save(fig, "fig4C2_switch_vs_fibroblast")

# (4D, IPT2 specificity vs switch magnitude, was dropped: the binned switching rate is nearly flat, 18-21%; 4C shows it.)

# ---------- structures ----------
ex = collections.defaultdict(list)
for l in list(open(f"{L}/data/structures/pdgfra_dclk1_exons.gtf")) + list(open(f"{L}/data/structures/pdgfa_exons.gtf")):
    f = l.split("\t"); tid = re.search('transcript_id "([^"]+)"', f[8]).group(1); ex[tid].append((int(f[3]), int(f[4])))
cnt = pd.read_csv(f"{L}/data/RAGE24_ADER24.discovered_transcript_grouped_counts.tsv", sep="\t", index_col=0)
meta = pd.read_csv(f"{L}/data/sample_meta.csv").set_index("sample_col").reindex(cnt.columns)
grpv = np.where(meta.study == "ADER24", "CKD", np.where(meta.age_wks <= 30, "Control", "older control"))
sel = grpv != "older control"; lib = cnt.sum(0)

def gene_panel(gname, txs, labels, cols, title, fname, sn_note=None, sn=None, short=None, highlight=None):
    import textwrap
    fig = plt.figure(figsize=(11.5, 3.9 + 0.32 * len(txs)))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.32 * len(txs) + 0.8, 3], width_ratios=[1.25, 1, 1], hspace=0.55, wspace=0.42)
    axs = fig.add_subplot(gs[0, :])
    allx = [x for t_ in txs for e_ in ex[t_] for x in e_]; lo, hi = min(allx), max(allx)
    for i, (t_, lab_, c_) in enumerate(zip(txs, labels, cols)):
        y = len(txs) - 1 - i; e_ = sorted(ex[t_])
        axs.plot([e_[0][0], e_[-1][1]], [y, y], color=INK2, lw=0.8)
        for a, b in e_: axs.add_patch(plt.Rectangle((a, y - 0.28), b - a, 0.56, color=c_, lw=0))
        axs.text(lo - (hi - lo) * 0.01, y, lab_, ha="right", va="center", fontsize=8.5)
    axs.set_xlim(lo - (hi - lo) * 0.005, hi + (hi - lo) * 0.005); axs.set_ylim(-0.7, len(txs) - 0.3); axs.set_yticks([])
    axs.spines[["left"]].set_visible(False); axs.set_xlabel(f"{gname} locus (bp, {'minus' if gname == 'Pdgfra' else 'plus'} strand)", fontsize=8.5)
    axs.ticklabel_format(style="plain", axis="x"); axs.tick_params(axis="x", labelsize=7.5)
    axs.set_title(textwrap.fill(title, 140), loc="left", fontsize=10, color=INK)
    if highlight:
        a, b, txt = highlight; axs.axvspan(a - 150, b + 150, color="#eda100", alpha=0.25, lw=0)
        axs.text(b + 300, -0.55, txt, ha="left", va="center", fontsize=8.5, color=INK)
    # usage and CPM per rat
    gtx = [t_ for t_ in cnt.index if t_ in tx[tx.gene == gname].tx.values] or txs
    tot = cnt.loc[[t_ for t_ in cnt.index if t_ in set(tx[tx.gene == gname].tx) | set(txs)]].sum(0)
    for k, (ax, kind) in enumerate([(fig.add_subplot(gs[1, 0]), "usage"), (fig.add_subplot(gs[1, 1]), "cpm")]):
        for i, (t_, lab_, c_) in enumerate(zip(txs, labels, cols)):
            v = cnt.loc[t_] / tot if kind == "usage" else cnt.loc[t_] / lib * 1e6
            for j, (gl, col) in enumerate([("Control", C_CTRL), ("CKD", C_CKD)]):
                vv = v[grpv == gl]; x = i * 2.6 + j
                ax.bar(x, vv.mean(), color=col, width=0.85, alpha=0.35)
                xs = x + np.linspace(-0.22, 0.22, len(vv)); fem = (meta.sex[grpv == gl] == "female").to_numpy()
                ax.scatter(xs[~fem], vv[~fem], s=13, color=col, zorder=3, edgecolor="white", lw=0.4)
                ax.scatter(xs[fem], vv[fem], s=13, facecolor="white", edgecolor=col, lw=1, zorder=3)
        ax.set_xticks([i * 2.6 + 0.5 for i in range(len(txs))], short or [l_.split(":")[0] for l_ in labels], fontsize=8.5)
        ax.set_ylabel("isoform fraction of gene reads" if kind == "usage" else "CPM (long read)")
        if kind == "cpm": ax.set_yscale("symlog", linthresh=1)
        ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=C_CTRL, label="Control (RAGE24, 16–30 wk)"),
                                Line2D([], [], marker="o", ls="", color=C_CKD, label="CKD (ADER24 adenine)"),
                                Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, label="open = female")], frameon=False, fontsize=8.5,
               loc="lower left", bbox_to_anchor=(0.06, -0.06), ncol=3)
    ax = fig.add_subplot(gs[1, 2]); sn(ax)
    if sn_note: fig.text(0.01, -0.1, textwrap.fill(sn_note, 190), fontsize=8, color=INK2, va="top")
    save(fig, fname)

# Pdgfa snRNA expression by celltype (ADER24 pseudobulk log2CPM)
eg = pd.read_csv(f"{F}/expr_groups.csv.gz")
def sn_gene(gname):
    def f(ax):
        x = eg[eg.gene == gname].set_index("celltype")
        v = pd.DataFrame({"control": x[["ADER24 control F", "ADER24 control M"]].mean(1), "adenine": x[["ADER24 adenine F", "ADER24 adenine M"]].mean(1)})
        v = v.sort_values("adenine", ascending=False).head(8)
        for i, (ct, r) in enumerate(v.iterrows()):
            ax.barh(i - 0.18, r.control, height=0.34, color=C_CTRL); ax.barh(i + 0.18, r.adenine, height=0.34, color=C_CKD)
        ax.set_yticks(range(len(v)), v.index); ax.invert_yaxis(); ax.set_xlabel("snRNA log2CPM (ADER24 control vs adenine)")
        ax.set_title(f"{gname} by celltype (snRNA)", fontsize=9, loc="left")
    return f
PA = ["transcript28525.NC_086030.1.nnic", "NM_012801.2"]   # the only Pdgfa models with reads (XM_039089106/107 have none)
longf = cnt.loc[PA[0]]; allf = cnt.loc[PA].sum(0); psi = longf / allf
pc, pk = psi[grpv == "Control"], psi[grpv == "CKD"]
from scipy.stats import mannwhitneyu
print(f"Pdgfa exon-6 inclusion (long form share): control {pc.mean():.2f} (range {pc.min():.2f}-{pc.max():.2f}), CKD {pk.mean():.2f} "
      f"({pk.min():.2f}-{pk.max():.2f}); Mann-Whitney p = {mannwhitneyu(pc, pk).pvalue:.2g}")
pa = tx[tx.gene == "Pdgfa"].set_index("tx")
gene_panel("Pdgfa", PA,
           ["long, exon 6+: tx28525", "short, exon 6−: NM_012801"],
           ["#e34948", "#2a78d6"],
           f"E  Pdgfa: CKD shifts toward the short, exon-6-skipped (secreted) form; long-form share {pc.mean():.0%} → {pk.mean():.0%} "
           f"(NM_012801 ΔIF {pa.loc['NM_012801.2', 'dIF']:+.2f}, FDR {pa.loc['NM_012801.2', 'fdr']:.1g})",
           "fig4E_Pdgfa_isoforms",
           "Exon 6 (70 bp) encodes the C-terminal heparin/matrix-retention motif of PDGF-A (long form, cell/matrix-bound); skipping it gives the diffusible short form. "
           "tx28525 (IsoQuant novel model) has a first exon in intron 2 and a longer 3' UTR, likely 5'-incomplete reads of the long form. Every CKD rat (14–50% short) "
           "exceeds the control median (2.5%); CKD males 37%, females 24% (controls are all male).", sn_gene("Pdgfa"),
           short=["long (exon 6+)", "short (exon 6−)"], highlight=(20778562, 20778631, "exon 6"))
# Dclk1
sd = pd.read_csv(f"{L}/snrna/results/dclk1_by_celltype.csv")
sg = pd.read_csv(f"{L}/snrna/results/dclk1_by_group_celltype.csv")
def wilson(k, n, z=1.96):
    p_ = k / n; den = 1 + z * z / n; c = (p_ + z * z / (2 * n)) / den; h = z * np.sqrt(p_ * (1 - p_) / n + z * z / (4 * n * n)) / den
    return c - h, c + h
def prep(d):
    d = d.copy(); d["mat"] = d.alpha_mature + d.kinase_mature; d["expr"] = d.mat / d.umis * 1e5
    d["share"] = d.kinase_mature / d.mat * 100; d["lo"], d["hi"] = wilson(d.kinase_mature, d.mat.clip(lower=1)); d[["lo", "hi"]] *= 100
    return d
def sn_dclk1(ax, d=None, min_n=20, title="Dclk1 expression vs kinase share (snRNA, all 22 libraries)"):
    d = prep(sd if d is None else d); d = d[d.mat >= min_n]
    pooled = d.kinase_mature.sum() / d.mat.sum() * 100
    ax.axhline(pooled, color=MUTED, lw=0.8, ls="--"); ax.text(d.expr.min() * 0.95, pooled + 1.2, f"all celltypes pooled: {pooled:.0f}%", fontsize=7.5, color=INK2)
    OFF = {"ITAL": (-24, -16), "PC": (-6, -15), "PEC": (5, 7), "FIB": (7, 5), "IPT2": (8, -9), "PLASMA": (5, 5), "IPT1": (7, -3)}
    for r in d.itertuples():
        ax.plot([r.expr, r.expr], [r.lo, r.hi], color="#b3adeb", lw=1.2, zorder=1)
        ax.scatter(r.expr, r.share, s=12 + 0.25 * r.mat, color="#6250d6", edgecolor="white", lw=0.6, zorder=3, alpha=0.9)
        ax.annotate(r.celltype, (r.expr, r.share), xytext=OFF.get(r.celltype, (5, 3)), textcoords="offset points", fontsize=7.5)
    ax.set_xscale("log"); ax.set_ylim(0, 65)
    ax.set_xlabel("Dclk1 expression (mature UMIs per 100k nuclear UMIs)"); ax.set_ylabel("kinase form, % of mature Dclk1 UMIs")
    ax.set_title(title, fontsize=9, loc="left"); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)

# standalone: pooled scatter + ADER24 control -> adenine shift
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
sn_dclk1(axes[0])
ax = axes[1]
c = prep(sg[sg.group == "ADER24 control"]).set_index("celltype"); k = prep(sg[sg.group == "ADER24 adenine"]).set_index("celltype")
both = [ct for ct in k.index if ct in c.index and c.loc[ct, "mat"] >= 10 and k.loc[ct, "mat"] >= 10]
for ct in both:
    a_, b_ = c.loc[ct], k.loc[ct]
    ax.annotate("", xy=(b_.expr, b_.share), xytext=(a_.expr, a_.share), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1, shrinkA=5, shrinkB=5))
    for r_, col in [(a_, C_CTRL), (b_, C_CKD)]:
        ax.plot([r_.expr, r_.expr], [r_.lo, r_.hi], color=col, lw=1, alpha=0.4)
        ax.scatter(r_.expr, r_.share, s=12 + 0.25 * r_.mat, color=col, edgecolor="white", lw=0.6, zorder=3)
    off = {"PC": (-96, 8), "FIB": (8, 6), "IPT2": (8, -12), "PEC": (7, 4), "PST": (8, -12)}.get(ct, (6, 4))
    ax.annotate(f"{ct} ({a_.expr:.1f} → {b_.expr:.1f})", (b_.expr, b_.share), xytext=off, textcoords="offset points", fontsize=7.5)
ax.set_xscale("log"); ax.set_ylim(0, 65); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_xlabel("Dclk1 expression (mature UMIs per 100k nuclear UMIs)"); ax.set_ylabel("kinase form, % of mature Dclk1 UMIs")
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C_CTRL, label="ADER24 control"), Line2D([], [], marker="o", ls="", color=C_CKD, label="ADER24 adenine")],
          frameon=False, fontsize=8, loc="upper left")
ax.set_title("Adenine raises Dclk1 expression; kinase share stays flat (celltypes with ≥ 10 UMIs in both)", fontsize=9, loc="left")
fig.text(0.01, -0.06, "Kinase share = kinase / (kinase + α) mature Dclk1 UMIs (reads on each form's last exon or form-specific splice junctions; "
         "intronic nascent reads excluded). Bars = Wilson 95% CI; point area ∝ number of mature UMIs.", fontsize=8, color=INK2)
fig.tight_layout(); save(fig, "fig4G_Dclk1_expression_vs_kinase_share")
dt = tx[tx.gene == "Dclk1"].set_index("tx")
gene_panel("Dclk1", ["XM_039103257.2", "XM_039103255.2", "transcript91448.NC_086020.1.nic"],
           ["α (doublecortin only): XM_039103257", "β (kinase, DCLK1-S): XM_039103255", "intron-3 end: tx91448 (artifact)"],
           ["#2a78d6", "#6250d6", "#b9b8b3"],
           "F  Dclk1: all forms rise ~7-fold in CKD with no isoform switch after intron-retention adjustment",
           "fig4F_Dclk1_isoforms",
           "tx91448 ends on a genomic A-tract inside intron 3 (internal priming on intron-retaining α pre-mRNA); its share tracks library intron retention. "
           f"α ΔIF {dt.loc['XM_039103257.2', 'dIF']:+.2f}, β {dt.loc['XM_039103255.2', 'dIF']:+.2f}, tx91448 {dt.loc['transcript91448.NC_086020.1.nic', 'dIF']:+.2f}; all FDR > 0.9 (IR-adjusted).",
           sn_dclk1, short=["α", "β kinase", "intron-3 end"])
