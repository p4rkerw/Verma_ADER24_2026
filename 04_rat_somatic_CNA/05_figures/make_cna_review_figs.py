"""All CNA call-based panels use the locked v1 call set (build_v1_tables.py / v1_working); figD/E use the
explorer's v1 RNA validation tables.
Draft review figures for the ADER24 + RAID25 somatic CNA analysis.
Reads existing CHASM / dPCR summary tables; writes PNG + SVG next to this script.
Run: python3 figures/cna_review/make_cna_review_figs.py  (from /mnt/h/scratch/RAID25)
"""
import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.stats import spearmanr

ROOT = "/mnt/h/scratch/RAID25"
CNA = f"{ROOT}/chasm/cna_analysis"
V1 = f"{CNA}/v1_working/tables"   # locked v1 call set (model1_gc_untrim_chromdisp, padj < 1e-3)
WS = f"{ROOT}/chasm/explorer/data_ws"
OUT = os.path.dirname(os.path.abspath(__file__))

GAIN, LOSS = "#e34948", "#2a78d6"   # diverging poles (validated: CVD dE 21.6)
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
STUDY_MARK = {"ADER24": "o", "RAID25": "^"}
CHR_ORDER = [f"chr{i}" for i in range(1, 21)] + ["chrX", "chrY"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
    "axes.labelsize": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "svg.fonttype": "none", "figure.dpi": 100,
})


def save(fig, name):
    for ext in ("png", "svg"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def study_of(s):
    return "ADER24" if s.startswith("ADER24") else "RAID25"


# --- Fig b: per-library gain/loss on chr2, 12, X, Y by sex ------------------
def fig_dotplot():
    p = pd.read_csv(f"{OUT}/v1_prop_by_library_celltype_chrom.csv")
    lib = pd.read_csv(f"{OUT}/v1_library_meta.csv")[["library_id", "sex"]]
    chroms = ["chr2", "chr12", "chrX"]          # v1 excludes chrY
    p = p[p.chrom.isin(chroms)]
    agg = p.groupby(["study", "library_id", "chrom", "reliable"])[["n_cells", "n_gain", "n_loss"]].sum().reset_index()
    agg["gain"] = 100 * agg.n_gain / agg.n_cells
    agg["loss"] = 100 * agg.n_loss / agg.n_cells
    agg = agg.merge(lib, on="library_id")
    agg["study"] = agg.study.map(study_of)
    agg = agg[~((agg.chrom == "chrY") & (agg.sex == "Female"))]
    agg.to_csv(f"{OUT}/figB_data.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(6.4, 2.6), sharey=False)
    rng = np.random.default_rng(1)
    for ax, ch in zip(axes, chroms):
        d = agg[agg.chrom == ch]
        sexes = ["Female", "Male"] if ch != "chrY" else ["Male"]
        ticks = []
        for i, sx in enumerate(sexes):
            for j, (state, col) in enumerate((("gain", GAIN), ("loss", LOSS))):
                x0 = i + (j - 0.5) * 0.38
                ds = d[d.sex == sx]
                for st, mk in STUDY_MARK.items():
                    for rel in (True, False):
                        v = ds[(ds.study == st) & (ds.reliable == rel)][state]
                        ax.scatter(x0 + rng.uniform(-0.07, 0.07, len(v)), v, s=16, marker=mk, linewidth=0.8,
                                   facecolor=col if rel else "white", edgecolor="white" if rel else col, zorder=3)
                dr = ds[ds.reliable]
                if len(dr):
                    ax.hlines(dr[state].median(), x0 - 0.13, x0 + 0.13, color=INK, lw=1.5, zorder=4)
            ticks.append((i, f"{sx}\n(n={d[d.sex == sx].library_id.nunique()})"))
        ax.set_xticks([t[0] for t in ticks], [t[1] for t in ticks])
        ax.set_xlim(-0.6, len(sexes) - 0.4)
        ax.set_title(ch, color=INK)
        ax.grid(axis="x", visible=False)
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel("% of cells with CNA on chromosome")
    handles = [Line2D([], [], marker="s", ls="", color=GAIN, label="Gain"),
               Line2D([], [], marker="s", ls="", color=LOSS, label="Loss"),
               Line2D([], [], marker="o", ls="", color=MUTED, label="ADER24 (DEFND-seq)"),
               Line2D([], [], marker="^", ls="", color=MUTED, label="RAID25 (multiome)"),
               Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED, label="Flagged unreliable"),
               Line2D([], [], color=INK, lw=1.5, label="Median (reliable)")]
    fig.legend(handles=handles, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.16), fontsize=7)
    fig.text(0, -0.06, "Locked v1 calls. One point per library; % = cells called gain (or loss) / cells evaluated.\n"
             "Open = ADER24 chr12, flagged unreliable in v1 (no RNA support) and left out of the medians. chrY is excluded from v1.",
             color=MUTED, fontsize=6.5)
    fig.tight_layout()
    save(fig, "figB_chr2_12_X_by_sex_dotplot")


# --- Fig c: cell type x chromosome O/E heatmaps -----------------------------
def fig_heatmap():
    e = pd.read_csv(f"{V1}/celltype_chrom_enrichment.csv")
    e = e[(e.outcome == "cna") & ~((e.study == "ADER24") & e.chrom.isin(["chr10", "chr12"]))]
    p = pd.read_csv(f"{OUT}/v1_prop_by_library_celltype_chrom.csv")
    keep = p.groupby(["study", "celltype", "chrom"]).n_cells.sum().groupby(["study", "celltype"]).max().groupby("celltype").min()
    keep = keep[keep >= 300].index
    e = e[e.celltype.isin(keep)]
    e["log2oe"] = np.log2(e.OE.clip(lower=1 / 8))
    chroms = [c for c in CHR_ORDER if c in e.chrom.unique()]
    order = (e.groupby("celltype").log2oe.mean().sort_values(ascending=False).index)
    cmap = LinearSegmentedColormap.from_list("div", [LOSS, "#f0efec", GAIN])
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.0), sharey=True)
    for ax, (st, lab) in zip(axes, [("ADER24", "ADER24 (DEFND-seq)"), ("RAID25", "RAID25 (multiome)")]):
        m = e[e.study == st].pivot(index="celltype", columns="chrom", values="log2oe").reindex(index=order, columns=chroms)
        ax.set_facecolor("#d9d8d4")
        im = ax.imshow(np.ma.masked_invalid(m.values), cmap=cmap, norm=TwoSlopeNorm(0, -2, 2), aspect="auto")
        ax.set_xticks(range(len(chroms)), [c.replace("chr", "") for c in chroms], fontsize=6)
        ax.set_yticks(range(len(order)), order, fontsize=7)
        ax.set_title(lab, color=INK); ax.grid(False)
        ax.set_xlabel("Chromosome")
        for s in ax.spines.values():
            s.set_visible(False)
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.02)
    cb.set_label("log2 observed / expected CNA cells\n(expected: same library, chrom, depth bin)")
    cb.outline.set_visible(False)
    fig.text(0.01, -0.01, "Locked v1 calls. Grey = not tested (ADER24 chr10/12 unreliable, or no cells). Cell types with <300 cells in either study dropped; chrY excluded in v1.",
             color=MUTED, fontsize=7)
    save(fig, "figC_celltype_chrom_enrichment_heatmap")


# --- Fig d: median cis-gene RNA log2FC per cell type (all tested genes) ----
# ws_dosage_genes.csv keeps only filtered/significant genes, so per-gene violins
# would be biased; use the summary medians, which cover every tested cis gene.
def fig_dosage_medians():
    s = pd.read_csv(f"{WS}/ws_dosage_genes_summary.csv")
    s = s[s.scope == "joint"]
    cts = (s[s.state == "loss"].sort_values("median_lfc").celltype.tolist()
           + [c for c in s.celltype.unique() if c not in set(s[s.state == "loss"].celltype)])
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    for i, ct in enumerate(cts):
        for state, col, dx in (("loss", LOSS, -0.15), ("gain", GAIN, 0.15)):
            r = s[(s.celltype == ct) & (s.state == state)]
            if r.empty:
                continue
            r = r.iloc[0]
            ax.scatter(i + dx, r.median_lfc, s=np.sqrt(r.n_cis_cells) * 5, color=col,
                       edgecolor="white", lw=0.6, zorder=3)
            ax.text(i + dx, r.median_lfc - 0.18 if state == "loss" else r.median_lfc + 0.18,
                    f"{int(r.n_sig)}/{int(r.n_genes)}", ha="center", fontsize=6, color=INK2,
                    va="top" if state == "loss" else "bottom")
    ax.axhline(np.log2(0.5), color=LOSS, ls="--", lw=1)
    ax.axhline(np.log2(1.5), color=GAIN, ls="--", lw=1)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.text(len(cts) - 0.5, np.log2(0.5) + 0.05, "expected loss (1 of 2 copies)", color=LOSS, fontsize=7, va="bottom", ha="right")
    ax.text(len(cts) - 0.5, np.log2(1.5) + 0.05, "expected gain (3 of 2 copies)", color=GAIN, fontsize=7, va="bottom", ha="right")
    ax.set_xticks(range(len(cts)), cts)
    ax.set_xlim(-0.6, len(cts) - 0.4); ax.set_ylim(-2.9, 1.1)
    ax.grid(axis="x", visible=False)
    ax.set_ylabel("Median cis-gene RNA log2FC\n(CNA cells vs same cell type)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=LOSS, label="Loss"),
                       Line2D([], [], marker="o", ls="", color=GAIN, label="Gain")],
              loc="lower right", ncol=2)
    fig.text(0.01, -0.03, "Labels: genes padj<0.05 / cis genes tested. Point area \u221d \u221a(CNA cells). ADER24+RAID25 joint.",
             fontsize=7, color=MUTED)
    fig.tight_layout()
    save(fig, "figD_cis_gene_rna_dosage_by_celltype")


# --- Fig e: per-chromosome RNA shift in gain vs loss cells ------------------
def fig_dosage_chrom():
    r = pd.read_csv(f"{WS}/ws_rna_validation.csv")
    r = r[r.scope == "joint"].copy()
    r["chrom"] = pd.Categorical(r.chrom, [c for c in CHR_ORDER if c in set(r.chrom)], ordered=True)
    r = r.sort_values("chrom")
    x = np.arange(len(r))
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    for state, col, dx in (("loss", LOSS, -0.15), ("gain", GAIN, 0.15)):
        y = r[f"cell_{state}_log2_shift"]; n = r[f"cell_{state}_n_cna"]; sig = r[f"cell_{state}_p_adj"] < 0.05
        ax.scatter(x[sig] + dx, y[sig], s=np.sqrt(n[sig]) * 4, color=col, edgecolor="white", lw=0.6, zorder=3)
        ax.scatter(x[~sig] + dx, y[~sig], s=np.sqrt(n[~sig]) * 4, facecolor="white", edgecolor=col, lw=1, zorder=3)
    ax.axhline(np.log2(0.5), color=LOSS, ls="--", lw=1)
    ax.axhline(np.log2(1.5), color=GAIN, ls="--", lw=1)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(x, [c.replace("chr", "") for c in r.chrom.astype(str)])
    ax.set_xlabel("Chromosome"); ax.grid(axis="x", visible=False)
    ax.set_ylabel("Mean RNA log2 shift of\ncis-chromosome genes")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=LOSS, label="Loss cells"),
                       Line2D([], [], marker="o", ls="", color=GAIN, label="Gain cells"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED, label="padj ≥ 0.05"),
                       Line2D([], [], color=MUTED, ls="--", label="Expected (½ or 3/2 copies)")],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=4, fontsize=7)
    fig.text(0.01, -0.04, "Point area ∝ √(cells with CNA). ADER24+RAID25 joint.", fontsize=7, color=MUTED)
    fig.tight_layout()
    save(fig, "figE_per_chrom_rna_dosage_shift")


# --- Fig f: dPCR vs CHASM per rat -------------------------------------------
def fig_dpcr():
    dp = pd.read_csv(f"{ROOT}/dpcr/analysis/dpcr_vs_chasm_per_rat.csv")
    dp = dp.drop_duplicates(["panel", "chrom", "animal_id"])
    dp = dp.groupby(["animal_id", "library", "chrom", "sex", "diet"], as_index=False).dpcr_net.mean()
    v = pd.read_csv(f"{OUT}/v1_prop_by_library_celltype_chrom.csv")
    v = v.groupby(["library_id", "chrom"])[["n_cells", "n_gain", "n_loss"]].sum().reset_index()
    v["chasm_net"] = 100 * (v.n_gain - v.n_loss) / v.n_cells
    d = dp.merge(v[["library_id", "chrom", "chasm_net"]], left_on=["library", "chrom"], right_on=["library_id", "chrom"])
    d.to_csv(f"{OUT}/figF_data.csv", index=False)
    chroms = [c for c in ["chr10", "chr12", "chrX"] if c in set(d.chrom)]
    fig, axes = plt.subplots(1, len(chroms), figsize=(6.6, 2.3))
    for ax, ch in zip(axes, chroms):
        s = d[d.chrom == ch]
        for diet, mk in (("CONTROL", "o"), ("0.25% ADENINE", "s")):
            t = s[s.diet == diet]
            ax.scatter(t.chasm_net, t.dpcr_net, marker=mk, s=22, color="#6250d6" if diet == "CONTROL" else "#eb6834",
                       edgecolor="white", lw=0.5, zorder=3)
        rho, pv = spearmanr(s.chasm_net, s.dpcr_net)
        ax.set_title(f"{ch}\n", color=INK)
        ax.text(0.5, 1.02, f"Spearman ρ={rho:.2f}, p={pv:.2f}, n={len(s)}", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=7, color=INK2)
        ax.axhline(0, color=MUTED, lw=0.6); ax.axvline(0, color=MUTED, lw=0.6)
        ax.set_xlabel("v1 CHASM net (% gain − % loss)")
    axes[0].set_ylabel("dPCR net copy change")
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#6250d6", label="Control"),
                        Line2D([], [], marker="s", ls="", color="#eb6834", label="Adenine")],
               loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.1))
    fig.tight_layout()
    fig.text(0.01, -0.06, "Locked v1 calls. chr10/12 are flagged unreliable for ADER24 in v1; chrY is excluded from v1.",
             fontsize=6.5, color=MUTED)
    save(fig, "figF_dpcr_vs_chasm")


# --- Fig g: covariate forest plot -------------------------------------------
def fig_forest():
    s = pd.read_csv(f"{V1}/multivariable_all22.csv")
    s = s[s.handling == "reliable"].copy()
    s["metric"] = s.chrom_set + ":" + s.metric
    s["OR"] = s.odds_ratio; s["logit_beta"] = np.log(s.odds_ratio)
    metrics = [("autosomes:pct_any", "Any CNA (autosomes)"), ("autosomes:pct_any_gain", "Gain (autosomes)"),
               ("autosomes:pct_any_loss", "Loss (autosomes)"), ("chrX:pct_any", "Any CNA (chrX)")]
    terms = [("adenine", "Adenine"), ("sex_M", "Male vs female"),
             ("age_4mo", "Age 4 mo vs 2 mo"), ("assay_Multiome", "Multiome vs DEFND-seq")]
    fig, axes = plt.subplots(1, len(metrics), figsize=(7.2, 2.0), sharey=True)
    for ax, (m, mlab) in zip(axes, metrics):
        for i, (t, tlab) in enumerate(terms):
            row = s[(s.metric == m) & (s.term == t)].iloc[0]
            se = abs(row.logit_beta / row.t) if row.t else np.nan
            lo, hi = np.exp(row.logit_beta - 1.96 * se), np.exp(row.logit_beta + 1.96 * se)
            col = INK if row.p_perm < 0.05 else MUTED
            ax.plot([lo, hi], [i, i], color=col, lw=1.5)
            ax.scatter(row.OR, i, color=col, s=24, zorder=3, marker="o" if row.p_perm < 0.05 else "o",
                       facecolor=col if row.p_perm < 0.05 else "white")
            ax.text(row.OR, i - 0.22, ("p<0.001" if row.p_perm < 0.001 else f"p={row.p_perm:.3f}"), fontsize=6, color=MUTED, ha="center", va="bottom")
        ax.axvline(1, color=MUTED, lw=0.8, ls="--")
        ax.set_xscale("log"); ax.set_title(mlab, color=INK, fontsize=8)
        ax.set_xlim(0.06, 16)
        ax.set_xticks([0.125, 0.5, 1, 2, 8], ["⅛", "½", "1", "2", "8"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("Odds ratio (95% CI)")
        ax.grid(axis="y", visible=False)
    axes[0].set_yticks(range(len(terms)), [t[1] for t in terms]); axes[0].set_ylim(len(terms) - 0.5, -0.7)
    fig.text(0, -0.08, "Locked v1 calls (% cells with any call). Library-level logit model, all 22 libraries; filled = permutation p < 0.05. CI from beta/t (approximate).",
             fontsize=7, color=MUTED)
    fig.tight_layout()
    save(fig, "figG_covariate_forest")


if __name__ == "__main__":
    fig_dotplot(); fig_heatmap(); fig_dosage_medians(); fig_dosage_chrom(); fig_dpcr(); fig_forest()
