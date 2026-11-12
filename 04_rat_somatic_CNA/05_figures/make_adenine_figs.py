"""Adenine-diet review panels (ADER24 only: 8 control vs 8 adenine libraries, same platform,
sex- and age-balanced). RAID25 is all adenine (vehicle/DCLK1-IN-1) on a different platform,
so it cannot contribute a diet contrast.
Run: python3 figures/cna_review/make_adenine_figs.py  (from /mnt/h/scratch/RAID25)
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
from scipy.stats import mannwhitneyu
from scipy.stats import false_discovery_control

ROOT = "/mnt/h/scratch/RAID25"
CNA = f"{ROOT}/chasm/cna_analysis"
WS = f"{ROOT}/chasm/explorer/data_ws"
OUT = os.path.dirname(os.path.abspath(__file__))

CTRL, ADE = "#6250d6", "#eb6834"    # violet / orange (validated: CVD dE 29.1)
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
DIET_COL = {"control": CTRL, "adenine": ADE}
SEX_MARK = {"Female": "o", "Male": "s"}
HOT = ["chr10", "chr12"]
AUTO = [f"chr{i}" for i in range(1, 21)]
CHROMS = AUTO + ["chrX"]
EPS = 0.05        # pseudocount for log-scale rates (events per 100 cells)
MIN_CELLS = 30          # per library x cell type
MIN_CALLS = 20          # per cell type x state, pooled over ADER24 libraries (figJ)
RNG = np.random.default_rng(7)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 9,
    "axes.labelsize": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False,
    "svg.fonttype": "none",
})


def save(fig, name):
    # Windows locks a PNG that is open in a viewer; retry, then write *_new instead
    import time
    for ext in ("png", "svg"):
        for attempt in range(5):
            try:
                fig.savefig(f"{OUT}/{name}.{ext}", dpi=300, bbox_inches="tight")
                break
            except OSError:
                time.sleep(2)
        else:
            fig.savefig(f"{OUT}/{name}_new.{ext}", dpi=300, bbox_inches="tight")
            print(f"  {name}.{ext} locked (open in a viewer?) -> wrote {name}_new.{ext}")
    plt.close(fig)
    print("wrote", name)


def fmt_p(p):
    return "p<0.001" if p < 0.001 else f"p={p:.3f}" if p < 0.1 else f"p={p:.2f}"


def load():
    """Locked v1 calls (build_v1_tables.py); ADER24 chr10/12 are reliable=False and dropped here."""
    p = pd.read_csv(f"{OUT}/v1_prop_by_library_celltype_chrom.csv")
    p = p[(p.study == "ADER24") & p.reliable].drop(columns="study")
    meta = pd.read_csv(f"{OUT}/v1_library_meta.csv").rename(columns={"age_months": "age"})
    meta = meta[meta.study == "ADER24"][["library_id", "sex", "age", "diet"]]
    return p.merge(meta, on="library_id"), meta


def lib_rates(p, by):
    """% of evaluated cells with a gain / loss, per library (x `by`)."""
    g = p.groupby(["library_id", "diet", "sex", "age"] + by)[["n_cells", "n_gain", "n_loss"]].sum().reset_index()
    g["gain"] = 100 * g.n_gain / g.n_cells
    g["loss"] = 100 * g.n_loss / g.n_cells
    return g


def contrast(df, val):
    """log2(mean adenine / mean control) with library bootstrap CI and Mann-Whitney p."""
    c = df[df.diet == "control"][val].to_numpy(); a = df[df.diet == "adenine"][val].to_numpy()
    if len(c) < 3 or len(a) < 3:
        return None
    eps = EPS
    lfc = np.log2((a.mean() + eps) / (c.mean() + eps))
    boots = [np.log2((RNG.choice(a, len(a)).mean() + eps) / (RNG.choice(c, len(c)).mean() + eps)) for _ in range(2000)]
    lo, hi = np.percentile(boots, [2.5, 97.5])
    p = mannwhitneyu(a, c, alternative="two-sided").pvalue
    return dict(lfc=lfc, lo=lo, hi=hi, p=p, mean_c=c.mean(), mean_a=a.mean(), n_c=len(c), n_a=len(a))


def strip(ax, df, val, title):
    for i, diet in enumerate(("control", "adenine")):
        d = df[df.diet == diet]
        for sx, mk in SEX_MARK.items():
            for age in (2, 4):
                v = d[(d.sex == sx) & (d.age == age)][val]
                x = i + RNG.uniform(-0.12, 0.12, len(v))
                ax.scatter(x, v, marker=mk, s=22, zorder=3, linewidths=1,
                           facecolor=DIET_COL[diet] if age == 4 else "white", edgecolor=DIET_COL[diet])
        ax.hlines(d[val].median(), i - 0.22, i + 0.22, color=INK, lw=1.5, zorder=4)
    p = mannwhitneyu(df[df.diet == "adenine"][val], df[df.diet == "control"][val]).pvalue
    ax.set_title(title, color=INK, fontsize=8)
    ax.text(0.5, 0.98, fmt_p(p), transform=ax.transAxes, ha="center", va="top", fontsize=7,
            color=INK if p < 0.05 else MUTED, fontweight="bold" if p < 0.05 else "normal")
    ax.set_xticks([0, 1], ["Control", "Adenine"]); ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0, df[val].max() * 1.18); ax.grid(axis="x", visible=False)


def legend_handles():
    return [Line2D([], [], marker="o", ls="", mfc=CTRL, mec=CTRL, label="Control"),
            Line2D([], [], marker="o", ls="", mfc=ADE, mec=ADE, label="Adenine"),
            Line2D([], [], marker="o", ls="", mfc=MUTED, mec=MUTED, label="Female"),
            Line2D([], [], marker="s", ls="", mfc=MUTED, mec=MUTED, label="Male"),
            Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED, label="2 mo (open)"),
            Line2D([], [], marker="o", ls="", mfc=MUTED, mec=MUTED, label="4 mo (filled)"),
            Line2D([], [], color=INK, lw=1.5, label="Median")]


# --- H: overall landscape ----------------------------------------------------
def fig_overall(p, meta):
    """Per-cell burden (v1 library_rates, reliable handling) plus the shuffled-bin null for the same model."""
    lr = pd.read_csv(f"{CNA}/v1_working/tables/library_rates.csv")
    lr = lr[(lr.study == "ADER24") & (lr.handling == "reliable")].rename(columns={"library": "library_id"})
    nl = pd.read_csv(f"{OUT}/v1_null_vs_real.csv", keep_default_na=False)   # "null" is a run label
    nl = nl.pivot_table(index="library_id", columns="run", values=["cell_gain", "cell_loss"])
    nl.columns = [f"{a}_{b}" for a, b in nl.columns]
    nl = nl.reset_index().merge(meta, on="library_id")
    for st in ("gain", "loss"):
        nl[f"excess_{st}"] = nl[f"cell_{st}_real"] - nl[f"cell_{st}_null"]
    panels = []
    for cs, lab in (("autosomes", "Autosomes\n(excl. chr10/12)"), ("chrX", "chrX")):
        w = lr[lr.chrom_set == cs][["library_id", "pct_any_gain", "pct_any_loss"]].merge(meta, on="library_id")
        panels.append((w, "pct_any_{}", lab))
    panels.append((nl, "cell_{}_null", "Shuffled-bin null\n(noise floor, autosomes)"))
    panels.append((nl, "excess_{}", "Excess over null\n(autosomes)"))
    fig, axes = plt.subplots(2, 4, figsize=(7.4, 4.6))
    for col, (df, tmpl, lab) in enumerate(panels):
        for row, st in enumerate(("gain", "loss")):
            strip(axes[row, col], df, tmpl.format(st), lab if row == 0 else "")
    axes[0, 3].set_ylim(min(0, nl.excess_gain.min() * 1.2), None)
    axes[1, 3].set_ylim(min(0, nl.excess_loss.min() * 1.2), None)
    axes[0, 0].set_ylabel("GAIN\n% cells with any gain")
    axes[1, 0].set_ylabel("LOSS\n% cells with any loss")
    fig.legend(handles=legend_handles(), loc="upper center", ncol=7, bbox_to_anchor=(0.5, 1.05), fontsize=7,
               handletextpad=0.2, columnspacing=0.9)
    fig.tight_layout()
    fig.text(0.01, -0.03, "Locked v1 calls, ADER24 only: 8 control vs 8 adenine libraries (one point each), Mann-Whitney p. "
             "Null = model1_null1Mb_gc_untrim_chromdisp\n(1 Mb bins shuffled into pseudo-chromosomes, same caller and "
             "threshold); excess = real autosomes (excl. chr10/12) minus null.", fontsize=6.5, color=MUTED)
    save(fig, "figH_adenine_overall_landscape")


# --- I: per chromosome --------------------------------------------------------
def effect_rows(df, key, order):
    rows = []
    for k in order:
        for st in ("gain", "loss"):
            res = contrast(df[df[key] == k], st)
            if res:
                rows.append(dict(key=k, state=st, **res))
    out = pd.DataFrame(rows)
    for st in ("gain", "loss"):
        m = out.state == st
        out.loc[m, "q"] = false_discovery_control(out.loc[m, "p"].to_numpy())
    return out


def effect_plot(out, order, xlabel, name, note, hot=()):
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 4.2), sharex=True)
    for ax, st in zip(axes, ("gain", "loss")):
        d = out[out.state == st].set_index("key").reindex(order)
        x = np.arange(len(order))
        for xi, (k, r) in zip(x, d.iterrows()):
            if pd.isna(r.lfc):
                continue
            col = ADE if r.lfc > 0 else CTRL
            ax.plot([xi, xi], [r.lo, r.hi], color=col, lw=1.2, alpha=0.7)
            sig = r.q < 0.1
            ax.scatter(xi, r.lfc, s=30, zorder=3, facecolor=col if sig else "white", edgecolor=col, lw=1.2)
            if r.p < 0.05:
                ax.text(xi, r.hi + 0.15, "*" if r.q >= 0.1 else "**", ha="center", fontsize=8, color=INK)
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.set_ylabel(f"{st.upper()}\nlog2 (adenine / control)")
        ax.grid(axis="x", visible=False)
        for h in hot:
            if h in order:
                ax.axvspan(order.index(h) - 0.45, order.index(h) + 0.45, color=GRID, alpha=0.6, lw=0, zorder=0)
        ax.text(1.005, 0.98, "↑ higher\nwith adenine", transform=ax.transAxes, ha="left", va="top", fontsize=6.5, color=ADE)
        ax.text(1.005, 0.02, "↓ lower\nwith adenine", transform=ax.transAxes, ha="left", va="bottom", fontsize=6.5, color=CTRL)
    axes[1].set_xticks(np.arange(len(order)), [o.replace("chr", "") for o in order], rotation=0 if xlabel == "Chromosome" else 40, ha="center" if xlabel == "Chromosome" else "right")
    axes[1].set_xlabel(xlabel)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc=INK2, mec=INK2, label="FDR q < 0.1"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec=INK2, label="q ≥ 0.1"),
                        Line2D([], [], color=INK2, label="95% bootstrap CI (libraries)")],
               loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.03), fontsize=7)
    fig.tight_layout()
    fig.text(0.01, -0.03, note, fontsize=6.5, color=MUTED)
    save(fig, name)


def fig_chrom(p):
    r = lib_rates(p, ["chrom"])
    out = effect_rows(r, "chrom", CHROMS)
    out.to_csv(f"{OUT}/figI_data.csv", index=False)
    effect_plot(out, CHROMS, "Chromosome", "figI_adenine_by_chromosome",
                "ADER24, % cells with gain/loss per library and chromosome; effect = log2 ratio of library means; Mann-Whitney p, "
                "BH across chromosomes. * p<0.05, ** q<0.1. chr10/12 not tested (unreliable in v1 for ADER24). Locked v1 calls.", hot=HOT)


def fig_celltype(p):
    q = p[p.chrom.isin([c for c in AUTO if c not in HOT])]
    per = lib_rates(q, ["celltype", "chrom"])
    cells = q.groupby(["library_id", "celltype"]).n_cells.max().rename("cells")
    r = per.groupby(["library_id", "diet", "sex", "age", "celltype"])[["gain", "loss"]].sum().reset_index()
    r = r.merge(cells.reset_index(), on=["library_id", "celltype"])
    r = r[r.cells >= MIN_CELLS]
    # v1 calls are sparse: only test cell types with >= MIN_CALLS ADER24 calls of that state
    tot = q.groupby("celltype")[["n_gain", "n_loss"]].sum()
    parts = []
    for st in ("gain", "loss"):
        ok = sorted(tot[tot[f"n_{st}"] >= MIN_CALLS].index)
        parts.append(effect_rows(r[r.celltype.isin(ok)], "celltype", ok).query("state == @st"))
    out = pd.concat(parts, ignore_index=True)
    order = out[out.state == "gain"].sort_values("lfc").key.tolist()
    order += [k for k in out.key.unique() if k not in order]
    out.to_csv(f"{OUT}/figJ_data.csv", index=False)
    effect_plot(out, order, "Cell type", "figJ_adenine_by_celltype",
                f"Locked v1 calls. ADER24, CNA events per 100 cells on autosomes (excl. chr10/12) per library x cell type (>= {MIN_CELLS} cells;\n"
                f">= {MIN_CALLS} calls of that state per cell type; pseudocount {EPS}); "
                "needs >= 3 libraries per diet. * p<0.05, ** q<0.1 (BH across cell types).")


# --- K: cell type x chromosome heatmap of the diet effect --------------------
def fig_heat(p):
    pooled = p.groupby(["diet", "celltype", "chrom"])[["n_cells", "n_gain", "n_loss"]].sum().reset_index()
    cmap = LinearSegmentedColormap.from_list("div", [CTRL, "#f0efec", ADE])
    big = pooled.groupby("celltype").n_cells.min()
    cts = big[big >= 300].index
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.8), sharey=True)
    mats = {}
    for st in ("gain", "loss"):
        w = pooled.pivot_table(index=["celltype", "chrom"], columns="diet", values=[f"n_{st}", "n_cells"])
        rate_a = (w[(f"n_{st}", "adenine")] + 0.5) / w[("n_cells", "adenine")]
        rate_c = (w[(f"n_{st}", "control")] + 0.5) / w[("n_cells", "control")]
        lfc = np.log2(rate_a / rate_c)
        lfc[(w[("n_cells", "adenine")] < 200) | (w[("n_cells", "control")] < 200)] = np.nan
        mats[st] = lfc.unstack("chrom").reindex(index=cts, columns=CHROMS)
    order = mats["gain"].mean(axis=1).sort_values().index
    for ax, st in zip(axes, ("gain", "loss")):
        m = mats[st].reindex(order)
        im = ax.imshow(m.values, cmap=cmap, norm=TwoSlopeNorm(0, -3, 3), aspect="auto")
        ax.set_xticks(range(len(CHROMS)), [c.replace("chr", "") for c in CHROMS], fontsize=6)
        ax.set_yticks(range(len(order)), order, fontsize=7)
        ax.set_title({"gain": "Gains", "loss": "Losses"}[st], color=INK); ax.grid(False); ax.set_xlabel("Chromosome")
        for s in ax.spines.values():
            s.set_visible(False)
        for h in HOT:
            ax.add_patch(plt.Rectangle((CHROMS.index(h) - 0.5, -0.5), 1, len(order), fill=False, ec=INK2, lw=0.8))
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.02)
    cb.set_label("log2 (adenine rate / control rate)\npooled cells")
    cb.outline.set_visible(False)
    fig.text(0.01, -0.01, "Locked v1 calls. ADER24, cells pooled within diet. Cell types with >= 300 cells per chromosome in each diet; blank = < 200 cells evaluated. "
             "Outlined = chr10/12 (unreliable in v1, not shown).\nPooled view for pattern-finding only; library-level tests are in figI/figJ.",
             fontsize=6.5, color=MUTED)
    save(fig, "figK_adenine_celltype_chrom_heatmap")


# --- L: is the diet effect explained by ATAC depth? --------------------------
def fig_depth(p, meta):
    q = p[p.chrom.isin([c for c in AUTO if c not in HOT])]
    per = lib_rates(q, ["chrom"]).groupby(["library_id", "diet", "sex", "age"])[["gain", "loss"]].sum().reset_index()
    depth = p.groupby("library_id").med_depth.median().rename("depth").reset_index()
    d = per.merge(depth, on="library_id")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    rows = []
    for ax, st in zip(axes, ("gain", "loss")):
        y = np.log2(d[st] + EPS); x = np.log2(d.depth); ade = (d.diet == "adenine").astype(float)  # EPS: some v1 libraries have zero calls
        X = np.column_stack([np.ones(len(d)), ade, x])
        beta = np.linalg.lstsq(X, y, rcond=None)[0]
        X0 = np.column_stack([np.ones(len(d)), ade])
        beta0 = np.linalg.lstsq(X0, y, rcond=None)[0]
        # permutation p for the diet term, depth held in the model
        perm = []
        for _ in range(5000):
            Xp = X.copy(); Xp[:, 1] = RNG.permutation(ade)
            perm.append(np.linalg.lstsq(Xp, y, rcond=None)[0][1])
        pv = (np.sum(np.abs(perm) >= abs(beta[1])) + 1) / (len(perm) + 1)
        rows.append(dict(state=st, lfc_unadj=beta0[1], lfc_depth_adj=beta[1], depth_slope=beta[2], p_perm_adj=pv))
        for diet in ("control", "adenine"):
            t = d[d.diet == diet]
            for sx, mk in SEX_MARK.items():
                u = t[t.sex == sx]
                ax.scatter(u.depth, u[st] + EPS, marker=mk, s=24, color=DIET_COL[diet], edgecolor="white", lw=0.5, zorder=3)
            xs = np.linspace(x.min(), x.max(), 50)
            ax.plot(2 ** xs, 2 ** (beta[0] + beta[1] * (diet == "adenine") + beta[2] * xs) - EPS, color=DIET_COL[diet], lw=1.5)
        ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
        ax.set_ylabel(f"{st.upper()} events per 100 cells (+{EPS})")
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlabel("Library median reads per cell per chromosome")
        ax.set_title(f"{ {'gain': 'Gains', 'loss': 'Losses'}[st]}: adenine log2FC {beta0[1]:.2f} → {beta[1]:.2f} after depth\n"
                     f"(permutation {fmt_p(pv)}, depth slope {beta[2]:.2f})", color=INK, fontsize=7.5)
    pd.DataFrame(rows).to_csv(f"{OUT}/figL_data.csv", index=False)
    fig.legend(handles=legend_handles()[:4], loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.07), fontsize=7)
    fig.tight_layout()
    fig.text(0.01, -0.04, "Locked v1 calls. ADER24 autosomes excl. chr10/12. Lines: log2(rate) ~ diet + log2(depth), fitted per state; "
             "same slope for both diets.", fontsize=6.5, color=MUTED)
    save(fig, "figL_adenine_vs_depth")


# --- N: fibroblast expansion vs CNA burden (losses, RNA-supported) ----------
def fig_composition(meta):
    c = pd.read_csv(f"{CNA}/v1_working/cell_states.csv.gz",
                    usecols=["study", "library", "celltype", "n_loss", "chrom_set", "handling"])
    c = c[(c.study == "ADER24") & (c.chrom_set == "autosomes") & (c.handling == "reliable")]
    c = c.rename(columns={"library": "library_id"}).merge(meta, on="library_id")
    c["loss"] = c.n_loss > 0
    c["fib"] = c.celltype == "FIB"
    lib = c.groupby(["library_id", "diet", "sex", "age"]).agg(
        fib_pct=("fib", "mean"), n=("fib", "size"),
        fib_loss_per1k=("loss", lambda x: 0)).reset_index()
    fl = c[c.fib].groupby("library_id").loss.mean().mul(100).rename("fib_rate")
    ol = c[~c.fib].groupby("library_id").loss.mean().mul(100).rename("other_rate")
    k = c[c.fib & c.loss].groupby("library_id").size().rename("k")
    lib = lib.merge(fl, on="library_id").merge(ol, on="library_id").merge(k, on="library_id", how="left").fillna({"k": 0})
    lib["fib_pct"] *= 100
    lib["fib_loss_per1k"] = 1000 * lib.k / lib.n
    lib.to_csv(f"{OUT}/figN_data.csv", index=False)

    fig, axes = plt.subplots(1, 4, figsize=(7.6, 2.9), gridspec_kw={"width_ratios": [1, 1.7, 1, 1.4]})
    strip(axes[0], lib, "fib_pct", "Fibroblast share\nof nuclei")
    axes[0].set_ylabel("% of nuclei")

    # B: loss rate, other cells vs fibroblasts, by diet
    ax = axes[1]
    for gi, (col, glab) in enumerate((("other_rate", "Other cells"), ("fib_rate", "Fibroblasts"))):
        for j, diet in enumerate(("control", "adenine")):
            d = lib[lib.diet == diet]; x0 = gi * 2.7 + j
            for sx, mk in SEX_MARK.items():
                for age in (2, 4):
                    v = d[(d.sex == sx) & (d.age == age)][col]
                    ax.scatter(x0 + RNG.uniform(-0.12, 0.12, len(v)), v, marker=mk, s=20, lw=1, zorder=3,
                               facecolor=DIET_COL[diet] if age == 4 else "white", edgecolor=DIET_COL[diet])
            ax.hlines(d[col].median(), x0 - 0.25, x0 + 0.25, color=INK, lw=1.5, zorder=4)
        pv = mannwhitneyu(lib[lib.diet == "adenine"][col], lib[lib.diet == "control"][col]).pvalue
        ax.text(gi * 2.7 + 0.5, 0.98, fmt_p(pv), transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=7, color=INK if pv < 0.05 else MUTED)
    ax.set_xticks([0, 1, 2.7, 3.7], ["Ctrl", "Ade", "Ctrl", "Ade"])
    for gi, glab in enumerate(("Other cells", "Fibroblasts")):
        ax.text(gi * 2.7 + 0.5, -0.17, glab, transform=ax.get_xaxis_transform(), ha="center", fontsize=7, color=INK2)
    ax.set_ylim(0, lib[["fib_rate", "other_rate"]].max().max() * 1.15); ax.grid(axis="x", visible=False)
    ax.set_title("Loss rate per cell\n(unchanged by diet)", color=INK, fontsize=8)
    ax.set_ylabel("% cells with any autosomal loss")

    strip(axes[2], lib, "fib_loss_per1k", "Loss-carrying fibroblasts\nper 1,000 nuclei")
    axes[2].set_ylabel("per 1,000 nuclei")
    for ax_ in (axes[0], axes[2]):
        ax_.set_xticks([0, 1], ["Ctrl", "Ade"])
    # pooled rate ratio with an exact library-label permutation (small per-library counts, several zeros)
    from itertools import combinations
    ade_mask = (lib.diet == "adenine").to_numpy()
    def ratio(m):
        return (lib.k[m].sum() / lib.n[m].sum()) / (lib.k[~m].sum() / lib.n[~m].sum())
    obs = ratio(ade_mask)
    perm = []
    for idx in combinations(range(len(lib)), int(ade_mask.sum())):
        m = np.zeros(len(lib), bool); m[list(idx)] = True; perm.append(np.log(ratio(m)))
    p_perm = (np.abs(perm) >= abs(np.log(obs)) - 1e-12).mean()
    axes[2].text(0.5, 0.90, f"pooled {obs:.1f}x\nperm. {fmt_p(p_perm)}", transform=axes[2].transAxes, ha="center",
                 va="top", fontsize=7, color=INK if p_perm < 0.05 else MUTED, fontweight="bold" if p_perm < 0.05 else "normal")
    axes[2].set_ylim(0, lib.fib_loss_per1k.max() * 1.55)

    # D: standardization (pooled)
    ax = axes[3]
    rate = c.groupby(["diet", "celltype"]).loss.mean()
    comp = c.groupby("diet").celltype.value_counts(normalize=True)
    def std(rd, cd):
        r = rate.loc[rd]; w = comp.loc[cd]; i = r.index.intersection(w.index)
        return 100 * (r[i] * w[i]).sum() / w[i].sum()
    steps = [("Control", std("control", "control"), CTRL),
             ("+ adenine cell mix\n(control rates)", std("control", "adenine"), MUTED),
             ("Adenine", std("adenine", "adenine"), ADE)]
    for i, (lab, v, col) in enumerate(steps):
        ax.barh(i, v, color=col, height=0.55, zorder=3)
        ax.text(v + 0.04, i, f"{v:.2f}%", va="center", fontsize=7, color=INK2)
    ax.set_yticks(range(3), [s[0] for s in steps], fontsize=7); ax.invert_yaxis()
    ax.set_xlim(0, max(s[1] for s in steps) * 1.3); ax.grid(axis="y", visible=False)
    ax.set_xlabel("% cells with any loss (pooled)")
    ax.set_title("Effect of the cell-type mix\non total loss burden", color=INK, fontsize=8)

    fig.legend(handles=legend_handles(), loc="upper center", ncol=7, bbox_to_anchor=(0.5, 1.07), fontsize=7,
               handletextpad=0.2, columnspacing=0.9)
    fig.tight_layout()
    fig.text(0.01, -0.09, "Locked v1 calls, ADER24 (8 control vs 8 adenine libraries), autosomal losses excl. chr10/12 "
             "(the RNA-supported call type).\nMann-Whitney p per library; "
             "panel 3 also gives the pooled rate ratio with an exact permutation of diet labels (12,870 splits).\nRight: pooled per-cell-type loss rates weighted by each "
             "diet's cell-type composition; the middle bar isolates the composition change.", fontsize=6.5, color=MUTED)
    save(fig, "figN_adenine_fibroblast_composition")


if __name__ == "__main__":
    p, meta = load()
    fig_overall(p, meta); fig_chrom(p); fig_celltype(p); fig_depth(p, meta); fig_composition(meta)
