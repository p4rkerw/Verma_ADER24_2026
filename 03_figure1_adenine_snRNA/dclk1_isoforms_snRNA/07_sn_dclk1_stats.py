"""Statistics and figures for Dclk1 isoform evidence by cell type (input: snrna/data/dclk1_umis_annotated.tsv.gz from 06).
1) Heterogeneity of the kinase share (kinase_mature / (alpha_mature + kinase_mature)) across cell types: chi-square on cell types with >= 30 mature UMIs.
2) Co-occurrence within nuclei: logistic regression, kinase UMI present ~ alpha UMI present + log10(nCount_RNA) + celltype, in cells of
   Dclk1-high types. OR > 1 means the two forms come from the same nuclei (cell-intrinsic), not from independent ambient capture.
3) Group comparison: per-library kinase share and mature Dclk1 per 1e5 UMIs in Dclk1-high cell types, ADER24 adenine vs control and
   RAID25 DCLK1-IN-1 vs vehicle (Mann-Whitney on libraries).
4) Novel-end window vs other intronic A-tract peaks: the novel window's UMI count relative to the largest intronic read-end peaks.
Outputs: snrna/results/{kinase_share_tests.txt, library_celltype.csv, intronic_peaks.csv}, snrna/figures/dclk1_celltype_isoforms.png"""
import pandas as pd, numpy as np, statsmodels.formula.api as smf, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import chi2_contingency, mannwhitneyu
R = "/mnt/h/scratch/RAID25/ader24_longread/snrna"; out = open(f"{R}/results/kinase_share_tests.txt", "w")
def p(*a): s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
d = pd.read_csv(f"{R}/data/dclk1_umis_annotated.tsv.gz", sep="\t")
d["iso"] = d.feature.map({"alpha_3p": "alpha", "alpha_junc": "alpha", "kinase_3p": "kinase", "kinase_junc": "kinase", "beta_first_junc": "kinase"})
m = pd.read_csv("/mnt/h/scratch/RAID25/gex_aggr_prep/step2_anno_40.csv"); m["core"] = m.barcode.str.split("-").str[0] + "-1"; m["study"] = m.library_id.str[:6]
m["group"] = np.where(m.study == "RAID25", np.where(m.is_din1, "RAID25 DCLK1-IN-1", "RAID25 vehicle"), np.where(m.is_adenine, "ADER24 adenine", "ADER24 control"))
# 1 heterogeneity
c = d.dropna(subset=["iso"]).groupby(["celltype", "iso"]).size().unstack(fill_value=0); c = c[c.sum(1) >= 30]
chi, pv, dof, _ = chi2_contingency(c[["alpha", "kinase"]].values)
c["kinase_share"] = c.kinase / (c.alpha + c.kinase)
p("== 1. Kinase share by cell type (cell types with >= 30 mature UMIs)"); p(c.sort_values("kinase_share").round(3).to_string()); p(f"chi-square {chi:.1f}, df {dof}, p = {pv:.3g}")
pooled = c.kinase.sum() / (c.alpha.sum() + c.kinase.sum()); p(f"pooled kinase share {pooled:.3f}")
# 2 co-occurrence
HIGH = ["IPT1", "IPT2", "IPT3", "PC", "FIB", "ITAL", "PEC", "TAL", "MES"]
cc = d.dropna(subset=["iso"]).groupby(["library", "barcode", "iso"]).size().unstack(fill_value=0).reset_index()
x = m[m.celltype.isin(HIGH)][["library_id", "core", "celltype", "nCount_RNA"]].merge(cc, left_on=["library_id", "core"], right_on=["library", "barcode"], how="left").fillna({"alpha": 0, "kinase": 0})
x["a"] = (x.alpha > 0).astype(int); x["k"] = (x.kinase > 0).astype(int); x["lc"] = np.log10(x.nCount_RNA)
f = smf.logit("k ~ a + lc + C(celltype)", x).fit(disp=0)
p("\n== 2. Co-occurrence in nuclei (Dclk1-high cell types, n =", len(x), "nuclei)")
p(pd.crosstab(x.a, x.k).to_string())
p(f"kinase present ~ alpha present: OR {np.exp(f.params['a']):.1f} (95% CI {np.exp(f.conf_int().loc['a', 0]):.1f}-{np.exp(f.conf_int().loc['a', 1]):.1f}), p = {f.pvalues['a']:.2g}, adjusted for log10 UMIs and cell type")
# 3 groups, per library (Dclk1-high cell types pooled, and FIB / IPT / PC separately)
d2 = d.dropna(subset=["iso"]); lib = []
sets = {"Dclk1-high pooled": HIGH, "IPT1-3": ["IPT1", "IPT2", "IPT3"], "FIB": ["FIB"], "PC": ["PC"]}
for nm, cts in sets.items():
    u = m[m.celltype.isin(cts)].groupby(["library_id", "group"]).agg(umis=("nCount_RNA", "sum"), cells=("core", "size")).reset_index()
    k = d2[d2.celltype.isin(cts)].groupby(["library", "iso"]).size().unstack(fill_value=0).reindex(columns=["alpha", "kinase"], fill_value=0)
    u = u.merge(k, left_on="library_id", right_index=True, how="left").fillna(0); u["set"] = nm
    u["mature_per1e5"] = (u.alpha + u.kinase) / u.umis * 1e5; u["kinase_share"] = u.kinase / (u.alpha + u.kinase).replace(0, np.nan); lib.append(u)
L = pd.concat(lib); L.to_csv(f"{R}/results/library_celltype.csv", index=False)
p("\n== 3. Group comparisons per library (Mann-Whitney)")
for nm in sets:
    for a, b in [("ADER24 adenine", "ADER24 control"), ("RAID25 DCLK1-IN-1", "RAID25 vehicle")]:
        s = L[L.set == nm]
        for v in ["mature_per1e5", "kinase_share"]:
            xa, xb = s[s.group == a][v].dropna(), s[s.group == b][v].dropna()
            pv = mannwhitneyu(xa, xb).pvalue if len(xa) > 1 and len(xb) > 1 else np.nan
            p(f"{nm:18s} {v:14s} {a} {xa.median():.3f} (n={len(xa)}) vs {b} {xb.median():.3f} (n={len(xb)})  p = {pv:.3g}")
# 4 novel window vs intronic peaks (500-bp bins of read ends in unspliced reads within Dclk1 introns)
r = pd.read_csv(f"{R}/data/dclk1_reads.tsv.gz", sep="\t"); r = r[(r.strand == "+") & (r.n_junc == 0)].sort_values("end").drop_duplicates(["library", "barcode", "umi"], keep="last")
r = r[(r.end > 141567700) & (r.end < 141855400)]; r["bin"] = (r.end - 141582250) // 550 * 550 + 141582250
pk = r.bin.value_counts().rename("umis").reset_index().sort_values("umis", ascending=False); pk["rank"] = range(1, len(pk) + 1)
pk.head(30).to_csv(f"{R}/results/intronic_peaks.csv", index=False)
nov = pk[pk.bin == 141582250]
p("\n== 4. Novel-end window (141582250-141582800) among 550-bp read-end bins inside Dclk1:", nov.to_string(index=False), f"of {len(pk)} bins; median bin {pk.umis.median():.0f} UMIs")
p(pk.head(10).to_string(index=False))
# figure
T = pd.read_csv(f"{R}/results/dclk1_by_celltype.csv").set_index("celltype")
T["alpha_per1e5"] = T.alpha_mature / T.umis * 1e5; T["kinase_per1e5"] = T.kinase_mature / T.umis * 1e5
T = T.sort_values("alpha_per1e5", ascending=False)
fig, ax = plt.subplots(1, 3, figsize=(15, 5))
ax[0].bar(T.index, T.alpha_per1e5, label="alpha DCX-only (3' end + junction)", color="#4c72b0"); ax[0].bar(T.index, T.kinase_per1e5, bottom=T.alpha_per1e5, label="kinase (3' end + junctions)", color="#dd8452")
ax[0].set_ylabel("mature Dclk1 UMIs per 1e5 RNA UMIs"); ax[0].legend(fontsize=8); ax[0].tick_params(axis="x", rotation=90)
ok = (T.alpha_mature + T.kinase_mature) >= 30
ax[1].errorbar(T.index[ok], T.kinase_share[ok], yerr=1.96 * np.sqrt(T.kinase_share[ok] * (1 - T.kinase_share[ok]) / (T.alpha_mature + T.kinase_mature)[ok]), fmt="o", color="#dd8452")
ax[1].axhline(pooled, ls="--", color="grey"); ax[1].set_ylim(0, 0.6); ax[1].set_ylabel("kinase share of mature Dclk1 UMIs"); ax[1].tick_params(axis="x", rotation=90)
ax[1].set_title(f"heterogeneity chi-square p = {pv if False else chi2_contingency(c[['alpha','kinase']].values)[1]:.2g}", fontsize=9)
ax[2].scatter(T.alpha_prom_intron, T.novel_end, color="#55a868"); [ax[2].annotate(i, (T.alpha_prom_intron[i], T.novel_end[i]), fontsize=7) for i in T.index]
ax[2].set_xscale("log"); ax[2].set_yscale("log"); ax[2].set_xlabel("alpha-promoter intronic UMIs (nascent)"); ax[2].set_ylabel("novel-end window UMIs")
ax[2].set_title("novel 3' end tracks alpha pre-mRNA (~4%)", fontsize=9)
plt.tight_layout(); plt.savefig(f"{R}/figures/dclk1_celltype_isoforms.png", dpi=150)
# 5 sensitivity: strict canonical polyA-proximal windows only (alpha 141791400-141792300; kinase 141858000-141858900), which excludes
# internal-priming peaks inside the alpha 3'UTR (these could also come from kinase pre-mRNA, which spans the alpha last exon)
s = d[(d.n_junc == 0)].copy()
s["strict"] = np.where((s.end >= 141791400) & (s.end <= 141792300), "alpha", np.where((s.end >= 141858000) & (s.end <= 141858900), "kinase", None))
cs = s.dropna(subset=["strict"]).groupby(["celltype", "strict"]).size().unstack(fill_value=0); cs = cs[cs.sum(1) >= 30]
cs["kinase_share"] = cs.kinase / (cs.alpha + cs.kinase)
p("\n== 5. Strict polyA-proximal windows (cell types with >= 30 UMIs)"); p(cs.sort_values("kinase_share").round(3).to_string())
p(f"chi-square p = {chi2_contingency(cs[['alpha','kinase']].values)[1]:.3g}; pooled kinase share {cs.kinase.sum() / cs[['alpha','kinase']].values.sum():.3f}")
out.close()
