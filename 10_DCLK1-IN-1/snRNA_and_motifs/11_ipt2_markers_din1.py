"""IPT2-specific genes and their change with DCLK1-IN-1 (snRNA IPT2 pseudobulk 3 v 3, with and without A01; bulk 6 v 6).
IPT2 markers: celltype identity DE (factor_de/de_all_celltype.csv.gz: IPT2 vs the rat's other nuclei, 22 rats),
padj < 0.05 and log2FC > 1. "Specific" tier: RAID25 pseudobulk log2CPM (mean of vehicle and DIN1 groups,
expr_groups.csv.gz) in IPT2 >= 3 and >= 1 above every other celltype (incl. IPT1/IPT3).
DIN1 effect: factor_de/de_all.csv.gz (contrast treatment, IPT2), de_all_noA01.csv.gz, bulk_de.csv.gz (all 12 kidneys).
Set tests: fraction down, Mann-Whitney of the marker log2FCs vs all other tested genes (genes are co-regulated, so set
p-values are optimistic).
Outputs: results/ipt2_markers_din1.csv
"""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, binomtest

F = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/factor_de"; O = "/mnt/h/scratch/RAID25/ader24_xenium/results"
idt = pd.read_csv(f"{F}/de_all_celltype.csv.gz"); idt = idt[(idt.celltype == "IPT2") & (idt.padj < 0.05) & (idt.log2FoldChange > 1)]
eg = pd.read_csv(f"{F}/expr_groups.csv.gz"); eg["cpm"] = eg[["RAID25 vehicle", "RAID25 DCLK1-IN-1"]].mean(1)
w = eg.pivot_table(index="gene", columns="celltype", values="cpm")
other = w.drop(columns="IPT2").max(1)
spec = w.index[(w.IPT2 >= 3) & (w.IPT2 - other >= 1)]
mk = idt[["gene", "log2FoldChange", "padj"]].rename(columns={"log2FoldChange": "identity_lfc", "padj": "identity_padj"})
mk["specific"] = mk.gene.isin(spec)
mk["ipt2_log2cpm"] = mk.gene.map(w.IPT2); mk["next_celltype"] = mk.gene.map(w.drop(columns="IPT2").idxmax(1))
mk["margin_vs_next"] = mk.ipt2_log2cpm - mk.gene.map(other)

de = pd.read_csv(f"{F}/de_all.csv.gz", low_memory=False); de = de[(de.contrast == "treatment") & (de.celltype == "IPT2")]
dn = pd.read_csv(f"{F}/de_all_noA01.csv.gz", low_memory=False); dn = dn[dn.celltype == "IPT2"]
bk = pd.read_csv(f"{F}/bulk_de.csv.gz").dropna(subset=["symbol", "pvalue"]).sort_values("pvalue").drop_duplicates("symbol")
mk = mk.merge(de[["gene", "log2FoldChange", "pvalue", "padj"]].rename(columns={"log2FoldChange": "sn_lfc", "pvalue": "sn_p", "padj": "sn_padj"}), on="gene", how="left")
mk = mk.merge(dn[["gene", "log2FoldChange", "pvalue"]].rename(columns={"log2FoldChange": "sn_lfc_noA01", "pvalue": "sn_p_noA01"}), on="gene", how="left")
mk = mk.merge(bk[["symbol", "log2FoldChange", "pvalue", "padj"]].rename(columns={"symbol": "gene", "log2FoldChange": "bulk_lfc", "pvalue": "bulk_p", "padj": "bulk_padj"}), on="gene", how="left")
mk = mk.sort_values(["specific", "bulk_p"], ascending=[False, True]); mk.to_csv(f"{O}/ipt2_markers_din1.csv", index=False)

pd.set_option("display.width", 250)
print(f"IPT2 identity markers (padj<0.05, lfc>1): {len(mk)}; specific tier: {mk.specific.sum()}")
for tier, sub in [("all markers", mk), ("specific", mk[mk.specific])]:
    for col, bg in [("sn_lfc", de.set_index("gene").log2FoldChange), ("sn_lfc_noA01", dn.set_index("gene").log2FoldChange),
                    ("bulk_lfc", bk.set_index("symbol").log2FoldChange)]:
        x = sub[col].dropna(); rest = bg.drop(index=x.index.intersection(bg.index), errors="ignore")
        rest = bg[~bg.index.isin(sub.gene)].dropna()
        nd = int((x < 0).sum())
        print(f"{tier:12s} {col:13s} n={len(x):4d} median lfc {x.median():+.3f} (others {rest.median():+.3f}); "
              f"down {nd}/{len(x)} (sign p {binomtest(nd, len(x)).pvalue:.2g}); MW vs others p {mannwhitneyu(x, rest).pvalue:.2g}")
cols = ["gene", "specific", "next_celltype", "margin_vs_next", "sn_lfc", "sn_p", "sn_padj", "sn_lfc_noA01", "sn_p_noA01", "bulk_lfc", "bulk_p", "bulk_padj"]
print("\n== specific IPT2 genes (all)\n", mk[mk.specific][cols].round(3).to_string(index=False))
hit = mk[(mk.bulk_p < 0.05) | (mk.sn_p < 0.05)]
print(f"\n== any IPT2 marker with sn p<0.05 or bulk p<0.05 ({len(hit)})\n", hit.sort_values("bulk_p")[cols].round(3).to_string(index=False))
