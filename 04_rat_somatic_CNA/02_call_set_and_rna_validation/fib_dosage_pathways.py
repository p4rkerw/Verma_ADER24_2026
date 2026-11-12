"""Pathway enrichment of FIB dosage-sensitive genes (2026-10-28). Input: celltype_de/dosage_genes_FIB_all.csv.gz (celltype_dosage_genes.R, CELLTYPE=FIB,
locked v1 calls): per scope (ADER24 / RAID25 / joint), genes on the called chromosome tested in FIB cells with a loss of that chromosome vs neutral FIB
cells (DESeq2 ~ rat + state, size factors from other chromosomes). Gains: no significant genes in FIB, not analysed.
Hit = padj_cis < 0.05 and log2FC < 0 (falls with the loss). Background = every gene tested in that scope (only genes on chromosomes with enough
loss cells, and expressed enough to be tested, can be hits).
1. Over-representation: hypergeometric, MSigDB 2024.1 Hallmark / Reactome / GO:BP via Alliance best rat->human orthologs, sets with 5-500 background
   genes, BH per scope x collection.
2. Expression-matched null: hits are biased to highly expressed genes (power). For sets with ORA p < 0.05, 5,000 random hit lists drawn from the
   background with the same number of genes per baseMean decile; p_matched = share of draws with >= the observed overlap.
3. Chromosome spread: number of chromosomes the overlapping genes sit on (one chromosome = one co-lost block, not independent genes).
Output: celltype_de/fib_dosage_pathways/ora.csv, hits.csv"""
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
D = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/celltype_de"; O = f"{D}/fib_dosage_pathways"; G = "/mnt/h/scratch/RAID25/reference_downloads/msigdb"
rng = np.random.default_rng(1105)
o = pd.read_csv("/mnt/g/reference/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz", sep="\t", comment="#", usecols=["Gene1Symbol", "Gene1SpeciesTaxonID", "Gene2Symbol", "Gene2SpeciesTaxonID", "IsBestScore", "IsBestRevScore"])
o = o[(o.Gene1SpeciesTaxonID == "NCBITaxon:10116") & (o.Gene2SpeciesTaxonID == "NCBITaxon:9606") & (o.IsBestScore == "Yes") & (o.IsBestRevScore == "Yes")]
r2h = o.drop_duplicates("Gene1Symbol").set_index("Gene1Symbol").Gene2Symbol
def gmt(f): return {l.split("\t")[0]: set(l.rstrip("\n").split("\t")[2:]) for l in open(f)}
SETS = {"Hallmark": gmt(f"{G}/h.all.v2024.1.Hs.symbols.gmt"), "Reactome": gmt(f"{G}/c2.cp.reactome.v2024.1.Hs.symbols.gmt"), "GO_BP": gmt(f"{G}/c5.go.bp.v2024.1.Hs.symbols.gmt")}
d = pd.read_csv(f"{D}/dosage_genes_FIB_all.csv.gz"); d = d[d.state == "loss"].copy(); d["human"] = d.gene.map(r2h)
d["hit"] = (d.padj_cis < .05) & (d.log2FoldChange < 0)
d[d.hit].sort_values(["scope", "padj_cis"]).to_csv(f"{O}/hits.csv", index=False)
rows = []
for sc, g in d.groupby("scope"):
    g = g.dropna(subset=["human"]).drop_duplicates("human"); bg = set(g.human); hits = set(g[g.hit].human); N, n = len(bg), len(hits)
    g["dec"] = pd.qcut(g.baseMean.rank(method="first"), 10, labels=False); per = g[g.hit].dec.value_counts()
    pools = {k: g[g.dec == k].human.values for k in range(10)}
    draws = [set(np.concatenate([rng.choice(pools[k], per.get(k, 0), replace=False) for k in range(10)])) for _ in range(5000)]
    chrom = g.set_index("human").chrom
    for cl, S in SETS.items():
        res = []
        for name, s in S.items():
            sb = s & bg; K = len(sb)
            if K < 5 or K > 500: continue
            ov = sb & hits; k = len(ov)
            res.append(dict(scope=sc, collection=cl, pathway=name, n_bg=N, n_hits=n, set_in_bg=K, overlap=k, expected=round(K * n / N, 2),
                            fold=round(k / (K * n / N), 2) if K * n else np.nan, p=hypergeom.sf(k - 1, N, K, n) if k else 1.0,
                            n_chroms=chrom[list(ov)].nunique() if k else 0, genes=",".join(sorted(g[g.human.isin(ov)].gene)), _sb=sb))
        R = pd.DataFrame(res); R["padj"] = multipletests(R.p, method="fdr_bh")[1]
        R["p_matched"] = [np.mean([len(x & sb) >= k for x in draws]) if p < .05 else np.nan for sb, k, p in zip(R._sb, R.overlap, R.p)]
        rows.append(R.drop(columns="_sb"))
    print(sc, "background", N, "hits", n, flush=True)
A = pd.concat(rows).sort_values(["scope", "p"]); A.to_csv(f"{O}/ora.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
for sc in ["ADER24", "RAID25", "joint"]:
    x = A[A.scope == sc].head(12); print(f"\n== {sc}"); print(x[["collection", "pathway", "set_in_bg", "overlap", "expected", "fold", "p", "padj", "p_matched", "n_chroms"]].to_string(index=False))
