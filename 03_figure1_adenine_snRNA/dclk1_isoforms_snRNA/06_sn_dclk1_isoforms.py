"""Dclk1 isoform evidence by cell type from single-nucleus 3' GEX reads (output of 05_sn_extract_dclk1.py).
Sense-strand (+) reads, one per UMI (the 3'-most read). Each UMI gets one feature:
  alpha_3p      read end in the alpha (DCX-only, XM_039103257) last exon 141787464-141792300 (canonical AATAAA at -20)
  kinase_3p     read end in the kinase last exon 141855469-141858900 (shared by beta short and any long kinase form; AATAAA at -23)
  novel_end     read end at the novel tx91448 end 141582250-141582800 (genomic A-tract; internal-priming candidate)
  alpha_prom_intron  unspliced read wholly in alpha-promoter-only introns 141567648-141782600 (excl. alpha exons and the novel window):
                     nascent RNA from the alpha promoter (alpha DCX or long kinase forms)
  kinase_intron unspliced read wholly in introns 141792300-141855468 (excl. kinase exons): nascent RNA of kinase-containing forms
  junctions: alpha_junc 141784032-141787463 (alpha-specific), beta_first_junc 141783048-141783937 (beta promoter exon 1 -> exon 2),
             kinase_junc any junction starting >= 141784032 that enters kinase exons (shared by beta and long kinase forms)
Normalised per 10^5 RNA UMIs of the cell group (sum nCount_RNA). Outputs: snrna/results/*.csv, snrna/figures/*.png"""
import pandas as pd, numpy as np, csv, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/mnt/h/scratch/RAID25/ader24_longread/snrna"
A_EX = [(141567215,141567647),(141571983,141572378),(141580767,141581113),(141704604,141704703),(141771517,141771633),(141783938,141784032),(141787464,141792022)]
K_EX = [(141782691,141783048),(141783938,141784032),(141797855,141797939),(141800440,141800545),(141807038,141807095),(141807519,141807638),(141809444,141809590),
        (141820350,141820483),(141822327,141822404),(141822759,141822855),(141826323,141826403),(141839057,141839170),(141855469,141858627)]
def ov(s, e, ex): return any(s <= b and e >= a for a, b in ex)
d = pd.read_csv(f"{R}/data/dclk1_reads.tsv.gz", sep="\t")
d = d[d.strand == "+"].sort_values("end").drop_duplicates(["library", "barcode", "umi"], keep="last")
J = d.junctions.fillna("")
def feat(r, j):
    s, e = r.start, r.end
    if "141784032-141787463" in j: return "alpha_junc"
    if "141783048-141783937" in j: return "beta_first_junc"
    if any(int(x.split("-")[0]) >= 141784032 and int(x.split("-")[1]) <= 141855469 and int(x.split("-")[1]) != 141787463 for x in j.split(",") if x): return "kinase_junc"
    if 141787464 <= e <= 141792300: return "alpha_3p"
    if 141855469 <= e <= 141858900: return "kinase_3p"
    if 141582250 <= e <= 141582800: return "novel_end"
    if r.n_junc == 0 and s >= 141567648 and e <= 141782600 and not ov(s, e, A_EX) and not (141580767 <= e <= 141582800): return "alpha_prom_intron"
    if r.n_junc == 0 and s >= 141792300 and e <= 141855468 and not ov(s, e, K_EX): return "kinase_intron"
    return "other"
d["feature"] = [feat(r, j) for r, j in zip(d.itertuples(), J)]
print(d.feature.value_counts())
m = pd.read_csv("/mnt/h/scratch/RAID25/gex_aggr_prep/step2_anno_40.csv")
m["core"] = m.barcode.str.split("-").str[0] + "-1"; m["study"] = m.library_id.str[:6]
m["group"] = np.where(m.study == "RAID25", np.where(m.is_din1, "RAID25 DCLK1-IN-1", "RAID25 vehicle"), np.where(m.is_adenine, "ADER24 adenine", "ADER24 control"))
d = d.merge(m[["library_id", "core", "celltype", "study", "group"]], left_on=["library", "barcode"], right_on=["library_id", "core"])
F = ["alpha_3p", "alpha_junc", "kinase_3p", "kinase_junc", "beta_first_junc", "novel_end", "alpha_prom_intron", "kinase_intron"]
def table(keys):
    c = d.groupby(keys + ["feature"]).size().unstack(fill_value=0).reindex(columns=F, fill_value=0)
    n = m.groupby(keys).agg(n_cells=("core", "size"), umis=("nCount_RNA", "sum"))
    cells_any = d[d.feature.isin(["alpha_3p", "alpha_junc", "kinase_3p", "kinase_junc", "beta_first_junc"])].groupby(keys).apply(lambda x: x[["library", "barcode"]].drop_duplicates().shape[0])
    t = n.join(c).fillna(0); t["cells_with_mature"] = cells_any.reindex(t.index).fillna(0)
    for f in F: t[f + "_per1e5"] = t[f] / t.umis * 1e5
    t["alpha_mature"] = t.alpha_3p + t.alpha_junc; t["kinase_mature"] = t.kinase_3p + t.kinase_junc
    t["kinase_share"] = t.kinase_mature / (t.alpha_mature + t.kinase_mature).replace(0, np.nan)
    t["kinase_prom_share_nascent"] = t.kinase_intron / (t.kinase_intron + t.alpha_prom_intron).replace(0, np.nan)
    t["novel_per_alpha_intron"] = t.novel_end / t.alpha_prom_intron.replace(0, np.nan)
    t["pct_cells_mature"] = 100 * t.cells_with_mature / t.n_cells
    return t
T = table(["celltype"]).sort_values("umis", ascending=False); T.to_csv(f"{R}/results/dclk1_by_celltype.csv")
G = table(["group", "celltype"]); G.to_csv(f"{R}/results/dclk1_by_group_celltype.csv")
L = table(["group", "library", "celltype"]) if False else None
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(T[["n_cells", "alpha_3p", "alpha_junc", "kinase_3p", "kinase_junc", "beta_first_junc", "novel_end", "alpha_prom_intron", "kinase_intron"]].astype(int))
print(T[["alpha_3p_per1e5", "kinase_3p_per1e5", "alpha_prom_intron_per1e5", "kinase_intron_per1e5", "kinase_share", "kinase_prom_share_nascent", "novel_per_alpha_intron", "pct_cells_mature"]].round(2))
d.to_csv(f"{R}/data/dclk1_umis_annotated.tsv.gz", sep="\t", index=False)
