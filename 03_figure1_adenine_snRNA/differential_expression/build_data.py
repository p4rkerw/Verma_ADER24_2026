# Datasets for the cell-type factor explorer (celltype_explorer/data/*.csv) from chasm/cna_analysis/v1_working/factor_de/
# (scripts/factor_de.R: per-celltype pseudobulk DESeq2 + fgsea per factor; scripts/factor_motif.R: chromVAR motifs vs DCLK1-IN-1).
# Each file stays under 8 MB: DE and GSEA are split per factor; expression lookup is wide and split by gene initial.
import os, numpy as np, pandas as pd
S = "/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_working/factor_de"; OUT = "/mnt/h/scratch/RAID25/celltype_explorer/data"
os.makedirs(OUT, exist_ok=True)
g3 = lambda v: float(f"{v:.3g}") if pd.notna(v) else v
CON = ["treatment", "treatment_noA01", "diet", "sex", "age", "celltype"]   # treatment_noA01: sensitivity without vehicle rat A01 (high ribosomal reads); celltype: identity vs rest (celltype_identity.R)

de = pd.concat([pd.read_csv(f"{S}/de_all.csv.gz", low_memory=False), pd.read_csv(f"{S}/de_all_noA01.csv.gz", low_memory=False), pd.read_csv(f"{S}/de_all_celltype.csv.gz", low_memory=False)])
fits = pd.concat([pd.read_csv(f"{S}/fits.csv"), pd.read_csv(f"{S}/fits_noA01.csv"), pd.read_csv(f"{S}/fits_celltype.csv")])
gs = pd.concat([pd.read_csv(f"{S}/gsea.csv.gz"), pd.read_csv(f"{S}/gsea_noA01.csv.gz"), pd.read_csv(f"{S}/gsea_celltype.csv.gz")])
# pathway counts from the GSEA table (a few unscored sets have NA p, which made the R summary NA)
pc = gs.assign(up=(gs.padj < 0.05) & (gs.NES > 0), dn=(gs.padj < 0.05) & (gs.NES < 0)).groupby(["contrast", "celltype"]).agg(n_path_up=("up", "sum"), n_path_down=("dn", "sum")).reset_index()
fits = fits.drop(columns=["n_path_up", "n_path_down"]).merge(pc, on=["contrast", "celltype"], how="left")
mo = pd.read_csv(f"{S}/motif_treatment.csv"); mc = pd.read_csv(f"{S}/motif_celltype.csv")
msum = lambda m, c: m.groupby("celltype").apply(lambda d: pd.Series({"n_motif_sig": int((d.padj < 0.05).sum()), "pct_motif_p05": round(100 * (d.p < 0.05).mean(), 1)}), include_groups=False).reset_index().assign(contrast=c)
fits = fits.merge(pd.concat([msum(mo, "treatment"), msum(mc, "celltype")]), on=["contrast", "celltype"], how="left")
fits["key"] = fits.contrast + "|" + fits.celltype
fits.to_csv(f"{OUT}/fits.csv", index=False)

rng = np.random.default_rng(1)
for c in CON:
    d = de[de.contrast == c].copy()
    d["sig"] = (d.padj < 0.05) & (d.log2FoldChange.abs() >= 1) if c == "celltype" else d.pvalue < 0.05
    bg = d[~d.sig & d.pvalue.notna()].groupby("celltype", group_keys=False).apply(lambda x: x.sample(min(len(x), 800), random_state=1))
    keep = pd.concat([d[d.sig], bg])
    keep = keep[["celltype", "gene", "log2FoldChange", "lfcSE", "pvalue", "padj", "baseMean"]].copy()
    keep["log2FoldChange"] = keep.log2FoldChange.round(3); keep["lfcSE"] = keep.lfcSE.round(3); keep["baseMean"] = keep.baseMean.round(1)
    for k in ["pvalue", "padj"]: keep[k] = keep[k].map(g3)
    keep["key"] = keep.celltype + "|" + keep.gene
    keep.to_csv(f"{OUT}/de_{c}.csv", index=False)
    print(c, "DE rows", len(keep), f"{os.path.getsize(f'{OUT}/de_{c}.csv')/1e6:.1f} MB")

for c in CON:
    g = gs[(gs.contrast == c) & (gs.pval < 0.05)].copy()
    if c == "celltype": g = g[g.padj < 0.05]
    g["pathway_label"] = g.pathway.str.replace(r"^(HALLMARK|REACTOME|GOBP)_", "", regex=True).str.replace("_", " ").str.lower()
    g = g[["collection", "celltype", "pathway", "pathway_label", "NES", "pval", "padj", "size", "n_leading", "leading_edge"]]
    g["NES"] = g.NES.round(3)
    for k in ["pval", "padj"]: g[k] = g[k].map(g3)
    g["key"] = g.collection + "|" + g.celltype + "|" + g.pathway
    g.to_csv(f"{OUT}/gsea_{c}.csv", index=False)
    print(c, "GSEA rows", len(g), f"{os.path.getsize(f'{OUT}/gsea_{c}.csv')/1e6:.1f} MB")

# motifs vs DCLK1-IN-1, with the TF's own RNA change in the same celltype (first gene of a dimer, rat capitalisation)
tr = de[de.contrast == "treatment"][["celltype", "gene", "log2FoldChange", "pvalue"]]
mo["tf_gene"] = mo.tf.str.split("::").str[0].str.replace(r"\(var\.\d\)", "", regex=True).str.strip().str.capitalize()
mo = mo.merge(tr.rename(columns={"gene": "tf_gene", "log2FoldChange": "tf_rna_log2fc", "pvalue": "tf_rna_p"}), on=["celltype", "tf_gene"], how="left")
mo = mo.rename(columns={"mean_z_vehicle": "mean_z_ref", "mean_z_dclk": "mean_z_alt"})
for k in ["mean_z_ref", "mean_z_alt", "effect", "effect_frip", "tf_rna_log2fc"]: mo[k] = mo[k].round(3)
for k in ["p", "padj", "p_frip", "padj_frip", "tf_rna_p"]: mo[k] = mo[k].map(g3)
mo["key"] = mo.celltype + "|" + mo.motif
mo[["celltype", "motif", "tf", "family", "n_rats_vehicle", "n_rats_dclk", "n_cells", "mean_z_ref", "mean_z_alt", "effect", "p", "padj",
    "effect_frip", "p_frip", "padj_frip", "tf_gene", "tf_rna_log2fc", "tf_rna_p", "key"]].to_csv(f"{OUT}/motif_treatment.csv", index=False)
# motif identity (celltype vs the rat's other cells), with the TF's own identity RNA log2FC
ci = de[de.contrast == "celltype"][["celltype", "gene", "log2FoldChange", "pvalue"]]
mc["tf_gene"] = mc.tf.str.split("::").str[0].str.replace(r"\(var\.\d\)", "", regex=True).str.strip().str.capitalize()
mc = mc.merge(ci.rename(columns={"gene": "tf_gene", "log2FoldChange": "tf_rna_log2fc", "pvalue": "tf_rna_p"}), on=["celltype", "tf_gene"], how="left")
for k in ["mean_z_ref", "mean_z_alt", "effect", "tf_rna_log2fc"]: mc[k] = mc[k].round(3)
for k in ["p", "padj", "tf_rna_p"]: mc[k] = mc[k].map(g3)
mc["key"] = mc.celltype + "|" + mc.motif
mc[["celltype", "motif", "tf", "family", "n_rats", "n_cells", "mean_z_ref", "mean_z_alt", "effect", "p", "padj", "tf_gene", "tf_rna_log2fc", "tf_rna_p", "key"]].to_csv(f"{OUT}/motif_celltype.csv", index=False)
q = pd.read_csv(f"{S}/motif_treatment_qc.csv").round(4); q["key"] = q.celltype + "|" + q.treatment; q.to_csv(f"{OUT}/motif_treatment_qc.csv", index=False)

# expression lookup: wide (gene x "celltype|group"), split by initial
ex = pd.read_csv(f"{S}/expr_groups.csv.gz")
groups = [c for c in ex.columns if c not in ("gene", "celltype")]
lg = ex.melt(id_vars=["gene", "celltype"], value_vars=groups, var_name="grp", value_name="v").dropna()
lg["col"] = lg.celltype + "|" + lg.grp
w = lg.pivot(index="gene", columns="col", values="v").round(1).reset_index()
first = w.gene.str[0].str.upper()
parts = {"expr_a_f": first.between("A", "F"), "expr_g_m": first.between("G", "M"), "expr_n_z": ~(first.between("A", "F") | first.between("G", "M"))}
for k, m in parts.items():
    w[m].to_csv(f"{OUT}/{k}.csv", index=False); print(k, int(m.sum()), "genes", f"{os.path.getsize(f'{OUT}/{k}.csv')/1e6:.1f} MB")
sz = pd.read_csv(f"{S}/expr_group_sizes.csv"); sz["key"] = sz.celltype + "|" + sz.egroup; sz.to_csv(f"{OUT}/expr_group_sizes.csv", index=False)
# DCLK1-IN-1 DE diagnostics (scripts/treatment_de_diagnostics.R)
if os.path.exists(f"{S}/treatment_diagnostics.csv"):
    td = pd.read_csv(f"{S}/treatment_diagnostics.csv").round(3); td["key"] = td.celltype; td.to_csv(f"{OUT}/treatment_diagnostics.csv", index=False)
# bulk RNA-seq (scripts/bulk_de.R)
if os.path.exists(f"{S}/bulk_de.csv.gz"):
    b = pd.read_csv(f"{S}/bulk_de.csv.gz")
    b = b[["gene_id", "symbol", "biotype", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "log2FoldChange_sn6rats", "pvalue_sn6rats", "padj_sn6rats"]].copy()
    for k in ["baseMean"]: b[k] = b[k].round(1)
    for k in ["log2FoldChange", "lfcSE", "stat", "log2FoldChange_sn6rats"]: b[k] = b[k].round(3)
    for k in ["pvalue", "padj", "pvalue_sn6rats", "padj_sn6rats"]: b[k] = b[k].map(g3)
    b[b.pvalue.notna()].to_csv(f"{OUT}/bulk_de.csv", index=False)
    bg = pd.read_csv(f"{S}/bulk_gsea.csv.gz"); bg = bg[bg.pval < 0.05].copy()
    bg["pathway_label"] = bg.pathway.str.replace(r"^(HALLMARK|REACTOME|GOBP)_", "", regex=True).str.replace("_", " ").str.lower()
    bg["NES"] = bg.NES.round(3)
    for k in ["pval", "padj"]: bg[k] = bg[k].map(g3)
    bg["key"] = bg.analysis + "|" + bg.collection + "|" + bg.pathway
    bg[["analysis", "collection", "pathway", "pathway_label", "NES", "pval", "padj", "size", "n_leading", "leading_edge", "key"]].to_csv(f"{OUT}/bulk_gsea.csv", index=False)
    v = pd.read_csv(f"{S}/bulk_vs_snrna.csv").round(3); v["p_rho"] = pd.read_csv(f"{S}/bulk_vs_snrna.csv").p_rho.map(g3); v["key"] = v.contrast + "|" + v.celltype; v.to_csv(f"{OUT}/bulk_vs_snrna.csv", index=False)
    cp = pd.read_csv(f"{S}/bulk_composition.csv"); cp["NES"] = cp.NES.round(3)
    for k in ["pval", "padj"]: cp[k] = cp[k].map(g3)
    cp.to_csv(f"{OUT}/bulk_composition.csv", index=False)
    sm = pd.read_csv(f"{S}/bulk_samples.csv").round(3); sm.to_csv(f"{OUT}/bulk_samples.csv", index=False)
    su = pd.read_csv(f"{S}/bulk_summary.csv").round(3); su.to_csv(f"{OUT}/bulk_summary.csv", index=False)
    # NES of every Hallmark / Reactome pathway: bulk vs each celltype's snRNA DCLK1-IN-1 result
    fb = pd.read_csv(f"{S}/bulk_gsea.csv.gz"); fb = fb[(fb.analysis == "bulk_6v6") & fb.collection.isin(["Hallmark", "Reactome"])][["collection", "pathway", "NES", "padj"]]
    fs_ = gs[gs.contrast.isin(["treatment", "treatment_noA01"]) & gs.collection.isin(["Hallmark", "Reactome"])][["contrast", "celltype", "collection", "pathway", "NES", "padj"]]
    nc = fs_.merge(fb, on=["collection", "pathway"], suffixes=("_sc", "_bulk"))
    nc["pathway_label"] = nc.pathway.str.replace(r"^(HALLMARK|REACTOME)_", "", regex=True).str.replace("_", " ").str.lower()
    for k in ["NES_sc", "NES_bulk"]: nc[k] = nc[k].round(2)
    for k in ["padj_sc", "padj_bulk"]: nc[k] = nc[k].map(lambda v: float(f"{v:.2g}") if pd.notna(v) else v)
    nc["key"] = nc.contrast + "|" + nc.celltype + "|" + nc.collection + "|" + nc.pathway
    nc[["contrast", "celltype", "collection", "pathway", "pathway_label", "NES_sc", "padj_sc", "NES_bulk", "padj_bulk", "key"]].to_csv(f"{OUT}/bulk_nes_compare.csv", index=False)
for f in sorted(os.listdir(OUT)): print(f"{os.path.getsize(f'{OUT}/{f}')/1e6:6.2f} MB  {f}")
