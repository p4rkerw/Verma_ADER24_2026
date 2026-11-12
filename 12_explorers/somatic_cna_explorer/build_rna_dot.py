"""RNA dosage lollipop data for the rat explorer RNA dosage tab (2026-10-27) -> explorer/data/rna_dot.csv.
Rows: model (RNA-tab models: gc, gc_chromdisp, uncorrected, uncorrected_no10_12, v2, v3) x padj (0.05, 0.001, 1e-06) x scope (ADER24, RAID25, joint)
x group_type (celltype | chrom) x group x cls:
  loss_whole / gain_whole: whole-chromosome calls of that model (p_val_adjust < padj, direction from gamma_ci); per-cell RNA log2 O/E on the called
    chromosome (UMIs of its genes; expected = cell total x the chromosome's share among cells neutral under the model in the same library x celltype,
    >= 20 cells), minus the mean of neutral cell x chromosomes of the same group -> shift relative to neutral. Reliable chromosomes only (ADER24 chr10/12 out).
  loss_sub / gain_sub: sub-chromosomal = window calls of the v3 segment model (model_v3_segments, ~25 Mb windows, padj < 1e-3) on chromosomes the
    whole-chromosome v3 model calls neutral; window RNA log2 O/E minus the mean of neutral windows of the same group. Same for every model / padj.
  n = cell x chromosome (or cell x window) tests, libs = libraries contributing. Chaotic cells included."""
import numpy as np, pandas as pd
C = "/mnt/h/scratch/RAID25/chasm"; V = f"{C}/cna_analysis/v1_gex"; OUT = f"{C}/explorer/data/rna_dot.csv"
CHR = [f"chr{i}" for i in range(1, 21)] + ["chrX"]; UNREL = {("ADER24", "chr10"), ("ADER24", "chr12")}
MODELS = {"gc": "model1_gc_untrim", "gc_chromdisp": "model1_gc_untrim_chromdisp", "uncorrected": "model1_calib_real_untrim",
          "uncorrected_no10_12": "model1_calib_real_untrim_no10_12", "v2": "model_v2_loco", "v3": "model_v3_nb"}
THR = [0.05, 1e-3, 1e-6]
wc = pd.read_csv(f"{C}/cna_analysis/v1_working/working_calls.csv.gz", usecols=["library", "bc", "celltype"]).drop_duplicates(["library", "bc"])
rna = pd.read_csv(f"{C}/model_v2_loco/rna_chrom_umis.csv.gz").drop(columns="celltype").melt(id_vars=["library", "bc", "total"], value_vars=CHR, var_name="chrom", value_name="umi")
rna = rna.merge(wc, on=["library", "bc"]); rna["study"] = rna.library.str[:6]
rna = rna[[(s, c) not in UNREL for s, c in zip(rna.study, rna.chrom)]]
def summarise(d, cls_col, val="lo"):
    """per scope x group_type x group: class mean minus neutral mean"""
    out = []
    for scope, ds in [("ADER24", d[d.study == "ADER24"]), ("RAID25", d[d.study == "RAID25"]), ("joint", d)]:
        for gt in ["celltype", "chrom"]:
            g = ds.groupby([gt, cls_col]).agg(m=(val, "mean"), n=(val, "size"), libs=("library", "nunique")).reset_index()
            base = g[g[cls_col] == "neutral"].set_index(gt).m
            g = g[g[cls_col] != "neutral"].copy(); g["v"] = g.m - g[gt].map(base)
            out.append(g.rename(columns={gt: "group"}).assign(scope=scope, group_type=gt))
    return pd.concat(out)
rows = []
for m, folder in MODELS.items():
    s = pd.read_csv(f"{V}/cna_states_{folder}.csv.gz", usecols=["library", "bc", "chrom", "gamma_ci", "p_val_adjust"])
    d = rna.merge(s, on=["library", "bc", "chrom"])
    for t in THR:
        call = d.p_val_adjust < t
        d["st"] = np.where(call & (d.gamma_ci > 1), "gain_whole", np.where(call & (d.gamma_ci < 1), "loss_whole", "neutral"))
        ref = d[d.st == "neutral"].groupby(["library", "celltype", "chrom"]).agg(u=("umi", "sum"), tt=("total", "sum"), k=("umi", "size"))
        ref = ref[ref.k >= 20]; x = d.join((ref.u / ref.tt).rename("sh"), on=["library", "celltype", "chrom"]).dropna(subset=["sh"])
        x["lo"] = np.log2((x.umi + .5) / (x.total * x.sh + .5))
        g = summarise(x, "st"); g["model"] = m; g["padj"] = t; rows.append(g.rename(columns={"st": "cls"}))
    print("whole", m, flush=True)
# sub-chromosomal (window model, segmental tests only)
S = pd.read_csv(f"{C}/model_v3_segments/tests_real.csv.gz", usecols=["library", "study", "bc", "celltype", "window", "chrom", "state", "reliable", "segmental"])
S = S[S.reliable & S.segmental]
rw = pd.read_csv(f"{C}/model_v3_segments/rna_window_umis.csv.gz"); wins = [c for c in rw.columns if c.startswith("chr")]
rw = rw.melt(id_vars=["library", "bc", "total"], value_vars=wins, var_name="window", value_name="umi")
S = S.merge(rw, on=["library", "bc", "window"])
ref = S[S.state == "neutral"].groupby(["library", "celltype", "window"]).agg(u=("umi", "sum"), tt=("total", "sum"), k=("umi", "size"))
ref = ref[(ref.k >= 20) & (ref.u > 0)]; S = S.join((ref.u / ref.tt).rename("sh"), on=["library", "celltype", "window"]).dropna(subset=["sh"])
S["lo"] = np.log2((S.umi + .5) / (S.total * S.sh + .5)); S["st"] = S.state.map({"loss": "loss_sub", "gain": "gain_sub", "neutral": "neutral"})
g = summarise(S, "st").rename(columns={"st": "cls"})
for m in MODELS:
    for t in THR: rows.append(g.assign(model=m, padj=t))
R = pd.concat(rows)[["model", "padj", "scope", "group_type", "group", "cls", "v", "n", "libs"]].round(4)
R["key"] = R[["model", "padj", "scope", "group_type", "group", "cls"]].astype(str).agg("|".join, axis=1); R.to_csv(OUT, index=False)
print(R[(R.model == "v3") & (R.padj == 1e-3) & (R.scope == "RAID25") & (R.group_type == "celltype")].pivot(index="group", columns="cls", values="v").round(2).to_string())
