# Append study = "joint" rows (ADER24 + RAID25 pooled) to the model-comparison count tables in explorer/data, so the
# page's "both studies" options work. Idempotent: existing joint rows are replaced. Run after build_explorer_data.py.
import pandas as pd
D = "/mnt/h/scratch/RAID25/chasm/explorer/data"
for name, keys in [("prev_chrom", ["model", "padj", "diet", "chrom"]), ("prev_celltype", ["model", "padj", "celltype", "chrom"])]:
    d = pd.read_csv(f"{D}/{name}.csv", dtype={"padj": str}); d = d[d.study != "joint"]
    j = d.groupby(keys)[["n", "gain", "loss"]].sum().reset_index().assign(study="joint")
    j["pct_gain"] = 100 * j.gain / j.n; j["pct_loss"] = 100 * j.loss / j.n
    if "key" in d: j["key"] = j.model + "|" + j.padj + "|joint|" + j.diet + "|" + j.chrom
    d = pd.concat([d, j[d.columns]]); d.to_csv(f"{D}/{name}.csv", index=False); print(name, len(j), "joint rows")
