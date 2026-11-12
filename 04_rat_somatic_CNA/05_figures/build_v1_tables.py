"""Per library x cell type x chromosome counts from the locked v1 call set
(chasm/cna_analysis/v1_working/working_calls.csv.gz: model1_gc_untrim_chromdisp, padj < 1e-3, chrY excluded,
ADER24 chr10/12 reliable=False). Feeds every make_*_figs.py script in this folder.
Writes v1_prop_by_library_celltype_chrom.csv and v1_library_meta.csv.
"""
import os
import pandas as pd

ROOT = "/mnt/h/scratch/RAID25"
V1 = f"{ROOT}/chasm/cna_analysis/v1_working"
OUT = os.path.dirname(os.path.abspath(__file__))

w = pd.read_csv(f"{V1}/working_calls.csv.gz",
                usecols=["study", "library", "bc", "celltype", "chrom", "read_depth", "state", "reliable"])
w["gain"] = w.state == "gain"
w["loss"] = w.state == "loss"
g = (w.groupby(["study", "library", "celltype", "chrom", "reliable"])
       .agg(n_cells=("bc", "size"), n_gain=("gain", "sum"), n_loss=("loss", "sum"), med_depth=("read_depth", "median"))
       .reset_index().rename(columns={"library": "library_id"}))
g["prop_gain"] = g.n_gain / g.n_cells
g["prop_loss"] = g.n_loss / g.n_cells
g.to_csv(f"{OUT}/v1_prop_by_library_celltype_chrom.csv", index=False)

lib = pd.read_csv(f"{V1}/tables/library_rates.csv")
lib = lib[(lib.chrom_set == "all") & (lib.handling == "reliable")]
meta = lib[["library", "study", "assay", "rat", "sex", "diet", "treatment", "age_months"]].rename(columns={"library": "library_id"})
meta["sex"] = meta.sex.map({"F": "Female", "M": "Male"})
depth = w.groupby("library").read_depth.median().rename("med_depth").reset_index().rename(columns={"library": "library_id"})
meta = meta.merge(depth, on="library_id")
meta.to_csv(f"{OUT}/v1_library_meta.csv", index=False)
print(len(g), "rows;", meta.shape[0], "libraries")
