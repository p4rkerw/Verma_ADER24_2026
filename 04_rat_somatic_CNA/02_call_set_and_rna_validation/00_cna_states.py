# Per-cell x chromosome CNA state from CHASM model1_NB (v1) calls
import sys
MODEL = sys.argv[1] if len(sys.argv) > 1 else "model1_NB_anno40"   # model1_NB = original Apr 20 calls (pre-finalized labels)
import pandas as pd, glob, os
rows = []
for d in sorted(os.path.dirname(f) for f in glob.glob(f"chasm/{MODEL}/*/chasm_all_mode.csv")):
    lib = os.path.basename(d)
    c = pd.read_csv(f"{d}/chasm_all_mode.csv", usecols=["celltype","chrom","barcode","read_depth","gamma_ci","p_val_adjust","calledCNA"])
    c["library"] = lib
    rows.append(c)
c = pd.concat(rows, ignore_index=True)
c["chrom"] = c.chrom.str.replace("_depth", "", regex=False)
c["bc"] = c.barcode.str.split("-").str[0]
c["state"] = "neutral"
c.loc[(c.calledCNA == "YES") & (c.gamma_ci > 1), "state"] = "gain"
c.loc[(c.calledCNA == "YES") & (c.gamma_ci < 1), "state"] = "loss"
c.drop(columns=["barcode"]).to_csv(f"chasm/cna_analysis/v1_gex/cna_states_{MODEL}.csv.gz", index=False)
c["study"] = c.library.str[:6]
print(c.groupby(["study","chrom"]).state.value_counts(normalize=True).unstack().round(4).to_string())
