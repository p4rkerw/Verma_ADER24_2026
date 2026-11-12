"""Per-cell somatic CNA events and burden from the final kidney_atlas_99 SVD call set (wavelet/scripts/run_svd_downstream.sh):
  whole-chromosome (single_segment) loss: dev <= -1.0, z <= -3, NB padj < 0.01, gamma < 1
  whole-chromosome gain: dev >= 0.75, z >= 3, NB padj < 0.01, gamma > 1
  sub-chromosomal loss: >= 20 bins, dev <= -1.25;  sub-chromosomal gain: >= 50 bins, dev >= 1.0
  (dev = cn_state_raw - library median over autosomal segments)
Outputs (burden_de/data/): events.csv.gz (library, ID, chrom, start, end, type, scope) incl. chrX for cis masking;
cell_burden.csv.gz (library, ID, celltype, n_events, n_loss, n_gain, mb_altered, frac_genome; autosomes only)."""
import os, glob, numpy as np, pandas as pd
K = "/mnt/h/scratch/kidney_atlas_202"; W = f"{K}/wavelet"; O = f"{K}/burden_de/data"; os.makedirs(O, exist_ok=True)
CH = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
bins = pd.read_csv(f"{W}/bins_1mb.csv")
libs = sorted(os.path.basename(f)[:-len("_real_done.txt")] for f in glob.glob(f"{W}/results_svd/*_real_done.txt"))
EV, CB = [], []
for lib in libs:
    d = pd.read_csv(f"{W}/results_svd/{lib}_real_cn.csv.gz", usecols=["ID", "segment_id", "chrom_name", "cn_state_raw", "n_bins", "indicator"])
    d["dev"] = d.cn_state_raw - d.loc[d.chrom_name != "chrX", "cn_state_raw"].median(); d = d[d.chrom_name.isin(CH)]
    se = d.segment_id.str.extract(r"_(\d+)_(\d+)$").astype(float); d["start"], d["end"] = se[0], se[1]
    nb = pd.read_csv(f"{W}/nb_cells/{lib}_real_nb.csv.gz", usecols=["ID", "chrom_name", "padj_nb", "gamma"])
    z = pd.read_csv(f"{W}/ztest/{lib}_real_z.csv.gz", usecols=["ID", "chrom_name", "z"])
    d = d.merge(nb, on=["ID", "chrom_name"], how="left").merge(z, on=["ID", "chrom_name"], how="left")
    w = d.indicator == "single_segment"
    d["type"] = np.select([w & (d.dev <= -1) & (d.z <= -3) & (d.padj_nb < 0.01) & (d.gamma < 1),
                           w & (d.dev >= 0.75) & (d.z >= 3) & (d.padj_nb < 0.01) & (d.gamma > 1),
                           ~w & (d.n_bins >= 20) & (d.dev <= -1.25), ~w & (d.n_bins >= 50) & (d.dev >= 1.0)],
                          ["loss", "gain", "loss", "gain"], "")
    d["scope"] = np.where(w, "whole", "sub"); e = d[d.type != ""].assign(library=lib)[["library", "ID", "chrom_name", "start", "end", "type", "scope", "n_bins"]]
    EV.append(e)
    bc = open(f"{W}/bins_raw/{lib}_cells.txt").read().split(); ct = open(f"{W}/bins_raw/{lib}_celltype.txt").read().split("\n")[:len(bc)]
    c = pd.DataFrame({"library": lib, "ID": [b.replace("-", ".") for b in bc], "celltype": ct})
    a = e[e.chrom_name != "chrX"]
    g = a.groupby("ID").agg(n_events=("type", "size"), n_loss=("type", lambda t: (t == "loss").sum()), n_gain=("type", lambda t: (t == "gain").sum()),
                             mb_altered=("n_bins", "sum"))
    c = c.merge(g, on="ID", how="left").fillna({"n_events": 0, "n_loss": 0, "n_gain": 0, "mb_altered": 0}); CB.append(c)
E = pd.concat(EV); C = pd.concat(CB)
auto_mb = int((bins.chrom.isin(CH[:-1])).sum())   # autosomal 1 Mb bins in the wavelet input
C["frac_genome"] = C.mb_altered / auto_mb
E.to_csv(f"{O}/events.csv.gz", index=False); C.to_csv(f"{O}/cell_burden.csv.gz", index=False)
print("autosomal Mb (bins):", auto_mb); print(C.n_events.clip(upper=3).value_counts(normalize=True).round(4)); print(E.groupby(["scope", "type"]).size())
