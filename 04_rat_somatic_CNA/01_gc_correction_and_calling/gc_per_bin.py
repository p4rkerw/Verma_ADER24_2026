# Exact GC fraction (non-N bases) for each 1 Mb fragment-count bin, using the bin coordinates in the rds rownames
# ("chr1-999860-1999718", 1-based inclusive). Replaces bin_qc/results/gc_1Mb.csv, whose (start-1)//1e6 indexing was
# shifted by one bin relative to the count matrix (count tiles are ~999.86 kb, not exactly 1 Mb).
import sys, pandas as pd, numpy as np
fa, bins_txt, out = sys.argv[1:4]
rs = pd.read_csv("/mnt/h/scratch/RAID25/chasm/cna_analysis/v1_gex/extract/refseq_chrom_map.csv"); acc2chr = dict(zip(rs.refseq, rs.chrom))
b = pd.Series(open(bins_txt).read().split()).str.extract(r"^(chr[^-]+)-(\d+)-(\d+)$"); b.columns = ["chrom", "start", "end"]
b["bin"] = open(bins_txt).read().split(); b[["start", "end"]] = b[["start", "end"]].astype(int)
res = {}
def flush(ch, seq):
    s = np.frombuffer("".join(seq).upper().encode(), dtype=np.uint8)
    isgc = np.concatenate([[0], np.cumsum((s == ord("G")) | (s == ord("C")))]); isat = np.concatenate([[0], np.cumsum((s == ord("A")) | (s == ord("T")))])
    for _, r in b[b.chrom == ch].iterrows():
        gc = isgc[r.end] - isgc[r.start - 1]; at = isat[r.end] - isat[r.start - 1]; L = r.end - r.start + 1
        res[r.bin] = (gc / (gc + at) if gc + at else np.nan, 1 - (gc + at) / L)
ch, seq = None, []
with open(fa) as f:
    for l in f:
        if l.startswith(">"):
            if ch: flush(ch, seq)
            ch = acc2chr.get(l[1:].split()[0]); seq = []
        elif ch: seq.append(l.strip())
if ch: flush(ch, seq)
b["gc"] = b.bin.map(lambda k: res[k][0]); b["n_frac"] = b.bin.map(lambda k: res[k][1])
b.to_csv(out, index=False); print(b.groupby("chrom").gc.mean().round(4).sort_values().to_string()); print("missing", b.gc.isna().sum())
