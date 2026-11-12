"""Step 0 for the two human DEFND-seq libraries (2026-10-30): 1 Mb bin Tn5 insertion counts per annotated nucleus from the cellranger-arc
fragments (Z:/human_DEFND/cellranger_refEnsembl113/<lib>/<lib>-DEFND-ATAC/outs/fragments.tsv.gz), matching the atlas step 0 (snapATAC2 tile
insertion counts): each fragment contributes two insertions, at start and at end - 1. Bins [k*1e6, (k+1)*1e6) on the atlas bin list
(kidney_atlas_99/wavelet/bins_1mb.csv: chr1-22, chrX). chrY insertions are counted separately (coverage only; not modelled, as in the atlas).
Nuclei: annotated barcodes of gex_aggr_prep/atac_conv_gex_aggr_anno.csv (barcode_atac), labels = celltype.
Outputs (human_defnd/wavelet/bins_raw/): <lib>.mtx.gz (bins x nuclei), <lib>_cells.txt, <lib>_celltype.txt; <lib>_chrY_bins.csv.gz
(nucleus x chrY 1 Mb bin insertions); <lib>_cell_stats.csv (fragments, insertions, chrM fragments per nucleus)."""
import sys, gzip, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io as sio
lib = sys.argv[1]; Z = "/mnt/z/human_DEFND"; H = "/mnt/h/scratch/kidney_atlas_99/human_defnd/wavelet"
F = f"{Z}/cellranger_refEnsembl113/{lib}/{lib}-DEFND-ATAC/outs/fragments.tsv.gz"
a = pd.read_csv(f"{Z}/gex_aggr_prep/atac_conv_gex_aggr_anno.csv", usecols=["library_id_gex", "barcode_atac", "celltype"])
a = a[a.library_id_gex.str.startswith(lib)].drop_duplicates("barcode_atac"); cells = a.barcode_atac.values; cidx = pd.Series(np.arange(len(cells)), index=cells)
B = pd.read_csv(f"{H}/bins_1mb.csv"); bkey = pd.Series(np.arange(len(B)), index=B.chrom + ":" + (B.start // 1_000_000).astype(str))
nb = len(B); M = np.zeros((len(cells), nb), dtype=np.int64); Y = {}; nfrag = np.zeros(len(cells), np.int64); nmt = np.zeros(len(cells), np.int64)
it = pd.read_csv(F, sep="\t", comment="#", header=None, usecols=[0, 1, 2, 3], names=["c", "s", "e", "bc"], dtype={"c": str, "s": np.int64, "e": np.int64, "bc": str}, chunksize=10_000_000)
n = 0
for ch in it:
    n += len(ch); ch = ch[ch.bc.isin(cidx.index)]
    ci = cidx[ch.bc].values; np.add.at(nfrag, ci, 1)
    mt = ch.c.values == "chrM"; np.add.at(nmt, ci[mt], 1)
    for pos in (ch.s.values, ch.e.values - 1):
        key = pd.Index(ch.c.values + ":" + (pos // 1_000_000).astype(str))
        bi = bkey.reindex(key).values; ok = ~np.isnan(bi); np.add.at(M, (ci[ok], bi[ok].astype(np.int64)), 1)
        y = ch.c.values == "chrY"
        if y.any():
            for c_, b_ in zip(ci[y], pos[y] // 1_000_000): Y[(c_, b_)] = Y.get((c_, b_), 0) + 1
    print(lib, n, "fragments read", flush=True)
S = sp.csr_matrix(M.T)
with gzip.open(f"{H}/bins_raw/{lib}.mtx.gz", "wb") as f: sio.mmwrite(f, S)
open(f"{H}/bins_raw/{lib}_cells.txt", "w").write("\n".join(cells) + "\n"); open(f"{H}/bins_raw/{lib}_celltype.txt", "w").write("\n".join(a.celltype.values) + "\n")
pd.DataFrame([(cells[c], b * 1_000_000, v) for (c, b), v in Y.items()], columns=["barcode", "chrY_bin_start", "insertions"]).to_csv(f"{H}/bins_raw/{lib}_chrY_bins.csv.gz", index=False)
pd.DataFrame({"barcode": cells, "celltype": a.celltype.values, "fragments": nfrag, "chrM_fragments": nmt, "insertions_bins": M.sum(1)}).to_csv(f"{H}/bins_raw/{lib}_cell_stats.csv", index=False)
print(lib, "done", S.shape, flush=True)
