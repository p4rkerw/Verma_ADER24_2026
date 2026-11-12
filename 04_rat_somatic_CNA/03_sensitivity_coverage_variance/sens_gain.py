"""One-copy GAIN sensitivity (sens_gain.py, 2026-11-01; copy of sens.py with gains): DEFND-seq vs Multiome, locked CHASM chromosome dispersion calls vs the new corrected model (2026-10-31).
Spike-in: in each library 5% of nuclei (seed 31) get one random autosome thinned to 50% of its GC-corrected 1 Mb bin counts (binomial), mimicking a
one-copy loss. Sensitivity = share of spiked nucleus x chromosome pairs called as a loss (pairs already called before spiking excluded).
Call sets: LOCKED = CHASM chromosome dispersion model (Python port), losses at padj < 1e-3, no extra correction.
           NEW = depletion covariate (TSS / FRiP; atlas Multiome: TSS enrichment only) + LOCO technical factors (k = 10) + loss-only, threshold =
           largest padj cut with matched-null loss rate <= 0.3% of nuclei (calibrated on the unspiked null of that dataset).
Datasets: human DEFND (HK2794, HK3041), human Multiome (4 atlas libraries), rat ADER24 DEFND (4 libraries), rat RAID25 Multiome (6 libraries).
Reported overall and by nucleus depth (insertions in kept bins) and by chromosome size. Output: sensitivity/sensitivity.csv, sensitivity_by_depth.csv"""
import os, sys, h5py, numpy as np, pandas as pd, scipy.io as sio
K = "/mnt/h/scratch/kidney_atlas_99"; HD = f"{K}/human_defnd"; RD = "/mnt/h/scratch/RAID25/chasm"; FX = f"{RD}/defnd_fix"; O = f"{FX}/sensitivity"
src = open(f"{HD}/chasm_chromosome_dispersion/chasm_chromdisp.py").read(); exec(src[:src.index("SUM, RNA, BYC, BYCT")]); O = f"{FX}/sensitivity"   # exec redefines O
rng = np.random.default_rng(32)
def expected(M, ct):
    E = np.zeros_like(M); tot = M.sum(1)
    for k in np.unique(ct):
        j = ct == k if (ct == k).sum() >= 30 else np.ones(len(ct), bool); p = M[j].sum(0) / M[j].sum(); E[ct == k] = tot[ct == k, None] * p[None, :]
    return E
def loco(M, ch, E, k=10):
    L = np.log2((M + 1) / (E + 1)); L = L - L.mean(0); out = M.copy()
    for c in np.unique(ch):
        o = ch != c; U, s, Vt = np.linalg.svd(L[:, o], full_matrices=False); S = U[:, :k]
        beta, *_ = np.linalg.lstsq(S, L[:, ch == c], rcond=None); out[:, ch == c] = M[:, ch == c] / 2 ** (S @ beta)
    return out
# ---- dataset loaders: return M (nuclei x bins), chrom per bin, cells, celltype, covariates (n x p)
ref = open(f"{HD}/bin_qc/atlas_ref_libs.txt").read().split()
def h_def(lib, run):
    d = f"{HD}/bin_qc/mtx"; M = sio.mmread(f"{d}/{lib}_{run}.mtx").T.toarray().astype(float); bins = open(f"{d}/{lib}_bins.txt").read().split(); cells = open(f"{d}/{lib}_cells.txt").read().split()
    ct = ctab(f"{HD}/wavelet", lib).set_index("barcode").celltype.reindex(cells).fillna(".lib").values
    a = pd.read_csv(f"{HD}/nucleosome/gc_vs_accessibility.csv"); a = a[a.library == lib].set_index("barcode").reindex(cells)[["TSS_frac", "FRiP"]].values
    return M, np.array([b.split("_")[0] for b in bins]), cells, ct, a
def h_mul(lib, run):
    d = f"{HD}/bin_qc/mtx"; M = sio.mmread(f"{d}/{lib}_{run}.mtx").T.toarray().astype(float); bins = open(f"{d}/{lib}_bins.txt").read().split(); cells = open(f"{d}/{lib}_cells.txt").read().split()
    ct = ctab(f"{K}/wavelet", lib).set_index("barcode").celltype.reindex(cells).fillna(".lib").values
    fn = f"/mnt/s/kidney_atlas_99/kidney3000/{lib}.h5ad"; fn = fn if os.path.exists(fn) else fn.replace(".h5ad", "_single-nuc_expression_matrix.h5ad")
    h = h5py.File(fn, "r"); o = h["obs"]; bc = [b.decode() for b in o[o.attrs["_index"]][:]]; ts = pd.Series(o["tsse"][:], index=bc); h.close()
    return M, np.array([b.split("_")[0] for b in bins]), cells, ct, ts.reindex(cells).values[:, None]
def r_load(lib, run):
    M = sio.mmread(f"{FX}/mtx/{lib}_{run}.mtx").T.toarray().astype(float); bins = open(f"{FX}/mtx/{lib}_bins.txt").read().split(); cells = open(f"{FX}/mtx/{lib}_cells.txt").read().split()
    ct = pd.read_csv(f"{RD}/model1_gc_untrim_chromdisp/{lib}/chasm_all_mode.csv", usecols=["barcode", "celltype"]).drop_duplicates("barcode").set_index("barcode").celltype.reindex(cells).fillna(".lib").values
    if lib.startswith("ADER24"):
        import glob; p = glob.glob(f"/mnt/z/ADER24/cellranger/{lib.replace('-DEFND-RNA', '')}-DEFND-ATAC*/outs/singlecell.csv")[0]
        sc = pd.read_csv(p).set_index("barcode").reindex(cells); pf = sc.passed_filters; cov = np.c_[sc.TSS_fragments / pf, sc.peak_region_fragments / pf]
    else:
        sc = pd.read_csv(f"/mnt/z/RAID25/cellranger_arc/{lib}/outs/per_barcode_metrics.csv").set_index("gex_barcode").reindex(cells); pf = sc.atac_fragments
        cov = np.c_[sc.atac_TSS_fragments / pf, sc.atac_peak_region_fragments / pf]
    return M, np.array([b.split("-")[0] for b in bins]), cells, ct, cov
DATA = {"human DEFND-seq": (h_def, ["HK2794-KYC-LN-01", "HK3041-KYC-LN-01"], [f"chr{i}" for i in range(1, 23)] + ["chrX"]),
        "human Multiome": (h_mul, [ref[0], ref[1], ref[5], ref[6]], [f"chr{i}" for i in range(1, 23)] + ["chrX"]),
        "rat DEFND-seq (ADER24)": (r_load, open(f"{FX}/ader24_libs.txt").read().split()[:4], [f"chr{i}" for i in range(1, 21)] + ["chrX"]),
        "rat Multiome (RAID25)": (r_load, open(f"{FX}/raid25_libs.txt").read().split(), [f"chr{i}" for i in range(1, 21)] + ["chrX"])}
def run_model(M, ch, cells, ct, cov, new):
    if new:
        M = loco(M, ch, expected(M, ct))
    C = pd.DataFrame({c: M[:, ch == c].sum(1) for c in np.unique(ch)}, index=cells)
    if new:
        tot = C.sum(1).values; f = np.where(np.isfinite(cov), cov, np.nanmedian(cov, 0)); Xd = np.c_[np.ones(len(C)), f]
        for c in C.columns:
            sh = pd.Series(C[c].values / tot, index=cells).groupby(ct).transform("median").values
            y = np.log2((C[c].values + 1) / (tot * sh + 1)); b, *_ = np.linalg.lstsq(Xd, y, rcond=None); fit = Xd @ b; C[c] = C[c].values / 2 ** (fit - fit.mean())
    d = C.reset_index(names="barcode").melt(id_vars="barcode", var_name="chrom_name", value_name="count"); d["ID"] = d.barcode; d["celltype"] = d.barcode.map(dict(zip(cells, ct)))
    return model(d)
rows, rows_d = [], []
for name, (loader, libs, chs) in DATA.items():
    CH = chs; auto = [c for c in chs if c != "chrX"]
    for new in [False, True]:
        thr = 1e-3; parts_null, parts_base, parts_sp = [], [], []
        for lib in libs:
            Mr, ch, cells, ct, cov = loader(lib, "real"); Mn, chn, cn_, ctn, covn = loader(lib, "null")
            keep = np.isin(ch, chs); Mr, Mn, ch = Mr[:, keep], Mn[:, keep], ch[keep]
            # spike
            n = len(cells); sp = rng.choice(n, max(1, int(.05 * n)), replace=False); tgt = rng.choice(auto, len(sp)); Ms = Mr.copy()
            for i, c in zip(sp, tgt): j = ch == c; Ms[i, j] = Ms[i, j] + rng.binomial(np.round(Ms[i, j]).astype(int), 0.5)
            depth = pd.Series(Mr.sum(1), index=cells)
            for M_, store, tag in [(Mn, parts_null, "null"), (Mr, parts_base, "base"), (Ms, parts_sp, "spike")]:
                m = run_model(M_, ch, cells, ct, cov, new); m["library"] = lib; m["depth"] = m.ID.map(depth)
                if tag == "spike": m = m.merge(pd.DataFrame({"ID": [cells[i] for i in sp], "chrom_name": tgt, "spiked": True}), on=["ID", "chrom_name"], how="left"); m["spiked"] = m.spiked.fillna(False)
                store.append(m)
            print(name, "NEW" if new else "LOCKED", lib, flush=True)
        Nn, Bb, Sp = (pd.concat(x, ignore_index=True) for x in (parts_null, parts_base, parts_sp))
        if new:
            for t in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12]:
                r = Nn[(Nn.chrom_name != "chrX") & (Nn.gamma > 1) & (Nn.padj < t)].groupby(["library", "ID"]).size().shape[0] / Nn[["library", "ID"]].drop_duplicates().shape[0]
                if r <= .003: thr = t; break
        nullrate = 100 * Nn[(Nn.chrom_name != "chrX") & (Nn.gamma > 1) & (Nn.padj < thr)].groupby(["library", "ID"]).size().shape[0] / Nn[["library", "ID"]].drop_duplicates().shape[0]
        pre = Bb[(Bb.gamma > 1) & (Bb.padj < thr)][["library", "ID", "chrom_name"]].assign(pre=True)
        S_ = Sp[Sp.spiked].merge(pre, on=["library", "ID", "chrom_name"], how="left"); S_ = S_[S_.pre.isna()]
        S_["hit"] = (S_.gamma > 1) & (S_.padj < thr)
        rows.append(dict(dataset=name, callset="NEW" if new else "LOCKED", threshold=thr, null_gain_nuclei_pct=nullrate, spiked=len(S_), sensitivity_pct=100 * S_.hit.mean(),
                         median_depth=S_.depth.median()))
        for lab, lo, hi in [("<10k", 0, 1e4), ("10-20k", 1e4, 2e4), ("20-40k", 2e4, 4e4), ("40-100k", 4e4, 1e5), (">100k", 1e5, 1e12)]:
            x = S_[(S_.depth >= lo) & (S_.depth < hi)]
            if len(x) >= 10: rows_d.append(dict(dataset=name, callset="NEW" if new else "LOCKED", depth=lab, n=len(x), sensitivity_pct=100 * x.hit.mean()))
        pd.DataFrame(rows).round(3).to_csv(f"{O}/sensitivity_gain.csv", index=False); pd.DataFrame(rows_d).round(2).to_csv(f"{O}/sensitivity_gain_by_depth.csv", index=False)
pd.set_option("display.width", 200); print(pd.DataFrame(rows).round(2).to_string(index=False)); print(pd.DataFrame(rows_d).pivot_table(index=["dataset", "depth"], columns="callset", values=["sensitivity_pct", "n"]).round(1).to_string())
