"""Human DEFND-seq view for the final human explorer (2026-11-12), imported by build_html_final.py.
data(): tables from kidney_atlas_99/human_defnd (2 donors) in the explorer's {cols, rows} format, keys 'defnd_*'.
patch(template): adds a Dataset dropdown (kidney atlas vs human DEFND-seq) and the DEFND-seq tabs, kept separate from the atlas tabs."""
import pandas as pd, numpy as np, warnings
warnings.simplefilter('ignore', FutureWarning)
H = "/mnt/h/scratch/kidney_atlas_99/human_defnd"; SENS = "/mnt/h/scratch/RAID25/chasm/defnd_fix/sensitivity/sensitivity.csv"
LIB = {"HK2794-KYC-LN-01": "HK2794 (male, 72 y)", "HK3041-KYC-LN-01": "HK3041 (female, 67 y)"}

def T(df):
    df = df.replace({np.nan: None})
    return {"cols": list(df.columns), "rows": [[(round(v, 4) if isinstance(v, float) else v) for v in r] for r in df.itertuples(index=False)]}

def data():
    cd = pd.read_csv(f"{H}/chasm_chromosome_dispersion/summary_DEFND.csv"); wv = pd.read_csv(f"{H}/results/summary.csv")
    fc = pd.read_csv(f"{H}/bin_qc/fix_calls_C.csv.gz"); fs = pd.read_csv(f"{H}/bin_qc/fix_scores.csv").set_index("method")
    nuc = dict(zip(cd.library, cd.nuclei)); ins = dict(zip(wv.library, wv.median_insertions))
    S = []
    for lib in LIB:
        r = cd[cd.library == lib].iloc[0]; w = wv[wv.library == lib].iloc[0]; c = fc[fc.library == lib]
        S += [dict(callset="corr", library=LIB[lib], nuclei=nuc[lib], median_insertions=ins[lib], pct_loss=100 * c.ID.nunique() / nuc[lib], pct_gain=None,
                   pct_null=None, rna_loss=c.rna.median() if len(c) else None, n_loss_calls=len(c)),
              dict(callset="cd", library=LIB[lib], nuclei=nuc[lib], median_insertions=ins[lib], pct_loss=r.pct_nuclei_loss, pct_gain=r.pct_nuclei_gain,
                   pct_null=r.pct_nuclei_any_null, rna_loss=r.rna_loss, n_loss_calls=r.n_rna_loss),
              dict(callset="svd", library=LIB[lib], nuclei=nuc[lib], median_insertions=ins[lib], pct_loss=w.pct_nuclei_loss, pct_gain=w.pct_nuclei_gain,
                   pct_null=w.pct_nuclei_any_null, rna_loss=None, n_loss_calls=None)]
    tot = sum(nuc[l] for l in LIB)
    S.append(dict(callset="corr", library="both donors", nuclei=tot, median_insertions=None, pct_loss=fs.loc["C", "pct_nuclei_loss"], pct_gain=None,
                  pct_null=fs.loc["C", "pct_nuclei_loss_null"], rna_loss=fs.loc["C", "loss_rna"], n_loss_calls=int(fs.loc["C", "losses"])))
    bc = pd.read_csv(f"{H}/chasm_chromosome_dispersion/by_chrom_DEFND.csv")
    ch = [pd.DataFrame({"callset": "cd", "chrom": bc.chrom_name, "loss": bc.loss, "gain": bc.gain, "rna_loss": bc.rna_loss})]
    g = fc.groupby("chrom_name").agg(loss=("ID", "size"), rna_loss=("rna", "median")).reset_index()
    ch.append(pd.DataFrame({"callset": "corr", "chrom": g.chrom_name, "loss": g.loss, "gain": None, "rna_loss": g.rna_loss}))
    wc = pd.read_csv(f"{H}/results/whole_calls_by_chrom.csv").groupby("chrom_name")[["loss", "gain"]].sum().reset_index()
    ch.append(pd.DataFrame({"callset": "svd", "chrom": wc.chrom_name, "loss": wc.loss, "gain": wc.gain, "rna_loss": None}))
    CH = pd.concat(ch); CH["o"] = CH.chrom.str.replace("chr", "").replace({"X": "23", "Y": "24"}).astype(int); CH = CH.sort_values(["callset", "o"]).drop(columns="o")
    ct = [pd.read_csv(f"{H}/chasm_chromosome_dispersion/by_celltype_DEFND.csv").assign(callset="cd")[["callset", "celltype", "nuclei", "loss", "gain"]]]
    f = pd.read_csv(f"{H}/bin_qc/fix_celltype.csv").query("method == 'C'"); ct.append(pd.DataFrame({"callset": "corr", "celltype": f.celltype, "nuclei": f.nuclei, "loss": f.loss_pct, "gain": None}))
    r = pd.read_csv(f"{H}/results/rate_by_celltype.csv"); r["nl"] = r.loss * r.nuclei; r["ng"] = r.gain * r.nuclei
    r = r.groupby("celltype").agg(nuclei=("nuclei", "sum"), nl=("nl", "sum"), ng=("ng", "sum")).reset_index()
    ct.append(pd.DataFrame({"callset": "svd", "celltype": r.celltype, "nuclei": r.nuclei, "loss": r.nl / r.nuclei, "gain": r.ng / r.nuclei}))
    CT = pd.concat(ct)
    rs = pd.read_csv(f"{H}/chasm_chromosome_dispersion/rna_support_by_chrom.csv")[["chrom", "gc", "state", "n", "median_log2", "padj", "atlas_median"]]
    rs = rs.assign(o=rs.chrom.str.replace("chr", "").replace({"X": "23", "Y": "24"}).astype(int)).sort_values(["o", "state"], ascending=[True, False]).drop(columns="o")
    fsc = pd.read_csv(f"{H}/bin_qc/fix_scores.csv")[["method", "padj_threshold", "pct_nuclei_loss", "pct_nuclei_loss_null", "losses", "loss_rna", "loss_rna_lowGC",
                                                     "loss_rna_flagged", "chroms_tested", "chroms_supported", "nocall_cn_sd"]]
    fsc["method"] = fsc.method.map({"M0": "none (chromosome dispersion, losses only)", "A": "depletion covariate (TSS fraction, FRiP)",
                                    "B": "LOCO technical factors (k = 10)", "C": "both (final)"})
    cov = pd.read_csv(f"{H}/coverage/sexchrom_coverage_all_summary.csv").replace({"assay": {"atac": "atlas snATAC", "multi": "atlas multiome"}, "depth": {"thin10000": "10,000 insertions", "thin4000": "4,000 insertions"}})
    cov.columns = ["assay", "sex", "depth", "libraries", "autosomes %", "chrX %", "chrX min", "chrX max", "chrY %", "chrY min", "chrY max", "chrY insertions per 10k"]
    var = pd.read_csv(f"{H}/variance/chrom_spread_by_chrom.csv"); var["ratio_vs_multiome"] = var["DEFND-seq"] / var["Multiome"]
    sens = pd.read_csv(SENS); sens = sens[sens.dataset.str.startswith("human")].replace({"LOCKED": "chromosome dispersion", "NEW": "depletion-corrected (final)"})
    loy_ct = pd.read_csv(f"{H}/loy/loy_by_celltype.csv"); loy_rna = pd.read_csv(f"{H}/loy/rna_by_call.csv")
    loy_ss = pd.read_csv(f"{H}/loy/loy_sens_spec.csv"); loy_sum = pd.read_csv(f"{H}/loy/loy_summary.csv", index_col=0).reset_index()
    loy_sum.columns = ["metric", "value"]
    return {"defnd_summary": T(pd.DataFrame(S)), "defnd_chrom": T(CH), "defnd_ct": T(CT), "defnd_rna_chrom": T(rs), "defnd_fix": T(fsc),
            "defnd_cov": T(cov), "defnd_var": T(var), "defnd_sens": T(sens), "defnd_loy_ct": T(loy_ct), "defnd_loy_rna": T(loy_rna),
            "defnd_loy_ss": T(loy_ss), "defnd_loy_sum": T(loy_sum)}

JS = r"""
// ---------------- Human DEFND-seq (separate dataset; 2026-11-12)
const DTABS = [["dprev", "Prevalence"], ["dcov", "Coverage & variability"], ["drna", "RNA dosage"], ["dloy", "Loss of Y"], ["dnotes", "Methods"]];
const DCS = [["corr", "Depletion-corrected CHASM chromosome dispersion, losses only (final)"], ["cd", "CHASM chromosome dispersion (uncorrected)"], ["svd", "CHASM wavelet SVD (whole + sub-chromosomal)"]];
const dT = k => D[k] ? tbl(D[k]) : [];
const LOSS = "#2a6f97", GAIN = "#b5473a";
function kpis(items) { return el("div", { class: "kpis" }, ...items.map(([v, l]) => el("div", { class: "kpi" }, el("b", {}, String(v)), el("span", {}, l)))); }
function dBanner(m) { m.append(card("Human DEFND-seq — 2 donors, analysed separately from the kidney atlas",
  "Kidney cortex from two donors (HK2794, male, 72 y, 1,638 nuclei; HK3041, female, 67 y, 6,249 nuclei), single-nucleus DEFND-seq (DNA + RNA). Cell types were annotated in this dataset only (labels differ from the atlas; PT-injured = injured proximal tubule). None of these nuclei are part of the 202-library atlas; use the Dataset menu to switch.")); }
function tDPrev(m) { dBanner(m);
  const c = card("Somatic CNA prevalence", "Call set: the final human DEFND-seq calls are the depletion-corrected losses (per-nucleus TSS fraction / FRiP covariate + leave-one-chromosome-out technical factors; threshold set so that ≤ 0.3% of null nuclei carry a loss). The uncorrected chromosome dispersion and wavelet SVD calls are shown for comparison; their gain calls and GC-rich-chromosome losses have little RNA support in DEFND-seq.");
  c.append(el("div", { class: "controls" }, sel("Call set ", DCS, state.dcs, v => { state.dcs = v; render(); }))); m.append(c);
  const S = dT("defnd_summary").filter(r => r.callset === state.dcs);
  c.append(kpis(S.map(r => [fmt(r.pct_loss) + "%", `${r.library}: nuclei with a loss`])));
  table(c, [{ k: "library", h: "Donor" }, { k: "nuclei", h: "Nuclei" }, { k: "median_insertions", h: "Median insertions", f: v => v == null ? "–" : Math.round(v).toLocaleString() },
    { k: "pct_loss", h: "% with loss", f: v => fmt(v) }, { k: "pct_gain", h: "% with gain", f: v => fmt(v) }, { k: "pct_null", h: "% any call, shuffled-bin null", f: v => fmt(v, 3) },
    { k: "rna_loss", h: "cis RNA log2 O/E of losses", f: v => fmt(v) }], S);
  const c2 = card("Calls by chromosome", "Number of nucleus × chromosome calls (both donors). Bar tip: median cis-chromosome RNA log2 observed/expected of the called losses where measured (a one-copy loss predicts −1)."); m.append(c2);
  const CH = dT("defnd_chrom").filter(r => r.callset === state.dcs);
  hbars(c2, CH.map(r => ({ label: r.chrom + " loss", v: -(r.loss || 0), col: LOSS, sig: true, tip: `${r.chrom}: ${r.loss} losses${r.rna_loss == null ? "" : ", RNA " + fmt(r.rna_loss)}` }))
    .concat(state.dcs === "corr" ? [] : CH.map(r => ({ label: r.chrom + " gain", v: r.gain || 0, col: GAIN, sig: true, tip: `${r.chrom}: ${r.gain} gains` }))), { lm: 90, xl: "calls (losses left, gains right)", nostar: true });
  const c3 = card("Calls by cell type", "% of nuclei of each cell type with ≥ 1 autosomal loss (blue) or gain (red); cell types annotated in the DEFND-seq data."); m.append(c3);
  const CT = dT("defnd_ct").filter(r => r.callset === state.dcs).sort((a, b) => b.loss - a.loss);
  hbars(c3, CT.map(r => ({ label: `${r.celltype} (${r.nuclei})`, v: r.loss, col: LOSS, sig: true, tip: `${r.celltype}: loss ${fmt(r.loss)}%` + (r.gain == null ? "" : `, gain ${fmt(r.gain)}%`) })), { lm: 140, xl: "% of nuclei with a loss", nostar: true });
  if (state.dcs !== "corr") hbars(c3, CT.map(r => ({ label: `${r.celltype} (${r.nuclei})`, v: r.gain || 0, col: GAIN, sig: true })), { lm: 140, xl: "% of nuclei with a gain", nostar: true });
}
function tDCov(m) { dBanner(m);
  const c = card("Bin coverage: DEFND-seq vs atlas libraries", "% of 1 Mb bins with ≥ 1 insertion per nucleus, at the observed depth and after thinning every nucleus to 10,000 (or 4,000) insertions. chrY = male-specific chrY bins (XY nuclei). DEFND-seq samples chrX and chrY more completely than multiome or snATAC at equal depth."); m.append(c);
  table(c, Object.keys(dT("defnd_cov")[0] || {}).map(k => ({ k, h: k, f: v => typeof v === "number" ? (k === "libraries" ? v : fmt(v, 1)) : (v ?? "–") })), dT("defnd_cov"));
  const c2 = card("Chromosome-level variability", "SD of copy-number estimates in no-call nuclei per chromosome (median over libraries). Overall spread is similar to multiome but shifts toward GC-rich chromosomes (16, 17, 19, 22) in DEFND-seq; bars = DEFND-seq / multiome ratio."); m.append(c2);
  hbars(c2, dT("defnd_var").map(r => ({ label: r.chrom_name, v: r.ratio_vs_multiome - 1, col: r.ratio_vs_multiome > 1 ? GAIN : LOSS, sig: true, tip: `${r.chrom_name}: DEFND ${fmt(r["DEFND-seq"])}, multiome ${fmt(r.Multiome)}, snATAC ${fmt(r.snATAC)}; ratio ${fmt(r.ratio_vs_multiome)}` })), { lm: 70, xl: "DEFND-seq / multiome SD − 1", nostar: true });
  const c3 = card("One-copy loss sensitivity (spike-in)", "5% of nuclei per library had one random autosome thinned to 50% of its GC-corrected counts; sensitivity = % of spiked nucleus × chromosome pairs called as a loss."); m.append(c3);
  table(c3, [{ k: "dataset", h: "Dataset" }, { k: "callset", h: "Call set" }, { k: "sensitivity_pct", h: "Sensitivity %", f: v => fmt(v, 1) }, { k: "null_loss_nuclei_pct", h: "Null loss nuclei %", f: v => fmt(v, 3) }, { k: "median_depth", h: "Median insertions", f: v => Math.round(v).toLocaleString() }], dT("defnd_sens"));
}
function tDRna(m) { dBanner(m);
  const c = card("RNA support for the depletion correction", "Each correction step: % of nuclei with a loss (real vs shuffled-bin null) and the cis RNA log2 O/E of the called losses (all, low-GC chromosomes, and losses on flagged GC-rich chromosomes). The final calls (both corrections) give a near one-copy decrease, including on GC-rich chromosomes."); m.append(c);
  table(c, [{ k: "method", h: "Correction" }, { k: "pct_nuclei_loss", h: "% nuclei loss", f: v => fmt(v) }, { k: "pct_nuclei_loss_null", h: "% null", f: v => fmt(v, 3) }, { k: "losses", h: "Losses" },
    { k: "loss_rna", h: "RNA all", f: v => fmt(v) }, { k: "loss_rna_lowGC", h: "RNA low-GC", f: v => fmt(v) }, { k: "loss_rna_flagged", h: "RNA GC-rich", f: v => fmt(v) }, { k: "chroms_supported", h: "Chromosomes supported" }], dT("defnd_fix"));
  const c2 = card("Uncorrected chromosome dispersion calls: cis RNA by chromosome", "Median cis-chromosome RNA log2 O/E of nuclei with a call vs neutral nuclei (blue = loss, red = gain); the atlas multiome median for the same chromosome is in the tip. GC-rich chromosomes have weak support before correction."); m.append(c2);
  hbars(c2, dT("defnd_rna_chrom").filter(r => r.n > 0).map(r => ({ label: `${r.chrom} ${r.state} (${r.n})`, v: r.median_log2, col: r.state === "loss" ? LOSS : GAIN, sig: r.padj != null && r.padj < 0.05, tip: `${r.chrom} ${r.state}: n ${r.n}, median ${fmt(r.median_log2)}, padj ${fmt(r.padj, 3)}; GC ${fmt(r.gc, 3)}; atlas median ${fmt(r.atlas_median)}` })), { lm: 120, xl: "cis RNA log2 O/E (* padj < 0.05)" });
}
function tDLoy(m) { dBanner(m);
  const sm = Object.fromEntries(dT("defnd_loy_sum").map(r => [r.metric, r.value]));
  const c = card("Loss of Y in the male donor (HK2794)", "Depth-aware LOY model (atlas method adapted to DEFND-seq insertions). Every male DEFND-seq nucleus is testable; LOY nuclei lose chrY gene expression in the same nucleus."); m.append(c);
  c.append(kpis([[Math.round(sm.nuclei).toLocaleString(), "male nuclei (all testable)"], [fmt(sm.pct_LOY_called) + "%", "LOY called"], [fmt(sm.pct_indeterminate) + "%", "indeterminate"], [fmt(sm.median_expected_chrY, 0), "median expected chrY insertions per nucleus"]]));
  table(c, [{ k: "call", h: "Call" }, { k: "n", h: "Nuclei" }, { k: "chrY_umi", h: "chrY UMIs" }, { k: "expected", h: "Expected", f: v => fmt(v, 1) }, { k: "pct_zero", h: "% zero chrY UMIs", f: v => fmt(v, 1) }, { k: "pooled_log2", h: "Pooled log2 O/E", f: v => fmt(v) }], dT("defnd_loy_rna"));
  const c2 = card("LOY by cell type", "Called LOY as % of male nuclei per cell type, cell types with ≥ 20 nuclei (number in brackets)."); m.append(c2);
  hbars(c2, dT("defnd_loy_ct").filter(r => r.nuclei >= 20).sort((a, b) => b.loy_called - a.loy_called).map(r => ({ label: `${r.celltype} (${r.nuclei})`, v: r.loy_called, col: LOSS, sig: true })), { lm: 140, xl: "% LOY", nostar: true });
  const c3 = card("LOY sensitivity and specificity by assay", "Simulation with each dataset's fitted per-nucleus expected chrY count, background and dispersion."); m.append(c3);
  table(c3, Object.keys(dT("defnd_loy_ss")[0] || {}).map(k => ({ k, h: k, f: v => typeof v === "number" ? fmt(v, 2) : v })), dT("defnd_loy_ss"));
}
function tDNotes(m) { dBanner(m); m.append(card("Methods (human DEFND-seq)", `<p>DEFND-seq libraries were processed with Cell Ranger ARC (GRCh38) and annotated with the same Seurat workflow as the rat data. Tn5 insertions were counted in 1 Mb bins and GC-corrected per nucleus. <b>CHASM chromosome dispersion</b>: the locked rat model (adjusted P &lt; 0.001). <b>Depletion-corrected (final)</b>: chromosome counts adjusted for each nucleus's TSS fraction and FRiP within library and chromosome, leave-one-chromosome-out technical factors (k = 10) removed, losses only, threshold = largest cut at which ≤ 0.3% of matched-null nuclei carry a loss. <b>CHASM wavelet SVD</b>: the atlas wavelet rule applied to these libraries. Loss of Y: depth-aware mixture model with posterior ≥ 0.9.</p>`)); }
"""

def patch(t):
    old = '<label style="display:none">Chaotic / partial nuclei'
    assert old in t
    t = t.replace(old, '<label style="font-size:12px;color:var(--ink2)">Dataset <select id="dataset"><option value="atlas">Kidney atlas (202 libraries: multiome + snATAC)</option>'
                       '<option value="defnd">Human DEFND-seq (2 donors, 7,887 nuclei)</option></select></label>' + old)
    h0 = 'if (it.sig) { const s2 = S("text"'
    assert h0 in t; t = t.replace(h0, 'if (it.sig && !opts.nostar) { const s2 = S("text"')
    t = t.replace('<span class="pill">kidney_atlas_202</span>', '<span class="pill" id="dspill">kidney_atlas_202</span>')
    t = t.replace('const state = { chaos: "include",', 'const state = { dataset: "atlas", dcs: "corr", chaos: "include",', 1)
    n0 = 'function nav() { $("#tabs").replaceChildren(...TABS.map('
    assert n0 in t; t = t.replace(n0, 'function nav() { $("#tabs").replaceChildren(...(state.dataset === "defnd" ? DTABS : TABS).map(')
    r0 = 'notes: tNotes })[state.tab](m);'
    assert r0 in t; t = t.replace(r0, 'notes: tNotes, dprev: tDPrev, dcov: tDCov, drna: tDRna, dloy: tDLoy, dnotes: tDNotes })[state.tab](m); $(".sub").style.display = state.dataset === "defnd" ? "none" : ""; $("#dspill").textContent = state.dataset === "defnd" ? "human DEFND-seq" : "kidney_atlas_202";')
    l0 = '$("#chaos").addEventListener("change"'
    assert l0 in t; t = t.replace(l0, '$("#dataset").addEventListener("change", e => { state.dataset = e.target.value; state.tab = state.dataset === "defnd" ? "dprev" : "prev"; render(); });\n' + l0)
    s0 = "// ---------------- tabs"
    assert s0 in t; t = t.replace(s0, JS + "\n" + s0, 1)
    return t
