"""Supplemental figures with standardized text size (2026-11-12, v2).
Each panel is rescaled (SCALE) so tick labels print at ~7 pt and titles ~8 pt. Panels too wide for the page at that scale are split at whitespace columns; analysis footnotes
at the bottom of cna_review / fig4G panels are trimmed. Panels are packed into rows and rows into pages; extra pages are
labelled '(continued)'. Output: figs_v2/FigS{n}_p{k}.png and a manifest used by build_supplement_docx.py."""
import os, json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image; Image.MAX_IMAGE_PIXELS = None
from matplotlib import font_manager as fm
for f in ("arial.ttf", "arialbd.ttf"): fm.fontManager.addfont(f"/mnt/c/Windows/Fonts/{f}")
D = os.path.dirname(os.path.abspath(__file__)); N = f"{D}/panels"; K = f"{D}/kit"; OUT = f"{D}/figs_v2"; os.makedirs(OUT, exist_ok=True)
R = "/mnt/h/scratch/RAID25"; P = f"{R}/manuscript/supplement/panels"; CR = f"{R}/figures/cna_review"; LR = f"{R}/figures/figure4_longread"
DPI, PAGE_W, PAGE_H, GAP, LBL = 300, 7.0, 8.6, 0.15, 0.28
# Scale per source, chosen so tick labels are ~7 pt at 300 dpi. matplotlib panels saved at 300 dpi keep their native size when
# drawn with an 8-pt base font; other sources were measured from tick-label line heights (22 px = 7 pt at 300 dpi).
SCALE = {"fig4G": 0.75,                                  # font.size 10 (09_switch_vs_injured_pt.py)
         "human": 0.95,                                  # font.size 9, ticks 7.5 (make_human_supp_panels.py / make_defnd_and_clean_panels.py)
         "rat_dclk1_dotplot": 22 / 36, "din1_motif_accessibility": 22 / 25,          # ggplot exports
         "IRIsnRNA": 22 / 13, "sciSeq": 22 / 12, "UUOd14": 22 / 26, "DNRx": 22 / 13}  # KIT web images
def scale_for(path):
    b = os.path.basename(path)
    for k, v in SCALE.items():
        if k in b: return v
    return 1.0
FOOT = {"figN", "figH", "figJ", "figL", "figG", "fig4G"}

def blank_runs(mask, minlen):
    runs, s = [], None
    for i, b in enumerate(list(mask) + [False]):
        if b and s is None: s = i
        if not b and s is not None:
            if i - s >= minlen: runs.append((s, i))
            s = None
    return runs

def trim(im):
    a = np.array(im.convert("L")) < 235
    rows, cols = np.where(a.any(1))[0], np.where(a.any(0))[0]
    return im.crop((max(cols[0] - 8, 0), max(rows[0] - 8, 0), min(cols[-1] + 9, im.width), min(rows[-1] + 9, im.height)))

def drop_footnote(im):
    a = np.array(im.convert("L")) < 235; br = blank_runs(~a.any(1), 12)
    if br:
        s, e = br[-1]
        if e < im.height and im.height - e < 0.12 * im.height: return trim(im.crop((0, 0, im.width, s)))
    return im

def split_cols(im, k):
    """Split at the full-height blank column runs closest to i*W/k."""
    a = np.array(im.convert("L")) < 235; br = blank_runs(~a.any(0), 10)
    br = [(s, e) for s, e in br if s > 0 and e < im.width]
    if not br: return [im]
    cuts = []
    for i in range(1, k):
        t = i * im.width / k; win = [r for r in br if abs((r[0] + r[1]) / 2 - t) < 0.2 * im.width / k * k / 2] or br
        s0, e0 = max(win, key=lambda r: r[1] - r[0]); cuts.append((s0 + e0) // 2)
    cuts = sorted(set(cuts))
    xs = [0] + cuts + [im.width]
    return [trim(im.crop((xs[i], 0, xs[i + 1], im.height))) for i in range(len(xs) - 1)]

def prep(label, path):
    im = trim(Image.open(path).convert("RGB")); name = os.path.basename(path).split("_")[0]
    if name in FOOT: im = drop_footnote(im)
    s = scale_for(path)                                  # px scale so tick labels land at ~7 pt (titles ~8 pt) at 300 dpi
    w_in = im.width * s / DPI
    parts = [im]
    if w_in > PAGE_W / 0.88:
        parts = split_cols(im, int(np.ceil(w_in / PAGE_W)))
    out = []
    for j, p in enumerate(parts):
        w, hh = p.width * s / DPI, p.height * s / DPI
        if w > PAGE_W: f = PAGE_W / w; w, hh = w * f, hh * f   # last resort: shrink to page width
        out.append({"label": label if j == 0 else "", "img": p, "w": w, "h": hh, "eff_pt": 7 * (w / (p.width * s / DPI))})
    return out

S = {
 1: [("A", f"{N}/S1A_ital_volcano.png"), ("B", f"{N}/S1B_ital_gsea.png")],
 2: [("A", f"{P}/rat_dclk1_dotplot.png"), ("B", f"{LR}/fig4G_Dclk1_expression_vs_kinase_share.png")],
 4: [("A", f"{N}/S4A_rat_chrY_rna_by_call.png"), ("B", f"{N}/S4B_rat_chrY_rna_vs_dna.png")],
 5: [("", f"{N}/S5_rat_loy_by_celltype.png")],
 6: [("", f"{CR}/figN_adenine_fibroblast_composition.png")],
 7: [("A", f"{CR}/figH_adenine_overall_landscape.png"), ("B", f"{CR}/figJ_adenine_by_celltype.png"),
     ("C", f"{CR}/figL_adenine_vs_depth.png"), ("D", f"{CR}/figG_covariate_forest.png")],
 8: [("A", f"{N}/S8A_rat_variance_vs_gc.png"), ("B", f"{N}/S8B_rat_excess_sd_by_library.png")],
 9: [("", f"{N}/S9_human_subchrom_rna.png")],
 10: [("", f"{P}/human_loy_by_celltype.png")],
 11: [("A", f"{P}/human_cov_chrX.png"), ("B", f"{P}/human_cov_chrY.png"), ("C", f"{P}/human_defnd_correction.png"), ("D", f"{P}/human_defnd_celltype.png")],
 12: [("", f"{P}/din1_motif_accessibility.png")],
 13: [("A", f"{K}/crop_Datasets_IRIsnRNA_DGE_Images_Dclk1.png"), ("B", f"{K}/crop_Datasets_IRIsnRNA_DGE_Images_Dcdc2a.png"),
      ("C", f"{K}/crop_Datasets_sciSeq_Kidney_Images_Dclk1.png"), ("D", f"{K}/crop_Datasets_sciSeq_Kidney_Images_Dcdc2a.png"),
      ("E", f"{K}/crop_Datasets_UUOd14_Dotplot_Images_Dclk1.png"), ("F", f"{K}/crop_Datasets_UUOd14_Dotplot_Images_Dcdc2a.png"),
      ("G", f"{K}/crop_Datasets_DNRx_all_genes_Dclk1.png"), ("H", f"{K}/crop_Datasets_DNRx_all_genes_Dcdc2a.png")],
}
manifest = {}
for n, panels in S.items():
    items = [it for l, p in panels for it in prep(l, p)]
    rows, cur, cw = [], [], 0
    for it in items:                                     # greedy row packing in panel order
        need = it["w"] + (LBL if it["label"] else 0.05) + (GAP if cur else 0)
        if cur and cw + need > PAGE_W + LBL: rows.append(cur); cur, cw = [], 0; need -= GAP
        cur.append(it); cw += need
    rows.append(cur)
    pages, pg, ph = [], [], 0
    for r in rows:
        rh = max(i["h"] for i in r) + (0.2 if any(i["label"] for i in r) else 0) + GAP
        if pg and ph + rh > PAGE_H: pages.append(pg); pg, ph = [], 0
        pg.append((r, rh)); ph += rh
    pages.append(pg)
    files = []
    for k, pg in enumerate(pages, 1):
        H = sum(rh for _, rh in pg) + (0.3 if k > 1 else 0.05); W = PAGE_W + LBL + 0.1
        fig = plt.figure(figsize=(W, H)); y = H - (0.3 if k > 1 else 0.05)
        if k > 1: fig.text(0.01, 1 - 0.05 / H, f"Supplemental Figure {n} (continued)", fontsize=9, fontweight="bold", va="top")
        for r, rh in pg:
            top = y; x = 0.0
            for it in r:
                lab = 0.2 if it["label"] else 0
                if it["label"]: fig.text((x + 0.02) / W, (top - 0.02) / H, it["label"], fontsize=12, fontweight="bold", va="top")
                x += LBL if it["label"] else 0.05
                ax = fig.add_axes([x / W, (top - lab - it["h"]) / H, it["w"] / W, it["h"] / H]); ax.imshow(it["img"], interpolation="lanczos"); ax.axis("off")
                x += it["w"] + GAP
            y -= rh
        f = f"{OUT}/FigS{n}_p{k}.png"; fig.savefig(f, dpi=DPI); plt.close(fig); files.append(f)
    manifest[n] = files
    print(f"FigS{n}: {len(pages)} page(s); tick-label pt per panel:", [round(i["eff_pt"], 1) for i in items])
json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)

# Supplemental Fig. 3 placeholder (rat DCLK1 immunostaining images not yet supplied)
fig = plt.figure(figsize=(PAGE_W, 2.5))
fig.text(0.5, 0.5, "Supplemental Fig. 3: PLACEHOLDER\nRat DCLK1 immunostaining (adenine-fed and control kidney)\nimages to be supplied",
         ha="center", va="center", fontsize=11, color="#b91c1c")
fig.savefig(f"{OUT}/FigS3_p1.png", dpi=DPI); plt.close(fig)
manifest[3] = [f"{OUT}/FigS3_p1.png"]; json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)
