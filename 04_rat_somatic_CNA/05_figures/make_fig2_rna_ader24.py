"""Figure 2 RNA dosage panel, ADER24 (DEFND-seq) only, to match the Results text (2026-11-09). Same plotting code as
make_cna_review_figs.fig_dosage_chrom with scope "ADER24" (chr10/12 shown: their calls carry no RNA support, the reason they are excluded).
Output: figE_per_chrom_rna_dosage_shift_ADER24.svg/png"""
import make_cna_review_figs as m
import pandas as pd
orig = pd.read_csv
def rc(path, *a, **k):
    d = orig(path, *a, **k)
    if path.endswith("ws_rna_validation.csv"): d = d.assign(scope=d.scope.replace({"joint": "_joint", "ADER24": "joint"}))
    return d
m.pd.read_csv = rc
save0 = m.save; m.save = lambda fig, name: save0(fig, name + "_ADER24")
_text = m.plt.Figure.text
def text(self, x, y, s, *a, **k): return _text(self, x, y, s.replace("ADER24+RAID25 joint", "ADER24 (DEFND-seq)"), *a, **k)
m.plt.Figure.text = text
m.fig_dosage_chrom()
