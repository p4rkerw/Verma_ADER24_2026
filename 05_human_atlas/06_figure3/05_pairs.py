"""Paired DCLK1 / IgG isotype images for the user's boxes (co-registered fields from 04_register_boxes.py; identical field, size, orientation).
Output boxes/pair_<box>.png (DCLK1 | IgG, 100 um scale bar) and boxes/pairs_all.png."""
import csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = list(csv.DictReader(open("boxes/registration.csv"))); NAME = {"KYCM": "Sample 1", "TN": "Sample 2", "KYC": "Sample 3 (IgG not clean)"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8})
def draw(ax, img, um, title):
    ax.imshow(img); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=8); n = img.shape[1]; L = 100 / um * n
    ax.plot([n * 0.95 - L, n * 0.95], [n * 0.95, n * 0.95], color="white", lw=2.5)
for r in R:
    b = r["box"]; um = float(r["size_um"]); s = NAME[b.split("_")[0]]
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.3))
    for a_, k in zip(ax, ["DCLK1", "IgG"]): draw(a_, plt.imread(f"boxes/{b}_{k}.jpg"), um, f"{s}: {'DCLK1' if k == 'DCLK1' else 'IgG isotype'}")
    fig.text(0.5, 0.02, f"{um:.0f} µm field, co-registered serial sections; scale bar 100 µm", ha="center", fontsize=7, color="#555"); fig.savefig(f"boxes/pair_{b}.png", dpi=250, bbox_inches="tight"); plt.close(fig)
fig, ax = plt.subplots(len(R), 2, figsize=(5.2, 2.6 * len(R)))
for i, r in enumerate(R):
    b = r["box"]; um = float(r["size_um"]); s = NAME[b.split("_")[0]]
    for j, k in enumerate(["DCLK1", "IgG"]): draw(ax[i, j], plt.imread(f"boxes/{b}_{k}.jpg"), um, f"{s} · {'DCLK1' if k == 'DCLK1' else 'IgG isotype'} ({um:.0f} µm)")
fig.tight_layout(); fig.savefig("boxes/pairs_all.png", dpi=200); print("saved", len(R), "pairs")
