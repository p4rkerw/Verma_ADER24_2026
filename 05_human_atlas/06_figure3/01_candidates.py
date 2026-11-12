"""Candidate DCLK1 IHC tiles (2026-11-06). Per DCLK1 slide (not the IgG controls): Ruifrok-Johnston H-DAB unmixing on the 16x level (3.7 um/px),
300 um grid tiles inside tissue, excluding marker ink (very dark, unsaturated pixels) and blank; score = mean DAB OD; top 16 per slide, cut at
level 0 (0.23 um/px, 300 um -> 1300 px, saved at 650 px) for review. Also matching-size tiles from each IgG slide (high-tissue tiles)."""
import glob, os, numpy as np, tifffile, zarr, cv2, warnings, logging
logging.getLogger("tifffile").setLevel(logging.ERROR); warnings.filterwarnings("ignore")
from skimage.color import rgb2hed
D = "/mnt/h/scratch/WilsonLab Human kidney DCLK1/WilsonLab Human kidney DCLK1"; PX = 0.2297952524300848; T_UM = 300
IGG = {"SH24-35107 KYCM-2", "SH24-36521 TN-4", "SH24-37937 KYC-2"}; os.makedirs("cand2", exist_ok=True); rows = []
for f in sorted(glob.glob(f"{D}/*.ndpi")):
    name = os.path.basename(f)[:-5]; s = tifffile.TiffFile(f).series[0]; L = len(s.levels) - 1; ds = s.levels[0].shape[1] / s.levels[L].shape[1]
    im = np.asarray(zarr.open(tifffile.imread(f, aszarr=True, level=L), mode="r"))[..., :3]; hed = rgb2hed(im); dab = hed[..., 2]
    tissue = (im.min(2) < 195) & (hed[..., 0] > 0.02); ink = (im.max(2) < 70)   # bg min-RGB ~216, H ~0.010; tissue H 0.03-0.05
    t = int(round(T_UM / (PX * ds))); H, W = dab.shape; cands = []
    for y in range(0, H - t, t // 2):
        for x in range(0, W - t, t // 2):
            if tissue[y:y + t, x:x + t].mean() < 0.85 or ink[max(0, y - t // 2):y + t + t // 2, max(0, x - t // 2):x + t + t // 2].mean() > 0.005: continue   # marker ink, not single dark pixels
            cands.append((dab[y:y + t, x:x + t].mean(), y, x))
    cands.sort(reverse=True); picked = []
    pool = cands if name not in IGG else sorted(cands, key=lambda c: -tissue[c[1]:c[1] + t, c[2]:c[2] + t].mean())
    for sc, y, x in pool:
        if all(abs(y - py) > t or abs(x - px) > t for _, py, px in picked): picked.append((sc, y, x))
        if len(picked) >= (16 if name not in IGG else 4): break
    z0 = zarr.open(tifffile.imread(f, aszarr=True, level=0), mode="r")
    for i, (sc, y, x) in enumerate(picked):
        Y, X, n0 = int(y * ds), int(x * ds), int(T_UM / PX)
        tile = np.asarray(z0[Y:Y + n0, X:X + n0])[..., :3]; tile = cv2.resize(tile, (650, 650), interpolation=cv2.INTER_AREA)
        fn = f"cand2/{name.replace(' ', '_')}_{i:02d}.jpg"; cv2.imwrite(fn, cv2.cvtColor(tile, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 90])
        rows.append((name, i, round(float(sc), 4), Y, X))
    print(name, "tissue tiles", len(cands), "picked", len(picked), flush=True)
import csv; csv.writer(open("cand2/candidates.csv", "w")).writerows([("slide", "i", "dab", "y0", "x0")] + rows)
