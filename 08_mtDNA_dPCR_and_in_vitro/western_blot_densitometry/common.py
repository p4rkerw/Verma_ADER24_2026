"""Shared helpers: lane geometry from the slide decks (labeled/scripts outputs) and band densitometry."""
import os, json, re, numpy as np
from PIL import Image
from scipy.ndimage import median_filter, uniform_filter1d
from scipy.signal import find_peaks
WB = "/mnt/h/scratch/RAID25/western_blot"
SCR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")   # slide geometry exported from the .pptx decks (labeled/scripts)
R = {(r["deck"], r["slide"]): r for r in json.load(open(f"{SCR}/slides.json"))}
A = json.load(open(f"{SCR}/assign.json"))
num = lambda t: bool(re.fullmatch(r"[\d\s/kKdDaA]*\d[\d\s/kKdDaA]*", t))

def load(rel):
    im = Image.open(f"{WB}/{rel}"); im.seek(0); return np.asarray(im.convert("L"), np.float32)

def slide_geom(rel, deck, slide):
    """lane centres (px), lane labels and MW marks (px, label) for an image as placed on a slide."""
    a = next(x for x in A[rel] if x["deck"] == deck and x["slide"] == slide)
    r = R[(deck, slide)]; bx, by, bw, bh = r["pics"][a["pic"]]["box"]; x0, y0, x1, y1 = a["region"]
    sx = lambda X: x0 + (X - bx) / bw * (x1 - x0); sy = lambda Y: y0 + (Y - by) / bh * (y1 - y0)
    tabs = [t for t in r["tables"] if t["box"][1] + t["box"][3] <= by + 0.3 and t["box"][0] < bx + bw and t["box"][0] + t["box"][2] > bx]
    tab = min(tabs, key=lambda t: by - (t["box"][1] + t["box"][3]))
    tx = tab["box"][0]; e = tx + np.concatenate([[0], np.cumsum(tab["colw"])])
    labs = [" ".join(" ".join(row[j].split()) for row in tab["rows"] if j < len(row) and row[j].strip()) for j in range(len(tab["colw"]))]
    cen = [sx((e[j] + e[j + 1]) / 2) for j in range(len(labs))]
    mw = []
    for t in r["texts"]:
        if num(t["text"]) and t["box"][0] + t["box"][2] <= bx + 0.3 and bx - (t["box"][0] + t["box"][2]) < 1.2 and t["box"][1] < by + bh and t["box"][1] + t["box"][3] > by:
            L = t["text"].split("\n")
            for i, s in enumerate(L):
                if s.strip(): mw.append((sy(t["box"][1] + (i + 0.5) * t["box"][3] / len(L)), s.strip()))
    return dict(region=a["region"], centers=cen, labels=labs, mw=mw)

def detect_lanes(img, y0, y1, n, x0=0, x1=None):
    """centres of the n strongest band blobs along x in rows y0:y1 (for blots not placed on a slide)."""
    inv = 225 - img[int(y0):int(y1), int(x0):int(x1 or img.shape[1])]
    p = inv.max(0) - np.median(inv)
    p = uniform_filter1d(p, 5)
    thr = 0.3 * np.percentile(p, 99)
    on = p > thr; runs = []; i = 0
    while i < len(on):
        if on[i]:
            j = i
            while j < len(on) and on[j]: j += 1
            if j - i >= 8: runs.append((i, j, p[i:j].sum()))
            i = j
        else: i += 1
    runs = sorted(sorted(runs, key=lambda r: -r[2])[:n])
    return [x0 + (a + b) / 2 for a, b, _ in runs], [b - a for a, b, _ in runs]

def band_density(img, cx, hw, ya, yb, pad=6):
    """integrated band signal (inverted, 225 = white) in [cx-hw, cx+hw] x [ya, yb] minus a per-lane background taken
    as the median of strips of height pad just above and below the box; also the saturated-pixel fraction (value <= 1)."""
    x0, x1 = int(round(cx - hw)), int(round(cx + hw)); ya, yb = int(round(ya)), int(round(yb))
    box = 225 - img[ya:yb, x0:x1]
    bg = np.median(np.concatenate([(225 - img[max(0, ya - pad):ya, x0:x1]).ravel(), (225 - img[yb:yb + pad, x0:x1]).ravel()]))
    return float(np.clip(box - bg, 0, None).sum()), float((img[ya:yb, x0:x1] <= 1).mean())

def ladder_columns(img, prom=8, min_peaks=5):
    """x centres of ladder lanes: columns whose vertical profile has >= min_peaks prominent peaks."""
    H, Wd = img.shape; xs = []
    for x in range(8, Wd - 8, 3):
        col = 225 - img[int(0.05 * H):int(0.95 * H), x - 5:x + 5].mean(1); col = col - median_filter(col, 61)
        if len(find_peaks(col, prominence=prom, distance=5)[0]) >= min_peaks: xs.append(x)
    groups = []; 
    for x in xs:
        if groups and x - groups[-1][-1] <= 6: groups[-1].append(x)
        else: groups.append([x])
    return [float(np.mean(g)) for g in groups if len(g) >= 3]

def grid_fit(img, gy, rel_s, rel_l, sp_guess):
    """GAPDH lane centres = o + s * rel (rel = DCLK1 slide lane positions in units of DCLK1 lane spacing, first sample lane = 0).
    Anchored on the ladder lane(s) found in the GAPDH image; s chosen to maximise GAPDH signal at the sample lanes."""
    colp = np.clip((225 - img[gy - 8:gy + 8]).mean(0) - np.median(225 - img[gy - 8:gy + 8]), 0, None); colp = np.convolve(colp, np.ones(7) / 7, "same")
    lads = ladder_columns(img); best = (-1, None, None)
    for s in np.linspace(0.6 * sp_guess, 1.6 * sp_guess, 101):
        for L in (lads if rel_l else [None]):
            for lr in (rel_l or [None]):
                o_list = [L - s * lr] if L is not None else np.arange(0, img.shape[1], 2)
                for o in o_list:
                    xs = o + s * np.array(rel_s)
                    if xs.min() < 5 or xs.max() > img.shape[1] - 5: continue
                    sc = colp[xs.astype(int)].sum() - 0.5 * sum(colp[int(x)] for x in o + s * np.array(rel_l or []) if 0 <= x < len(colp))
                    if sc > best[0]: best = (sc, o, s)
    _, o, s = best
    return list(o + s * np.array(rel_s)), lads, s


def gapdh_peaks(img, gy, n, lads, win=25):
    """n lane centres along the GAPDH row: peaks of the column profile (max over gy +- win, for gel tilt), ladder columns excluded."""
    p = (225 - img[max(0, gy - win):gy + win]).max(0); p = p - np.median(p); p = np.convolve(p, np.ones(15) / 15, "same")
    pk, pr = find_peaks(p, distance=22, prominence=8)
    pk = [x for x in pk if all(abs(x - L) > 18 for L in lads)]
    if len(pk) < n: return None
    top = sorted(sorted(pk, key=lambda x: -p[x])[:n]); return [float(x) for x in top]
