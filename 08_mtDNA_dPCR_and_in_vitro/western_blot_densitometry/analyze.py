"""Stacked DCLK1-over-GAPDH blot figures with lane labels (editable SVG text). MW markers and densitometry removed on request
(2026-10-20); the densitometry steps below are still computed only to place lanes/register GAPDH, nothing is written out.
For each pair in config.BLOTS:
 1. Lanes: slide lane-table centres, then registered to the real bands (global shift/scale search on the band-row column
    profile, then per-lane centroid nudge of at most 0.2 lane spacing; lanes can be fixed by hand in config.EXTRA['lanes_x']). GAPDH lanes: slide geometry when the slide shows
    that GAPDH image, else band blobs detected along the GAPDH row and assigned in order to the sample lanes.
 2. Densitometry on the exported 8-bit images (dark band = 225 - pixel). Per lane, the row profile (mean over 60% of lane
    width) minus a rolling 20th-percentile baseline (81 px) is integrated over each band zone (zones = midpoints between
    the configured band rows; lane-specific vertical shift by cross-correlation to the mean profile, +-20 px, for gel tilt).
    GAPDH: same, single zone around the GAPDH row. Saturation = fraction of pixels <= 1 in the zone.
 3. DCLK1/GAPDH per lane, relative to the mean of the reference lanes (config.EXTRA ref).
 4. Ladder (Bio-Rad Precision Plus: 250-10 kDa): peaks in the ladder lane assigned to the standard series by a log-linear
    fit anchored to the slide MW marks.
Outputs: ../<id>.svg/.png, ../densitometry.csv
"""
import sys, os, re, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *; from config import *
from scipy.ndimage import percentile_filter, map_coordinates
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BAND_COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#8e5bd1", "#8a8984"]

def clean(l):
    """lane label -> display label (ade = adenine, cis = cisplatin; ADER rat IDs like 10M = rat 10, male, kept)."""
    s = re.sub(r"\s+", " ", l.replace("’", "'").replace("'s", "")).strip()
    m = re.fullmatch(r"(\d+[MF]) CTRL\s*0?\.\d+ ?\((.*?)\)?", s)
    if m: return f"{m.group(1)} CTRL ({m.group(2)})"
    m = re.fullmatch(r"(\d+[MF]) (0?\.\d+) ?\((.*?)\)?", s)
    if m: return f"{m.group(1)} ade {m.group(2)}% ({m.group(3)})"
    s = s.rstrip(")").strip()
    s = re.sub(r"(?i)(\d+(?:\.\d+)?)\s*mm-ad(?![a-z])", r"ade \1 mM", s)                  # 4mm-ad -> ade 4 mM
    s = re.sub(r"(?i)(?<![a-z])ad[-_ ]?(\d+(?:\.\d+)?)\s*mm?(?![a-z])", r"ade \1 mM", s)    # ad4mM, AD4mM, ad-4mm, Ad_2Mm, Ad_0.5m
    s = re.sub(r"(?i)(?<![a-z])ad(?![a-z0-9])", "ade", s)                                     # Ad_V
    s = re.sub(r"(?i)(\d+(?:\.\d+)?)\s*um(?![a-z])", r"\1 µM", s); s = re.sub(r"(?i)(\d)\s*mm(?![a-z])", r"\1 mM", s)
    s = re.sub(r"(?i)jsh-?23|jsh", "JSH-23", s); s = re.sub(r"(?i)(?<![a-z])pfta(?![a-z])", "PFTα", s)
    s = s.replace("_", " ").replace("+", " +")
    s = re.sub(r"(?i)\bhek\b", "HEK", s); s = re.sub(r"(?i)\brptecs?\b", "RPTEC", s); s = re.sub(r"(?i)\bdclk1\b", "DCLK1", s)
    s = re.sub(r"(?i)\bko\b", "KO", s); s = re.sub(r"(?i)\bwt\b", "WT", s)
    s = re.sub(r"DCLK1 \+?KO", "DCLK1-KO", s)
    return re.sub(r"\s+", " ", s).replace("+ ", "+").strip()

def lane_prof(img, cx, hw, ya, yb):
    p = 225 - img[ya:yb, max(0, int(cx - hw)):int(cx + hw)].mean(1)
    return p - percentile_filter(p, 20, size=81, mode="nearest")

def register(img, cen, idx, rows, sp, maxshift=0.6):
    """shift/scale the slide lane grid onto band columns, then refine each sample lane to the local column-profile centroid."""
    ya, yb = rows; colp = np.clip((225 - img[ya:yb]).max(0) - np.median(225 - img[ya:yb]), 0, None)
    colp = np.convolve(colp, np.ones(9) / 9, "same"); cen = np.array(cen, float); m = cen[idx].mean()
    best = (-1, 0, 1)
    for k in np.linspace(0.92, 1.08, 17):
        for s in np.arange(-maxshift * sp, maxshift * sp, 1):
            xs = m + (cen[idx] - m) * k + s
            if xs.min() < 0 or xs.max() >= len(colp) - 1: continue
            sc = colp[xs.astype(int)].sum()
            if sc > best[0]: best = (sc, s, k)
    _, s, k = best; new = m + (cen - m) * k + s
    for i in idx:
        a, b = int(new[i] - 0.22 * sp), int(new[i] + 0.22 * sp); w = colp[a:b]
        if w.sum() > 0 and w.max() > 0.25 * colp.max():
            c = a + (w * np.arange(len(w))).sum() / w.sum()
            if abs(c - new[i]) <= 0.2 * sp: new[i] = c   # small nudge only; empty lanes (e.g. KO) keep the grid position
    return new, (s, k)

def grid_from_peaks(img, rows, n_wells, sidx, x_first, x_last, sp):
    """evenly spaced wells x = a + b * k (k = well index) fitted to band peaks along the band rows: grid search of a, b
    maximising the number of peaks within 0.2 b of a sample-lane centre, then least squares on the matched peaks."""
    ya, yb = rows; colp = np.clip((225 - img[ya:yb]).max(0) - np.median(225 - img[ya:yb]), 0, None); colp = np.convolve(colp, np.ones(9) / 9, "same")
    pk, _ = find_peaks(colp, distance=max(5, int(0.5 * sp)), prominence=0.15 * colp.max()); best = (-1, None, None)
    for b in np.linspace(0.85 * sp, 1.15 * sp, 61):
        for a in np.arange(x_first - 0.5 * sp, x_first + 0.5 * sp, 1):
            c = a + b * np.array(sidx); d = np.abs(pk[:, None] - c[None, :]).min(1); sc = (d < 0.2 * b).sum() - 0.001 * d[d < 0.2 * b].sum()
            if sc > best[0]: best = (sc, a, b)
    _, a, b = best; c = a + b * np.array(sidx); m = [(k, x) for x in pk for k, cc in zip(sidx, c) if abs(x - cc) < 0.2 * b]
    if len(m) >= 3: b, a = np.polyfit([k for k, _ in m], [x for _, x in m], 1)
    return [a + b * k for k in range(n_wells)], len(m)

def quantify(img, cx, hw, zones, ref_prof=None, ya=None, yb=None):
    p = lane_prof(img, cx, hw, ya, yb); sh = 0
    if ref_prof is not None:
        cc = [np.dot(np.clip(np.roll(p, -d), 0, None), np.clip(ref_prof, 0, None)) for d in range(-20, 21)]; sh = int(np.argmax(cc)) - 20
    out = []
    for z0, z1 in zones:
        a, b = int(z0 - ya + sh), int(z1 - ya + sh); seg = np.clip(p[max(a, 0):b], 0, None)
        sat = float((img[ya + max(a, 0):ya + b, int(cx - hw):int(cx + hw)] <= 1).mean())
        out.append((float(seg.sum() * 2 * hw), sat))
    return out, sh

def mw_fit(mw):
    """log10(kDa) = c0 + c1 * y from the slide MW marks (needs >= 2 marks)."""
    pts = [(y, float(re.sub(r"[^\d.]", "", m))) for y, m in mw if re.sub(r"[^\d.]", "", m)]
    if len(pts) < 2: return None
    c1, c0 = np.polyfit([p[0] for p in pts], np.log10([p[1] for p in pts]), 1); return lambda y: c0 + c1 * y

def ladder_bands(img, lx, sp, ya, yb, fit, mw):
    """Precision Plus standards placed with the slide MW calibration and matched one-to-one to ladder-lane peaks.
    Only standards predicted within the span of the slide MW marks (+-25% of that span) are labelled; tolerance = 50% of the
    distance to the neighbouring predicted standard (0.5)."""
    p = lane_prof(img, lx, 4, ya, yb); pk, pr = find_peaks(p, prominence=max(6, 0.2 * p.max()), distance=5); ys = ya + pk
    c1 = fit(1) - fit(0); c0 = fit(0); yp = {m: (np.log10(m) - c0) / c1 for m in LADDER}
    my = [y for y, _ in mw]; lo, hi = min(my), max(my); ext = 0.25 * (hi - lo)
    cand = []
    for k, m in enumerate(LADDER):
        if not (max(ya, lo - ext) <= yp[m] <= min(yb, hi + ext)): continue
        nb = [abs(yp[m] - yp[LADDER[j]]) for j in (k - 1, k + 1) if 0 <= j < len(LADDER)]; tol = 0.5 * min(nb)
        for y in ys:
            if abs(y - yp[m]) <= tol: cand.append((abs(y - yp[m]), m, float(y)))
    out = {}; used = set()
    for d, m, y in sorted(cand):
        if m in out or y in used: continue
        out[m] = y; used.add(y)
    # keep order consistent (larger standard = higher on the gel)
    lab = sorted((y, m) for m, y in out.items()); ok = all(lab[i][1] > lab[i + 1][1] for i in range(len(lab) - 1))
    return lab if ok else []

rows_csv = []; LADPEAKS = {}
DENS = {"HEK_RPTEC_PTEC_ade"}   # blots with densitometry (others: figure only, awaiting hand MW marking)
ONLY = set(sys.argv[1:])   # optional: blot ids to (re)render
for b in BLOTS:
    if ONLY and b["id"] not in ONLY: continue
    E = EXTRA[b["id"]]; f, dk, sl = b["dclk1"]; img = load(f); g = slide_geom(f, dk, sl)
    if len(g["mw"]) < 2:
        for x in A[f]:
            g2 = slide_geom(f, x["deck"], x["slide"])
            if len(g2["mw"]) >= 2: g["mw"] = [(y + (g["region"][1] - g2["region"][1]) * 0, m) for y, m in g2["mw"]]; break
    x0, y0, x1, y1 = [float(v) for v in g["region"]]; labs = g["labels"]; fit = mw_fit(g["mw"])
    sidx = [i for i, l in enumerate(labs) if not is_ladder(l) and not is_blank(l)]; lidx = [i for i, l in enumerate(labs) if is_ladder(l)]
    sp = float(np.median(np.diff(g["centers"]))); LF = E.get("lane_frac", 0.3); hw = LF * sp   # half box width
    ya, yb = int(max(0, y0)), int(min(img.shape[0], y1))
    bands = E["bands"]; zb = [bands[0] - 14] + [(bands[i] + bands[i + 1]) / 2 for i in range(len(bands) - 1)] + [bands[-1] + 14]
    zones = list(zip(zb[:-1], zb[1:]))
    uni, nm = grid_from_peaks(img, (int(zb[0]), int(zb[-1])), len(labs), sidx, g["centers"][0], g["centers"][-1], sp)   # wells evenly spaced
    if "lanes_x" in E:   # hand-checked lane centres (source px) for blots with strong gel smile
        cen = np.array(g["centers"], float); cen[sidx] = E["lanes_x"]; reg = (0.0, 1.0)
    elif nm >= 3: cen, reg = register(img, uni, sidx, (int(zb[0]), int(zb[-1])), sp, maxshift=0.05)
    else: cen, reg = register(img, list(np.linspace(g["centers"][0], g["centers"][-1], len(labs))), sidx + lidx, (int(zb[0]), int(zb[-1])), sp, maxshift=0.35)
    meanp = np.mean([lane_prof(img, cen[i], hw, ya, yb) for i in sidx], 0)
    dq = {i: quantify(img, cen[i], hw, zones, meanp, ya, yb) for i in sidx}
    # GAPDH
    gf, gdk, gsl = b["gapdh"]; gimg = load(gf)
    if gdk:
        gg = slide_geom(gf, gdk, gsl); gx0, gy0, gx1, gy1 = gg["region"]; gya, gyb = int(max(0, gy0)), int(min(gimg.shape[0], gy1))
        gcen0 = gg["centers"]; gsp = float(np.median(np.diff(gcen0)))
    else:
        gya, gyb = 0, gimg.shape[0]; gcen0 = None
    # GAPDH row: strongest row-profile peak in the image (excluding the outer 8% frame)
    W8 = int(0.08 * gimg.shape[1]); rp = (225 - gimg[:, W8:-W8]).mean(1); rp = rp - percentile_filter(rp, 20, size=121)
    lo, hi = (gya, gyb) if gdk else (int(0.08 * gimg.shape[0]), int(0.92 * gimg.shape[0]))
    gy = lo + int(np.argmax(rp[lo:hi]))
    if gdk:
        gcen, _ = register(gimg, list(np.linspace(gcen0[0], gcen0[-1], len(gcen0))), sidx + lidx, (gy - 12, gy + 12), gsp, maxshift=0.35)
        gc = {i: gcen[i] for i in sidx}
    else:
        # lanes: evenly spaced grid with the DCLK1 lane layout, anchored on the GAPDH image's ladder lane(s)
        c0 = g["centers"][sidx[0]]
        rel_s = [(g["centers"][i] - c0) / sp for i in sidx]; rel_l = [(g["centers"][i] - c0) / sp for i in lidx]
        lads = ladder_columns(gimg); pk = gapdh_peaks(gimg, gy, len(sidx), lads)
        if pk is not None:
            # wells are evenly spaced: robust (pairwise) fit x = a + b * well_index to the detected GAPDH peaks
            kk = np.array(sidx, float); P = np.array(pk); best = (-1, None)
            for i in range(len(P)):
                for j in range(i + 1, len(P)):
                    b_ = (P[j] - P[i]) / (kk[j] - kk[i]); a_ = P[i] - b_ * kk[i]
                    if b_ <= 0: continue
                    inl = np.abs(a_ + b_ * kk - P) < 0.2 * b_
                    if inl.sum() > best[0]: best = (inl.sum(), inl)
            inl = best[1]; b_, a_ = np.polyfit(kk[inl], P[inl], 1)
            xs = list(a_ + b_ * kk); gsp = float(b_)
            print(f"  {b['id']}: GAPDH grid from {inl.sum()}/{len(P)} peaks, spacing {gsp:.1f}")
        else:
            xs, lads, gsp = grid_fit(gimg, gy, rel_s, rel_l, sp)
        print(f"  {b['id']}: GAPDH ladder columns {[round(v) for v in lads]}, lane spacing {gsp:.1f}")
        gcen_tmp = np.zeros(len(labs)); gcen_tmp[sidx] = xs
        for i in lidx: gcen_tmp[i] = xs[0] + gsp * (g["centers"][i] - c0) / sp
        gcen, _ = register(gimg, list(gcen_tmp), sidx, (gy - 12, gy + 12), gsp)
        gc = {i: gcen[i] for i in sidx}
        gcen0 = None
    ghw = LF * gsp; gya2, gyb2 = max(0, gy - 60), min(gimg.shape[0], gy + 60)
    gmean = np.mean([lane_prof(gimg, gc[i], ghw, gya2, gyb2) for i in sidx], 0)
    gq = {i: quantify(gimg, gc[i], ghw, [(gy - 14, gy + 14)], gmean, gya2, gyb2) for i in sidx}
    # normalisation
    gmed = np.median([gq[i][0][0][0] for i in sidx]); nog = {i for i in sidx if gq[i][0][0][0] < 0.2 * gmed}   # no usable GAPDH band
    ratio = {i: [np.nan if i in nog else d / gq[i][0][0][0] for d, _ in dq[i][0]] for i in sidx}
    tot = {i: (np.nan if i in nog else np.nansum(ratio[i])) for i in sidx}
    refs = [i for i in sidx if E["ref"](labs[i])]; refm = np.nanmean([tot[i] for i in refs])
    # ladder: lane x refined to the nearest ladder-like column, bands from the slide MW fit
    lad = []
    for li in lidx:
        # ladder lane = column within +-0.5 lane of the slide position with the most ladder-band signal, excluding dark edges
        best = (-1, g["centers"][li])
        for x in np.arange(g["centers"][li] - 0.5 * sp, g["centers"][li] + 0.5 * sp, 2):
            if x < 6 or x > img.shape[1] - 6 or img[ya:yb, int(x) - 3:int(x) + 3].mean() < 90: continue
            pp = lane_prof(img, x, 4, ya, yb); _, pr = find_peaks(pp, prominence=4, distance=5); sc = pr["prominences"].sum()
            if sc > best[0]: best = (sc, x)
        lx = best[1]; cen[li] = lx
        lad.append((lx, ladder_bands(img, lx, sp, ya, yb, fit, g['mw']) if fit else []))
        pp = lane_prof(img, lx, 4, ya, yb); pk_, pr_ = find_peaks(pp, prominence=max(4, 0.08 * pp.max()), distance=5)
        LADPEAKS.setdefault(b["id"], []).append([int(ya + k) for k in pk_])
    def band_name(y):
        near = [(abs(y - my), m) for my, m in g["mw"] if abs(y - my) <= 12]
        return min(near)[1] if near else (round(10 ** fit(y)) if fit else None)
    kda = [band_name(y) for y in bands]
    # csv
    for i in sidx:
        for k, (d, sat) in enumerate(dq[i][0]):
            rows_csv.append(dict(blot=b["id"], lane=i, label=labs[i], label_clean=clean(labs[i]), band=k + 1, band_y=bands[k], band_kDa_est=kda[k],
                                 dclk1=round(d), dclk1_sat=round(sat, 4), gapdh=round(gq[i][0][0][0]), gapdh_sat=round(gq[i][0][0][1], 4),
                                 ratio=round(ratio[i][k], 5), total_rel=round(tot[i] / refm, 4), no_gapdh=i in nog, reference=";".join(labs[r] for r in refs),
                                 dclk1_file=f, gapdh_file=gf, pairing=b["pairing"]))
    # ---------- figure: lane labels, DCLK1 blot stacked on GAPDH (no MW marks, no densitometry; marked by hand later) ----------
    pad = 0.02 * (x1 - x0); cx0, cx1 = max(0, x0 - pad), min(img.shape[1], x1 + pad)
    cy0, cy1 = max(0, y0), min(img.shape[0], y1)
    gx = np.array([cen[i] for i in sidx]); gxx = np.array([gc[i] for i in sidx]); A_ = np.vstack([gx, np.ones_like(gx)]).T
    a, bb = np.linalg.lstsq(A_, gxx, rcond=None)[0]                     # GAPDH x = a * DCLK1 x + bb (uniform scale + offset)
    hh = 26
    nxs = np.arange(cx0, cx1); nys = np.arange(-hh / a, hh / a, 1.0)
    Y, X = np.meshgrid(gy + nys * a, a * nxs + bb, indexing="ij")
    gstrip = map_coordinates(gimg, [Y, X], order=1, cval=225)
    Wimg = cx1 - cx0; Hd = cy1 - cy0; Hg = gstrip.shape[0]
    dens = b["id"] in DENS
    iw = 4.6; ih_d = iw * Hd / Wimg; ih_g = iw * Hg / Wimg; L0 = 0.9; fw = L0 + iw + 1.0 + (3.0 if dens else 0)
    maxlab = max(len(clean(labs[i])) for i in range(len(labs))); top = 0.45 + 0.05 * maxlab
    BOT = 1.25 if dens else 0.55; fh = ih_d + ih_g + 0.06 + top + BOT
    fig = plt.figure(figsize=(fw, fh))
    axd = fig.add_axes([L0 / fw, (BOT + ih_g + 0.06) / fh, iw / fw, ih_d / fh]); axg = fig.add_axes([L0 / fw, BOT / fh, iw / fw, ih_g / fh])
    axd.imshow(img[int(cy0):int(cy1), int(cx0):int(cx1)], cmap="gray", vmin=0, vmax=225, extent=(cx0, cx1, cy1, cy0), interpolation="lanczos")
    axg.imshow(gstrip, cmap="gray", vmin=0, vmax=225, extent=(cx0, cx1, Hg, 0), interpolation="lanczos")
    for ax in (axd, axg):
        ax.set_xticks([]); ax.set_yticks([]); [s_.set_visible(True) for s_ in ax.spines.values()]; [s_.set_linewidth(0.5) for s_ in ax.spines.values()]
    for i, l in enumerate(labs):
        if is_blank(l) and l.strip() == "": continue
        txt = "Precision Plus" if is_ladder(l) else clean(l)
        axd.text(cen[i], cy0 - 0.012 * Hd, txt, rotation=55, rotation_mode="anchor", ha="left", va="bottom", fontsize=7, clip_on=False,
                 color="#555" if (is_ladder(l) or is_blank(l)) else "black")
    axd.text(cx1 + 0.03 * Wimg, (cy0 + cy1) / 2, "DCLK1", fontsize=8, fontweight="bold", va="center", ha="left")
    axg.text(cx1 + 0.03 * Wimg, Hg / 2, "GAPDH", fontsize=8, fontweight="bold", va="center", ha="left")
    if dens:
        # DCLK1 long (upper) and short (lower) isoform bands, each / GAPDH, relative to the reference lane for that isoform
        names = E.get("band_names", [f"band {k + 1}" for k in range(len(bands))]); cols = ["#2a78d6", "#eb6834"]
        refr = [np.nanmean([ratio[r][k] for r in refs]) for k in range(len(bands))]
        axb = fig.add_axes([(L0 + iw + 1.75) / fw, BOT / fh, 2.1 / fw, (ih_d + ih_g + 0.06) / fh])
        xs_ = np.arange(len(sidx)); wb = 0.38
        for k in range(len(bands)):
            v = np.array([ratio[i][k] / refr[k] for i in sidx])
            axb.bar(xs_ + (k - 0.5) * wb, v, width=wb, color=cols[k], label=names[k], edgecolor="white", lw=0.3)
            for j, i in enumerate(sidx):
                if dq[i][0][k][1] > 0.02 or gq[i][0][0][1] > 0.02: axb.text(j + (k - 0.5) * wb, np.nan_to_num(v[j]), "*", ha="center", va="bottom", fontsize=7, color="#c81e1e")
        axb.axhline(1, color="#8a8984", lw=0.6, ls="--")
        axb.set_xticks(xs_, [clean(labs[i]) for i in sidx], rotation=60, ha="right", rotation_mode="anchor", fontsize=6.3)
        axb.set_ylabel(f"DCLK1 / GAPDH\n(relative to {' + '.join(clean(labs[r]) for r in refs)})", fontsize=7)
        axb.legend(frameon=False, fontsize=6.3, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=1)
        axb.spines[["top", "right"]].set_visible(False)
        # markers for the quantified rows on the blot
        for k, y in enumerate(bands): axd.plot([cx0, cx0 + 0.012 * Wimg], [y, y], color=cols[k], lw=1.6, clip_on=False, solid_capstyle="butt")
        # QC: quantification boxes
        figq, axq = plt.subplots(1, 2, figsize=(12, 4.5))
        axq[0].imshow(img, cmap="gray", vmin=0, vmax=225); axq[0].set_xlim(x0, x1); axq[0].set_ylim(y1, y0)
        for i in sidx:
            for k, (z0, z1) in enumerate(zones):
                axq[0].add_patch(plt.Rectangle((cen[i] - hw, z0 + dq[i][1]), 2 * hw, z1 - z0, fill=False, ec=cols[k], lw=0.7))
        axq[1].imshow(gimg, cmap="gray", vmin=0, vmax=225); axq[1].set_ylim(gy + 80, gy - 80)
        for i in sidx: axq[1].add_patch(plt.Rectangle((gc[i] - ghw, gy - 14 + gq[i][1]), 2 * ghw, 28, fill=False, ec="r", lw=0.7))
        figq.suptitle(f"{b['id']} quantification boxes (blue = long, orange = short isoform; red = GAPDH)")
        os.makedirs(f"{OUT}/qc", exist_ok=True); figq.savefig(f"{OUT}/qc/{b['id']}_qc.png", dpi=150); plt.close(figq)
    fig.text(0.02, 1 - 0.1 / fh, b["title"], fontsize=9, fontweight="bold", va="top")
    import textwrap
    foot = f"DCLK1: {f}; GAPDH: {gf} (pairing: {b['pairing']}). Lane labels from {dk} slide {sl}. GAPDH strip scaled to align lanes."
    if dens: foot += (" Densitometry on exported 8-bit images: background-subtracted band integrals (per-lane rolling baseline); the faint high band"
                      " is excluded. * = >2% saturated pixels in the DCLK1 band or its GAPDH band (ratio unreliable).")
    fig.text(0.02, 0.04 / fh, "\n".join(textwrap.wrap(foot, 150)), fontsize=4.6, color="#555", va="bottom")
    for ext, kw in (("svg", {}), ("png", {"dpi": 300})):
        tmp = f"{OUT}/.{b['id']}.{ext}.tmp"; fig.savefig(tmp, format=ext, **kw)
        try: os.replace(tmp, f"{OUT}/{b['id']}.{ext}")          # target may be open (locked) in a Windows viewer
        except OSError: os.replace(tmp, f"{OUT}/{b['id']}_new.{ext}"); print(f"  {b['id']}.{ext} is open elsewhere -> wrote {b['id']}_new.{ext}")
    plt.close(fig)
    print(b["id"], "done")
rows_csv = [r for r in rows_csv if r["blot"] in DENS]
if rows_csv:
    with open(f"{OUT}/densitometry_{'_'.join(sorted(DENS))}.csv", "w", newline="") as fh_:
        w = csv.DictWriter(fh_, fieldnames=list(rows_csv[0])); w.writeheader(); w.writerows(rows_csv)
