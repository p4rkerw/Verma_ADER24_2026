"""Paired DCLK1 / IgG fields for the user's boxes (QuPath project 'WilsonLab Human kidney DCLK1/qupath', boxes/boxes.txt; 2026-11-06).
Feature shared by both stains = lumen / white-space map (pixels with min RGB > 190 inside the tissue envelope, Gaussian-blurred), independent of DAB.
Global: tissue-outline rotation / mirror search at the 16x level (3.68 um/px). Local, per box: (i) NCC of the 16x lumen map (box + 1 mm) over
+/- 1.5 mm at rotations -6..6 deg; (ii) ECC (euclidean) at the 4x level (0.92 um/px) on box + 300 um; (iii) ECC at level 0 (0.23 um/px, 1/4 scale).
The IgG region is warped into the box frame (identical centre, size, orientation). Outputs boxes/<id>_DCLK1.jpg, _IgG.jpg (800 px), _check.jpg, boxes/registration.csv"""
import os, csv, numpy as np, tifffile, zarr, cv2, warnings, logging
logging.getLogger("tifffile").setLevel(logging.ERROR); warnings.filterwarnings("ignore")
D = "/mnt/h/scratch/WilsonLab Human kidney DCLK1/WilsonLab Human kidney DCLK1"; PX = 0.2297952524300848; OUT = 800
PAIR = {"SH24-35107 KYCM": "SH24-35107 KYCM-2", "SH24-36521 TN": "SH24-36521 TN-4", "SH24-37937 KYC": "SH24-37937 KYC-2"}
FILE = {"SH24-35107 KYCM-DCLK1.ndpi": "SH24-35107 KYCM", "SH24-36521 TN - DCLK1-1:200.ndpi": "SH24-36521 TN", "SH24-37937 KYC-DCLK1.ndpi": "SH24-37937 KYC"}
boxes = []
for l in open("boxes/boxes.txt"):
    f = l.strip().split("|")
    if f[0] == "BOX": boxes.append((FILE[f[1]], f[2], *[float(v) for v in f[5:9]]))
def lv(n, L): return zarr.open(tifffile.imread(f"{D}/{n}.ndpi", aszarr=True, level=L), mode="r")
def ds(n, L): s = tifffile.TiffFile(f"{D}/{n}.ndpi").series[0]; return s.levels[0].shape[1] / s.levels[L].shape[1]
def lumen(rgb, sig):
    rgb = rgb[..., :3]; t = (rgb.min(2) < 195).astype(np.uint8); env = cv2.morphologyEx(t, cv2.MORPH_CLOSE, np.ones((25, 25), np.uint8))
    w = ((rgb.min(2) > 190) & (env > 0)).astype(np.float32); return cv2.GaussianBlur(w, (0, 0), sig)
def to3(M): return np.vstack([M, [0, 0, 1]])
def ecc(fx, mv, M0, it=300):
    try: cc, M = cv2.findTransformECC(fx.astype(np.float32), mv.astype(np.float32), M0.astype(np.float32), cv2.MOTION_EUCLIDEAN, (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, it, 1e-6), None, 1); return cc, M
    except cv2.error: return np.nan, M0.astype(np.float32)
def crop_warp(z, P, shape):   # sample level array z through P (target coords -> z coords), output shape (h, w)
    h, w = shape; q = P @ np.array([[0, w, 0, w], [0, 0, h, h], [1, 1, 1, 1]]); x0, y0 = max(0, int(q[0].min()) - 20), max(0, int(q[1].min()) - 20)
    r = np.asarray(z[y0:int(q[1].max()) + 20, x0:int(q[0].max()) + 20]); Pw = np.array([[1, 0, -x0], [0, 1, -y0], [0, 0, 1.0]]) @ P
    return cv2.warpAffine(r, Pw[:2], (w, h), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP, borderValue=(255, 255, 255) if r.ndim == 3 else 0), r, (x0, y0)
G, rows = {}, []
for k, (A, cls, bx, by, bw, bh) in enumerate(boxes):
    B = PAIR[A]; bid = f"{A.split()[1]}_{cls}_{k}"
    if A not in G:   # global outline search (16x)
        L = 2; ra, rb = np.asarray(lv(A, L))[..., :3], np.asarray(lv(B, L))[..., :3]; s = ds(A, L)
        prep = lambda r: cv2.GaussianBlur(cv2.morphologyEx((r.min(2) < 195).astype(np.float32), cv2.MORPH_CLOSE, np.ones((15, 15))), (0, 0), 6)
        ma, mb = prep(ra), prep(rb); Hs = max(*ma.shape, *mb.shape) + 200; pad = lambda m: cv2.copyMakeBorder(m, 0, Hs - m.shape[0], 0, Hs - m.shape[1], cv2.BORDER_CONSTANT, 0)
        PA, PB = pad(ma), pad(mb); cen = lambda m: np.array([cv2.moments(m)["m10"], cv2.moments(m)["m01"]]) / cv2.moments(m)["m00"]; ca, cb = cen(ma), cen(mb); best = (-1,)
        for flip in (False, True):
            for ang in np.arange(-180, 180, 1.0):
                R = to3(cv2.getRotationMatrix2D(tuple(ca), ang, 1.0))
                if flip: R = R @ np.array([[-1, 0, 2 * ca[0]], [0, 1, 0], [0, 0, 1.0]])
                R[:2, 2] += cb - ca; wa = cv2.warpAffine(PA, R[:2], (Hs, Hs)); sc = (wa * PB).sum() / np.sqrt((wa * wa).sum() * (PB * PB).sum())
                if sc > best[0]: best = (sc, R, ang, flip)
        S = np.diag([s, s, 1.0]); G[A] = S @ best[1] @ np.linalg.inv(S); print(f"{A} -> {B}: outline overlap {best[0]:.3f}, rotation {best[2]:.0f}, mirrored {best[3]}", flush=True)
    G0 = G[A]
    # (i) 16x lumen-map NCC with rotation search
    L = 2; s = ds(A, L); mgn = 1000 / PX; ax0, ay0 = (bx - mgn) / s, (by - mgn) / s; aw = (bw + 2 * mgn) / s
    Ta = np.array([[1, 0, ax0], [0, 1, ay0], [0, 0, 1.0]]); S2 = np.diag([s, s, 1.0]); n = int(aw)
    fa = lumen(np.asarray(lv(A, L))[int(ay0):int(ay0) + n, int(ax0):int(ax0) + n], 1.5)
    srch = int(1500 / (PX * s)); C = np.linalg.inv(S2) @ G0 @ S2 @ Ta @ np.array([[1, 0, -srch], [0, 1, -srch], [0, 0, 1.0]])   # big window (A frame, offset) -> B 16x
    wb, _, _ = crop_warp(lv(B, L), C, (n + 2 * srch, n + 2 * srch)); wb = lumen(wb, 1.5)
    best = (-1,)
    for ang in np.arange(-6, 6.01, 0.5):
        Rr = cv2.getRotationMatrix2D(((n + 2 * srch) / 2, (n + 2 * srch) / 2), ang, 1.0); wbr = cv2.warpAffine(wb, Rr, (n + 2 * srch, n + 2 * srch))
        res = cv2.matchTemplate(wbr, fa, cv2.TM_CCOEFF_NORMED); _, mx, _, loc = cv2.minMaxLoc(res)
        if mx > best[0]: best = (mx, ang, loc[0] - srch, loc[1] - srch, Rr)
    ncc, ang, dx, dy, Rr = best
    big = Ta @ np.array([[1, 0, -srch], [0, 1, -srch], [0, 0, 1.0]])    # big-window frame origin in A16
    Mi = np.linalg.inv(S2) @ G0 @ S2 @ big @ np.linalg.inv(to3(Rr)) @ np.array([[1, 0, srch + dx], [0, 1, srch + dy], [0, 0, 1.0]]) @ np.linalg.inv(Ta)   # A16 -> B16
    G1 = S2 @ Mi @ np.linalg.inv(S2)
    # (ii) 4x ECC on box + 300 um, started from both the NCC result and the global-only transform; keep the better (lumen ECC correlation)
    L1 = 1; s1 = ds(A, L1); m1 = 300 / PX; T1 = np.array([[1, 0, (bx - m1) / s1], [0, 1, (by - m1) / s1], [0, 0, 1.0]]); n1 = int((bw + 2 * m1) / s1); S1 = np.diag([s1, s1, 1.0])
    fa1 = lumen(np.asarray(lv(A, L1))[int(T1[1, 2]):int(T1[1, 2]) + n1, int(T1[0, 2]):int(T1[0, 2]) + n1], 2); cand = []
    for tag, Gs in [("search", G1), ("global", G0)]:
        P1 = np.linalg.inv(S1) @ Gs @ S1 @ T1; _, rb1, (x1, y1) = crop_warp(lv(B, L1), P1, (n1, n1)); lb1 = lumen(rb1, 2)
        cc1, M1 = ecc(fa1, lb1, (np.array([[1, 0, -x1], [0, 1, -y1], [0, 0, 1.0]]) @ P1)[:2])
        G2c = S1 @ np.array([[1, 0, x1], [0, 1, y1], [0, 0, 1.0]]) @ to3(M1) @ np.linalg.inv(T1) @ np.linalg.inv(S1) if np.isfinite(cc1) else Gs
        cand.append((cc1 if np.isfinite(cc1) else -1, tag, G2c))
    cc1, start, G2 = max(cand, key=lambda c: c[0])
    # (ii-b) greyscale structure NCC at 4x (glomeruli, tubule walls): central 70% of the box vs IgG warped by G2 over +/- 300 um, rotation -3..3 deg;
    #        accepted only if it beats the current alignment
    grey = lambda r: cv2.GaussianBlur(cv2.cvtColor(np.ascontiguousarray(r[..., :3]), cv2.COLOR_RGB2GRAY).astype(np.float32), (0, 0), 2)
    Tb = np.array([[1, 0, bx / s1], [0, 1, by / s1], [0, 0, 1.0]]); nb = int(bw / s1); pad = int(300 / (PX * s1)); inner = int(0.15 * nb)
    ga = grey(np.asarray(lv(A, L1))[int(by / s1):int(by / s1) + nb, int(bx / s1):int(bx / s1) + nb]); tpl = ga[inner:nb - inner, inner:nb - inner]
    Pp = np.linalg.inv(S1) @ G2 @ S1 @ Tb @ np.array([[1, 0, -pad], [0, 1, -pad], [0, 0, 1.0]]); wbp, _, _ = crop_warp(lv(B, L1), Pp, (nb + 2 * pad, nb + 2 * pad)); gbp = grey(wbp)
    base = cv2.matchTemplate(gbp[pad + inner:pad + nb - inner, pad + inner:pad + nb - inner], tpl, cv2.TM_CCOEFF_NORMED)[0, 0]; bestg = (base, 0.0, 0, 0)
    for an in np.arange(-3, 3.01, 0.5):
        Rr2 = cv2.getRotationMatrix2D(((nb + 2 * pad) / 2, (nb + 2 * pad) / 2), an, 1.0); res = cv2.matchTemplate(cv2.warpAffine(gbp, Rr2, (nb + 2 * pad, nb + 2 * pad)), tpl, cv2.TM_CCOEFF_NORMED)
        _, mx, _, loc = cv2.minMaxLoc(res)
        if mx > bestg[0]: bestg = (mx, an, loc[0] - pad - inner, loc[1] - pad - inner)
    gncc, gan, gdx, gdy = bestg
    if gncc > base:
        Rr2 = to3(cv2.getRotationMatrix2D(((nb + 2 * pad) / 2, (nb + 2 * pad) / 2), gan, 1.0))
        # A-box point p (level1, box frame) -> padded-frame point p + pad + (gdx, gdy) in the rotated frame -> unrotate -> B via Pp
        Mb = Pp @ np.linalg.inv(Rr2) @ np.array([[1, 0, pad + gdx], [0, 1, pad + gdy], [0, 0, 1.0]])     # box frame (level1) -> B level1
        G2 = S1 @ Mb @ np.linalg.inv(Tb) @ np.linalg.inv(S1)
    print(f"  {bid}: grey NCC {base:.3f} -> {gncc:.3f} (shift {gdx * PX * s1:.0f}, {gdy * PX * s1:.0f} um, rotation {gan:.1f} deg)", flush=True)
    # (iii) level 0 ECC at 1/4 scale on the box, then cut
    T0 = np.array([[1, 0, bx], [0, 1, by], [0, 0, 1.0]]); w0, h0 = int(bw), int(bh)
    ra0 = np.asarray(lv(A, 0)[int(by):int(by) + h0, int(bx):int(bx) + w0])[..., :3]; P0 = G2 @ T0
    wb0, rb0, (x0_, y0_) = crop_warp(lv(B, 0), P0, (h0, w0))
    q = 0.25; la, lb = lumen(cv2.resize(ra0, None, fx=q, fy=q, interpolation=cv2.INTER_AREA), 2), lumen(cv2.resize(rb0[..., :3], None, fx=q, fy=q, interpolation=cv2.INTER_AREA), 2)
    Q = np.diag([q, q, 1]) @ np.array([[1, 0, -x0_], [0, 1, -y0_], [0, 0, 1.0]]) @ P0 @ np.diag([1 / q, 1 / q, 1]); cc2, M2 = ecc(la, lb, Q[:2])
    if np.isfinite(cc2): Pw = np.diag([1 / q, 1 / q, 1]) @ to3(M2) @ np.diag([q, q, 1]); wb0 = cv2.warpAffine(rb0, Pw[:2], (w0, h0), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP, borderValue=(255, 255, 255))
    fA, fB = cv2.resize(ra0, (OUT, OUT), interpolation=cv2.INTER_AREA), cv2.resize(wb0[..., :3], (OUT, OUT), interpolation=cv2.INTER_AREA)
    cv2.imwrite(f"boxes/{bid}_DCLK1.jpg", cv2.cvtColor(fA, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 93]); cv2.imwrite(f"boxes/{bid}_IgG.jpg", cv2.cvtColor(fB, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 93])
    gA, gB = cv2.cvtColor(fA, cv2.COLOR_RGB2GRAY), cv2.cvtColor(fB, cv2.COLOR_RGB2GRAY); ck = gA.copy(); t = OUT // 8
    for i in range(8):
        for j in range(8):
            if (i + j) % 2: ck[i * t:(i + 1) * t, j * t:(j + 1) * t] = gB[i * t:(i + 1) * t, j * t:(j + 1) * t]
    cv2.imwrite(f"boxes/{bid}_check.jpg", np.hstack([gA, gB, ck]))
    lc = float(np.corrcoef(lumen(fA, 3).ravel(), lumen(fB, 3).ravel())[0, 1])
    rows.append(dict(box=bid, dclk1=A, igg=B, size_um=round(bw * PX), ncc16=round(ncc, 3), rot=ang, start=start, ecc4x=round(float(cc1), 3), ecc0=round(float(cc2), 3), lumen_corr_final=round(lc, 3)))
    print(rows[-1], flush=True)
with open("boxes/registration.csv", "w") as f: w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
