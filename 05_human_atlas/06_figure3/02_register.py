"""Co-register DCLK1 and IgG isotype serial sections and cut identical fields (2026-11-06; user: fields must be identical).
Per pair (DCLK1 -> IgG): (1) global similarity transform (rotation, scale, translation) from SIFT matches on the hematoxylin channel (Ruifrok-Johnston,
shared by both stains) at the 16x level (3.68 um/px), RANSAC; (2) local refinement per field: ECC (euclidean) on the hematoxylin channel of a 1 mm
window at the 4x level (0.92 um/px), initialised by (1); (3) final ECC refinement at level 0 on the 300 um field + margin. The IgG field is warped
into the DCLK1 field frame (same centre, rotation, size). Outputs aligned/<field>_DCLK1.jpg, _IgG.jpg (650 px = 300 um), _check.jpg (checkerboard of
hematoxylin), registration.csv (ECC correlation per step)."""
import os, numpy as np, tifffile, zarr, cv2, warnings, logging, csv
logging.getLogger("tifffile").setLevel(logging.ERROR); warnings.filterwarnings("ignore")
from skimage.color import rgb2hed
D = "/mnt/h/scratch/WilsonLab Human kidney DCLK1/WilsonLab Human kidney DCLK1"; PX = 0.2297952524300848; T_UM = 300; N0 = int(round(T_UM / PX)); OUT = 650
os.makedirs("aligned", exist_ok=True)
FIELDS = [("KYCM_tubules", "SH24-35107 KYCM", "SH24-35107 KYCM-2", 24272, 8528), ("KYCM_interstitium", "SH24-35107 KYCM", "SH24-35107 KYCM-2", 13776, 6560),
          ("TN_tubules", "SH24-36521 TN", "SH24-36521 TN-4", 32144, 28208), ("TN_interstitium", "SH24-36521 TN", "SH24-36521 TN-4", 26896, 21648)]
def lv(name, L): return zarr.open(tifffile.imread(f"{D}/{name}.ndpi", aszarr=True, level=L), mode="r")
def ds(name, L): s = tifffile.TiffFile(f"{D}/{name}.ndpi").series[0]; return s.levels[0].shape[1] / s.levels[L].shape[1]
def hema(rgb):  # hematoxylin OD as 8-bit, background 0
    h = rgb2hed(rgb[..., :3])[..., 0]; h = np.clip((h - 0.0) / 0.12, 0, 1); return (h * 255).astype(np.uint8)
def ecc(fixed, moving, M0, iters=200):
    M = M0.astype(np.float32).copy()
    try: cc, M = cv2.findTransformECC(cv2.GaussianBlur(fixed, (5, 5), 0).astype(np.float32), cv2.GaussianBlur(moving, (5, 5), 0).astype(np.float32), M, cv2.MOTION_EUCLIDEAN,
                                       (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, iters, 1e-6), None, 5)
    except cv2.error: cc = np.nan
    return cc, M
def to3(M): return np.vstack([M, [0, 0, 1]])
glob_cache, rows = {}, []
for field, A, B, y0, x0 in FIELDS:
    if (A, B) not in glob_cache:   # (1) global, 16x level: tissue-outline rotation / mirror search + phase correlation, then ECC on hematoxylin
        L = 2; ra_, rb_ = np.asarray(lv(A, L))[..., :3], np.asarray(lv(B, L))[..., :3]; s = ds(A, L)
        ma = ((ra_.min(2) < 195).astype(np.float32)); mb = ((rb_.min(2) < 195).astype(np.float32))
        ma = cv2.GaussianBlur(cv2.morphologyEx(ma, cv2.MORPH_CLOSE, np.ones((15, 15))), (0, 0), 6); mb = cv2.GaussianBlur(cv2.morphologyEx(mb, cv2.MORPH_CLOSE, np.ones((15, 15))), (0, 0), 6)
        H = max(ma.shape[0], mb.shape[0], ma.shape[1], mb.shape[1]) + 200; pad = lambda m: cv2.copyMakeBorder(m, 0, H - m.shape[0], 0, H - m.shape[1], cv2.BORDER_CONSTANT, 0)
        PA, PB = pad(ma), pad(mb); ca = np.array(cv2.moments(ma)["m10"] / cv2.moments(ma)["m00"]), cv2.moments(ma)["m01"] / cv2.moments(ma)["m00"]
        ca = np.array([cv2.moments(ma)["m10"], cv2.moments(ma)["m01"]]) / cv2.moments(ma)["m00"]; cb_ = np.array([cv2.moments(mb)["m10"], cv2.moments(mb)["m01"]]) / cv2.moments(mb)["m00"]
        best = (-1, None)
        for flip in (False, True):
            for ang in np.arange(-180, 180, 1.0):
                R = cv2.getRotationMatrix2D(tuple(ca), ang, 1.0)
                if flip: R = to3(R) @ np.array([[-1, 0, 2 * ca[0]], [0, 1, 0], [0, 0, 1.0]]); R = R[:2]
                R = R.copy(); R[:, 2] += cb_ - ca                       # centroid of A -> centroid of B
                wa = cv2.warpAffine(PA, R, (H, H)); sc_ = (wa * PB).sum() / np.sqrt((wa * wa).sum() * (PB * PB).sum())
                if sc_ > best[0]: best = (sc_, R, ang, flip)
        sc0, R, ang, flip = best
        hb_ = hema(rb_).astype(np.float32); ha_ = hema(ra_).astype(np.float32)
        try:
            _, Mi = cv2.findTransformECC(cv2.GaussianBlur(hb_, (0, 0), 3), cv2.GaussianBlur(cv2.copyMakeBorder(ha_, 0, 0, 0, 0, cv2.BORDER_CONSTANT), (0, 0), 3),
                                         cv2.invertAffineTransform(R).astype(np.float32), cv2.MOTION_EUCLIDEAN, (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 300, 1e-6), None, 5)
            Mg = cv2.invertAffineTransform(Mi)                           # A -> B
        except cv2.error: Mg = R
        S = np.diag([s, s, 1.0]); G0 = S @ to3(Mg) @ np.linalg.inv(S); glob_cache[(A, B)] = G0
        print(f"{A} -> {B}: outline overlap {sc0:.3f}, rotation {ang:.0f} deg, mirrored {flip}; after ECC rotation {np.degrees(np.arctan2(Mg[1, 0], Mg[0, 0])):.2f} deg", flush=True)
    G0 = glob_cache[(A, B)]
    # (2) local refinement at 4x level: IgG warped into the DCLK1 frame by the global transform, then normalised cross-correlation of the central
    #     600 um of the DCLK1 window over a +/- 300 um search area, at rotations -4..4 deg (0.5 deg), then ECC; correlations reported
    L1 = 1; s1 = ds(A, L1); cy, cx = y0 + N0 / 2, x0 + N0 / 2; half = int(1300 / (PX * s1)); za, zb = lv(A, L1), lv(B, L1)   # 2.6 mm window
    ay0, ax0 = int(cy / s1) - half, int(cx / s1) - half; fa = hema(np.asarray(za[ay0:ay0 + 2 * half, ax0:ax0 + 2 * half])).astype(np.float32)
    S1 = np.diag([s1, s1, 1.0]); Ta = np.array([[1, 0, ax0], [0, 1, ay0], [0, 0, 1.0]]); C = np.linalg.inv(S1) @ G0 @ S1 @ Ta   # window A -> B level1
    q = C @ np.array([[0, 2 * half, 0, 2 * half], [0, 0, 2 * half, 2 * half], [1, 1, 1, 1]]); bx0, by0 = max(0, int(q[0].min()) - 400), max(0, int(q[1].min()) - 400)
    fb_full = hema(np.asarray(zb[by0:int(q[1].max()) + 400, bx0:int(q[0].max()) + 400])).astype(np.float32)
    Cw = np.array([[1, 0, -bx0], [0, 1, -by0], [0, 0, 1.0]]) @ C
    wb = cv2.warpAffine(fb_full, Cw[:2], (2 * half, 2 * half), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP)   # B in A-window frame (global only)
    gA, gB = cv2.GaussianBlur(fa, (0, 0), 2), cv2.GaussianBlur(wb, (0, 0), 2); r_ = int(900 / (PX * s1)); tpl = gA[r_:2 * half - r_, r_:2 * half - r_]
    glob_cc = float(np.corrcoef(gA.ravel(), gB.ravel())[0, 1]); best = (-1, 0, 0, 0)
    for ang in np.arange(-4, 4.01, 0.5):
        Rr = cv2.getRotationMatrix2D((half, half), ang, 1.0); gBr = cv2.warpAffine(gB, Rr, (2 * half, 2 * half))
        res = cv2.matchTemplate(gBr, tpl, cv2.TM_CCOEFF_NORMED); _, mx, _, loc = cv2.minMaxLoc(res)
        if mx > best[0]: best = (mx, ang, loc[0] - r_, loc[1] - r_)
    mx, ang, dx, dy = best
    # A-window point p maps to rotated-B-frame point p + (dx, dy); rotated-B-frame -> B-window frame via inverse rotation; B-window -> B level1 via Cw^-1 o ...
    Rr = to3(cv2.getRotationMatrix2D((half, half), ang, 1.0)); Tsh = np.array([[1, 0, dx], [0, 1, dy], [0, 0, 1.0]])
    Mloc = Cw @ np.linalg.inv(Rr) @ Tsh                     # A window -> crop of B (level1)
    cc1, M1 = ecc(fa.astype(np.uint8), fb_full.astype(np.uint8), Mloc[:2])
    Cr = np.array([[1, 0, bx0], [0, 1, by0], [0, 0, 1.0]]) @ (to3(M1) if np.isfinite(cc1) else Mloc)
    G1 = S1 @ Cr @ np.linalg.inv(Ta) @ np.linalg.inv(S1)
    print(f"  {field}: global-only corr {glob_cc:.3f}; NCC {mx:.3f} at shift ({dx * PX * s1:.0f}, {dy * PX * s1:.0f}) um, rotation {ang:.1f} deg; ECC {cc1:.3f}", flush=True)
    # (3) level-0 refinement on the field + 25% margin, then cut identical fields
    z0a, z0b = lv(A, 0), lv(B, 0); mg = N0 // 4; ra = np.asarray(z0a[y0 - mg:y0 + N0 + mg, x0 - mg:x0 + N0 + mg])[..., :3]
    Tf = np.array([[1, 0, x0 - mg], [0, 1, y0 - mg], [0, 0, 1.0]]); P = G1 @ Tf
    q = P @ np.array([[0, ra.shape[1], 0, ra.shape[1]], [0, 0, ra.shape[0], ra.shape[0]], [1, 1, 1, 1]]); qx0, qy0 = int(q[0].min()) - 100, int(q[1].min()) - 100
    rb = np.asarray(z0b[qy0:int(q[1].max()) + 100, qx0:int(q[0].max()) + 100])[..., :3]
    Pw = np.array([[1, 0, -qx0], [0, 1, -qy0], [0, 0, 1.0]]) @ P
    ha, hb = hema(cv2.resize(ra, None, fx=0.25, fy=0.25, interpolation=cv2.INTER_AREA)), hema(cv2.resize(rb, None, fx=0.25, fy=0.25, interpolation=cv2.INTER_AREA))
    Q = np.diag([0.25, 0.25, 1]) @ Pw @ np.diag([4, 4, 1]); cc2, M2 = ecc(ha, hb, Q[:2], 300)
    Pw2 = np.diag([4, 4, 1]) @ to3(M2) @ np.diag([0.25, 0.25, 1])               # field+margin A -> crop B (level 0)
    warpB = cv2.warpAffine(rb, Pw2[:2], (ra.shape[1], ra.shape[0]), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP, borderValue=(255, 255, 255))
    fA, fB = ra[mg:mg + N0, mg:mg + N0], warpB[mg:mg + N0, mg:mg + N0]
    fA, fB = [cv2.resize(x, (OUT, OUT), interpolation=cv2.INTER_AREA) for x in (fA, fB)]
    cv2.imwrite(f"aligned/{field}_DCLK1.jpg", cv2.cvtColor(fA, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 92]); cv2.imwrite(f"aligned/{field}_IgG.jpg", cv2.cvtColor(fB, cv2.COLOR_RGB2BGR), [cv2.IMWRITE_JPEG_QUALITY, 92])
    hA, hB = hema(fA), hema(fB); ck = np.zeros_like(hA); t = OUT // 8
    for i in range(8):
        for j in range(8): ck[i * t:(i + 1) * t, j * t:(j + 1) * t] = (hA if (i + j) % 2 == 0 else hB)[i * t:(i + 1) * t, j * t:(j + 1) * t]
    cv2.imwrite(f"aligned/{field}_check.jpg", np.hstack([hA, hB, ck]))
    rows.append(dict(field=field, dclk1=A, igg=B, ecc_local=round(float(cc1), 3), ecc_field=round(float(cc2), 3))); print(rows[-1], flush=True)
with open("aligned/registration.csv", "w") as f: w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
