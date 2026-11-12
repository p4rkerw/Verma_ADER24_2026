"""Render labeled western blot images.
Inputs (made by the matching step): slides.json (text, tables, pictures + crop from the .pptx decks) and assign.json
(source image -> slide picture + the region of the source image shown on that slide).
Lane labels come from the slide's lane table above the picture (column centres mapped onto the image); MW markers from
the numeric text box left of the picture (line positions approximated from the box height); title from the slide title.
Labels come from the most recent deck that shows the image (Sept_23_2026 > June_25_2026_Refined > June_25_2026); if that deck
shows the image on slides with different lane tables, one output per table. Different labels in older decks are noted in the footer.
"""
import os, sys, json, re, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
W = "/mnt/h/scratch/RAID25/western_blot"; OUT = f"{W}/labeled"; J = sys.argv[1]
R = {(r["deck"], r["slide"]): r for r in json.load(open(f"{J}/media/slides.json"))}
A = json.load(open(f"{J}/assign.json"))
DECK_ORDER = {"Sept_23_2026": 0, "June_25_2026_Refined": 1, "June_25_2026": 2, "new": 3}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
num = lambda t: bool(re.fullmatch(r"[\d\s/kKdDaA]*\d[\d\s/kKdDaA]*", t))

def elements(r, pi):
    bx, by, bw, bh = r["pics"][pi]["box"]
    cand = [t for t in r["tables"] if t["box"][1] + t["box"][3] <= by + 0.3 and t["box"][0] < bx + bw and t["box"][0] + t["box"][2] > bx]
    tab = min(cand, key=lambda t: by - (t["box"][1] + t["box"][3]), default=None)
    mw = [t for t in r["texts"] if num(t["text"]) and t["box"][0] + t["box"][2] <= bx + 0.3 and bx - (t["box"][0] + t["box"][2]) < 1.2
          and t["box"][1] < by + bh and t["box"][1] + t["box"][3] > by]
    title = [t["text"] for t in r["texts"] if t["box"][1] < 1.3 and not num(t["text"])]
    cap = [t["text"] for t in r["texts"] if not num(t["text"]) and by + bh - 0.1 <= t["box"][1] <= by + bh + 0.6 and t["box"][0] < bx + bw and t["box"][0] + t["box"][2] > bx]
    return tab, mw, (max(title, key=len) if title else ""), cap

def lanes(tab):
    tx, ty, tw, th = tab["box"]; cw = np.array(tab["colw"]); edges = tx + np.concatenate([[0], np.cumsum(cw)])
    labs = [" ".join(" ".join(row[j].split()) for row in tab["rows"] if j < len(row) and row[j].strip()) for j in range(len(cw))]
    return [((edges[j] + edges[j + 1]) / 2, l) for j, l in enumerate(labs)]

done = {}
for src in sorted(A):
    ass = sorted(A[src], key=lambda a: (DECK_ORDER[a["deck"]], a["slide"]))
    seen = {}; older = []
    best_deck = None
    for a in ass:
        r = R[(a["deck"], a["slide"])]; tab, mw, title, cap = elements(r, a["pic"])
        if tab is None: continue
        L = lanes(tab); key = tuple(l for _, l in L)
        nk = tuple(re.sub(r"[^a-z0-9.+]", "", l.lower()) for l in key)   # ignore case / spacing / underscores when comparing tables
        key = next((k for k in list(seen) + [o[2] for o in older] if tuple(re.sub(r"[^a-z0-9.+]", "", l.lower()) for l in k) == nk), key)
        if best_deck is None: best_deck = a["deck"]
        if a["deck"] != best_deck:
            if key not in seen and not any(o[2] == key for o in older): older.append((a["deck"], a["slide"], key, title))
            continue
        if key in seen: seen[key]["also"].append(f'{a["deck"]} slide {a["slide"]}'); continue
        seen[key] = dict(a=a, r=r, L=L, mw=mw, title=title, cap=cap, also=[])
    if not seen: continue
    im = Image.open(f"{W}/{src}"); im.seek(0); img = np.asarray(im.convert("RGB")); H, Wd = img.shape[:2]
    for n, (key, d) in enumerate(seen.items()):
        a, r = d["a"], d["r"]; bx, by, bw, bh = r["pics"][a["pic"]]["box"]; x0, y0, x1, y1 = a["region"]
        sx = lambda X: x0 + (X - bx) / bw * (x1 - x0); sy = lambda Y: y0 + (Y - by) / bh * (y1 - y0)
        pad = 0.03 * (x1 - x0); cx0, cx1 = max(0, x0 - pad), min(Wd, x1 + pad); cy0, cy1 = max(0, y0 - pad), min(H, y1 + pad)
        crop = img[int(cy0):int(cy1), int(cx0):int(cx1)]
        ar = crop.shape[0] / crop.shape[1]; fw = 7.0; iw = 5.6; ih = iw * ar
        lab_len = max([len(l) for _, l in d["L"]] + [4]); top = 0.55 + 0.055 * lab_len * 0.82 + 0.25 * (1 + len(d["title"]) // 95)
        oth = [o for o in older if o[2] != key]; fh = ih + top + 0.75 + 0.2 * len(oth)
        fig = plt.figure(figsize=(fw, fh)); ax = fig.add_axes([0.9 / fw, (0.75 + 0.2 * len(oth)) / fh, iw / fw, ih / fh])
        ax.imshow(crop, extent=(cx0, cx1, cy1, cy0), interpolation="lanczos"); ax.set_xlim(cx0, cx1); ax.set_ylim(cy1, cy0)
        ax.set_xticks([]); ax.set_yticks([])
        for X, l in d["L"]:
            x = sx(X)
            if cx0 - 0.05 * (cx1 - cx0) <= x <= cx1 + 0.05 * (cx1 - cx0) and l:
                ax.text(x, cy0 - 0.01 * (cy1 - cy0), l, rotation=55, ha="left", va="bottom", fontsize=6.3, clip_on=False, rotation_mode="anchor")
                ax.plot([x, x], [cy0, cy0 + 0.015 * (cy1 - cy0)], color="#c81e1e", lw=0.6, clip_on=False)
        for t in d["mw"]:
            lines = t["text"].split("\n"); tx, ty, tw, th = t["box"]
            for i, s in enumerate(lines):
                if s.strip():
                    y = sy(ty + (i + 0.5) * th / len(lines))
                    if cy0 <= y <= cy1: ax.text(cx0 - 0.01 * (cx1 - cx0), y, s.strip() + " –", ha="right", va="center", fontsize=6.5)
        ttl = d["title"] + (f'  [{" / ".join(d["cap"])}]' if d["cap"] else "")
        import textwrap
        fig.text(0.02, 1 - 0.12 / fh, "\n".join(textwrap.wrap(ttl, 95)), fontsize=8, fontweight="bold", va="top")
        foot = (f'Image: {src}\nLabels: {a["deck"]}.pptx slide {a["slide"]}' + (f' (same labels: {", ".join(d["also"])})' if d["also"] else "")
                + f'\nMatch: {a["how"]}. MW positions approximate (from slide text box); kDa.'
                + (f'\nNOTE: {a["deck"]} shows this image on {len(seen)} slides with different lane labels (label set {n + 1} of {len(seen)}).' if len(seen) > 1 else "")
                + "".join(f'\nOlder deck labels differ - {o[0]} slide {o[1]} "{o[3][:70]}": {", ".join(o[2][:6])}...' for o in oth))
        foot = "\n".join(textwrap.fill(l, 150, subsequent_indent="    ") for l in foot.split("\n"))
        fig.text(0.02, 0.06 / fh, foot, fontsize=5.2, color="#555", va="bottom")
        stem = src.replace("/", "__").rsplit(".", 1)[0] + (f"__labels{n + 1}" if len(seen) > 1 else "")
        os.makedirs(OUT, exist_ok=True); fig.savefig(f"{OUT}/{stem}.png", dpi=300); plt.close(fig)
        done.setdefault(src, []).append(dict(out=f"{stem}.png", deck=a["deck"], slide=a["slide"], title=ttl, lanes=list(key), how=a["how"], also=d["also"],
                                             n_sets=len(seen), older_different=[dict(deck=o[0], slide=o[1], title=o[3], lanes=list(o[2])) for o in oth]))
json.dump(done, open(f"{OUT}/scripts/labels_index.json", "w"), indent=1)
print(len(done), "files,", sum(len(v) for v in done.values()), "labeled images")
