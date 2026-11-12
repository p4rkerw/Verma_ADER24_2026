"""Web (claude.ai artifact) build of the somatic CNA explorer (2026-11-01): same page/index.html + page/explorer.js as the offline file, but each
table is its own file web/bundles/<model>_<n>.json (tables as base64 gzip, grouped by call model), fetched on demand with a synchronous request and inflated with pako, so a phone only
downloads what the open tab uses. d3 and pako from cdnjs. Output: explorer/web/ (index.html, explorer.js, data/*.txt, manifest in index.html)."""
import glob, json, os, gzip, base64, re, shutil
E = "/mnt/h/scratch/RAID25/chasm/explorer"; O = f"{E}/web"; os.makedirs(f"{O}/data", exist_ok=True)
src = open(f"{E}/scripts/build_standalone.py").read()
shim = re.search(r'shim = """(.*?)""" %', src, re.S).group(1); css = re.search(r'css = """(.*?)"""', src, re.S).group(1)
PARAMS = {"model": "gc_chromdisp", "compare": "uncorrected", "padj": "0.001", "study": "ADER24"}
shim = shim % (json.dumps(PARAMS), json.dumps(PARAMS))
# tables packed into bundles by call model (suffix after "__", e.g. __v3p05 / __nochaos stripped), each <= 12 MB of base64 gzip;
# bundle = JSON {id: base64 gzip CSV}; the page fetches a bundle the first time one of its tables is used.
shutil.rmtree(f"{O}/data", ignore_errors=True); os.makedirs(f"{O}/bundles", exist_ok=True)
for f in glob.glob(f"{O}/bundles/*.json"): os.remove(f)
groups = {}
for f in sorted(glob.glob(f"{E}/data/*.csv") + glob.glob(f"{E}/data_ws/*.csv")):
    k = os.path.basename(f)[:-4]; parts = [x for x in k.split("__")[1:] if x != "nochaos"]; g = parts[0] if parts else "base"
    groups.setdefault(g, []).append((k, base64.b64encode(gzip.compress(open(f, "rb").read(), 6, mtime=0)).decode()))
where = {}; ids = []; nb = 0
for g, items in groups.items():
    cur, size, part = {}, 0, 0
    for k, b in items + [(None, None)]:
        if k is None or (cur and size + len(b) > 12e6):
            name = f"{g}_{part}"; json.dump(cur, open(f"{O}/bundles/{name}.json", "w")); nb += 1
            for kk in cur: where[kk] = name
            cur, size, part = {}, 0, part + 1
        if k is not None: cur[k] = b; size += len(b); ids.append(k)
loader = """
(() => {   // tables load on first use: data/<id>.txt = base64 gzip CSV
  const where = %s, bundles = {}, cache = {};
  const bundle = (n) => { if (!(n in bundles)) { try { const x = new XMLHttpRequest(); x.open('GET', 'bundles/' + n + '.json', false); x.send(); bundles[n] = JSON.parse(x.responseText); } catch (e) { console.error(n, e); bundles[n] = {}; } } return bundles[n]; };
  window.__csv = new Proxy({}, { get(_, id) {
    if (typeof id !== 'string' || !(id in where)) return undefined;
    if (!(id in cache)) { try { const s = atob(bundle(where[id])[id]); const b = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
      cache[id] = pako.ungzip(b, { to: 'string' }); } catch (e) { console.error(id, e); cache[id] = null; } }
    return cache[id] == null ? undefined : cache[id]; } });
})();
""" % json.dumps(where)
page = open(f"{E}/page/index.html").read().replace('<script src="explorer.js"></script>', "")
html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Somatic CNA explorer</title><style>{css}
@media (max-width: 700px) {{ #dash-root {{ padding: 12px 10px 40px; }} }}</style></head>
<body><div id="dash-root">
<div class="offline-note">Web copy of the Somatic CNA explorer (tables load as you open each tab). Built from chasm/explorer/scripts/build_web.py.</div>
{page}
</div>
<script src="https://cdnjs.cloudflare.com/ajax/libs/d3/7.9.0/d3.min.js"></script>
<script src="https://cdnjs.cloudflare.com/ajax/libs/pako/2.1.0/pako.min.js"></script>
<script>{loader}</script>
<script>{shim}</script>
<script src="explorer.js"></script>
</body></html>
"""
open(f"{O}/index.html", "w").write(html); shutil.copy(f"{E}/page/explorer.js", f"{O}/explorer.js")
print(len(ids), "tables in", nb, "bundles;", round(sum(os.path.getsize(f) for f in glob.glob(f"{O}/bundles/*.json")) / 1e6, 1), "MB; index", os.path.getsize(f"{O}/index.html"))
