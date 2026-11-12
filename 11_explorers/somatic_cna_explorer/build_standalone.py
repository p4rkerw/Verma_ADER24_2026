# Bundle the somatic CNA explorer into one offline HTML file (explorer/somatic_cna_explorer.html):
# page/index.html + page/explorer.js + every data/*.csv and data_ws/*.csv + d3, with a small stand-in for the
# dashboard runtime (`dash.data`, `onData`, `calc`, params, colors) so the page code runs unchanged.
import glob, json, os, gzip, base64
E = "/mnt/h/scratch/RAID25/chasm/explorer"
page = open(f"{E}/page/index.html").read().replace('<script src="explorer.js"></script>', "")
js = open(f"{E}/page/explorer.js").read()
d3 = open(f"{E}/vendor/d3.v7.9.0.min.js").read()
csvs = {os.path.basename(f)[:-4]: open(f).read() for f in sorted(glob.glob(f"{E}/data/*.csv") + glob.glob(f"{E}/data_ws/*.csv"))}
esc = lambda v: v.replace("</", "<\\/")
# 2026-10-27: tables embedded gzip + base64 (the page had grown past 300 MB as plain text); decompressed in the browser (DecompressionStream)
# before the page code runs
blobs = "\n".join(f'<script type="application/octet-stream" id="gz-{k}">{base64.b64encode(gzip.compress(v.encode(), 6)).decode()}</script>' for k, v in csvs.items())
PARAMS = {"model": "gc_chromdisp", "compare": "uncorrected", "padj": "0.001", "study": "ADER24"}

shim = """
(() => {
  const cache = {}, calcs = {}, subs = []; let params = Object.assign({}, %s);
  const csv = (id) => { const t = (window.__csv || {})[id]; if (t == null) return null;
    const rows = d3.csvParse(t); return { rows, columns: rows.columns }; };
  const run = () => subs.forEach((fn) => { try { fn(); } catch (e) { console.error(e); } });
  window.dash = {
    data(id) {
      if (calcs[id]) { const c = calcs[id]; if (!('v' in c)) c.v = c.fn(...c.inputs.map((i) => window.dash.data(i).data)); return { status: 'ok', data: c.v, columns: [], meta: [] }; }
      if (!(id in cache)) cache[id] = csv(id);
      const d = cache[id]; return d ? { status: 'ok', data: d.rows, rows: d.rows, columns: d.columns, meta: [] } : { status: 'missing', data: [], columns: [], meta: [] };
    },
    onData(fn) { subs.push(fn); fn(); },
    calc(id, o) { calcs[id] = o; },
    loader() {}, refresh() {},
    params: () => Object.assign({}, params),
    setParams(p) { Object.assign(params, p); run(); },
    resetParams() { params = Object.assign({}, %s); run(); },
    setLink(name) { try { history.replaceState(null, '', '#' + name); } catch (e) { /* file:// pages may refuse history updates */ } },
    colors: ['#2a78c6', '#d97a2b', '#3a9a5b', '#c4473a', '#8a5cc2', '#7a6f5a', '#c25c9a', '#5a8a99'],
  };
  let w = innerWidth; addEventListener('resize', () => { if (innerWidth !== w) { w = innerWidth; run(); } });
})();
""" % (json.dumps(PARAMS), json.dumps(PARAMS))

css = """
:root { color-scheme: light dark;
  --color-fg: #1f1e1d; --color-fg-muted: #6b6a66; --color-bg: #faf9f5; --color-panel: #ffffff; --color-border-line: #e3e1da;
  --color-ok: #3a9a5b; --color-warn: #d9a22b; --color-bad: #c4473a;
  --cds-surface-popover: #ffffff; --cds-border: #d8d5cc; --cds-text-secondary: #6b6a66; --cds-shadow-popover: 0 4px 14px rgba(0,0,0,.12);
  --cds-chart-grid: #eeece6; --cds-chart-axis: #b9b6ad; --cds-chart-reference: #8f8c84; --cds-chart-muted: #c9c6bd;
  --font-anthropic-sans: system-ui, -apple-system, "Segoe UI", Roboto, sans-serif; --font-anthropic-serif: Georgia, "Times New Roman", serif;
  --cds-font-size-title: 1.75rem; --cds-font-size-heading: 1.2rem; --cds-font-size-body: .95rem; --cds-font-size-caption: .8rem; --cds-font-weight-medium: 600;
  --cds-gap-xs: 4px; --cds-gap-sm: 8px; --cds-gap-md: 14px; --cds-gap-lg: 24px; --cds-pad-xs: 4px; --cds-pad-sm: 8px; --cds-pad-lg: 16px; --cds-radius: 8px; --cds-dur-slow: .3s; }
@media (prefers-color-scheme: dark) { :root {
  --color-fg: #ecebe6; --color-fg-muted: #a3a19a; --color-bg: #1c1b19; --color-panel: #262523; --color-border-line: #3a3936;
  --cds-surface-popover: #2e2d2a; --cds-border: #45433f; --cds-text-secondary: #a3a19a; --cds-chart-grid: #33322f; --cds-chart-axis: #5c5a55; --cds-chart-reference: #8a8780; --cds-chart-muted: #55534e; } }
body { margin: 0; background: var(--color-bg); color: var(--color-fg); }
#dash-root { max-width: 1400px; margin: 0 auto; padding: 24px 16px 48px; }
.offline-note { font: .8rem var(--font-anthropic-sans); color: var(--color-fg-muted); margin-bottom: 12px; }
"""
html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Somatic CNA explorer</title><style>{css}</style></head>
<body><div id="dash-root">
<div class="offline-note">Offline copy of the Somatic CNA explorer, data as of the last build (rebuild: python3 chasm/explorer/scripts/build_standalone.py).</div>
{page}
</div>
{blobs}
<script>{d3}</script>
<script>{shim}</script>
<script type="text/plain" id="page-js">{esc(js)}</script>
<script>
(async () => {{   // decompress the embedded tables, then start the page
  window.__csv = {{}};
  const els = [...document.querySelectorAll('script[id^="gz-"]')];
  await Promise.all(els.map(async (el) => {{
    const s = atob(el.textContent.trim()); const b = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) b[i] = s.charCodeAt(i);
    window.__csv[el.id.slice(3)] = await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('gzip'))).text(); el.remove();
  }}));
  const sc = document.createElement('script'); sc.textContent = document.getElementById('page-js').textContent; document.body.append(sc);
}})();
</script>
</body></html>
"""
out = f"{E}/somatic_cna_explorer.html"
open(out, "w").write(html)
print(out, f"{os.path.getsize(out)/1e6:.1f} MB", len(csvs), "datasets")
