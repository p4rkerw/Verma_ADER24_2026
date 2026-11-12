"""Final-call-set build of the rat somatic CNA explorer for the manuscript repository (2026-11-12).
Same page and code as build_standalone.py, restricted to the call sets used in the manuscript:
  - call model: CHASM chromosome dispersion (gc_chromdisp, the locked v1 call set) at padj < 0.001
  - comparison model: original CHASM (trimmed_original)
  - wavelet sub-chromosomal tab kept (RAID25 wavelet / SVD segments)
Dropped: GC-only / uncorrected / no-chr10/12 / v2 / v3 models, padj 0.05 and 1e-6 call sets, wavelet add-on call models (v1seg, v3seg),
depletion-corrected calls (v1dc), chaotic-cell-excluded copies (__nochaos). Output: explorer/somatic_cna_explorer_final.html"""
import glob, os, re, io, pandas as pd
E = "/mnt/h/scratch/RAID25/chasm/explorer"
KEEP_MODELS = {"gc_chromdisp", "trimmed_original"}; PADJ = "0.001"
src = open(f"{E}/scripts/build_standalone.py").read()

def keep_table(k):
    if "__" in k: return k.split("__", 1)[1] == "v1"          # '<id>__v1' = the v1 mixture tables
    return not re.match(r"ws_v[23]_", k)

def slim(k, text):
    if k == "genes" or not text.strip(): return text
    d = pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
    if "model" in d.columns and set(d.model) & KEEP_MODELS: d = d[d.model.isin(KEEP_MODELS)]
    if "padj" in d.columns and set(d.padj) <= {"0.001", "0.05", "1e-06", ""}: d = d[d.padj.isin([PADJ, ""])]
    return d.to_csv(index=False)

src = src.replace(
    'csvs = {os.path.basename(f)[:-4]: open(f).read() for f in sorted(glob.glob(f"{E}/data/*.csv") + glob.glob(f"{E}/data_ws/*.csv"))}',
    'csvs = {k: slim(k, open(f).read()) for f in sorted(glob.glob(f"{E}/data/*.csv") + glob.glob(f"{E}/data_ws/*.csv")) '
    'for k in [os.path.basename(f)[:-4]] if keep_table(k)}')
src = src.replace('"compare": "uncorrected"', '"compare": "trimmed_original"')
# page: only the final options in the call-model, threshold and chaotic-cell controls
src = src.replace('page = open(f"{E}/page/index.html").read()', 'page = patch_page(open(f"{E}/page/index.html").read())')
src = src.replace('js = open(f"{E}/page/explorer.js").read()', 'js = patch_js(open(f"{E}/page/explorer.js").read())')
src = src.replace('out = f"{E}/somatic_cna_explorer.html"', 'out = f"{E}/somatic_cna_explorer_final.html"')
src = src.replace("Offline copy of the Somatic CNA explorer, data as of the last build (rebuild: python3 chasm/explorer/scripts/build_standalone.py).",
                  "Somatic CNA explorer, final call sets (CHASM chromosome dispersion, padj &lt; 0.001; original CHASM for comparison). Rebuild: scripts/build_standalone_final.py.")

def only(html, sel_id, keep):
    m = re.search(rf'(<select id="{sel_id}">)(.*?)(</select>)', html, re.S); assert m, sel_id
    opts = [o for o in re.findall(r"<option[^>]*>.*?</option>", m.group(2), re.S) if re.search(rf'value="{keep}"', o)]
    return html[:m.start()] + m.group(1) + "".join(opts) + m.group(3) + html[m.end():]

def patch_page(h):
    h = only(h, "c-cmodel", "v1"); h = only(h, "c-mxmodel", "v1"); h = only(h, "c-chaos", "include"); h = only(h, "c-padj", "0.001")
    h = re.sub(r'<button data-v="0\.05">.*?</button>', "", h)
    return h

def patch_js(j):
    a = j.index("const MODELS = ["); b = j.index("];", a)
    return j[:a] + "const MODELS = [\n    ['gc_chromdisp', 'CHASM chromosome dispersion'],\n    ['trimmed_original', 'CHASM (original)'],\n  " + j[b:]

exec(compile(src, "build_standalone.py (final)", "exec"))
