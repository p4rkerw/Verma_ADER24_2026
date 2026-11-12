"""Final-call-set build of the human somatic CNA explorer for the manuscript repository (2026-11-12): template.html + data.json
without the chaotic/partial-nuclei-excluded copies ('<name>__nochaos') and with that toggle hidden. Call sets kept: CHASM wavelet SVD,
CHASM chromosome dispersion (cd_*), original CHASM (orig_*). Output: kidney_somatic_cna_explorer_final.html"""
import os, json
X = os.path.dirname(os.path.abspath(__file__))
d = {k: v for k, v in json.load(open(f"{X}/data.json")).items() if not k.endswith("__nochaos")}
t = open(f"{X}/template.html").read()
old = '<label style="font-size:12px;color:var(--ink2)">Chaotic / partial nuclei <select id="chaos"><option value="include">included</option><option value="exclude">excluded</option></select>'
assert old in t
t = t.replace(old, '<label style="display:none">Chaotic / partial nuclei <select id="chaos"><option value="include">included</option></select>')
out = f"{X}/kidney_somatic_cna_explorer_final.html"
open(out, "w").write(t.replace("__DATA__", json.dumps(d, separators=(",", ":")).replace("</", "<\\/")))
print(out, round(os.path.getsize(out) / 1e6, 1), "MB", len(d), "datasets")
