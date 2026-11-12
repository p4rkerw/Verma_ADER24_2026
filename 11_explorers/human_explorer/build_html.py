"""Bundle template.html + data.json into figures/kidney_somatic_cna_explorer.html (single offline file)."""
import os
X = os.path.dirname(os.path.abspath(__file__))
t = open(f"{X}/template.html").read(); d = open(f"{X}/data.json").read().replace("</", "<\\/")
out = f"{X}/kidney_somatic_cna_explorer.html"; open(out, "w").write(t.replace("__DATA__", d))
print(out, round(os.path.getsize(out) / 1e6, 1), "MB")
