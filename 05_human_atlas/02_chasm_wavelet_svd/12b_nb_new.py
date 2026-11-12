"""kidney_atlas_202: per-library NB chromosome test (nb_test of 12_nb_vs_z.py, unchanged) for the 103 new libraries only -> nb_cells/<lib>_<run>_nb.csv.gz.
The atlas libraries' nb_cells are symlinks to kidney_atlas_99 and are never rewritten."""
import os
W = "/mnt/h/scratch/kidney_atlas_202/wavelet"; os.environ["W"] = W
src = open(f"{W}/scripts/12_nb_vs_z.py").read(); exec(src[:src.index("rows = {")])
import pandas as pd
for lib in open(f"{W}/logs/new_libs.txt").read().split():
    c = ctab(lib)
    for run in ["real", "null"]:
        of = f"{W}/nb_cells/{lib}_{run}_nb.csv.gz"
        if os.path.exists(of): continue
        nb_test(pd.read_csv(f"{W}/chrom_counts/{lib}_{run}.csv.gz").merge(c, on="ID")).to_csv(of, index=False)
    print(lib, flush=True)
