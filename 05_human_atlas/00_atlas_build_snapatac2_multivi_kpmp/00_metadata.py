"""Joint clinical metadata (2026-11-04): atlas clinical_meta.xlsx (99 libraries) + the 103 new KPMP libraries
(KPMP_snATAC_multiome/metadata/prepared_packages.csv). Same mapping as the atlas KPMP rows: tissue_category from Enrollment Category
(AKI -> AKI, CKD -> CKD, Healthy Reference and DM-R -> Control); disease_category = Primary Adjudicated Category ("Other" kept);
age = midpoint of the KPMP age bin (new libraries have binned age only); genotype filled later from chrY (LOY sex check).
Output: data/local_copies/clinical_meta.xlsx (same columns as the atlas file + dataset)."""
import pandas as pd, numpy as np
m = pd.read_excel("/mnt/h/scratch/kidney_atlas_99/data/local_copies/clinical_meta.xlsx"); m["dataset"] = "atlas99"
p = pd.read_csv("/mnt/z/KPMP_snATAC_multiome/metadata/prepared_packages.csv")
libs = open("/mnt/h/scratch/kidney_atlas_202/data/new_libs.txt").read().split()
p = p[p.package.isin(libs)].drop_duplicates("package")
ag = p["Age (Years) (Binned)"].str.extract(r"(\d+)-(\d+)").astype(float)
n = pd.DataFrame({"library_id": p.package, "donor": p.participant, "modality": "multiome", "age": ag.mean(1) + 0.5,
    "age_group": p["Age (Years) (Binned)"].str.replace(" Years", "", regex=False), "sex": p.Sex.str.lower(),
    "tissue_category": p["Enrollment Category"].map({"AKI": "AKI", "CKD": "CKD", "Healthy Reference": "Control", "DM-R": "Control"}),
    "disease_category": p["Primary Adjudicated Category"], "race": p.Race, "kdigo_stage": p["KDIGO Stage"],
    "baseline_egfr": p["Baseline eGFR (ml/min/1.73m2) (Binned)"], "proteinuria": p["Proteinuria (mg) (Binned)"], "a1c": p["A1c (%) (Binned)"],
    "albuminuria": p["Albuminuria (mg) (Binned)"], "diabetes_hx": p["Diabetes History"], "diabetes_duration": p["Diabetes Duration (Years)"],
    "htn_hx": p["Hypertension History"], "htn_duration": p["Hypertension Duration (Years)"], "raas_blockade": p["On RAAS Blockade"],
    "genotype": np.nan, "dataset": "kpmp_new", "enrollment": p["Enrollment Category"]})
J = pd.concat([m, n], ignore_index=True); J.to_excel("/mnt/h/scratch/kidney_atlas_202/data/local_copies/clinical_meta.xlsx", index=False)
print(len(J), J.groupby(["dataset", "tissue_category"], dropna=False).size().to_dict(), "missing new:", sorted(set(libs) - set(n.library_id)))
