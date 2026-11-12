"""Loss-of-Y sensitivity and specificity by assay (2026-11-01): human DEFND (HK2794), human atlas Multiome / snATAC, rat ADER24 DEFND, rat RAID25 Multiome.
Same rule for all: for every real male nucleus, its own expected chrY count if Y present (mu1), Y-absent background mu0 and NB size k (each dataset's
fitted values: human DEFND loy/loy_calls.csv, k 3.34, background 0.54% of the male share; atlas loy_annotations_v2.csv expected_chrY_frags_if_present,
background 8% of the male share, k 21.6; rat chrY_rat/calls.csv mu0 / mu1 / k per nucleus). Simulate y ~ NB(mu1, k) (Y present) and y ~ NB(mu0, k)
(LOY), posterior P(LOY) with prior 5%, call LOY at >= 0.9. Sensitivity = P(call | LOY); false-call rate = P(call | Y present). Reported over
testable nuclei (dataset's own rule) and over all male nuclei (untestable = missed). Output: human_defnd/loy/loy_sens_spec.csv"""
import numpy as np, pandas as pd
from scipy.stats import nbinom
rng = np.random.default_rng(5); PRI = 0.05
def sim(mu1, mu0, k, testable):
    mu1, mu0, k = np.asarray(mu1, float), np.asarray(mu0, float), np.broadcast_to(np.asarray(k, float), np.shape(mu1))
    def post(y): l1 = nbinom.logpmf(y, k, k / (k + mu1)); l0 = nbinom.logpmf(y, k, k / (k + mu0)); return 1 / (1 + np.exp(np.log(1 - PRI) + l1 - np.log(PRI) - l0))
    yP = rng.negative_binomial(k, k / (k + mu1)); yA = rng.negative_binomial(k, k / (k + mu0))
    cA = post(yA) >= .9; cP = post(yP) >= .9; t = np.asarray(testable, bool)
    return dict(male_nuclei=len(mu1), pct_testable=100 * t.mean(), median_expected_chrY=np.median(mu1), background_pct_of_male=100 * np.median(mu0 / mu1), k=np.median(k),
                sensitivity_testable=100 * cA[t].mean(), sensitivity_all_male=100 * (cA & t).mean(), false_call_pct_testable=100 * cP[t].mean())
rows = []
d = pd.read_csv("/mnt/h/scratch/kidney_atlas_99/human_defnd/loy/loy_calls.csv")
rows.append(dict(dataset="human DEFND-seq (HK2794)", **sim(d.mu_present, d.mu_present * 0.0054, 3.34, d.mu_present >= 8)))
a = pd.read_csv("/mnt/h/scratch/kidney_atlas_99/loy/loy_annotations_v2.csv", usecols=["modality", "sex_genotype", "expected_chrY_frags_if_present"])
a = a[(a.sex_genotype == "XY") & a.expected_chrY_frags_if_present.notna() & (a.expected_chrY_frags_if_present > 0)]
for m, g in a.groupby("modality"):
    mu = g.expected_chrY_frags_if_present.values; rows.append(dict(dataset=f"human atlas {'Multiome' if m == 'multi' else 'snATAC'}", **sim(mu, mu * 0.08, 21.6, mu >= 8)))
r = pd.read_csv("/mnt/h/scratch/RAID25/chasm/chrY_rat/calls.csv.gz"); r = r[r.sex == "M"]
for st, g in r.groupby("study"):
    rows.append(dict(dataset=f"rat {'DEFND-seq (ADER24)' if st == 'ADER24' else 'Multiome (RAID25)'}", **sim(g.mu1, g.mu0, g.k, g.testable.astype(str) == "True")))
R = pd.DataFrame(rows); R.round(3).to_csv("/mnt/h/scratch/kidney_atlas_99/human_defnd/loy/loy_sens_spec.csv", index=False)
pd.set_option("display.width", 250); print(R.round(2).to_string(index=False))
