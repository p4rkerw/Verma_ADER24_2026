"""Flag 'chaotic / partial' nuclei (2026-10-24). A nucleus is flagged when either
  (a) any chromosome has a normalized copy ratio >= 8 (figures/scripts/04_extreme_ratio_check.py; >= 4x the expected reads,
      never seen in the shuffled-bin null), or
  (b) > 25% of the autosomal genome is altered by called events (cell_burden.csv.gz frac_genome).
These nuclei have about half the ATAC depth and RNA UMIs of other nuclei, many losses and gains at once, and RNA that moves with
the DNA on the retained chromosomes, consistent with nuclear fragments / micronuclei / engulfed nuclear material rather than
clean aneuploidy. Output: burden_de/data/chaotic_nuclei.csv (library, ID, celltype, reason, n_events, frac_genome)."""
import pandas as pd, numpy as np
K = "/mnt/h/scratch/kidney_atlas_202"
C = pd.read_csv(f"{K}/burden_de/data/cell_burden.csv.gz")
x = pd.read_csv(f"{K}/figures/tables/extreme_ratio_check.csv")[["library", "ID"]].drop_duplicates().assign(ratio8=True)
C = C.merge(x, on=["library", "ID"], how="left"); C["ratio8"] = C.ratio8.fillna(False).astype(bool); C["frac25"] = C.frac_genome > 0.25
F = C[C.ratio8 | C.frac25].copy(); F["reason"] = np.select([F.ratio8 & F.frac25, F.ratio8], ["ratio>=8 and >25% genome", "ratio>=8"], ">25% genome")
F[["library", "ID", "celltype", "reason", "n_events", "frac_genome"]].to_csv(f"{K}/burden_de/data/chaotic_nuclei.csv", index=False)
print(len(F), "flagged of", len(C), f"({100 * len(F) / len(C):.2f}%)"); print(F.reason.value_counts().to_string())
print((100 * F.celltype.value_counts() / C.celltype.value_counts()).sort_values(ascending=False).round(2).to_string())
print("share of all called events in flagged nuclei:", round(F.n_events.sum() / C.n_events.sum(), 3))
