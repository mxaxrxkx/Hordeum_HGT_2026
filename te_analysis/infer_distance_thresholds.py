#!/usr/bin/env python3
import sys
import csv
import numpy as np
import matplotlib.pyplot as plt
from sklearn.mixture import GaussianMixture

############################################################
# 1. Load input
############################################################

if len(sys.argv) < 2:
    print("Usage: python3 infer_distance_thresholds.py All_TE_origins.csv")
    sys.exit(1)

INFILE = sys.argv[1]
OUTPREFIX = sys.argv[2]

# CSV columns:
# Query,Origin_Closest,Origin_Majority,Neighbor,NeighborSpecies,Distance

queries = []
q_species = []
neighbors = []
n_species = []
distances = []

print(f"Reading: {INFILE}")

with open(INFILE) as f:
    rdr = csv.reader(f)

    for row in rdr:
        # skip empty lines
        if not row or len(row) < 6:
            continue

        # skip header-like lines
        if row[5].strip().lower() in ("distance", "dist", ""):
            continue

        try:
            d = float(row[5])
        except ValueError:
            # skip rows with non-numeric distance
            continue

        q = row[0]
        qs = q.split("|")[1] if "|" in q else q

        n = row[3]
        ns = row[4]

        queries.append(q)
        q_species.append(qs)
        neighbors.append(n)
        n_species.append(ns)
        distances.append(d)

distances = np.array(distances)
q_species = np.array(q_species)
n_species = np.array(n_species)

print(f"Loaded {len(distances)} valid rows.")

############################################################
# 2. Split intra vs inter
############################################################

mask_same = (q_species == n_species)

intra = distances[mask_same]
inter = distances[~mask_same]

print("\nLoaded distances:")
print(f"Intraspecific:   {len(intra)}")
print(f"Interspecific:   {len(inter)}")
print(f"Total:           {len(distances)}")

############################################################
# 3. Compute thresholds
############################################################

def stats(arr):
    return {
        "n": len(arr),
        "mean": float(np.mean(arr)),
        "median": float(np.median(arr)),
        "min": float(np.min(arr)),
        "max": float(np.max(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p95": float(np.percentile(arr, 95)),
    }

intra_stats = stats(intra)
inter_stats = stats(inter)

T_inter_5pct = inter_stats["p5"]

# Gaussian Mixture Model (2 components)
gmm = GaussianMixture(n_components=2, random_state=0)
gmm.fit(distances.reshape(-1, 1))
means = sorted(gmm.means_.flatten())
GMM_cut = float(np.mean(means))

############################################################
# 4. Define classification
############################################################

def classify(d):
    """
    Returns one of:
    - INTRA_STRICT   d ≤ T_inter_5pct
    - POSSIBLE_HT    T_inter_5pct < d ≤ GMM_cut
    - DIVERGENT      d > GMM_cut
    """
    if d <= T_inter_5pct:
        return "INTRA_STRICT"
    elif d <= GMM_cut:
        return "POSSIBLE_HT"
    else:
        return "DIVERGENT"

############################################################
# 5. Write neighbors_with_flags.csv
############################################################

OUT1 = f"{OUTPREFIX}_neighbors_with_flags.csv"

with open(OUT1, "w") as f:
    w = csv.writer(f)
    w.writerow([
        "Query", "QuerySpecies",
        "Neighbor", "NeighborSpecies",
        "Distance",
        "IsSameSpecies",
        "DistanceClass"
    ])

    for q, qs, n, ns, d in zip(queries, q_species, neighbors, n_species, distances):
        w.writerow([
            q, qs, n, ns, f"{d:.5f}",
            "YES" if qs == ns else "NO",
            classify(d)
        ])

print(f"\nWrote: {OUT1}")

############################################################
# 6. Write thresholds summary
############################################################

OUT2 = f"{OUTPREFIX}_thresholds_summary.txt"
with open(OUT2, "w") as f:
    f.write(f"Derived thresholds from file: {INFILE}\n\n")

    f.write("Intraspecific:\n")
    for k, v in intra_stats.items():
        f.write(f"  {k} = {v}\n")

    f.write("\nInterspecific:\n")
    for k, v in inter_stats.items():
        f.write(f"  {k} = {v}\n")

    f.write("\nThresholds:\n")
    f.write(f"  T_inter_5pct (strict) = {T_inter_5pct}\n")
    f.write(f"  GMM_cut (bimodal split) = {GMM_cut}\n")

print(f"Wrote: {OUT2}")

############################################################
# 7. Plot distribution + GMM threshold
############################################################

plt.figure(figsize=(10,6))
plt.hist(intra, bins=100, alpha=0.5, label="Intraspecific")
plt.hist(inter, bins=100, alpha=0.5, label="Interspecific")
plt.axvline(T_inter_5pct, color="green", linestyle="--", label=f"T_inter_5pct={T_inter_5pct:.3f}")
plt.axvline(GMM_cut, color="red", linestyle="--", label=f"GMM_cut={GMM_cut:.3f}")
plt.legend()
plt.xlabel("Patristic distance")
plt.ylabel("Count")
plt.title("TE Neighbor Distance Distributions + Thresholds")
plt.tight_layout()
plt.savefig("threshold_diagnostics.png", dpi=300)
plt.close()

print("Wrote: threshold_diagnostics.png")
print("\nDONE.\n")
