#!/usr/bin/env python3
"""
te_origin_lowmem_numba.py

Optimized low-memory patristic neighbor/inference script (DendroPy 5.x compatible)
with Numba acceleration.

Speedups:
1. Precompute tree as arrays (parent, node_dist, node_depth)
2. Use Numba JIT for patristic distance computation
3. Vectorized top-N neighbor selection with NumPy
4. Plotting as before
"""
import sys
import time
from pathlib import Path
import csv
from tqdm import tqdm
import matplotlib.pyplot as plt
import seaborn as sns
import dendropy
import numpy as np
import pandas as pd
from numba import njit

# ---------------------------
# User settings
# ---------------------------
if len(sys.argv) < 2:
    print("Usage: python3 te_origin_lowmem_numba.py <treefile> [outdir]")
    sys.exit(1)

TREE_FILE = sys.argv[1]
OUTDIR = sys.argv[2] if len(sys.argv) > 2 else "TE_origin_output_lowmem"
TOP_N = 20
Path(OUTDIR).mkdir(parents=True, exist_ok=True)
# ---------------------------

def parse_species(label):
    parts = label.split("|")
    return parts[1] if len(parts) >= 3 else None

def short_te(label):
    return label.split("|")[0]

def get_memory_mb():
    try:
        with open("/proc/self/status") as f:
            for line in f:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024.0
    except:
        return 0.0
    return 0.0

# --- Load tree
print(f"Loading tree: {TREE_FILE}")
t0 = time.time()
taxa = dendropy.TaxonNamespace()
tree = dendropy.Tree.get(
    path=TREE_FILE,
    schema="newick",
    rooting="force-rooted",
    preserve_underscores=True,
    taxon_namespace=taxa
)
leaf_nodes = tree.leaf_nodes()
leaf_labels = [n.taxon.label for n in leaf_nodes]
n_leaves = len(leaf_labels)
all_species = sorted({parse_species(x) for x in leaf_labels})
print(f"Found {n_leaves} sequences")
print(f"Species detected: {all_species}")

# --- Convert tree to arrays for Numba
node_list = []
node_idx_map = {}
parent_idx = []
node_dist_arr = []
node_depth_arr = []

def traverse(node, parent_index=-1, dist=0.0, depth=0):
    idx = len(node_list)
    node_list.append(node)
    node_idx_map[node] = idx
    parent_idx.append(parent_index)
    node_dist_arr.append(dist)
    node_depth_arr.append(depth)
    for child in node.child_node_iter():
        elen = child.edge_length if child.edge_length is not None else 0.0
        traverse(child, idx, dist + elen, depth + 1)

traverse(tree.seed_node)

parent_idx = np.array(parent_idx, dtype=np.int32)
node_dist_arr = np.array(node_dist_arr, dtype=np.float32)
node_depth_arr = np.array(node_depth_arr, dtype=np.int32)
n_nodes = len(node_list)

# Map leaf labels to array indices
leaf_idx = np.array([node_idx_map[node_by_label] for node_by_label in leaf_nodes], dtype=np.int32)
label_to_index = {lbl: i for i, lbl in enumerate(leaf_labels)}

# --- Numba LCA and patristic
@njit
def find_lca(a_idx, b_idx, parent_arr, depth_arr):
    da = depth_arr[a_idx]
    db = depth_arr[b_idx]
    while da > db:
        a_idx = parent_arr[a_idx]
        da -= 1
    while db > da:
        b_idx = parent_arr[b_idx]
        db -= 1
    while a_idx != b_idx:
        a_idx = parent_arr[a_idx]
        b_idx = parent_arr[b_idx]
    return a_idx

@njit
def patristic(a_idx, b_idx, parent_arr, dist_arr, depth_arr):
    lca_idx = find_lca(a_idx, b_idx, parent_arr, depth_arr)
    return dist_arr[a_idx] + dist_arr[b_idx] - 2.0 * dist_arr[lca_idx]

# --- Precompute full patristic distance matrix
print("Precomputing full patristic distance matrix (Numba)...")
dist_matrix = np.zeros((n_leaves, n_leaves), dtype=np.float32)
for i in tqdm(range(n_leaves), desc="Rows"):
    a_idx = leaf_idx[i]
    for j in range(i+1, n_leaves):
        b_idx = leaf_idx[j]
        d = patristic(a_idx, b_idx, parent_idx, node_dist_arr, node_depth_arr)
        dist_matrix[i, j] = d
        dist_matrix[j, i] = d  # symmetric

# --- Main loop per species
results = {}
t_start = time.time()

for sp in all_species:
    print(f"\n=== Processing species: {sp} ===")
    queries = [lbl for lbl in leaf_labels if parse_species(lbl) == sp]
    csv_path = f"{OUTDIR}/{sp}_origins.csv"
    fig_origin_path = f"{OUTDIR}/{sp}_origins.png"
    fig_neighbors_path = f"{OUTDIR}/{sp}_neighbors.png"

    results[sp] = {}
    origins_closest = []
    origins_majority = []

    with open(csv_path, "w", newline="") as fout:
        writer = csv.writer(fout)
        writer.writerow([
            "Query", "Origin_Closest", "Origin_Majority",
            "Neighbor", "NeighborSpecies", "Distance"
        ])

        for q in tqdm(queries, desc=f"{sp} queries"):
            q_idx = label_to_index[q]
            dists = dist_matrix[q_idx, :]
            dists[q_idx] = np.inf
            top_idx = np.argpartition(dists, TOP_N)[:TOP_N]
            top_idx = top_idx[np.argsort(dists[top_idx])]  # sort top N
            top = [(leaf_labels[i], parse_species(leaf_labels[i]), dists[i]) for i in top_idx]
            results[sp][q] = top

            origin_closest = top[0][1]
            origins_closest.append(origin_closest)

            counts = {}
            for _, sp_nb, _ in top:
                counts[sp_nb] = counts.get(sp_nb, 0) + 1
            maxc = max(counts.values())
            candidates = {s for s, c in counts.items() if c == maxc}
            origin_majority = next(sp_nb for _, sp_nb, _ in top if sp_nb in candidates)
            origins_majority.append(origin_majority)

            for n_lbl, n_sp, d in top:
                writer.writerow([q, origin_closest, origin_majority, n_lbl, n_sp, f"{d:.5f}"])

    # --- Simple origin plot
    plt.figure(figsize=(12,4))
    plt.title(f"TE origins for {sp}")
    plt.plot(origins_closest, "o")
    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig(fig_origin_path)
    plt.close()

    # --- Neighbor scatter plot
    queries_idx = {q: i for i, q in enumerate(queries)}
    rows = []
    for q in queries:
        top = results[sp][q]
        for nb_lbl, nb_sp, d in top:
            rows.append({
                "QueryIndex": queries_idx[q],
                "Distance": d,
                "NeighborSpecies": nb_sp
            })
    df = pd.DataFrame(rows)
    width = min(20, len(queries)*0.02 + 6)
    plt.figure(figsize=(width,6))
    sns.scatterplot(data=df, x="QueryIndex", y="Distance", hue="NeighborSpecies",
                    s=60, edgecolor="black", palette="tab10")
    plt.xticks(list(queries_idx.values()), [short_te(q) for q in queries], rotation=60, ha="right")
    plt.xlabel(f"{sp} TE queries")
    plt.ylabel("Patristic distance")
    plt.title(f"Top {TOP_N} nearest neighbors – {sp}")
    plt.tight_layout()
    plt.savefig(fig_neighbors_path)
    plt.close()
    print(f"Saved neighbor plot → {fig_neighbors_path}")

elapsed = time.time() - t_start
peak_mem = get_memory_mb()
print("\n========================================")
print("       PROCESSING COMPLETE")
print("========================================")
print(f"Elapsed time:       {elapsed:.1f} sec")
print(f"Peak memory usage:  {peak_mem:.1f} MB")
print(f"Total comparisons:  {n_leaves*(n_leaves-1)//2:,}")
print("========================================")
