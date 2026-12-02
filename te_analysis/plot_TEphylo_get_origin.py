#!/usr/bin/env python3
"""
Plot small phylogenetic trees for each native TE and infer origin
based ONLY on neighbor distance CSV.

Origin rule:
- collect all non-native neighbors (Hvul, Pnot, Phal)
- choose the one with the smallest Distance
- if none exist → native

Tree is used ONLY for plotting, NOT for distance inference.
"""

import sys
import csv
from pathlib import Path
import dendropy
from dendropy import Tree
import matplotlib.pyplot as plt

# ----------------------
# Check args
# ----------------------
if len(sys.argv) != 4:
    print("Usage: python3 plot_TEphylo_Hnative_distance_based.py <full_tree.nwk> <neighbors_with_flags.csv> <outdir>")
    sys.exit(1)

FULL_TREE_FILE = sys.argv[1]
NEIGHBORS_FILE = sys.argv[2]
OUTDIR = Path(sys.argv[3])
PREF = str(OUTDIR).split("_")[0]

TOP_N = 20

OUTDIR.mkdir(parents=True, exist_ok=True)

# ----------------------
# Species rules
# ----------------------
NON_NATIVE = {"Pnot", "Phal"}

SPECIES_COLORS = {
    "native": "green",
    "Pnot": "red",
    "Phal": "blue"
}

def get_species_color(sp):
    return SPECIES_COLORS.get(sp, "black")

# ----------------------
# Load full tree (PLOTTING ONLY)
# ----------------------
print("Loading full tree...")
taxa = dendropy.TaxonNamespace()
full_tree = Tree.get(
    path=FULL_TREE_FILE,
    schema="newick",
    rooting="force-rooted",
    taxon_namespace=taxa
)

# ----------------------
# Load neighbors CSV (SOURCE OF TRUTH)
# ----------------------
neighbors_dict = {}
species_dict = {}
distance_dict = {}

with open(NEIGHBORS_FILE) as f:
    rdr = csv.DictReader(f)
    for row in rdr:
        q = row["Query"]
        n = row["Neighbor"]

        qsp = row["QuerySpecies"]
        nsp = row["NeighborSpecies"]

        dist = float(row["Distance"])

        neighbors_dict.setdefault(q, []).append(n)
        species_dict[q] = qsp
        species_dict[n] = nsp

        distance_dict.setdefault(q, []).append((n, nsp, dist))

# ----------------------
# Distance-based origin inference
# ----------------------
def infer_origin(query):
    hits = []

    for n, sp, d in distance_dict.get(query, []):
        if sp in ["Pnot", "Phal"]:
            hits.append((sp, d))
        elif sp == "Hvul":
            return "native"

    if not hits:
        return "native"

    hits.sort(key=lambda x: x[1])
    return hits[0][0]

# ----------------------
# Tree plotting (unchanged logic)
# ----------------------
def plot_subtree(subtree, query_label, species_dict, outfile):
    leaves = list(subtree.leaf_nodes())
    y_positions = {leaf: i for i, leaf in enumerate(leaves)}

    fig, ax = plt.subplots(figsize=(8, max(4, len(leaves) * 0.3)))

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['bottom'].set_visible(True)
    ax.get_yaxis().set_visible(False)

    def draw_node(node):
        x = node.distance_from_root()

        if node.is_leaf():
            y = y_positions[node]
            if node.parent_node:
                xp = node.parent_node.distance_from_root()
                ax.plot([xp, x], [y, y], color="black", lw=1)

            sp = species_dict.get(node.taxon.label, "unknown")
            ax.text(
                x + 0.001,
                y,
                f"{node.taxon.label} ({sp})",
                fontsize=7,
                va="center",
                color=get_species_color(sp)
            )
        else:
            child_ys = []
            for ch in node.child_node_iter():
                draw_node(ch)
                if ch.is_leaf():
                    child_ys.append(y_positions[ch])
                else:
                    desc = list(ch.leaf_nodes())
                    midy = sum(y_positions[d] for d in desc) / len(desc)
                    y_positions[ch] = midy
                    child_ys.append(midy)

            y_positions[node] = sum(child_ys) / len(child_ys)
            for ch in node.child_node_iter():
                xc = ch.distance_from_root()
                yc = y_positions[ch]
                ax.plot([x, x], [yc, y_positions[node]], color="black", lw=1)
                ax.plot([x, xc], [yc, yc], color="black", lw=1)

    draw_node(subtree.seed_node)
    ax.set_xlabel("Patristic distance")
    ax.set_title(f"{query_label} – top {TOP_N} neighbors")
    plt.tight_layout()
    plt.savefig(outfile, dpi=300)
    plt.close()

# ----------------------
# Main processing loop
# ----------------------
summary_rows = []

for query, neighbors in neighbors_dict.items():
    qsp = species_dict.get(query, "")
    if qsp in ["Pnot", "Phal", "Hvul"]:
        continue  # skip non-native queries

    top_neighbors = neighbors[:TOP_N]
    labels = [query] + top_neighbors

    try:
        subtree = full_tree.extract_tree_with_taxa_labels(labels)
    except Exception as e:
        print(f"Skipping {query}: {e}")
        continue

    out_png = OUTDIR / f"{query.replace('|', '_')}_vicinity.png"
    plot_subtree(subtree, query, species_dict, out_png)

    origin = infer_origin(query)
    summary_rows.append([query, origin])

    print(f"{query} → origin = {origin}")

# ----------------------
# Write summary
# ----------------------
summary_file = OUTDIR / f"{PREF}_TE_origin_summary.csv"
with open(summary_file, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["QueryTE", "InferredOrigin"])
    writer.writerows(summary_rows)

print("\nDONE")
print(f"Summary written to: {summary_file}")
