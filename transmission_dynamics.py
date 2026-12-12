#!/usr/bin/env python3
# =========================================================================
# transmission_dynamics.py — TB transmission analysis
# Requires tb_figures.py in the same folder.
# Consensus: TB01.fasta, TB03.fasta, … (skips all_samples_consensus.fasta)
# =========================================================================
import os
import argparse
import numpy as np
import pandas as pd
from Bio import SeqIO
from scipy.spatial.distance import pdist, squareform
from scipy.sparse.csgraph import connected_components
import networkx as nx

from tb_figures import plot_cluster_small_multiples, plot_mst_overview, plot_phylogenetic_tree


def parse_args():
    p = argparse.ArgumentParser(description="TB Transmission Network")
    p.add_argument("--recent", "-r", type=int, default=12)
    p.add_argument("--probable", "-p", type=int, default=50)
    p.add_argument("--label-prefix", "-l", default="")
    p.add_argument("--output-dir", "-o", default=None)
    return p.parse_args()


args = parse_args()
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CONSENSUS_DIR = os.path.join(SCRIPT_DIR, "../results/08_consensus_fasta")
METADATA_FILE = os.path.join(
    SCRIPT_DIR,
    "../results/06_lineage_DR_resistance_analysis/tbprofiler/final/transmission_dynamics_metadata.csv",
)
RESULTS_DIR = args.output_dir or os.path.join(SCRIPT_DIR, "../results/transmission_dynamics")
os.makedirs(RESULTS_DIR, exist_ok=True)
SNP_RECENT, SNP_PROBABLE, LABEL_PREFIX = args.recent, args.probable, args.label_prefix

if not os.path.isdir(CONSENSUS_DIR):
    raise SystemExit(f"Consensus directory not found: {CONSENSUS_DIR}")

consensus_files = sorted(
    f for f in os.listdir(CONSENSUS_DIR)
    if f.endswith(".fasta") and f != "all_samples_consensus.fasta" and not f.startswith(".")
)
if not consensus_files:
    raise SystemExit(f"No per-isolate *.fasta in {CONSENSUS_DIR}")

combined_fasta = os.path.join(RESULTS_DIR, "all_samples_consensus.fasta")
n_written = 0
with open(combined_fasta, "w") as out:
    for fname in consensus_files:
        stem = os.path.splitext(fname)[0]
        for rec in SeqIO.parse(os.path.join(CONSENSUS_DIR, fname), "fasta"):
            rid = (rec.id or "").split()[0]
            rec.id = rid if rid and rid not in (".", "unknown", "consensus", "Consensus") else stem
            rec.description = ""
            SeqIO.write(rec, out, "fasta")
            n_written += 1
if n_written == 0:
    raise SystemExit("Wrote 0 sequences.")
print(f"Combined {n_written} sequence(s) from {len(consensus_files)} file(s)")

if not os.path.isfile(METADATA_FILE):
    raise SystemExit(f"Metadata not found: {METADATA_FILE}")
metadata = pd.read_csv(METADATA_FILE).set_index("Sample")

records = list(SeqIO.parse(combined_fasta, "fasta"))
names = [r.id for r in records]
n_samples = len(names)
if n_samples == 0:
    raise SystemExit("No sequences parsed.")
if len(names) != len(set(names)):
    from collections import Counter
    dups = [k for k, v in Counter(names).items() if v > 1]
    raise SystemExit(f"Duplicate sample IDs: {dups[:10]}")

seqs = np.array([list(str(r.seq).upper()) for r in records])
if len({len(s) for s in seqs}) > 1:
    raise SystemExit("Unequal sequence lengths.")


def snp_distance(a, b):
    mask = (a != "N") & (b != "N")
    return np.sum(a[mask] != b[mask])


print(f"Computing pairwise SNP distances for {n_samples} isolates …")
dist_matrix = squareform(pdist(seqs, metric=snp_distance))

# --- Export full pairwise SNP distance matrix ---
snp_df = pd.DataFrame(dist_matrix, index=names, columns=names)
snp_df.to_csv(os.path.join(RESULTS_DIR, "TB_SNP_Distance_Matrix.csv"))
print("✅ Full SNP distance matrix saved!")

adjacency = (dist_matrix <= SNP_RECENT).astype(int)
np.fill_diagonal(adjacency, 0)
_, labels = connected_components(adjacency, directed=False)
cluster_size_map = dict(zip(*np.unique(labels, return_counts=True)))
clustered_nodes = [names[i] for i in range(n_samples) if cluster_size_map[labels[i]] >= 2]
clusters = {
    cid: [names[i] for i in range(n_samples) if labels[i] == cid and names[i] in clustered_nodes]
    for cid in np.unique(labels) if cluster_size_map[cid] >= 2
}
sorted_cids = sorted(clusters, key=lambda c: len(clusters[c]), reverse=True)

G = nx.Graph()
for cid, nodes in clusters.items():
    G.add_nodes_from(nodes, cluster=int(cid))
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            d = int(dist_matrix[names.index(nodes[i]), names.index(nodes[j])])
            if 0 <= d <= SNP_PROBABLE:
                G.add_edge(nodes[i], nodes[j], snp=d)

print(f"Found {len(sorted_cids)} cluster(s) ({len(clustered_nodes)} of {n_samples} clustered).")

pd.DataFrame([
    {"Isolate": names[i], "Cluster_ID": int(labels[i])}
    for i in range(n_samples) if names[i] in clustered_nodes
]).to_csv(os.path.join(RESULTS_DIR, "TB_Clustered_Isolates_Only.csv"), index=False)

rows = []
for rank, cid in enumerate(sorted_cids, 1):
    members = clusters[cid]
    idx = [names.index(m) for m in members]
    sub = dist_matrix[np.ix_(idx, idx)]
    iu = np.triu_indices(len(idx), k=1)
    intra = sub[iu] if len(idx) > 1 else np.array([0])
    rows.append({
        "Cluster": rank, "Cluster_ID": int(cid), "Size": len(members),
        "Min_SNP": int(intra.min()) if len(intra) else 0,
        "Max_SNP": int(intra.max()) if len(intra) else 0,
        "Median_SNP": float(np.median(intra)) if len(intra) else 0,
        "Members": "; ".join(members),
    })
pd.DataFrame(rows).to_csv(os.path.join(RESULTS_DIR, "TB_Cluster_Summary.csv"), index=False)

plot_cluster_small_multiples(
    G, clusters, sorted_cids, metadata, SNP_RECENT, SNP_PROBABLE,
    n_samples, clustered_nodes,
    out_path_base=os.path.join(RESULTS_DIR, "TB_Transmission_Network_Final"),
    label_prefix=LABEL_PREFIX, dpi=400,
)
print("✅ Small-multiples saved!")

plot_mst_overview(
    dist_matrix, names, metadata, clusters, sorted_cids,
    out_path_base=os.path.join(RESULTS_DIR, f"TB_All_{n_samples}_Isolates_Overview"),
    label_prefix=LABEL_PREFIX, snp_recent=SNP_RECENT, snp_probable=SNP_PROBABLE, dpi=300,
)
print(f"✅ MST overview saved!")

plot_phylogenetic_tree(
    dist_matrix, names, metadata, clusters, sorted_cids,
    out_path_base=os.path.join(RESULTS_DIR, "TB_Phylogenetic_Tree_Overview"),
    label_prefix=LABEL_PREFIX, snp_recent=SNP_RECENT, dpi=300,
)
print("✅ Phylogenetic tree saved!")
print(f"\nAll files → {RESULTS_DIR}")
