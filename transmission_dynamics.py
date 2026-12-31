#!/usr/bin/env python3
# =========================================================================
# transmission_dynamics.py — TB transmission analysis
#
# Fixed in this version:
#   - input paths now match what the pipeline actually writes
#     (results/consensus_fasta, results/tbprofiler_results/...), and can be
#     overridden with --consensus-dir / --metadata or the matching
#     environment variables set by 00_config.sh
#   - pairwise SNP distances are computed with numpy on the variable sites
#     only, instead of a Python function over 4.4 Mb per pair; identical
#     distances, orders of magnitude faster
#   - the combined FASTA and the high-N exclusions from step 8 are skipped
#   - missing metadata rows no longer crash the figures
#
# Requires tb_figures.py in the same folder.
# =========================================================================
import argparse
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd
import networkx as nx
from scipy.sparse.csgraph import connected_components

from tb_figures import (
    plot_cluster_small_multiples,
    plot_mst_overview,
    plot_phylogenetic_tree,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.dirname(SCRIPT_DIR)

DEFAULT_CONSENSUS = os.environ.get(
    "CONSENSUS_DIR", os.path.join(PROJECT_DIR, "results", "consensus_fasta")
)
DEFAULT_METADATA = os.environ.get(
    "TRANSMISSION_METADATA",
    os.path.join(
        PROJECT_DIR, "results", "tbprofiler_results",
        "transmission_dynamics_metadata.csv",
    ),
)
DEFAULT_OUTDIR = os.environ.get(
    "TRANSMISSION_DIR", os.path.join(PROJECT_DIR, "results", "transmission_dynamics")
)

SKIP_FILES = {"all_samples_consensus.fasta", "mafft_aligned.fasta"}


def parse_args():
    p = argparse.ArgumentParser(description="TB transmission network analysis")
    p.add_argument("--recent", "-r", type=int,
                   default=int(os.environ.get("SNP_RECENT", 12)),
                   help="SNP cut-off defining recent transmission clusters")
    p.add_argument("--probable", "-p", type=int,
                   default=int(os.environ.get("SNP_PROBABLE", 50)),
                   help="SNP cut-off for probable/older links")
    p.add_argument("--label-prefix", "-l", default="",
                   help="Text stripped from the start of sample names in figures")
    p.add_argument("--output-dir", "-o", default=DEFAULT_OUTDIR)
    p.add_argument("--consensus-dir", "-c", default=DEFAULT_CONSENSUS)
    p.add_argument("--metadata", "-m", default=DEFAULT_METADATA)
    p.add_argument("--samples", "-s", default=None,
                   help="Optional file listing the sample IDs to include "
                        "(e.g. results/csv_output/high_quality_samples.txt)")
    return p.parse_args()


def read_fasta(path):
    """Yield (name, sequence) pairs from a FASTA file."""
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name is not None:
        yield name, "".join(chunks)


def load_sequences(consensus_dir, wanted=None):
    """Load one sequence per per-isolate FASTA in consensus_dir."""
    files = sorted(
        f for f in os.listdir(consensus_dir)
        if f.endswith((".fasta", ".fa", ".fna"))
        and f not in SKIP_FILES and not f.startswith(".")
        and os.path.isfile(os.path.join(consensus_dir, f))
    )
    if not files:
        raise SystemExit(f"No per-isolate *.fasta found in {consensus_dir}")

    names, seqs = [], []
    for fname in files:
        stem = os.path.splitext(fname)[0]
        for rid, seq in read_fasta(os.path.join(consensus_dir, fname)):
            if not rid or rid in (".", "unknown", "consensus", "Consensus"):
                rid = stem
            if wanted is not None and rid not in wanted:
                continue
            names.append(rid)
            seqs.append(seq)

    if not names:
        raise SystemExit("No sequences selected.")

    dups = [k for k, v in Counter(names).items() if v > 1]
    if dups:
        raise SystemExit(f"Duplicate sample IDs: {dups[:10]}")

    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise SystemExit(f"Sequences have unequal lengths: {sorted(lengths)}")

    return names, seqs


def snp_distance_matrix(seqs, block=4_000_000):
    """
    Pairwise SNP distances, ignoring any position that is N or a gap in
    either isolate of the pair.

    Only variable sites can contribute a difference, so the genome is first
    reduced to those columns; the result is identical to comparing every
    position, at a fraction of the cost.
    """
    n_seq = len(seqs)
    n_pos = len(seqs[0])

    keep_parts = []
    for start in range(0, n_pos, block):
        stop = min(start + block, n_pos)
        chunk = np.frombuffer(
            "".join(s[start:stop] for s in seqs).encode("ascii"), dtype="S1"
        ).reshape(n_seq, stop - start)
        known = (chunk != b"N") & (chunk != b"-")
        distinct = np.zeros(chunk.shape[1], dtype=np.int8)
        for base in (b"A", b"C", b"G", b"T"):
            distinct += ((chunk == base) & known).any(axis=0).astype(np.int8)
        idx = np.flatnonzero(distinct > 1)
        if idx.size:
            keep_parts.append(chunk[:, idx])
        del chunk, known, distinct

    if keep_parts:
        var = np.concatenate(keep_parts, axis=1)
    else:
        var = np.empty((n_seq, 0), dtype="S1")
    del keep_parts

    print(f"   Variable sites used: {var.shape[1]:,} of {n_pos:,}")

    known = (var != b"N") & (var != b"-")
    dist = np.zeros((n_seq, n_seq), dtype=np.int64)
    for i in range(n_seq):
        if var.shape[1]:
            diff = (var[i] != var) & known[i] & known
            counts = diff.sum(axis=1)
        else:
            counts = np.zeros(n_seq, dtype=np.int64)
        dist[i] = counts
    # Make it exactly symmetric despite any per-row rounding
    dist = np.minimum(dist, dist.T)
    np.fill_diagonal(dist, 0)
    return dist


def main():
    args = parse_args()
    snp_recent, snp_probable = args.recent, args.probable
    label_prefix = args.label_prefix

    if snp_recent > snp_probable:
        raise SystemExit("--recent must not be larger than --probable")

    if not os.path.isdir(args.consensus_dir):
        raise SystemExit(f"Consensus directory not found: {args.consensus_dir}")
    if not os.path.isfile(args.metadata):
        raise SystemExit(
            f"Metadata not found: {args.metadata}\n"
            "Run step 6 (TB-Profiler) first, or pass --metadata."
        )

    os.makedirs(args.output_dir, exist_ok=True)

    wanted = None
    if args.samples:
        if not os.path.isfile(args.samples):
            raise SystemExit(f"Sample list not found: {args.samples}")
        with open(args.samples) as fh:
            wanted = {ln.strip() for ln in fh if ln.strip()}
        print(f"Restricting to {len(wanted)} samples from {args.samples}")

    print(f"Reading consensus genomes from {args.consensus_dir} …")
    names, seqs = load_sequences(args.consensus_dir, wanted)
    n_samples = len(names)
    print(f"Loaded {n_samples} isolates, {len(seqs[0]):,} bp each")

    # Combined FASTA of exactly the isolates analysed here
    combined_fasta = os.path.join(args.output_dir, "all_samples_consensus.fasta")
    with open(combined_fasta, "w") as out:
        for nm, seq in zip(names, seqs):
            out.write(f">{nm}\n{seq}\n")

    metadata = pd.read_csv(args.metadata, dtype=str)
    # TB-Profiler's collated summary names this column "sample"; other
    # sources use "Sample", "sample_id" or "isolate". Resolve it the same
    # way step 12 does instead of demanding one exact spelling, and carry
    # on unannotated rather than crashing when there is none.
    _lower = {c.lower().strip(): c for c in metadata.columns}
    _scol = next((_lower[k] for k in ("sample", "sample_id", "isolate", "id")
                  if k in _lower), None)
    if _scol is None:
        print(f"⚠ No sample column in {args.metadata} "
              f"(found: {', '.join(metadata.columns)}) — nodes will be unannotated")
        metadata = pd.DataFrame(index=names)
    else:
        metadata[_scol] = (metadata[_scol].astype(str)
                           .str.replace(r"\.results$", "", regex=True))
        metadata = metadata.drop_duplicates(subset=[_scol]).set_index(_scol)
    metadata = metadata[~metadata.index.duplicated(keep="first")]
    for col in ("drtype", "main_lineage", "Family"):
        if col not in metadata.columns:
            metadata[col] = "NA"
    metadata["drtype"] = metadata["drtype"].fillna("Susceptible")
    missing_meta = [n for n in names if n not in metadata.index]
    if missing_meta:
        print(f"⚠ {len(missing_meta)} isolate(s) have no metadata row "
              f"(shown as Susceptible/unknown): {missing_meta[:5]}")

    print(f"Computing pairwise SNP distances for {n_samples} isolates …")
    dist_matrix = snp_distance_matrix(seqs)
    del seqs

    snp_df = pd.DataFrame(dist_matrix, index=names, columns=names)
    snp_df.to_csv(os.path.join(args.output_dir, "TB_SNP_Distance_Matrix.csv"))
    print("✅ Full SNP distance matrix saved")

    # -------------------- clusters --------------------
    adjacency = (dist_matrix <= snp_recent).astype(int)
    np.fill_diagonal(adjacency, 0)
    _, labels = connected_components(adjacency, directed=False)
    size_of = dict(zip(*np.unique(labels, return_counts=True)))
    clustered_nodes = [names[i] for i in range(n_samples) if size_of[labels[i]] >= 2]
    clusters = {
        int(cid): [names[i] for i in range(n_samples) if labels[i] == cid]
        for cid in np.unique(labels) if size_of[cid] >= 2
    }
    sorted_cids = sorted(clusters, key=lambda c: len(clusters[c]), reverse=True)

    print(f"Found {len(sorted_cids)} cluster(s) "
          f"({len(clustered_nodes)} of {n_samples} isolates clustered).")

    G = nx.Graph()
    index_of = {n: i for i, n in enumerate(names)}
    for cid, nodes in clusters.items():
        G.add_nodes_from(nodes, cluster=cid)
        for i in range(len(nodes)):
            for j in range(i + 1, len(nodes)):
                d = int(dist_matrix[index_of[nodes[i]], index_of[nodes[j]]])
                if d <= snp_probable:
                    G.add_edge(nodes[i], nodes[j], snp=d)

    pd.DataFrame(
        [{"Isolate": n, "Cluster_ID": int(labels[index_of[n]])} for n in clustered_nodes]
    ).to_csv(os.path.join(args.output_dir, "TB_Clustered_Isolates_Only.csv"), index=False)

    rows = []
    for rank, cid in enumerate(sorted_cids, 1):
        members = clusters[cid]
        idx = [index_of[m] for m in members]
        sub = dist_matrix[np.ix_(idx, idx)]
        iu = np.triu_indices(len(idx), k=1)
        intra = sub[iu] if len(idx) > 1 else np.array([0])
        rows.append({
            "Cluster": rank, "Cluster_ID": cid, "Size": len(members),
            "Min_SNP": int(intra.min()), "Max_SNP": int(intra.max()),
            "Median_SNP": float(np.median(intra)),
            "Members": "; ".join(members),
        })
    pd.DataFrame(rows).to_csv(
        os.path.join(args.output_dir, "TB_Cluster_Summary.csv"), index=False)

    # -------------------- figures --------------------
    if sorted_cids:
        plot_cluster_small_multiples(
            G, clusters, sorted_cids, metadata, snp_recent, snp_probable,
            n_samples, clustered_nodes,
            out_path_base=os.path.join(args.output_dir, "TB_Transmission_Network_Final"),
            label_prefix=label_prefix, dpi=400,
        )
        print("✅ Cluster small-multiples saved")
    else:
        print("ℹ️  No clusters found, so Figure 1 was not drawn.")

    plot_mst_overview(
        dist_matrix, names, metadata, clusters, sorted_cids,
        out_path_base=os.path.join(args.output_dir, f"TB_All_{n_samples}_Isolates_Overview"),
        label_prefix=label_prefix, snp_recent=snp_recent,
        snp_probable=snp_probable, dpi=300,
    )
    print("✅ MST overview saved")

    plot_phylogenetic_tree(
        dist_matrix, names, metadata, clusters, sorted_cids,
        out_path_base=os.path.join(args.output_dir, "TB_Phylogenetic_Tree_Overview"),
        label_prefix=label_prefix, snp_recent=snp_recent, dpi=300,
    )
    print("✅ SNP-distance tree saved")

    print(f"\nAll files → {args.output_dir}")


if __name__ == "__main__":
    sys.exit(main())
