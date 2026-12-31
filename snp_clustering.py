#!/usr/bin/env python3
# =========================================================================
# snp_clustering.py — transmission analysis straight from a FASTA file
#
# Input : one multi-FASTA (the step 9 alignment or the step 8 combined
#         consensus), or a directory of per-isolate consensus FASTAs
# Annot : the TB-Profiler summary CSV from step 6 (optional but recommended)
# Output: pairwise SNP distance matrix (CSV), cluster assignments (CSV),
#         cluster summary (CSV), close pairs (CSV), a text report, and a
#         SNP-distance heatmap with hierarchical clustering
#
# Nothing here requires the per-sample files, networkx or graphviz, and any
# annotation column that is absent is simply left out of the figure.
# =========================================================================
import argparse
import os
import sys
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import squareform
from scipy.sparse.csgraph import connected_components

SKIP_FILES = {"all_samples_consensus.fasta", "mafft_aligned.fasta"}

# Colour-blind-safe qualitative palette, reused for every annotation row
PALETTE = [
    "#4C78A8", "#F58518", "#54A24B", "#B279A2", "#E45756", "#72B7B2",
    "#EECA3B", "#9D755D", "#BAB0AC", "#7F3C8D", "#11A579", "#3969AC",
    "#F2B701", "#E73F74", "#80BA5A", "#E68310", "#008695", "#CF1C90",
]
# Drug-resistance categories keep a fixed, meaningful colour order
DR_COLORS = {
    "Susceptible": "#9CCFA2", "Sensitive": "#9CCFA2",
    "HR-TB": "#F2B701", "RR-TB": "#6BAED6",
    "MDR-TB": "#D7301F", "MDR-TB+BDQ": "#00897B",
    "Pre-XDR-TB": "#9E7BB5", "XDR-TB": "#4D4D4D",
    "Other": "#BAB0AC", "Unknown": "#E8E8E8",
}


# ---------------------------------------------------------------- input ---
def read_fasta(path):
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


def load_sequences(path, wanted=None):
    """Load sequences from one FASTA file or a directory of FASTA files."""
    names, seqs = [], []

    if os.path.isdir(path):
        files = sorted(
            f for f in os.listdir(path)
            if f.endswith((".fasta", ".fa", ".fna")) and f not in SKIP_FILES
            and not f.startswith(".") and os.path.isfile(os.path.join(path, f))
        )
        if not files:
            raise SystemExit(f"No FASTA files found in {path}")
        for fname in files:
            stem = os.path.splitext(fname)[0]
            for rid, seq in read_fasta(os.path.join(path, fname)):
                if not rid or rid in (".", "unknown", "consensus", "Consensus"):
                    rid = stem
                names.append(rid)
                seqs.append(seq)
    elif os.path.isfile(path):
        for rid, seq in read_fasta(path):
            names.append(rid)
            seqs.append(seq)
    else:
        raise SystemExit(f"Input not found: {path}")

    if wanted is not None:
        keep = [i for i, n in enumerate(names) if n in wanted]
        names = [names[i] for i in keep]
        seqs = [seqs[i] for i in keep]

    if not names:
        raise SystemExit("No sequences loaded.")

    dups = [k for k, v in Counter(names).items() if v > 1]
    if dups:
        raise SystemExit(
            f"Duplicate sample IDs in the input: {dups[:10]}\n"
            "If this is the combined consensus FASTA, rebuild it with step 8."
        )

    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise SystemExit(
            f"Sequences have unequal lengths {sorted(lengths)} — this needs an "
            "alignment. Use the step 9 output, or run step 8 so every consensus "
            "is reference length."
        )
    return names, seqs


# ------------------------------------------------------------- distances ---
def snp_distance_matrix(seqs, block=4_000_000, verbose=True):
    """
    Pairwise SNP distances, ignoring positions that are N or a gap in either
    isolate of a pair. Only variable sites can differ, so the alignment is
    reduced to those columns first; the result is identical to comparing
    every position.
    """
    n_seq, n_pos = len(seqs), len(seqs[0])

    parts = []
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
            parts.append(chunk[:, idx])
        del chunk, known, distinct

    var = np.concatenate(parts, axis=1) if parts else np.empty((n_seq, 0), dtype="S1")
    del parts
    if verbose:
        print(f"   Variable sites used: {var.shape[1]:,} of {n_pos:,}")

    known = (var != b"N") & (var != b"-")
    dist = np.zeros((n_seq, n_seq), dtype=np.int64)
    for i in range(n_seq):
        if var.shape[1]:
            dist[i] = ((var[i] != var) & known[i] & known).sum(axis=1)
    dist = np.minimum(dist, dist.T)
    np.fill_diagonal(dist, 0)

    # Fraction of positions usable per pair, to flag unreliable comparisons
    cov = known.sum(axis=1) / max(var.shape[1], 1)
    return dist, cov, var.shape[1]


def mask_bed_positions(seqs, bed_path):
    """Set every position in a BED file to N, so it cannot contribute a SNP."""
    if not os.path.isfile(bed_path):
        raise SystemExit(f"BED file not found: {bed_path}")
    length = len(seqs[0])
    keep = np.ones(length, dtype=bool)
    with open(bed_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                continue
            keep[max(0, start):min(length, end)] = False
    n_excl = int((~keep).sum())
    if n_excl == 0:
        return seqs, 0
    out = []
    for s in seqs:
        arr = np.frombuffer(s.encode("ascii"), dtype="S1").copy()
        arr[~keep] = b"N"
        out.append(arr.tobytes().decode("ascii"))
    return out, n_excl


# ------------------------------------------------------------ annotation ---
def load_annotation(path, names):
    """
    Read the TB-Profiler summary. Columns are matched by name, and anything
    that is not present is simply skipped — the figure adapts to whatever
    the annotation file actually holds.
    """
    cols = {}
    if not path or not os.path.isfile(path):
        if path:
            print(f"⚠ Annotation file not found: {path} — figures will be unannotated")
        return pd.DataFrame(index=names), cols

    df = pd.read_csv(path, dtype=str)
    lower = {c.lower().strip(): c for c in df.columns}

    sample_col = next((lower[k] for k in ("sample", "sample_id", "isolate", "id")
                       if k in lower), None)
    if sample_col is None:
        print(f"⚠ No Sample column in {path} — figures will be unannotated")
        return pd.DataFrame(index=names), cols

    df[sample_col] = df[sample_col].astype(str).str.replace(r"\.results$", "", regex=True)
    df = df.drop_duplicates(subset=[sample_col]).set_index(sample_col)

    wanted = [
        ("Lineage",    ("main_lineage", "lineage", "main lineage")),
        ("Sub-lineage", ("sublineage", "sub_lineage", "sub lineage")),
        ("DR type",    ("drtype", "dr_type", "drug_resistance", "resistance")),
        ("Spoligotype", ("family", "spoligotype_family", "clade")),
    ]
    out = pd.DataFrame(index=names)
    for label, keys in wanted:
        src = next((lower[k] for k in keys if k in lower), None)
        if src is None:
            continue
        vals = df[src].reindex(names)
        vals = vals.fillna("Unknown").astype(str).str.strip()
        vals = vals.replace({"": "Unknown", "nan": "Unknown", "NA": "Unknown",
                             "-": "Unknown", "None": "Unknown"})
        if label in ("Lineage", "Sub-lineage"):
            # "lineage3;lineage4" is a mixed call, not a taxon.  The phylogeny
            # figures colour by the primary call and flag the mixture; these
            # figures have to use the same vocabulary or the two figure sets
            # disagree about how many sub-lineages the cohort contains.
            vals = (vals.astype(str).str.split(";").str[0].str.strip()
                        .str.replace("lineage", "L", case=False, regex=False))
        if vals.nunique() <= 1 and vals.iloc[0] == "Unknown":
            continue
        out[label] = vals
        cols[label] = src

    missing = [n for n in names if n not in df.index]
    if missing:
        print(f"⚠ {len(missing)} isolate(s) absent from the annotation file "
              f"(shown as Unknown): {missing[:5]}")
    if cols:
        print("   Annotation rows: " + ", ".join(f"{k} (from '{v}')" for k, v in cols.items()))
    return out, cols


# -------------------------------------------------------------- clusters ---
def single_linkage_clusters(dist, names, threshold):
    """Isolates joined by <= threshold SNPs, directly or through others."""
    adj = (dist <= threshold).astype(np.int8)
    np.fill_diagonal(adj, 0)
    _, labels = connected_components(adj, directed=False)
    sizes = dict(zip(*np.unique(labels, return_counts=True)))

    members = {}
    for cid in np.unique(labels):
        if sizes[cid] >= 2:
            members[int(cid)] = [names[i] for i in range(len(names)) if labels[i] == cid]
    # Rank by size, largest first, and renumber 1..n
    ranked = sorted(members, key=lambda c: (-len(members[c]), members[c][0]))
    return {rank: members[cid] for rank, cid in enumerate(ranked, 1)}, labels


# --------------------------------------------------------------- figures ---
def annotation_colormap(values):
    cats = sorted(set(values), key=lambda v: (v == "Unknown", str(v)))
    if any(c in DR_COLORS for c in cats):
        colors = [DR_COLORS.get(c, PALETTE[i % len(PALETTE)]) for i, c in enumerate(cats)]
    else:
        colors = [("#E8E8E8" if c == "Unknown" else PALETTE[i % len(PALETTE)])
                  for i, c in enumerate(cats)]
    return cats, dict(zip(cats, colors))


def _png_dpi(fig, dpi, budget_px=14000, max_mpx=130.0):
    """A dpi that keeps the raster inside Cairo's surface and the RAM budget.

    Raster memory goes as width x height, so a tall-and-wide figure that is
    fine as a PDF can still exhaust memory as a PNG.  Vector output is
    unaffected and keeps full detail.
    """
    w, h = fig.get_size_inches()
    d = min(dpi, budget_px / max(w, h, 1.0),
            (max_mpx * 1e6 / max(w * h, 1.0)) ** 0.5)
    d = int(max(d, 50))
    if d < dpi:
        print(f"   [info] PNG dpi {dpi} -> {d} for the {w:.0f}x{h:.0f} in canvas "
              f"(PDF/SVG keep full detail)")
    return d


def plot_heatmap(dist, names, annot, clusters, threshold, heat_max,
                 out_base, label_prefix="", dpi=300, n_variable=None):
    """SNP-distance heatmap with a hierarchical-clustering dendrogram."""
    n = len(names)
    # Single linkage, not average: a single-linkage tree cut at h gives
    # exactly the connected components of the <=h graph, which is how
    # single_linkage_clusters defines a cluster.  Under average linkage the
    # coloured branches and the reported clusters are two different
    # computations drawn on one pair of axes.
    Z = linkage(squareform(dist.astype(float), checks=False), method="single")
    dend = dendrogram(Z, no_plot=True)
    order = dend["leaves"]
    ordered = [names[i] for i in order]
    mat = dist[np.ix_(order, order)]

    cluster_of = {m: cid for cid, members in clusters.items() for m in members}

    # --- layout -----------------------------------------------------------
    # 14 in across 107 isolates is a 0.10 in cell, which forces the tick
    # label down to the 5 pt floor; 19 in gives ~0.18 in and a 9 pt label.
    # The heatmap is n x n, so its side grows linearly: at a 0.13 in floor a
    # 1,200-isolate cohort would ask for a 156 in canvas and a 2,000-isolate
    # one would pass the 200 in PDF page limit outright.  Cap the side and let
    # the cells get small; drop the tick labels once they cannot be read.
    MAX_HEAT_IN = 30.0
    cell = max(0.13, min(0.34, 19.0 / max(n, 1)))
    heat_in = max(4.5, n * cell)
    if heat_in > MAX_HEAT_IN:
        heat_in = MAX_HEAT_IN
        cell = heat_in / max(n, 1)
    # cell is the per-isolate size in inches; a label can take about three
    # quarters of its own row without touching its neighbour.  The old
    # cell * 30 gave 3.6 pt at 107 isolates, which is not readable at any
    # print size.
    tick_fs = float(np.clip(cell * 72 * 0.74, 5.0, 11.0))
    show_ticks = cell * 72 * 0.74 >= 4.5
    if not show_ticks:
        print(f"   [info] {n} isolates: isolate names left off the heatmap axes "
              f"(order is in TB_Cluster_Assignments.csv)")
    n_rows = len(annot.columns) + (1 if clusters else 0)
    ann_in = max(n_rows * 0.24, 0.01)
    dend_in = 1.3
    max_chars = max(len(strip_prefix(s_, label_prefix)) for s_ in ordered)
    lab_in = max(0.9, max_chars * tick_fs * 0.0095) if show_ticks else 0.25
    leg_in = 3.2

    fig_w = dend_in + heat_in + lab_in + leg_in + 0.4
    fig_h = dend_in + ann_in + heat_in + lab_in + 1.1
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(
        3, 4,
        width_ratios=[dend_in, heat_in, lab_in, leg_in],
        height_ratios=[dend_in, ann_in, heat_in],
        wspace=0.015, hspace=0.015,
        left=0.01, right=0.99, top=1 - 0.75 / fig_h, bottom=lab_in / fig_h,
    )
    ax_top = fig.add_subplot(gs[0, 1])
    ax_ann = fig.add_subplot(gs[1, 1])
    ax_left = fig.add_subplot(gs[2, 0])
    ax_heat = fig.add_subplot(gs[2, 1])
    ax_side = fig.add_subplot(gs[:, 3]); ax_side.axis("off")

    # --- dendrograms ------------------------------------------------------
    for ax, orient in ((ax_top, "top"), (ax_left, "left")):
        dendrogram(Z, ax=ax, orientation=orient, no_labels=True,
                   color_threshold=threshold, above_threshold_color="#4D4D4D")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    ax_left.invert_yaxis()

    # --- heatmap ----------------------------------------------------------
    im = ax_heat.imshow(np.minimum(mat, heat_max), cmap="YlGnBu_r",
                        vmin=0, vmax=heat_max, interpolation="nearest",
                        aspect="auto", origin="upper")
    ax_heat.set_xticks(range(n) if show_ticks else [])
    if show_ticks:
        ax_heat.set_xticklabels([strip_prefix(s, label_prefix) for s in ordered],
                                rotation=90, fontsize=tick_fs)
    ax_heat.set_yticks(range(n))
    if show_ticks:
        ax_heat.set_yticklabels([strip_prefix(s, label_prefix) for s in ordered],
                                fontsize=tick_fs)
    else:
        ax_heat.set_yticklabels([])
    ax_heat.yaxis.tick_right()
    ax_heat.tick_params(length=1.5, pad=1)
    for sp in ax_heat.spines.values():
        sp.set_linewidth(0.6); sp.set_color("#888888")

    # Outline each cluster block where its members are adjacent in the order
    for cid, members in clusters.items():
        pos = sorted(ordered.index(m) for m in members)
        runs, run = [], [pos[0]]
        for p in pos[1:]:
            if p == run[-1] + 1:
                run.append(p)
            else:
                runs.append(run)
                run = [p]
        runs.append(run)
        for r in runs:
            if len(r) < 2:
                continue
            ax_heat.add_patch(mpatches.Rectangle(
                (r[0] - 0.5, r[0] - 0.5), len(r), len(r),
                fill=False, edgecolor="#D7301F", linewidth=1.4, zorder=5))

    # --- annotation rows --------------------------------------------------
    legend_handles = []
    rows, row_labels = [], []
    if clusters:
        cl_cats = ["Unclustered"] + [f"C{c}" for c in sorted(clusters)]
        cl_colors = {"Unclustered": "#F0F0F0"}
        for i, c in enumerate(sorted(clusters)):
            cl_colors[f"C{c}"] = PALETTE[i % len(PALETTE)]
        rows.append([f"C{cluster_of[s]}" if s in cluster_of else "Unclustered"
                     for s in ordered])
        row_labels.append(f"Cluster (<={threshold} SNPs)")
        legend_handles.append(("Cluster", cl_cats, cl_colors))
    for col in annot.columns:
        vals = [annot.loc[s, col] for s in ordered]
        cats, colors = annotation_colormap(vals)
        rows.append(vals)
        row_labels.append(col)
        legend_handles.append((col, cats, colors))

    if rows:
        ax_ann.set_xlim(-0.5, n - 0.5)
        ax_ann.set_ylim(len(rows) - 0.5, -0.5)
        for r, (vals, (_, cats, colors)) in enumerate(zip(rows, legend_handles)):
            for i, v in enumerate(vals):
                ax_ann.add_patch(mpatches.Rectangle(
                    (i - 0.5, r - 0.5), 1, 1,
                    facecolor=colors.get(v, "#E8E8E8"), edgecolor="white",
                    linewidth=0.25))
        ax_ann.set_yticks(range(len(rows)))
        ax_ann.set_yticklabels(row_labels, fontsize=8)
        ax_ann.set_xticks([])
        ax_ann.tick_params(length=0, pad=2)
        for sp in ax_ann.spines.values():
            sp.set_visible(False)
    else:
        ax_ann.axis("off")

    # --- legends ----------------------------------------------------------
    entry_in, title_in, gap_in = 0.165, 0.26, 0.14
    y_in = fig_h - 0.9
    for title, cats, colors in legend_handles:
        shown = cats[:28]   # was 16, which silently dropped sub-lineages
        handles = [mpatches.Patch(facecolor=colors[c], edgecolor="#777777",
                                  linewidth=0.4, label=str(c)) for c in shown]
        if len(cats) > len(shown):
            handles.append(mpatches.Patch(facecolor="white", edgecolor="white",
                                          label=f"(+{len(cats)-len(shown)} more)"))
        leg = ax_side.legend(
            handles=handles, title=title, loc="upper left",
            bbox_to_anchor=((dend_in + heat_in + lab_in + 0.18) / fig_w,
                            y_in / fig_h),
            bbox_transform=fig.transFigure,
            frameon=False, fontsize=9.5, title_fontsize=11,
            handlelength=1.0, handleheight=1.0, labelspacing=0.22,
            borderpad=0.15, borderaxespad=0.0)
        leg._legend_box.align = "left"
        ax_side.add_artist(leg)
        y_in -= title_in + entry_in * len(handles) + gap_in

    cb_h = min(1.3, max(0.7, y_in - 0.7))
    cax = fig.add_axes([
        (dend_in + heat_in + lab_in + 0.3) / fig_w,
        max(0.5, y_in - 0.45 - cb_h) / fig_h,
        0.16 / fig_w, cb_h / fig_h,
    ])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(f"Pairwise SNP distance (capped at {heat_max})", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    n_clustered = len(cluster_of)
    subtitle = (f"{n} isolates · {len(clusters)} cluster(s) at <={threshold} SNPs · "
                f"{n_clustered} isolate(s) clustered ({100*n_clustered/n:.0f}%)")
    if n_variable is not None:
        subtitle += f" · {n_variable:,} variable sites"
    fig.text(0.5, 1 - 0.08 / fig_h, subtitle, ha="center", va="top",
             fontsize=9, color="#1F2937")

    for ext in ("pdf", "png", "svg"):
        fig.savefig(f"{out_base}.{ext}",
                    dpi=(_png_dpi(fig, dpi) if ext == "png" else dpi),
                    facecolor="white")
    plt.close(fig)
    return ordered


def plot_dendrogram_only(dist, names, clusters, threshold, out_base,
                         label_prefix="", dpi=300):
    """A plain clustering dendrogram, readable on its own."""
    n = len(names)
    # Single linkage, not average: a single-linkage tree cut at h gives
    # exactly the connected components of the <=h graph, which is how
    # single_linkage_clusters defines a cluster.  Under average linkage the
    # coloured branches and the reported clusters are two different
    # computations drawn on one pair of axes.
    Z = linkage(squareform(dist.astype(float), checks=False), method="single")
    cluster_of = {m: cid for cid, members in clusters.items() for m in members}

    # one leaf per 0.17 in is 12 pt of room, so a 4 pt label was wasting it
    MAX_DEND_IN = 160.0
    fig_h = min(MAX_DEND_IN, max(5.0, n * 0.19))
    leaf_pt = fig_h * 72.0 / max(n, 1)
    show_leaves = leaf_pt >= 6.0
    if not show_leaves:
        print(f"   [info] {n} isolates: leaf labels left off the dendrogram "
              f"({leaf_pt:.1f} pt per leaf); order is in TB_Cluster_Assignments.csv")
    max_chars = max((len(strip_prefix(s_, label_prefix)) for s_ in names), default=8)
    fig_w = max(11.0, 8.5 + max_chars * 0.14) if show_leaves else 11.0
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    dend = dendrogram(
        Z, ax=ax, orientation="left",
        labels=([strip_prefix(s, label_prefix) for s in names]
                if show_leaves else [""] * n),
        color_threshold=threshold, above_threshold_color="#4D4D4D",
    )
    ax.axvline(threshold, color="#D7301F", linestyle="--", linewidth=1.2,
               label=f"{threshold}-SNP threshold")
    ax.set_xlabel("Pairwise SNP distance (single linkage)", fontsize=12)
    ax.tick_params(axis="y", labelsize=float(np.clip(leaf_pt * 0.70, 5.0, 11.0)))
    # the threshold key used to sit on the branches at the bottom right
    ax.legend(loc="upper left", fontsize=11, frameon=True, facecolor="white",
              edgecolor="#D5DAE3", framealpha=0.95)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)

    # Mark clustered tips
    ordered = [names[i] for i in dend["leaves"]]
    for ytick, label in zip(ax.get_yticklabels(), ordered):
        if label in cluster_of:
            ytick.set_color("#B2182B")
            ytick.set_fontweight("bold")

    ax.text(1.0, 1.005,
            f"{n} isolates \u00b7 red labels: member of a "
            f"<={threshold}-SNP cluster",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=8,
            color="#1F2937")
    for ext in ("pdf", "png"):
        fig.savefig(f"{out_base}.{ext}",
                    dpi=(_png_dpi(fig, dpi) if ext == "png" else dpi),
                    bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)


def strip_prefix(s, prefix):
    return s[len(prefix):] if prefix and s.startswith(prefix) else s


# ------------------------------------------------------------------ main ---
def parse_args():
    p = argparse.ArgumentParser(
        description="SNP distances, transmission clusters and a heatmap, "
                    "computed directly from a FASTA alignment")
    p.add_argument("--fasta", "-f", required=True,
                   help="Multi-FASTA alignment, or a directory of per-isolate FASTAs")
    p.add_argument("--annotation", "-a", default=None,
                   help="TB-Profiler summary CSV (step 6)")
    p.add_argument("--output-dir", "-o", required=True)
    p.add_argument("--threshold", "-t", type=int,
                   default=int(os.environ.get("SNP_RECENT", 12)),
                   help="SNP cut-off defining a cluster (default 12)")
    p.add_argument("--probable", "-p", type=int,
                   default=int(os.environ.get("SNP_PROBABLE", 50)),
                   help="Wider cut-off reported alongside clusters (default 50)")
    p.add_argument("--heatmap-max", type=int, default=None,
                   help="Colour scale cap in SNPs (default: 4x threshold)")
    p.add_argument("--label-prefix", "-l", default="",
                   help="Text stripped from the start of sample names in figures")
    p.add_argument("--samples", "-s", default=None,
                   help="File listing the sample IDs to include")
    p.add_argument("--exclude-bed", default=None,
                   help="BED of reference positions to ignore (e.g. the "
                        "drug-resistance gene mask). Only needed when the "
                        "input FASTA was not already masked in step 8.")
    p.add_argument("--min-shared", type=float, default=0.5,
                   help="Warn about pairs sharing less than this fraction of "
                        "comparable sites (default 0.5)")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    thr, prob = args.threshold, args.probable
    heat_max = args.heatmap_max or max(4 * thr, 10)

    wanted = None
    if args.samples:
        if not os.path.isfile(args.samples):
            raise SystemExit(f"Sample list not found: {args.samples}")
        with open(args.samples) as fh:
            wanted = {ln.strip() for ln in fh if ln.strip()}
        print(f"Restricting to {len(wanted)} samples from {args.samples}")

    print(f"Reading sequences from {args.fasta} …")
    names, seqs = load_sequences(args.fasta, wanted)
    n = len(names)
    print(f"Loaded {n} isolates, {len(seqs[0]):,} bp each")
    if n < 2:
        raise SystemExit("Need at least 2 isolates.")

    if args.exclude_bed:
        seqs, n_excl = mask_bed_positions(seqs, args.exclude_bed)
        print(f"   Excluded {n_excl:,} position(s) listed in {args.exclude_bed}")

    print("Computing pairwise SNP distances …")
    dist, cov, n_var = snp_distance_matrix(seqs)
    del seqs

    annot, _ = load_annotation(args.annotation, names)

    # ---- distance matrix ----
    out = args.output_dir
    pd.DataFrame(dist, index=names, columns=names).to_csv(
        os.path.join(out, "TB_SNP_Distance_Matrix.csv"))
    print("✅ TB_SNP_Distance_Matrix.csv")

    # ---- clusters ----
    clusters, _ = single_linkage_clusters(dist, names, thr)
    cluster_of = {m: cid for cid, members in clusters.items() for m in members}
    n_clustered = len(cluster_of)
    print(f"Found {len(clusters)} cluster(s) at <={thr} SNPs "
          f"({n_clustered} of {n} isolates clustered)")

    # ---- how much of this depends on the threshold ----
    # The clustering rate is the headline number of a transmission study, and
    # the threshold it rests on is a convention, not a measurement.  Reporting
    # the rate across a range shows whether the chosen cut sits on a plateau
    # (the result is robust to it) or on a cliff (the rate is an artefact of
    # it).  Each extra point is one connected-components pass over a boolean
    # matrix that is already in memory, so this is free next to the distances.
    grid = sorted({0, 2, 5, 8, 10, 12, 15, 20, 25, 30, 40, 50,
                   int(thr), int(prob)})
    sens = []
    for t in grid:
        cl_t, _ = single_linkage_clusters(dist, names, t)
        in_cl = sum(len(v) for v in cl_t.values())
        sens.append({
            "Threshold_SNP": t,
            "Clusters": len(cl_t),
            "Isolates_clustered": in_cl,
            "Percent_clustered": round(100.0 * in_cl / n, 1) if n else 0.0,
            "Largest_cluster": max((len(v) for v in cl_t.values()), default=0),
            "Used_as": ("recent" if t == int(thr)
                        else "probable" if t == int(prob) else ""),
        })
    pd.DataFrame(sens).to_csv(
        os.path.join(out, "TB_Cluster_Threshold_Sensitivity.csv"), index=False)
    print("✅ TB_Cluster_Threshold_Sensitivity.csv")
    at = {r["Threshold_SNP"]: r for r in sens}
    shown = [t for t in sorted({5, 10, int(thr), 15, 20, 30, int(prob)}) if t in at]
    # The cluster count matters as much as the rate: a rate that rises while
    # the count holds means singletons being absorbed; a rate that rises while
    # the count falls means separate groups being merged into one.  Printing
    # only the rate hides which of the two is happening.
    print("   threshold sensitivity (SNPs: clusters / isolates clustered):")
    print("     " + "  ".join(
        f"<={t}: {at[t]['Clusters']}/{at[t]['Isolates_clustered']}"
        f" ({at[t]['Percent_clustered']}%)" for t in shown))
    # Is the chosen cut inside a stable region?
    # The rate rises at ANY looser cut, simply because more pairs fall under
    # it, so the rate says nothing about whether the threshold is well chosen.
    # The quantity that does is the largest cluster: a span over which it does
    # not move means loosening the cut only absorbs isolates, leaving the
    # cluster structure intact.  Where it starts to inflate while the cluster
    # count falls, single linkage has begun chaining separate groups together
    # -- the known failure mode of single linkage, and the point past which a
    # "cluster" stops meaning a transmission group.
    order = [r["Threshold_SNP"] for r in sens]
    base = at[int(thr)]["Largest_cluster"]
    i0 = order.index(int(thr))
    lo = hi = i0
    while lo > 0 and at[order[lo - 1]]["Largest_cluster"] == base:
        lo -= 1
    while hi < len(order) - 1 and at[order[hi + 1]]["Largest_cluster"] == base:
        hi += 1
    if hi > lo:
        print(f"     largest cluster stays {base} from <={order[lo]} to "
              f"<={order[hi]} SNPs — in that span a looser cut only absorbs "
              f"isolates, it does not merge clusters")
    chain = next((r for r in sens
                  if r["Threshold_SNP"] > order[hi]
                  and r["Largest_cluster"] > max(base, 0.10 * n)), None)
    if chain is not None:
        print(f"     by <={chain['Threshold_SNP']} SNPs the largest cluster is "
              f"{chain['Largest_cluster']} ({round(100.0 * chain['Largest_cluster'] / n)}%"
              f" of the cohort) — single linkage is chaining groups together "
              f"beyond this point")

    rows = []
    for s in names:
        row = {"Isolate": s,
               "Cluster": f"C{cluster_of[s]}" if s in cluster_of else "",
               "Clustered": "yes" if s in cluster_of else "no"}
        for col in annot.columns:
            row[col] = annot.loc[s, col]
        rows.append(row)
    pd.DataFrame(rows).to_csv(os.path.join(out, "TB_Cluster_Assignments.csv"),
                              index=False)
    print("✅ TB_Cluster_Assignments.csv")

    index_of = {s: i for i, s in enumerate(names)}
    summary = []
    for cid in sorted(clusters):
        members = clusters[cid]
        idx = [index_of[m] for m in members]
        sub = dist[np.ix_(idx, idx)]
        intra = sub[np.triu_indices(len(idx), k=1)]
        rec = {"Cluster": f"C{cid}", "Size": len(members),
               "Min_SNP": int(intra.min()), "Max_SNP": int(intra.max()),
               "Median_SNP": float(np.median(intra))}
        for col in annot.columns:
            vals = [annot.loc[m, col] for m in members]
            counts = Counter(vals)
            rec[col] = "; ".join(f"{k} (n={v})" for k, v in counts.most_common())
        rec["Members"] = "; ".join(members)
        summary.append(rec)
    pd.DataFrame(summary).to_csv(os.path.join(out, "TB_Cluster_Summary.csv"),
                                 index=False)
    print("✅ TB_Cluster_Summary.csv")

    # ---- close pairs ----
    iu = np.triu_indices(n, k=1)
    pair_d = dist[iu]
    sel = np.flatnonzero(pair_d <= prob)
    pairs = pd.DataFrame({
        "Isolate_1": [names[iu[0][k]] for k in sel],
        "Isolate_2": [names[iu[1][k]] for k in sel],
        "SNP_distance": pair_d[sel],
        "Link": ["recent" if pair_d[k] <= thr else "probable" for k in sel],
    }).sort_values("SNP_distance")
    for col in annot.columns:
        pairs[f"{col}_1"] = [annot.loc[s, col] for s in pairs["Isolate_1"]]
        pairs[f"{col}_2"] = [annot.loc[s, col] for s in pairs["Isolate_2"]]
    pairs.to_csv(os.path.join(out, "TB_Close_Pairs.csv"), index=False)
    print(f"✅ TB_Close_Pairs.csv ({len(pairs)} pair(s) at <={prob} SNPs)")

    # ---- text report ----
    low_cov = [names[i] for i in range(n) if cov[i] < args.min_shared]
    report = os.path.join(out, "TB_Clustering_Report.txt")
    with open(report, "w") as fh:
        fh.write("TB-Genomica — SNP clustering report\n")
        fh.write("=" * 46 + "\n\n")
        fh.write(f"Input              : {args.fasta}\n")
        fh.write(f"Annotation         : {args.annotation or '(none)'}\n")
        fh.write(f"Isolates           : {n}\n")
        fh.write(f"Variable sites     : {n_var:,}\n")
        fh.write(f"Cluster threshold  : <= {thr} SNPs\n")
        fh.write(f"Probable threshold : <= {prob} SNPs\n\n")
        fh.write(f"Clusters           : {len(clusters)}\n")
        fh.write(f"Isolates clustered : {n_clustered} ({100*n_clustered/n:.1f}%)\n")
        if clusters:
            sizes = [len(v) for v in clusters.values()]
            fh.write(f"Cluster sizes      : {', '.join(map(str, sorted(sizes, reverse=True)))}\n")
            fh.write(f"Largest cluster    : {max(sizes)} isolates\n")
        off = pair_d
        fh.write(f"\nPairwise distances : median {np.median(off):.0f}, "
                 f"range {off.min()}-{off.max()} SNPs\n")
        if low_cov:
            fh.write(f"\nWARNING: {len(low_cov)} isolate(s) share less than "
                     f"{args.min_shared:.0%} of variable sites with the others "
                     f"(high N content); their distances are underestimates:\n")
            for s in low_cov:
                fh.write(f"  - {s} ({cov[names.index(s)]:.0%} comparable)\n")
        fh.write("\nCluster detail\n--------------\n")
        for rec in summary:
            fh.write(f"{rec['Cluster']}  n={rec['Size']}  "
                     f"SNPs {rec['Min_SNP']}-{rec['Max_SNP']} "
                     f"(median {rec['Median_SNP']:.0f})\n")
            for col in annot.columns:
                fh.write(f"    {col}: {rec[col]}\n")
            fh.write(f"    Members: {rec['Members']}\n\n")
    print("✅ TB_Clustering_Report.txt")
    if low_cov:
        print(f"⚠ {len(low_cov)} isolate(s) have little comparable sequence — see the report")

    # ---- figures ----
    print("Drawing figures …")
    plot_heatmap(dist, names, annot, clusters, thr, heat_max,
                 os.path.join(out, "TB_SNP_Heatmap_Clustering"),
                 label_prefix=args.label_prefix, n_variable=n_var)
    print("✅ TB_SNP_Heatmap_Clustering.{pdf,png,svg}")
    plot_dendrogram_only(dist, names, clusters, thr,
                         os.path.join(out, "TB_Clustering_Dendrogram"),
                         label_prefix=args.label_prefix)
    print("✅ TB_Clustering_Dendrogram.{pdf,png}")

    print(f"\nAll files → {out}")


if __name__ == "__main__":
    sys.exit(main())
