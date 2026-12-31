#!/usr/bin/env python3
# =========================================================================
# tb_figures.py — publication figures for TB transmission analysis
# Font sizes and labels increased for manuscript readability
# =========================================================================
import os
import numpy as np
import networkx as nx
import matplotlib
matplotlib.use("Agg")  # non-interactive backend: we only save figures, never plt.show()
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection
from scipy.cluster.hierarchy import linkage, dendrogram, optimal_leaf_ordering, to_tree
from scipy.spatial.distance import squareform
import shutil
import subprocess

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 1.0,
    "text.color": "#1F2937",
    "font.size": 12,
    "axes.labelsize": 14,
    "axes.titlesize": 16,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "legend.fontsize": 12,
})

DR_COLORS = {
    "MDR-TB": "#B4595C", "Pre-XDR-TB": "#D3A03D", "XDR-TB": "#8677B0",
    "RR-TB": "#5A82A0", "HR-TB": "#6E9482", "Susceptible": "#ABAFB8", "Other": "#8B9AAB",
}
NODE_EDGE_COLOR = "#33394A"
EDGE_COLOR_RECENT = "#9C4E52"
EDGE_COLOR_PROBABLE = "#D2A66E"
EDGE_COLOR_MST = "#C7CCD4"
PANEL_EDGE = "#D6DAE1"
PANEL_FACE = "#FBFCFD"
TITLE_GREY = "#374151"
UNCLUSTERED_COLOR = "#B0B7C3"
CLUSTER_PALETTE = [
    "#C1544C", "#4C78A8", "#59A14F", "#B279A2", "#E2A63D",
    "#76B7B2", "#9C755F", "#D67AB1", "#7F7F7F", "#B6992D",
    "#5F9EA0", "#A85752", "#6A6FA0", "#4E9F50", "#C97E3E",
    "#5B8FA8", "#8B6BAE", "#C3705B", "#3E8E7E", "#A45C8C",
]


# A PDF page cannot exceed 14400 pt (200 in) and Cairo's PNG surface stops
# near 32767 px, so a canvas that grows linearly with the cohort fails
# outright somewhere past 600 isolates.  Every figure here is capped, and
# once a row is too thin to hold readable text the text is dropped rather
# than shrunk into a grey smear.
MAX_CANVAS_IN = 170.0
ROW_IN = 0.34          # vertical room one isolate gets while there is room
MIN_TEXT_PT = 7.0      # below this, per-isolate text is dropped


def _row_scale(fig_h_in, n):
    """Points of height per isolate, and the factor to scale type by."""
    row_pt = fig_h_in * 72.0 / max(n, 1)
    return row_pt, min(1.0, row_pt / (ROW_IN * 72.0))


def _save_all(fig, out_path_base, dpi=300):
    """Write the four formats, capping PNG dpi to Cairo's surface limit.

    A tall figure at a fixed dpi silently breaks: 170 in x 300 dpi is
    51,000 px and Cairo's PNG surface stops near 32,767, so the raster
    write fails while the vector formats succeed.  Cap it instead, and
    say so.
    """
    w_in, h_in = fig.get_size_inches()
    # two limits, not one: the long edge must clear Cairo's surface, and the
    # total pixel count must clear the RAM budget -- a 13,000 x 13,500 px
    # network figure is 176 megapixels and about 700 MB while it is written.
    dpi_png = int(min(dpi,
                      14000.0 / max(w_in, h_in, 1.0),
                      (130.0e6 / max(w_in * h_in, 1.0)) ** 0.5))
    dpi_png = max(dpi_png, 50)
    if dpi_png < dpi:
        print(f"   [info] {os.path.basename(out_path_base)}: PNG dpi {dpi} -> "
              f"{dpi_png} so the {w_in:.0f}x{h_in:.0f} in canvas stays inside "
              f"Cairo's limit (PDF/SVG/EPS are vector and unaffected)")
    for ext in ("pdf", "png", "svg", "eps"):
        try:
            fig.savefig(f"{out_path_base}.{ext}",
                        dpi=dpi_png if ext == "png" else dpi,
                        bbox_inches="tight", facecolor="white")
        except Exception as exc:                      # one bad format, not all four
            print(f"   [warning] {os.path.basename(out_path_base)}.{ext} "
                  f"could not be written: {exc}")
    plt.close(fig)


def cluster_color(rank):
    return CLUSTER_PALETTE[rank % len(CLUSTER_PALETTE)]


def get_node_color(n, metadata):
    dr = metadata.loc[n, "drtype"] if n in metadata.index else "Susceptible"
    return DR_COLORS.get(dr, "#ABAFB8")


def get_dr_type(n, metadata):
    return metadata.loc[n, "drtype"] if n in metadata.index else "Susceptible"


def present_dr_legend(node_list, metadata):
    present = {metadata.loc[n, "drtype"] for n in node_list if n in metadata.index}
    return [mpatches.Patch(facecolor=col, edgecolor="none", label=dr)
            for dr, col in DR_COLORS.items() if dr in present]


def simple_label(n, label_prefix=""):
    return n[len(label_prefix):] if label_prefix and n.startswith(label_prefix) else n


def get_metadata_tag(n, metadata):
    if n not in metadata.index:
        return ""
    lineage = str(metadata.loc[n, "main_lineage"]).replace(";", "/").replace("lineage", "L")
    family = metadata.loc[n, "Family"] if "Family" in metadata.columns else None
    if family is not None and str(family) not in ("nan", "NA", "None"):
        return f"{lineage} · {family}"
    return lineage


# ======================================================================
# FIGURE 1 — Cluster small-multiples
# ======================================================================
def plot_cluster_small_multiples(G, clusters, sorted_cids, metadata, snp_recent,
                                  snp_probable, n_samples, clustered_nodes,
                                  out_path_base, label_prefix="", dpi=400):
    rank_of_cid = {cid: i for i, cid in enumerate(sorted_cids)}
    n_cl = len(sorted_cids)

    # Grid shape: take the one that wastes the fewest cells, breaking ties
    # toward a landscape page.  The old fixed ladder put 10 clusters in a
    # 4-wide grid -- three rows with two cells empty -- where 5 wide is two
    # full rows.
    # with many clusters a 6-wide grid becomes a tall ribbon; widen it
    max_cols = 6 if n_cl <= 12 else (8 if n_cl <= 40 else 12)
    best = None
    for c in range(1, max(n_cl, 1) + 1):
        if c > max_cols:
            break
        r = int(np.ceil(n_cl / c)) if n_cl else 1
        score = (r * c - n_cl, abs((c / max(r, 1)) - 1.6))
        if best is None or score < best[0]:
            best = (score, c, r)
    ncols, nrows = (best[1], best[2]) if best else (1, 1)

    # Lay each cluster out first, then size the grid cell to the LARGEST
    # panel.  Previously the cell was a fixed 13.5 x 11.5 while a panel box
    # ran to +/-(layout scale + 3.6) = 15.2 across, so every panel was wider
    # and much taller than the cell it sat in and the boxes overlapped each
    # other -- cluster 5's panel landed on top of clusters 1 and 2.
    local_pos = {}
    for cid in sorted_cids:
        nodes = clusters[cid]
        sub = G.subgraph(nodes)
        k = len(nodes)
        if k == 2:
            local = {nodes[0]: np.array([-2.8, 0.0]), nodes[1]: np.array([2.8, 0.0])}
        elif k <= 8:
            local = nx.circular_layout(sub, scale=3.6)
        else:
            local = nx.spring_layout(sub, scale=4.4, seed=42, k=1.0)
        local_pos[cid] = {n: np.asarray(p, dtype=float) for n, p in local.items()}

    PAD, TITLE_H = 4.8, 2.8
    reach = 1.0
    for lp in local_pos.values():
        for p in lp.values():
            reach = max(reach, abs(p[0]), abs(p[1]))
    half = reach + PAD
    CELL_W = 2 * half + 1.8
    CELL_H = 2 * half + TITLE_H + 1.4

    pos = {}
    panel_box = {}
    for idx, cid in enumerate(sorted_cids):
        r, c = divmod(idx, ncols)
        cx, cy = c * CELL_W, -r * CELL_H
        for node, p in local_pos[cid].items():
            pos[node] = np.array([cx + p[0], cy + p[1]])
        # every panel the same size, so box area never implies cluster size
        panel_box[cid] = (cx - half, cy - half, cx + half, cy + half)

    total_w, total_h = ncols * CELL_W, nrows * CELL_H
    scale = min(34.0 / total_w, MAX_CANVAS_IN / total_h, 0.6)
    fig_w = max(14.0, total_w * scale)
    fig_h = max(9.0, total_h * scale + 2.4)
    # inches each panel ends up with: below about an inch and a half there is
    # no room for SNP numbers, and below an inch none for sample IDs either
    panel_in = CELL_W * scale
    show_edge_labels = panel_in >= 1.6
    show_node_labels = panel_in >= 1.1
    if not show_edge_labels:
        print(f"   [info] {n_cl} clusters: {panel_in:.2f} in per panel, so SNP "
              f"distances are left off (they are in TB_SNP_Distance_Matrix.csv)")
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.axis("off")
    ax.set_aspect("equal")

    for cid in sorted_cids:
        nodes = clusters[cid]
        x0, y0, x1, y1 = panel_box[cid]
        ax.add_patch(FancyBboxPatch(
            (x0, y0), x1 - x0, y1 - y0,
            boxstyle="round,pad=0.25,rounding_size=0.9",
            linewidth=1.2, edgecolor=PANEL_EDGE, facecolor=PANEL_FACE, zorder=0,
        ))
        ax.text(
            (x0 + x1) / 2, y1 + 0.70,
            f"Cluster {rank_of_cid[cid] + 1}  (n={len(nodes)})",
            ha="center", va="bottom", fontsize=15 if n_cl > 24 else 17,
            fontweight="bold", color="#1F2937",
        )

    probable = [(u, v) for u, v, d in G.edges(data=True)
                if snp_recent < d["snp"] <= snp_probable]
    recent = [(u, v) for u, v, d in G.edges(data=True) if d["snp"] <= snp_recent]
    if probable:
        nx.draw_networkx_edges(G, pos, edgelist=probable, edge_color=EDGE_COLOR_PROBABLE,
                               width=2.4, style="dashed", ax=ax, alpha=0.85)
    if recent:
        nx.draw_networkx_edges(G, pos, edgelist=recent, edge_color=EDGE_COLOR_RECENT,
                               width=3.0, ax=ax, alpha=0.9)

    edge_labels = {(u, v): str(int(d["snp"])) for u, v, d in G.edges(data=True)}
    if edge_labels and show_edge_labels:
        nx.draw_networkx_edge_labels(
            G, pos, edge_labels=edge_labels, font_size=13 if n_cl > 24 else 15, ax=ax,
            font_weight="bold", rotate=False,   # upright, not along the edge
            label_pos=0.5,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.95),
        )

    node_size = 2200 if n_cl > 24 else 2800
    nx.draw_networkx_nodes(
        G, pos, node_size=node_size,
        node_color=[get_node_color(n, metadata) for n in G.nodes()],
        edgecolors=NODE_EDGE_COLOR, linewidths=1.6, ax=ax,
    )
    # An 8-character sample ID is wider than the node it was being centred
    # in, so the text ran past the circle and sat dark-on-dark.  Put it just
    # under the node with a white halo instead.
    node_r_pt = float(np.sqrt(node_size / np.pi))
    lab_fs = 13 if n_cl > 24 else 15
    centre_of = {}
    for cid in sorted_cids:
        x0, y0, x1, y1 = panel_box[cid]
        for n in clusters[cid]:
            centre_of[n] = ((x0 + x1) / 2.0, (y0 + y1) / 2.0)
    for n in (G.nodes() if show_node_labels else []):
        # push each label away from the middle of its own panel, so labels
        # fan outward instead of stacking in the centre of a ring layout
        cx0, cy0 = centre_of.get(n, (pos[n][0], pos[n][1] + 1.0))
        vx, vy = pos[n][0] - cx0, pos[n][1] - cy0
        norm = float(np.hypot(vx, vy))
        if norm < 1e-6:
            vx, vy, norm = 0.0, -1.0, 1.0
        ux, uy = vx / norm, vy / norm
        d = node_r_pt + 6.0
        ha = "center" if abs(ux) < 0.45 else ("left" if ux > 0 else "right")
        va = "center" if abs(uy) < 0.45 else ("bottom" if uy > 0 else "top")
        t = ax.annotate(
            simple_label(n, label_prefix), xy=pos[n],
            xytext=(ux * d, uy * d), textcoords="offset points",
            ha=ha, va=va, fontsize=lab_fs, fontweight="bold",
            color="#111827", zorder=6,
        )
        t.set_path_effects([pe.withStroke(linewidth=3.2, foreground="white", alpha=0.96)])

    legend_patches = present_dr_legend(G.nodes(), metadata)
    edge_handles = [
        Line2D([0], [0], color=EDGE_COLOR_RECENT, lw=3.0, label=f"≤ {snp_recent} SNPs (recent)"),
    ]
    if probable:   # only key the dashed style when a dashed edge is drawn
        edge_handles.append(
            Line2D([0], [0], color=EDGE_COLOR_PROBABLE, lw=2.4, ls="--",
                   label=f"≤ {snp_probable} SNPs (probable)"))
    leg = fig.legend(
        handles=legend_patches + edge_handles, loc="lower center", bbox_to_anchor=(0.5, 0.005),
        ncol=min(len(legend_patches) + 2, 6), fontsize=19, frameon=True, fancybox=False,
        edgecolor=PANEL_EDGE, facecolor="white", handlelength=2.6, handleheight=1.6,
        columnspacing=1.8, borderpad=1.0, labelspacing=0.8,
    )
    leg.get_frame().set_linewidth(1.0)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.96, bottom=0.10)
    _save_all(fig, out_path_base, dpi)


# ======================================================================
# FIGURE 2 — Genome-wide MST
# ======================================================================
def _graphviz_tree_layout(graph, weight_attr="layout_w"):
    exe = shutil.which("neato") or shutil.which("sfdp")
    if exe is None:
        return None
    node_id = {n: f"n{i}" for i, n in enumerate(graph.nodes())}
    lines = ["graph G {", 'overlap="false";', 'sep="+25";', "splines=line;",
             'node [shape=point, width=0.01, label=""];']
    for u, v, d in graph.edges(data=True):
        length = max(0.40, float(d.get(weight_attr, 1.0)) * 0.55)
        lines.append(f'{node_id[u]} -- {node_id[v]} [len={length:.3f}];')
    lines.append("}")
    try:
        result = subprocess.run([exe, "-Tplain"], input="\n".join(lines),
                                capture_output=True, text=True, timeout=60)
        if result.returncode != 0:
            return None
        id_to_name = {v: k for k, v in node_id.items()}
        pos = {}
        for line in result.stdout.splitlines():
            parts = line.split()
            if parts and parts[0] == "node":
                name = id_to_name.get(parts[1])
                if name is not None:
                    pos[name] = np.array([float(parts[2]), float(parts[3])])
        return pos if len(pos) == graph.number_of_nodes() else None
    except Exception:
        return None


def _separate_all_nodes(pos, min_sep, iterations=400):
    """Push every pair of nodes at least min_sep apart.

    _separate_cluster_members spaces members of the SAME cluster, so two
    different clusters that the layout dropped on one spot stay there -- which
    is how 203_S17 came to sit on top of 503_S76 and 802_S131 on 224_S31,
    hiding a node of one cluster behind a node of another.  This relaxes every
    pair, clustered or not, and leaves the overall layout intact because it
    only ever moves nodes that are actually too close.
    """
    keys = list(pos)
    if len(keys) < 2:
        return pos
    P = np.array([np.asarray(pos[k], dtype=float) for k in keys])
    for _ in range(iterations):
        d = P[:, None, :] - P[None, :, :]
        dist = np.hypot(d[..., 0], d[..., 1])
        np.fill_diagonal(dist, np.inf)
        i_idx, j_idx = np.where(dist < min_sep)
        pairs = [(i, j) for i, j in zip(i_idx, j_idx) if i < j]
        if not pairs:
            break
        for i, j in pairs:
            v = P[i] - P[j]
            r = float(np.hypot(v[0], v[1]))
            if r < 1e-9:                      # exactly coincident: pick a direction
                ang = 2.0 * np.pi * (((i * 7 + j * 13) % 360) / 360.0)
                v = np.array([np.cos(ang), np.sin(ang)])
                r = 1.0
            step = (min_sep - r) * 0.55 / r
            P[i] = P[i] + v * step
            P[j] = P[j] - v * step
    return {k: P[i] for i, k in enumerate(keys)}


def _declutter_labels(fig, texts, iterations=300, pad=2.0):
    """Nudge annotation labels apart until their drawn boxes stop overlapping.

    Measured from the renderer rather than estimated, because a label's width
    depends on the font and the string, and the whole point is the cases where
    an estimate would be wrong.  Boxes are relaxed in memory and the offsets
    applied once, so this costs one extra draw, not one per iteration.
    """
    if len(texts) < 2:
        return 0
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    boxes, offs = [], []
    for t in texts:
        bb = t.get_window_extent(renderer=rend)
        boxes.append([bb.x0, bb.y0, bb.width, bb.height])
        xy = t.get_position()
        offs.append([float(xy[0]), float(xy[1])])
    B = np.array(boxes, dtype=float)
    dy_total = np.zeros(len(texts))
    for _ in range(iterations):
        moved = False
        for i in range(len(B)):
            for j in range(i + 1, len(B)):
                ax0, ay0, aw, ah = B[i]
                bx0, by0, bw, bh = B[j]
                if (ax0 < bx0 + bw + pad and bx0 < ax0 + aw + pad
                        and ay0 < by0 + bh + pad and by0 < ay0 + ah + pad):
                    push = 1.0 if (ay0 + ah / 2) >= (by0 + bh / 2) else -1.0
                    B[i][1] += push * 1.5
                    B[j][1] -= push * 1.5
                    dy_total[i] += push * 1.5
                    dy_total[j] -= push * 1.5
                    moved = True
        if not moved:
            break
    nudged = 0
    for t, off, dy in zip(texts, offs, dy_total):
        if abs(dy) > 0.5:
            t.set_position((off[0], off[1] + dy))   # offset points
            nudged += 1
    return nudged


def _separate_cluster_members(pos, clusters, sorted_cids, min_sep):
    pos = {k: np.array(v, dtype=float) for k, v in pos.items()}
    for cid in sorted_cids:
        members = list(clusters[cid])
        k = len(members)
        if k < 2:
            continue
        pts = np.array([pos[m] for m in members])
        centroid = pts.mean(axis=0)
        if k == 2:
            pos[members[0]] = centroid + np.array([-min_sep / 2, 0.0])
            pos[members[1]] = centroid + np.array([min_sep / 2, 0.0])
            continue
        for _ in range(40):
            moved = False
            for i in range(k):
                for j in range(i + 1, k):
                    delta = pos[members[j]] - pos[members[i]]
                    dist = np.linalg.norm(delta)
                    if dist < 1e-9:
                        angle = 2 * np.pi * i / k
                        delta = np.array([np.cos(angle), np.sin(angle)]) * 1e-3
                        dist = np.linalg.norm(delta)
                    if dist < min_sep:
                        push = (min_sep - dist) / 2.0
                        direction = delta / dist
                        pos[members[i]] = pos[members[i]] - direction * push
                        pos[members[j]] = pos[members[j]] + direction * push
                        moved = True
            if not moved:
                break
        new_cent = np.mean([pos[m] for m in members], axis=0)
        shift = centroid - new_cent
        for m in members:
            pos[m] = pos[m] + shift
    return pos


def plot_mst_overview(dist_matrix, names, metadata, clusters, sorted_cids,
                        out_path_base, label_prefix="", snp_recent=12,
                        snp_probable=50, dpi=300):
    from scipy.sparse.csgraph import minimum_spanning_tree

    rank_of_cid = {cid: i for i, cid in enumerate(sorted_cids)}
    n_samples = len(names)
    isolate_to_cluster = {}
    for cid, members in clusters.items():
        for m in members:
            isolate_to_cluster[m] = rank_of_cid[cid]
    clustered_set = set(isolate_to_cluster)

    # Name -> index for looking up pairwise distances (not only MST edges)
    name_index = {n: i for i, n in enumerate(names)}

    EPS = 1e-3
    dm = dist_matrix.astype(float).copy()
    off_diag = ~np.eye(n_samples, dtype=bool)
    dm[off_diag] += EPS
    mst = minimum_spanning_tree(dm).tocoo()

    T = nx.Graph()
    T.add_nodes_from(names)
    for i, j, w in zip(mst.row, mst.col, mst.data):
        snp = max(0, int(round(w - EPS)))
        T.add_edge(names[i], names[j], snp=snp)
    for u, v, d in T.edges(data=True):
        d["layout_w"] = float(np.sqrt(d["snp"] + 1.0))

    pos = _graphviz_tree_layout(T)
    if pos is None:
        try:
            pos = nx.kamada_kawai_layout(T, weight="layout_w")
        except Exception:
            pos = nx.spring_layout(T, weight="layout_w", seed=42, k=0.55, iterations=400)

    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    span = max(xs.max() - xs.min(), ys.max() - ys.min()) or 1.0

    # Separate cluster members more so SNP labels fit between them
    min_sep = 0.080 * span
    if sorted_cids:
        pos = _separate_cluster_members(pos, clusters, sorted_cids, min_sep)
    # ...then keep every node clear of every other, across clusters too
    pos = _separate_all_nodes(pos, 0.045 * span)

    xs = np.array([p[0] for p in pos.values()])
    ys = np.array([p[1] for p in pos.values()])
    xspan = (xs.max() - xs.min()) or 1.0
    yspan = (ys.max() - ys.min()) or 1.0

    # 107 labelled nodes on a 20 in canvas is what packs the clusters into
    # unreadable knots; give the layout the room its own spread asks for.
    fig_w = float(np.clip(13 + n_samples * 0.17, 14, 32))
    fig_h = float(np.clip(fig_w * max(0.70, min(1.15, yspan / xspan)), 12, 30))
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    ax.axis("off")
    ax.set_aspect("equal")

    backbone, recent_e, probable_e = [], [], []
    for u, v, d in T.edges(data=True):
        s = d["snp"]
        if s <= snp_recent:
            recent_e.append((u, v))
        elif s <= snp_probable:
            probable_e.append((u, v))
        else:
            backbone.append((u, v))

    if backbone:
        nx.draw_networkx_edges(T, pos, edgelist=backbone, edge_color=EDGE_COLOR_MST,
                               width=1.2, ax=ax, alpha=0.70)
    if probable_e:
        nx.draw_networkx_edges(T, pos, edgelist=probable_e, edge_color=EDGE_COLOR_PROBABLE,
                               width=3.4, ax=ax, alpha=0.92)
    if recent_e:
        nx.draw_networkx_edges(T, pos, edgelist=recent_e, edge_color=EDGE_COLOR_RECENT,
                               width=4.0, ax=ax, alpha=0.95)

    # Also draw explicit short edges between every clustered pair using the
    # TRUE pairwise SNP distance (not only MST edge), so the difference is
    # always visible even if the MST path between them is indirect.
    cluster_pair_labels = {}
    for cid, members in clusters.items():
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                a, b = members[i], members[j]
                true_snp = int(dist_matrix[name_index[a], name_index[b]])
                # Draw a dedicated edge if not already an MST edge
                if not T.has_edge(a, b):
                    ax.plot(
                        [pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]],
                        color=EDGE_COLOR_RECENT if true_snp <= snp_recent else EDGE_COLOR_PROBABLE,
                        linewidth=3.6, solid_capstyle="round", zorder=2, alpha=0.9,
                    )
                cluster_pair_labels[(a, b)] = true_snp

    # Large, clear SNP labels on clustered pairs
    for (a, b), snp in cluster_pair_labels.items():
        mx = (pos[a][0] + pos[b][0]) / 2
        my = (pos[a][1] + pos[b][1]) / 2
        ax.text(
            mx, my, str(snp),
            ha="center", va="center", fontsize=14, fontweight="bold",
            color="#111827", zorder=7,
            bbox=dict(boxstyle="round,pad=0.30", fc="white", ec=EDGE_COLOR_RECENT,
                      lw=1.5, alpha=0.96),
        )

    # Labels on other transmission-relevant MST edges (not intra-cluster)
    other_tx = {}
    for u, v, d in T.edges(data=True):
        if d["snp"] <= snp_probable:
            if (u, v) in cluster_pair_labels or (v, u) in cluster_pair_labels:
                continue
            other_tx[(u, v)] = str(int(d["snp"]))
    if other_tx:
        nx.draw_networkx_edge_labels(
            T, pos, edge_labels=other_tx, font_size=10, ax=ax,
            font_weight="bold", font_color="#374151",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.90),
        )

    unclustered = [n for n in names if n not in clustered_set]
    clustered = [n for n in names if n in clustered_set]

    if unclustered:
        nx.draw_networkx_nodes(
            T, pos, nodelist=unclustered, node_size=620,
            node_color=UNCLUSTERED_COLOR, edgecolors="#8B93A1",
            linewidths=1.1, ax=ax, alpha=0.95,
        )
    if clustered:
        c_colors = [cluster_color(isolate_to_cluster[n]) for n in clustered]
        nx.draw_networkx_nodes(
            T, pos, nodelist=clustered, node_size=1800,
            node_color=c_colors, edgecolors="white",
            linewidths=2.6, ax=ax,
        )

    label_texts = []
    for n in clustered:
        rank = isolate_to_cluster[n]
        members = clusters[sorted_cids[rank]]
        if len(members) == 2:
            other = members[0] if members[1] == n else members[1]
            if pos[n][0] <= pos[other][0]:
                offset, ha, va = (-16, 0), "right", "center"
            else:
                offset, ha, va = (16, 0), "left", "center"
        else:
            # away from the cluster's own centroid, so three or more members
            # do not stack their labels on top of each other
            mx = float(np.mean([pos[m][0] for m in members]))
            my = float(np.mean([pos[m][1] for m in members]))
            vx, vy = pos[n][0] - mx, pos[n][1] - my
            norm = float(np.hypot(vx, vy)) or 1.0
            ux, uy = vx / norm, vy / norm
            offset = (ux * 20.0, uy * 20.0)
            ha = "center" if abs(ux) < 0.45 else ("left" if ux > 0 else "right")
            va = "center" if abs(uy) < 0.45 else ("bottom" if uy > 0 else "top")
        txt = ax.annotate(
            simple_label(n, label_prefix),
            xy=pos[n], xytext=offset, textcoords="offset points",
            fontsize=15, fontweight="bold", color="#111827",
            ha=ha, va=va, zorder=6,
        )
        txt.set_path_effects([pe.withStroke(linewidth=3.5, foreground="white", alpha=0.96)])
        label_texts.append(txt)

    # Past a few hundred isolates the unclustered labels are a grey smear and
    # they are what makes the clustered ones unreadable too.
    if n_samples > 250:
        print(f"   [info] {n_samples} isolates: labelling clustered isolates only "
              f"on the overview")
        unclustered_to_label = []
    else:
        unclustered_to_label = unclustered
    for n in unclustered_to_label:
        txt = ax.annotate(
            simple_label(n, label_prefix),
            xy=pos[n], xytext=(6, 5), textcoords="offset points",
            fontsize=11, fontweight="medium", color="#4B5563", zorder=5,
        )
        txt.set_path_effects([pe.withStroke(linewidth=2.5, foreground="white", alpha=0.90)])
        label_texts.append(txt)

    # Single legend, top-right — no cluster-number list, no title/subtitle
    edge_handles = [
        Line2D([0], [0], color=EDGE_COLOR_RECENT, lw=3.8,
               label=f"Recent (≤ {snp_recent} SNPs)"),
        Line2D([0], [0], color=EDGE_COLOR_PROBABLE, lw=3.2,
               label=f"Probable ({snp_recent + 1}–{snp_probable} SNPs)"),
        Line2D([0], [0], color=EDGE_COLOR_MST, lw=1.6,
               label="MST backbone"),
        mpatches.Patch(facecolor=UNCLUSTERED_COLOR, edgecolor="#8B93A1",
                       label="Unclustered isolate"),
    ]
    # Nodes are coloured one hue per cluster, but the legend carried a single
    # red "Clustered isolate" swatch -- so it told the reader something the
    # figure plainly contradicts.  Key every cluster with its own colour.
    cluster_handles = [
        mpatches.Patch(facecolor=cluster_color(r), edgecolor="white",
                       label=f"C{r + 1} (n={len(clusters[cid])})")
        for r, cid in enumerate(sorted_cids)
    ]
    leg = ax.legend(
        handles=edge_handles + cluster_handles, loc="upper right",
        fontsize=15, frameon=True, fancybox=False,
        ncol=2 if len(cluster_handles) > 6 else 1,
        edgecolor=PANEL_EDGE, facecolor="white",
        handlelength=2.4, handleheight=1.4, labelspacing=0.7, borderpad=0.95,
    )
    leg.get_frame().set_linewidth(1.0)

    fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.02)
    nudged = _declutter_labels(fig, label_texts)
    if nudged:
        print(f"   [info] {os.path.basename(out_path_base)}: nudged {nudged} overlapping label(s) apart")
    _save_all(fig, out_path_base, dpi)


# ======================================================================
# FIGURE 3 — Phylogenetic tree + metadata panel
# ======================================================================
def plot_phylogenetic_tree(dist_matrix, names, metadata, clusters, sorted_cids,
                             out_path_base, label_prefix="", snp_recent=12, dpi=300):
    rank_of_cid = {cid: i for i, cid in enumerate(sorted_cids)}
    n_samples = len(names)
    condensed_dist = squareform(dist_matrix)
    # Single linkage, not average: cutting a single-linkage tree at h gives
    # exactly the connected components of the <=h graph, which is how clusters
    # are defined in snp_clustering.py and transmission_dynamics.py.  With
    # average linkage the tree disagrees with the clusters drawn on it -- an
    # isolate joined to its cluster through one close link sits outside the
    # average-linkage group, so the same figure showed 28 clustered isolates
    # in its labels and 25 in its branches.
    Z = linkage(condensed_dist, method="single")
    Z = optimal_leaf_ordering(Z, condensed_dist)
    root_node = to_tree(Z)
    dendro = dendrogram(Z, no_plot=True)
    leaf_order = dendro["leaves"]
    ordered_names = [names[i] for i in leaf_order]

    isolate_to_cluster = {}
    for cid, members in clusters.items():
        for m in members:
            isolate_to_cluster[m] = rank_of_cid[cid]

    leaf_y = {leaf_order[i]: i for i in range(n_samples)}
    lines, node_snp_labels = [], []

    # A node's merge height is a property of the linkage, not a distance
    # between two genomes: printing it as "N SNPs" produced values like
    # "4.7 SNPs", which no pair of isolates can differ by, and "7.0 SNPs" for
    # a trio whose real pairwise distances are 4, 6 and 8.  Label each node
    # with the largest pairwise distance among the isolates below it instead
    # -- an integer, and one the reader can look up in TB_Close_Pairs.csv.
    cluster_leafsets = {frozenset(names.index(m) for m in members)
                        for members in clusters.values()}

    def subtree_diameter(node):
        leaves = node.pre_order(lambda x: x.id)
        if len(leaves) < 2:
            return 0, frozenset(leaves)
        sub = dist_matrix[np.ix_(leaves, leaves)]
        return int(round(float(sub.max()))), frozenset(leaves)

    def trace_tree(node):
        if node.is_leaf():
            return 0.0, leaf_y[node.id]
        lx, ly = trace_tree(node.left)
        rx, ry = trace_tree(node.right)
        x = node.dist / 2.0
        lines.append([(x, ly), (lx, ly)])
        lines.append([(x, ry), (rx, ry)])
        lines.append([(x, ly), (x, ry)])
        y = (ly + ry) / 2.0
        if node.dist > 0:
            diam, leafset = subtree_diameter(node)
            # Label a node when every isolate under it is within the recent
            # threshold of every other, and also when the node is exactly one
            # of the reported clusters -- so a cluster held together by a
            # single close link still shows its true spread.
            if diam <= snp_recent or leafset in cluster_leafsets:
                node_snp_labels.append(
                    (x, y, f"max {diam} SNP" + ("" if diam == 1 else "s")))
        return x, y

    root_x, _ = trace_tree(root_node)
    fig_h = min(MAX_CANVAS_IN, max(18.0, n_samples * ROW_IN))
    row_pt, k = _row_scale(fig_h, n_samples)
    show_rows = row_pt >= MIN_TEXT_PT

    def fs(base):
        return float(np.clip(base * k, 3.5, base))

    if not show_rows:
        print(f"   [info] {n_samples} isolates: only {row_pt:.1f} pt per row, so the "
              f"per-isolate text is left off this figure (the colour columns and "
              f"TB_Cluster_Summary.csv still carry it)")
    fig = plt.figure(figsize=(24, fig_h))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.5, 1.7], wspace=0.06)
    ax_tree = fig.add_subplot(gs[0])
    ax_meta = fig.add_subplot(gs[1])
    ax_tree.add_collection(LineCollection(lines, colors="#33394A", linewidths=1.6))

    for y_idx, name in enumerate(ordered_names):
        c_rank = isolate_to_cluster.get(name)
        if c_rank is not None:
            ax_tree.add_patch(Rectangle(
                (-1.0, y_idx - 0.4), root_x * 1.08, 0.8,
                facecolor=cluster_color(c_rank), alpha=0.14, zorder=0,
            ))

    ax_tree.scatter(
        [0] * n_samples, list(range(n_samples)),
        c=[get_node_color(names[i], metadata) for i in leaf_order],
        s=float(np.clip(140 * k * k, 8, 140)), zorder=4,
        edgecolors=NODE_EDGE_COLOR, linewidths=min(1.4, 1.4 * k),
    )
    for x, y, txt in node_snp_labels:
        ax_tree.text(
            x + root_x * 0.015, y, txt, va="center", ha="left",
            fontsize=fs(13), fontweight="bold", color=CLUSTER_PALETTE[0],
            bbox=dict(boxstyle="round,pad=0.22", fc="white",
                      ec=CLUSTER_PALETTE[0], lw=1.0, alpha=0.94), zorder=6,
        )

    ax_tree.set_ylim(-1, n_samples)
    ax_tree.set_xlim(root_x * 1.08, -(root_x * 0.05))
    ax_tree.invert_yaxis()
    ax_tree.set_xlabel("Pairwise SNP distance", fontsize=16, fontweight="bold", labelpad=10)
    
    for sp in ("top", "right", "left"):
        ax_tree.spines[sp].set_visible(False)
    ax_tree.spines["bottom"].set_color("#1F2937")
    ax_tree.spines["bottom"].set_linewidth(1.6)
    ax_tree.set_yticks([])
    ax_tree.tick_params(axis="x", labelsize=13)

    ax_meta.set_ylim(-1, n_samples)
    ax_meta.set_xlim(0, 10)
    ax_meta.invert_yaxis()
    ax_meta.axis("off")
    y_head = -1.9
    for x, label in [(0.2, "Isolate"), (2.8, "Resistance"), (6.2, "Lineage / family"), (8.8, "Cluster")]:
        ax_meta.text(x, y_head, label, fontsize=max(11.0, fs(15)),
                     fontweight="bold", color="#1F2937")
    ax_meta.plot([0, 10], [-0.85, -0.85], color="#9CA3AF", lw=1.4)

    for y_idx, idx in enumerate(leaf_order):
        sample = names[idx]
        dr = get_dr_type(sample, metadata)
        color = get_node_color(sample, metadata)
        tag = get_metadata_tag(sample, metadata)
        c_rank = isolate_to_cluster.get(sample)
        if show_rows:
            ax_meta.text(0.2, y_idx, simple_label(sample, label_prefix),
                         va="center", fontsize=fs(13), fontweight="bold", color="#1F2937")
        ax_meta.add_patch(FancyBboxPatch(
            (2.7, y_idx - 0.34), 2.7, 0.68, boxstyle="round,pad=0.08",
            facecolor=color, edgecolor="none", alpha=0.9,
        ))
        if show_rows:
            ax_meta.text(4.05, y_idx, dr, va="center", ha="center",
                         fontsize=fs(12), fontweight="bold", color="white")
            ax_meta.text(6.2, y_idx, tag or "—", va="center", fontsize=fs(12),
                         color="#374151")
        if c_rank is not None:
            ax_meta.add_patch(FancyBboxPatch(
                (8.7, y_idx - 0.34), 1.05, 0.68, boxstyle="round,pad=0.08",
                facecolor=cluster_color(c_rank), edgecolor="none",
            ))
            if show_rows:
                ax_meta.text(9.22, y_idx, f"C{c_rank + 1}", va="center", ha="center",
                             fontsize=fs(12), fontweight="bold", color="white")

    leg = ax_tree.legend(
        handles=present_dr_legend(names, metadata),
        loc="upper left", bbox_to_anchor=(0.0, 1.02),
        fontsize=13, title="Drug resistance", title_fontsize=14, frameon=True,
    )
    leg.get_frame().set_edgecolor(PANEL_EDGE)
    leg.get_frame().set_facecolor(PANEL_FACE)
    fig.subplots_adjust(left=0.06, right=0.97, top=0.91, bottom=0.05)
    _save_all(fig, out_path_base, dpi)
