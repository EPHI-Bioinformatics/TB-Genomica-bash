#!/usr/bin/env python3
"""The pipeline's own workflow diagram, for a paper's methods section.

What the analysis does, in order, with the tool behind each step.  The
structure is declared here rather than discovered, because it describes the
pipeline itself; what varies per run -- which optional callers were present,
and the tool versions -- is read from the run's log so the figure describes
the run that produced it.

Outputs (in --out-dir): pipeline_workflow.pdf and .svg
"""

import argparse
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import (FancyBboxPatch, PathPatch, Polygon,
                                Rectangle)
from matplotlib.path import Path

# (phase, colour, [row, ...]) where a row is [(step, tool, version key), ...]
# Boxes on one row run in parallel on the same inputs.
PHASE_COLOUR = {
    "Reads": "#2E6DA4",
    "Mapping and variants": "#8A5A2B",
    "Typing and resistance": "#6A4C93",
    "Virulence genes": "#0F7B8A",
    "Within-sample diversity": "#B4443A",
    "Phylogeny and transmission": "#2E7D46",
    "Reporting": "#44546A",
}

# (key, title, tool note, version key, sample_flow stage, phase).  The order is
# topological, which is what carries the running sample count down the graph.
NODES = [
    ("raw",  "Raw FASTQ reads", "one library per isolate", None,
     "Libraries sequenced", "Reads"),
    ("s01",  "Raw read stats", "counts and read lengths", None, None, "Reads"),
    ("s02",  "Read trimming", "fastp", "fastp",
     "Read trimming (fastp)", "Reads"),
    ("s02b", "Species screen", "Kraken2", "kraken2", None, "Reads"),
    ("s03",  "Trimmed read stats", "counts and read lengths", None, None,
     "Reads"),
    ("s04",  "Map and call variants", "Snippy, BWA-MEM", "snippy",
     "Variant calling (Snippy)", "Mapping and variants"),
    ("s05",  "Alignment quality", "Qualimap", "qualimap",
     "Mapping QC (Qualimap)", "Mapping and variants"),
    ("s05b", "Coverage and depth filter", "depth and breadth gates", None,
     "Coverage and depth filter", "Mapping and variants"),
    ("s06a", "TB-Profiler", "reads of the kept set", "tb-profiler",
     None, "Typing and resistance"),
    ("s06b", "Mykrobe", "reads of the kept set", "mykrobe", None,
     "Typing and resistance"),
    ("s06c", "tbtAMR", "reads of the kept set", "tbtamr", None,
     "Typing and resistance"),
    ("s07",  "Mask repeats and PE/PPE", "tb_variant_filter",
     "tb_variant_filter", None, "Mapping and variants"),
    ("s06d", "Three-caller concordance", "agreement per drug and mutation",
     None, None, "Typing and resistance"),
    ("s06e", "Resistance-gene coverage", "breadth at 10x per gene", None, None,
     "Typing and resistance"),
    ("s06f", "Virulence genes", "VFDB catalogue, variants, pN/pS", None, None,
     "Virulence genes"),
    ("s07b", "Mixed-infection screen", "heterozygous sites and barcodes", None,
     "Mixed-infection screen", "Within-sample diversity"),
    ("s08",  "Masked consensus genomes", "bcftools", "bcftools", None,
     "Phylogeny and transmission"),
    ("s09",  "Whole-genome alignment", "MAFFT", "mafft", None,
     "Phylogeny and transmission"),
    ("s10",  "Maximum-likelihood tree", "IQ-TREE", "iqtree3", None,
     "Phylogeny and transmission"),
    ("s12",  "SNP distances and clustering", "single linkage", None, None,
     "Phylogeny and transmission"),
    ("s13",  "Phylogeny figures", "annotated trees, ggtree", None, None,
     "Phylogeny and transmission"),
    ("s14",  "Transmission network", "clusters, timing, geography", None, None,
     "Phylogeny and transmission"),
    ("s11",  "Combined QC report", "MultiQC", "multiqc", None, "Reporting"),
    ("s15",  "Per-sample reports", "HTML and PDF per isolate", None, None,
     "Reporting"),
    ("s16",  "Sample flow figures", "this figure and the CONSORT", None, None,
     "Reporting"),
]

# what each step actually consumes.  The resistance callers take trimmed reads
# (from s02) for the samples the coverage gate kept (s05b), so both are edges:
# that pair is the whole reason this is a graph and not a list.
EDGES = [
    ("raw", "s01"), ("raw", "s02"),
    ("s02", "s02b"), ("s02", "s03"), ("s02", "s04"),
    ("s04", "s05"), ("s04", "s07"),
    ("s05", "s05b"),
    ("s05b", "s07"), ("s05b", "s06a"), ("s05b", "s06b"), ("s05b", "s06c"),
    ("s05b", "s06e"), ("s05b", "s06f"),
    ("s06a", "s06d"), ("s06b", "s06d"), ("s06c", "s06d"),
    ("s06a", "s06f"), ("s06a", "s13"),
    ("s02b", "s11"), ("s05", "s11"),
    ("s07", "s07b"), ("s07", "s08"),
    ("s08", "s09"), ("s09", "s10"), ("s09", "s12"),
    ("s10", "s13"), ("s12", "s14"), ("s12", "s15"),
    ("s06d", "s15"), ("s06e", "s15"), ("s06f", "s15"), ("s07b", "s15"),
    ("s07b", "s16"),
]

# a step is dropped from the figure when its optional tool did not run
OPTIONAL = {"mykrobe": "mykrobe", "tbtamr": "tbtamr"}


def load_counts(path):
    """{stage: (kept, lost)} from the sample flow's per-library table, so the
    two figures can never disagree: both read the same file."""
    if not path or not os.path.isfile(path):
        return {}, 0
    rows = []
    try:
        import csv
        with open(path, newline="") as fh:
            rows = list(csv.DictReader(fh))
    except (OSError, Exception):
        return {}, 0
    total = len(rows)
    lost = {}
    for r in rows:
        where = (r.get("Lost_at") or "").strip()
        if where:
            lost[where] = lost.get(where, 0) + 1
    return lost, total


# 00_config.sh runs each tool's own --version and keeps the first line, so
# the formats are all different: "fastp 0.23.4", "QualiMap v.2.3",
# "multiqc, version 1.21", "IQ-TREE multicore version 3.0.1 for Linux", and
# mafft prints "v7.520 (2023/...)" with no name at all.  The tools are logged
# in a fixed order, so a name match is tried first and position second.
LOGGED_TOOLS = ["fastp", "snippy", "qualimap", "tb-profiler", "tb_variant_filter",
                "bcftools", "mafft", "iqtree3", "multiqc", "seqkit"]
_VER = re.compile(r"(\d+(?:\.\d+)+[\w.+-]*)")


def _alias(tool):
    """What that tool might call itself on its own version line."""
    base = tool.replace("-", "").replace("_", "")
    extra = {"tb-profiler": ["tbprofiler"], "iqtree3": ["iqtree"],
             "qualimap": ["qualimap"], "mafft": ["mafft"]}
    return {tool.lower(), base} | set(extra.get(tool, []))


def parse_versions(path):
    """{tool: version} from the run log's version block, best effort."""
    out = {}
    if not path or not os.path.isfile(path):
        return out
    try:
        with open(path, errors="replace") as fh:
            lines = [ln.rstrip("\n") for ln in fh]
    except OSError:
        return out

    start = next((k for k, ln in enumerate(lines)
                  if ln.startswith("Run date:")), None)
    block = [ln for ln in lines[start + 1: start + 1 + 40]] if start is not None else []

    # by name
    for tool in LOGGED_TOOLS:
        names = _alias(tool)
        for ln in block or lines:
            low = ln.lower().replace("-", "").replace("_", "")
            if "not found" in low:
                continue
            if any(n.replace("-", "").replace("_", "") in low for n in names):
                m = _VER.search(ln)
                if m:
                    out[tool] = m.group(1)
                    break

    # by position, for a line that never names its tool (mafft)
    cand = [ln for ln in block if ln.strip()]
    for k, tool in enumerate(LOGGED_TOOLS):
        if tool in out or k >= len(cand):
            continue
        if "not found" in cand[k].lower():
            continue
        m = _VER.search(cand[k])
        if m:
            out[tool] = m.group(1)
    return out


def wrap(text, width):
    """Break on spaces, and on hyphens when a word alone is too wide.

    At the type sizes this figure uses, "Maximum-likelihood" is wider than
    its card and a space-only wrapper has nowhere to break it, so the label
    runs past the box.  Splitting after the hyphen is what a typesetter
    would do, and it keeps the large type.
    """
    words = []
    for w in text.split():
        if len(w) <= width:
            words.append(w)
            continue
        parts = w.split("-")
        words += [p + "-" for p in parts[:-1]] + [parts[-1]]
    lines, cur = [], ""
    for w in words:
        glue = "" if cur.endswith("-") else " "
        if cur and len(cur) + len(glue) + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = (cur + glue + w).strip()
    if cur:
        lines.append(cur)
    return lines


_MEAS = []
_OVERSET = []          # labels that did not fit; reported after saving


def text_width(txt, size, weight="normal"):
    """Width of txt in inches, measured by the renderer, not estimated.

    Guessing a mean character width is what put "172" on top of "Raw FASTQ
    reads": the guess was calibrated at one font size and the figure now uses
    another.  A measurement cannot drift that way.
    """
    if not _MEAS:
        fig = plt.figure(figsize=(1, 1))
        _MEAS.extend([fig, fig.canvas.get_renderer()])
    fig, rend = _MEAS
    t = fig.text(0, 0, txt, fontsize=size, fontweight=weight)
    w = t.get_window_extent(renderer=rend).width / fig.dpi
    t.remove()
    return w


def wrap_fit(text, avail, size, weight="normal"):
    """Break text to fit avail inches, on spaces and then on hyphens."""
    words = []
    for w in text.split():
        if text_width(w, size, weight) <= avail:
            words.append(w)
            continue
        parts = w.split("-")
        words += [p + "-" for p in parts[:-1]] + [parts[-1]]
    lines, cur = [], ""
    for w in words:
        glue = "" if cur.endswith("-") else " "
        cand = (cur + glue + w).strip() if cur else w
        if cur and text_width(cand, size, weight) > avail:
            lines.append(cur)
            cur = w
        else:
            cur = cand
    if cur:
        lines.append(cur)
    return lines or [""]


def _shade(hexcol, f):
    """Mix a colour with white; f below 1 lightens it."""
    r, g, b = (int(hexcol[k:k + 2], 16) for k in (1, 3, 5))
    r, g, b = (int(c + (255 - c) * (1.0 - f)) for c in (r, g, b))
    return "#%02x%02x%02x" % (r, g, b)


def _layers(keys, edges):
    """Longest-path layering: a step sits one row below its latest input."""
    parents = {k: [] for k in keys}
    for p, c in edges:
        parents[c].append(p)
    layer = {}
    for k in keys:                       # keys are already topological
        layer[k] = 1 + max([layer[p] for p in parents[k]], default=-1)
    return layer


def _chains(keys, edges, layer):
    """Break every edge that skips a row into one-row hops through waypoints.

    A waypoint is an invisible node that takes a slot of its own in the row it
    passes through, so a long edge gets a clear channel between the cards
    instead of being sent out to the margin and back.  This is the step that
    makes a layered graph readable, and it is why the columns are spaced the
    way they are.
    """
    chains, hops, dummies = [], [], []
    for n, (p, c) in enumerate(edges):
        span = layer[c] - layer[p]
        chain = [p]
        for i in range(1, span):
            d = "~%d_%d" % (n, i)
            dummies.append((d, layer[p] + i))
            chain.append(d)
        chain.append(c)
        chains.append(chain)
        hops += list(zip(chain, chain[1:]))
    return chains, hops, dummies


def _order(keys, edges, layer, dummy=()):
    """Place nodes across each row near their neighbours, then pull them apart.

    A barycentre sweep. Waypoints need less room than a card, so the gap kept
    between neighbours depends on what they are.
    """
    dummy = set(dummy)

    def sep(a, b):
        return 1.0 if a not in dummy and b not in dummy else 0.52

    rows = {}
    for k in keys:
        rows.setdefault(layer[k], []).append(k)
    x = {}
    for lv, ks in rows.items():
        for i, k in enumerate(ks):
            x[k] = i - (len(ks) - 1) / 2.0
    kids, pars = {k: [] for k in keys}, {k: [] for k in keys}
    for p, c in edges:
        kids[p].append(c); pars[c].append(p)
    for sweep in range(12):
        order = sorted(rows) if sweep % 2 == 0 else sorted(rows, reverse=True)
        for lv in order:
            near = pars if sweep % 2 == 0 else kids
            for k in rows[lv]:
                vals = [x[n] for n in near[k]]
                if vals:
                    x[k] = sum(vals) / len(vals)
            ks = sorted(rows[lv], key=lambda k: x[k])
            for i in range(1, len(ks)):
                gap = sep(ks[i - 1], ks[i])
                if x[ks[i]] - x[ks[i - 1]] < gap:
                    x[ks[i]] = x[ks[i - 1]] + gap
            mid = (x[ks[0]] + x[ks[-1]]) / 2.0
            for k in ks:
                x[k] -= mid
            rows[lv] = ks
    return x, rows


def _rounded(pts, r=0.13):
    """An orthogonal polyline with its corners rounded off."""
    verts, codes = [pts[0]], [Path.MOVETO]
    for i in range(1, len(pts) - 1):
        (x0, y0), (x1, y1), (x2, y2) = pts[i - 1], pts[i], pts[i + 1]
        d1 = min(r, abs(x1 - x0) / 2.0 + abs(y1 - y0) / 2.0)
        d2 = min(r, abs(x2 - x1) / 2.0 + abs(y2 - y1) / 2.0)
        rr = max(0.0, min(d1, d2))
        if rr < 0.01:
            verts.append((x1, y1)); codes.append(Path.LINETO)
            continue
        ax = x1 - rr * (1 if x1 > x0 else -1 if x1 < x0 else 0)
        ay = y1 - rr * (1 if y1 > y0 else -1 if y1 < y0 else 0)
        bx = x1 + rr * (1 if x2 > x1 else -1 if x2 < x1 else 0)
        by = y1 + rr * (1 if y2 > y1 else -1 if y2 < y1 else 0)
        verts += [(ax, ay), (x1, y1), (bx, by)]
        codes += [Path.LINETO, Path.CURVE3, Path.CURVE3]
    verts.append(pts[-1]); codes.append(Path.LINETO)
    return Path(verts, codes)


def draw(nodes, edges, versions, path_pdf, path_svg, title, subtitle):
    """The pipeline as the dependency graph it is, drawn top to bottom.

    Steps are laid out in rows by how far they are from the raw reads, edges
    are routed orthogonally, and an edge that spans more than one row is taken
    out to a side lane so it does not cut through the rows between.  The page
    size follows the graph, so nothing is shrunk to fit a canvas.
    """
    NW, HGAP, VGAP = 3.70, 0.30, 0.80
    M = 0.55
    PAGE, CARD, LINE = "#F5F7FA", "#FFFFFF", "#E4E9F0"
    INK, SUB = "#16233C", "#5A6B81"
    T_TITLE, T_TOOL, T_N = 21.5, 17, 22.5
    LN_T, LN_S, RND = 0.465, 0.345, 0.12

    keys = [n[0] for n in nodes]
    info = {n[0]: n for n in nodes}
    layer = _layers(keys, edges)
    chains, hops, dummies = _chains(keys, edges, layer)
    for d, lv in dummies:
        layer[d] = lv
    xs, rows = _order(keys + [d for d, _ in dummies], hops, layer,
                      dummy=[d for d, _ in dummies])

    PAD_L, PAD_R, GAP_BADGE = 0.18, 0.16, 0.22
    avail_free = NW - PAD_L - PAD_R
    text = {}
    for k in keys:
        ttl, tool, vkey = info[k][1], info[k][2], info[k][3]
        cnt = info[k][6] if len(info[k]) > 6 and info[k][4] else None
        # the badge is measured, so the title can never run under it
        avail_t = avail_free
        if cnt:
            avail_t -= text_width("%d" % cnt[0], T_N, "bold") + GAP_BADGE
        ver = versions.get(vkey) if vkey else None
        full = (tool or "") + ("  v%s" % ver if ver and tool else "")
        tl = wrap_fit(full, avail_free, T_TOOL) if full else []
        if len(tl) > 2:                 # two lines fit; past that, cut
            tl = tl[:2]
            tl[1] = tl[1].rstrip(",;") + "\u2026"
        text[k] = (wrap_fit(ttl, avail_t, T_TITLE, "bold"), tl)
        # Checked on every run, not only in the self-test: a label that
        # outgrows its card is the one defect of this figure that is invisible
        # in the code and easy to miss by eye.
        for ln in text[k][0]:
            if text_width(ln, T_TITLE, "bold") > avail_t + 1e-6:
                _OVERSET.append((k, "title", ln))
        for ln in text[k][1]:
            if text_width(ln, T_TOOL) > avail_free + 1e-6:
                _OVERSET.append((k, "tool", ln))
    # each card is as tall as its own header plus one common body, so a
    # one-line title does not leave a block of empty white below it; the rows
    # are still pitched on the tallest card so nothing collides
    hdrs = {k: LN_T * len(text[k][0]) + 0.20 for k in keys}
    body = max(LN_S * len(text[k][1]) + 0.24 for k in keys)
    hts = {k: hdrs[k] + body for k in keys}
    nh = max(hts.values())

    pitch = NW + HGAP
    span = max(max(xs[k] for k in rows[lv]) - min(xs[k] for k in rows[lv])
               for lv in rows)
    body_w = span * pitch + NW
    W = body_w + 2 * M
    nlev = max(rows) + 1
    TOP_PAD = 0.46
    H = TOP_PAD + nlev * nh + (nlev - 1) * VGAP + 0.46
    cx0 = M + body_w / 2.0
    top = H - TOP_PAD

    def box(k):
        x = cx0 + xs[k] * pitch - NW / 2.0
        y1 = top - layer[k] * (nh + VGAP)
        return x, y1 - hts[k], NW, hts[k]

    fig, ax = plt.subplots(figsize=(W, H))
    fig.patch.set_facecolor(PAGE)
    ax.set_xlim(0, W); ax.set_ylim(0, H)
    ax.set_position([0, 0, 1, 1]); ax.axis("off")

    def row_top(lv):
        return top - lv * (nh + VGAP)

    def chan(k):
        return cx0 + xs[k] * pitch

    for chain, (p, c) in zip(chains, edges):
        _, py0, _, _ = box(p)
        cx2, cy0, _, cnh = box(c)
        cyt = cy0 + cnh
        colour = _shade(PHASE_COLOUR[info[c][5]], 0.88)
        pts = [(chan(p), py0)]
        prev_x, prev_y = chan(p), py0
        for d in chain[1:-1]:                   # straight down its own channel
            dx = chan(d)
            ym = (prev_y + row_top(layer[d])) / 2.0
            if abs(dx - prev_x) > 0.02:
                pts += [(prev_x, ym), (dx, ym)]
            pts.append((dx, row_top(layer[d]) - nh))
            prev_x, prev_y = dx, row_top(layer[d]) - nh
        cx = chan(c)
        if abs(cx - prev_x) > 0.02:
            ym = (prev_y + cyt) / 2.0
            pts += [(prev_x, ym), (cx, ym)]
        pts.append((cx, cyt))
        ax.add_patch(PathPatch(_rounded(pts), fill=False, linewidth=3.4,
                               edgecolor=colour, capstyle="round",
                               joinstyle="round", zorder=1))
        ax.add_patch(Polygon([(cx - 0.17, cyt + 0.24),
                              (cx + 0.17, cyt + 0.24), (cx, cyt + 0.005)],
                             closed=True, linewidth=0, facecolor=colour,
                             zorder=2))

    for k in keys:
        x, y0, w, h = box(k)
        y1 = y0 + h
        colour = PHASE_COLOUR[info[k][5]]
        hdr = hdrs[k]
        ax.add_patch(FancyBboxPatch(                    # soft shadow
            (x + 0.03, y0 - 0.04), w, h,
            boxstyle="round,pad=0,rounding_size=%g" % RND,
            linewidth=0, facecolor="#8A97A8", alpha=0.18, zorder=3))
        ax.add_patch(FancyBboxPatch(                    # the card
            (x, y0), w, h, boxstyle="round,pad=0,rounding_size=%g" % RND,
            linewidth=1.0, edgecolor=LINE, facecolor=CARD, zorder=4))
        # the header: a rounded block, squared off along its lower edge so it
        # sits flush against the body
        ax.add_patch(FancyBboxPatch(
            (x, y1 - hdr), w, hdr,
            boxstyle="round,pad=0,rounding_size=%g" % RND,
            linewidth=0, facecolor=colour, zorder=5))
        ax.add_patch(Rectangle((x, y1 - hdr), w, RND, linewidth=0,
                               facecolor=colour, zorder=5))
        cnt = (info[k][6] if len(info[k]) > 6 and info[k][4] else None)
        if cnt:
            ax.text(x + w - 0.16, y1 - 0.26, "%d" % cnt[0], fontsize=T_N,
                    fontweight="bold", color="#FFFFFF", ha="right",
                    va="center", zorder=6)
        ty = y1 - 0.26
        for line in text[k][0]:
            ax.text(x + 0.18, ty, line, fontsize=T_TITLE, fontweight="bold",
                    color="#FFFFFF", va="center", zorder=6)
            ty -= LN_T
        ty = y1 - hdr - 0.19
        for line in text[k][1]:
            ax.text(x + 0.18, ty, line, fontsize=T_TOOL, color=SUB,
                    va="center", zorder=6)
            ty -= LN_S
        if cnt and cnt[1]:
            ax.text(x + w - 0.16, y1 - hdr - 0.19, "\u2212%d" % cnt[1],
                    fontsize=T_TOOL + 1.5, fontweight="bold",
                    color="#C2504A",
                    ha="right", va="center", zorder=6)

    for p in (path_pdf, path_svg):
        fig.savefig(p, facecolor=PAGE)
    plt.close(fig)
    if _OVERSET:
        sys.stderr.write("\u26a0 %d label(s) do not fit their card:\n"
                         % len(_OVERSET))
        for k, what, ln in _OVERSET[:8]:
            sys.stderr.write("   %s %s: %r\n" % (k, what, ln))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--log", default="", help="run log, read for tool versions")
    ap.add_argument("--sample-flow", default="",
                    help="sample_flow.csv; adds kept/excluded counts to the boxes")
    ap.add_argument("--skip", default="",
                    help="comma-separated optional tools that did not run")
    ap.add_argument("--title", default="TB-Genomica: analysis workflow")
    ap.add_argument("--subtitle", default="")
    a = ap.parse_args()

    lost, total = load_counts(a.sample_flow)
    skip = {s.strip().lower() for s in a.skip.split(",") if s.strip()}

    nodes = [list(n) for n in NODES
             if not (n[3] and n[3] in OPTIONAL and n[3] in skip)]
    live = {n[0] for n in nodes}
    edges = [(p, c) for p, c in EDGES if p in live and c in live]

    if total:                       # the count carried down the graph
        n = total
        for node in nodes:
            key = node[4]
            if key == "Libraries sequenced":
                node.append((n, 0))
            elif key:
                drop = lost.get(key, 0)
                n -= drop
                node.append((n, drop))
            else:
                node.append((n, 0))
    else:
        for node in nodes:
            node.append(None)

    os.makedirs(a.out_dir, exist_ok=True)
    pdf = os.path.join(a.out_dir, "pipeline_workflow.pdf")
    svg = os.path.join(a.out_dir, "pipeline_workflow.svg")
    draw(nodes, edges, parse_versions(a.log), pdf, svg, a.title,
         a.subtitle)
    if skip:
        print(f"   not run this time, left off the figure: {', '.join(sorted(skip))}")
    print(f"✅ Figure:  {pdf}")
    print(f"✅ Figure:  {svg}")


if __name__ == "__main__":
    main()
