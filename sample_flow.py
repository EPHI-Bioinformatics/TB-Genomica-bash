#!/usr/bin/env python3
"""Sample flow: how many libraries entered, how many reached the analysis,
and where every one that dropped out was lost.

The counts are reconstructed from the files each step already writes, not
from anything recorded for this figure, so the diagram cannot drift from the
run it describes.  Where a sample disappears between two stages and no step
recorded why, it is counted under "no recorded reason" rather than being
assigned a plausible one: an honest gap is a prompt to record it, a guessed
reason is a wrong number in a paper.

Outputs (in --out-dir):
  sample_flow.pdf / sample_flow.svg   the diagram
  sample_flow.csv                     one row per library, its fate and exit
  sample_flow.txt                     the same cascade as text
"""

import argparse
import csv
import os
import re
import sys
from collections import OrderedDict, Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import (FancyBboxPatch, PathPatch, Rectangle)
from matplotlib.path import Path

# fastq naming the pipeline's discover_samples() accepts
_R1 = re.compile(r"_(R1_001|R1|1_001|1)\.fastq\.gz$")


def samples_in_dir(path):
    """Library names from R1 files, the way discover_samples() derives them."""
    out = set()
    if not path or not os.path.isdir(path):
        return out
    for name in os.listdir(path):
        if _R1.search(name):
            out.add(_R1.sub("", name))
    return out


def samples_in_list(path):
    if not path or not os.path.isfile(path):
        return set()
    with open(path) as fh:
        return {ln.strip() for ln in fh if ln.strip()}


def read_csv(path):
    if not path or not os.path.isfile(path):
        return []
    try:
        with open(path, newline="") as fh:
            return list(csv.DictReader(fh))
    except (OSError, csv.Error):
        return []


def samples_in_dir_or_subdirs(path):
    """Snippy writes one directory per sample; fall back to R1 files."""
    out = set()
    if not path or not os.path.isdir(path):
        return out
    for entry in os.listdir(path):
        if os.path.isdir(os.path.join(path, entry)):
            out.add(entry)
    return out or samples_in_dir(path)


def qualimap_samples(path):
    """A sample counts as mapped once it has a qualimap report."""
    out = set()
    if not path or not os.path.isdir(path):
        return out
    for entry in os.listdir(path):
        full = os.path.join(path, entry)
        if os.path.isdir(full):
            out.add(re.sub(r"_(qualimap|stats)$", "", entry))
    return out


# A coverage rejection carries that sample's own depth and breadth, so 37
# rejections produce up to 37 distinct "reasons" that say the same thing in
# different numbers.  Listed one per line they bury the finding; banded, the
# shape of the failure is the finding: how many libraries had no reads at
# all, how many were merely thin, how many were deep enough but patchy.
_DEPTH = re.compile(r"Depth\(([0-9.]+)x\)", re.I)
_BREADTH = re.compile(r"Breadth\(([0-9.]+)%\)", re.I)
_ZERO_DEPTH = re.compile(r"Depth\(0(?:\.0+)?x\)", re.I)
_NOREADS = re.compile(r"no usable reads from sequencing \((\d+) reads?")
_BANDS = [(0.0, 0.0), (0.0, 0.5), (0.5, 5.0), (5.0, 10.0), (10.0, float("inf"))]


def _sig(v, n=2):
    """A number short enough to read, with no false precision."""
    if v == 0:
        return "0"
    if v >= 10:
        return "%.0f" % v
    if v >= 1:
        return "%.1f" % v
    return "%.*g" % (n, v)


def load_trimmed_counts(csv_dir):
    """Reads surviving fastp, per sample, from step 3's own summary.

    The coverage gate reports what the alignment showed: 0x depth, 0 % of the
    genome.  For a library that reached the gate with a handful of reads that
    is true but misleading - it says the mapping failed, when in fact the
    sequencing produced nothing to map.  These counts let the two be told
    apart, and they come from step 3's table rather than being inferred.
    """
    path = os.path.join(csv_dir or "", "combined_trimmed_fastq_summary.csv")
    counts = {}
    if not os.path.isfile(path):
        return counts
    try:
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh):
                sample = (row.get("Sample") or "").strip()
                if not sample:
                    continue
                n = 0
                for col in ("trim_R1_reads", "trim_R2_reads"):
                    try:
                        n += int(float(row.get(col) or 0))
                    except (TypeError, ValueError):
                        pass
                counts[sample] = n
    except OSError:
        return {}
    return counts


# A library that reached the coverage gate with fewer reads than this never
# had the sequence to map; it is a sequencing failure, not a mapping one.
NO_USABLE_READS = 1000


def summarise_reasons(counter):
    """Band reasons that differ only in their numbers; leave the rest alone.

    Ordered by how badly the library failed, not by how many did, so the
    reader sees the shape of the failure rather than the biggest bucket.
    """
    # The libraries that produced no usable sequence differ only in whether
    # they carried one read or five.  Reported separately they take four
    # lines of the figure and read as four distinct failures; they are one.
    counter, noreads = Counter(counter), []
    for reason in list(counter):
        hit = _NOREADS.search(reason)
        if hit:
            noreads += [int(hit.group(1))] * counter.pop(reason)
    lead = Counter()
    if noreads:
        lo, hi = min(noreads), max(noreads)
        rng = "%d" % lo if lo == hi else "%d-%d" % (lo, hi)
        lead["no usable reads from sequencing (%s read%s after trimming)"
             % (rng, "" if (lo == hi == 1) else "s")] = len(noreads)

    parsed, other = [], Counter()
    for reason, n in counter.items():
        d, b = _DEPTH.search(reason), _BREADTH.search(reason)
        if b and ("depth" in reason.lower() or "breadth" in reason.lower()):
            parsed.extend([(float(d.group(1)) if d else None,
                            float(b.group(1)))] * n)
        else:
            other[reason] += n
    if len(counter) <= 6 or len(parsed) < 2:
        out = Counter(lead)
        out.update(dict(counter.most_common()))
        return out

    out = Counter(lead)
    zero = [(d, b) for d, b in parsed if d == 0.0]
    if zero:
        out["no reads mapped (0x, 0%% of the genome at 10x)"
            % ()] = len(zero)
    for lo, hi in ((0.0, 0.5), (0.5, 5.0), (5.0, 10.0)):
        grp = [(d, b) for d, b in parsed
               if d is not None and lo < d < hi and d > 0.0]
        if not grp:
            continue
        ds = [d for d, _ in grp]
        bs = [b for _, b in grp]
        d_lo, d_hi = _sig(min(ds)), _sig(max(ds))
        depth = ("below %sx mean depth (max %sx)" % (_sig(hi), d_hi)
                 if lo == 0.0 else
                 ("%sx mean depth" % d_hi if d_lo == d_hi
                  else "%s-%sx mean depth" % (d_lo, d_hi)))
        b_lo, b_hi = _sig(min(bs)), _sig(max(bs))
        breadth = ("%s%% of the genome at 10x" % b_hi if b_lo == b_hi
                   else "%s-%s%% at 10x" % (b_lo, b_hi))
        if lo == 0.0:
            breadth = "\u2264%s%% at 10x" % _sig(max(bs))
        out["%s, %s" % (depth, breadth)] = len(grp)
    bo = [b for d, b in parsed if d is None]
    if bo:
        lo_s, hi_s = _sig(min(bo)), _sig(max(bo))
        rng = lo_s if lo_s == hi_s else "%s-%s" % (lo_s, hi_s)
        out["depth passed, only %s%% of the genome at 10x" % rng] = len(bo)
    for reason, n in other.most_common():
        out[reason] = n
    return out


def tidy(reason):
    """Make a recorded reason readable without changing what it says."""
    r = (reason or "").strip().strip(";").replace("_", " ")
    return re.sub(r"\s+", " ", r) or "no reason recorded"


def wrap(text, width):
    words, lines, cur = text.split(), [], ""
    for w in words:
        if cur and len(cur) + 1 + len(w) > width:
            lines.append(cur)
            cur = w
        else:
            cur = f"{cur} {w}".strip()
    if cur:
        lines.append(cur)
    return lines


# --------------------------------------------------------------------------
# Every step that can drop a sample writes its own Sample,Status,Reason log.
# They are all read, so a sample that leaves the cascade is explained by the
# step that dropped it rather than counted as unexplained.
FAILURE_LOGS = [
    ("fastp",      "fastp_zero_reads_dropped.csv"),
    ("snippy",     "snippy_failed_samples.csv"),
    ("qualimap",   "qualimap_failed_samples.csv"),
    ("coverage",   "low_quality_samples_rejected.csv"),
    ("snpcount",   "rejected_by_snp_count.csv"),
    ("consensus",  "consensus_failed_samples.csv"),
    ("tbprofiler", "tbprofiler_failed_samples.csv"),
    ("tbtamr",     "tbtamr_failed_samples.csv"),
    ("drcoverage", "dr_gene_coverage_failed_samples.csv"),
]


def load_reasons(csv_dir):
    """{key: {sample: reason}} from every failure log the run produced."""
    out = {}
    for key, name in FAILURE_LOGS:
        got = {}
        for r in read_csv(os.path.join(csv_dir or "", name)):
            sample = (r.get("Sample") or "").strip()
            if not sample:
                continue
            status = (r.get("Status") or "").strip().upper()
            if status in ("PASS", "OK", "PASSED"):
                continue
            reason = tidy(r.get("Reason"))
            if reason == "no reason recorded" and status:
                reason = tidy(status)
            got[sample] = reason
        out[key] = got
    return out


def build_stages(a):
    """The cascade, each stage carrying who entered, who left, and why."""
    reasons = load_reasons(a.csv_dir)
    raw = samples_in_dir(a.raw_dir)
    analysed = samples_in_list(a.analysis_samples)

    mixed_flag, species_flag = {}, {}
    for r in read_csv(a.mixed_summary):
        sample = (r.get("Sample") or "").strip()
        if sample and (r.get("Status") or "").strip() not in ("", "PASS"):
            mixed_flag[sample] = tidy(r.get("Interpretation") or r.get("Reason"))
    for r in read_csv(a.species_summary):
        sample = (r.get("Sample") or "").strip()
        if sample and (r.get("Status") or "").strip() not in ("", "PASS"):
            species_flag[sample] = tidy(r.get("Flag_class"))

    # (title, who is still in after this gate, which logs explain it, note)
    plan = [
        ("Read trimming (fastp)", samples_in_dir(a.fastp_dir), ["fastp"],
         "zero reads left, corrupt input, a stall or a non-zero exit"),
        ("Variant calling (Snippy)", samples_in_dir_or_subdirs(a.snippy_dir),
         ["snippy"], "mapping to H37Rv and calling variants"),
        ("Mapping QC (Qualimap)", qualimap_samples(a.qualimap_dir),
         ["qualimap"], "depth and breadth measured from the alignment"),
        ("Coverage and depth filter", samples_in_list(a.high_quality),
         ["coverage", "snpcount"],
         "depth >= %sx and >= %s of the genome at 10x" % (a.min_depth, a.min_breadth)),
        ("Mixed-infection screen", analysed,
         ["mixed"] if a.exclude_mixed != "0" else [],
         "flagged samples are reported only (EXCLUDE_MIXED=0)"
         if a.exclude_mixed == "0"
         else "flagged samples dropped (EXCLUDE_MIXED=%s)" % a.exclude_mixed),
    ]
    reasons["mixed"] = mixed_flag

    trimmed = load_trimmed_counts(a.csv_dir)

    stages = [{"title": "Libraries sequenced", "n_in": len(raw), "n_out": len(raw),
               "lost": [], "why": Counter(),
               "note": "%d paired FASTQ libraries in %s"
                       % (len(raw), os.path.basename((a.raw_dir or "").rstrip("/")))}]
    fate = OrderedDict((s, ["analysed", ""]) for s in sorted(raw))
    cur = raw

    for title, keep, keys, note in plan:
        if not keep:                      # that step did not run this time
            continue
        lost = sorted(cur - keep)
        why = Counter()
        for sample in lost:
            reason = ""
            for k in keys:                       # the step's own log first
                reason = reasons.get(k, {}).get(sample, "")
                if reason:
                    break
            if not reason:                       # then any other step's
                for k, _ in FAILURE_LOGS:
                    hit = reasons.get(k, {}).get(sample, "")
                    if hit:
                        reason = "%s (recorded by %s)" % (hit, k)
                        break
            reason = reason or "no recorded reason"
            # A gate reporting 0x depth on a library that carried almost no
            # reads is describing the wrong failure.  Say what happened.
            nreads = trimmed.get(sample)
            if (nreads is not None and nreads < NO_USABLE_READS
                    and _ZERO_DEPTH.search(reason)):
                reason = ("no usable reads from sequencing "
                          "(%d read%s after trimming)"
                          % (nreads, "" if nreads == 1 else "s"))
            why[reason] += 1
            if sample in fate:
                fate[sample] = [title, reason]
        stages.append({"title": title, "n_in": len(cur), "n_out": len(keep & cur),
                       "lost": lost, "why": summarise_reasons(why),
                       "why_full": why, "note": note})
        cur = keep & cur

    carried = []
    if mixed_flag:
        carried.append("%d mixed-infection flags" % len(set(mixed_flag) & cur))
    if species_flag:
        carried.append("%d species flags" % len(set(species_flag) & cur))
    stages.append({"title": "Analysed", "n_in": len(cur), "n_out": len(cur),
                   "lost": [], "why": Counter(), "final": True,
                   "note": (", ".join(carried)
                            + " (reported, not excluded)") if carried else ""})
    return stages, fate, cur


# --------------------------------------------------------------------------
def _ribbon(ax, p0, p1, q0, q1, colour, alpha, vertical=True, pull=0.7):
    """A filled band from one edge to another, with the sides curved.

    p0-p1 is the edge it leaves, q0-q1 the edge it arrives at; p0 pairs with
    q0 and p1 with q1.
    """
    if vertical:
        ym = (p0[1] + q0[1]) / 2.0
        c1 = [(p0[0], ym), (q0[0], ym)]
        c2 = [(q1[0], ym), (p1[0], ym)]
    else:
        ym = (p0[1] + q0[1]) / 2.0
        c1 = [(p0[0], ym), (q0[0] - pull, q0[1])]
        c2 = [(q1[0] - pull, q1[1]), (p1[0], ym)]
    verts = [p0, c1[0], c1[1], q0, q1, c2[0], c2[1], p1, p0]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), linewidth=0,
                           facecolor=colour, alpha=alpha, zorder=1))


def draw(stages, path_pdf, path_svg, title, subtitle):
    """The cascade as a proportional funnel.

    Each stage is a bar whose width is its share of the libraries sequenced,
    so the attrition is visible before a single number is read, and the flow
    between stages is a ribbon that splits: the part that carries on narrows
    into the next bar, the part that is excluded peels off to the right into
    its panel.  A column of equal-sized boxes cannot show that 37 % of the
    run was lost; a funnel shows it at a glance.
    """
    W = 11.8
    M = 0.55
    FL, FR = 3.30, 7.55                        # the funnel's widest extent
    PX = 8.15
    PW = W - M - PX
    PAGE, CARD, LINE = "#F5F7FA", "#FFFFFF", "#E4E9F0"
    INK, SUB = "#16233C", "#5A6B81"
    BLUE, RED, GREEN = "#2F5FA8", "#C2504A", "#2E7D46"
    T_NAME, T_N, T_NOTE = 16.5, 21, 11.5
    T_EHEAD, T_EN, T_EXC = 13.5, 16, 12
    LN_NAME, LN_NOTE, LN_EXC = 0.30, 0.24, 0.29
    BAR_H, GAP = 0.80, 1.10

    top_n = float(stages[0]["n_out"]) or 1.0
    cols_name = max(14, int((FL - M - 0.30) / (T_NAME / 72.0 * 0.545)))
    cols_note = max(16, int((FL - M - 0.30) / (T_NOTE / 72.0 * 0.545)))
    cols_e = max(18, int((PW - 0.50 - 0.46) / (T_EXC / 72.0 * 0.545)))

    rows, panels = [], []
    for k, st in enumerate(stages):
        n = st["n_out"]
        half = (FR - FL) / 2.0 * (n / top_n)
        rows.append({"name": wrap(st["title"], cols_name),
                     "note": wrap(st.get("note", ""), cols_note)
                             if st.get("note") else [],
                     "n": n, "half": half,
                     "col": GREEN if st.get("final") else BLUE})
        lost = len(st.get("lost") or ())
        if lost and k:
            lines = []
            for reason, cnt in (st.get("why") or {}).items():
                for li, piece in enumerate(wrap(reason, cols_e)):
                    lines.append((cnt if li == 0 else None, piece))
            panels.append({"at": k - 1, "n": lost, "lines": lines,
                           "h": 0.66 + LN_EXC * len(lines) + 0.28})

    lab_h = max(LN_NAME * len(r["name"]) + LN_NOTE * len(r["note"])
                for r in rows)
    pitch = max(BAR_H + GAP, lab_h + 0.46)
    H = 0.50 + len(rows) * BAR_H + (len(rows) - 1) * (pitch - BAR_H) + 0.50

    fig, ax = plt.subplots(figsize=(W, H))
    fig.patch.set_facecolor(PAGE)
    ax.set_xlim(0, W); ax.set_ylim(0, H)
    ax.set_position([0, 0, 1, 1]); ax.axis("off")
    cx = (FL + FR) / 2.0
    top = H - 0.50

    def bar_y(k):
        y1 = top - k * pitch
        return y1, y1 - BAR_H

    for k, r in enumerate(rows):
        y1, y0 = bar_y(k)
        if k + 1 < len(rows):                  # the ribbon on to the next bar
            n1, n2 = r["n"], rows[k + 1]["n"]
            ny1, _ = bar_y(k + 1)
            keep_r = cx - r["half"] + 2 * r["half"] * (n2 / float(n1 or 1))
            _ribbon(ax, (cx - r["half"], y0), (keep_r, y0),
                    (cx - rows[k + 1]["half"], ny1),
                    (cx + rows[k + 1]["half"], ny1), BLUE, 0.30)
            if keep_r < cx + r["half"] - 0.005:        # the part that leaves
                pan = [p for p in panels if p["at"] == k]
                if pan:
                    pcy = (y0 + ny1) / 2.0
                    _ribbon(ax, (keep_r, y0), (cx + r["half"], y0),
                            (PX, pcy + 0.30), (PX, pcy - 0.30), RED, 0.42,
                            vertical=False, pull=1.05)

    for k, r in enumerate(rows):
        y1, y0 = bar_y(k)
        half = max(r["half"], 0.22)
        ax.add_patch(FancyBboxPatch(
            (cx - half + 0.03, y0 - 0.04), 2 * half, BAR_H,
            boxstyle="round,pad=0,rounding_size=0.09",
            linewidth=0, facecolor="#8A97A8", alpha=0.17, zorder=2))
        ax.add_patch(FancyBboxPatch(
            (cx - half, y0), 2 * half, BAR_H,
            boxstyle="round,pad=0,rounding_size=0.09",
            linewidth=0, facecolor=r["col"], zorder=3))
        ax.text(cx, y0 + BAR_H / 2.0, "%d" % r["n"], fontsize=T_N,
                fontweight="bold", color="#FFFFFF", ha="center",
                va="center", zorder=4)
        ty = y1 - 0.26
        for line in r["name"]:
            ax.text(FL - 0.34, ty, line, fontsize=T_NAME, fontweight="bold",
                    color=INK, ha="right", va="center", zorder=4)
            ty -= LN_NAME
        ty -= 0.02
        for line in r["note"]:
            ax.text(FL - 0.34, ty, line, fontsize=T_NOTE, color=SUB,
                    ha="right", va="center", zorder=4)
            ty -= LN_NOTE

    for p in panels:
        _, y0 = bar_y(p["at"])
        ny1, _ = bar_y(p["at"] + 1)
        cy = (y0 + ny1) / 2.0
        py1, py0 = cy + p["h"] / 2.0, cy - p["h"] / 2.0
        ax.add_patch(FancyBboxPatch(
            (PX + 0.03, py0 - 0.04), PW, p["h"],
            boxstyle="round,pad=0,rounding_size=0.09",
            linewidth=0, facecolor="#8A97A8", alpha=0.17, zorder=2))
        ax.add_patch(FancyBboxPatch(
            (PX, py0), PW, p["h"],
            boxstyle="round,pad=0,rounding_size=0.09",
            linewidth=1.0, edgecolor=LINE, facecolor=CARD, zorder=3))
        ax.add_patch(FancyBboxPatch(
            (PX, py1 - 0.50), PW, 0.50,
            boxstyle="round,pad=0,rounding_size=0.09",
            linewidth=0, facecolor=RED, zorder=4))
        ax.add_patch(Rectangle((PX, py1 - 0.50), PW, 0.09, linewidth=0,
                               facecolor=RED, zorder=4))
        ax.text(PX + 0.22, py1 - 0.25, "EXCLUDED", fontsize=T_EHEAD,
                fontweight="bold", color="#FFFFFF", va="center", zorder=5)
        ax.text(PX + PW - 0.22, py1 - 0.25, "%d" % p["n"], fontsize=T_EN,
                fontweight="bold", color="#FFFFFF", ha="right", va="center",
                zorder=5)
        ly = py1 - 0.76
        for cnt, text in p["lines"]:
            if cnt is not None:
                ax.text(PX + 0.62, ly, "%d" % cnt, fontsize=T_EXC,
                        fontweight="bold", color=RED, ha="right",
                        va="center", zorder=5)
            ax.text(PX + 0.72, ly, text, fontsize=T_EXC, color=INK,
                    va="center", zorder=5)
            ly -= LN_EXC

    for p in (path_pdf, path_svg):
        fig.savefig(p, facecolor=PAGE)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--fastp-dir", default="")
    ap.add_argument("--qualimap-dir", default="")
    ap.add_argument("--snippy-dir", default="")
    ap.add_argument("--csv-dir", default="",
                    help="directory holding the steps' Sample,Status,Reason logs")
    ap.add_argument("--high-quality", default="")
    ap.add_argument("--analysis-samples", default="")
    ap.add_argument("--mixed-summary", default="")
    ap.add_argument("--species-summary", default="")
    ap.add_argument("--exclude-mixed", default="0")
    ap.add_argument("--min-depth", default="10")
    ap.add_argument("--min-breadth", default="0.80")
    ap.add_argument("--title", default="TB-Genomica: samples through the pipeline")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    stages, fate, analysed = build_stages(a)
    if stages[0]["n_in"] == 0:
        sys.exit(f"No FASTQ libraries found in {a.raw_dir}")

    os.makedirs(a.out_dir, exist_ok=True)
    pdf = os.path.join(a.out_dir, "sample_flow.pdf")
    svg = os.path.join(a.out_dir, "sample_flow.svg")
    started, ended = stages[0]["n_out"], stages[-1]["n_out"]
    sub = ("%d libraries sequenced  \u2192  %d analysed  (%.1f%% retained)"
           % (started, ended, 100.0 * ended / started if started else 0.0))
    draw(stages, pdf, svg, a.title, sub)

    csv_path = os.path.join(a.out_dir, "sample_flow.csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "Fate", "Lost_at", "Reason"])
        for s, (where, why) in fate.items():
            if where == "analysed":
                w.writerow([s, "analysed", "", ""])
            else:
                w.writerow([s, "excluded", where, why])

    txt_path = os.path.join(a.out_dir, "sample_flow.txt")
    with open(txt_path, "w") as fh:
        fh.write(f"{a.title}\n{'=' * len(a.title)}\n\n")
        for st in stages:
            fh.write(f"{st['title']}: n = {st['n_out']}\n")
            if st.get("note"):
                fh.write(f"    {st['note']}\n")
            if st["why"]:
                fh.write(f"    excluded {len(st['lost'])}:\n")
                for reason, n in st["why"].items():
                    fh.write(f"      {n:4d}  {reason}\n")
                full = st.get("why_full") or st["why"]
                if len(full) > len(st["why"]):
                    fh.write("    as recorded, per sample:\n")
                    for reason, n in full.most_common():
                        fh.write(f"      {n:4d}  {reason}\n")
                fh.write(f"      samples: {', '.join(st['lost'])}\n")
            fh.write("\n")

    print(f"   Libraries sequenced: {stages[0]['n_in']}")
    for st in stages[1:]:
        if st["why"]:
            print(f"   {st['title']}: {st['n_out']} kept, {len(st['lost'])} excluded")
            for reason, n in st["why"].items():
                print(f"       {n:4d}  {reason}")
        else:
            print(f"   {st['title']}: {st['n_out']}")
    unexplained = sum(n for st in stages for r, n in st["why"].items()
                      if r == "no recorded reason")
    if unexplained:
        print(f"   ⚠ {unexplained} sample(s) left the cascade with no recorded "
              "reason; see sample_flow.csv")
    print(f"✅ Figure:  {pdf}")
    print(f"✅ Figure:  {svg}")
    print(f"✅ Table:   {csv_path}")
    print(f"✅ Text:    {txt_path}")


if __name__ == "__main__":
    main()
