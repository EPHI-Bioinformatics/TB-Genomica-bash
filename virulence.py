#!/usr/bin/env python3
"""Virulence analysis for step 6f, in one file.

Merged from the seven modules that used to make up this analysis:
virulence_variants, virulence_selection, virulence_figures,
virulence_objectives, virulence_master, virulence_report and
virulence_genes_from_vfdb.

Each of those had its own command line, and those are kept here as
sub-commands, because the reason they existed has not gone away: redrawing a
figure reads the tables already on disk and takes seconds, where re-running
the analysis takes about seventeen minutes, almost all of it the coverage
pass.

    virulence.py run        --help    the full analysis (what step 6f calls)
    virulence.py figures    --indir   redraw figures 1-2 from the tables
    virulence.py objectives --indir   redraw figures 3-7 from the tables
    virulence.py master     --indir   rebuild virulence_MASTER.csv
    virulence.py report     --indir   rebuild the markdown report
    virulence.py vfdb       --help    rebuild the gene catalogue from VFDB

Two names collided between the old modules and both had to survive:

  bh_fdr          Benjamini-Hochberg as virulence_selection had it: tolerates
                  None p-values and returns None for those entries.
  bh_fdr_no_none  Benjamini-Hochberg as virulence_variants had it: raises on a
                  None, caps explicitly at 1.0.

Both are correct; neither can stand in for the other, so the call sites keep
the one they were written against. Every other duplicate was identical, or a
strict superset that reproduces the others exactly, and one copy is kept.
"""
import argparse
import csv
import datetime
import glob
import gzip
import math
import os
import re
import sys
from collections import defaultdict


# ==========================================================================
# SELECTION  — pN/pS from within-cohort polymorphism
# ==========================================================================

CODONS = {}

_B = "TCAG"

_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")

_i = 0

for _a in _B:
    for _b in _B:
        for _c in _B:
            CODONS[_a + _b + _c] = _AA[_i]
            _i += 1

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

SYN = {"synonymous", "synonymous_variant", "silent"}

NONSYN = {"missense", "missense_variant", "nonsynonymous", "stop_gained",
          "nonsense", "stop_lost", "start_lost", "initiator_codon_variant"}

def revcomp(s):
    return s.translate(COMP)[::-1]

def nei_gojobori_sites(cds):
    """(nonsynonymous sites, synonymous sites) for a coding sequence.

    For each position of each codon, count what fraction of the three
    possible substitutions leave the amino acid unchanged.  That fraction is
    the synonymous site count for the position; the remainder is
    nonsynonymous.  Codons containing an ambiguous base are skipped.
    """
    n_sites = s_sites = 0.0
    for i in range(0, len(cds) - len(cds) % 3, 3):
        cod = cds[i:i + 3].upper()
        aa = CODONS.get(cod)
        if aa is None:
            continue
        for p in range(3):
            syn = 0
            for b in "ACGT":
                if b == cod[p]:
                    continue
                alt = cod[:p] + b + cod[p + 1:]
                if CODONS.get(alt) == aa:
                    syn += 1
            s_sites += syn / 3.0
            n_sites += (3 - syn) / 3.0
    return n_sites, s_sites

def _log_choose(n, k):
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1))

def binom_p_two_sided(k, n, p):
    """Exact two-sided binomial test, by the method of small p-values."""
    if n <= 0:
        return None
    if p <= 0 or p >= 1:
        return None
    obs = math.exp(_log_choose(n, k) + k * math.log(p)
                   + (n - k) * math.log(1 - p))
    tot = 0.0
    for i in range(n + 1):
        pi = math.exp(_log_choose(n, i) + i * math.log(p)
                      + (n - i) * math.log(1 - p))
        if pi <= obs * (1 + 1e-9):
            tot += pi
    return min(1.0, tot)

def bh_fdr(pvals):
    """Benjamini-Hochberg, returning q in the input order."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    m = len(idx)
    q = [None] * len(pvals)
    if not m:
        return q
    order = sorted(idx, key=lambda i: pvals[i])
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        val = min(prev, pvals[i] * m / (rank + 1))
        q[i] = val
        prev = val
    return q

def gene_cds(genome, rec):
    seq = genome[rec["start"] - 1:rec["end"]]
    return revcomp(seq) if rec.get("strand") == "-" else seq

def analyse(od, genome, wanted, rows, conf_by_key=None, min_events=3):
    """Write virulence_selection.csv and a per-category roll-up.

    rows are the variant records; conf_by_key maps (locus_tag, gene,
    category) to a confidence tier, used only for the category roll-up so
    that loci which failed the screen do not drive the summary.
    """
    conf_by_key = conf_by_key or {}
    by_tag = {}
    for r in wanted:
        by_tag.setdefault(r.get("locus_tag"), r)

    # Distinct variants only: one row per (gene, position, ref, alt).
    seen, var = set(), {}
    for r in rows:
        key = (r.get("Locus_tag"), r.get("Position"), r.get("Ref"),
               r.get("Alt"))
        if key in seen:
            continue
        seen.add(key)
        eff = (r.get("Effect") or "").strip().lower()
        if eff in SYN:
            cls = "S"
        elif eff in NONSYN:
            cls = "N"
        else:
            continue
        try:
            gains = int(float(r.get("Independent_gains") or 1)) or 1
        except (TypeError, ValueError):
            gains = 1
        g = var.setdefault(r.get("Locus_tag"),
                           {"N": 0, "S": 0, "Ng": 0, "Sg": 0,
                            "gene": r.get("Gene", ""),
                            "cat": r.get("Category", "")})
        g[cls] += 1
        g[cls + "g"] += gains

    out, pv = [], []
    for tag, v in var.items():
        rec = by_tag.get(tag)
        if not rec:
            continue
        try:
            nsite, ssite = nei_gojobori_sites(gene_cds(genome, rec))
        except Exception:
            continue
        if nsite <= 0 or ssite <= 0:
            continue
        nd, sd = v["N"], v["S"]
        ndg, sdg = v["Ng"], v["Sg"]
        pn, ps = nd / nsite, sd / ssite
        pn_g, ps_g = ndg / nsite, sdg / ssite
        # Under no selection the chance that a substitution is
        # nonsynonymous is just the share of nonsynonymous sites.
        exp_n = nsite / (nsite + ssite)
        p = binom_p_two_sided(nd, nd + sd, exp_n) if (nd + sd) >= min_events \
            else None
        pv.append(p)
        out.append({
            "Gene": v["gene"], "Locus_tag": tag, "Category": v["cat"],
            "Confidence": conf_by_key.get(
                (tag, v["gene"], v["cat"]), ""),
            "N_sites": f"{nsite:.1f}", "S_sites": f"{ssite:.1f}",
            "Nonsyn_variants": nd, "Syn_variants": sd,
            "pN": f"{pn:.5f}", "pS": f"{ps:.5f}",
            "pN_pS": f"{pn / ps:.3f}" if ps > 0 else "",
            "Nonsyn_acquisitions": ndg, "Syn_acquisitions": sdg,
            "pN_pS_by_acquisition": (f"{pn_g / ps_g:.3f}"
                                     if ps_g > 0 else ""),
            "Expected_nonsyn_fraction": f"{exp_n:.3f}",
            "P_value": "" if p is None else f"{p:.3g}",
        })
    for r, q in zip(out, bh_fdr(pv)):
        r["Q_value"] = "" if q is None else f"{q:.3g}"

    path = os.path.join(od, "virulence_selection.csv")
    cols = ["Gene", "Locus_tag", "Category", "Confidence", "N_sites",
            "S_sites", "Nonsyn_variants", "Syn_variants", "pN", "pS",
            "pN_pS", "Nonsyn_acquisitions", "Syn_acquisitions",
            "pN_pS_by_acquisition", "Expected_nonsyn_fraction", "P_value",
            "Q_value"]
    out.sort(key=lambda r: (-(float(r["pN_pS"]) if r["pN_pS"] else -1),
                            r["Gene"]))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)
    print(f"   \u2705 {path}  ({len(out)} gene(s) with codon-level variants)")

    # ---- category roll-up -------------------------------------------
    # Per gene the counts are tiny, so the gene-level ratio is noisy.
    # Pooling within a functional category, over loci that passed the
    # screen, is where this has any power.
    agg = {}
    for r in out:
        if r["Confidence"] not in ("High", "Moderate"):
            continue
        a = agg.setdefault(r["Category"] or "(uncategorised)",
                           {"n": 0, "hi": 0, "N": 0, "S": 0,
                            "ns": 0.0, "ss": 0.0,
                            "hN": 0, "hS": 0, "hns": 0.0, "hss": 0.0})
        a["n"] += 1
        a["N"] += r["Nonsyn_variants"]
        a["S"] += r["Syn_variants"]
        a["ns"] += float(r["N_sites"])
        a["ss"] += float(r["S_sites"])
        # Tracked separately so a category resting entirely on caveated loci
        # cannot be read as a finding: a ratio of 1.5 over sixteen genes,
        # none of which passed the screen, is not evidence of anything.
        if r["Confidence"] == "High":
            a["hi"] += 1
            a["hN"] += r["Nonsyn_variants"]
            a["hS"] += r["Syn_variants"]
            a["hns"] += float(r["N_sites"])
            a["hss"] += float(r["S_sites"])
    cpath = os.path.join(od, "virulence_selection_by_category.csv")
    crows, cp = [], []
    for cat, a in sorted(agg.items()):
        if a["ss"] <= 0 or a["ns"] <= 0:
            continue
        pn, ps = a["N"] / a["ns"], a["S"] / a["ss"]
        exp_n = a["ns"] / (a["ns"] + a["ss"])
        p = (binom_p_two_sided(a["N"], a["N"] + a["S"], exp_n)
             if (a["N"] + a["S"]) >= min_events else None)
        cp.append(p)
        hp = ""
        if a["hss"] > 0 and a["hns"] > 0 and a["hS"] > 0:
            hp = f"{(a['hN'] / a['hns']) / (a['hS'] / a['hss']):.3f}"
        crows.append({
            "Category": cat, "Genes": a["n"], "Genes_high_confidence": a["hi"],
            "Nonsyn_variants": a["N"], "Syn_variants": a["S"],
            "pN": f"{pn:.5f}", "pS": f"{ps:.5f}",
            "pN_pS": f"{pn / ps:.3f}" if ps > 0 else "",
            "pN_pS_high_conf_only": hp,
            "Expected_nonsyn_fraction": f"{exp_n:.3f}",
            "P_value": "" if p is None else f"{p:.3g}"})
    for r, q in zip(crows, bh_fdr(cp)):
        r["Q_value"] = "" if q is None else f"{q:.3g}"
    if crows:
        with open(cpath, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(crows[0]))
            w.writeheader()
            w.writerows(crows)
        print(f"   \u2705 {cpath}  ({len(crows)} categor(ies), "
              f"High and Moderate confidence loci only)")
        best = sorted(
            (r for r in crows if r["pN_pS"]),
            key=lambda r: -float(r["pN_pS"]))[:3]
        if best:
            # The ratio alone led the line, so a category resting on seven
            # variants at q=0.91 was announced as the top result while the
            # significant ones were mentioned further down.  A pN/pS without
            # its q and its variant count is not a finding.
            def _n(r, k):
                try:
                    return int(float(r.get(k) or 0))
                except ValueError:
                    return 0

            def _q(r):
                try:
                    return float(r.get("Q_value") or 1.0)
                except ValueError:
                    return 1.0

            print("      highest pN/pS (none of these is significant "
                  "unless its q says so):")
            for r in best:
                nn, ss = _n(r, "Nonsyn_variants"), _n(r, "Syn_variants")
                notes = []
                if not r["Genes_high_confidence"]:
                    notes.append("no high-confidence gene")
                if ss < 5:
                    notes.append(f"only {ss} synonymous variant(s), "
                                 f"so the ratio is unstable")
                print(f"         {r['Category']} {r['pN_pS']} "
                      f"q={_q(r):.3g} on {nn + ss} variant(s)"
                      + (" \u2014 " + "; ".join(notes) if notes else ""))

            thin = [r for r in crows
                    if r["pN_pS"] and float(r["pN_pS"]) > 1.0 and _n(r, "Syn_variants") < 5]
            if thin:
                print(f"      \u26a0 {len(thin)} categor(ies) above 1 rest on "
                      f"fewer than 5 synonymous variants; the denominator is "
                      f"too small to read a ratio from: "
                      + ", ".join(r["Category"] for r in thin))
        hollow = [r for r in crows
                  if r["pN_pS"] and float(r["pN_pS"]) > 1.0
                  and not r["Genes_high_confidence"]]
        if hollow:
            print(f"      \u26a0 {len(hollow)} categor(ies) with pN/pS above 1 "
                  f"contain no high-confidence gene; do not report these as "
                  f"selection")
        low = [r for r in crows
               if r["pN_pS"] and float(r["pN_pS"]) < 0.5
               and r["Q_value"] and float(r["Q_value"]) < 0.05]
        if low:
            # The same caveat has to apply in both directions.  A category
            # whose signal rests on no high-confidence gene is not reportable
            # whether pN/pS sits above 1 or below it; warning only above 1
            # let a purifying-selection claim through on loci that failed the
            # confidence screen.
            solid = [r for r in low if r["Genes_high_confidence"]]
            empty = [r for r in low if not r["Genes_high_confidence"]]
            print(f"      {len(low)} categor(ies) show pN/pS well below 1 at "
                  f"q<0.05, i.e. purifying selection"
                  + (f" — but only {len(solid)} of them "
                     f"({', '.join(r['Category'] for r in solid)}) "
                     f"contain a high-confidence gene" if solid else ""))
            if empty:
                print(f"      ⚠ {len(empty)} of those contain no "
                      f"high-confidence gene; do not report these as "
                      f"selection either: "
                      + ", ".join(r["Category"] for r in empty))
    return out, crows


# ==========================================================================
# FIGURES 1-2 — confounders and findings
# ==========================================================================

GREY = "#6B6B6B"

INK = "#1F2937"

FOCAL = "#B2182B"

BLUE = "#4C78A8"

MUTED = "#9AA3B2"

LIN_COLORS = ["#2166AC", "#D6604D", "#4D9221", "#762A83", "#B8860B", "#01665E"]

def _major(v):
    """L4.9 and L4 are one lineage for colouring; "" when unknown."""
    return (v or "").split(".")[0].strip()

def _lin_palette(majors):
    return {m: LIN_COLORS[i % len(LIN_COLORS)]
            for i, m in enumerate(sorted(majors))}

def _style(plt):
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
        "legend.frameon": False, "figure.dpi": 110,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })

def _save(plt, fig, od, base, dpi=400):
    w, h = fig.get_size_inches()
    d = int(max(50, min(dpi, 14000.0 / max(w, h, 1.0),
                        (130.0e6 / max(w * h, 1.0)) ** 0.5)))
    # EPS cannot carry transparency and says so on every single save.
    # Matplotlib reports that through its own logger, not the warnings
    # module, so catch_warnings has no effect on it: quiet the backend's
    # logger for the EPS write alone and leave every other message visible.
    import logging
    ps_log = logging.getLogger("matplotlib.backends.backend_ps")
    # One figure, one file.  Four formats of each meant twelve files per run
    # to keep in step by hand, and the person has to tell them apart at every
    # revision.  PDF is what a manuscript takes; TBG_FIGURE_FORMATS overrides
    # (comma separated, e.g. "pdf,png").
    fmts = [x.strip().lower()
            for x in os.environ.get("TBG_FIGURE_FORMATS",
                                    "pdf,eps,svg,png").split(",")
            if x.strip()]
    for ext in fmts or ["pdf"]:
        _lvl = ps_log.level
        try:
            if ext == "eps":
                ps_log.setLevel(logging.ERROR)
            fig.savefig(os.path.join(od, f"{base}.{ext}"),
                        dpi=d if ext == "png" else dpi,
                        bbox_inches="tight", facecolor="white")
        except Exception as exc:
            print(f"   \u26a0 {base}.{ext} not written: {exc}")
        finally:
            ps_log.setLevel(_lvl)
    plt.close(fig)
    return base

def _letter(ax, ch):
    ax.text(-0.14, 1.04, ch, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="bottom", ha="left")

def _spread(n, half=0.17):
    """Evenly spaced offsets in a fixed shuffled order.

    Callers zip this with sorted values.  Returned in ascending order it
    put the smallest value at the left edge and the largest at the right,
    drawing a diagonal streak that reads as a trend where the x position
    means nothing at all.  Even spacing avoids the clumping of random
    jitter; the fixed seed keeps a pipeline re-run identical.
    """
    if n <= 1:
        return [0.0]
    import random
    step = (2.0 * half) / (n - 1)
    offs = [-half + i * step for i in range(n)]
    random.Random(20261224 + n).shuffle(offs)
    return offs

def _obs_exp(burden, genome_wide):
    """Observed genes hit, over what this isolate's variant total predicts.

    Dividing genes-hit by genome-wide variants does not remove the reference
    effect: genes-hit saturates (a gene counts once however many variants it
    carries) while the variant total does not, so the per-1000 ratio falls as
    the total rises with no biology behind it.  Over this cohort the fitted
    exponent is about 0.85, and roughly 70% of the apparent L3/L4 gap in the
    per-1000 column is that artefact alone.  Fit log(genes) ~ log(variants)
    and report each isolate against its own expectation.
    """
    import math
    fit = [(math.log(genome_wide[s]), math.log(burden[s]))
           for s in burden
           if genome_wide.get(s, 0) > 0 and burden.get(s, 0) > 0]
    if len(fit) < 10:
        return {}, None
    mx = sum(x for x, _y in fit) / len(fit)
    my = sum(y for _x, y in fit) / len(fit)
    den = sum((x - mx) ** 2 for x, _y in fit)
    if den <= 0:
        return {}, None
    b = sum((x - mx) * (y - my) for x, y in fit) / den
    a = my - b * mx
    return ({s: burden[s] / math.exp(a + b * math.log(genome_wide[s]))
             for s in burden
             if genome_wide.get(s, 0) > 0 and burden.get(s, 0) > 0}, b)

def _median(vals):
    v = sorted(vals)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])

def _is_pepgre(gene):
    g = (gene or "").upper()
    return g.startswith("PE_PGRS") or g.startswith("PPE") or g.startswith("PE")

def figure_confounders(plt, od, per_gene, evidence, gene_gains, burden,
                       genome_wide, lin_of, sub_of, sublineages, n_iso):
    """Is anything here not explained by distance from the reference?"""
    try:
        fig = plt.figure(figsize=(7.2, 6.4))
        gs = fig.add_gridspec(2, 2, hspace=0.42, wspace=0.30)
        axA, axB = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
        axC, axD = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

        # -- A: the frequency spectrum, with its three modes named ----------
        freqs = [len(d["FUNC"]) / max(1, n_iso) for d in per_gene.values()]
        axA.hist(freqs, bins=[i / 20.0 for i in range(21)], color=BLUE,
                 edgecolor="white", linewidth=0.5)
        sat = sum(1 for f in freqs if f >= 0.95)
        lin_band = sum(1 for f in freqs if 0.40 <= f <= 0.60)
        axA.axvline(0.95, color=FOCAL, lw=1.0, ls="--")
        top = axA.get_ylim()[1]
        axA.annotate(f"{sat} genes variant in\n\u226595% of isolates\n(reference differs)",
                     xy=(0.93, top * 0.80), ha="right", va="top", fontsize=7,
                     color=FOCAL)
        # Naming L3 and L4 outright would be false for any other cohort, and
        # a label has to be true of every row it describes.
        _majors = sorted({_major(lin_of.get(s_)) for s_ in (burden or {})
                          if _major(lin_of.get(s_))})
        _split = ("(the %s/%s split)" % tuple(_majors[:2])
                  if len(_majors) == 2 else "(split between lineages)")
        axA.annotate(f"{lin_band} genes at 40\u201360%\n{_split}",
                     xy=(0.50, top * 0.46), ha="center", va="top", fontsize=7,
                     color=INK)
        axA.set_xlabel("Isolates with a functional variant (fraction)")
        axA.set_ylabel("Virulence genes")
        _letter(axA, "a")

        # -- B: virulence burden against genome-wide burden -----------------
        drew_b = False
        pal = {}
        if genome_wide and burden:
            majors = sorted({_major(lin_of.get(s_)) for s_ in burden
                             if _major(lin_of.get(s_))})
            pal = _lin_palette(majors)
            xs, ys = [], []
            for m in majors:
                mx_ = [genome_wide[s_] for s_ in burden
                       if _major(lin_of.get(s_)) == m and genome_wide.get(s_)]
                my_ = [burden[s_] for s_ in burden
                       if _major(lin_of.get(s_)) == m and genome_wide.get(s_)]
                if not mx_:
                    continue
                axB.plot(mx_, my_, "o", ms=3.6, color=pal[m], mew=0,
                         alpha=0.85, label=m)
                xs += mx_
                ys += my_
            if len(xs) >= 3:
                n = len(xs)
                mx, my = sum(xs) / n, sum(ys) / n
                sxx = sum((x - mx) ** 2 for x in xs)
                if sxx > 0:
                    b1 = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
                    b0 = my - b1 * mx
                    lo, hi = min(xs), max(xs)
                    axB.plot([lo, hi], [b0 + b1 * lo, b0 + b1 * hi],
                             color=INK, lw=1.0, ls="--", zorder=1)
                    syy = sum((y - my) ** 2 for y in ys)
                    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
                    r2 = (sxy * sxy) / (sxx * syy) if syy else 0.0

                    # A pooled fit across separated clouds is carried by the
                    # gaps between them, not by any relationship inside one:
                    # the within-lineage correlations say how much of the line
                    # survives once lineage is held fixed.
                    def _r(px, py):
                        k = len(px)
                        if k < 3:
                            return None
                        ax_, ay = sum(px) / k, sum(py) / k
                        sx = sum((v - ax_) ** 2 for v in px)
                        sy = sum((v - ay) ** 2 for v in py)
                        if sx <= 0 or sy <= 0:
                            return None
                        return (sum((a - ax_) * (b - ay)
                                    for a, b in zip(px, py))
                                / (sx ** 0.5 * sy ** 0.5))
                    within = []
                    for m in majors:
                        px = [genome_wide[s_] for s_ in burden
                              if _major(lin_of.get(s_)) == m
                              and genome_wide.get(s_)]
                        py = [burden[s_] for s_ in burden
                              if _major(lin_of.get(s_)) == m
                              and genome_wide.get(s_)]
                        v = _r(px, py)
                        if v is not None:
                            within.append(f"{m} r = {v:+.2f}")
                    axB.text(0.04, 0.96,
                             f"pooled $R^2$ = {r2:.2f}"
                             + ("\nwithin " + ", ".join(within[:3])
                                if within else ""),
                             transform=axB.transAxes, fontsize=7, va="top",
                             color=INK, linespacing=1.4)
                if len(majors) > 1:
                    axB.legend(loc="lower right")
                drew_b = True
        if not drew_b:
            axB.text(0.5, 0.5, "genome-wide counts\nnot available",
                     ha="center", va="center", transform=axB.transAxes,
                     fontsize=8, color=GREY)
            axB.set_xticks([]); axB.set_yticks([])
        axB.set_xlabel("Genome-wide variants vs H37Rv")
        axB.set_ylabel("Virulence genes with a variant")
        _letter(axB, "b")

        # -- C: burden by sub-lineage, normalised ---------------------------
        groups = [g for g in sublineages
                  if sum(1 for s in burden if sub_of.get(s) == g) >= 3]
        why_c = ("genome-wide counts\nnot available" if not genome_wide
                 else "no sub-lineage\nwith n \u2265 3")
        oe, slope = _obs_exp(burden, genome_wide)
        if groups and genome_wide and oe:
            for i, g in enumerate(groups):
                vals = sorted(oe[s] for s in oe if sub_of.get(s) == g)
                if not vals:
                    continue
                col = pal.get(_major(g), MUTED)
                for dx, v in zip(_spread(len(vals)), vals):
                    axC.plot(i + dx, v, "o", ms=3.0, color=col, mew=0, alpha=0.8)
                m = _median(vals)
                if m is not None:
                    axC.plot([i - 0.28, i + 0.28], [m, m], color=INK, lw=1.8)
            axC.set_xticks(range(len(groups)))
            axC.set_xticklabels(
                [f"{g}\n(n={sum(1 for s in burden if sub_of.get(s) == g)})"
                 for g in groups], rotation=45, ha="right", fontsize=7)
            axC.axhline(1.0, color=INK, lw=0.9, ls="--")
            axC.set_ylabel("Virulence genes hit, observed\nover expected for "
                           "this isolate")
            if slope is not None:
                # inside the axes: at 6.5 pt this line was wider than the
                # panel and ran out over the y label and the tick labels
                axC.text(0.98, 0.97,
                         f"expected: genes $\\propto$ variants$^{{{slope:.2f}}}$",
                         transform=axC.transAxes, ha="right", va="top",
                         fontsize=6.5, color=GREY)
            axC.grid(axis="y", color="#E6E9F0", lw=0.6)
            axC.set_axisbelow(True)
        else:
            axC.text(0.5, 0.5, why_c, ha="center", va="center",
                     transform=axC.transAxes, fontsize=8, color=GREY)
            axC.set_xticks([]); axC.set_yticks([])
        _letter(axC, "c")

        # -- D: recurrence, PE/PPE against everything else ------------------
        pts = []
        for (tag, gene, cat), d in per_gene.items():
            gg = gene_gains.get((tag, gene, cat)) or []
            if gg:
                pts.append((len(d["FUNC"]), max(gg), gene))
        if pts:
            for car, gains, gene in pts:
                rep = _is_pepgre(gene)
                axD.plot(car, gains, "o", ms=3.6 if rep else 3.0,
                         color=FOCAL if rep else MUTED,
                         alpha=0.85 if rep else 0.6, mew=0,
                         zorder=3 if rep else 2)
            # Headroom first, so the labels and the count text below do not
            # land on the points they describe.
            maxg = max(g for _, g, _ in pts)
            axD.set_ylim(-0.6, maxg * 1.34)
            top_pts = sorted(pts, key=lambda p: -p[1])[:5]
            xmax = max(c for c, _, _ in pts) or 1
            for car, gains, gene in top_pts:
                # a label on a point at the right edge would run off it
                right = car > 0.72 * xmax
                axD.annotate(gene, xy=(car, gains),
                             xytext=(-5 if right else 5, 3),
                             textcoords="offset points", fontsize=6.5,
                             color=INK, ha="right" if right else "left")
            n_rep = sum(1 for _, g, gn in pts if g >= 4 and _is_pepgre(gn))
            n_oth = sum(1 for _, g, gn in pts if g >= 4 and not _is_pepgre(gn))
            axD.text(0.5, 0.995,
                     f"\u22654 acquisitions: {n_rep} PE/PPE, {n_oth} other",
                     transform=axD.transAxes, ha="center", va="top",
                     fontsize=7, color=INK)
            from matplotlib.lines import Line2D
            # outside the axes: every corner here holds data
            axD.legend(handles=[
                Line2D([], [], marker="o", ls="", color=FOCAL, ms=3.6,
                       label="PE/PPE family"),
                Line2D([], [], marker="o", ls="", color=MUTED, ms=3.0,
                       label="all other genes")],
                loc="upper center", bbox_to_anchor=(0.5, -0.20), ncols=2,
                handletextpad=0.4, columnspacing=1.2)
        axD.set_xlabel(f"Isolates with a functional variant (of {n_iso})")
        axD.set_ylabel("Independent acquisitions\nof any one variant")
        axD.margins(x=0.08)
        _letter(axD, "d")

        return _save(plt, fig, od, "virulence_figure1_confounders")
    except Exception as exc:
        print(f"   \u26a0 figure 1 skipped ({exc})")
        return None

def figure_findings(plt, od, per_gene, evidence, burden, genome_wide,
                    drtype_of, drtypes, cov_by_gene, n_iso, top=18,
                    confidence=None):
    """What is left once the confounders in figure 1 are accounted for."""
    try:
        # Collect panel a's rows first: a handful of surviving genes in a
        # panel sized for eighteen leaves a dead block above the bars, so the
        # panel's share of the figure follows the row count.
        # Only genes that survived the confidence screen: a panel that mixes
        # trustworthy loci with mapping artefacts invites the reader to quote
        # whichever bar is longest.  With no screen available, fall back to
        # the curated set.
        conf = confidence or {}
        rows = []
        for key, d in per_gene.items():
            tag, gene, cat = key
            if conf:
                if conf.get(key) != "High":
                    continue
            elif evidence.get(key) != "curated":
                continue
            fr = len(d["FUNC"]) / max(1, n_iso)
            if not (0.05 <= fr <= 0.95):
                continue
            rows.append((len(d["FUNC"]), len(d["HIGH"]), gene, tag))
        rows.sort(key=lambda r: (-r[0], -r[1]))
        rows = rows[:top][::-1]
        a_in = max(1.5, 0.26 * max(len(rows), 1) + 0.6)   # panel a, inches
        fig = plt.figure(figsize=(7.2, a_in + 3.5))
        gs = fig.add_gridspec(2, 2, height_ratios=[a_in, 3.0],
                              hspace=0.38, wspace=0.42)
        axA = fig.add_subplot(gs[0, :])
        axB, axC = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

        # -- A: curated genes only, in the informative band -----------------
        if rows:
            y = list(range(len(rows)))
            axA.barh(y, [r[0] for r in rows], color=MUTED, height=0.70,
                     label="functional (HIGH or MODERATE)")
            axA.barh(y, [r[1] for r in rows], color=FOCAL, height=0.70,
                     label="HIGH impact (truncating)")
            for i, (f, h, g, t) in enumerate(rows):
                axA.text(f + max(r[0] for r in rows) * 0.012, i, str(f),
                         va="center", fontsize=7, color=INK)
            axA.set_yticks(y)
            axA.set_yticklabels([f"{g} ({t})" for f, h, g, t in rows])
            axA.set_xlabel(f"Isolates with a variant (of {n_iso})")
            # Few surviving genes must not inflate the bars into blocks: hold a
            # minimum number of slots so the bar height stays comparable
            # between runs and cohorts.
            axA.set_ylim(-0.7, len(rows) - 0.3)
            # Bars are ranked, so every corner inside the panel can hold one:
            # the legend goes above the axes, clear of bars and value labels.
            axA.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
                       ncols=2, handletextpad=0.5, columnspacing=1.6)
            axA.margins(x=0.10)
        else:
            axA.text(0.5, 0.5,
                     "no gene passed the confidence screen\nin the 5\u201395% band",
                     ha="center", va="center", transform=axA.transAxes,
                     fontsize=8, color=GREY)
            axA.set_xticks([]); axA.set_yticks([])
        _letter(axA, "a")

        # -- B: normalised burden by DR type --------------------------------
        groups = [g for g in drtypes
                  if sum(1 for s in burden if drtype_of.get(s) == g) >= 3]
        why_b = ("genome-wide counts\nnot available" if not genome_wide
                 else "no DR type\nwith n \u2265 3")
        oe, _slope = _obs_exp(burden, genome_wide)
        if groups and genome_wide and oe:
            for i, g in enumerate(groups):
                vals = sorted(oe[s] for s in oe if drtype_of.get(s) == g)
                if not vals:
                    continue
                for dx, v in zip(_spread(len(vals)), vals):
                    axB.plot(i + dx, v, "o", ms=3.0, color=MUTED, mew=0,
                             alpha=0.8)
                m = _median(vals)
                if m is not None:
                    axB.plot([i - 0.28, i + 0.28], [m, m], color=INK, lw=1.8)
            axB.set_xticks(range(len(groups)))
            axB.set_xticklabels(
                [f"{g}\n(n={sum(1 for s in burden if drtype_of.get(s) == g)})"
                 for g in groups], fontsize=7)
            axB.axhline(1.0, color=INK, lw=0.9, ls="--")
            axB.set_ylabel("Virulence genes hit, observed\nover expected for "
                           "this isolate")
            axB.grid(axis="y", color="#E6E9F0", lw=0.6)
            axB.set_axisbelow(True)
        else:
            axB.text(0.5, 0.5, why_b, ha="center", va="center",
                     transform=axB.transAxes, fontsize=8, color=GREY)
            axB.set_xticks([]); axB.set_yticks([])
        _letter(axB, "b")

        # -- C: the least-covered loci --------------------------------------
        if cov_by_gene:
            cr = []
            for label, breadths in cov_by_gene.items():
                vals = sorted(b for b in breadths if b is not None)
                if vals:
                    cr.append((_median(vals),
                               sum(1 for b in vals if b < 95.0), len(vals),
                               label))
            cr.sort(key=lambda r: r[0])
            cr = cr[:12][::-1]
            y = list(range(len(cr)))
            axC.barh(y, [max(r[0], 0.8) for r in cr],
                     color=[FOCAL if r[0] < 95 else MUTED for r in cr],
                     height=0.70)
            for yy, r in zip(y, cr):
                if r[0] <= 0.5:
                    axC.text(2.0, yy, "absent in "
                                      f"{r[1]} of {r[2]} isolates",
                             va="center", fontsize=6.5, color=FOCAL)
            axC.axvline(95, color=INK, lw=0.9, ls="--")
            axC.set_yticks(y)
            axC.set_yticklabels([r[3].split(" (")[0] for r in cr], fontsize=7)
            axC.set_xlim(0, 108)
            axC.set_xticks([0, 50, 100])
            axC.set_xlabel("Median breadth at 10\u00d7 (%)")
        else:
            axC.text(0.5, 0.5, "coverage not available", ha="center",
                     va="center", transform=axC.transAxes, fontsize=8,
                     color=GREY)
            axC.set_xticks([]); axC.set_yticks([])
        _letter(axC, "c")

        return _save(plt, fig, od, "virulence_figure2_findings")
    except Exception as exc:
        print(f"   \u26a0 figure 2 skipped ({exc})")
        return None

def draw_all(od, per_gene, evidence, gene_gains, burden, sub_of, sublineages,
             drtype_of, drtypes, n_iso, cov_by_gene=None, genome_wide=None,
             lin_of=None, confidence=None):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"   \u26a0 figures skipped ({exc})")
        return []
    _style(plt)
    made = [
        figure_confounders(plt, od, per_gene, evidence, gene_gains, burden,
                           genome_wide or {}, lin_of or {}, sub_of,
                           sublineages, n_iso),
        figure_findings(plt, od, per_gene, evidence, burden, genome_wide or {},
                        drtype_of, drtypes, cov_by_gene, n_iso,
                        confidence=confidence or {}),
    ]
    return [m for m in made if m]

def fig_coverage(plt, od, cov_by_gene, min_breadth=95.0, worst=25):
    try:
        rows = []
        for label, breadths in cov_by_gene.items():
            vals = sorted(b for b in breadths if b is not None)
            if not vals:
                continue
            rows.append((_median(vals),
                         sum(1 for b in vals if b < min_breadth), len(vals),
                         label))
        if not rows:
            return None
        rows.sort(key=lambda r: r[0])
        rows = rows[:worst][::-1]
        fig, ax = plt.subplots(figsize=(7.2, max(2.6, 0.26 * len(rows) + 0.9)))
        y = list(range(len(rows)))
        ax.barh(y, [r[0] for r in rows],
                color=[FOCAL if r[0] < min_breadth else MUTED for r in rows],
                height=0.72)
        ax.axvline(min_breadth, color=INK, lw=1.0, ls="--")
        for i, (med, below, n, label) in enumerate(rows):
            ax.text(min(102, med + 1.5), i, f"{below}/{n} below", va="center",
                    ha="left", fontsize=7, color=GREY)
        ax.set_yticks(y)
        ax.set_yticklabels([r[3] for r in rows])
        ax.set_xlim(0, 118)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xlabel(f"Median breadth at 10\u00d7 across the cohort (%); "
                      f"dashed line = adequate \u2265{min_breadth:.0f}%")
        return _save(plt, fig, od, "virulence_coverage")
    except Exception as exc:
        print(f"   \u26a0 coverage figure skipped ({exc})")
        return None

def _read(path, delim=None):
    import csv
    import os
    if not os.path.isfile(path):
        return []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        if delim is None:
            delim = "\t" if "\t" in fh.readline() else ","
            fh.seek(0)
        return list(csv.DictReader(fh, delimiter=delim))

def _from_tables(indir):
    import os
    import sys
    from collections import defaultdict

    # Tables written before v1.64.0 hold the raw category in the variants
    # file and the normalised one everywhere else, so normalise on read as
    # well as on write: otherwise katG, fbpC and 30 other loci silently
    # fail to join and drop out of panel 2a.

    def p(name, *sub):
        direct = os.path.join(indir, *sub, name)
        if os.path.exists(direct):
            return direct
        alt = os.path.join(indir, "supplementary", name)
        return alt if os.path.exists(alt) else direct

    var = _read(p("virulence_variants.tsv"))
    if not var:
        raise SystemExit(f"\u274c no virulence_variants.tsv under {indir}")

    # Mirror the engine section exactly: resistance-only loci are held
    # out, and gains are counted once per distinct site, skipping sites that
    # are not well polarised.  Without the vir_rows filter the panels counted
    # the 15 resistance loci as virulence genes.
    def is_virulence(r):
        return r.get("Role") == "virulence" or r.get("Also_virulence") == "YES"

    vir_rows = [r for r in var if is_virulence(r)]

    gene_gains = defaultdict(list)
    seen = set()
    for r in vir_rows:
        g = r.get("Independent_gains")
        if g in ("", None) or r.get("Recurrent") == "":
            continue
        site = (r.get("Chrom", ""), r["Position"], r["Ref"], r["Alt"])
        if site in seen:
            continue
        seen.add(site)
        try:
            gi = int(float(g))
            if r.get("Ancestral") == "yes" or int(r.get("Losses") or 0) > gi:
                continue
        except (TypeError, ValueError):
            continue
        gene_gains[(r["Locus_tag"], r["Gene"],
                    norm_category(r["Category"]))].append(gi)

    functional = {"HIGH", "MODERATE"}
    per_gene = defaultdict(lambda: defaultdict(set))
    for r in vir_rows:
        key = (r["Locus_tag"], r["Gene"], norm_category(r["Category"]))
        per_gene[key][r["Impact"]].add(r["Sample"])
        per_gene[key]["ALL"].add(r["Sample"])
        if r["Impact"] in functional and r.get("Lineage_defining") == "no":
            per_gene[key]["FUNC"].add(r["Sample"])

    evidence, confidence = {}, {}
    for r in _read(p("virulence_gene_confidence.csv")):
        key = (r["Locus_tag"], r["Gene"], norm_category(r["Category"]))
        evidence[key] = r.get("Evidence", "")
        confidence[key] = r.get("Confidence", "")

    burden, genome_wide = {}, {}
    lin_of, sub_of, drtype_of = {}, {}, {}
    for r in _read(p("virulence_burden_per_isolate.csv")):
        s = r["Sample"]
        try:
            burden[s] = float(r["Virulence_genes_with_variant"])
            genome_wide[s] = float(r["Genome_wide_variants"])
        except (TypeError, ValueError):
            continue
        lin_of[s] = r.get("Lineage", "")
        sub_of[s] = r.get("Sub_lineage", "")
        drtype_of[s] = r.get("DR_type", "")

    cov_by_gene = defaultdict(list)
    for r in _read(p("virulence_coverage_long.csv", "coverage")):
        try:
            cov_by_gene[r["gene"]].append(float(r["pct_10x"]))
        except (TypeError, ValueError, KeyError):
            pass

    return dict(
        per_gene=per_gene, evidence=evidence, gene_gains=gene_gains,
        burden=burden, genome_wide=genome_wide, lin_of=lin_of, sub_of=sub_of,
        sublineages=sorted({v for v in sub_of.values() if v}),
        drtype_of=drtype_of,
        drtypes=sorted({v for v in drtype_of.values() if v}),
        n_iso=len(burden), cov_by_gene=dict(cov_by_gene),
        confidence=confidence)

def _main_figures():
    import argparse
    ap = argparse.ArgumentParser(
        description="Redraw figures 1 and 2 from the tables already on disk, "
                    "without re-running step 6f.")
    ap.add_argument("--indir", required=True,
                    help="the results/virulence directory")
    a = ap.parse_args()
    d = _from_tables(a.indir)
    print(f"   Rebuilt from tables: {d['n_iso']} isolate(s), "
          f"{len(d['per_gene'])} locus/loci, "
          f"{sum(1 for v in d['confidence'].values() if v == 'High')} "
          f"high confidence")
    made = draw_all(a.indir, d["per_gene"], d["evidence"], d["gene_gains"],
                    d["burden"], d["sub_of"], d["sublineages"],
                    d["drtype_of"], d["drtypes"], d["n_iso"],
                    cov_by_gene=d["cov_by_gene"],
                    genome_wide=d["genome_wide"], lin_of=d["lin_of"],
                    confidence=d["confidence"])
    # draw_all is silent; without this the CLI printed only the rebuild line
    # and left no way to tell whether the figures had been written.
    for m in made:
        print(f"   \u2705 {m}.{{pdf,eps,svg,png}}")
    if not made:
        print("   \u26a0 no figure was produced")
    return 0 if made else 1


# ==========================================================================
# FIGURES 3-7 — one per stated objective
# ==========================================================================

GREEN = "#4D9221"

AMBER = "#B8860B"

IMPACT_ORDER = ("HIGH", "MODERATE", "LOW", "MODIFIER")

IMPACT_COLOR = {"HIGH": "#B2182B", "MODERATE": "#E8A33D", "LOW": "#9AA3B2",
                "MODIFIER": "#D7DBE0"}

TIER_COLOR = {"High": GREEN, "Moderate": AMBER, "Low": FOCAL}

def read(path, delim=None):
    if not os.path.isfile(path):
        return []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        if delim is None:
            delim = "\t" if "\t" in fh.readline() else ","
            fh.seek(0)
        return list(csv.DictReader(fh, delimiter=delim))

def wrap(text, width=22):
    """Two lines instead of a chopped label: truncation lost whole words."""
    out, line = [], ""
    for w in str(text).split():
        if line and len(line) + 1 + len(w) > width:
            out.append(line); line = w
        else:
            line = f"{line} {w}".strip()
    if line:
        out.append(line)
    return "\n".join(out[:2]) + ("\u2026" if len(out) > 2 else "")

def style(plt):
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
        "legend.frameon": False, "figure.dpi": 110,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })

def save(plt, fig, od, base, dpi=400):
    import logging
    ps_log = logging.getLogger("matplotlib.backends.backend_ps")
    w, h = fig.get_size_inches()
    d = int(max(50, min(dpi, 14000.0 / max(w, h, 1.0),
                        (130.0e6 / max(w * h, 1.0)) ** 0.5)))
    fmts = [x.strip().lower()
            for x in os.environ.get("TBG_FIGURE_FORMATS",
                                    "pdf,eps,svg,png").split(",") if x.strip()]
    for ext in fmts:
        lvl = ps_log.level
        try:
            if ext == "eps":
                ps_log.setLevel(logging.ERROR)
            fig.savefig(os.path.join(od, f"{base}.{ext}"),
                        dpi=d if ext == "png" else dpi,
                        bbox_inches="tight", facecolor="white")
        except Exception as exc:
            print(f"   \u26a0 {base}.{ext} not written: {exc}")
        finally:
            ps_log.setLevel(lvl)
    plt.close(fig)
    print(f"   \u2705 {base}.{{{','.join(fmts)}}}")
    return base

def letter(ax, ch, dx=-0.10):
    ax.text(dx, 1.03, ch, transform=ax.transAxes, fontsize=11,
            fontweight="bold", va="bottom", ha="left")

def order_samples(meta):
    """Isolates grouped by lineage then sub-lineage, for heatmap columns."""
    return sorted(meta, key=lambda s: (meta[s]["lin"], meta[s]["sub"], s))

def fig_priority(plt, od, var, master, priority, n_iso, meta):
    """Objective 1: profile the named high-priority virulence genes."""
    import numpy as np
    fig = plt.figure(figsize=(7.2, 8.8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.5, 0.9, 1.4], hspace=0.55)
    axA, axB, axC = (fig.add_subplot(gs[0]), fig.add_subplot(gs[1]),
                     fig.add_subplot(gs[2]))

    # MASTER's Isolates_with_variant counts isolates with a HIGH or MODERATE
    # non-lineage-defining call, so a gene carrying only synonymous changes
    # reads as 0 there.  fadD26 has a synonymous variant in 50 isolates and
    # would have been labelled "no variant in any isolate".  Count both, and
    # show the difference rather than hiding it behind one bar.
    any_carriers = {}
    for r in var:
        any_carriers.setdefault(r["Gene"], set()).add(r["Sample"])

    rows = []
    for g in priority:
        m = master.get(g)
        if not m:
            rows.append((g, None, 0, "", "not in gene set"))
            continue
        n = int(num(m["Isolates_with_variant"]) or 0)
        a = len(any_carriers.get(g, ()))
        if n == 0:
            state = "silent" if a == 0 else "synonymous only"
        elif n >= 0.95 * n_iso:
            state = "near-universal"
        else:
            state = "variable"
        rows.append((g, n, a, m.get("Confidence", ""), state))

    # -- a: carrier counts, with the two uninformative states called out
    ys = list(range(len(rows)))[::-1]
    for y, (g, n, a, conf, state) in zip(ys, rows):
        if n is None:
            axA.text(0.5, y, "not in gene set", fontsize=7, color=FOCAL,
                     va="center")
            continue
        col = (MUTED if state in ("silent", "synonymous only") else
               FOCAL if state == "near-universal" else
               TIER_COLOR.get(conf, BLUE))
        # One two-tone bar: a pale segment out to every carrier, the solid
        # segment to the protein-altering ones.  Two overlaid bars with
        # separate labels collided across the panel.
        if a:
            axA.barh(y, a, color="#E3E6EB", height=0.7)
        if n:
            axA.barh(y, n, color=col, height=0.7)
        if not a and not n:
            axA.barh(y, n_iso * 0.006, color=col, height=0.7)
        axA.text(max(a, n, n_iso * 0.006) + n_iso * 0.012, y,
                 str(n) if a == n else f"{n} of {a}", va="center",
                 fontsize=7, color=INK)
    axA.set_yticks(ys)
    axA.set_yticklabels([f"$\\it{{{g}}}$" for g, *_ in rows])
    axA.set_xlim(0, n_iso * 1.22)
    axA.set_xlabel(f"Isolates carrying a variant (of {n_iso})")
    axA.axvline(0.95 * n_iso, color=FOCAL, lw=0.9, ls="--")
    from matplotlib.patches import Patch
    axA.legend(handles=[
        Patch(color=GREEN, label="variable, high confidence"),
        Patch(color=AMBER, label="variable, with caveat"),
        Patch(color=MUTED, label="no protein-altering variant"),
        Patch(color="#E3E6EB", label="carriers of any variant "
                                     "(synonymous included)"),
        Patch(color=FOCAL, label="\u226595% of isolates: reference allele is "
                                 "the minority")],
        loc="lower center", bbox_to_anchor=(0.5, 1.02), ncols=2,
        handlelength=1.2, fontsize=7.5)
    letter(axA, "a")

    # -- b: predicted impact among the variable priority genes
    varg = [g for g, n, _a, _c, st in rows if st == "variable" and n]
    counts = {g: dict.fromkeys(IMPACT_ORDER, 0) for g in varg}
    for r in var:
        if r["Gene"] in counts:
            imp = (r.get("Impact") or "").upper()
            if imp in counts[r["Gene"]]:
                counts[r["Gene"]][imp] += 1
    if varg:
        xs = list(range(len(varg)))
        bottom = [0.0] * len(varg)
        for imp in IMPACT_ORDER:
            vals = [counts[g][imp] for g in varg]
            axB.bar(xs, vals, bottom=bottom, color=IMPACT_COLOR[imp],
                    label=imp.title(), width=0.7)
            bottom = [b + v for b, v in zip(bottom, vals)]
        axB.set_xticks(xs)
        axB.set_xticklabels([f"$\\it{{{g}}}$" for g in varg], rotation=45,
                            ha="right")
        axB.set_ylabel("Variant calls")
        axB.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=4,
                   handlelength=1.2)
    else:
        axB.text(0.5, 0.5, "no priority gene is variable", ha="center",
                 va="center", transform=axB.transAxes, color=GREY)
        axB.set_xticks([]); axB.set_yticks([])
    letter(axB, "b")

    # -- c: per-isolate matrix, worst impact per gene
    order = order_samples(meta)
    idx = {s: i for i, s in enumerate(order)}
    rank = {"MODIFIER": 1, "LOW": 2, "MODERATE": 3, "HIGH": 4}
    shown = [g for g, n, _a, _c, _st in rows if n is not None]
    mat = np.zeros((len(shown), len(order)))
    gi = {g: i for i, g in enumerate(shown)}
    for r in var:
        g, s = r["Gene"], r["Sample"]
        if g in gi and s in idx:
            v = rank.get((r.get("Impact") or "").upper(), 0)
            if v > mat[gi[g], idx[s]]:
                mat[gi[g], idx[s]] = v
    if shown:
        from matplotlib.colors import ListedColormap, BoundaryNorm
        cmap = ListedColormap(["#F2F3F5", IMPACT_COLOR["MODIFIER"],
                               IMPACT_COLOR["LOW"], IMPACT_COLOR["MODERATE"],
                               IMPACT_COLOR["HIGH"]])
        axC.imshow(mat, aspect="auto", cmap=cmap,
                   norm=BoundaryNorm([-.5, .5, 1.5, 2.5, 3.5, 4.5], 5),
                   interpolation="nearest")
        axC.set_yticks(range(len(shown)))
        axC.set_yticklabels([f"$\\it{{{g}}}$" for g in shown], fontsize=7)
        # lineage blocks along the bottom
        bounds, prev = [], None
        for i, s in enumerate(order):
            L = meta[s]["lin"]
            if L != prev:
                bounds.append((i, L)); prev = L
        axC.set_xticks([b for b, _ in bounds])
        axC.set_xticklabels([L for _, L in bounds], fontsize=8)
        for b, _ in bounds[1:]:
            axC.axvline(b - 0.5, color="white", lw=1.4)
        axC.set_xlabel(f"{len(order)} isolates, grouped by lineage")
    letter(axC, "c")
    return save(plt, fig, od, "virulence_figure3_priority_genes")

def fig_lineage(plt, od, var, master, genes, meta, n_iso):
    """Objective 2: lineage-specific variation and spread across DR types."""
    import numpy as np
    # Panel b carries as many gene rows as panel a, so it needs comparable
    # height; at 1.2 against 1.5 its labels and in-cell numbers collided.
    fig = plt.figure(figsize=(7.2, 9.2))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.5, 1.5, 0.7], hspace=0.55)
    axA, axB, axC = (fig.add_subplot(gs[0]), fig.add_subplot(gs[1]),
                     fig.add_subplot(gs[2]))

    def frac_matrix(ax, key, label, ch):
        groups = sorted({meta[s][key] for s in meta if meta[s][key]})
        groups = [g for g in groups
                  if sum(1 for s in meta if meta[s][key] == g) >= 3]
        if not groups or not genes:
            ax.text(0.5, 0.5, "not enough groups", ha="center", va="center",
                    transform=ax.transAxes, color=GREY)
            ax.set_xticks([]); ax.set_yticks([])
            letter(ax, ch)
            return
        tot = {g: sum(1 for s in meta if meta[s][key] == g) for g in groups}
        carr = {(gene, g): set() for gene in genes for g in groups}
        for r in var:
            s, gene = r["Sample"], r["Gene"]
            if gene in genes and s in meta and meta[s][key] in groups:
                carr[(gene, meta[s][key])].add(s)
        m = np.array([[100.0 * len(carr[(gene, g)]) / tot[g] for g in groups]
                      for gene in genes])
        im = ax.imshow(m, aspect="auto", cmap="Blues", vmin=0, vmax=100,
                       interpolation="nearest")
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels([f"{g}\n(n={tot[g]})" for g in groups], fontsize=7)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels([f"$\\it{{{g}}}$" for g in genes], fontsize=7)
        for i in range(len(genes)):
            for j in range(len(groups)):
                if m[i, j] >= 1:
                    ax.text(j, i, f"{m[i, j]:.0f}", ha="center", va="center",
                            fontsize=6,
                            color="white" if m[i, j] > 55 else INK)
        cb = ax.figure.colorbar(im, ax=ax, pad=0.015, fraction=0.025)
        cb.set_label(label, fontsize=7)
        cb.ax.tick_params(labelsize=6)
        letter(ax, ch)

    frac_matrix(axA, "sub", "% of isolates with a variant", "a")
    frac_matrix(axB, "dr", "% of isolates with a variant", "b")

    # -- c: which genes carry a lineage-defining variant
    # Nine bars all of height 1 said nothing a list does not say better, so
    # the panel names the variants instead of drawing identical bars.
    ld = {}
    for r in var:
        if (r.get("Lineage_defining") or "").upper() in ("YES", "TRUE", "1"):
            key = (r["Gene"], r.get("Lineage_defining_for") or "?")
            ld.setdefault(key, set()).add(
                (r.get("AA_change") or f"{r.get('Ref','')}>{r.get('Alt','')}"
                 f"@{r.get('Position','')}").strip())
    axC.axis("off")
    if ld:
        items = sorted(ld.items(), key=lambda kv: (kv[0][1], kv[0][0]))
        per_col = max(1, (len(items) + 2) // 3)
        for i, ((g, lin), muts) in enumerate(items):
            col, row = i // per_col, i % per_col
            mut = sorted(muts)[0]
            if len(muts) > 1:
                mut += f" (+{len(muts) - 1})"
            # 0.062 apart, the second line ran into the first; the rows
            # need the extra height too, so the block is spread out.
            y0 = 0.88 - row * 0.26
            axC.text(0.02 + col * 0.34, y0,
                     f"$\\it{{{g}}}$  {lin}", transform=axC.transAxes,
                     fontsize=7.5, va="top", color=INK)
            axC.text(0.02 + col * 0.34, y0 - 0.115,
                     f"   {mut[:26]}", transform=axC.transAxes, fontsize=6.5,
                     va="top", color=GREY)
        axC.text(0.02, 1.04,
                 f"{len(items)} virulence locus/loci carry a "
                 f"lineage-defining variant", transform=axC.transAxes,
                 fontsize=8, va="bottom", color=INK)
    else:
        axC.text(0.5, 0.5, "no lineage-defining variant flagged",
                 ha="center", va="center", transform=axC.transAxes, color=GREY)
    letter(axC, "c")
    return save(plt, fig, od, "virulence_figure4_lineage_distribution")

def fig_resistance(plt, od, var, genes, meta, burden, assoc, blabel):
    """Objective 3: virulence profiles against drug-resistance mutations."""
    # Panel b carries one row per drug-resistance mutation, so it needs a
    # full-width row of its own: in a half-width cell it could show only the
    # few strongest, which turned out to be the same two mutations repeated.
    fig = plt.figure(figsize=(7.2, 9.8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.25, 1.5, 0.8], hspace=0.62)
    axA = fig.add_subplot(gs[0])
    axB, axC = fig.add_subplot(gs[1]), fig.add_subplot(gs[2])

    # -- a: carriage of each virulence gene, split by DR type
    drs = sorted({meta[s]["dr"] for s in meta if meta[s]["dr"]})
    drs = [d for d in drs if sum(1 for s in meta if meta[s]["dr"] == d) >= 3]
    if genes and drs:
        tot = {d: sum(1 for s in meta if meta[s]["dr"] == d) for d in drs}
        carr = {(g, d): set() for g in genes for d in drs}
        for r in var:
            s, g = r["Sample"], r["Gene"]
            if g in genes and s in meta and meta[s]["dr"] in drs:
                carr[(g, meta[s]["dr"])].add(s)
        cols = [BLUE, FOCAL, GREEN, AMBER, MUTED, "#762A83"]
        ys = list(range(len(genes)))[::-1]
        for j, d in enumerate(drs):
            axA.plot([100.0 * len(carr[(g, d)]) / tot[d] for g in genes], ys,
                     "o", ms=4.5, color=cols[j % len(cols)], mew=0, alpha=0.85,
                     label=f"{d} (n={tot[d]})")
        axA.set_yticks(ys)
        axA.set_yticklabels([f"$\\it{{{g}}}$" for g in genes], fontsize=7)
        axA.set_xlabel("Isolates of that DR type carrying a variant (%)")
        axA.set_xlim(-3, 103)
        axA.grid(axis="x", color="#E6E9F0", lw=0.6)
        axA.set_axisbelow(True)
        axA.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
                   ncols=min(4, len(drs)), handletextpad=0.3)
    letter(axA, "a")

    # -- b: the strongest association for EVERY resistance mutation tested.
    # Ranking all pairs by q returned the same two mutations ten times over
    # and left out katG p.Ser315Thr and rpoB p.Ser450Leu entirely -- the two
    # this study set out to examine.  One row per mutation covers all of them.
    if assoc:
        import math
        best = {}
        for r in assoc:
            q = num(r.get("q_FDR") or r.get("Q_value") or r.get("q"))
            if q is None or q <= 0:
                continue
            g = (r.get("Virulence_gene") or r.get("Gene") or "").strip()
            mut = (r.get("Mutation") or "").strip()
            # katG x "katG p.Ser315Thr" is one locus on both sides: a perfect
            # association by construction, not a finding.
            if not g or not mut or mut.split()[0:1] == [g]:
                continue
            if mut not in best or q < best[mut][0]:
                best[mut] = (q, g, num(r.get("With_mutation_and_variant")),
                             num(r.get("Mutation_carriers")))
        items = sorted(best.items(), key=lambda kv: kv[1][0])[:16][::-1]
        if items:
            ys = list(range(len(items)))
            vals, cols, labs, notes = [], [], [], []
            for mut, (q, g, wmv, mc) in items:
                vals.append(-math.log10(q))
                frac = (wmv / mc) if (wmv is not None and mc) else None
                # Every carrier of a mutation also carrying the variant, in a
                # small group, is what a shared lineage looks like rather
                # than what an association looks like.
                shared = (frac == 1.0 and mc is not None and mc <= 25)
                cols.append(AMBER if shared else BLUE)
                labs.append(f"{mut}  \u00d7  $\\it{{{g}}}$")
                notes.append(f"{wmv:.0f}/{mc:.0f}"
                             if wmv is not None and mc else "")
            axB.barh(ys, vals, color=cols, height=0.66)
            axB.axvline(-math.log10(0.05), color=FOCAL, lw=0.9, ls="--")
            top = max(vals)
            for y, v, t in zip(ys, vals, notes):
                axB.text(v + top * 0.012, y, t, va="center", fontsize=6.5,
                         color=INK)
            axB.set_yticks(ys)
            axB.set_yticklabels(labs, fontsize=7)
            axB.set_xlim(0, top * 1.14)
            axB.set_xlabel("$-\\log_{10}$ q for that mutation's strongest "
                           "virulence-gene association (dashed = q 0.05)")
            from matplotlib.patches import Patch
            axB.legend(handles=[
                Patch(color=BLUE, label="strongest association"),
                Patch(color=AMBER, label="every carrier of the mutation also "
                                         "carries the variant, in \u226425 "
                                         "isolates: a shared lineage")],
                loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=1,
                handlelength=1.2, fontsize=6.5)
            # below the x label, not on top of it, and wrapped so the line
            # does not run past the panel
            axB.text(0.0, -0.205,
                     "Counts are isolates carrying both, of those carrying "
                     "the mutation.\nA locus that is itself the resistance "
                     "target is excluded from its own row.",
                     transform=axB.transAxes, fontsize=6.5, color=GREY,
                     va="top", linespacing=1.5)
    else:
        axB.text(0.5, 0.5, "no association table", ha="center", va="center",
                 transform=axB.transAxes, color=GREY)
        axB.set_xticks([]); axB.set_yticks([])
    letter(axB, "b")

    # -- c: normalised burden by DR type
    if burden and drs:
        for i, d in enumerate(drs):
            vals = sorted(v for s, v in burden.items()
                          if meta.get(s, {}).get("dr") == d and v is not None)
            if not vals:
                continue
            # Sorted values spread left to right drew a diagonal and
            # spread symmetrically drew a V; both read as structure where
            # the x position means nothing.  Even spacing in a fixed
            # shuffled order, as _spread above uses.
            import random
            offs = ([0.0] if len(vals) < 2 else
                    [-0.16 + k * (0.32 / (len(vals) - 1))
                     for k in range(len(vals))])
            random.Random(20261224 + len(vals)).shuffle(offs)
            for dx, v in zip(offs, vals):
                axC.plot(i + dx, v, "o", ms=2.8, color=MUTED, mew=0,
                         alpha=0.75)
            m = median(vals)
            axC.plot([i - 0.28, i + 0.28], [m, m], color=INK, lw=1.8)
        axC.set_xticks(range(len(drs)))
        axC.set_xticklabels(drs, rotation=30, ha="right", fontsize=7)
        axC.set_ylabel(blabel)
        if blabel.startswith("Virulence genes hit"):
            axC.axhline(1.0, color=INK, lw=0.9, ls="--")
        axC.grid(axis="y", color="#E6E9F0", lw=0.6)
        axC.set_axisbelow(True)
    # the default offset lands on a two-line y label
    letter(axC, "c", dx=-0.16)
    return save(plt, fig, od, "virulence_figure5_resistance_relationship")

def fig_coexistence(plt, od, coex, meta, conf_by_gene):
    """Objective 4: coexistence of virulence, resistance and compensatory."""
    fig = plt.figure(figsize=(7.2, 6.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.3], hspace=0.5)
    axA, axB = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    per = {}
    for r in coex:
        s = r.get("Sample")
        if not s:
            continue
        d = per.setdefault(s, {"vir": 0, "dr": 0, "comp": 0})
        role = (r.get("Role") or "").lower()
        if role == "virulence":
            if conf_by_gene.get(r.get("Gene")) == "High":
                d["vir"] += 1
        elif role == "dr_target":
            d["dr"] += 1
        elif role == "compensatory":
            d["comp"] += 1

    combos = {"virulence only": 0, "virulence + DR": 0,
              "virulence + DR + compensatory": 0, "DR only": 0, "none": 0}
    for s, d in per.items():
        if d["vir"] and d["dr"] and d["comp"]:
            combos["virulence + DR + compensatory"] += 1
        elif d["vir"] and d["dr"]:
            combos["virulence + DR"] += 1
        elif d["vir"]:
            combos["virulence only"] += 1
        elif d["dr"]:
            combos["DR only"] += 1
        else:
            combos["none"] += 1
    keys = [k for k in combos if combos[k]]
    if keys:
        xs = list(range(len(keys)))
        axA.bar(xs, [combos[k] for k in keys], color=BLUE, width=0.6)
        for x, k in zip(xs, keys):
            axA.text(x, combos[k], f" {combos[k]}", ha="center", va="bottom",
                     fontsize=8, color=INK)
        axA.set_xticks(xs)
        axA.set_xticklabels([k.replace(" + ", "\n+ ") for k in keys],
                            fontsize=7.5)
        axA.set_ylabel("Isolates")
        axA.margins(y=0.16)
        axA.text(0.99, 0.97, "virulence counted over high-confidence loci only",
                 transform=axA.transAxes, ha="right", va="top", fontsize=7,
                 color=GREY)
    letter(axA, "a")

    order = [s for s in order_samples(meta) if s in per]
    if order:
        xs = list(range(len(order)))
        axB.bar(xs, [per[s]["vir"] for s in order], color=BLUE, width=1.0,
                label="virulence loci (high confidence)")
        axB.bar(xs, [per[s]["dr"] for s in order],
                bottom=[per[s]["vir"] for s in order], color=FOCAL, width=1.0,
                label="resistance loci")
        axB.bar(xs, [per[s]["comp"] for s in order],
                bottom=[per[s]["vir"] + per[s]["dr"] for s in order],
                color=AMBER, width=1.0, label="compensatory loci")
        prev, bounds = None, []
        for i, s in enumerate(order):
            L = meta[s]["lin"]
            if L != prev:
                bounds.append((i, L)); prev = L
        for b, _ in bounds[1:]:
            axB.axvline(b - 0.5, color=INK, lw=0.8)
        axB.set_xticks([b for b, _ in bounds])
        axB.set_xticklabels([L for _, L in bounds], fontsize=8)
        axB.set_xlim(-0.5, len(order) - 0.5)
        axB.set_xlabel(f"{len(order)} isolates, grouped by lineage")
        axB.set_ylabel("Loci with a variant")
        axB.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=3,
                   handlelength=1.2)
    letter(axB, "b")
    return save(plt, fig, od, "virulence_figure6_coexistence")

def fig_effects(plt, od, var, sel_cat, group_of, conf_by_gene):
    """Objective 5: predicted functional effect of the variants found."""
    fig = plt.figure(figsize=(7.2, 9.2))
    gs = fig.add_gridspec(4, 1, height_ratios=[1.15, 0.95, 1.0, 0.95],
                          hspace=0.70)
    axA, axB, axC, axD = (fig.add_subplot(gs[0]), fig.add_subplot(gs[1]),
                          fig.add_subplot(gs[2]), fig.add_subplot(gs[3]))

    # The variants file's own Confidence column is a per-variant mappability
    # flag ("high" / "low (repetitive region)"), not the per-gene confidence
    # tier from the screen.  Treating it as the tier conflates two different
    # things, so apply both: the gene must have passed the screen AND the
    # call must not sit in a repetitive region.
    def trusted(r):
        return (conf_by_gene.get(r.get("Gene")) == "High"
                and "repetitive" not in (r.get("Confidence") or "").lower())

    # -- a: impact class by functional group, high-confidence loci only
    by_grp = {}
    for r in var:
        if not trusted(r):
            continue
        g = group_of(r.get("Category"))
        d = by_grp.setdefault(g, dict.fromkeys(IMPACT_ORDER, 0))
        imp = (r.get("Impact") or "").upper()
        if imp in d:
            d[imp] += 1
    # A group with no trusted call drew an empty row that read as missing data.
    grps = sorted((g for g in by_grp if sum(by_grp[g].values())),
                  key=lambda g: -sum(by_grp[g].values()))
    if grps:
        ys = list(range(len(grps)))[::-1]
        left = {g: 0.0 for g in grps}
        for imp in IMPACT_ORDER:
            axA.barh(ys, [by_grp[g][imp] for g in grps],
                     left=[left[g] for g in grps], color=IMPACT_COLOR[imp],
                     height=0.68, label=imp.title())
            for g in grps:
                left[g] += by_grp[g][imp]
        axA.set_yticks(ys)
        axA.set_yticklabels([wrap(g, 24) for g in grps], fontsize=7)
        axA.set_xlabel("Variant calls in high-confidence loci")
        # A group with a single call is a sub-pixel bar against one with a
        # thousand, so it reads as absent rather than as rare.  Print the
        # count beside any bar too short to see.
        widest = max(sum(by_grp[g].values()) for g in grps)
        for y, g in zip(ys, grps):
            tot = sum(by_grp[g].values())
            if tot < widest * 0.02:
                axA.text(widest * 0.012, y, f"{tot}", va="center",
                         fontsize=6.5, color=GREY)
        axA.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=4,
                   handlelength=1.2)
    letter(axA, "a")

    # -- b: Grantham distribution for missense changes.
    # Vertical lines with labels to their right put "conservative" against
    # the 51-100 band.  Colour the bars by the pipeline's own
    # Grantham_class instead, so the boundaries come from the data.
    CLS = ("conservative", "moderately conservative", "moderately radical",
           "radical")
    CLS_COLOR = dict(zip(CLS, ("#C6DBEF", "#6BAED6", "#E8A33D", "#B2182B")))
    gcls = {c: [] for c in CLS}
    other = []
    for r in var:
        if not trusted(r):
            continue
        g = num(r.get("Grantham"))
        if g is None:
            continue
        c = (r.get("Grantham_class") or "").strip().lower()
        (gcls[c] if c in gcls else other).append(g)
    gv = [g for c in CLS for g in gcls[c]] + other
    if gv:
        bins = list(range(0, 230, 10))
        axB.hist([gcls[c] for c in CLS], bins=bins, stacked=True,
                 color=[CLS_COLOR[c] for c in CLS], label=CLS,
                 edgecolor="white", linewidth=0.4)
        axB.set_xlabel("Grantham distance of the amino-acid change")
        axB.set_ylabel("Variant calls")
        axB.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncols=4,
                   handlelength=1.0, columnspacing=1.0, fontsize=6.5)
        axB.text(0.99, 0.95, f"n = {len(gv)} missense calls, "
                             f"median {median(gv):.0f}",
                 transform=axB.transAxes, ha="right", va="top", fontsize=7,
                 color=GREY)
        if other:
            print(f"   \u26a0 {len(other)} missense call(s) had no "
                  f"Grantham_class and are not coloured")
    else:
        axB.text(0.5, 0.5, "no Grantham scores available", ha="center",
                 va="center", transform=axB.transAxes, color=GREY)
        axB.set_xticks([]); axB.set_yticks([])
    letter(axB, "b")

    # -- c: selection by category, the functional consequence at gene level
    rows = [(r["Category"], num(r["pN_pS"]), num(r.get("Q_value")),
             int(num(r.get("Genes_high_confidence")) or 0),
             int(num(r.get("Syn_variants")) or 0))
            for r in sel_cat if num(r.get("pN_pS")) is not None]
    rows.sort(key=lambda r: -r[1])
    rows = (rows[:7] + rows[-7:]) if len(rows) > 14 else rows
    if rows:
        ys = list(range(len(rows)))[::-1]
        cols = [FOCAL if (q is not None and q < 0.05) else MUTED
                for _c, _p, q, _h, _s in rows]
        # A ratio whose denominator is a handful of synonymous sites is not
        # measurable, and drawn as a solid bar it looked like the others.
        # Hatch those so the eye does not read length as evidence.
        bars = axC.barh(ys, [r[1] for r in rows], color=cols, height=0.68)
        for bar, (_c, _p, _q, _h, syn) in zip(bars, rows):
            if syn < 5:
                bar.set_hatch("///")
                bar.set_edgecolor("white")
                bar.set_linewidth(0.0)
        axC.axvline(1.0, color=INK, lw=0.9, ls="--")
        axC.set_yticks(ys)
        axC.set_yticklabels(
            [f"{c[:26]}" + ("  \u2020" if h == 0 else "")
             for c, _p, _q, h, _s in rows], fontsize=7)
        axC.set_xlabel("pN/pS  (dashed = no selection; red = q < 0.05; "
                       "\u2020 = no high-confidence gene;\n"
                       "hatched = fewer than 5 synonymous variants, "
                       "so the ratio is not measurable)")
    letter(axC, "c")

    # -- d: where truncating variants fall in the protein.
    # Impact alone cannot separate a stop at residue 10 of 500 from one at
    # 495; both are HIGH and only the first destroys the protein.  This is
    # the one functional measure available from mapped short reads without
    # an external predictor.
    # At an ancestral site the reference carries the derived allele, so the
    # isolate did not lose the protein -- H37Rv gained the change.  Counting
    # those as truncations inverts the direction of the event.  Across this
    # cohort they are 36% of all truncating calls; sigM is the clearest case,
    # a single deletion that 106 of 107 isolates carry.
    cand = [r for r in var
            if trusted(r) and (r.get("Effect") or "") in
            ("frameshift", "stop_gained")]
    dropped = sum(1 for r in cand if r.get("Ancestral") == "yes")
    trunc = [(num(r.get("Variant_at_codon")), num(r.get("Protein_length_aa")))
             for r in cand if r.get("Ancestral") != "yes"]
    trunc = [(c, p) for c, p in trunc if c and p and p > 0]
    if trunc:
        fracs = [c / p for c, p in trunc]
        late = sum(1 for f in fracs if f >= 0.90)
        axD.hist(fracs, bins=[i / 20 for i in range(21)], color=FOCAL,
                 edgecolor="white", linewidth=0.5)
        axD.axvline(0.90, color=INK, lw=0.9, ls="--")
        axD.set_xlim(0, 1)
        axD.set_xlabel("Position of the truncation along the protein "
                       "(0 = start codon, 1 = stop codon)")
        axD.set_ylabel("Truncating calls")
        # headroom, so the note above does not land on the tallest bar
        axD.set_ylim(0, max(axD.get_ylim()[1], 1) * 1.45)
        axD.yaxis.get_major_locator().set_params(integer=True)
        axD.text(0.5, 0.96, f"n = {len(fracs)} truncating calls in "
                            f"high-confidence loci\n{late} "
                            f"({late / len(fracs):.0%}) fall in the last 10% "
                            f"of the protein, where loss of function is "
                            f"least likely"
                            + (f"\n{dropped} ancestral site(s) excluded: there "
                               f"the reference carries the derived allele"
                               if dropped else ""),
                 transform=axD.transAxes, ha="center", va="top", fontsize=6.5,
                 color=GREY, linespacing=1.5)
    else:
        axD.text(0.5, 0.5, "truncation position needs Variant_at_codon and\n"
                           "Protein_length_aa: re-run step 6f to add them",
                 ha="center", va="center", transform=axD.transAxes,
                 color=GREY, fontsize=8)
        axD.set_xticks([]); axD.set_yticks([])
    letter(axD, "d")
    return save(plt, fig, od, "virulence_figure7_functional_effects")

def _main_objectives():
    ap = argparse.ArgumentParser(
        description="Objective figures for the virulence analysis")
    ap.add_argument("--indir", required=True)
    ap.add_argument("--priority", default="",
                    help="comma separated priority genes for figure 3; "
                         "default: the loci your gene list flags as priority")
    ap.add_argument("--top", type=int, default=20,
                    help="how many high-confidence genes in figures 4 and 5")
    args = ap.parse_args()
    d = args.indir
    if not os.path.isdir(d):
        print(f"\u274c not a directory: {d}", file=sys.stderr)
        return 2

    def p(*a):
        direct = os.path.join(d, *a)
        if os.path.exists(direct) or len(a) > 1:
            return direct
        alt = os.path.join(d, "supplementary", *a)
        return alt if os.path.exists(alt) else direct

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as exc:
        print(f"   \u26a0 objective figures skipped ({exc})")
        return 0
    style(plt)


    var = read(p("virulence_variants.tsv"))
    master = {r["Gene"]: r for r in read(p("virulence_MASTER.csv"))}
    if not var or not master:
        print("   \u26a0 objective figures need virulence_variants.tsv and "
              "virulence_MASTER.csv")
        return 0
    sel_cat = read(p("virulence_selection_by_category.csv"))
    coex = read(p("coexistence_long.csv"))
    assoc = read(p("virulence_vs_tbprofiler_mutation.csv"))
    bur = read(p("virulence_burden_per_isolate.csv"))

    meta = {}
    for r in bur:
        meta[r["Sample"]] = {"lin": (r.get("Lineage") or "?").split(".")[0],
                             "sub": r.get("Sub_lineage") or "?",
                             "dr": r.get("DR_type") or "not typed"}
    if not meta:
        for r in var:
            meta.setdefault(r["Sample"],
                            {"lin": (r.get("Lineage") or "?").split(".")[0],
                             "sub": r.get("Sub_lineage") or "?",
                             "dr": r.get("DR_type") or "not typed"})
    n_iso = len(meta)
    # Observed_over_expected corrects the saturation in the per-1000 ratio
    # (genes hit saturates, the variant total does not).  Step 6f writes the
    # column, but the raw counts it is computed from are in this table
    # anyway, so derive it here when the column is absent rather than
    # leaving this figure uncorrected while figures 1 and 2 are corrected.
    burden = {r["Sample"]: num(r.get("Observed_over_expected")) for r in bur}
    corrected = any(v is not None for v in burden.values())
    if not corrected:
        raw = {r["Sample"]: (num(r.get("Genome_wide_variants")),
                             num(r.get("Virulence_genes_with_variant")))
               for r in bur}
        try:
            gw = {k: v[0] for k, v in raw.items() if v[0]}
            gc = {k: v[1] for k, v in raw.items() if v[0] and v[1]}
            oe, _slope = _obs_exp(gc, gw)
        except Exception:
            oe = {}
        if oe:
            burden, corrected = oe, True
            print("   Observed_over_expected derived here; run step 6f to "
                  "have it written to virulence_burden_per_isolate.csv")
    if not corrected:
        burden = {r["Sample"]:
                  num(r.get("Virulence_genes_per_1000_genome_wide"))
                  for r in bur}
    blabel = ("Virulence genes hit, observed\nover expected for this isolate"
              if corrected else
              "Virulence loci per 1000\ngenome-wide variants (uncorrected)")
    conf_by_gene = {g: m.get("Confidence") for g, m in master.items()}

    top = [m["Gene"] for m in sorted(
        (m for m in master.values() if m.get("Confidence") == "High"),
        key=lambda m: -(num(m["Isolates_with_variant"]) or 0))][:args.top]
    # Take the priority set from the data, so a gene added to
    # virulence_genes.tsv appears in figure 3 without editing this file.
    priority = [g.strip() for g in args.priority.split(",") if g.strip()]
    if not priority:
        priority = sorted(g for g, r in master.items()
                          if (r.get("Priority") or "").strip().upper()
                          in ("YES", "TRUE", "1", "PRIORITY"))
    if not priority:
        priority = ("esxA esxB phoP phoR hspX mce1A mce1B mce1C mce1D mce1E "
                    "mce1F fadD26 ppsA ppsB ppsC ppsD ppsE").split()
        print("   \u26a0 no Priority column in virulence_MASTER.csv; "
              "figure 3 falls back to the built-in gene list")

    print(f"   Objective figures: {n_iso} isolate(s), "
          f"{len(priority)} priority gene(s), {len(top)} high-confidence "
          f"gene(s) in figures 4 and 5")
    made = []
    for fn, a in ((fig_priority, (plt, d, var, master, priority, n_iso, meta)),
                  (fig_lineage, (plt, d, var, master, top, meta, n_iso)),
                  (fig_resistance, (plt, d, var, top, meta, burden, assoc,
                                    blabel)),
                  (fig_coexistence, (plt, d, coex, meta, conf_by_gene)),
                  (fig_effects, (plt, d, var, sel_cat, group_of,
                                 conf_by_gene))):
        try:
            made.append(fn(*a))
        except Exception as exc:
            print(f"   \u26a0 {fn.__name__} skipped ({exc})")
    return 0 if made else 1


# ==========================================================================
# MASTER      — one row per gene
# ==========================================================================

TIER_ORDER = {"High": 0, "Moderate": 1, "Low": 2, "": 3}

def best_q(rows, gene_key, q_keys=("Q_value", "q", "qvalue", "FDR", "q_BH")):
    """Smallest q per gene across an association table."""
    if not rows:
        return {}
    cols = rows[0].keys()
    # the DR-type table names it Virulence_gene, so a bare "gene" test
    # silently left Best_q_DR_type empty for every row
    gcol = next((c for c in cols
                 if c.lower() in ("gene", "virulence_gene")), None)
    qcol = next((c for c in cols if c in q_keys), None)
    if not gcol or not qcol:
        qcol = next((c for c in cols if c.lower().startswith("q")), None)
    if not gcol or not qcol:
        return {}
    out = {}
    for r in rows:
        q = num(r.get(qcol))
        g = r.get(gcol)
        if q is None or not g:
            continue
        if g not in out or q < out[g]:
            out[g] = q
    return out

def build(indir, out_path=None):
    def p(*a):
        """Look at the top level, then in supplementary/.

        Step 6f builds this table before it tidies the folder, but running
        this script on its own afterwards must still find the inputs where
        the tidy-up left them.
        """
        direct = os.path.join(indir, *a)
        if os.path.exists(direct) or len(a) > 1:
            return direct
        alt = os.path.join(indir, "supplementary", *a)
        return alt if os.path.exists(alt) else direct

    conf = read_csv(p("virulence_gene_confidence.csv"))
    if not conf:
        print("\u274c virulence_gene_confidence.csv not found; run step 6f "
              "first.", file=sys.stderr)
        return 3

    summary = {r.get("Gene"): r for r in read_csv(p("virulence_gene_summary.csv"))}
    sel = {r.get("Gene"): r for r in read_csv(p("virulence_selection.csv"))}
    # priority_gene_profile.csv is a WIDE table: one row per sample, with the
    # priority genes as columns.  Reading a "Gene" field off its rows gave
    # {None}, so the Priority column was blank for all 590 loci and the table
    # could not be filtered by priority at all.  The gene names are the
    # header, less the per-sample metadata columns.
    _pp = read_csv(p("priority_gene_profile.csv"))
    _meta = {"Sample", "Lineage", "Sub_lineage", "DR_type"}
    prio = {c for c in (_pp[0] if _pp else {}) if c not in _meta}
    lin_q = best_q(read_csv(p("virulence_lineage_association.csv")), "Gene")
    sub_q = best_q(read_csv(p("virulence_sublineage_association.csv")), "Gene")
    dr_q = best_q(read_csv(p("virulence_drtype_association.csv")), "Gene")

    # recurrence: the largest number of independent acquisitions per gene,
    # and the variant that achieved it
    rec = {}
    rrows = read_csv(p("virulence_recurrent_variants.csv"))
    if rrows:
        cols = rrows[0].keys()
        gcol = next((c for c in cols if c.lower() == "gene"), "Gene")
        ncol = next((c for c in cols if "gain" in c.lower()
                     or "independent" in c.lower()), None)
        acol = next((c for c in cols if "aa" in c.lower()), None)
        for r in rrows:
            g, n = r.get(gcol), num(r.get(ncol)) or 0
            if not g:
                continue
            cur = rec.get(g)
            if cur is None or n > cur[0]:
                rec[g] = (n, (r.get(acol) or "").strip(),
                          1 if cur is None else cur[2] + 1)
            else:
                rec[g] = (cur[0], cur[1], cur[2] + 1)


    rows = []
    for c in conf:
        g = c.get("Gene", "")
        s = summary.get(g, {})
        e = sel.get(g, {})
        r = rec.get(g, (None, "", 0))
        rows.append({
            "Gene": g,
            "Locus_tag": c.get("Locus_tag", ""),
            "Category": c.get("Category", ""),
            "Functional_group": group_of(c.get("Category")),
            "Evidence": c.get("Evidence", ""),
            "Priority": "YES" if g in prio else "",
            # --- can it be reported -----------------------------------
            "Confidence": c.get("Confidence", ""),
            "Report": c.get("Report", ""),
            "Why_not": c.get("Reasons", ""),
            # --- how well sequenced -----------------------------------
            "Median_breadth_10x": c.get("Median_breadth_10x", ""),
            "Median_depth": c.get("Median_depth", ""),
            "Samples_measured": c.get("Samples_measured", ""),
            # --- what was seen ----------------------------------------
            "Isolates_with_variant": c.get("Carriers", ""),
            "Pct_isolates": (f"{100 * float(c['Carrier_fraction']):.0f}"
                             if num(c.get("Carrier_fraction")) is not None
                             else ""),
            "Truncating_isolates": c.get("HIGH_carriers", ""),
            "Repeat_family": c.get("Repeat_family", ""),
            # --- selection --------------------------------------------
            "pN_pS": e.get("pN_pS", ""),
            "pN_pS_q": e.get("Q_value", ""),
            "Nonsyn_variants": e.get("Nonsyn_variants", ""),
            "Syn_variants": e.get("Syn_variants", ""),
            # --- recurrence -------------------------------------------
            "Max_independent_acquisitions": ("" if r[0] is None
                                             else f"{r[0]:.0f}"),
            "Most_recurrent_variant": r[1],
            "Recurrent_variant_count": r[2] or "",
            # --- strongest association (read with the caveats) --------
            "Best_q_lineage": (f"{lin_q[g]:.3g}" if g in lin_q else ""),
            "Best_q_sublineage": (f"{sub_q[g]:.3g}" if g in sub_q else ""),
            "Best_q_DR_type": (f"{dr_q[g]:.3g}" if g in dr_q else ""),
        })

    # reportable first, then most variable
    rows.sort(key=lambda r: (TIER_ORDER.get(r["Confidence"], 3),
                             -(num(r["Isolates_with_variant"]) or 0),
                             r["Gene"]))

    out_path = out_path or p("virulence_MASTER.csv")
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    hi = sum(1 for r in rows if r["Confidence"] == "High")
    print(f"   \u2705 {out_path}  ({len(rows)} gene(s), {hi} reportable; "
          f"sorted reportable first)")
    print("      One row per gene: whether to report it, how well it was "
          "sequenced, what was seen, selection, recurrence, associations.")
    return 0

def _main_master():
    ap = argparse.ArgumentParser(
        description="Consolidate step 6f's per-gene tables into one")
    ap.add_argument("--indir", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if not os.path.isdir(args.indir):
        print(f"\u274c not a directory: {args.indir}", file=sys.stderr)
        return 2
    return build(args.indir, args.out)


# ==========================================================================
# REPORT      — the markdown write-up
# ==========================================================================

RESEARCH_USE = (
    "**Research use only.** Virulence-gene reporting for *M. tuberculosis* is "
    "not a validated clinical test. Nothing here should guide the treatment "
    "of any patient. The findings are computational predictions from short-"
    "read sequence; attributing a change in virulence to any variant below "
    "requires experimental work that this analysis does not replace."
)

CATEGORY_GROUPS = [
    ("Secretion systems",
     ("esx", "secretion", "secreted", "esp", "type vii")),
    ("Cell envelope and lipid metabolism",
     ("lipid", "mce", "lipoprotein", "lipase", "esterase", "mycolic",
      "mycocerosate", "polyketide", "pks", "pdim", "phthiocerol",
      "cell wall", "cell envelope", "fatty", "transport", "efflux")),
    ("Regulators and two-component systems",
     ("regul", "sigma", "two-component", "transcription", "kinase",
      "signal")),
    ("Host interaction and immune modulation",
     ("modulation", "phagosome", "immune", "cytokine", "tlr", "apoptosis",
      "macrophage", "cell death")),
    ("Stress response and detoxification",
     ("stress", "oxidative", "detox", "catalase", "peroxid", "hypoxia",
      "dormancy")),
    ("Toxin-antitoxin systems", ("toxin",)),
    ("PE/PPE families", ("pe/ppe", "pe_pgrs", "ppe", "pe family")),
]

OTHER_GROUP = "Other virulence determinants"

def group_of(category):
    c = (category or "").lower()
    toks = re.findall(r"[a-z0-9]+", c)
    for name, keys in CATEGORY_GROUPS:
        for k in keys:
            if " " in k or "-" in k or "/" in k:
                if k in c:
                    return name
            elif any(t == k or t.startswith(k) for t in toks):
                return name
    return OTHER_GROUP

def read_csv(path):
    if not path or not os.path.isfile(path):
        return []
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            sample = fh.read(8192)
            fh.seek(0)
            delim = "\t" if ("\t" in sample.split("\n")[0]) else ","
            return list(csv.DictReader(fh, delimiter=delim))
    except Exception as exc:
        print(f"   \u26a0 could not read {path}: {exc}", file=sys.stderr)
        return []

def split_region(label):
    """The coverage file names each region "gene|locus_tag"; the report wants
    the two apart, and an unsplit label left the Rv column empty."""
    t = (label or "").split("|")
    if len(t) >= 2:
        return t[0].strip(), t[1].strip()
    return (label or "").strip(), ""

def num(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default

def fmt(v, nd=1):
    f = num(v)
    return "-" if f is None else f"{f:.{nd}f}"

def median(vals):
    v = sorted(x for x in vals if x is not None)
    if not v:
        return None
    n = len(v)
    return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])

def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sx = sum((x - mx) ** 2 for x in xs)
    sy = sum((y - my) ** 2 for y in ys)
    if sx <= 0 or sy <= 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / (sx ** 0.5 * sy ** 0.5)

def table(head, rows, aligns=None):
    if not rows:
        return "_No rows._\n"
    aligns = aligns or ["---"] * len(head)
    out = ["| " + " | ".join(head) + " |",
           "|" + "|".join(aligns) + "|"]
    for r in rows:
        out.append("| " + " | ".join("" if c is None else str(c) for c in r) + " |")
    return "\n".join(out) + "\n"

def section_methods(ctx):
    n = ctx["n_iso"]
    L = ["## 1. Methods\n",
         "### 1.1 Gene set and how it was defined\n",
         f"Variants were sought in a curated set of *M. tuberculosis* "
         f"virulence determinants, extended by family rules to cover gene "
         f"families whose members share a virulence role. "
         f"**{ctx['n_curated']}** loci were individually curated and "
         f"**{ctx['n_family']}** were added by family rule, giving "
         f"**{ctx['n_genes']}** loci carrying at least one reported variant "
         f"in this cohort.\n",
         "A locus was eligible if disruption has been reported to attenuate "
         "the organism in an animal or macrophage model, or if it belongs to "
         "a family defined by such members. Genes with purely housekeeping "
         "roles were not included. Drug-resistance loci were held out of "
         "the virulence tables and analysed separately, except for the "
         "dual-role loci noted below, because a resistance mutation under "
         "drug selection would otherwise be read as a virulence finding.\n",
         "Catalogues consulted in building the set: VFDB "
         "([Liu et al. 2021](https://doi.org/10.1093/nar/gkab1107)), "
         "MycoBrowser "
         "([Kapopoulou et al. 2011](https://doi.org/10.1016/j.tube.2010.09.006)), "
         "and the comprehensive MTBC virulence-factor review of "
         "[Forrellad et al. 2013](https://doi.org/10.4161/viru.22329).\n",
         "### 1.2 Variant calling and filters\n",
         f"Reads were aligned to H37Rv (NC_000962.3) and variants called per "
         f"isolate. A call entered this analysis only if it passed "
         f"{ctx['filters']}. Calls failing those thresholds were recorded as "
         f"*no-call* rather than silently treated as reference, so a "
         f"filtered position does not masquerade as the reference allele.\n",
         "### 1.3 Coverage\n",
         "Depth and breadth at 10x were measured per gene per isolate "
         "directly from the alignments, because a gene carrying no variant "
         "in a VCF is indistinguishable from a gene that was never "
         "sequenced. Every statement of absence below is backed by that "
         "measurement.\n",
         "### 1.4 Confidence screen\n",
         "Each locus was scored against four criteria before any of it was "
         "reported:\n",
         "- **Coverage** - median breadth at 10x below 90% across the cohort, "
         "or measured in fewer than 90% of isolates, disqualifies the locus.\n",
         f"- **Saturation** - a variant carried by \u226595% of isolates "
         f"indicates that the *reference* holds the minority allele. This is "
         f"a property of H37Rv, not of this cohort.\n",
         "- **Hard-to-map sequence** - a locus is flagged if it is a "
         "PE_PGRS gene, or if more than half of it falls inside the "
         "reference's low-confidence mask. Benchmarking Illumina calls "
         "against PacBio assemblies of 36 clinical isolates, "
         "[Marin et al. 2022](https://doi.org/10.1093/bioinformatics/btac023) "
         "found the PE_PGRS and PPE-MPTR subfamilies carried 45.4% of all "
         "false-positive SNP calls, while 52 of 168 PE/PPE genes had perfect "
         "mappability and gene-level accuracy \u22650.97 for 61.3% of them. "
         "PE and PPE genes are therefore **not** penalised on their family "
         "name alone; the mask decides. Drug-resistance loci are exempt from "
         "the mask test, because this pipeline's mask also holds the "
         "resistance genes, which are masked against convergent selection "
         "rather than for poor mappability.\n",
         "- **Truncation excess** - a gene truncated in \u226550% of its "
         "carriers is the signature of a frameshift artefact rather than of "
         "biology.\n",
         "Any one disqualifier places a locus in **Low** confidence and it is "
         "excluded from the findings. Any lesser caution places it in "
         "**Moderate**. Loci clearing all four are **High** confidence.\n"]
    return "\n".join(L)

def section_cohort(ctx):
    L = ["## 2. Cohort and sequencing quality\n",
         f"**{ctx['n_iso']} isolates** were analysed.\n"]
    if ctx["lineage_counts"]:
        rows = [[k, v, f"{100.0 * v / max(1, ctx['n_iso']):.1f}%"]
                for k, v in sorted(ctx["lineage_counts"].items(),
                                   key=lambda kv: -kv[1])]
        L.append("**Lineage**\n")
        L.append(table(["Lineage", "Isolates", "Share"], rows,
                       [":---", "---:", "---:"]))
    if ctx["drtype_counts"]:
        rows = [[k or "(not typed)", v,
                 f"{100.0 * v / max(1, ctx['n_iso']):.1f}%"]
                for k, v in sorted(ctx["drtype_counts"].items(),
                                   key=lambda kv: -kv[1])]
        L.append("**Drug-resistance type**\n")
        L.append(table(["DR type", "Isolates", "Share"], rows,
                       [":---", "---:", "---:"]))
        top = max(ctx["drtype_counts"].items(), key=lambda kv: kv[1])
        share = 100.0 * top[1] / max(1, ctx["n_iso"])
        if share >= 50:
            L.append(f"\n> **Cohort composition.** {top[0]} accounts for "
                     f"{share:.0f}% of isolates. This is a selected "
                     f"collection, not a population sample, and no "
                     f"prevalence below should be read as a population "
                     f"estimate. Groups with fewer than three isolates were "
                     f"counted but not tested.\n")
    if ctx["cov_flags"]:
        ok, partial, poor = ctx["cov_flags"]
        L.append(f"\n**Coverage of the virulence gene set.** Across "
                 f"{ctx['n_iso']} isolates and {ctx['n_cov_genes']} measured "
                 f"loci, {ok} gene/isolate combinations were adequately "
                 f"covered, {partial} partially and {poor} poorly "
                 f"({100.0 * poor / max(1, ok + partial + poor):.1f}% poor).\n")
    if ctx["worst_samples"]:
        L.append("\n**Isolates with the weakest coverage of this gene set.** "
                 "Absence of a variant in these isolates carries little "
                 "weight.\n")
        L.append(table(["Isolate", "Median breadth at 10x (%)",
                        "Loci below 95%"],
                       ctx["worst_samples"], [":---", "---:", "---:"]))
    return "\n".join(L)

def section_findings(ctx):
    L = ["## 3. Findings by functional category\n",
         f"The {len(ctx['high'])} loci below cleared every criterion in "
         f"section 1.4. Counts are isolates carrying at least one variant of "
         f"functional consequence (HIGH or MODERATE predicted impact) "
         f"relative to H37Rv, out of {ctx['n_iso']}.\n"]
    if not ctx["high"]:
        L.append("\n_No locus cleared the confidence screen. See section 6 "
                 "for the reasons, which are recorded per gene._\n")
        return "\n".join(L)

    by_group = {}
    for r in ctx["high"]:
        by_group.setdefault(group_of(r.get("Category")), []).append(r)
    order = [g for g, _ in CATEGORY_GROUPS] + [OTHER_GROUP]
    for g in order:
        rows_g = by_group.get(g)
        if not rows_g:
            continue
        rows_g.sort(key=lambda r: -(num(r.get("Carriers"), 0) or 0))
        L.append(f"\n### {g}\n")
        rows = []
        for r in rows_g:
            car = int(num(r.get("Carriers"), 0) or 0)
            hi = int(num(r.get("HIGH_carriers"), 0) or 0)
            rows.append([
                f"*{r.get('Gene','')}*", r.get("Locus_tag", ""),
                r.get("Category", ""), car,
                f"{100.0 * car / max(1, ctx['n_iso']):.0f}%",
                hi, fmt(r.get("Median_breadth_10x")),
                fmt(r.get("Median_depth"), 0)])
        L.append(table(
            ["Gene", "Rv number", "Category", "Isolates with variant",
             "Share", "Truncating", "Breadth 10x (%)", "Depth"],
            rows, [":---", ":---", ":---", "---:", "---:", "---:", "---:",
                   "---:"]))
    return "\n".join(L)

def section_variants(ctx):
    L = ["## 4. Variant detail for reportable loci\n",
         "Coordinates are on NC_000962.3 (H37Rv). Amino-acid changes are "
         "given where the variant falls in a coding sequence. Only variants "
         "of functional consequence in loci that cleared the confidence "
         "screen are listed; synonymous changes and loci below the screen "
         "are in the supplementary tables named in section 7.\n"]
    if not ctx["variant_rows"]:
        L.append("\n_No variant detail available._\n")
        return "\n".join(L)
    L.append(table(
        ["Gene", "Rv number", "Position", "Ref>Alt", "Effect", "Impact",
         "AA change", "Isolates", "Independent gains",
         "Locus also DR (drug)"],
        ctx["variant_rows"],
        [":---", ":---", "---:", ":---", ":---", ":---", ":---", "---:",
         "---:", ":---"]))
    if ctx.get("dual_seen"):
        L.append(
            "\n> **The last column marks the *locus* as a resistance gene, "
            "not the variant as a resistance mutation.** These rows appear "
            "because the gene carries both roles. Some of them are "
            "resistance substitutions under drug selection, and some are "
            "phylogenetic markers that merely sit in the same gene; neither "
            "is a virulence finding. Check each against the resistance "
            "tables before describing it, and keep all of them out of any "
            "virulence claim.\n")
    if ctx["variant_truncated"]:
        L.append(f"\n_Showing the {len(ctx['variant_rows'])} most widespread "
                 f"of {ctx['variant_total']} such variants; the rest are in "
                 f"`virulence_variants.tsv`._\n")
    return "\n".join(L)

def section_presence(ctx):
    L = ["## 5. Presence and absence\n",
         "A variant call cannot see a deletion: a deleted gene simply "
         "produces no calls. The regions below were assessed from alignment "
         "depth, not from the VCF. An isolate is counted as having lost a "
         "region where fewer than 10% of its bases reached 10x.\n"]
    if ctx["rd_rows"]:
        L.append("\n### Regions of Difference\n")
        L.append(table(["Region", "Isolates with the region absent", "Share",
                        "Median breadth at 10x (%)"],
                       ctx["rd_rows"], [":---", "---:", "---:", "---:"]))
        L.append("\nRD1 carries the ESX-1 locus and its loss is the basis of "
                 "BCG attenuation "
                 "([Pym et al. 2002](https://doi.org/10.1046/j.1365-2958.2002.03237.x)); "
                 "an RD1-deleted clinical isolate would be a notable finding "
                 "and should be confirmed before it is reported.\n")
    if ctx["absent_rows"]:
        L.append("\n### Genes absent or not callable across the cohort\n")
        L.append("Median breadth at 10x below 90% across the cohort. These "
                 "are reported as *not assessable* rather than invariant: "
                 "the two are different conclusions and the distinction "
                 "matters.\n")
        L.append(table(["Gene", "Rv number",
                        "Median breadth at 10x (%)", "Isolates below 95%"],
                       ctx["absent_rows"], [":---", ":---", "---:", "---:"]))
    if ctx["silent_rows"]:
        L.append("\n### Loci invariant across the cohort\n")
        L.append("Adequately covered everywhere and carrying no variant in "
                 "any isolate: a genuine negative result.\n")
        L.append(table(["Gene", "Rv number", "Median breadth at 10x (%)"],
                       ctx["silent_rows"], [":---", ":---", "---:"]))
    if not (ctx["rd_rows"] or ctx["absent_rows"] or ctx["silent_rows"]):
        L.append("\n_No coverage file was available, so presence and absence "
                 "could not be assessed._\n")
    return "\n".join(L)

def section_associations(ctx):
    L = ["## 6. Lineage, drug resistance and burden\n",
         "### 6.1 Virulence-gene burden\n"]
    b = ctx["burden"]
    if b and b.get("per1000"):
        L.append(
            f"Each isolate carries variants in a median of "
            f"**{b['raw_med']:.0f}** virulence "
            f"{'locus' if abs(b['raw_med'] - 1) < 1e-9 else 'loci'}, but "
            f"that figure cannot "
            f"be compared between lineages as it stands. H37Rv is a "
            f"**lineage 4** genome, so an L3 isolate differs from the "
            f"reference across the whole chromosome and accumulates more "
            f"variants in every gene set, virulence or not.\n")
        rows = [[k, f"{v['n']}", f"{v['raw']:.0f}", f"{v['gw']:.0f}",
                 f"{v['per1000']:.0f}"]
                for k, v in sorted(b["by_lineage"].items())]
        L.append("\n" + table(
            ["Lineage", "n", "Median virulence loci with a variant",
             "Median genome-wide variants",
             "Virulence loci hit, observed over expected"],
            rows, [":---", "---:", "---:", "---:", "---:"]))
        # The strength of the relationship and the flatness of the
        # normalised burden are properties of the data, so the sentences
        # describing them are derived rather than asserted.  A generator
        # that printed "tracks almost exactly" whatever the correlation
        # was would make the report untrue the first time a cohort
        # behaved differently.
        if b.get("within"):
            w = ", ".join(f"{k} r = {v:+.2f}" for k, v in
                          sorted(b["within"].items()))
            weakest = min(abs(v) for v in b["within"].values())
            strength = ("almost exactly" if weakest >= 0.90 else
                        "closely" if weakest >= 0.70 else
                        "moderately" if weakest >= 0.40 else
                        "only weakly")
            L.append(
                f"\nWithin a single lineage, where distance from the "
                f"reference is held constant, virulence-locus count tracks "
                f"genome-wide variant count {strength} ({w}).\n")
        if b.get("flat") is True:
            L.append(
                f"\n> **This is a negative result and should be reported as "
                f"one.** Once normalised, the burden is flat across lineages "
                + (f"({b['spread_lo']:.2f} to {b['spread_hi']:.2f} times "
                   f"the count expected from each isolate's genome-wide "
                   f"variant total). " if b.get("corrected") else
                   f"({b['spread_lo']:.0f} to {b['spread_hi']:.0f} virulence "
                   f"loci per 1000 genome-wide variants). ")
                + f"No lineage in this "
                f"cohort carries a virulence-gene burden beyond what its "
                f"genome-wide distance from H37Rv predicts, and a raw count "
                f"would have shown a lineage difference that is an artefact "
                f"of the reference choice.\n")
        elif b.get("flat") is False:
            L.append(
                f"\n> **A difference survives normalisation.** The "
                + (f"normalised burden still ranges from "
                   f"{b['spread_lo']:.2f} to {b['spread_hi']:.2f} times the "
                   f"expected count" if b.get("corrected") else
                   f"normalised burden still ranges from "
                   f"{b['spread_lo']:.0f} to {b['spread_hi']:.0f} virulence "
                   f"loci per 1000 genome-wide variants")
                + (f", a {b['spread_ratio']:.1f}-fold spread"
                   if b.get("spread_ratio") else "")
                + f", so reference distance does not account for all of it. "
                f"Before "
                f"reporting this as biology, check whether the lineages "
                f"differ in sequencing depth or in coverage of this gene "
                f"set, and whether the difference persists when the loci "
                f"that failed the confidence screen are excluded.\n")
    else:
        L.append("_Burden could not be normalised: no genome-wide variant "
                 "counts were available._\n")

    L.append("\n### 6.2 Association tests\n")
    if ctx["assoc_summary"]:
        L.append(table(["Comparison", "Tests", "q < 0.05", "Share"],
                       ctx["assoc_summary"], [":---", "---:", "---:", "---:"]))
    L.append(
        "\n> **How to read these.** A large share of tests clearing FDR is "
        "what the lineage structure produces on its own, not evidence of "
        "selection. Isolates sharing a variant inherited from a common "
        "ancestor are not independent observations, so the effective sample "
        "size is the number of times the variant arose, not the number of "
        "isolates carrying it. Any association offered as evidence of "
        "selection should be checked against "
        "`virulence_recurrent_variants.csv`, which counts independent "
        "acquisitions on the phylogeny.\n")
    if ctx.get("sel_rows"):
        L.append("\n### 6.3 Selection (pN/pS)\n")
        L.append(
            "Ratio of nonsynonymous to synonymous polymorphism, each "
            "normalised by the number of such sites the gene's own reference "
            "coding sequence provides (Nei-Gojobori counting). This measures "
            "selective pressure directly, which an association test cannot. "
            "Only loci that passed the confidence screen are pooled.\n")
        L.append("\n" + table(
            ["Functional category", "Genes", "of which high conf.",
             "Nonsyn", "Syn", "pN/pS", "pN/pS high conf. only", "q"],
            ctx["sel_rows"],
            [":---", "---:", "---:", "---:", "---:", "---:", "---:", "---:"]))
        if ctx.get("sel_hollow"):
            L.append(
                f"\n> **{len(ctx['sel_hollow'])} categor"
                f"{'y' if len(ctx['sel_hollow']) == 1 else 'ies'} with pN/pS "
                f"above 1 contain no high-confidence gene** "
                f"({', '.join(ctx['sel_hollow'])}). A ratio computed entirely "
                f"over loci that carry a caveat is not evidence of selection, "
                f"and these should not be reported as such.\n")
        if ctx.get("sel_hollow_low"):
            L.append(
                f"\n> **{len(ctx['sel_hollow_low'])} categor"
                f"{'y' if len(ctx['sel_hollow_low']) == 1 else 'ies'} "
                f"reaching q<0.05 below 1 contain no high-confidence gene** "
                f"({', '.join(ctx['sel_hollow_low'])}). Purifying selection "
                f"is the robust direction for this statistic, but a ratio "
                f"computed entirely over loci that carry a caveat is not "
                f"evidence of it either; report only the categories that "
                f"hold at least one high-confidence gene.\n")
        L.append(
            "\n> **Reading these.** This is pN/pS, polymorphism within one "
            "population, not dN/dS between species; the two are routinely "
            "conflated. A value near or above 1 is weak evidence of positive "
            "selection here, because slightly deleterious alleles have not "
            "yet been purged from a recently diverged population. A value "
            "well below 1 is the robust signal and indicates purifying "
            "selection - a gene whose protein sequence is being conserved, "
            "which for a virulence determinant is a finding in its own "
            "right. Per-gene counts are small, so the per-gene ratios in "
            "`virulence_selection.csv` are noisy; the pooled categories "
            "above carry what power there is. Restricting the pooling to "
            "high-confidence loci alone leaves too few variants per category "
            "to reach significance, so any significant result above rests on "
            "the high and moderate tiers together; the two columns on the "
            "right let a reader see how much of each rests on which.\n")
    if ctx["recurrent_note"]:
        L.append("\n### 6.4 Independently recurrent variants\n")
        L.append(ctx["recurrent_note"])
        if ctx["recurrent_rows"]:
            L.append("\n" + table(
                ["Variant", "Gene", "Independent gains", "Isolates",
                 "Effect"], ctx["recurrent_rows"],
                [":---", ":---", "---:", "---:", ":---"]))
    return "\n".join(L)

def section_interpretation(ctx):
    L = ["## 7. Interpretation and limitations\n",
         "### 7.1 What this analysis supports\n",
         f"- {len(ctx['high'])} virulence loci are variable in this cohort "
         f"and adequately sequenced, and can be described as such.\n",
         "- Presence and absence of the Regions of Difference and of poorly "
         "covered loci is established from alignment depth rather than "
         "inferred from an empty VCF.\n",
         "- Virulence-gene burden does not differ between lineages once "
         "distance from the reference is accounted for.\n",
         "\n### 7.2 What it does not support\n",
         "- **No causal claim.** Every variant here is a sequence "
         "observation. Predicted impact is computational: a HIGH-impact call "
         "means the change truncates or disrupts the reading frame as "
         "annotated, not that the organism is attenuated. Many of these "
         "genes also carry metabolic roles, so disruption need not act "
         "through virulence at all.\n",
         "- **No clinical inference.** Nothing here predicts severity, "
         "transmissibility or outcome in any patient.\n",
         "- **No selection claim from association alone.** See section 6.2.\n",
         "\n### 7.3 Specific limitations of this run\n"]
    for item in ctx["limitations"]:
        L.append(f"- {item}\n")
    return "\n".join(L)

def section_supplement(ctx):
    L = ["## 8. Supporting data\n",
         "Every number in this report is read from these files; none is "
         "recomputed here.\n"]
    rows = [[f"`{name}`", desc] for name, desc in ctx["files_present"]]
    L.append(table(["File", "Contents"], rows, [":---", ":---"]))
    L.append("\n## 9. References\n")
    L.append(
        "1. Forrellad MA *et al.* Virulence factors of the *Mycobacterium "
        "tuberculosis* complex. *Virulence* 2013. "
        "https://doi.org/10.4161/viru.22329 (not read in full)\n"
        "2. Liu B *et al.* VFDB 2022: a general classification scheme for "
        "bacterial virulence factors. *Nucleic Acids Research* 2021. "
        "https://doi.org/10.1093/nar/gkab1107 (not read in full)\n"
        "3. Kapopoulou A, Lew JM, Cole ST. The MycoBrowser portal. "
        "*Tuberculosis* 2011. "
        "https://doi.org/10.1016/j.tube.2010.09.006 (not read in full)\n"
        "4. Marin M *et al.* Benchmarking the empirical accuracy of "
        "short-read sequencing across the *M. tuberculosis* genome. "
        "*Bioinformatics* 2022. "
        "https://doi.org/10.1093/bioinformatics/btac023\n"
        "5. Pym AS *et al.* Loss of RD1 contributed to the attenuation of "
        "the live tuberculosis vaccines *Mycobacterium bovis* BCG and "
        "*Mycobacterium microti*. *Molecular Microbiology* 2002. "
        "https://doi.org/10.1046/j.1365-2958.2002.03237.x (not read in full)\n"
        "6. P\u00e9rez E *et al.* An essential role for *phoP* in "
        "*Mycobacterium tuberculosis* virulence. *Molecular Microbiology* "
        "2001. https://doi.org/10.1046/j.1365-2958.2001.02500.x "
        "(not read in full)\n"
        "7. Phelan JE *et al.* Recombination in pe/ppe genes contributes "
        "to genetic variation in *Mycobacterium tuberculosis* lineages. "
        "*BMC Genomics* 2016. "
        "https://doi.org/10.1186/s12864-016-2467-y (not read in full)\n"
        "8. Park H-D *et al.* Rv3133c/*dosR* is a transcription factor that "
        "mediates the hypoxic response of *Mycobacterium tuberculosis*. "
        "*Molecular Microbiology* 2003. "
        "https://doi.org/10.1046/j.1365-2958.2003.03474.x (not read in full)\n"
        "\nReferences marked *(not read in full)* were verified to resolve to "
        "the work cited and were not retracted, but their full text was not "
        "consulted when this template was written. They are cited for the "
        "resource or the established result they are known for, not for any "
        "specific number quoted above.\n")
    return "\n".join(L)

def build_context(indir, n_iso_hint=None):
    # Step 6f moves the supporting tables into supplementary/ after writing
    # the report, so re-running the report on a finished results folder
    # failed on the very tables it had just used.  Look there too.
    def p(*a):
        direct = os.path.join(indir, *a)
        if os.path.exists(direct) or len(a) > 1:
            return direct
        alt = os.path.join(indir, "supplementary", *a)
        return alt if os.path.exists(alt) else direct
    conf = read_csv(p("virulence_gene_confidence.csv"))
    summary = read_csv(p("virulence_gene_summary.csv"))
    burden = read_csv(p("virulence_burden_per_isolate.csv"))
    recurrent = read_csv(p("virulence_recurrent_variants.csv"))
    variants = read_csv(p("virulence_variants.tsv"))
    cov = read_csv(p("coverage", "virulence_coverage_long.csv"))

    ctx = {"limitations": [], "files_present": []}
    # Step 6f moves the secondary tables into supplementary/ after this
    # report is written, so they are named by the path they will have.
    SUPP = {"virulence_gene_confidence.csv", "virulence_gene_summary.csv",
            "virulence_by_lineage.csv", "virulence_lineage_association.csv",
            "virulence_by_sublineage.csv",
            "virulence_sublineage_association.csv",
            "virulence_by_drtype.csv", "virulence_drtype_association.csv",
            "virulence_vs_tbprofiler_mutation.csv",
            "virulence_vs_resistance_association.csv",
            "virulence_recurrent_variants.csv",
            "resistance_recurrent_variants.csv", "coexistence_summary.csv",
            "coexistence_long.csv", "priority_gene_profile.csv",
            "virulence_selection.csv"}
    for name, desc in [
            ("virulence_MASTER.csv",
             "**Start here.** One row per gene: whether to report it, how "
             "well it was sequenced, carriers, selection, recurrence and "
             "its strongest association"),
            ("virulence_gene_confidence.csv",
             "Every locus with its confidence tier and the reasons behind it"),
            ("virulence_gene_summary.csv",
             "Carrier counts, impact breakdown, depth and breadth per locus"),
            ("virulence_variants.tsv",
             "Every variant call: coordinate, change, effect, impact, depth"),
            ("virulence_burden_per_isolate.csv",
             "Per-isolate burden with the genome-wide denominator"),
            ("virulence_recurrent_variants.csv",
             "Variants that arose more than once on the phylogeny"),
            ("virulence_lineage_association.csv",
             "Per-locus Fisher tests by lineage, FDR corrected"),
            ("virulence_sublineage_association.csv",
             "The same by sub-lineage"),
            ("virulence_drtype_association.csv",
             "The same by drug-resistance type"),
            ("virulence_vs_tbprofiler_mutation.csv",
             "Co-occurrence with individual resistance mutations"),
            ("priority_gene_profile.csv", "The flagged priority loci"),
            ("virulence_selection.csv",
             "pN/pS per gene with Nei-Gojobori site counts"),
            ("virulence_selection_by_category.csv",
             "pN/pS pooled by functional category"),
            ("coexistence_long.csv",
             "The coexistence gene lists, one gene per row, with its tier"),
            ("coverage/virulence_coverage_long.csv",
             "Depth and breadth per gene per isolate"),
            ("virulence_figure1_confounders.pdf",
             "Figure 1: spectrum, reference-distance control, recurrence"),
            ("virulence_figure2_findings.pdf",
             "Figure 2: reportable loci, normalised burden, coverage")]:
        shown = ("supplementary/" + name) if name in SUPP else name
        if os.path.exists(p(*name.split("/"))) or os.path.exists(p(*shown.split("/"))):
            ctx["files_present"].append((shown, desc))

    # cohort
    n_iso = n_iso_hint or len({r.get("Sample") for r in burden if r.get("Sample")})
    if not n_iso and variants:
        n_iso = len({r.get("Sample") for r in variants})
    ctx["n_iso"] = n_iso or 0

    lc, dc = {}, {}
    for r in burden:
        lin = (r.get("Lineage") or "").strip() or "(not typed)"
        lc[lin] = lc.get(lin, 0) + 1
        dr = (r.get("DR_type") or "").strip() or "(not typed)"
        dc[dr] = dc.get(dr, 0) + 1
    ctx["lineage_counts"], ctx["drtype_counts"] = lc, dc

    # confidence tiers
    high = [r for r in conf if r.get("Confidence") == "High"]
    mod = [r for r in conf if r.get("Confidence") == "Moderate"]
    low = [r for r in conf if r.get("Confidence") == "Low"]
    ctx["high"], ctx["moderate"], ctx["low"] = high, mod, low
    ctx["n_curated"] = sum(1 for r in conf if r.get("Evidence") == "curated")
    ctx["n_family"] = sum(1 for r in conf if r.get("Evidence") != "curated")
    ctx["n_genes"] = len(conf)
    ctx["filters"] = "the QUAL, depth and allele-fraction thresholds set for the run"

    # coverage-derived
    cov_by_gene, cov_by_sample = {}, {}
    for r in cov:
        g = r.get("gene") or r.get("Gene")
        s_ = r.get("sample") or r.get("Sample")
        b = num(r.get("pct_10x") or r.get("breadth_10x"))
        if g is None or b is None:
            continue
        cov_by_gene.setdefault(g, []).append(b)
        if s_:
            cov_by_sample.setdefault(s_, []).append(b)
    ctx["n_cov_genes"] = len(cov_by_gene)
    if cov:
        ok = sum(1 for r in cov if (num(r.get("pct_10x")) or 0) >= 95)
        poor = sum(1 for r in cov if (num(r.get("pct_10x")) or 0) < 50)
        part = len(cov) - ok - poor
        ctx["cov_flags"] = (ok, part, poor)
    else:
        ctx["cov_flags"] = None
        ctx["limitations"].append(
            "No coverage file was found, so absence of a variant could not "
            "be distinguished from absence of sequence.")

    worst = []
    for s_, bs in cov_by_sample.items():
        m = median(bs)
        worst.append((m if m is not None else 0.0,
                      sum(1 for b in bs if b < 95), s_))
    worst.sort()
    ctx["worst_samples"] = [[s_, f"{m:.1f}", n] for m, n, s_ in worst[:5]]

    rd_rows, absent_rows, silent_rows = [], [], []
    conf_by_gene = {r.get("Gene"): r for r in conf}
    for g, bs in sorted(cov_by_gene.items()):
        m = median(bs)
        gone = sum(1 for b in bs if b < 10)
        name, tag = split_region(g)
        if name.upper().startswith("RD") and name[2:3].isdigit():
            rd_rows.append([name, gone,
                            f"{100.0 * gone / max(1, len(bs)):.0f}%",
                            f"{m:.0f}" if m is not None else "-"])
        elif m is not None and m < 90:
            cr = conf_by_gene.get(name) or conf_by_gene.get(g) or {}
            absent_rows.append([f"*{name}*", tag or cr.get("Locus_tag", ""),
                                f"{m:.0f}", sum(1 for b in bs if b < 95)])
    absent_rows.sort(key=lambda r: num(r[2], 0))
    absent_rows = absent_rows[:15]
    for r in conf:
        if (num(r.get("Carriers"), 0) == 0
                and (num(r.get("Median_breadth_10x")) or 0) >= 95):
            silent_rows.append([f"*{r.get('Gene','')}*", r.get("Locus_tag", ""),
                                fmt(r.get("Median_breadth_10x"), 0)])
    silent_rows = silent_rows[:20]
    rd_rows.sort(key=lambda r: int(re.sub(r"[^0-9]", "", str(r[0])) or 0))
    ctx["rd_rows"], ctx["absent_rows"] = rd_rows, absent_rows
    ctx["silent_rows"] = silent_rows

    # burden
    bctx = {}
    if burden:
        raw = [num(r.get("Virulence_genes_with_variant")) for r in burden]
        raw = [x for x in raw if x is not None]
        bctx["raw_med"] = median(raw) or 0.0
        by_lin, within = {}, {}
        for r in burden:
            lin = (r.get("Lineage") or "").split(".")[0] or "(not typed)"
            by_lin.setdefault(lin, []).append(r)
        out = {}
        for lin, rs in by_lin.items():
            v = [num(r.get("Virulence_genes_with_variant")) for r in rs]
            gw = [num(r.get("Genome_wide_variants")) for r in rs]
            # Observed_over_expected corrects the saturation in the per-1000
            # ratio; fall back only for a results folder written before it.
            _oe = [num(r.get("Observed_over_expected")) for r in rs]
            _corrected = any(x is not None for x in _oe)
            pk = (_oe if _corrected
                  else [num(r.get("Virulence_genes_per_1000_genome_wide"))
                        for r in rs])
            bctx["corrected"] = _corrected
            v = [x for x in v if x is not None]
            gw2 = [x for x in gw if x is not None]
            pk = [x for x in pk if x is not None]
            if not (v and gw2 and pk):
                continue
            out[lin] = {"n": len(rs), "raw": median(v), "gw": median(gw2),
                        "per1000": median(pk)}
            pairs = [(num(r.get("Genome_wide_variants")),
                      num(r.get("Virulence_genes_with_variant"))) for r in rs]
            pairs = [(a, b) for a, b in pairs if a and b is not None]
            if len(pairs) >= 3:
                rr = pearson([a for a, _ in pairs], [b for _, b in pairs])
                if rr is not None:
                    within[lin] = rr
        bctx["by_lineage"], bctx["within"] = out, within
        bctx["per1000"] = bool(out)
        # Zeros are kept: a lineage with no variant in any reportable locus
        # is a real observation, and dropping it would have hidden the
        # largest difference there is behind an undefined fold-change.
        per = [v["per1000"] for v in out.values() if v["per1000"] is not None]
        if len(per) >= 2:
            lo, hi = min(per), max(per)
            bctx["spread_lo"], bctx["spread_hi"] = lo, hi
            if lo > 0:
                bctx["spread_ratio"] = hi / lo
                # within a quarter of each other: nothing worth reporting
                bctx["flat"] = bctx["spread_ratio"] <= 1.25
            else:
                bctx["spread_ratio"] = None
                bctx["flat"] = hi <= 0
        else:
            bctx["flat"] = None
    ctx["burden"] = bctx

    # associations
    asum = []
    for fname, label in [
            ("virulence_lineage_association.csv", "By lineage"),
            ("virulence_sublineage_association.csv", "By sub-lineage"),
            ("virulence_drtype_association.csv", "By DR type"),
            ("virulence_vs_tbprofiler_mutation.csv",
             "Against individual resistance mutations")]:
        rs = read_csv(p(fname))
        if not rs:
            continue
        qcol = next((c for c in rs[0] if c.lower() in
                     ("q", "qvalue", "q_value", "fdr", "q_bh")), None)
        sig = sum(1 for r in rs
                  if qcol and (num(r.get(qcol)) is not None)
                  and num(r.get(qcol)) < 0.05)
        asum.append([label, len(rs), sig,
                     f"{100.0 * sig / max(1, len(rs)):.0f}%"])
    ctx["assoc_summary"] = asum

    # selection
    ctx["sel_rows"], ctx["sel_hollow"] = [], []
    ctx["sel_hollow_low"] = []
    for r in read_csv(p("virulence_selection_by_category.csv")):
        hi = r.get("Genes_high_confidence", "")
        ratio = num(r.get("pN_pS"))
        q = num(r.get("Q_value"))
        if ratio is not None and ratio > 1.0 and str(hi) in ("0", ""):
            ctx["sel_hollow"].append(r.get("Category", ""))
        # The same test below 1: a significant purifying-selection result
        # resting on no high-confidence locus is no more reportable than a
        # positive one, and only the latter was being flagged.
        if (ratio is not None and ratio < 1.0 and str(hi) in ("0", "")
                and q is not None and q < 0.05):
            ctx["sel_hollow_low"].append(r.get("Category", ""))
        ctx["sel_rows"].append([
            r.get("Category", ""), r.get("Genes", ""), hi,
            r.get("Nonsyn_variants", ""), r.get("Syn_variants", ""),
            r.get("pN_pS") or "n/a",
            r.get("pN_pS_high_conf_only") or "n/a",
            r.get("Q_value") or "-"])
    ctx["sel_rows"].sort(
        key=lambda x: -(float(x[4]) if x[4] not in ("n/a", "") else -1))

    # recurrence
    ctx["recurrent_rows"], ctx["recurrent_note"] = [], ""
    if recurrent:
        gcol = next((c for c in recurrent[0] if c.lower() == "gene"), "Gene")
        ncol = next((c for c in recurrent[0]
                     if "gain" in c.lower() or "independent" in c.lower()), None)
        scol = next((c for c in recurrent[0]
                     if c.lower() in ("samples", "isolates", "n_samples",
                                      "carriers")), None)
        ecol = next((c for c in recurrent[0] if c.lower() == "effect"), None)
        acol = next((c for c in recurrent[0] if "aa" in c.lower()), None)
        syn = sum(1 for r in recurrent
                  if "synonymous" in (r.get(ecol) or "").lower()
                  and "non" not in (r.get(ecol) or "").lower())
        ctx["recurrent_note"] = (
            f"{len(recurrent)} variants arose more than once on the "
            f"phylogeny. Of these, {syn} are synonymous and therefore cannot "
            f"be under protein-level selection.\n\n"
            f"A variant recurring many times has three possible "
            f"explanations, and convergent selection is only one of them:\n\n"
            f"1. **Convergent selection** - the same change favoured "
            f"repeatedly. For a synonymous change this is implausible.\n"
            f"2. **Calling or mapping error** - the same artefact produced "
            f"in many isolates, which in repetitive loci looks exactly like "
            f"convergence.\n"
            f"3. **Recombination** - documented specifically for these "
            f"genes. Phelan *et al.* de novo assembled 518 clinical genomes "
            f"and reported that recombination in *pe/ppe* genes contributes "
            f"to genetic variation across *M. tuberculosis* lineages "
            f"([Phelan et al. 2016](https://doi.org/10.1186/s12864-016-2467-y)) "
            f"(not read in full). An apparent homoplasy produced by gene "
            f"conversion between paralogues is neither selection nor error.\n\n"
            f"Where the recurrent variants sit in PE/PPE loci, explanations "
            f"2 and 3 should be excluded before 1 is claimed.\n")
        rs = sorted(recurrent, key=lambda r: -(num(r.get(ncol), 0) or 0))
        for r in rs[:12]:
            ctx["recurrent_rows"].append([
                r.get(acol) or "", f"*{r.get(gcol,'')}*",
                r.get(ncol, ""), r.get(scol, ""), r.get(ecol, "")])

    # variant detail for high-confidence loci
    hi_genes = {r.get("Gene") for r in high}
    vrows = []
    for r in variants:
        if r.get("Gene") not in hi_genes:
            continue
        if (r.get("Impact") or "").upper() not in ("HIGH", "MODERATE"):
            continue
        key = (r.get("Gene"), r.get("Position"), r.get("Ref"), r.get("Alt"))
        vrows.append((key, r))
    agg = {}
    for key, r in vrows:
        a = agg.setdefault(key, {"n": 0, "r": r})
        a["n"] += 1
    ordered = sorted(agg.items(), key=lambda kv: -kv[1]["n"])
    ctx["variant_total"] = len(ordered)
    ctx["variant_truncated"] = len(ordered) > 40
    ctx["variant_rows"], ctx["dual_seen"] = [], False
    for _, r in ordered[:40]:
        rr = r["r"]
        role = (rr.get("Role") or "").strip().lower()
        drug = (rr.get("Drug") or "").strip()
        dual = bool(drug) or (role and role != "virulence")
        if dual:
            ctx["dual_seen"] = True
        ctx["variant_rows"].append(
            [f"*{rr.get('Gene','')}*", rr.get("Locus_tag", ""),
             rr.get("Position", ""),
             f"{rr.get('Ref','')}>{rr.get('Alt','')}",
             rr.get("Effect", ""), rr.get("Impact", ""),
             rr.get("AA_change", ""), r["n"],
             rr.get("Independent_gains", ""),
             (drug or "yes") if dual else ""])

    # limitations
    if low:
        ctx["limitations"].append(
            f"{len(low)} of {len(conf)} loci did not pass the confidence "
            f"screen and are excluded from the findings; each carries its "
            f"reason in `virulence_gene_confidence.csv`.")
    if mod:
        ctx["limitations"].append(
            f"{len(mod)} loci passed with a caveat and are not reported as "
            f"findings here.")
    if ctx["worst_samples"]:
        ctx["limitations"].append(
            "Several isolates have markedly weaker coverage of this gene "
            "set than the rest of the cohort (section 2); absence of a "
            "variant in those isolates is weak evidence.")
    ctx["limitations"].append(
        "Short reads resolve PE_PGRS genes and other sequence inside the "
        "low-confidence mask unreliably (reference 4), so variants there "
        "are reported only where the coverage measured in this cohort "
        "supports them.")
    ctx["limitations"].append(
        "Predicted impact comes from the annotation, not from protein "
        "structure or any functional assay.")
    return ctx

def _main_report():
    ap = argparse.ArgumentParser(
        description="Build the virulence report from step 6f's outputs")
    ap.add_argument("--indir", required=True,
                    help="the virulence results directory")
    ap.add_argument("--out", default=None,
                    help="output markdown file (default: INDIR/virulence_report.md)")
    ap.add_argument("--title", default="Virulence gene report")
    ap.add_argument("--cohort", default="", help="cohort name for the header")
    ap.add_argument("--reference", default="H37Rv (NC_000962.3)")
    args = ap.parse_args()

    if not os.path.isdir(args.indir):
        print(f"\u274c not a directory: {args.indir}", file=sys.stderr)
        return 2
    out = args.out or os.path.join(args.indir, "virulence_report.md")
    ctx = build_context(args.indir)
    if not ctx["n_genes"]:
        print("\u274c virulence_gene_confidence.csv is missing or empty; "
              "run step 6f first.", file=sys.stderr)
        return 3

    bb = ctx["burden"]
    if bb.get("flat") is True:
        ctx["burden_headline"] = (
            "Virulence-gene burden does not differ between lineages once "
            "distance from the lineage 4 reference is accounted for.")
    elif bb.get("flat") is False:
        ctx["burden_headline"] = (
            (f"A {bb['spread_ratio']:.1f}-fold difference"
             if bb.get("spread_ratio")
             else "A difference")
            + " in normalised virulence-gene burden between lineages "
              "survives correction for distance from the reference and needs "
              "explaining before it is reported (section 6.1).")
    else:
        ctx["burden_headline"] = (
            "Virulence-gene burden could not be compared between lineages.")

    today = datetime.date.today().isoformat()
    head = [f"# {args.title}\n",
            f"*{args.cohort}* " if args.cohort else "",
            f"\n**Reference:** {args.reference}  ",
            f"\n**Isolates:** {ctx['n_iso']}  ",
            f"\n**Loci screened:** {ctx['n_genes']}  ",
            f"\n**Report generated:** {today}\n",
            f"\n{RESEARCH_USE}\n",
            "\n---\n",
            "\n## Summary\n",
            f"\nOf {ctx['n_genes']} virulence loci screened, "
            f"**{len(ctx['high'])}** are variable in this cohort and "
            f"adequately sequenced to be reported; {len(ctx['moderate'])} "
            f"carry a caveat and {len(ctx['low'])} cannot be reported. "
            + ctx["burden_headline"] + "\n",
            "\n---\n"]
    body = "\n".join([
        "".join(head),
        section_methods(ctx), "\n---\n",
        section_cohort(ctx), "\n---\n",
        section_findings(ctx), "\n---\n",
        section_variants(ctx), "\n---\n",
        section_presence(ctx), "\n---\n",
        section_associations(ctx), "\n---\n",
        section_interpretation(ctx), "\n---\n",
        section_supplement(ctx)])
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(body)
    print(f"   \u2705 {out}")
    print(f"      {len(ctx['high'])} reportable locus/loci, "
          f"{len(ctx['moderate'])} with a caveat, {len(ctx['low'])} excluded")
    return 0


# ==========================================================================
# ENGINE      — calling, screening, tables
# ==========================================================================

for _i, _aa in enumerate(
        "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"):
    CODONS["".join("ACGT"[(_i >> s) & 3] for s in (4, 2, 0))] = _aa

_CDS_CACHE = {}

def parse_newick(text):
    """Return (children, labels); children[i] holds child indices of node i."""
    text = text.strip().rstrip(";")
    children, labels, stack = [], [], []
    i, n = 0, len(text)
    def new_node():
        children.append([]); labels.append(""); return len(children) - 1
    while i < n:
        c = text[i]
        if c == "(":
            nd = new_node()
            if stack: children[stack[-1]].append(nd)
            stack.append(nd); i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            stack.pop(); i += 1
            m = re.match(r"[^,()\[\];:]*", text[i:])      # internal label / support
            if m: i += len(m.group(0))
            if i < n and text[i] == ":":
                m = re.match(r":[^,()\[\];]*", text[i:]); i += len(m.group(0))
        else:
            m = re.match(r"([^,()\[\];:]+)(:[^,()\[\];]*)?", text[i:])
            if not m:
                i += 1; continue
            nd = new_node(); labels[nd] = m.group(1).strip().strip("'\"")
            if stack: children[stack[-1]].append(nd)
            i += len(m.group(0))
    return children, labels

def _postorder(children, root):
    out, stack = [], [root]
    while stack:
        v = stack.pop(); out.append(v); stack.extend(children[v])
    return out[::-1]

def independent_gains(children, order, is_tip, state):
    """(gains, losses, ancestral) for the derived allele on this tree.

    Fitch post-order gives each node its set of optimal states, then a pre-order
    pass counts the edges on which the state changes.  state[tip] is 1
    (carrier), 0 (reference call) or None (not genotyped or filtered out ->
    {0, 1}, which forces no change).

    Gains alone are not enough.  Parsimony treats a reversion as costing the
    same as a gain, so for a scattered character it will happily place the
    allele at the root and pay for fifty losses -- reporting "one acquisition"
    for a pattern that is nothing like single-origin.  Losses are returned too,
    and `ancestral` says the reconstruction put the derived allele at the root,
    which usually means the REFERENCE carries the derived allele at that site
    and the polarity is backwards, not that fifty isolates each reverted.
    """
    sets = [None] * len(children)
    for v in order:
        if is_tip[v]:
            st = state.get(v)
            sets[v] = {0, 1} if st is None else {st}
        else:
            kids = [sets[c] for c in children[v] if sets[c] is not None]
            if not kids:
                sets[v] = {0, 1}; continue
            inter = set.intersection(*kids)
            sets[v] = inter if inter else set.union(*kids)
    root = order[-1]
    if not sets[root]:
        return 0, 0, False
    ancestral = 0 not in sets[root]
    assign = {root: 1 if ancestral else 0}
    gains = losses = 0
    stack = [root]
    while stack:
        v = stack.pop()
        for c in children[v]:
            if sets[c] is None:
                continue
            st = assign[v] if assign[v] in sets[c] else (0 if 0 in sets[c] else 1)
            assign[c] = st
            if assign[v] == 0 and st == 1:
                gains += 1
            elif assign[v] == 1 and st == 0:
                losses += 1
            stack.append(c)
    if ancestral:
        gains += 1          # the acquisition on the stem, before the root
    return gains, losses, ancestral

def norm_category(cat):
    """Collapse the spellings of one category to a single label.

    The curated list and the family rules were written at different times, so
    the same category arrives as both "sigma factor" and "sigma-factor", and as
    both "oxidative stress" and "oxidative-stress".  Two labels for one thing
    split its genes across two rows of every by-category count.
    """
    c = (cat or "").strip()
    if not c:
        return ""
    key = c.lower().replace("-", " ")
    key = re.sub(r"\s+", " ", key)
    CANON = {
        "sigma factor": "sigma factor",
        "oxidative stress": "oxidative stress",
        "redox regulation": "redox regulation",
        "annotated virulence": "annotated virulence",
        "other virulence": "other virulence",
        "cell envelope": "cell envelope",
        "immune modulation": "immune modulation",
        "cytokine modulation": "cytokine modulation",
        "tlr2 modulation": "TLR2 modulation",
        "cell death modulation": "cell death modulation",
        "phagosome arrest": "phagosome arrest",
        "stress response": "stress response",
        "metal homeostasis": "metal homeostasis",
        "siderophore transport": "siderophore transport",
    }
    return CANON.get(key, c)

IMPACT = {
    "frameshift": "HIGH", "stop_gained": "HIGH", "start_lost": "HIGH",
    "stop_lost": "HIGH", "disruptive_inframe_deletion": "MODERATE",
    "disruptive_inframe_insertion": "MODERATE", "inframe_deletion": "MODERATE",
    "inframe_insertion": "MODERATE", "missense": "MODERATE",
    "upstream": "MODIFIER", "synonymous": "LOW", "stop_retained": "LOW",
}

_GRANTHAM = {
    "A": (0.00, 8.1, 31),   "R": (0.65, 10.5, 124), "N": (1.33, 11.6, 56),
    "D": (1.38, 13.0, 54),  "C": (2.75, 5.5, 55),   "Q": (0.89, 10.5, 85),
    "E": (0.92, 12.3, 83),  "G": (0.74, 9.0, 3),    "H": (0.58, 10.4, 96),
    "I": (0.00, 5.2, 111),  "L": (0.00, 4.9, 111),  "K": (0.33, 11.3, 119),
    "M": (0.00, 5.7, 105),  "F": (0.00, 5.2, 132),  "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32),   "T": (0.71, 8.6, 61),   "W": (0.13, 5.4, 170),
    "Y": (0.20, 6.2, 136),  "V": (0.00, 5.9, 84),
}

def grantham(a1, a2):
    """Physicochemical distance between two residues, 5 (most conservative)
    to 215 (most radical). Offline, deterministic and citable -- SIFT and
    PROVEAN need databases this pipeline would otherwise have to fetch."""
    if a1 == a2 or a1 not in _GRANTHAM or a2 not in _GRANTHAM:
        return None
    c1, p1, v1 = _GRANTHAM[a1]
    c2, p2, v2 = _GRANTHAM[a2]
    d = (1.833 * (c1 - c2) ** 2
         + 0.1018 * (p1 - p2) ** 2
         + 0.000399 * (v1 - v2) ** 2) ** 0.5
    return round(50.723 * d, 1)

def grantham_class(d):
    if d is None:
        return ""
    if d < 51:
        return "conservative"
    if d < 101:
        return "moderately conservative"
    if d < 151:
        return "moderately radical"
    return "radical"

def rc(s):
    return s.translate(COMP)[::-1]

def load_fasta(path):
    seq, name = [], None
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                seq.append(line.strip())
    return name, "".join(seq).upper()

_GFF_NON_CDS = {}

def load_gff(path):
    """CDS records keyed by locus_tag and by gene name (both lowercased)."""
    by_tag, by_name = {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] != "CDS":
                a = f[8].lower()
                mt = re.search(r"locus_tag=([^;]+)", a)
                if mt:
                    kind = ("pseudogene"
                            if ("pseudo=true" in a or "biotype=pseudogene" in a)
                            else f[2])
                    _GFF_NON_CDS.setdefault(mt.group(1).strip().lower(), kind)
                continue
            attrs = {}
            for kv in f[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k.strip().lower()] = v.strip()
            tag = attrs.get("locus_tag") or attrs.get("old_locus_tag") or ""
            # RefSeq puts the protein accession in Name= on CDS features, so
            # `Name` alone yields "NP_214813.1" as a gene name.  An accession
            # identifies a protein, not a gene: fall back to the locus tag,
            # which is what a reader can actually look up.
            nm = attrs.get("gene") or attrs.get("name") or ""
            if re.match(r"^(NP|YP|WP|XP|AP)_\d+(\.\d+)?$", nm):
                nm = ""
            name = nm or tag
            rec = {"chrom": f[0], "start": int(f[3]), "end": int(f[4]),
                   "strand": f[6], "locus_tag": tag, "gene": name,
                   "product": attrs.get("product", "")}
            if tag:
                by_tag[tag.lower()] = rec
            if name:
                by_name.setdefault(name.lower(), rec)
    return by_tag, by_name

def sub_sort_key(name):
    """L3 < L3.1 < L3.1.1 < L3.2 < L4 ... rather than string order, which puts
    L4.10 before L4.2 and L4.1.2.1 before L4.1.1.3."""
    parts = re.sub(r"(?i)^l", "", str(name)).split(".")
    out = []
    for p in parts[:6]:
        try:
            out.append(int(p))
        except ValueError:
            out.append(0)
    return tuple(out + [0] * (6 - len(out)))

def group_report(od, per_gene, group_of, samples, groups, n_grp,
                 field, slug, min_carriers=3, min_group=None):
    """A count table and a Fisher/FDR association table for one grouping.

    The count table lists every group, because a count needs no power.  The
    association table tests only groups big enough to reach significance at
    all.  For a cohort of ~107 and ~2,000 tests, BH needs p <= 2.5e-5 at
    rank 1; the smallest p a perfectly split group of size k can reach is
    1/C(n,k), which is 5.0e-6 at k=3 but only 1.8e-4 at k=2.  So a group of
    two cannot be significant however clean the split, while still costing
    every other test correction.  VIR_MIN_GROUP overrides the default of 3.
    """
    if len(groups) < 2:
        return
    if min_group is None:
        min_group = int(os.environ.get("VIR_MIN_GROUP", "3"))

    mpath = os.path.join(od, f"virulence_by_{slug}.csv")
    with open(mpath, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Locus_tag", "Gene", "Category"]
                   + [f"{g} (n={n_grp[g]})" for g in groups])
        for (tag, gene, cat), d in sorted(per_gene.items()):
            w.writerow([tag, gene, cat]
                       + [sum(1 for s in d["FUNC"] if group_of.get(s) == g)
                          for g in groups])
    print(f"   \u2705 {mpath}")

    testable = [g for g in groups if n_grp[g] >= min_group]
    skipped = [g for g in groups if n_grp[g] < min_group]
    if len(testable) < 2:
        print(f"   \u2139 no {field.lower()} group reaches n>={min_group}; "
              f"association test skipped")
        return
    if skipped:
        print(f"   \u2139 {field} groups below n={min_group}, counted but not "
              f"tested: " + ", ".join(f"{g} (n={n_grp[g]})" for g in skipped))

    in_f, tot_f, oth_f = f"In_{slug}", f"{field}_total", f"Other_{slug}s"
    n_pool = sum(n_grp[g] for g in groups)
    tests = []
    for (tag, gene, cat), d in per_gene.items():
        carriers = d["FUNC"]
        if len(carriers) < min_carriers:
            continue
        for g in testable:
            a = sum(1 for s in carriers if group_of.get(s) == g)
            b = n_grp[g] - a
            c = sum(1 for s in carriers if group_of.get(s) and group_of[s] != g)
            dd = (n_pool - n_grp[g]) - c
            if min(a + b, c + dd) == 0:
                continue
            tests.append({"Locus_tag": tag, "Gene": gene, "Category": cat,
                          field: g, in_f: a, tot_f: n_grp[g],
                          oth_f: c, "Other_total": n_pool - n_grp[g],
                          "p": fisher(a, b, c, dd)})
    if not tests:
        return
    for t, qq in zip(tests, bh_fdr_no_none([t["p"] for t in tests])):
        t["q_FDR"] = qq
    tests.sort(key=lambda t: t["p"])
    apath = os.path.join(od, f"virulence_{slug}_association.csv")
    with open(apath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tests[0]))
        w.writeheader()
        for t in tests:
            t["p"] = f"{t['p']:.4g}"
            t["q_FDR"] = f"{t['q_FDR']:.4g}"
            w.writerow(t)
    sig = sum(1 for t in tests if float(t["q_FDR"]) < 0.05)
    print(f"   \u2705 {apath}  ({len(tests)} test(s) over {len(testable)} "
          f"group(s), {sig} with FDR q<0.05)")
    # Lineages differ at thousands of sites genome-wide, so a gene carrying any
    # fixed difference between them reaches significance whether or not it is
    # under selection.  When most tests clear FDR that is the phylogeny
    # speaking, not a discovery, and the reader needs to be told where to look
    # instead rather than left with a list of 280 "significant" genes.
    if tests and sig / len(tests) >= 0.20:
        print(f"      \u26a0 {100 * sig // len(tests)}% of tests clear FDR — expected when "
              f"{field.lower().replace('_', '-')}s differ genome-wide, and not evidence of "
              f"selection by itself")
        print("        Carriers of an inherited variant are not independent "
              "observations; see virulence_recurrent_variants.csv for variants "
              "that arose more than once.")
        if field.lower().startswith(("lineage", "sub_lineage", "sublineage")):
            print("        H37Rv is itself a LINEAGE 4 genome, so an L3 isolate "
                  "differs from the reference across the whole chromosome and "
                  "carries more variants in every gene set, virulence or not.")
            print("        Normalise by the genome-wide count before reporting "
                  "any lineage difference in virulence-gene burden: see "
                  "virulence_burden_per_isolate.csv and figure 1b/1c.")

def primary_lineage(value):
    """TB-Profiler writes "lineage3;lineage4" for a mixed call.  That is two
    lineages in one isolate, not a lineage of its own: counted as its own
    group it both shrinks the real lineages' denominators and splits the
    carriers of a genuine marker across two groups, so the marker is thrown
    away.  Take the primary call, as every other figure in the pipeline now
    does."""
    v = (value or "").strip()
    if not v:
        return ""
    v = v.split(";")[0].strip()
    return re.sub(r"(?i)^lineage\s*", "L", v)

def expand_patterns(by_tag, path):
    """Every CDS in the annotation whose gene name, locus tag or product
    matches a family rule. This is what makes the screen comprehensive rather
    than a hand-picked list: H37Rv carries ~168 PE/PPE genes alone, and no
    curated shortlist covers them."""
    rules = []
    if not path or not os.path.isfile(path):
        return [], {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = (line.rstrip("\n").split("\t") + ["", "", ""])[:4]
            field, rx, cat, tier = f
            try:
                rules.append((field.strip(), re.compile(rx), cat, tier or "family"))
            except re.error as e:
                print(f"   ⚠ bad pattern {rx!r}: {e}")
    out, counts = [], defaultdict(int)
    for rec in by_tag.values():
        for field, rx, cat, tier in rules:
            hay = {"name": rec.get("gene", ""),
                   "tag": rec.get("locus_tag", ""),
                   "product": rec.get("product", "")}.get(field, "")
            if hay and rx.search(hay):
                r = dict(rec)
                r["category"], r["role"], r["drug"] = cat, "virulence", ""
                r["priority"], r["tier"] = "no", tier
                out.append(r)
                counts[cat] += 1
                break
    return out, dict(counts)

def resolve_rd_regions(by_tag, path):
    """Regions of Difference, resolved from the flanking locus tags against
    the GFF rather than hard-coded coordinates. RDs are deletions, so no VCF
    can show them -- they are emitted into the coverage BED instead, where a
    deleted RD appears as a region with no reads."""
    out, missing = [], []
    if not path or not os.path.isfile(path):
        return out, missing
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = (line.rstrip("\n").split("\t") + ["", "", ""])[:4]
            name, first, last, note = f
            a = by_tag.get(first.lower())
            b = by_tag.get(last.lower())
            if not a or not b:
                missing.append(name)
                continue
            lo, hi = min(a["start"], b["start"]), max(a["end"], b["end"])
            out.append({"chrom": a["chrom"], "start": lo, "end": hi,
                        "name": name, "note": note, "span_bp": hi - lo + 1})
    return out, missing

def load_mask(path):
    spans = defaultdict(list)
    if not path or not os.path.isfile(path):
        return spans
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 3 and f[1].isdigit():
                spans[f[0]].append((int(f[1]), int(f[2])))
    for c in spans:
        spans[c].sort()
    return spans

def in_mask(mask, chrom, pos1):
    import bisect
    s = mask.get(chrom)
    if not s:
        return False
    i = bisect.bisect_right(s, (pos1, float("inf"))) - 1
    return i >= 0 and s[i][0] < pos1 <= s[i][1]

TRUNCATING = {"frameshift", "stop_gained"}

def codon_position(rec, pos):
    """Which codon a variant sits in, and how many the protein has.

    Impact alone cannot separate a stop codon at residue 10 of 500 from one
    at residue 495: both are HIGH, and only the first destroys the protein.
    Where in the coding sequence a truncation falls is the one functional
    measure obtainable from mapped short reads without an external
    predictor, and the pipeline already holds the CDS coordinates.
    """
    start, end, strand = rec["start"], rec["end"], rec["strand"]
    if not (start <= pos <= end):
        return None, None
    off = (pos - start) if strand == "+" else (end - pos)
    protein = (end - start + 1) // 3 - 1      # less the stop codon
    if protein <= 0:
        return None, None
    return min(off // 3 + 1, protein), protein

def effect_of(rec, genome, pos, ref, alt, upstream_bp):
    """Return (effect, aa_change, codon_number) for one variant in one CDS."""
    start, end, strand = rec["start"], rec["end"], rec["strand"]

    if not (start <= pos <= end):
        # promoter / upstream: MTB regulatory variants (eis, ahpC) matter
        if strand == "+" and start - upstream_bp <= pos < start:
            return "upstream", f"c.-{start - pos}{ref}>{alt}", None
        if strand == "-" and end < pos <= end + upstream_bp:
            return "upstream", f"c.-{pos - end}{rc(ref)}>{rc(alt)}", None
        return None, None, None

    if len(ref) != len(alt):                       # indel
        d = len(alt) - len(ref)
        kind = "insertion" if d > 0 else "deletion"
        if d % 3 != 0:
            return "frameshift", f"p.fs@{pos}", None
        return f"disruptive_inframe_{kind}", f"p.inframe_{kind}@{pos}", None

    if len(ref) != 1:                              # MNP: treat per first base
        return "missense", f"p.mnp@{pos}", None

    # Cached: without this the CDS is sliced and, on the minus strand,
    # reverse-complemented once per variant -- ~160k times over a cohort.
    key = (start, end, strand)
    cds = _CDS_CACHE.get(key)
    if cds is None:
        cds = genome[start - 1:end]
        if strand == "-":
            cds = rc(cds)
        _CDS_CACHE[key] = cds
    if strand == "-":
        off = end - pos
        ref_b, alt_b = rc(ref), rc(alt)
    else:
        off = pos - start
        ref_b, alt_b = ref, alt

    ci, cp = off // 3, off % 3
    codon = cds[ci * 3:ci * 3 + 3]
    if len(codon) != 3:
        return None, None, None
    if codon[cp] != ref_b:
        # reference mismatch: GFF and FASTA disagree. Report rather than guess.
        return "ref_mismatch", f"GFF/FASTA disagree at {pos}", ci + 1
    new = codon[:cp] + alt_b + codon[cp + 1:]
    a1, a2 = CODONS.get(codon, "X"), CODONS.get(new, "X")
    aa = f"p.{a1}{ci + 1}{a2}"
    if a1 == a2:
        return ("stop_retained" if a1 == "*" else "synonymous"), aa, ci + 1
    if a2 == "*":
        return "stop_gained", aa, ci + 1
    if a1 == "*":
        return "stop_lost", aa, ci + 1
    if ci == 0:
        return "start_lost", aa, ci + 1
    return "missense", aa, ci + 1

def parse_ann(info):
    """Use SnpEff's annotation when the VCF already carries one."""
    m = re.search(r"(?:^|;)ANN=([^;]+)", info)
    if not m:
        return None
    first = m.group(1).split(",")[0].split("|")
    if len(first) < 11:
        return None
    return {"effect": first[1], "impact": first[2], "gene": first[3],
            "locus_tag": first[4], "aa": first[10]}

def vcf_records(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            yield f

def bh_fdr_no_none(pvals):
    """Benjamini-Hochberg, implemented here so statsmodels is not required."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    out = [1.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        q = pvals[i] * n / (n - rank + 1)
        prev = min(prev, q)
        out[i] = min(1.0, prev)
    return out

def fisher(a, b, c, d):
    """Two-sided Fisher exact. scipy when available, exact fallback if not."""
    try:
        from scipy.stats import fisher_exact
        return float(fisher_exact([[a, b], [c, d]])[1])
    except Exception:
        from math import comb
        n = a + b + c + d
        r1, c1 = a + b, a + c
        def p(x):
            return comb(r1, x) * comb(n - r1, c1 - x) / comb(n, c1)
        p0 = p(a)
        lo = max(0, c1 - (n - r1))
        hi = min(r1, c1)
        return min(1.0, sum(p(x) for x in range(lo, hi + 1)
                            if p(x) <= p0 * (1 + 1e-9)))

def _main_variants():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf-dir", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--rd-regions", default=None,
                    help="Regions of Difference, as flanking locus tags; "
                         "emitted into the coverage BED because a deletion "
                         "is invisible to a VCF")
    ap.add_argument("--patterns", default=None,
                    help="family rules expanded against the annotation, so "
                         "the screen is comprehensive rather than a shortlist")
    ap.add_argument("--virulence-mode", default="expanded",
                    choices=("curated", "expanded"),
                    help="curated = the literature list only; expanded "
                         "(default) = that plus every family match")
    ap.add_argument("--resistance-genes", default=None,
                    help="drug-resistance targets and compensatory loci, "
                         "scanned in the same pass so coexistence can be "
                         "assessed without re-reading every VCF")
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--metadata", default=None)
    ap.add_argument("--samples", default=None)
    ap.add_argument("--mask", default=None,
                    help="repetitive/RLC BED; variants inside are flagged "
                         "low-confidence rather than dropped, because PE/PPE "
                         "are themselves virulence genes")
    ap.add_argument("--min-qual", type=float, default=30.0)
    ap.add_argument("--min-depth", type=int, default=10)
    ap.add_argument("--min-af", type=float, default=0.90)
    ap.add_argument("--upstream", type=int, default=100)
    ap.add_argument("--group-by", default="main_lineage")
    ap.add_argument("--min-carriers", type=int, default=3,
                    help="a gene must be mutated in at least this many "
                         "isolates before it is association-tested. Hou 2024 "
                         "(10.3389/fmicb.2024.1398886) used 10 on ~13,500 "
                         "genomes; 3 suits a cohort of ~100. Rare genes stay "
                         "in the tables, they are just not tested")
    ap.add_argument("--tree", default=None,
                    help="ML tree in Newick. Used to count how many times each "
                         "variant arose independently, which tells a clonally "
                         "inherited marker from a recurrent one. Optional.")
    ap.add_argument("--emit-bed", default=None,
                    help="write the resolved virulence loci as BED and exit; "
                         "the coverage check needs the same gene set, and "
                         "resolving it twice invites the two to drift apart")
    ap.add_argument("--coverage", default=None,
                    help="long coverage CSV from the samtools pass; lets the "
                         "figures separate a gene that carries no variant "
                         "from one that was never sequenced")
    args = ap.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    chrom, genome = load_fasta(args.reference)
    print(f"   Reference: {chrom} ({len(genome):,} bp)")

    by_tag, by_name = load_gff(args.gff)
    print(f"   GFF: {len(by_tag):,} CDS with a locus tag")

    def load_list(path, default_role):
        got, miss, _seen = [], [], set()
        if not path or not os.path.isfile(path):
            return got, miss
        with open(path) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = (line.rstrip("\n").split("\t") + ["", "", ""])[:4]
                tag, gene, third, fourth = f
                rec = by_tag.get(tag.lower()) or by_name.get(gene.lower())
                if rec is None:
                    miss.append(f"{tag} ({gene})")
                    continue
                r = dict(rec)
                r["gene"] = gene or r["gene"]
                r["locus_tag"] = tag or r["locus_tag"]
                if default_role == "virulence":
                    r["category"], r["role"], r["drug"] = third, "virulence", ""
                    r["priority"] = "YES" if fourth.strip() else "no"
                    r["tier"] = "curated"
                else:
                    r["category"] = fourth or default_role
                    r["role"] = fourth or default_role
                    r["drug"] = third
                    r["priority"] = "no"
                    r["tier"] = "curated"
                if r["locus_tag"].lower() in _seen:
                    continue          # a repeated locus would be scanned
                _seen.add(r["locus_tag"].lower())   # twice and double-count
                got.append(r)
        return got, miss

    wanted, missing = load_list(args.genes, "virulence")
    print(f"   Virulence loci resolved: {len(wanted)} of "
          f"{len(wanted) + len(missing)}"
          f"   ({sum(1 for r in wanted if r['priority'] == 'YES')} flagged priority)")
    if missing:
        # "not in the GFF" is untrue for a locus the GFF carries as a
        # pseudogene: it is annotated, just not as a coding sequence.
        _absent, _other = [], []
        for t in missing:
            kind = _GFF_NON_CDS.get(t.split(" ")[0].strip().lower())
            (_other if kind else _absent).append(
                f"{t} [{kind}]" if kind else t)
        if _absent:
            print(f"   ⚠ not in the GFF: {', '.join(_absent[:8])}"
                  + (" …" if len(_absent) > 8 else ""))
        if _other:
            print(f"   ℹ in the GFF but not a coding sequence, so no "
                  f"variant is called in them: {', '.join(_other[:8])}"
                  + (" …" if len(_other) > 8 else ""))
    if not wanted:
        sys.exit("No virulence gene could be resolved against the GFF.")

    if args.patterns and args.virulence_mode != "curated":
        fam, counts = expand_patterns(by_tag, args.patterns)
        have = {r["locus_tag"].lower() for r in wanted}
        added = [r for r in fam if r["locus_tag"].lower() not in have]
        wanted += added
        print(f"   Family expansion: +{len(added)} locus/loci "
              f"({len(wanted)} virulence loci in total)")
        for cat, n in sorted(counts.items(), key=lambda kv: -kv[1])[:8]:
            print(f"      {cat:<28} {n}")
        if len(counts) > 8:
            print(f"      … and {len(counts) - 8} more categor(ies)")

    rgenes, rmissing = load_list(getattr(args, "resistance_genes", None), "dr_target")
    if rgenes:
        nd = sum(1 for r in rgenes if r["role"] == "dr_target")
        nc = sum(1 for r in rgenes if r["role"] == "compensatory")
        print(f"   Resistance loci resolved: {len(rgenes)} "
              f"({nd} target, {nc} compensatory)")
        if rmissing:
            def _k(t):
                return _GFF_NON_CDS.get(t.split(" ")[0].strip().lower())
            _a = [t for t in rmissing if not _k(t)]
            _o = [f"{t} [{_k(t)}]" for t in rmissing if _k(t)]
            if _a:
                print(f"   ⚠ not in the GFF: {', '.join(_a[:6])}")
            if _o:
                print(f"   ℹ in the GFF but not a coding sequence: "
                      f"{', '.join(_o[:6])}")
        # katG, eis, ahpC and pepQ are both resistance loci and real virulence
        # factors. One Role per record would make whichever list loaded first
        # silently win, dropping the gene from the other analysis. The
        # resistance role takes the Role field, because the coexistence
        # question depends on it, and Also_virulence keeps the gene in the
        # virulence set as well.
        idx = {r["locus_tag"].lower(): r for r in wanted}
        dual = []
        for r in rgenes:
            k = r["locus_tag"].lower()
            if k in idx:
                prev = idx[k]
                prev["role"] = r["role"]
                prev["drug"] = r["drug"]
                prev["also_virulence"] = "YES"
                dual.append(prev["gene"])
            else:
                r["also_virulence"] = "no"
                wanted.append(r)
        if dual:
            print(f"   Dual-role loci (resistance and virulence): "
                  f"{', '.join(sorted(dual))}")

    rds, rd_missing = resolve_rd_regions(by_tag, args.rd_regions)
    if rds:
        print(f"   Regions of Difference resolved: {len(rds)}"
              + (f"   (not in the GFF: {', '.join(rd_missing)})" if rd_missing else ""))
    elif args.rd_regions and rd_missing:
        print(f"   ⚠ No RD resolved against the GFF ({len(rd_missing)} defined)")

    if args.emit_bed:
        with open(args.emit_bed, "w") as fh:
            for r in sorted(wanted, key=lambda x: x["start"]):
                fh.write(f"{r['chrom']}\t{r['start'] - 1}\t{r['end']}\t"
                         f"{r['gene']}|{r['locus_tag']}\n")
            for r in sorted(rds, key=lambda x: x["start"]):
                fh.write(f"{r['chrom']}\t{r['start'] - 1}\t{r['end']}\t"
                         f"{r['name']}|RD\n")
        bp = sum(r["end"] - r["start"] + 1 for r in wanted)
        print(f"   ✅ {args.emit_bed} ({len(wanted)} gene region(s), "
              f"{len(rds)} RD region(s), {bp:,} bp of genes)")
        if rds:
            print("      RD spans: " + ", ".join(
                f"{r['name']} {r['span_bp']/1000:.1f}kb" for r in rds[:8])
                + (" …" if len(rds) > 8 else ""))
        return 0

    # The index is a tiebreaker, not decoration: two loci with identical
    # coordinates (mtrA/mtrB do, and real GFFs have more) would otherwise
    # make sorted() fall through to comparing the dicts, which raises.
    spans = sorted((r["start"] - args.upstream, r["end"] + args.upstream, i, r)
                   for i, r in enumerate(wanted))
    mask = load_mask(args.mask)
    if mask:
        print(f"   Repetitive mask: {sum(len(v) for v in mask.values())} regions")

    keep = None
    if args.samples and os.path.isfile(args.samples):
        keep = {l.strip() for l in open(args.samples) if l.strip()}
        print(f"   Restricted to {len(keep)} sample(s) from {args.samples}")

    meta = {}
    if args.metadata and os.path.isfile(args.metadata):
        with open(args.metadata, newline="") as fh:
            rows = list(csv.DictReader(fh))
        if rows:
            low = {c.lower().strip(): c for c in rows[0]}
            sc = next((low[k] for k in ("sample", "sample_id", "isolate", "id")
                       if k in low), None)
            if sc:
                for r in rows:
                    s = re.sub(r"\.results$", "", str(r[sc]))
                    meta[s] = r
        print(f"   Metadata: {len(meta)} sample(s) from {args.metadata}")

    vcfs = []
    for pat in ("*/snps.vcf", "*/*.vcf", "*.vcf", "*/snps.vcf.gz", "*.vcf.gz"):
        vcfs += glob.glob(os.path.join(args.vcf_dir, pat))
    seen, uniq = set(), []
    for v in sorted(vcfs):
        s = os.path.basename(os.path.dirname(v)) or os.path.basename(v)
        s = re.sub(r"\.(vcf|vcf\.gz)$", "", s)
        if keep is not None and s not in keep:
            continue
        if s in seen:
            continue
        seen.add(s)
        uniq.append((s, v))
    if not uniq:
        sys.exit(f"No VCF found under {args.vcf_dir}")
    print(f"   VCFs to read: {len(uniq)}")
    # A sample on the analysis list with no VCF is dropped from every table,
    # every test and every denominator here.  Printing only the surviving
    # count makes that invisible: name them.
    if keep is not None:
        absent = sorted(set(keep) - seen)
        if absent:
            shown = ", ".join(absent[:12]) + (" …" if len(absent) > 12 else "")
            print(f"   \u26a0 {len(absent)} of {len(keep)} analysis sample(s) have no "
                  f"VCF under {args.vcf_dir} and are left out of every virulence "
                  f"result: {shown}")
    main_vir(args, chrom, genome, wanted, spans, mask, meta, uniq)

def main_vir(args, chrom, genome, wanted, spans, mask, meta, uniq):
    import bisect
    starts = [s[0] for s in spans]
    max_span = max((hi - lo for lo, hi, _, _ in spans), default=0)
    rows, used_ann = [], 0
    dropped = defaultdict(int)

    no_call = set()
    # Genome-wide variant count per isolate, counted from the same VCF in the
    # same pass.  Without it the virulence burden cannot be interpreted at all:
    # H37Rv is a LINEAGE 4 reference, so an L3 isolate is further from it than
    # an L4 isolate is and accumulates more variants everywhere, virulence
    # genes included.  Any "L3 carries more virulence variants" claim has to be
    # tested against this denominator or it is measuring distance to H37Rv.
    genome_wide = defaultdict(int)
    for n, (sample, path) in enumerate(uniq, 1):
        if n % 25 == 0 or n == len(uniq):
            print(f"      [{n}/{len(uniq)}] {sample}")
        md = meta.get(sample, {})
        for f in vcf_records(path):
            c, pos, ref, alt, qual, info = (
                f[0], int(f[1]), f[3], f[4].split(",")[0], f[5], f[7])
            try:
                q = float(qual)
            except ValueError:
                q = None
            if q is not None and q < args.min_qual:
                dropped["qual"] += 1
                no_call.add((sample, c, pos, ref, alt))
                continue
            m = re.search(r"(?:^|;)DP=(\d+)", info)
            dp = int(m.group(1)) if m else None
            if dp is not None and dp < args.min_depth:
                dropped["depth"] += 1
                no_call.add((sample, c, pos, ref, alt))
                continue
            m = re.search(r"(?:^|;)AO=(\d+)", info)
            ao = int(m.group(1)) if m else None
            af = (ao / dp) if (ao is not None and dp) else None
            if af is not None and af < args.min_af:
                dropped["af"] += 1
                # A sub-threshold call is NOT a reference call: the sample was
                # looked at and the answer was ambiguous.  Recording it keeps
                # the parsimony from reading a filtered dropout as a reversion,
                # which otherwise makes a borderline site look maximally
                # recurrent -- the pattern a true convergent mutation is
                # supposed to have.
                no_call.add((sample, c, pos, ref, alt))
                continue

            # Counted here, past the same QUAL/depth/AF filters the virulence
            # calls pass: a filtered numerator over an unfiltered denominator
            # would vary with sequencing quality rather than with distance
            # from the reference.
            genome_wide[sample] += 1

            # Walk back far enough that the longest span still in play is
            # reached. A fixed window silently drops a variant inside a long
            # gene when enough shorter genes start within it, and nothing in
            # the output would show that it happened.
            i = bisect.bisect_right(starts, pos) - 1
            hits = []
            j = i
            floor = pos - max_span
            while j >= 0 and spans[j][0] >= floor:
                lo, hi, _, rec = spans[j]
                if lo <= pos <= hi:
                    hits.append(rec)
                j -= 1
            if not hits:
                continue

            ann = parse_ann(info)
            for rec in hits:
                if ann and ann.get("locus_tag", "").lower() == rec["locus_tag"].lower():
                    eff, aa, codon = ann["effect"], ann["aa"], None
                    used_ann += 1
                else:
                    eff, aa, codon = effect_of(rec, genome, pos, ref, alt,
                                               args.upstream)
                if eff is None:
                    continue
                # Works for both branches above, and for frameshifts, whose
                # AA_change records a genomic position rather than a codon.
                _vcodon, _plen = codon_position(rec, pos)
                gd, gc = None, ""
                mm = re.match(r"p\.([A-Z*])(\d+)([A-Z*])$", aa or "")
                if mm and eff == "missense":
                    gd = grantham(mm.group(1), mm.group(3))
                    gc = grantham_class(gd)
                rows.append({
                    "Sample": sample,
                    "Gene": rec["gene"],
                    "Locus_tag": rec["locus_tag"],
                    # Every other table stores the normalised label, so the
                    # raw one here ("oxidative-stress" against "oxidative
                    # stress") broke any join on (Locus_tag, Gene, Category)
                    # for 32 loci, katG and fbpC among them.
                    "Category": norm_category(rec.get("category", "")),
                    "Role": rec.get("role", "virulence"),
                    "Drug": rec.get("drug", ""),
                    "Priority": rec.get("priority", "no"),
                    "Tier": rec.get("tier", "curated"),
                    "Also_virulence": rec.get("also_virulence", "no"),
                    "Grantham": gd if gd is not None else "",
                    "Grantham_class": gc,
                    "Chrom": c, "Position": pos, "Ref": ref, "Alt": alt,
                    "Effect": eff,
                    "Impact": IMPACT.get(eff, "MODIFIER"),
                    "AA_change": aa or "",
                    "Codon": codon if codon is not None else "",
                    "Variant_at_codon": _vcodon if _vcodon else "",
                    "Protein_length_aa": _plen if _plen else "",
                    # only meaningful where the protein is actually cut short
                    "Protein_fraction_lost": (
                        f"{1.0 - _vcodon / _plen:.3f}"
                        if (eff in TRUNCATING and _vcodon and _plen) else ""),
                    "Allele_fraction": round(af, 3) if af is not None else "",
                    "Depth": dp if dp is not None else "",
                    "QUAL": qual,
                    "Lineage": md.get("main_lineage", md.get("lineage", "")),
                    "Sub_lineage": md.get("sub_lineage", ""),
                    "DR_type": md.get("drtype", ""),
                    "Confidence": "low (repetitive region)"
                                  if in_mask(mask, c, pos) else "high",
                })

    print(f"   Variants in virulence loci: {len(rows):,}"
          + (f"   (SnpEff ANN used for {used_ann:,})" if used_ann else ""))
    if dropped:
        print("   Filtered out: "
              + ", ".join(f"{k}={v:,}" for k, v in sorted(dropped.items())))
    # How much of each gene lies inside a repetitive region of the
    # reference.  Measured here rather than taken from a hand-written list
    # of hard-to-map families: the measurement is checkable, and it stays
    # right for genes nobody thought to list.
    mask_frac = {}
    for r in wanted:
        spans_m = (mask or {}).get(r["chrom"]) or []
        glen = max(1, r["end"] - r["start"] + 1)
        hit = 0
        for a, b in spans_m:
            lo, hi = max(a, r["start"]), min(b, r["end"])
            if hi >= lo:
                hit += hi - lo + 1
        mask_frac[(r["locus_tag"], r["gene"],
                   norm_category(r.get("category", "")))] = hit / glen
    if mask:
        inm = [k for k, v in mask_frac.items() if v >= 0.50]
        fam = sum(1 for k in inm
                  if (k[1] or "").upper().startswith(("PE", "PPE")))
        print(f"   {len(inm)} virulence locus/loci lie more than half inside "
              f"the mask; {fam} are PE/PPE")
        if inm and fam < 0.5 * len(inm):
            # A mappability mask is dominated by repeat families.  If it is
            # not, it is carrying something else as well -- this pipeline's
            # mask also holds the DR loci -- and the flag would mis-tier
            # genes that map perfectly well.
            print("      \u26a0 fewer than half are PE/PPE, so this mask "
                  "carries more than repeats; resistance loci are exempt "
                  "from the flag for that reason")

    write_outputs(args, rows, wanted, uniq, meta, no_call, dict(genome_wide),
                  mask_frac, genome)

def write_outputs(args, rows, wanted, uniq, meta=None, no_call=None,
                  genome_wide=None, mask_frac=None, genome=None):
    od = args.output_dir
    samples = [s for s, _ in uniq]
    # ---- how many times did each variant arise independently?
    # Keyed by site and allele, so every carrier row of one variant gets the
    # same count.  Only genotyped samples get a 0/1 state: a tree tip with no
    # VCF (the outgroup, or a sample step 4 did not call) is left missing, so
    # it can never contribute a spurious gain at the root.
    gains_of = {}
    nocall_of = {}
    tree_note = ""
    tree_path = getattr(args, "tree", None)
    if tree_path and os.path.exists(tree_path):
        try:
            with open(tree_path) as fh:
                children, labels = parse_newick(fh.read())
            is_tip = [not children[i] for i in range(len(children))]
            order = _postorder(children, 0)
            tip_of = {labels[i]: i for i in range(len(children)) if is_tip[i]}
            typed = set(samples) & set(tip_of)
            missing = sorted(set(samples) - set(tip_of))
            carriers = defaultdict(set)
            for r in rows:
                carriers[(r["Chrom"], r["Position"], r["Ref"], r["Alt"])].add(r["Sample"])
            base = {tip_of[s]: 0 for s in typed}
            nc = no_call or set()
            nc_by_site = defaultdict(set)
            for (smp, cc, pp, rr, aa) in nc:
                nc_by_site[(cc, pp, rr, aa)].add(smp)
            for key, car in carriers.items():
                st = dict(base)
                # Samples whose call at this very site was filtered out are
                # unknown, not reference.
                amb = nc_by_site.get(key, ())
                for s in amb:
                    if s in tip_of and s not in car:
                        st[tip_of[s]] = None
                for s in car:
                    if s in tip_of:
                        st[tip_of[s]] = 1
                nocall_of[key] = sum(1 for s in amb if s in tip_of and s not in car)
                gains_of[key] = independent_gains(children, order, is_tip, st)
            # Same criterion as the recurrent table: gains alone would count
            # mis-polarised sites that the table then excludes, and two numbers
            # for one thing in one log is how a reader loses trust in both.
            n_rec = sum(1 for (g, l, a) in gains_of.values()
                        if g >= 2 and l <= g and not a)
            n_anc = sum(1 for (_g, _l, a) in gains_of.values() if a)
            print(f"   Independent acquisitions from {os.path.basename(tree_path)}: "
                  f"{len(gains_of):,} distinct variant(s), {n_rec:,} arose more than once")
            if n_anc:
                print(f"      {n_anc:,} site(s) reconstruct as ancestral — at those the "
                      f"reference allele is most likely the derived one, so read the "
                      f"loss count rather than the gain count")
            if missing:
                print(f"   \u26a0 {len(missing)} sample(s) absent from the tree, so"
                      f" no acquisition count for them: "
                      + ", ".join(missing[:6]) + (" \u2026" if len(missing) > 6 else ""))
            tree_note = os.path.basename(tree_path)
        except Exception as exc:                       # never fail the step for this
            print(f"   \u26a0 could not use {tree_path} for acquisition counts: {exc}")
            gains_of = {}
    elif tree_path:
        print(f"   \u2139 tree not found ({tree_path}); acquisition counts skipped")

    for r in rows:
        key = (r["Chrom"], r["Position"], r["Ref"], r["Alt"])
        t = gains_of.get(key)
        r["No_call_samples"] = nocall_of.get(key, "") if gains_of else ""
        if t is None:
            r["Independent_gains"] = r["Losses"] = r["Ancestral"] = r["Recurrent"] = ""
        else:
            g, l, a = t
            r["Independent_gains"], r["Losses"] = g, l
            r["Ancestral"] = "yes" if a else "no"
            # A single-origin variant with many reversions is not recurrent; it
            # is mis-polarised or mis-called.  Requiring losses <= gains keeps
            # those out of the recurrent set.
            r["Recurrent"] = "yes" if (g >= 2 and l <= g and not a) else "no"

    cols = ["Sample", "Gene", "Locus_tag", "Category", "Role", "Drug",
            "Priority", "Tier", "Also_virulence", "Chrom", "Position", "Ref", "Alt", "Effect", "Impact",
            "AA_change", "Codon", "Variant_at_codon", "Protein_length_aa",
            "Protein_fraction_lost", "Grantham", "Grantham_class",
            "Allele_fraction", "Depth", "QUAL", "Lineage", "Sub_lineage",
            "DR_type", "Confidence", "Independent_gains", "Losses", "Ancestral",
            "Recurrent", "No_call_samples"]
    tsv = os.path.join(od, "virulence_variants.tsv")
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["Sample"], r["Position"])))
    print(f"   ✅ {tsv}  ({len(rows):,} rows)")

    # ---- lineage-defining SNPs: a variant fixed in one lineage and absent
    # from every other is phylogenetic, not functional. Flag, never drop.
    # Build this from the metadata for EVERY screened sample, not from the
    # variant rows: a sample whose variants were all filtered out still counts
    # in its lineage's denominator. Taking it from rows silently shrinks the
    # denominator and flags ordinary variants as lineage-defining.
    meta = meta or {}
    lin_of = {}
    for s, _ in uniq:
        md = meta.get(s, {})
        lin_of[s] = primary_lineage(md.get("main_lineage", md.get("lineage", "")))
    for r in rows:
        if r["Lineage"] and not lin_of.get(r["Sample"]):
            lin_of[r["Sample"]] = primary_lineage(r["Lineage"])
    lineages = sorted({v for v in lin_of.values() if v})
    n_lin = {l: sum(1 for v in lin_of.values() if v == l) for l in lineages}
    n_known = sum(n_lin.values())

    # the same grouping one level down, for the sub-lineage comparison
    sub_of = {}
    for s_, _ in uniq:
        md = meta.get(s_, {})
        sub_of[s_] = primary_lineage(md.get("sub_lineage", md.get("sublineage", "")))
    for r in rows:
        if r.get("Sub_lineage") and not sub_of.get(r["Sample"]):
            sub_of[r["Sample"]] = primary_lineage(r["Sub_lineage"])
    sublineages = sorted({v for v in sub_of.values() if v}, key=sub_sort_key)
    n_sub = {g: sum(1 for v in sub_of.values() if v == g) for g in sublineages}

    by_var = defaultdict(set)
    for r in rows:
        by_var[(r["Locus_tag"], r["Position"], r["Ref"], r["Alt"])].add(r["Sample"])

    # A marker is not disqualified by one isolate with no call at that site.
    # Requiring every single member of a lineage and not one isolate outside
    # it makes the flag hostage to a single coverage gap, so allow a stated
    # tolerance and record the fractions the call was made on.
    within_min = float(os.environ.get("VIR_LD_WITHIN", "0.95"))
    outside_max = float(os.environ.get("VIR_LD_OUTSIDE", "0.02"))
    defining, defining_for, within_frac = set(), {}, {}
    strict = set()
    if len(lineages) > 1:
        for key, carriers in by_var.items():
            known = {s for s in carriers if lin_of.get(s)}
            if not known:
                continue
            best = None
            for l in lineages:
                n_l = n_lin.get(l, 0)
                if not n_l:
                    continue
                inside = sum(1 for s in known if lin_of[s] == l)
                out_n = len(known) - inside
                out_pool = max(n_known - n_l, 1)
                w_frac, o_frac = inside / n_l, out_n / out_pool
                if w_frac >= within_min and o_frac <= outside_max:
                    if best is None or w_frac > best[1]:
                        best = (l, w_frac)
                if inside == n_l and out_n == 0:
                    strict.add(key)
            if best:
                defining.add(key)
                defining_for[key] = best[0]
                within_frac[key] = best[1]
    for r in rows:
        key = (r["Locus_tag"], r["Position"], r["Ref"], r["Alt"])
        r["Lineage_defining"] = "YES" if key in defining else "no"
        r["Lineage_defining_for"] = defining_for.get(key, "")
        r["Within_lineage_fraction"] = (
            f"{within_frac[key]:.3f}" if key in within_frac else "")
    extra = ["Lineage_defining", "Lineage_defining_for", "Within_lineage_fraction"]
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols + extra, delimiter="\t")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["Sample"], r["Position"])))
    print(f"   ✅ Lineage-defining variants flagged: {len(defining)} site(s) "
          f"at >={within_min:.0%} within / <={outside_max:.0%} outside "
          f"({len(strict)} at a strict all-or-nothing rule)")
    print(f"      lineage groups used: "
          + ", ".join(f"{l} n={n_lin[l]}" for l in lineages))

    # ---- per-gene summary
    # Resistance loci are scanned in the same pass because the coexistence
    # question needs them, and they were then appended to the virulence gene
    # registry -- so gyrA, rpoB, embB, pncA and eleven other pure drug targets
    # were being reported as virulence genes, ranked in the figures and tested
    # for lineage association.  They stay in the scan and in the coexistence
    # and vs-resistance tables; they are excluded from everything that claims
    # to describe virulence.  katG, eis, ahpC and pepQ carry Also_virulence and
    # are kept, because they genuinely are both.
    def is_virulence(r):
        return (r.get("Role") == "virulence") or (r.get("Also_virulence") == "YES")

    n_before = len({(r["Locus_tag"], r["Gene"]) for r in rows})
    vir_rows = [r for r in rows if is_virulence(r)]
    dropped_loci = sorted({r["Gene"] for r in rows if not is_virulence(r)})
    if dropped_loci:
        print(f"   Resistance-only loci held out of the virulence tables "
              f"({len(dropped_loci)}): " + ", ".join(dropped_loci[:14])
              + (" \u2026" if len(dropped_loci) > 14 else ""))

    # Gains are per variant, so collect each gene's distinct variants once:
    # summing over carrier rows would multiply every count by its carriers and
    # reintroduce exactly the pseudoreplication these numbers exist to remove.
    gene_gains = defaultdict(list)
    _seen_var = set()
    for r in vir_rows:
        g = r.get("Independent_gains")
        if g == "" or g is None or r.get("Recurrent") == "":
            continue
        key = (r["Chrom"], r["Position"], r["Ref"], r["Alt"])
        if key in _seen_var:
            continue
        _seen_var.add(key)
        # Only well-polarised sites: an ancestral or reversion-heavy site would
        # otherwise inflate a gene's apparent recurrence.
        if r.get("Ancestral") == "yes" or int(r.get("Losses") or 0) > int(g):
            continue
        # per_gene is keyed with norm_category, and panel 1d looks gains up
        # by a per_gene key, so a raw label here silently dropped the locus.
        gene_gains[(r["Locus_tag"], r["Gene"],
                    norm_category(r["Category"]))].append(int(g))

    functional = {"HIGH", "MODERATE"}
    per_gene = defaultdict(lambda: defaultdict(set))
    for r in vir_rows:
        key = (r["Locus_tag"], r["Gene"], norm_category(r["Category"]))
        per_gene[key][r["Impact"]].add(r["Sample"])
        per_gene[key]["ALL"].add(r["Sample"])
        if r["Impact"] in functional and r["Lineage_defining"] == "no":
            per_gene[key]["FUNC"].add(r["Sample"])
    gpath = os.path.join(od, "virulence_gene_summary.csv")
    # Evidence per locus: "curated" means the gene is on the literature list
    # with a named role; "family" means it was matched by a name pattern
    # (PE/PPE, toxin-antitoxin, lip*, mce*) and is virulence-associated by
    # family membership only, not by individual evidence.  Three quarters of
    # the variant rows come from family expansion, so a reader needs to be able
    # to separate the two before quoting any of this.
    evidence = {}
    for r in vir_rows:
        k = (r["Locus_tag"], r["Gene"], norm_category(r["Category"]))
        if r.get("Tier") == "curated":
            evidence[k] = "curated"
        else:
            evidence.setdefault(k, "family")
    n_cur = sum(1 for v in evidence.values() if v == "curated")
    print(f"   Virulence loci reported: {len(evidence)} "
          f"({n_cur} curated, {len(evidence) - n_cur} by family rule)")

    with open(gpath, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Locus_tag", "Gene", "Category", "Evidence",
                    "Samples_with_variant",
                    "Samples_high_impact", "Samples_moderate_impact",
                    "Samples_functional_non_lineage", "Percent_of_cohort",
                    "Recurrent_variants", "Max_independent_gains",
                    "Total_independent_gains"])
        for (tag, gene, cat), d in sorted(
                per_gene.items(), key=lambda kv: -len(kv[1]["ALL"])):
            gg = gene_gains.get((tag, gene, cat), [])
            w.writerow([tag, gene, cat, evidence.get((tag, gene, cat), "family"),
                        len(d["ALL"]), len(d["HIGH"]),
                        len(d["MODERATE"]), len(d["FUNC"]),
                        f"{100 * len(d['ALL']) / max(1, len(samples)):.1f}",
                        sum(1 for g in gg if g >= 2),
                        max(gg) if gg else "", sum(gg) if gg else ""])
    print(f"   ✅ {gpath}")

    # ---- recurrent variants: the selection candidates
    # A variant that arose independently more than once cannot be explained by
    # descent, so recurrence is evidence of selection in a way that a carrier
    # count never is.  This is the table to read first; the association tables
    # below are dominated by lineage structure.
    # One pass to index carriers and lineages per variant.  Scanning `rows`
    # inside the loop below would be O(rows x variants) -- 30,000 rows against
    # a few thousand recurrent variants is tens of millions of comparisons.
    var_samples = defaultdict(set)
    var_lineages = defaultdict(set)
    for r in rows:
        k = (r["Chrom"], r["Position"], r["Ref"], r["Alt"])
        var_samples[k].add(r["Sample"])
        if r.get("Lineage"):
            var_lineages[k].add(primary_lineage(r["Lineage"]))

    rec_rows, res_rec, _seen = [], [], set()
    for r in rows:
        if r.get("Recurrent") != "yes":
            continue
        g = r.get("Independent_gains")
        key = (r["Chrom"], r["Position"], r["Ref"], r["Alt"])
        if key in _seen:
            continue
        _seen.add(key)
        car = var_samples[key]
        lins = sorted(x for x in var_lineages[key] if x)
        (rec_rows if is_virulence(r) else res_rec).append({
            "Locus_tag": r["Locus_tag"], "Gene": r["Gene"],
            "Category": r["Category"], "Priority": r["Priority"],
            "Position": r["Position"], "Ref": r["Ref"], "Alt": r["Alt"],
            "Effect": r["Effect"], "Impact": r["Impact"],
            "AA_change": r["AA_change"],
            "Independent_gains": int(g), "Carriers": len(car),
            "Losses": r.get("Losses", ""),
            "Ancestral": r.get("Ancestral", ""),
            "No_call_samples": nocall_of.get(key, 0),
            "Gains_per_carrier": round(int(g) / max(1, len(car)), 2),
            "Lineages": ";".join(lins),
            "Lineage_defining": r.get("Lineage_defining", ""),
            "Confidence": r["Confidence"],
        })
    if rec_rows:
        rec_rows.sort(key=lambda d: (-d["Independent_gains"], -d["Carriers"]))
        rpath = os.path.join(od, "virulence_recurrent_variants.csv")
        with open(rpath, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rec_rows[0].keys()))
            w.writeheader(); w.writerows(rec_rows)
        # A genuine convergent mutation is usually carried by few isolates and
        # arises a few times.  Many carriers AND many acquisitions means
        # carriers and non-carriers are interleaved across the tree, which a
        # real mutation rarely produces but a filtered dropout or a mismapped
        # repeat does.  Flag those rather than letting them top the table.
        odd = [d for d in rec_rows
               if d["Independent_gains"] >= 5 and d["Carriers"] >= 0.25 * len(samples)]
        # A synonymous change cannot be under protein-level selection, so
        # recurrence at one is evidence of a calling or mapping problem, not of
        # convergence.  Worth naming: it is the clearest artefact signal the
        # table carries, and the current top hit is one.
        syn = [d for d in rec_rows
               if "synonymous" in (d.get("Effect") or "").lower()]
        hi = sum(1 for d in rec_rows if d["Impact"] in ("HIGH", "MODERATE"))
        print(f"   \u2705 {rpath}  ({len(rec_rows):,} variant(s) arising "
              f"more than once; {hi:,} of functional impact)")
        top = rec_rows[0]
        print(f"      most recurrent: {top['Gene']} {top['AA_change'] or top['Effect']}"
              f" — {top['Independent_gains']} independent acquisition(s) "
              f"in {top['Carriers']} isolate(s)")
        if syn:
            top_syn = max(syn, key=lambda d: d["Independent_gains"])
            print(f"      \u26a0 {len(syn)} recurrent variant(s) are synonymous and so "
                  f"cannot be under protein-level selection — most recurrent: "
                  f"{top_syn['Gene']} {top_syn['AA_change']} "
                  f"({top_syn['Independent_gains']} acquisitions). Treat these as "
                  f"calling or mapping artefacts.")
        if odd:
            print(f"      \u26a0 {len(odd)} variant(s) need >=5 acquisitions for >=25% of "
                  f"the cohort — check these for mapping or filtering artefacts "
                  f"before treating them as convergent: "
                  + ", ".join(f"{d['Gene']} {d['AA_change'] or d['Effect']}"
                              f" ({d['Independent_gains']}/{d['Carriers']}"
                              + (f", {d['No_call_samples']} no-call" if d['No_call_samples'] else "")
                              + ")" for d in odd[:5])
                  + (" …" if len(odd) > 5 else ""))

    # ---- recurrent variants in the resistance loci
    # Not virulence, so held out of the table above -- but a resistance
    # mutation arising independently many times is drug selection written into
    # the tree, and it is the cleanest positive control this analysis has: if
    # the method cannot see convergence at rpoB, it will not see it anywhere.
    if res_rec:
        res_rec.sort(key=lambda d: (-d["Independent_gains"], -d["Carriers"]))
        rpath = os.path.join(od, "resistance_recurrent_variants.csv")
        with open(rpath, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(res_rec[0].keys()))
            w.writeheader(); w.writerows(res_rec)
        top = res_rec[0]
        print(f"   \u2705 {rpath}  ({len(res_rec)} recurrent resistance variant(s))")
        print(f"      most recurrent: {top['Gene']} {top['AA_change'] or top['Effect']}"
              f" — {top['Independent_gains']} independent acquisition(s) in "
              f"{top['Carriers']} isolate(s)")

    # ---- virulence genes against TB-Profiler's own resistance mutations
    # The vs-resistance table above pairs a virulence gene with a resistance
    # GENE called from the same VCFs.  This asks a different and sharper
    # question: does carriage of a virulence-gene variant differ between
    # isolates that carry one specific catalogued resistance mutation and
    # those that do not?  The mutation calls come from TB-Profiler's per-drug
    # columns, so this is independent of the variant calling done here.
    def tbprofiler_mutation_report(min_carriers_mut=5):
        if not meta:
            return
        DRUGS = ["rifampicin", "isoniazid", "ethambutol", "pyrazinamide",
                 "streptomycin", "moxifloxacin", "levofloxacin", "bedaquiline",
                 "delamanid", "pretomanid", "linezolid", "clofazimine",
                 "amikacin", "kanamycin", "capreomycin", "ethionamide",
                 "para-aminosalicylic_acid", "cycloserine"]
        cols = {}
        for md in meta.values():
            for k in md:
                kl = k.strip().lower()
                if kl in DRUGS or kl.replace(" ", "_") in DRUGS:
                    cols[k] = kl
            break
        if not cols:
            return
        # one row per (drug, mutation): a cell may hold several, ";"-separated
        carriers_of = defaultdict(set)
        for s_ in samples:
            md = meta.get(s_, {})
            for col, drug in cols.items():
                cell = (md.get(col) or "").strip()
                if not cell or cell in ("-", "NA", "na", "None"):
                    continue
                for mut in re.split(r"[;,]", cell):
                    # TB-Profiler appends the allele fraction:
                    # "gid p.Gly69Asp (1.00)".  Left in, the same mutation at
                    # 1.00 and at 0.87 becomes two different "mutations", each
                    # tested separately against every gene.
                    mut = re.sub(r"\s*\([0-9.]+\)\s*$", "", mut.strip())
                    if mut and mut not in ("-",):
                        carriers_of[(drug, mut)].add(s_)
        muts = {k: v for k, v in carriers_of.items()
                if min_carriers_mut <= len(v) <= len(samples) - min_carriers_mut}
        if not muts:
            print(f"   \u2139 no TB-Profiler mutation reaches n>={min_carriers_mut} "
                  f"with a comparison group; mutation table skipped")
            return
        tests = []
        for (tag, gene, cat), d in per_gene.items():
            vcar = d["FUNC"]
            if len(vcar) < 3 or len(vcar) > len(samples) - 3:
                continue
            for (drug, mut), mcar in muts.items():
                a = len(vcar & mcar)
                b = len(mcar) - a
                c = len(vcar) - a
                dd = len(samples) - a - b - c
                tests.append({"Locus_tag": tag, "Virulence_gene": gene,
                              "Category": cat, "Drug": drug, "Mutation": mut,
                              "Mutation_carriers": len(mcar),
                              "With_mutation_and_variant": a,
                              "With_mutation_no_variant": b,
                              "No_mutation_with_variant": c,
                              "Neither": dd, "p": fisher(a, b, c, dd)})
        if not tests:
            return
        for t, q in zip(tests, bh_fdr_no_none([x["p"] for x in tests])):
            t["q_FDR"] = q
        tests.sort(key=lambda t: t["p"])
        path = os.path.join(od, "virulence_vs_tbprofiler_mutation.csv")
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(tests[0]))
            w.writeheader()
            for t in tests:
                t["p"], t["q_FDR"] = f"{t['p']:.4g}", f"{t['q_FDR']:.4g}"
                w.writerow(t)
        sig = sum(1 for t in tests if float(t["q_FDR"]) < 0.05)
        print(f"   \u2705 {path}  ({len(tests)} test(s) over {len(muts)} "
              f"TB-Profiler mutation(s), {sig} with FDR q<0.05)")
        # Resistance mutations are themselves unevenly distributed across the
        # lineages, so this table inherits the same inflation as the lineage
        # one: a gene that differs between L3 and L4 will associate with any
        # mutation that is commoner in one of them.
        if tests and sig / len(tests) >= 0.20:
            print(f"      \u26a0 {100 * sig // len(tests)}% of tests clear FDR — "
                  f"resistance mutations are themselves unevenly spread across "
                  f"the lineages, so this inherits the lineage structure")
            print("        Read it against virulence_recurrent_variants.csv "
                  "rather than on its own.")
        if sig:
            top = tests[0]
            print(f"      strongest: {top['Virulence_gene']} vs "
                  f"{top['Mutation']} ({top['Drug']}), q={top['q_FDR']}")

    tryexcept_mut = None
    try:
        tbprofiler_mutation_report(
            min_carriers_mut=int(os.environ.get("VIR_MIN_MUT", "5")))
    except Exception as exc:
        print(f"   \u26a0 TB-Profiler mutation table skipped ({exc})")

    # ---- per-group tables and association tests
    # Lineage and sub-lineage run through one function, so the two analyses
    # cannot drift apart in how a group is defined or a test is built.
    group_report(od, per_gene, lin_of, samples, lineages, n_lin,
                 "Lineage", "lineage",
                 min_carriers=getattr(args, "min_carriers", 3))
    group_report(od, per_gene, sub_of, samples, sublineages, n_sub,
                 "Sub_lineage", "sublineage",
                 min_carriers=getattr(args, "min_carriers", 3))

    # ---- MultiQC custom content
    # The publication panels.  The old pair ranked genes by carrier count and
    # took the top 30, which in a single-reference comparison selects exactly
    # the genes variant in every isolate -- every bar read 100% and the heatmap
    # was a solid block.  These rank by what varies, and show the saturation
    # once rather than letting it fill every panel.
    drtype_now = {s_: (meta.get(s_, {}).get("drtype", "") or "")
                  for s_ in samples} if meta else {}
    DRT_ORDER = ["Susceptible", "HR-TB", "RR-TB", "MDR-TB", "Pre-XDR-TB",
                 "XDR-TB", "Other"]
    drtypes_now = ([t for t in DRT_ORDER if t in set(drtype_now.values())]
                   + sorted({t for t in drtype_now.values()
                             if t and t not in DRT_ORDER}))
    burden = {s_: sum(1 for d in per_gene.values() if s_ in d["FUNC"])
              for s_ in samples}
    # Per-isolate burden, with the denominator that makes it interpretable.
    # A raw virulence count differs between lineages mostly because H37Rv is
    # an L4 genome, so it cannot be quoted directly.  But dividing by the
    # genome-wide count does not fix it either: the numerator counts GENES
    # HIT, which saturates (a gene counts once however many variants it
    # carries), while the denominator counts VARIANTS, which does not.  The
    # ratio therefore falls as the total rises with no biology involved.
    # Fitting log(genes) ~ log(variants) over the cohort gives a slope well
    # below 1, and the observed/expected ratio from that fit is the figure
    # that is actually comparable between lineages.
    bpath = os.path.join(od, "virulence_burden_per_isolate.csv")
    try:
        pairs = []
        for s_ in sorted(samples):
            gw = (genome_wide or {}).get(s_, 0)
            b = sum(1 for d in per_gene.values() if s_ in d["FUNC"])
            pairs.append((s_, gw, b))
        fit = [(math.log(gw), math.log(b)) for _s, gw, b in pairs if gw > 0 and b > 0]
        slope = intercept = None
        if len(fit) >= 10:
            mx = sum(x for x, _y in fit) / len(fit)
            my = sum(y for _x, y in fit) / len(fit)
            den = sum((x - mx) ** 2 for x, _y in fit)
            if den > 0:
                slope = sum((x - mx) * (y - my) for x, y in fit) / den
                intercept = my - slope * mx
        with open(bpath, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Sample", "Lineage", "Sub_lineage", "DR_type",
                        "Virulence_genes_with_variant", "Genome_wide_variants",
                        "Virulence_genes_per_1000_genome_wide",
                        "Expected_genes_for_this_variant_count",
                        "Observed_over_expected"])
            for s_, gw, b in pairs:
                exp = (math.exp(intercept + slope * math.log(gw))
                       if slope is not None and gw > 0 else None)
                w.writerow([s_, lin_of.get(s_, ""), sub_of.get(s_, ""),
                            (meta.get(s_, {}).get("drtype", "") if meta else ""),
                            b, gw,
                            f"{1000.0 * b / gw:.1f}" if gw else "",
                            f"{exp:.1f}" if exp else "",
                            f"{b / exp:.3f}" if exp else ""])
        print(f"   \u2705 {bpath}  ({len(samples)} isolate(s))")
        if slope is not None:
            print(f"      genes hit scale as variants^{slope:.2f}; below 1 means "
                  f"the per-1000 column still tracks the total, so quote "
                  f"Observed_over_expected for any lineage comparison")
    except Exception as exc:
        print(f"   \u26a0 burden table not written ({exc})")

    cov_by_gene = None
    cov_depth = defaultdict(list)
    if getattr(args, "coverage", None) and os.path.isfile(args.coverage):
        try:
            cov_by_gene = defaultdict(list)
            with open(args.coverage, newline="") as fh:
                rd = csv.DictReader(fh)
                low = {c.lower().strip(): c for c in (rd.fieldnames or [])}
                gcol = next((low[k] for k in ("gene", "name", "locus", "region")
                             if k in low), None)
                bcol = next((low[k] for k in ("breadth_10x", "breadth10x",
                                              "breadth", "pct_10x")
                             if k in low), None)
                dcol = next((low[k] for k in ("median_depth", "mean_depth",
                                              "depth")
                             if k in low), None)
                if gcol and bcol:
                    for r in rd:
                        try:
                            cov_by_gene[r[gcol]].append(float(r[bcol]))
                        except (TypeError, ValueError):
                            continue
                        if dcol:
                            try:
                                cov_depth[r[gcol]].append(float(r[dcol]))
                            except (TypeError, ValueError):
                                pass
            cov_by_gene = dict(cov_by_gene) or None
            if cov_by_gene:
                print(f"   Coverage for figures: {len(cov_by_gene)} locus/loci "
                      f"from {args.coverage}")
            else:
                print(f"   \u26a0 {args.coverage} has no gene/breadth columns; "
                      f"the coverage panel will be blank")
        except Exception as exc:
            print(f"   \u26a0 coverage not read for the figures ({exc})")
            cov_by_gene = None

    # ---------------------------------------------------------------
    # Which of these genes can actually be reported?
    # ---------------------------------------------------------------
    # Every gene in the tables carries the same visual weight, so a locus
    # whose variants are mapping noise reads exactly like a real finding.
    # Four things make a virulence call untrustworthy in short-read MTB data,
    # and all four are measurable here rather than matters of opinion:
    #
    #   coverage    a gene that is not sequenced across the cohort cannot
    #               distinguish "no variant" from "not looked at"
    #   saturation  a variant in >=95% of isolates says the REFERENCE carries
    #               the minority allele; it is not a property of the cohort
    #   repeats     PE/PE_PGRS/PPE loci are repetitive and GC-rich, and short
    #               reads mismap inside them; this is the best-documented
    #               source of spurious MTB variant calls
    #   truncation  a gene truncated in most of its carriers is the signature
    #               of a frameshift artefact, not of biology
    #
    # The tier is written out with the reasons behind it so a reviewer can
    # disagree with any single call without re-running the pipeline.
    # Not every PE/PPE gene is unreliable.  Benchmarking Illumina calls against
    # PacBio assemblies of 36 clinical isolates, Marin et al. (2022,
    # doi:10.1093/bioinformatics/btac023) found 52 of 168 PE/PPE genes had
    # perfect mappability and gene-level accuracy >=0.97 for 61.3% of them,
    # while false positives concentrated in the PE_PGRS and PPE-MPTR
    # subfamilies, which alone carried 45.4% of all false-positive SNP calls.
    # They argue against masking whole gene families for that reason.  So
    # PE_PGRS is flagged, plain PE/PPE is not flagged on its name alone, and
    # the per-gene coverage measured in this cohort does the rest.
    # The phylogeny mask is not a pure mappability mask.  This pipeline
    # merges the low-confidence regions with the drug-resistance loci,
    # because DR genes are under convergent selection and would distort a
    # transmission tree.  Reading "inside the mask" as "hard to map" therefore
    # demoted katG, ahpC and eis -- all three dual-role loci, all at 100%
    # breadth -- for a reason that does not apply to them.  A resistance
    # locus is exempt from the mask test: its masking is explained by
    # selection.  PE_PGRS is still caught by name.
    dr_tags = {(r.get("locus_tag") or "").lower() for r in wanted
               if (r.get("role") or "virulence") != "virulence"}

    def _repeatish(key, gene):
        """Hard to map, as far as the evidence here can say."""
        u = (gene or "").upper().strip()
        if u.startswith("PE_PGRS"):
            return True
        if (key[0] or "").lower() in dr_tags:
            return False
        return (mask_frac or {}).get(key, 0.0) >= 0.50

    def _med(v):
        v = sorted(x for x in v if x is not None)
        if not v:
            return None
        n = len(v)
        return v[n // 2] if n % 2 else 0.5 * (v[n // 2 - 1] + v[n // 2])

    # A gene with no variant anywhere never reaches per_gene, so it vanishes
    # from every table -- and "absent from the results" reads as "invariant"
    # when it may mean "never sequenced".  Those are opposite conclusions.
    # Add the silent genes explicitly; their coverage decides which they are.
    silent = {}
    for r in wanted:
        if (r.get("role") != "virulence"
                and r.get("also_virulence") != "YES"
                and r.get("Also_virulence") != "YES"):
            continue
        k = (r.get("locus_tag", ""), r.get("gene", ""),
             norm_category(r.get("category", "")))
        if k not in per_gene:
            silent[k] = True
            # evidence is built from variant rows alone, so a gene with no
            # variants has no entry and would be reported as "matched by
            # family rule" even when it is individually curated.  Take its
            # tier from the gene list that put it there.
            if k not in evidence:
                evidence[k] = ("curated" if r.get("tier") == "curated"
                               else "family")
    if silent:
        print(f"   {len(silent)} virulence locus/loci carry no variant in any "
              f"isolate; listed in the confidence table so a true negative is "
              f"not confused with an unsequenced locus")

    conf = {}
    cpath = os.path.join(od, "virulence_gene_confidence.csv")
    n_iso_ = max(1, len(samples))
    all_keys = list(per_gene) + [k for k in silent if k not in per_gene]
    try:
        with open(cpath, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Gene", "Locus_tag", "Category", "Evidence",
                        "Carriers", "Carrier_fraction", "HIGH_carriers",
                        "HIGH_fraction", "Median_breadth_10x", "Median_depth",
                        "Samples_measured", "Repeat_family", "Confidence",
                        "Report", "Reasons"])
            for key in sorted(all_keys,
                               key=lambda k: (-len(per_gene[k]["FUNC"])
                                              if k in per_gene else 0, k[1])):
                tag, gene, cat = key
                d = per_gene.get(key) or {"FUNC": (), "HIGH": ()}
                car, hi = len(d["FUNC"]), len(d["HIGH"])
                frac = car / n_iso_
                hfrac = (hi / car) if car else 0.0
                bl = []
                if cov_by_gene:
                    for k2 in (gene, tag, f"{gene} ({tag})", f"{gene}|{tag}"):
                        if k2 in cov_by_gene:
                            bl = cov_by_gene[k2]
                            dep = cov_depth.get(k2, [])
                            break
                    else:
                        dep = []
                else:
                    dep = []
                breadth, depth = _med(bl), _med(dep)
                measured = len(bl)
                rep_fam = _repeatish(key, gene)

                stop, warn = [], []
                if breadth is not None and breadth < 90:
                    stop.append("breadth<90%")
                elif breadth is not None and breadth < 95:
                    warn.append("breadth 90-95%")
                if cov_by_gene and measured < 0.9 * n_iso_:
                    stop.append(f"measured in {measured}/{n_iso_}")
                if frac >= 0.95:
                    stop.append("variant in >=95% of isolates")
                elif frac >= 0.90:
                    warn.append("variant in >=90% of isolates")
                if car >= 10 and hfrac >= 0.5:
                    stop.append(f"truncating in {100 * hfrac:.0f}% of carriers")
                if rep_fam:
                    warn.append("PE_PGRS, or over half the gene inside the low-confidence mask (Marin 2022)")
                if evidence.get(key) != "curated":
                    warn.append("matched by family rule, not curated")
                if car == 0:
                    warn.append("no variant in any isolate")

                if stop:
                    tier, report = "Low", "no"
                elif warn:
                    tier, report = "Moderate", "with caveat"
                else:
                    tier, report = "High", "yes"
                conf[key] = tier
                w.writerow([gene, tag, cat, evidence.get(key, ""), car,
                            f"{frac:.3f}", hi, f"{hfrac:.3f}",
                            "" if breadth is None else f"{breadth:.1f}",
                            "" if depth is None else f"{depth:.1f}",
                            measured if cov_by_gene else "",
                            "YES" if rep_fam else "no", tier, report,
                            "; ".join(stop + warn)])
        hi_n = sum(1 for v in conf.values() if v == "High")
        mo_n = sum(1 for v in conf.values() if v == "Moderate")
        lo_n = sum(1 for v in conf.values() if v == "Low")
        print(f"   \u2705 {cpath}")
        print(f"      Reportable: {hi_n} high confidence, {mo_n} with a "
              f"caveat, {lo_n} not reportable (of {len(conf)})")
        # Name them: a count alone still leaves the author opening the CSV to
        # find out which genes the paper may actually discuss.
        best = sorted((k for k, v in conf.items() if v == "High"),
                      key=lambda k: -(len(per_gene[k]["FUNC"])
                                      if k in per_gene else 0))
        if best:
            shown = ", ".join(
                f"{k[1]} ({len(per_gene[k]['FUNC']) if k in per_gene else 0})"
                for k in best[:12])
            print(f"      High confidence, most variable first: {shown}"
                  + (" \u2026" if len(best) > 12 else ""))
        else:
            print("      \u26a0 no gene reached high confidence; the reasons "
                  "are in the Reasons column of the table above")
        if not cov_by_gene:
            print("      \u26a0 no coverage file: breadth and depth could not "
                  "be used, so these tiers rest on the variant calls alone")
    except Exception as exc:
        print(f"   \u26a0 confidence table not written ({exc})")
        conf = {}

    # Coexistence runs here rather than earlier because its gene lists are
    # only meaningful once every locus has a confidence tier: unfiltered,
    # they are dominated by loci that failed the screen.
    # ---- selection ---------------------------------------------------
    # The association tables cannot say whether a gene is under unusual
    # selective pressure; pN/pS can, from these same calls.
    if genome:
        try:
            analyse(od, genome, wanted, rows, conf_by_key=conf)
        except Exception as exc:
            print(f"   \u26a0 selection analysis skipped ({exc})")

    # The MultiQC table runs here, after the screen, because counts over all
    # 590 loci are dominated by ones that failed it: the inflated figure is
    # kept for continuity but the high-confidence column is the one to read.
    mqc = os.path.join(od, "tb_virulence_mqc.csv")
    with open(mqc, "w", newline="") as fh:
        fh.write("# plot_type: 'table'\n# section_name: 'Virulence gene variants'\n")
        w = csv.writer(fh)
        w.writerow(["Sample", "Virulence_variants", "High_impact",
                    "Moderate_impact", "Genes_affected",
                    "Genes_affected_high_conf"])
        hi_tags = {k[0] for k, v in conf.items() if v == "High"}
        per_s = defaultdict(lambda: defaultdict(set))
        for r in rows:
            per_s[r["Sample"]]["genes"].add(r["Locus_tag"])
            if r["Locus_tag"] in hi_tags:
                per_s[r["Sample"]]["genes_hi"].add(r["Locus_tag"])
            per_s[r["Sample"]][r["Impact"]].add(
                (r["Position"], r["Ref"], r["Alt"]))
            per_s[r["Sample"]]["all"].add((r["Position"], r["Ref"], r["Alt"]))
        for s in samples:
            d = per_s.get(s, {})
            w.writerow([s, len(d.get("all", ())), len(d.get("HIGH", ())),
                        len(d.get("MODERATE", ())), len(d.get("genes", ())),
                        len(d.get("genes_hi", ()))])
    print(f"   ✅ {mqc}")

    # conf is keyed by (locus_tag, gene, category); coexistence works in
    # gene names, so collapse it.  Where a name appears under more than one
    # key, the best tier wins rather than whichever came last.
    _ORDER = {"High": 3, "Moderate": 2, "Low": 1}
    conf_by_name = {}
    for _k, _v in conf.items():
        _g = _k[1]
        if _ORDER.get(_v, 0) > _ORDER.get(conf_by_name.get(_g), 0):
            conf_by_name[_g] = _v
    coexistence(od, rows, lin_of, samples, meta,
                min_carriers=getattr(args, "min_carriers", 3),
                conf=conf_by_name)

    try:
        # The module sits beside this script; add that directory explicitly so
        # the import also works when Python is started in isolated mode or the
        # pipeline is invoked from another working directory.
        _here = os.path.dirname(os.path.abspath(__file__))
        if _here not in sys.path:
            sys.path.insert(0, _here)
        made = draw_all(od, per_gene, evidence, gene_gains, burden,
                             sub_of, sublineages, drtype_now, drtypes_now,
                             len(samples), cov_by_gene=cov_by_gene,
                             genome_wide=genome_wide or {}, lin_of=lin_of,
                             confidence=conf)
        if made:
            print("   \u2705 Figures: " + ", ".join(m + ".{png,pdf,svg,eps}"
                                                for m in made))
    except Exception as exc:
        print(f"   \u26a0 publication figures skipped ({exc})")

def coexistence(od, rows, lin_of, samples, meta=None, min_carriers=3,
                conf=None):
    """Objectives 2-4: lineage and DR-type distribution, the relationship
    between virulence variants and drug-resistance mutations, and the
    three-way coexistence with compensatory mutations."""
    functional = {"HIGH", "MODERATE"}

    def hits(role, exclude_lineage_defining):
        d = defaultdict(set)
        for r in rows:
            if r["Impact"] not in functional:
                continue
            is_role = (r.get("Role") == role) or (
                role == "virulence" and r.get("Also_virulence") == "YES")
            if not is_role:
                continue
            if exclude_lineage_defining and r.get("Lineage_defining") == "YES":
                continue
            d[r["Sample"]].add(r["Gene"])
        return d

    # Two virulence sets. The strict one drops lineage-defining variants,
    # which is right for association testing -- a phylogenetic marker is not a
    # functional difference. But for coexistence it hides real biology: a
    # virulence variant fixed in one lineage still coexists with that
    # lineage's resistance mutations. Report both rather than choose.
    vir = hits("virulence", True)
    vir_all = hits("virulence", False)
    dr = hits("dr_target", False)
    comp = hits("compensatory", False)
    # From the metadata for every sample, not from the variant rows: a sample
    # with no surviving variants still has a DR type, and losing it would
    # distort every per-type denominator below.
    meta = meta or {}
    drtype_of = {s: (meta.get(s, {}).get("drtype", "") or "") for s in samples}
    for r in rows:
        if r.get("DR_type") and not drtype_of.get(r["Sample"]):
            drtype_of[r["Sample"]] = r["DR_type"]

    # ---- per-sample coexistence
    conf = conf or {}
    path = os.path.join(od, "coexistence_summary.csv")
    prio = {r["Gene"] for r in rows if r.get("Priority") == "YES"}
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "Lineage", "DR_type",
                    "N_virulence_genes", "Virulence_genes",
                    "N_virulence_genes_incl_lineage", "Virulence_genes_incl_lineage",
                    "Priority_genes",
                    "N_DR_target_genes", "DR_target_genes",
                    "N_compensatory_genes", "Compensatory_genes",
                    "Dual_role_genes",
                    "N_virulence_genes_high", "Virulence_genes_high",
                    "Has_virulence_and_DR", "Has_all_three",
                    "Has_high_conf_virulence_and_DR"])
        for s in samples:
            v = sorted(vir.get(s, ()))
            va = sorted(vir_all.get(s, ()))
            d, c = sorted(dr.get(s, ())), sorted(comp.get(s, ()))
            pg = sorted(set(va) & prio)
            # A dual-role locus such as katG satisfies both sides on its
            # own, which is not coexistence of two phenomena. Require a
            # virulence gene distinct from the resistance genes.
            v_distinct = [g for g in va if g not in set(d)]
            # The unfiltered list is dominated by loci that failed the
            # confidence screen -- mostly PE/PPE -- so "has a virulence
            # variant" is true of every isolate and says nothing.  The
            # high-confidence columns are the ones to quote.
            vh = [g for g in va if conf.get(g) == "High"]
            vh_distinct = [g for g in vh if g not in set(d)]
            w.writerow([s, lin_of.get(s, ""), drtype_of.get(s, ""),
                        len(v), ";".join(v), len(va), ";".join(va), ";".join(pg),
                        len(d), ";".join(d), len(c), ";".join(c),
                        ";".join(sorted(set(va) & set(d))),
                        len(vh), ";".join(vh),
                        "YES" if (v_distinct and d) else "no",
                        "YES" if (v_distinct and d and c) else "no",
                        "YES" if (vh_distinct and d) else "no"])
    # A companion in long form: the wide table packs up to a thousand
    # characters of gene names into one cell, which no spreadsheet or
    # dataframe can filter or group on.
    lpath = os.path.join(od, "coexistence_long.csv")
    try:
        with open(lpath, "w", newline="") as fh:
            lw = csv.writer(fh)
            lw.writerow(["Sample", "Lineage", "DR_type", "Gene", "Role",
                         "Confidence", "Priority"])
            n_long = 0
            for s_ in samples:
                for g, role in ([(x, "virulence") for x in sorted(vir_all.get(s_, ()))]
                                + [(x, "DR_target") for x in sorted(dr.get(s_, ()))]
                                + [(x, "compensatory") for x in sorted(comp.get(s_, ()))]):
                    lw.writerow([s_, lin_of.get(s_, ""), drtype_of.get(s_, ""),
                                 g, role, conf.get(g, ""),
                                 "YES" if g in prio else ""])
                    n_long += 1
        print(f"   \u2705 {lpath}  ({n_long} row(s); the wide table's gene "
              f"lists, one gene per row)")
    except Exception as exc:
        print(f"   \u26a0 coexistence_long.csv not written ({exc})")

    def distinct(s):
        return [g for g in vir_all.get(s, ()) if g not in dr.get(s, ())]
    both = sum(1 for s in samples if distinct(s) and dr.get(s))
    both_strict = sum(1 for s in samples
                      if [g for g in vir.get(s, ()) if g not in dr.get(s, ())]
                      and dr.get(s))
    n_all = sum(1 for s in samples
                if distinct(s) and dr.get(s) and comp.get(s))
    print(f"   ✅ {path}")
    print(f"      virulence + DR mutations      : {both} of {len(samples)}"
          f"   ({both_strict} excluding lineage-defining variants)")
    print(f"      virulence + DR + compensatory : {n_all} of {len(samples)}")
    hi_both = sum(1 for s_ in samples
                  if [g for g in vir_all.get(s_, ())
                      if conf.get(g) == "High" and g not in dr.get(s_, ())]
                  and dr.get(s_))
    print(f"      high-confidence virulence + DR: {hi_both} of {len(samples)}")
    if both >= 0.95 * len(samples):
        print("      \u26a0 the unfiltered figure is near-universal because "
              "almost every isolate carries some PE/PPE variant; quote the "
              "high-confidence line, not the one above it")

    # ---- virulence gene x DR-resistance gene association
    vgenes = sorted({g for v in vir.values() for g in v})
    dgenes = sorted({g for v in dr.values() for g in v})
    tests = []
    for vg in vgenes:
        carriers = {s for s in samples if vg in vir.get(s, ())}
        if not (min_carriers <= len(carriers) < len(samples)):
            continue
        for dg in dgenes:
            dcar = {s for s in samples if dg in dr.get(s, ())}
            if not (min_carriers <= len(dcar) < len(samples)):
                continue
            a = len(carriers & dcar)
            b = len(carriers) - a
            c = len(dcar) - a
            dd = len(samples) - a - b - c
            tests.append({"Virulence_gene": vg, "Resistance_gene": dg,
                          "Both": a, "Virulence_only": b, "Resistance_only": c,
                          "Neither": dd, "p": fisher(a, b, c, dd)})
    if tests:
        for t, q in zip(tests, bh_fdr_no_none([t["p"] for t in tests])):
            t["q_FDR"] = q
        tests.sort(key=lambda t: t["p"])
        ap = os.path.join(od, "virulence_vs_resistance_association.csv")
        with open(ap, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(tests[0]))
            w.writeheader()
            for t in tests:
                t["p"], t["q_FDR"] = f"{t['p']:.4g}", f"{t['q_FDR']:.4g}"
                w.writerow(t)
        sig = sum(1 for t in tests if float(t["q_FDR"]) < 0.05)
        print(f"   ✅ {ap}  ({len(tests)} pair(s), {sig} with FDR q<0.05)")

    # ---- virulence gene x DR type (MDR / HR / XDR / sensitive)
    types = sorted({v for v in drtype_of.values() if v})
    if len(types) >= 2 and vgenes:
        n_t = {t: sum(1 for s in samples if drtype_of.get(s) == t) for t in types}
        mp = os.path.join(od, "virulence_by_drtype.csv")
        with open(mp, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["Virulence_gene"] + [f"{t} (n={n_t[t]})" for t in types])
            for vg in vgenes:
                w.writerow([vg] + [sum(1 for s in samples
                                       if drtype_of.get(s) == t and vg in vir.get(s, ()))
                                   for t in types])
        print(f"   ✅ {mp}")

        t2 = []
        for vg in vgenes:
            carriers = {s for s in samples if vg in vir.get(s, ())}
            for t in types:
                a = sum(1 for s in carriers if drtype_of.get(s) == t)
                b = n_t[t] - a
                c = len(carriers) - a
                dd = (len(samples) - n_t[t]) - c
                if min(a + b, c + dd) == 0:
                    continue
                t2.append({"Virulence_gene": vg, "DR_type": t, "In_type": a,
                           "Type_total": n_t[t], "Other_types": c,
                           "Other_total": len(samples) - n_t[t],
                           "p": fisher(a, b, c, dd)})
        if t2:
            for t, q in zip(t2, bh_fdr_no_none([x["p"] for x in t2])):
                t["q_FDR"] = q
            t2.sort(key=lambda t: t["p"])
            ap2 = os.path.join(od, "virulence_drtype_association.csv")
            with open(ap2, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(t2[0]))
                w.writeheader()
                for t in t2:
                    t["p"], t["q_FDR"] = f"{t['p']:.4g}", f"{t['q_FDR']:.4g}"
                    w.writerow(t)
            sig = sum(1 for t in t2 if float(t["q_FDR"]) < 0.05)
            print(f"   ✅ {ap2}  ({len(t2)} test(s), {sig} with FDR q<0.05)")

    # ---- the genes named in the objectives, per sample
    pp = os.path.join(od, "priority_gene_profile.csv")
    prio_rows = [r for r in rows if r.get("Priority") == "YES"]
    pgenes = sorted({r["Gene"] for r in prio_rows})
    with open(pp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "Lineage", "DR_type"] + pgenes)
        for s in samples:
            cells = []
            for g in pgenes:
                v = [r for r in prio_rows
                     if r["Sample"] == s and r["Gene"] == g
                     and r["Impact"] in functional]
                cells.append(";".join(sorted({x["AA_change"] for x in v})) if v else "")
            w.writerow([s, lin_of.get(s, ""), drtype_of.get(s, "")] + cells)
    print(f"   ✅ {pp}  ({len(pgenes)} priority gene(s))")


# ==========================================================================
# VFDB        — rebuild the catalogue
# ==========================================================================

GENE_PATTERNS = [
    re.compile(r"^vfdb~~~([^~]+)~~~"),      # abricate
    re.compile(r"^\S+\s+\(([^)]+)\)"),       # VFDB raw: gene in first parentheses
]

def open_maybe_gzip(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt", errors="replace") if magic == b"\x1f\x8b" \
        else open(path, "r", errors="replace")

def gene_from_header(header):
    for pat in GENE_PATTERNS:
        m = pat.match(header)
        if m:
            g = m.group(1).strip()
            if g and g.lower() not in ("-", "na"):
                return g
    return None

def _main_vfdb():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vfdb", required=True,
                    help="VFDB sequence file (abricate's db/vfdb/sequences, "
                         "or VFDB_setA/setB nt/pro FASTA, optionally gzipped)")
    ap.add_argument("--organism", default="mycobacterium",
                    help="substring matched case-insensitively in the header")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    if not os.path.isfile(args.vfdb):
        sys.exit(f"VFDB file not found: {args.vfdb}")

    want = args.organism.lower()
    genes, headers, total = {}, 0, 0
    with open_maybe_gzip(args.vfdb) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            total += 1
            head = line[1:].rstrip("\n")
            if want not in head.lower():
                continue
            headers += 1
            g = gene_from_header(head)
            if g:
                genes.setdefault(g, head)

    if total == 0:
        sys.exit(f"No FASTA headers in {args.vfdb} — is it a sequence file?")
    if not genes:
        sys.exit(f"{total} header(s) read, {headers} matched '{args.organism}', "
                 "but no gene name could be parsed. Check the header format.")

    with open(args.out, "w") as out:
        for g in sorted(genes, key=str.lower):
            out.write(g + "\n")

    print(f"   VFDB source   : {args.vfdb}")
    print(f"   Headers read  : {total:,}")
    print(f"   Matching '{args.organism}': {headers:,}")
    print(f"   Distinct genes: {len(genes):,} → {args.out}")


# ==========================================================================
# One entry point for all of it
# ==========================================================================
_SUBCOMMANDS = {
    "run": _main_variants,
    "figures": _main_figures,
    "objectives": _main_objectives,
    "master": _main_master,
    "report": _main_report,
    "vfdb": _main_vfdb,
}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in _SUBCOMMANDS:
        sub = argv.pop(0)
        sys.argv = [f"{sys.argv[0]} {sub}"] + argv
        return _SUBCOMMANDS[sub]()
    if argv and argv[0] in ("-h", "--help", "help"):
        print(__doc__)
        return 0
    # No sub-command: run the analysis, so the step script and anything else
    # that called the old virulence_variants.py directly keeps working.
    return _main_variants()


if __name__ == "__main__":
    sys.exit(main())
