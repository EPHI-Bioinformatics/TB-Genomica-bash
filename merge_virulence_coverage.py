#!/usr/bin/env python3
"""Join per-gene sequencing coverage onto the virulence gene summary.

A virulence table that reports "0 isolates carry a variant in this gene" is
ambiguous: the gene may be invariant across the cohort, or it may simply not
have been sequenced deeply enough to call anything.  Those are opposite
conclusions and the variant table cannot tell them apart -- only the coverage
pass can.  PPE38, RD3 and several PE_PGRS loci sit at 0% breadth in parts of
this cohort, so the distinction is not hypothetical here.

Reads the long per-sample/per-gene coverage written by dr_gene_coverage.py and
adds, for each gene, the median depth and breadth over the cohort plus how many
samples reached the adequacy threshold.  Genes are keyed in the coverage file
as "gene|locus_tag" (from the BED name column), so the join is on locus tag
where available and on gene name otherwise.
"""
import argparse, csv, os, statistics, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def median_or_blank(values):
    vals = [v for v in values if v is not None]
    if not vals:
        return ""
    return round(statistics.median(vals), 1)


def as_float(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def read_coverage(path):
    """{(locus_tag_lower, gene_lower): {depths, breadths, verdicts}}"""
    per_gene = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            name = (row.get("gene") or "").strip()
            if not name:
                continue
            gene, _, tag = name.partition("|")
            key = (tag.strip().lower(), gene.strip().lower())
            slot = per_gene.setdefault(key, {"depth": [], "breadth": [],
                                             "verdict": []})
            slot["depth"].append(as_float(row.get("mean_depth")))
            slot["breadth"].append(as_float(row.get("pct_10x")))
            slot["verdict"].append((row.get("verdict") or "").strip().upper())
    return per_gene


def lookup(per_gene, tag, gene):
    """Match on locus tag first; fall back to gene name."""
    t, g = (tag or "").strip().lower(), (gene or "").strip().lower()
    if (t, g) in per_gene:
        return per_gene[(t, g)]
    for (kt, kg), v in per_gene.items():
        if t and kt == t:
            return v
    for (kt, kg), v in per_gene.items():
        if g and kg == g:
            return v
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", required=True,
                    help="virulence_gene_summary.csv, rewritten in place")
    ap.add_argument("--coverage", required=True,
                    help="long per-sample/per-gene coverage CSV")
    ap.add_argument("--min-breadth", type=float, default=95.0,
                    help="breadth at 10x a sample needs to count as covered")
    a = ap.parse_args()

    if not os.path.exists(a.summary):
        sys.exit(f"no gene summary at {a.summary}")
    if not os.path.exists(a.coverage) or os.path.getsize(a.coverage) == 0:
        print(f"   \u2139 no coverage at {a.coverage} — depth columns not added")
        return

    per_gene = read_coverage(a.coverage)
    if not per_gene:
        print("   \u2139 coverage file held no gene rows — depth columns not added")
        return

    with open(a.summary, newline="") as fh:
        reader = csv.DictReader(fh)
        cols = list(reader.fieldnames or [])
        rows = list(reader)
    if not cols:
        sys.exit(f"{a.summary} has no header")

    added = ["Median_depth", "Median_breadth_10x", "Samples_covered",
             "Samples_measured", "Coverage_flag"]
    for c in added:
        if c not in cols:
            cols.append(c)

    n_matched = n_flagged = 0
    for r in rows:
        cov = lookup(per_gene, r.get("Locus_tag"), r.get("Gene"))
        if cov is None:
            for c in added:
                r[c] = ""
            continue
        n_matched += 1
        breadths = [b for b in cov["breadth"] if b is not None]
        covered = sum(1 for b in breadths if b >= a.min_breadth)
        r["Median_depth"] = median_or_blank(cov["depth"])
        r["Median_breadth_10x"] = median_or_blank(cov["breadth"])
        r["Samples_covered"] = covered
        r["Samples_measured"] = len(breadths)
        # A gene with no variants AND poor coverage is not a negative result.
        poor = len(breadths) - covered
        if poor and poor >= 0.10 * max(1, len(breadths)):
            r["Coverage_flag"] = "low coverage in %d of %d sample(s)" % (
                poor, len(breadths))
            n_flagged += 1
        else:
            r["Coverage_flag"] = ""

    with open(a.summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    # The coverage figure belongs here: this is the only point in the step
    # where the per-sample breadths exist alongside the gene list.
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import virulence_figures as VF
        VF._style(plt)
        by_label = {}
        for r in rows:
            cov = lookup(per_gene, r.get("Locus_tag"), r.get("Gene"))
            if cov:
                by_label[f"{r.get('Gene')} ({r.get('Locus_tag')})"] = cov["breadth"]
        # The standalone coverage figure duplicated panel c of figure 2,
        # so it was a third file saying the same thing.  Set
        # TBG_COVERAGE_FIGURE=1 to bring it back.
        if by_label and os.environ.get("TBG_COVERAGE_FIGURE"):
            name = VF.fig_coverage(plt, os.path.dirname(os.path.abspath(a.summary)),
                                   by_label, min_breadth=a.min_breadth)
            if name:
                print(f"   \u2705 {name}")
    except Exception as exc:
        print(f"   \u2139 coverage figure skipped ({exc})")

    print(f"   \u2705 depth and breadth added for {n_matched} of {len(rows)} gene(s)"
          + (f"; {n_flagged} flagged for low coverage" if n_flagged else ""))
    if n_matched < len(rows):
        print(f"      {len(rows) - n_matched} gene(s) had no coverage row — "
              f"their variant counts cannot be read as negative results")


if __name__ == "__main__":
    main()
