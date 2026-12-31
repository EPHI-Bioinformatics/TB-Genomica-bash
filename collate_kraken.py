#!/usr/bin/env python3
# =========================================================================
# collate_kraken.py — combine Kraken2 reports into CSV tables
#
#   <outdir>/kraken2_combined_report.csv  every line of every report,
#                                         with a Sample column
#   <outdir>/kraken2_summary.csv          one row per sample: read counts,
#                                         MTBC %, human %, unclassified %,
#                                         top non-MTBC species, PASS/FLAG
#   <outdir>/kraken2_flagged_samples.csv  the flagged rows only
#
# Standard library only, so it runs in any environment.
# =========================================================================
import argparse
import csv
import os
import sys

# NCBI taxids
TAX_UNCLASSIFIED = "0"
TAX_ROOT = "1"
TAX_MTBC = "77643"        # Mycobacterium tuberculosis complex
TAX_MTB = "1773"          # Mycobacterium tuberculosis
TAX_MYCOBACTERIUM = "1763"
TAX_MYCOLICIBACTERIUM = "1866885"
TAX_HUMAN = "9606"

MTBC_NAMES = (
    "mycobacterium tuberculosis", "mycobacterium bovis", "mycobacterium africanum",
    "mycobacterium canettii", "mycobacterium canetti", "mycobacterium microti",
    "mycobacterium caprae",
    "mycobacterium pinnipedii", "mycobacterium orygis", "mycobacterium mungi",
    "mycobacterium tuberculosis complex",
)


def is_mtbc(name):
    n = name.lower()
    return any(n.startswith(m) for m in MTBC_NAMES)


def parse_report(path):
    """
    Kraken2 report rows. Handles both the 6-column format and the 8-column
    --report-minimizer-data format by reading rank/taxid/name from the end.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            try:
                pct = float(f[0].strip())
                clade = int(f[1].strip())
                direct = int(f[2].strip())
            except ValueError:
                continue
            raw_name = f[-1]
            rows.append({
                "pct": pct, "clade": clade, "direct": direct,
                "rank": f[-3].strip(), "taxid": f[-2].strip(),
                "name": raw_name.strip(),
                # Kraken indents the name by taxonomic depth; this is what
                # tells us whether one taxon sits inside another.
                "indent": len(raw_name) - len(raw_name.lstrip(" ")),
            })
    return rows


def descendants_of(rows, taxid):
    """Indices of the rows nested under a taxon, by report indentation."""
    out = set()
    start = None
    for i, r in enumerate(rows):
        if r["taxid"] == taxid:
            start = i
            break
    if start is None:
        return out
    base = rows[start]["indent"]
    for j in range(start + 1, len(rows)):
        if rows[j]["indent"] <= base:
            break
        out.add(j)
    return out


def summarise(sample, rows, fail_pct, warn_pct, max_other_pct,
              max_human_pct, max_unclassified_pct, min_reads):
    by_taxid = {r["taxid"]: r for r in rows}

    def pct_of(taxid):
        r = by_taxid.get(taxid)
        return r["pct"] if r else 0.0

    unclassified = pct_of(TAX_UNCLASSIFIED)
    classified = pct_of(TAX_ROOT)
    total = sum(r["clade"] for r in rows if r["taxid"] in (TAX_UNCLASSIFIED, TAX_ROOT))

    # MTBC total: the complex node's clade percentage, plus any MTBC member
    # species the database happens to place outside that node (databases
    # differ over M. canettii in particular). Anything already nested under
    # the complex node is not added twice.
    inside_mtbc = descendants_of(rows, TAX_MTBC)
    mtbc = pct_of(TAX_MTBC)
    for i, r in enumerate(rows):
        if i in inside_mtbc or r["taxid"] == TAX_MTBC:
            continue
        if r["rank"].startswith("S") and is_mtbc(r["name"]):
            mtbc += r["pct"]
    mtb = pct_of(TAX_MTB)
    myco = pct_of(TAX_MYCOBACTERIUM) + pct_of(TAX_MYCOLICIBACTERIUM)
    human = pct_of(TAX_HUMAN)

    others = [r for i, r in enumerate(rows)
              if r["rank"] == "S" and not is_mtbc(r["name"])
              and r["taxid"] != TAX_MTBC and i not in inside_mtbc]
    others.sort(key=lambda r: r["pct"], reverse=True)
    top1 = others[0] if others else None
    top2 = others[1] if len(others) > 1 else None
    nonmtbc_myco = max(0.0, round(myco - mtbc, 3))

    # Judge MTBC as a share of the reads Kraken could actually place.
    # Kraken leaves a large unclassified fraction on a GC-rich genome with
    # a standard database: this cohort sits at a median 86% MTBC with 10%
    # unclassified and 0.01% top named non-MTBC, so the shortfall is
    # unclassified reads, not another organism. Judging raw MTBC% flagged
    # every one of 144 samples, which is the same as flagging none.
    # Contamination is caught by the separate rules below, which look for
    # a named organism rather than for a number failing to reach 100.
    mtbc_classified = (100.0 * mtbc / classified) if classified > 0 else 0.0

    reasons = []
    status = "PASS"
    # A percentage is meaningless when the library is nearly empty: a sample
    # with twenty reads, all TB, scores 100% MTBC. Judge the amount first.
    # One level. Too few reads, a low MTBC share, a contaminant, human
    # reads and unclassified reads are different findings, not a worse
    # and a milder one, and ranking them asserted an ordering the counts
    # cannot settle. Flagged means look at it; the reason says why.
    if total < min_reads:
        # every percentage is meaningless here, so nothing else is tested
        status = "FLAG"
        reasons.append("only %d read(s): too few to judge" % total)
    else:
        # Each check reports independently. These used to sit in the else
        # of the MTBC test, so a contaminated sample was flagged for its
        # MTBC share and the contaminant was never named: the one fact
        # worth acting on went missing exactly when it mattered.
        if classified <= 0:
            status = "FLAG"
            reasons.append("no read could be classified")
        elif mtbc_classified < warn_pct:
            status = "FLAG"
            reasons.append(f"MTBC {mtbc_classified:.1f}% of classified "
                           f"reads < {warn_pct}%")
        if top1 and top1["pct"] > max_other_pct:
            status = "FLAG"
            reasons.append(f"{top1['name']} {top1['pct']:.1f}%")
        if human > max_human_pct:
            status = "FLAG"
            # the top-species rule has already named it in this case
            if not (top1 and top1["taxid"] == TAX_HUMAN):
                reasons.append(f"human {human:.1f}%")
        if unclassified > max_unclassified_pct:
            status = "FLAG"; reasons.append(f"unclassified {unclassified:.1f}%")
        if nonmtbc_myco > max_other_pct:
            status = "FLAG"
            reasons.append(f"non-MTBC Mycobacterium {nonmtbc_myco:.1f}%")

    # A percentage on a denominator of one read is not a measurement.
    # Nine libraries in a real run carried "Top_nonMTBC_pct = 100.0" from a
    # single read, which reads as "100 % human contamination" to anyone
    # quoting the table.  Below min_reads the composition columns are blanked
    # rather than rounded: Total_reads and Flag_class still say what happened,
    # and nothing is left that can be mistaken for a species call.
    too_few = total < min_reads

    def pc(v):
        return "" if too_few else round(v, 3)

    return {
        "Sample": sample,
        "Total_reads": total,
        "Classified_pct": pc(classified),
        "Unclassified_pct": pc(unclassified),
        "MTBC_pct": pc(mtbc),
        # the number the verdict is based on; MTBC_pct stays beside it so
        # the raw figure is never lost
        "MTBC_pct_of_classified": pc(mtbc_classified),
        # Two unrelated problems were arriving in one undifferentiated
        # list. A library of 6 reads is a sequencing failure the depth
        # gate at step 5b already owns; the wrong organism is this
        # screen's own finding and the only one that needs a decision
        # here. Separating them keeps the second visible.
        "Flag_class": ("" if status == "PASS"
                       else ("too few reads" if total < min_reads
                             else "species content")),
        "M_tuberculosis_pct": pc(mtb),
        "Mycobacterium_genus_pct": pc(myco),
        "NonMTBC_Mycobacterium_pct": pc(nonmtbc_myco),
        "Human_pct": pc(human),
        "Top_nonMTBC_species": "" if too_few else (top1["name"] if top1 else ""),
        "Top_nonMTBC_pct": pc(top1["pct"]) if top1 else pc(0.0),
        "Second_nonMTBC_species": "" if too_few else (top2["name"] if top2 else ""),
        "Second_nonMTBC_pct": pc(top2["pct"]) if top2 else pc(0.0),
        "Status": status,
        "Reason": "; ".join(reasons),
    }


def main():
    ap = argparse.ArgumentParser(description="Collate Kraken2 reports into CSV")
    ap.add_argument("--reports-dir", "-r", required=True,
                    help="Directory holding the *.kreport files")
    ap.add_argument("--output-dir", "-o", required=True)
    ap.add_argument("--suffix", default=".kreport",
                    help="Report file suffix (default .kreport)")
    ap.add_argument("--min-percent", type=float, default=0.0,
                    help="Leave taxa below this clade %% out of the combined "
                         "table (default 0 = keep everything)")
    ap.add_argument("--warn-mtbc-pct", type=float, default=90.0,
                    help="flag below this MTBC share of CLASSIFIED reads "
                         "(not of all reads: a large unclassified fraction "
                         "is normal for MTB)")
    ap.add_argument("--fail-mtbc-pct", type=float, default=80.0,
                    help="kept so existing configuration still runs; with "
                         "one flag level only --warn-mtbc-pct applies")
    ap.add_argument("--max-other-pct", type=float, default=10.0)
    ap.add_argument("--max-human-pct", type=float, default=10.0)
    ap.add_argument("--max-unclassified-pct", type=float, default=20.0)
    ap.add_argument("--min-reads", type=int, default=10000,
                    help="Below this many reads the species percentages are "
                         "not meaningful and the sample is flagged "
                         "(default 10000)")
    args = ap.parse_args()

    if not os.path.isdir(args.reports_dir):
        sys.exit(f"Reports directory not found: {args.reports_dir}")
    os.makedirs(args.output_dir, exist_ok=True)

    files = sorted(f for f in os.listdir(args.reports_dir)
                   if f.endswith(args.suffix))
    if not files:
        sys.exit(f"No {args.suffix} files found in {args.reports_dir}")

    combined_path = os.path.join(args.output_dir, "kraken2_combined_report.csv")
    summary_path = os.path.join(args.output_dir, "kraken2_summary.csv")
    flagged_path = os.path.join(args.output_dir, "kraken2_flagged_samples.csv")

    summaries = []
    n_lines = 0
    with open(combined_path, "w", newline="") as out:
        w = csv.writer(out)
        w.writerow(["Sample", "Percent", "Clade_reads", "Direct_reads",
                    "Rank", "TaxID", "Name"])
        for fname in files:
            sample = fname[: -len(args.suffix)]
            rows = parse_report(os.path.join(args.reports_dir, fname))
            if not rows:
                print(f"⚠ {sample}: empty or unreadable report")
                continue
            for r in rows:
                if r["pct"] >= args.min_percent:
                    w.writerow([sample, r["pct"], r["clade"], r["direct"],
                                r["rank"], r["taxid"], r["name"]])
                    n_lines += 1
            summaries.append(summarise(
                sample, rows, args.fail_mtbc_pct, args.warn_mtbc_pct,
                args.max_other_pct, args.max_human_pct, args.max_unclassified_pct,
                args.min_reads))

    if not summaries:
        sys.exit("No usable Kraken2 reports.")

    cols = list(summaries[0].keys())
    with open(summary_path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols)
        w.writeheader()
        for s in summaries:
            w.writerow(s)

    flagged = [s for s in summaries if s["Status"] != "PASS"]
    with open(flagged_path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols)
        w.writeheader()
        for s in flagged:
            w.writerow(s)

    n_flag = len(flagged)
    thin = [s for s in flagged if s["Flag_class"] == "too few reads"]
    species = [s for s in flagged if s["Flag_class"] == "species content"]
    print(f"✅ Combined table: {combined_path} ({n_lines:,} rows from {len(summaries)} samples)")
    print(f"✅ Summary:        {summary_path}")
    print(f"   PASS {len(summaries) - n_flag} | FLAG {n_flag} (for review)")
    if thin:
        print(f"     {len(thin)} too few reads to judge the species "
              f"(a depth problem; the quality gate at step 5b decides these)")
    if species:
        print(f"     {len(species)} species content")
    if flagged:
        print(f"\u26a0 Flagged samples ({n_flag}) \u2192 {flagged_path}")
        # species content first: those are this screen's own findings
        for s in species[:12]:
            print(f"   {s['Status']:4s} {s['Sample']}: MTBC {s['MTBC_pct']}% - {s['Reason']}")
        if len(species) > 12:
            print(f"   \u2026 and {len(species) - 12} more on species content")
        if thin:
            names = ", ".join(x["Sample"] for x in thin[:8])
            print(f"   too few reads: {names}"
                  + (f", and {len(thin) - 8} more" if len(thin) > 8 else ""))


if __name__ == "__main__":
    sys.exit(main())
