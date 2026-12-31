#!/usr/bin/env python3
"""Per-gene depth and breadth over a BED of resistance regions.

Reads `samtools depth -a -b <bed> <bam>` on stdin and reports, for each region:
mean/median/min depth, breadth at several thresholds, and how many bases have
no reads at all. Overlapping BED regions are handled: a position counts toward
every region containing it (this BED has mtrA and mtrB on identical coordinates).

Usage: samtools depth -a -b regions.bed in.bam | dr_gene_coverage.py SAMPLE regions.bed OUT.csv
"""
import csv
import os
import sys


def read_bed(path):
    regions = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            if len(f) < 3:
                f = line.split()
            if len(f) < 3:
                continue
            chrom, start, end = f[0], int(f[1]), int(f[2])
            name = f[3] if len(f) > 3 and f[3] else "%s:%d-%d" % (chrom, start, end)
            regions.append({"chrom": chrom, "start": start, "end": end, "name": name})
    return regions


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    sample, bed, out = sys.argv[1], sys.argv[2], sys.argv[3]
    min_depth = int(os.environ.get("DR_COV_MIN_DEPTH", "10"))
    min_breadth = float(os.environ.get("DR_COV_MIN_BREADTH", "0.95"))

    regions = read_bed(bed)
    if not regions:
        sys.exit("no regions in %s" % bed)

    # pos -> depth, only for positions inside the BED
    depth = {}
    seen_chroms = set()
    for line in sys.stdin:
        p = line.split()
        if len(p) < 3:
            continue
        seen_chroms.add(p[0])
        depth[(p[0], int(p[1]))] = int(p[2])

    bed_chroms = {r["chrom"] for r in regions}
    if seen_chroms and not (seen_chroms & bed_chroms):
        sys.stderr.write(
            "   ⚠ chromosome mismatch: BAM has %s, BED has %s — no overlap\n"
            % (sorted(seen_chroms)[:2], sorted(bed_chroms)[:2]))

    rows = []
    for r in regions:
        ds = [depth.get((r["chrom"], p), 0)
              for p in range(r["start"] + 1, r["end"] + 1)]   # BED is 0-based, depth is 1-based
        n = len(ds)
        if n == 0:
            continue
        ds_sorted = sorted(ds)
        mean = sum(ds) / float(n)
        median = (ds_sorted[n // 2] if n % 2
                  else (ds_sorted[n // 2 - 1] + ds_sorted[n // 2]) / 2.0)
        ge = {t: sum(1 for d in ds if d >= t) / float(n)
              for t in (1, 10, 20, 30)}
        zero = sum(1 for d in ds if d == 0)

        if ge[min_depth if min_depth in ge else 10] >= min_breadth:
            verdict = "ADEQUATE"
        elif ge[min_depth if min_depth in ge else 10] >= 0.50:
            verdict = "PARTIAL"
        else:
            verdict = "POOR"
        rows.append({
            "sample": sample, "gene": r["name"], "chrom": r["chrom"],
            "start": r["start"], "end": r["end"], "length": n,
            "mean_depth": round(mean, 2), "median_depth": round(median, 1),
            "min_depth": min(ds), "bases_0x": zero,
            "pct_1x": round(100 * ge[1], 2), "pct_10x": round(100 * ge[10], 2),
            "pct_20x": round(100 * ge[20], 2), "pct_30x": round(100 * ge[30], 2),
            "verdict": verdict,
        })

    hdr = ["sample", "gene", "chrom", "start", "end", "length", "mean_depth",
           "median_depth", "min_depth", "bases_0x", "pct_1x", "pct_10x",
           "pct_20x", "pct_30x", "verdict"]
    new = not os.path.exists(out) or os.path.getsize(out) == 0
    with open(out, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr)
        if new:
            w.writeheader()
        w.writerows(rows)

    if "--quiet" in sys.argv:
        # Step 6f runs this once per isolate; two lines each buried the rest
        # of the log in 214 near-identical lines.  The collation step that
        # follows reports the same information across the cohort.
        return 0

    bad = [r for r in rows if r["verdict"] != "ADEQUATE"]
    worst = sorted(bad, key=lambda r: r["pct_10x"])[:3]
    print("   %d gene(s): %d adequate, %d partial, %d poor"
          % (len(rows), len(rows) - len(bad),
             sum(1 for r in bad if r["verdict"] == "PARTIAL"),
             sum(1 for r in bad if r["verdict"] == "POOR")))
    if worst:
        print("   lowest: " + ", ".join(
            "%s %.0f%% at %dx" % (r["gene"], r["pct_10x"], 10) for r in worst))
    return 0


if __name__ == "__main__":
    sys.exit(main())
