#!/usr/bin/env python3
"""
Collate per-sample CSVs by column NAME, not by position.

tbtAMR emits a different column count for samples where a drug was not
tested (the run log shows "15 drug(s) tested" beside "14 drug(s) tested").
Taking the header from the first file and appending the rest blind then puts
values under the wrong columns, and leaves rows longer than the header, which
csv.DictReader hands back as a list under the key None -- the AttributeError
that killed step 6d after a six-hour tbtAMR run.

Usage: collate_csv.py OUT.csv IN1.csv [IN2.csv …]
"""
import csv, sys


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out, inputs = sys.argv[1], sys.argv[2:]
    cols, rows, ragged, widths = [], [], 0, set()
    for path in inputs:
        try:
            with open(path, newline="", encoding="utf-8", errors="replace") as fh:
                rdr = csv.reader(fh)
                try:
                    hdr = next(rdr)
                except StopIteration:
                    continue
                hdr = [h.strip() for h in hdr]
                widths.add(len(hdr))
                for h in hdr:
                    if h and h not in cols:
                        cols.append(h)
                for rec in rdr:
                    if not any(f.strip() for f in rec):
                        continue
                    if len(rec) != len(hdr):
                        ragged += 1
                    rows.append(dict(zip(hdr, rec)))   # zip stops at the short one
        except OSError as e:
            print(f"   ⚠ {path}: {e}", file=sys.stderr)
    if not cols:
        sys.exit("no readable input")
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    msg = f"   {len(rows)} row(s), {len(cols)} column(s) from {len(inputs)} file(s)"
    if len(widths) > 1:
        msg += f"; inputs had {len(widths)} different column counts {sorted(widths)}"
    if ragged:
        msg += f"; {ragged} row(s) did not match their own header"
    print(msg)


if __name__ == "__main__":
    main()
