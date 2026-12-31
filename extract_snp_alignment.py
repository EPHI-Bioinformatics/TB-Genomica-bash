#!/usr/bin/env python3
"""Reduce a whole-genome alignment to its variable sites.

Writes:
  <out>                 the SNP-only alignment
  <out>.constant_sites  'a,c,g,t' counts of invariant sites, for IQ-TREE -fconst
  <out>.positions       1-based reference coordinate of each kept column

-fconst lets IQ-TREE reconstruct the full likelihood from the SNP alignment,
which is more accurate than +ASC alone because +ASC only corrects for the
*absence* of constant sites, it does not know how many there were.

Usage: extract_snp_alignment.py IN.fasta OUT.fasta [--max-missing 0.1]
"""
import sys
import numpy as np

BASES = (b"A", b"C", b"G", b"T")


def read_fasta(path):
    names, seqs, cur = [], [], []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur)); cur = []
                names.append(line[1:].split()[0])
            else:
                cur.append(line.upper())
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    inp, out = sys.argv[1], sys.argv[2]
    max_missing = 1.0
    if "--max-missing" in sys.argv:
        max_missing = float(sys.argv[sys.argv.index("--max-missing") + 1])

    names, seqs = read_fasta(inp)
    if len(names) < 2:
        sys.exit("need at least 2 sequences, found %d" % len(names))
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        sys.exit("sequences differ in length: %s" % sorted(lengths))

    arr = np.frombuffer("".join(seqs).encode("ascii"),
                        dtype="S1").reshape(len(seqs), -1)
    n_tax, n_col = arr.shape
    known = np.isin(arr, BASES)

    # how many distinct known bases at each column
    present = np.zeros((4, n_col), dtype=bool)
    for i, b in enumerate(BASES):
        present[i] = (arr == b).any(axis=0)
    n_alleles = present.sum(axis=0)

    missing_frac = 1.0 - known.sum(axis=0) / float(n_tax)
    ok = missing_frac <= max_missing

    variable = (n_alleles > 1) & ok
    constant = (n_alleles == 1) & ok
    keep = np.flatnonzero(variable)

    # constant-site counts, in A,C,G,T order, for -fconst
    const_counts = [int(((arr == b).any(axis=0) & constant).sum()) for b in BASES]

    with open(out, "w") as fh:
        for nm, row in zip(names, arr[:, keep]):
            fh.write(">%s\n%s\n" % (nm, row.tobytes().decode("ascii")))
    with open(out + ".constant_sites", "w") as fh:
        fh.write("%d,%d,%d,%d\n" % tuple(const_counts))
    with open(out + ".positions", "w") as fh:
        for p in keep:
            fh.write("%d\n" % (p + 1))

    dropped = int((~ok).sum())
    print("   Taxa:            %d" % n_tax)
    print("   Alignment:       %d column(s)" % n_col)
    print("   Variable sites:  %d" % len(keep))
    print("   Constant sites:  %d (A,C,G,T = %s)"
          % (sum(const_counts), ",".join(str(c) for c in const_counts)))
    if dropped:
        print("   Dropped for >%.0f%% missing data: %d column(s)"
              % (max_missing * 100, dropped))
    if len(keep) < 10:
        print("   ⚠ very few variable sites — check the consensus step")
    return 0


if __name__ == "__main__":
    sys.exit(main())
