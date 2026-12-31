#!/usr/bin/env python3
"""Turn the long per-gene coverage table into a matrix, a flag list and
MultiQC content, and cross-check it against the resistance calls.

A gene with poor coverage makes a 'susceptible' call in that gene uninformative:
no reads means no evidence either way. Those combinations are listed separately
so they can be excluded from, or footnoted in, anything reported.
"""
import csv
import os
import sys
from collections import defaultdict

GENE_DRUGS = {
    "rpoB": "rifampicin", "rpoA": "rifampicin", "rpoC": "rifampicin",
    "katG": "isoniazid", "inhA": "isoniazid", "ahpC": "isoniazid",
    "fabG1": "isoniazid", "ndh": "isoniazid",
    "embA": "ethambutol", "embB": "ethambutol", "embC": "ethambutol",
    "embR": "ethambutol", "ubiA": "ethambutol", "aftB": "ethambutol",
    "pncA": "pyrazinamide", "rpsA": "pyrazinamide", "panD": "pyrazinamide",
    "clpC1": "pyrazinamide",
    "gyrA": "fluoroquinolones", "gyrB": "fluoroquinolones",
    "rrs": "aminoglycosides", "eis": "aminoglycosides", "tlyA": "capreomycin",
    "rpsL": "streptomycin", "gid": "streptomycin",
    "ethA": "ethionamide", "ethR": "ethionamide",
    "Rv0678": "bedaquiline/clofazimine", "mmpL5": "bedaquiline/clofazimine",
    "mmpS5": "bedaquiline/clofazimine", "atpE": "bedaquiline",
    "pepQ": "bedaquiline/clofazimine",
    "ddn": "delamanid/pretomanid", "fbiA": "delamanid/pretomanid",
    "fbiB": "delamanid/pretomanid", "fbiC": "delamanid/pretomanid",
    "fgd1": "delamanid/pretomanid", "Rv2983": "delamanid/pretomanid",
    "rplC": "linezolid", "rrl": "linezolid",
    "whiB7": "aminoglycosides/macrolides", "Rv1258c": "efflux",
}


def main():
    long_csv, outdir = sys.argv[1], sys.argv[2]
    conc = sys.argv[3] if len(sys.argv) > 3 else ""
    rows = list(csv.DictReader(open(long_csv, newline="")))
    if not rows:
        sys.exit("no rows in %s" % long_csv)

    samples = sorted({r["sample"] for r in rows})
    genes = sorted({r["gene"] for r in rows})
    mean = {(r["sample"], r["gene"]): r["mean_depth"] for r in rows}
    pct10 = {(r["sample"], r["gene"]): float(r["pct_10x"]) for r in rows}
    verdict = {(r["sample"], r["gene"]): r["verdict"] for r in rows}

    # ---- wide matrix of mean depth ----
    with open(os.path.join(outdir, "dr_gene_mean_depth_matrix.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["sample"] + genes)
        for s in samples:
            w.writerow([s] + [mean.get((s, g), "") for g in genes])

    # ---- wide matrix of breadth at 10x ----
    with open(os.path.join(outdir, "dr_gene_breadth10x_matrix.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["sample"] + genes)
        for s in samples:
            w.writerow([s] + [pct10.get((s, g), "") for g in genes])

    # ---- flagged gene/sample combinations ----
    flagged = [r for r in rows if r["verdict"] != "ADEQUATE"]
    with open(os.path.join(outdir, "dr_gene_coverage_flagged.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "gene", "drug(s)", "mean_depth", "pct_10x",
                    "bases_0x", "verdict"])
        for r in sorted(flagged, key=lambda r: (r["sample"], float(r["pct_10x"]))):
            w.writerow([r["sample"], r["gene"],
                        GENE_DRUGS.get(r["gene"], ""), r["mean_depth"],
                        r["pct_10x"], r["bases_0x"], r["verdict"]])

    # ---- per-gene summary across samples ----
    per_gene = defaultdict(list)
    for r in rows:
        per_gene[r["gene"]].append(float(r["pct_10x"]))
    with open(os.path.join(outdir, "dr_gene_summary_by_gene.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "drug(s)", "samples", "median_pct_10x",
                    "samples_adequate", "samples_partial", "samples_poor"])
        for g in genes:
            vs = sorted(per_gene[g])
            med = vs[len(vs) // 2] if vs else 0
            vd = [verdict[(s, g)] for s in samples if (s, g) in verdict]
            w.writerow([g, GENE_DRUGS.get(g, ""), len(vs), round(med, 2),
                        vd.count("ADEQUATE"), vd.count("PARTIAL"), vd.count("POOR")])

    # ---- MultiQC: one row per sample ----
    with open(os.path.join(outdir, "tb_dr_coverage_mqc.csv"), "w",
              newline="", encoding="utf-8") as fh:
        for l in ["# id: 'tb_dr_gene_coverage'",
                  "# section_name: 'Resistance-gene coverage'",
                  "# description: 'Depth over the resistance genes. A gene with poor "
                  "coverage cannot support a susceptible call.'",
                  "# plot_type: 'table'",
                  "# pconfig:",
                  "#     id: 'tb_dr_gene_coverage_table'",
                  "#     namespace: 'TB-Genomica'"]:
            fh.write(l + "\n")
        w = csv.writer(fh)
        w.writerow(["Sample", "Genes adequate", "Genes partial", "Genes poor",
                    "Lowest gene", "Lowest % at 10x"])
        for s in samples:
            vd = [verdict[(s, g)] for g in genes if (s, g) in verdict]
            lowest = min(((pct10[(s, g)], g) for g in genes if (s, g) in pct10),
                         default=(0, "-"))
            w.writerow([s, vd.count("ADEQUATE"), vd.count("PARTIAL"),
                        vd.count("POOR"), lowest[1], round(lowest[0], 1)])

    # ---- cross-check against the resistance calls ----
    n_cross = 0
    if conc and os.path.exists(conc):
        drug_gene = defaultdict(list)
        for g, d in GENE_DRUGS.items():
            for one in d.split("/"):
                drug_gene[one.strip().lower()].append(g)
        out = os.path.join(outdir, "dr_calls_on_low_coverage.csv")
        with open(out, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["sample", "drug", "consensus_call", "gene",
                        "gene_mean_depth", "gene_pct_10x", "gene_verdict",
                        "caution"])
            for r in csv.DictReader(open(conc, newline="")):
                s, dr = r.get("sample", ""), (r.get("drug", "") or "").lower()
                call = r.get("consensus", "")
                for g in drug_gene.get(dr, []):
                    if (s, g) not in verdict or verdict[(s, g)] == "ADEQUATE":
                        continue
                    w.writerow([s, dr, call, g, mean.get((s, g), ""),
                                pct10.get((s, g), ""), verdict[(s, g)],
                                "susceptible call not supported by coverage"
                                if call == "S" else "call rests on partial coverage"])
                    n_cross += 1

    print("   Samples: %d | genes: %d" % (len(samples), len(genes)))
    print("   Gene/sample combinations below threshold: %d of %d"
          % (len(flagged), len(rows)))
    if n_cross:
        print("   ⚠ %d resistance call(s) sit on genes with inadequate coverage"
              % n_cross)
        print("     → dr_calls_on_low_coverage.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
