#!/usr/bin/env python3
"""
Build MultiQC custom-content tables from results the pipeline already has.

MultiQC auto-detects fastp, Qualimap, Snippy and TB-Profiler, but the screens
that decide whether a sample is usable -- the coverage gate, the Kraken2
species screen, the mixed-infection verdict -- live in the pipeline's own CSVs
and were absent from the report. One overview row per sample puts them beside
the lineage and resistance call, which is the table a reader actually wants.

Usage: make_mqc_tables.py OUTDIR [key=path …]
"""
import csv, os, sys


def load(path, keys=("sample", "sample_id", "isolate", "id", "Sample", "Seq_ID")):
    """Index a CSV by sample, tolerating ragged rows and odd column names."""
    out = {}
    if not path or not os.path.isfile(path):
        return out
    try:
        with open(path, newline="", encoding="utf-8", errors="replace") as fh:
            rows = list(csv.DictReader(fh))
    except OSError:
        return out
    if not rows:
        return out
    low = {(c or "").strip().lower(): c for c in rows[0] if c}
    col = next((low[k.lower()] for k in keys if k.lower() in low), None)
    if not col:
        return out
    for r in rows:
        s = str(r.get(col) or "").strip()
        s = s[:-8] if s.endswith(".results") else s
        if s:
            out.setdefault(s, {k: ("" if v is None else
                                   (" ".join(map(str, v)) if isinstance(v, list)
                                    else str(v)))
                                for k, v in r.items() if k})
    return out


def g(d, *names):
    low = {(k or "").strip().lower(): v for k, v in d.items()}
    for n in names:
        if low.get(n.lower()) not in (None, ""):
            return low[n.lower()]
    return ""


def write_mqc(path, section, desc, header, rows, plot="table"):
    if not rows:
        return False
    with open(path, "w", newline="", encoding="utf-8") as fh:
        fh.write("# plot_type: '%s'\n# section_name: '%s'\n" % (plot, section))
        fh.write("# description: '%s'\n" % desc.replace("'", ""))
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print("   ✅ %s (%d row(s))" % (path, len(rows)))
    return True


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    src = dict(a.split("=", 1) for a in sys.argv[2:] if "=" in a)

    qc = load(src.get("qc", ""))
    kr = load(src.get("kraken", ""))
    mx = load(src.get("mixed", ""))
    tp = load(src.get("tbprofiler", ""))
    cl = load(src.get("clusters", ""), keys=("Isolate", "sample", "Sample"))
    vir = load(src.get("virulence", ""))

    samples = sorted(set(qc) | set(kr) | set(mx) | set(tp))

    # Restrict to the same sample list the report is built from, so the
    # custom tables cannot show samples that every other module omits.
    keep_set = set(samples)
    want = src.get("samples", "")
    if want and os.path.exists(want):
        with open(want, encoding="utf-8", errors="replace") as fh:
            keep = {ln.strip() for ln in fh if ln.strip()}
        if keep:
            dropped = [s for s in samples if s not in keep]
            samples = [s for s in samples if s in keep]
            keep_set = keep
            if dropped:
                print("   restricted to %d sample(s); %d left out"
                      % (len(samples), len(dropped)))
    if not samples:
        print("   ⚠ no sample found in any input — nothing to write")
        return 0

    # ---- one overview row per sample
    rows = []
    for s in samples:
        q, k, m, t = qc.get(s, {}), kr.get(s, {}), mx.get(s, {}), tp.get(s, {})
        rows.append([
            s,
            g(t, "main_lineage", "lineage"),
            g(t, "sub_lineage", "sublineage"),
            g(t, "drtype", "dr_type"),
            g(q, "mean_depth", "Mean_depth", "mean_coverage"),
            g(q, "pct_10x", "breadth_10x", "Breadth_10X", "wg_breadth"),
            g(q, "verdict", "Status", "QC_status"),
            g(k, "MTBC_pct", "mtbc_pct"),
            g(k, "Status", "verdict"),
            g(m, "Het_percent", "het_percent"),
            g(m, "Cohort_outlier"),
            g(m, "Status"),
            g(cl.get(s, {}), "Cluster_ID", "cluster"),
            g(vir.get(s, {}), "Virulence_variants"),
        ])
    write_mqc(os.path.join(outdir, "tb_overview_mqc.csv"),
              "TB-Genomica sample overview",
              "Every per-sample verdict in one table: the coverage gate, the "
              "Kraken2 species screen and the mixed-infection screen beside the "
              "lineage and drug-resistance call.",
              ["Sample", "Lineage", "Sub-lineage", "DR type", "Mean depth",
               "Breadth 10x", "Coverage verdict", "MTBC %", "Species verdict",
               "Het %", "Cohort outlier", "Mixed verdict", "SNP cluster",
               "Virulence variants"], rows)

    # ---- mixed infection on its own, with the cohort-relative numbers
    mrows = [[s, g(m, "Het_sites"), g(m, "Sites_used"), g(m, "Het_percent"),
              g(m, "Het_robust_z"), g(m, "Cohort_outlier"),
              g(m, "N_main_lineages"), g(m, "Status")]
             for s, m in sorted(mx.items()) if s in keep_set]
    write_mqc(os.path.join(outdir, "tb_mixed_infection_mqc.csv"),
              "Mixed-infection screen",
              "Heterozygous-site fraction per sample. Cohort outlier is the "
              "robust z score against the run's own median, which is the "
              "defensible call; the fixed threshold is kept for comparability.",
              ["Sample", "Het sites", "Sites used", "Het %", "Robust z",
               "Cohort outlier", "Main lineages", "Verdict"], mrows)

    # ---- species screen
    krows = [[s, g(k, "Total_reads"), g(k, "MTBC_pct"),
              g(k, "NonMTBC_Mycobacterium_pct"), g(k, "Human_pct"),
              g(k, "Unclassified_pct"), g(k, "Top_nonMTBC_species"),
              g(k, "Status")]
             for s, k in sorted(kr.items()) if s in keep_set]
    # ---- General Statistics: MTBC share and the next most abundant taxon
    # MultiQC's own Kraken module puts "Homo sapiens" and "Top 5 species" in
    # General Statistics, which answers neither question an MTB run asks:
    # how much of the library is MTBC, and what else is in there.  Those two
    # columns are hidden in multiqc_config.yaml and replaced by these three.
    gpath = os.path.join(outdir, "tb_kraken_generalstats_mqc.yaml")
    try:
        grows = [(s_, k) for s_, k in sorted(kr.items()) if s_ in keep_set]
        if grows:
            def q(v):
                return '"%s"' % str(v).replace("\\", "").replace('"', "'")
            with open(gpath, "w", encoding="utf-8") as fh:
                fh.write('id: "tb_kraken_generalstats"\n')
                fh.write('plot_type: "generalstats"\n')
                fh.write("pconfig:\n")
                fh.write('  - MTBC_pct:\n'
                         '      title: "MTBC %"\n'
                         '      description: "Reads assigned to the '
                         'M. tuberculosis complex"\n'
                         '      min: 0\n      max: 100\n'
                         '      suffix: "%"\n      scale: "RdYlGn"\n'
                         '      format: "{:,.1f}"\n')
                fh.write('  - Second_taxon:\n'
                         '      title: "2nd taxon"\n'
                         '      description: "Most abundant species outside '
                         'the MTBC"\n'
                         '      scale: false\n')
                fh.write('  - Second_taxon_pct:\n'
                         '      title: "2nd taxon %"\n'
                         '      description: "Reads assigned to that species"\n'
                         '      min: 0\n      max: 100\n'
                         '      suffix: "%"\n      scale: "Reds"\n'
                         '      format: "{:,.1f}"\n')
                fh.write("data:\n")
                for s_, k in grows:
                    fh.write("  %s:\n" % q(s_))
                    fh.write("    MTBC_pct: %s\n"
                             % (g(k, "MTBC_pct") or 0))
                    fh.write("    Second_taxon: %s\n"
                             % q(g(k, "Top_nonMTBC_species") or "none"))
                    fh.write("    Second_taxon_pct: %s\n"
                             % (g(k, "Top_nonMTBC_pct") or 0))
            print("   \u2705 %s (%d row(s))" % (gpath, len(grows)))
    except Exception as exc:
        print("   \u26a0 General Statistics kraken columns not written (%s)" % exc)

    write_mqc(os.path.join(outdir, "tb_species_mqc.csv"),
              "Species screen (Kraken2)",
              "Read assignment per sample. A low MTBC fraction points to "
              "contamination rather than mixed infection.",
              ["Sample", "Total reads", "MTBC %", "Other Mycobacterium %",
               "Human %", "Unclassified %", "Top non-MTBC species", "Verdict"],
              krows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
