#!/usr/bin/env python3
"""
TB-Genomica self-test: run the parts that have no external dependencies
against small built-in fixtures, and check the things that are easy to break
and hard to see.

Why this exists.  The figures are regenerated on every run and go straight
into a manuscript, and their failures are quiet ones: a label that outgrows
its card, a count that lands on a title, a band that no longer sums to the
drop it describes.  None of those raise an exception, and all of them have
happened.  An eye check catches some of them some of the time; a measurement
catches all of them every time.

It does not run the pipeline.  Mapping, variant calling, alignment and the
trees need real data, real tools and real time; this covers the reporting
layer, where the silent defects live.  A pass here says the figures and
tables are internally consistent, not that the analysis is right.

    python3 selftest.py            # run every check
    python3 selftest.py -v         # show each check as it runs

Exit status is 0 when every check passes, 1 otherwise.
"""
import argparse
import csv
import os
import py_compile
import ast
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FAILED = []
PASSED = []
VERBOSE = False


def check(name, ok, detail=""):
    (PASSED if ok else FAILED).append(name)
    if VERBOSE or not ok:
        print("  %s %s%s" % ("✅" if ok else "❌", name,
                             ("  — " + detail) if detail and not ok else ""))


# --------------------------------------------------------------------------
# fixtures
# --------------------------------------------------------------------------
def build_cohort(root):
    """A 20-library cohort that exercises every branch of the flow figure.

    Shaped like the real run: some libraries lose every read at fastp, some
    reach the coverage gate having produced almost no sequence, some map
    thinly, some pass depth but not breadth.
    """
    raw, trim, qm, snippy, csvd = (os.path.join(root, d) for d in
                                   ("raw", "trim", "qm", "snippy", "csv"))
    for d in (raw, trim, qm, snippy, csvd):
        os.makedirs(d, exist_ok=True)

    names = ["S%02d" % i for i in range(1, 21)]
    zero_fastp = names[:3]                      # no reads survive trimming
    no_usable = names[3:6]                      # 1-4 reads reach the gate
    thin = names[6:9]                           # mapped, far too shallow
    breadth = names[9:10]                       # depth fine, breadth not
    kept = names[10:]                           # 10 analysed

    for s in names:
        open(os.path.join(raw, "%s_R1.fastq.gz" % s), "w").close()
        open(os.path.join(raw, "%s_R2.fastq.gz" % s), "w").close()

    with open(os.path.join(csvd, "fastp_zero_reads_dropped.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "Reason"])
        for s in zero_fastp:
            w.writerow([s, "Zero reads remaining after fastp filtering"])

    reads = dict.fromkeys(kept + thin + breadth, 1_400_000)
    reads.update({s: n for s, n in zip(no_usable, (1, 2, 4))})
    reads.update(dict.fromkeys(zero_fastp, 0))
    with open(os.path.join(csvd, "combined_trimmed_fastq_summary.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "trim_R1_reads", "trim_R2_reads"])
        for s in names:
            w.writerow([s, reads[s] // 2, reads[s] - reads[s] // 2])

    with open(os.path.join(csvd, "low_quality_samples_rejected.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sample", "Reason"])
        for s in no_usable:
            w.writerow([s, "Low Depth(0x) Low 10X Breadth(0%)"])
        for s, d, b in zip(thin, (0.21, 1.8, 6.4), (0.0, 0.7, 22.5)):
            w.writerow([s, "Low Depth(%sx) Low 10X Breadth(%s%%)" % (d, b)])
        for s in breadth:
            w.writerow([s, "Low 10X Breadth(55.2%)"])

    surv = [s for s in names if s not in zero_fastp]
    with open(os.path.join(csvd, "high_quality_samples.txt"), "w") as fh:
        fh.write("\n".join(kept) + "\n")
    with open(os.path.join(csvd, "analysis_samples.txt"), "w") as fh:
        fh.write("\n".join(kept) + "\n")
    for s in surv:
        os.makedirs(os.path.join(qm, s), exist_ok=True)
        os.makedirs(os.path.join(snippy, s), exist_ok=True)
        open(os.path.join(trim, "%s_R1.trim.fastq.gz" % s), "w").close()

    return {"root": root, "names": names, "kept": kept,
            "zero_fastp": zero_fastp, "no_usable": no_usable,
            "raw": raw, "trim": trim, "qm": qm, "snippy": snippy,
            "csv": csvd}


# --------------------------------------------------------------------------
# the checks
# --------------------------------------------------------------------------
def check_syntax():
    py = [f for f in sorted(os.listdir(HERE)) if f.endswith(".py")]
    sh = [f for f in sorted(os.listdir(HERE)) if f.endswith(".sh")]
    bad = []
    with tempfile.TemporaryDirectory() as tmp:
        for f in py:
            try:
                py_compile.compile(os.path.join(HERE, f), doraise=True,
                                   cfile=os.path.join(tmp, f + "c"))
            except py_compile.PyCompileError as exc:
                bad.append("%s: %s" % (f, exc))
    check("every .py compiles (%d files)" % len(py), not bad, "; ".join(bad))

    bad = []
    for f in sh:
        p = subprocess.run(["bash", "-n", os.path.join(HERE, f)],
                           capture_output=True, text=True)
        if p.returncode:
            bad.append("%s: %s" % (f, p.stderr.strip()))
    check("every .sh parses (%d files)" % len(sh), not bad, "; ".join(bad))


def check_sample_flow(fx):
    out = os.path.join(fx["root"], "flow")
    os.makedirs(out, exist_ok=True)
    p = subprocess.run(
        [sys.executable, "-I", os.path.join(HERE, "sample_flow.py"),
         "--raw-dir", fx["raw"], "--fastp-dir", fx["trim"],
         "--qualimap-dir", fx["qm"], "--snippy-dir", fx["snippy"],
         "--csv-dir", fx["csv"],
         "--high-quality", os.path.join(fx["csv"], "high_quality_samples.txt"),
         "--analysis-samples", os.path.join(fx["csv"], "analysis_samples.txt"),
         "--out-dir", out], capture_output=True, text=True)
    check("sample_flow runs", p.returncode == 0, p.stderr.strip()[-300:])
    if p.returncode:
        return

    for f in ("sample_flow.pdf", "sample_flow.svg", "sample_flow.csv",
              "sample_flow.txt"):
        path = os.path.join(out, f)
        check("sample_flow writes %s" % f,
              os.path.isfile(path) and os.path.getsize(path) > 0)

    text = open(os.path.join(out, "sample_flow.txt")).read()

    # the counts in the table and the counts in the text are one cohort
    rows = list(csv.DictReader(open(os.path.join(out, "sample_flow.csv"))))
    analysed = [r for r in rows if r["Fate"] == "analysed"]
    check("every library appears in the table once",
          len(rows) == len(fx["names"]),
          "%d rows for %d libraries" % (len(rows), len(fx["names"])))
    check("the analysed set matches the analysis list",
          sorted(r["Sample"] for r in analysed) == sorted(fx["kept"]))
    check("the final count in the text matches the table",
          ("Analysed: n = %d" % len(fx["kept"])) in text)

    # each stage's named reasons account for every library it dropped
    import re
    bad = []
    for block in re.findall(r"excluded (\d+):\n(.*?)(?:\n\s*(?:samples:|as "
                            r"recorded|\Z))", text, re.S):
        want = int(block[0])
        got = sum(int(n) for n in
                  re.findall(r"^\s*(\d+)\s+\D", block[1], re.M))
        if want != got:
            bad.append("%d named of %d dropped" % (got, want))
    check("every excluded library has a named reason", not bad,
          "; ".join(bad))

    # the running count never rises
    ns = [int(n) for n in re.findall(r"n = (\d+)", text)]
    check("the running count never increases",
          all(a >= b for a, b in zip(ns, ns[1:])), str(ns))

    # a library that reached the gate with no sequence is called that
    check("libraries with no usable reads are not called a mapping failure",
          "no usable reads from sequencing" in text
          and "1-4 reads after trimming" in text,
          "the 0x-depth wording is still being used for empty libraries")


def check_workflow_figure(fx):
    out = os.path.join(fx["root"], "wf")
    os.makedirs(out, exist_ok=True)
    flow_csv = os.path.join(fx["root"], "flow", "sample_flow.csv")
    cmd = [sys.executable, "-I", os.path.join(HERE, "pipeline_diagram.py"),
           "--out-dir", out]
    if os.path.isfile(flow_csv):
        cmd += ["--sample-flow", flow_csv]
    p = subprocess.run(cmd, capture_output=True, text=True)
    check("pipeline_diagram runs", p.returncode == 0, p.stderr.strip()[-300:])
    if p.returncode:
        return
    for f in ("pipeline_workflow.pdf", "pipeline_workflow.svg"):
        path = os.path.join(out, f)
        check("pipeline_diagram writes %s" % f,
              os.path.isfile(path) and os.path.getsize(path) > 0)
    # the figure reports its own overset labels on stderr
    check("every label fits its card",
          "do not fit their card" not in p.stderr,
          p.stderr.strip()[-300:])


def check_kraken(fx):
    d = os.path.join(fx["root"], "kraken")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "tiny.kreport"), "w") as fh:
        fh.write("100.00\t1\t0\tR\t1\troot\n"
                 "100.00\t1\t0\tD\t2759\t  Eukaryota\n"
                 "100.00\t1\t1\tS\t9606\t    Homo sapiens\n")
    with open(os.path.join(d, "deep.kreport"), "w") as fh:
        fh.write("100.00\t60000\t0\tR\t1\troot\n"
                 " 90.00\t54000\t0\tG\t1763\t  Mycobacterium\n"
                 " 90.00\t54000\t54000\tS\t1773\t    "
                 "Mycobacterium tuberculosis\n"
                 " 10.00\t6000\t6000\tU\t0\tunclassified\n")
    p = subprocess.run(
        [sys.executable, "-I", os.path.join(HERE, "collate_kraken.py"),
         "--reports-dir", d, "--output-dir", d],
        capture_output=True, text=True)
    check("collate_kraken runs", p.returncode == 0, p.stderr.strip()[-300:])
    summary = os.path.join(d, "kraken2_summary.csv")
    if p.returncode or not os.path.isfile(summary):
        return
    rows = {r["Sample"]: r for r in csv.DictReader(open(summary))}
    tiny, deep = rows.get("tiny", {}), rows.get("deep", {})
    pct = ("MTBC_pct", "Human_pct", "Top_nonMTBC_pct", "Unclassified_pct")
    check("a one-read library reports no species percentages",
          all(tiny.get(c, "") == "" for c in pct),
          "still reporting " + repr({c: tiny.get(c) for c in pct}))
    check("a one-read library is still counted and flagged",
          tiny.get("Total_reads") == "1"
          and tiny.get("Flag_class") == "too few reads",
          repr((tiny.get("Total_reads"), tiny.get("Flag_class"))))
    check("a normal library still reports its percentages",
          deep.get("MTBC_pct") not in ("", None),
          "percentages were suppressed on a 60k-read library")


def check_discover_samples(root):
    """discover_samples must find paired and single-end libraries, and a bare
    SAMPLE.fastq.gz must never shadow a SAMPLE_1/_2 pair of the same name."""
    import gzip as _gz
    proj = os.path.join(root, "disc")
    reads = os.path.join(proj, "raw_reads")
    refs = os.path.join(proj, "reference_genomes")
    os.makedirs(reads, exist_ok=True)
    os.makedirs(refs, exist_ok=True)
    with open(os.path.join(refs, "H37Rv.fasta"), "w") as fh:
        fh.write(">NC_000962.3 test\nACGTACGTAC\n")
    for f in ("H37Rv.gff", "H37Rv.gbk"):
        open(os.path.join(refs, f), "w").close()
    for name in ("A_1", "A_2", "B_R1", "B_R2", "C", "D_1",
                 "E", "E_1", "E_2", "F_R1_001", "F_R2_001"):
        with _gz.open(os.path.join(reads, name + ".fastq.gz"), "wb") as fh:
            fh.write(b"")
    open(os.path.join(reads, "index.html"), "w").close()

    probe = ('source "%s/00_config.sh"; discover_samples "%s"; '
             'for s in "${SAMPLES[@]}"; do '
             'echo "$s|$(basename "${R1_OF[$s]}")|'
             '${R2_OF[$s]:+$(basename "${R2_OF[$s]}")}"; done') % (HERE, reads)

    def run(env_extra):
        env = dict(os.environ, TBG_PROJECT_DIR=proj)
        env.update(env_extra)
        pr = subprocess.run(["bash", "-c", probe], capture_output=True,
                            text=True, env=env)
        out = {}
        for line in pr.stdout.strip().splitlines():
            if "|" in line:
                k, rest = line.split("|", 1)
                out[k] = rest
        return out, pr

    got, pr = run({})
    want = {
        "A": "A_1.fastq.gz|A_2.fastq.gz",
        "B": "B_R1.fastq.gz|B_R2.fastq.gz",
        "C": "C.fastq.gz|",                 # single-end, no mate suffix
        "D": "D_1.fastq.gz|",               # paired name, mate absent
        "E": "E_1.fastq.gz|E_2.fastq.gz",   # the pair, NOT the bare E.fastq.gz
        "F": "F_R1_001.fastq.gz|F_R2_001.fastq.gz",
    }
    check("discover_samples finds every library",
          sorted(got) == sorted(want),
          "got %s (stderr: %s)" % (sorted(got), pr.stderr[-200:]))
    check("single-end SAMPLE.fastq.gz is picked up",
          got.get("C") == want["C"], "C -> %r" % got.get("C"))
    check("a bare file never shadows a pair of the same name",
          got.get("E") == want["E"], "E -> %r" % got.get("E"))
    check("non-FASTQ files are ignored",
          "index" not in got, "got %s" % sorted(got))
    bad = dict((k, v) for k, v in got.items() if want.get(k) != v)
    check("every library maps to the right files", not bad, "wrong: %s" % bad)

    off, _ = run({"INCLUDE_SINGLE_END": "0"})
    check("INCLUDE_SINGLE_END=0 restores paired-only discovery",
          "C" not in off and sorted(off) == ["A", "B", "D", "E", "F"],
          "got %s" % sorted(off))


def check_linkage_matches_clusters():
    """The dendrograms must be drawn with a linkage whose cut at the threshold
    reproduces the reported clusters.  Average linkage does not: an isolate
    joined to its cluster through one close link falls outside the
    average-linkage group, so the same figure once showed 28 clustered
    isolates in its leaf labels and 25 in its branches."""
    import numpy as np
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from scipy.sparse.csgraph import connected_components

    # a chained cluster: A-B 12, B-C 12, A-C 16 -- one link over the threshold
    D = np.array([[0, 12, 16, 400, 410],
                  [12, 0, 12, 402, 412],
                  [16, 12, 0, 405, 415],
                  [400, 402, 405, 0, 60],
                  [410, 412, 415, 60, 0]], dtype=float)
    _, comp = connected_components((D <= 12).astype(int), directed=False)
    groups = lambda l: sorted(sorted(np.where(l == k)[0].tolist())
                              for k in set(l) if (l == k).sum() > 1)
    want = groups(comp)
    cond = squareform(D, checks=False)
    got = groups(fcluster(linkage(cond, method="single"), 12, "distance"))
    check("single-linkage cut reproduces the reported clusters", got == want,
          "%s vs %s" % (got, want))
    avg = groups(fcluster(linkage(cond, method="average"), 12, "distance"))
    check("the test fixture does separate the two linkages", avg != want,
          "average linkage agreed, so this check proves nothing")

    src = open(os.path.join(HERE, "snp_clustering.py")).read()
    check("snp_clustering.py draws no average-linkage dendrogram",
          'method="average"' not in src,
          "found method=\"average\" in snp_clustering.py")
    tbf = open(os.path.join(HERE, "tb_figures.py")).read()
    check("tb_figures.py draws no average-linkage dendrogram",
          'method="average"' not in tbf,
          "found method=\"average\" in tb_figures.py")
    check("no linkage height is labelled as a SNP distance",
          '.dist:.1f} SNPs' not in tbf and '.dist:.1f} SNP' not in tbf,
          "a merge height is still being printed as SNPs")


def check_cluster_palettes_match():
    """Steps 12 and 14 draw clusters in Python, step 13 in R.  Two palettes
    meant the same cluster was red in one figure of a paper and blue in
    another, which is worse than an ugly colour: it misleads anyone
    cross-referencing two figures."""
    import re
    py = open(os.path.join(HERE, "tb_figures.py")).read()
    r = open(os.path.join(HERE, "phylogeny_visualization.R")).read()
    m = re.search(r"CLUSTER_PALETTE\s*=\s*\[(.*?)\]", py, re.S)
    n = re.search(r"CLUSTER_PAL\s*<-\s*c\((.*?)\)", r, re.S)
    check("both cluster palettes are declared", bool(m) and bool(n),
          "python=%s r=%s" % (bool(m), bool(n)))
    if not (m and n):
        return
    hexes = lambda t: [h.lower() for h in re.findall(r'"(#[0-9A-Fa-f]{6})"', t)]
    a, b = hexes(m.group(1)), hexes(n.group(1))
    check("the Python and R cluster palettes are identical", a == b,
          "first difference at %s" % next(
              (f"index {i}: {x} vs {y}" for i, (x, y) in enumerate(zip(a, b)) if x != y),
              f"lengths {len(a)} vs {len(b)}"))
    check("the R cluster legend is ordered numerically, not as text",
          "factor(meta$cluster, levels = cl_levels)" in r,
          "meta$cluster is not made a factor, so ggplot sorts C1, C10, C2 ...")
    # A bare "(n = 9)" two legend blocks above a list of clusters was read as
    # a cluster count.  Any count in a legend has to say what it counts.
    check("no bare 'n = N' sits near the cluster legend",
          "(n = %d)" not in r,
          "a legend still prints a bare count with no noun")
    # Without explicit breaks ggplot orders a discrete key as text, putting
    # C10 second; reading the key then gives nine labels in sequence.
    check("ring legends take their order from the palette, not from text sort",
          "sc$breaks <- .present" in r and "sc$limits <- .present" in r,
          "add_ring does not set breaks/limits, so C10 sorts after C1")


def check_virulence_merge():
    """virulence.py replaced seven modules.  Two Benjamini-Hochberg
    implementations collided there and both had to survive: one tolerates
    None p-values, the other raises on them and caps at 1.0.  Letting either
    silently replace the other would change every q-value in the virulence
    tables without failing anything."""
    import importlib.util
    path = os.path.join(HERE, "virulence.py")
    check("virulence.py is present", os.path.isfile(path), path)
    if not os.path.isfile(path):
        return
    src = open(path).read()
    tree = ast.parse(src)
    names = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    dupes = sorted({n for n in names if names.count(n) > 1})
    check("no duplicate function definitions in the merged file",
          not dupes, "duplicated: %s" % dupes)

    spec = importlib.util.spec_from_file_location("_vir_selftest", path)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
        loaded, err = True, ""
    except Exception as exc:
        loaded, err = False, repr(exc)
    check("virulence.py imports cleanly", loaded, err)
    if not loaded:
        return

    for sub in ("run", "figures", "objectives", "master", "report", "vfdb"):
        check("sub-command %r dispatches" % sub,
              sub in getattr(mod, "_SUBCOMMANDS", {}),
              "missing from _SUBCOMMANDS")

    # both FDR implementations, and the difference that forced the split
    ps = [0.001, 0.02, 0.04, 0.3, 0.9]
    a = mod.bh_fdr(list(ps))
    b = mod.bh_fdr_no_none(list(ps))
    check("the two FDR functions agree when no p-value is None",
          all(abs(x - y) < 1e-12 for x, y in zip(a, b)), "%s vs %s" % (a, b))
    with_none = [0.01, None, 0.5]
    try:
        got = mod.bh_fdr(list(with_none))
        ok_none = got[1] is None and got[0] is not None
    except Exception as exc:
        ok_none, got = False, repr(exc)
    check("bh_fdr returns None for a None p-value", ok_none, str(got))
    try:
        mod.bh_fdr_no_none(list(with_none))
        raised = False
    except TypeError:
        raised = True
    except Exception:
        raised = False
    check("bh_fdr_no_none still refuses a None p-value, as it always did",
          raised, "it no longer raises, so the two were conflated")

    sh = open(os.path.join(HERE, "06f_virulence.sh")).read()
    for gone in ("virulence_variants.py", "virulence_master.py",
                 "virulence_objectives.py", "virulence_report.py"):
        check("step 6f no longer calls %s" % gone, gone not in sh,
              "a deleted module is still invoked")


# --------------------------------------------------------------------------
def main():
    global VERBOSE
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.
                                 RawDescriptionHelpFormatter)
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="show every check, not only the failures")
    ap.add_argument("--keep", metavar="DIR",
                    help="build the fixtures here and leave them in place")
    a = ap.parse_args()
    VERBOSE = a.verbose

    print("\n🧪 TB-Genomica self-test")
    print("   scripts: %s\n" % HERE)

    check_syntax()
    check_linkage_matches_clusters()
    check_cluster_palettes_match()
    check_virulence_merge()
    root = a.keep or tempfile.mkdtemp(prefix="tbg_selftest_")
    os.makedirs(root, exist_ok=True)
    try:
        fx = build_cohort(root)
        check_sample_flow(fx)
        check_workflow_figure(fx)
        check_kraken(fx)
        check_discover_samples(root)
    finally:
        if not a.keep:
            import shutil
            shutil.rmtree(root, ignore_errors=True)
        else:
            print("\n   fixtures kept in %s" % root)

    n = len(PASSED) + len(FAILED)
    print("\n   %d of %d checks passed" % (len(PASSED), n))
    if FAILED:
        print("   failed:")
        for f in FAILED:
            print("     - %s" % f)
        print()
        return 1
    print("   ✅ all good\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
