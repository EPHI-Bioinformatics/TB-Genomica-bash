#!/usr/bin/env python3
"""
06d_resistance_concordance.py — ONE combined CSV of drug-resistance calls and
mutations from TB-Profiler, Mykrobe and tbtAMR.

Outputs:
  1. resistance_concordance.csv        one row per sample x drug (below)
  2. discordance_by_drug.csv           per-drug % discordance, for plotting

Main file, one row per sample x drug:

  sample, drug, n_tools_reporting,
  tbprofiler_call, mykrobe_call, tbtamr_call,
  agreement, consensus,
  tbprofiler_mutation, mykrobe_mutation, tbtamr_mutation,
  mutation_agreement,
  tbprofiler_raw, mykrobe_raw, tbtamr_raw

Calls are normalised to R / S / U across the three very different formats:
  TB-Profiler  drug column holds the mutation, or '-'   -> R / S
  Mykrobe      R / r / S   (lowercase r = low-confidence, noted in the call)
  tbtAMR       Resistant / Susceptible /
               "Susceptible (not reportable)" / "Low-level resistant"

Mutations are normalised to gene:AApos AA (e.g. rpoB:S450L) so the three
notations can be compared. The original text is kept in the *_raw columns.

Env vars:
  TBPROFILER_CSV, MYKROBE_CSV, TBTAMR_CSV   input files
  OUT_CSV                                   main output (default ./resistance_concordance.csv)
  OUT_SUMMARY                               per-drug summary (default alongside OUT_CSV)
  DRUGS_ALL=1                               include drugs not covered by all three
                                            (default: only drugs all three report)
Standard library only.
"""

import csv
import os
import re
import sys
from collections import OrderedDict

DRUGS = OrderedDict([
    ("rifampicin",   ["rifampicin", "rifampin", "rif", "rmp"]),
    ("isoniazid",    ["isoniazid", "inh"]),
    ("ethambutol",   ["ethambutol", "emb"]),
    ("pyrazinamide", ["pyrazinamide", "pza"]),
    ("streptomycin", ["streptomycin", "stm", "str"]),
    ("moxifloxacin", ["moxifloxacin", "mxf", "moxi"]),
    ("levofloxacin", ["levofloxacin", "lfx", "levo"]),
    ("ofloxacin",    ["ofloxacin", "ofx"]),
    ("ciprofloxacin", ["ciprofloxacin", "cip"]),
    ("bedaquiline",  ["bedaquiline", "bdq"]),
    ("delamanid",    ["delamanid", "dlm"]),
    ("pretomanid",   ["pretomanid", "pmd"]),
    ("linezolid",    ["linezolid", "lzd"]),
    ("clofazimine",  ["clofazimine", "cfz"]),
    ("amikacin",     ["amikacin", "amk"]),
    ("kanamycin",    ["kanamycin", "kan"]),
    ("capreomycin",  ["capreomycin", "cap"]),
    ("ethionamide",  ["ethionamide", "eth", "eto"]),
    ("cycloserine",  ["cycloserine", "dcs", "cs"]),
    ("para-aminosalicylic_acid",
     ["para-aminosalicylic_acid", "para_aminosalicylic_acid",
      "paraaminosalicylicacid", "pas"]),
])

TOOLS = ["tbprofiler", "mykrobe", "tbtamr"]


def norm(t):
    return re.sub(r"[^a-z0-9]", "", str(t).lower())


_LOOKUP = {}
for _c, _s in DRUGS.items():
    for _x in list(_s) + [_c]:
        _LOOKUP[norm(_x)] = _c


def drug_of(col):
    raw = str(col).strip()
    raw = re.split(r"\s*-\s*(interpretation|mechanisms?|confidence)\s*$", raw,
                   flags=re.IGNORECASE)[0]
    raw = re.sub(r"(?i)_(prediction|pred|call|result|mutations?|variants?)$", "", raw)
    return _LOOKUP.get(norm(raw))


def col_kind(col):
    c = str(col).lower()
    if re.search(r"-\s*mechanisms?\s*$", c) or re.search(r"_mutations?$", c) \
       or re.search(r"_variants?$", c):
        return "mut"
    if re.search(r"-\s*confidence\s*$", c):
        return "conf"
    return "call"


def clean_sample(s):
    return re.sub(r"(\.results)+$", "", str(s).strip())


def normalise_call(value, tool):
    """-> R / S / U, with nuance appended: R(low), S(nr), R(low-level)."""
    if value is None:
        return "U"
    v = str(value).strip()
    if v == "":
        return "U"
    low = v.lower()
    if "not reportable" in low:
        return "S(nr)"
    if "low-level resistant" in low or "low level resistant" in low:
        return "R(low-level)"
    if low.startswith("resistant"):
        return "R"
    if low.startswith("susceptible"):
        return "S"
    if v == "R":
        return "R"
    if v == "r":
        return "R(low)"
    if v == "S":
        return "S"
    if low in ("-", "na", "n/a", "none", "wt", "wildtype", "0", "no", "false",
               "no mechanisms identified"):
        return "S"
    if low in ("u", "unknown", "indeterminate", "fail", "failed", "?",
               "uncertain", "uncertain significance", "unclassified",
               "not assessed", "indeterminant", "inconclusive"):
        return "U"
    if low in ("1", "yes", "true"):
        return "R"
    if tool == "tbprofiler":
        # TB-Profiler's per-drug cell carries the mutation text when resistant
        # and is empty or "-" when susceptible, so unrecognised text means R.
        return "R"
    # Mykrobe and tbtAMR state their grade explicitly. An unrecognised grade is
    # NOT evidence of resistance -- never assume R here.
    return "U"


def base_call(c):
    """'R(low)' -> 'R'; 'S(nr)' -> 'S'."""
    return c[0] if c and c[0] in "RSU" else "U"


THREE2ONE = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "gln": "Q",
    "glu": "E", "gly": "G", "his": "H", "ile": "I", "leu": "L", "lys": "K",
    "met": "M", "phe": "F", "pro": "P", "ser": "S", "thr": "T", "trp": "W",
    "tyr": "Y", "val": "V", "ter": "*", "stop": "*",
}


def normalise_mutation(text):
    if not text:
        return ""
    t = str(text).strip()
    if t in ("-", "None", "none", "", "No mechanisms identified"):
        return ""
    out = set()
    for piece in re.split(r"[;,]", t):
        piece = piece.strip()
        if not piece:
            continue
        piece = re.sub(r"\s*\([^)]*\)\s*$", "", piece).strip()
        if not piece or piece.lower() == "no mechanisms identified":
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+?)[_ ]+(?:p\.)?([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*)",
                     piece)
        if m:
            g, a1, p, a2 = m.groups()
            out.add("%s:%s%s%s" % (g, THREE2ONE.get(a1.lower(), a1), p,
                                   THREE2ONE.get(a2.lower(), a2)))
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+?)[_ ]+([A-Z])(\d+)([A-Z*])(?:-|$)", piece)
        if m:
            g, a1, p, a2 = m.groups()
            out.add("%s:%s%s%s" % (g, a1, p, a2))
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+?)[_ ]+(LoF|lof|deletion|del)\b", piece)
        if m:
            out.add("%s:LoF" % m.group(1))
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+?)[_ ]+c\.(-?\d+)", piece)
        if m:
            out.add("%s:c.%s" % (m.group(1), m.group(2)))
            continue
        m = re.match(r"^([A-Za-z0-9_.\-]+?)[_ ]+[A-Z]?(-?\d+)", piece)
        if m:
            out.add("%s:pos%s" % (m.group(1), m.group(2)))
            continue
        out.add(piece[:40])
    return ";".join(sorted(out))


def read_table(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return [], []
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        head = fh.read(16384)
        fh.seek(0)
        delim = "\t" if head.count("\t") > head.count(",") else ","
        rd = csv.DictReader(fh, delimiter=delim)
        return (rd.fieldnames or []), list(rd)


def sample_col(fields):
    for cand in ("sample", "sample_id", "seq_id", "isolate", "id", "strain"):
        for f in fields:
            if norm(f) == norm(cand):
                return f
    return fields[0] if fields else None


META_KEYS = {
    "lineage":    ["main_lineage", "mainlineage", "lineage", "lin"],
    "species":    ["species", "organism"],
    "sublineage": ["sub_lineage", "sublineage", "sub_lin"],
    "drtype":     ["drtype", "dr_type", "resistance_profile", "profile"],
}


def grab_meta(row):
    """Pull lineage / sublineage / drtype out of a row, whatever they are called."""
    # csv.DictReader puts surplus fields under the key None as a LIST, so a
    # row longer than its header makes .strip() raise. Coerce every value.
    def _flat(v):
        if isinstance(v, (list, tuple)):
            return " ".join(str(x) for x in v if x is not None).strip()
        return (v or "").strip() if isinstance(v, str) else ("" if v is None else str(v).strip())
    low = {(k or "").strip().lower(): _flat(v) for k, v in row.items()}
    out = {}
    for want, names in META_KEYS.items():
        val = ""
        for n in names:
            if low.get(n):
                val = low[n]
                break
        out[want] = val
    return out


def main_lineage(text):
    """'lineage4.3.4.2' / 'L4.3' / '4.3.4.2' -> 'L4'. Returns '' when unknown."""
    t = (text or "").strip()
    if not t or t.upper() in ("NA", "N/A", "NONE", "-"):
        return ""
    m = re.search(r"(?:lineage|^L|\bL)\s*\.?\s*(\d+)", t, re.I)
    if m:
        return "L" + m.group(1)
    m = re.match(r"\s*(\d+)", t)
    if m:
        return "L" + m.group(1)
    # Mykrobe sometimes names the group rather than numbering it
    if "beijing" in t.lower():
        return "L2"
    return ""


def load_tool(path, tool):
    fields, rows = read_table(path)
    d = {"call": {}, "mut": {}, "raw": {}, "samples": set(), "drugs": set(), "meta": {}}
    if not fields:
        print("  [%-10s] NO DATA (%s)" % (tool, path or "<unset>"), file=sys.stderr)
        return d
    scol = sample_col(fields)
    call_cols, mut_cols = {}, {}
    for f in fields:
        if f == scol:
            continue
        dr = drug_of(f)
        if not dr:
            continue
        k = col_kind(f)
        if k == "call":
            call_cols.setdefault(dr, f)
        elif k == "mut":
            mut_cols.setdefault(dr, f)
    for r in rows:
        s = clean_sample(r.get(scol, ""))
        if not s:
            continue
        d["samples"].add(s)
        d["meta"][s] = grab_meta(r)
        for dr in set(list(call_cols) + list(mut_cols)):
            rc = r.get(call_cols.get(dr, ""), "") if dr in call_cols else ""
            rm = r.get(mut_cols.get(dr, ""), "") if dr in mut_cols else ""
            if dr not in call_cols and rm:
                rc = rm
            d["call"][(s, dr)] = normalise_call(rc, tool)
            d["mut"][(s, dr)] = normalise_mutation(rm or rc)
            d["raw"][(s, dr)] = (rm or rc or "").strip()
            d["drugs"].add(dr)
    print("  [%-10s] %d samples, %d drugs" % (tool, len(d["samples"]), len(d["drugs"])))
    return d


CALLISH = {"r", "s", "u", "na", "-", "", "resistant", "susceptible", "uncertain",
           "not reportable", "low-level", "r(low)", "s(nr)", "r(low-level)"}


def looks_like_call(text):
    """True when a 'mutation' string is really just a susceptibility call.
    Some tools have no mutation column, so the loader falls back to the call."""
    return (text or "").strip().lower() in CALLISH


def is_resistant(call):
    """True when the call is in the resistant family (R, R(low), low-level)."""
    return base_call(call) == "R"


def dr_mutation(call, mut):
    """Keep a mutation only when that caller used it to call resistance.

    tbtAMR in particular reports variants it graded Uncertain or Not reportable;
    those are not resistance-associated and must not reach the summary.
    Set DR_MUTATIONS_ONLY=0 to keep every reported variant instead.
    """
    if not mut or mut == "NA" or looks_like_call(mut):
        return ""
    if os.environ.get("DR_MUTATIONS_ONLY", "1") != "1":
        return mut
    return mut if is_resistant(call) else ""

def write_master(path, active, T, samples, drugs):
    """One row per sample: lineage from each tool, then every drug x every tool.
    NA means the tool does not test that drug at all."""
    hdr = ["sample"]
    for t in active:
        hdr += ["%s_lineage" % t]
    hdr += ["lineage_agreement", "tbprofiler_sublineage", "tbprofiler_drtype"]
    for dr in drugs:
        for t in active:
            hdr.append("%s_%s" % (dr, t))
        hdr += ["%s_consensus" % dr, "%s_agreement" % dr, "%s_mutations" % dr]

    n_lin_disc = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        for s in samples:
            meta = {t: T[t]["meta"].get(s, {}) for t in active}
            lin_txt = {t: (meta[t].get("lineage") or "") for t in active}
            mains = {t: main_lineage(lin_txt[t]) for t in active}
            seen = sorted({m for m in mains.values() if m})
            if len(seen) > 1:
                lin_agree = "DISCORDANT(%s)" % "/".join(seen)
                n_lin_disc += 1
            elif len(seen) == 1:
                reported = [t for t in active if mains[t]]
                lin_agree = "AGREE" if len(reported) == len(active) else "AGREE_WHERE_REPORTED"
            else:
                lin_agree = "NO_LINEAGE"

            row = [s] + [lin_txt[t] or "NA" for t in active] + [
                lin_agree,
                meta.get("tbprofiler", {}).get("sublineage", "") or "NA",
                meta.get("tbprofiler", {}).get("drtype", "") or "NA",
            ]
            for dr in drugs:
                calls, muts = [], []
                for t in active:
                    if dr not in T[t]["drugs"]:
                        calls.append("NA"); muts.append("NA")
                    else:
                        calls.append(T[t]["call"].get((s, dr), "") or "-")
                        c = T[t]["call"].get((s, dr), "") or "-"
                        muts.append(dr_mutation(c, T[t]["mut"].get((s, dr), "") or ""))
                bases = [base_call(c) for c in calls if c not in ("NA", "-")]
                real = [b for b in bases if b in "RS"]
                nR, nS = real.count("R"), real.count("S")
                if nR and nS:
                    agree = "DISCORDANT"
                elif not real:
                    agree = "NO_CALL"
                elif len([c for c in calls if c != "NA"]) == 1:
                    agree = "SINGLE_TOOL"
                elif len(real) == len([c for c in calls if c != "NA"]):
                    agree = "FULL_AGREE"
                else:
                    agree = "PARTIAL"
                cons = "R" if nR > nS else ("S" if nS > nR else ("TIE" if real else ""))
                uniq = sorted({m for m in muts if m and m != "NA"})
                row += calls + [cons, agree, "; ".join(uniq)]
            w.writerow(row)
    return n_lin_disc


def write_multiqc(path, active, T, samples, drugs):
    """MultiQC custom content: one row per sample, the headline comparison.
    MultiQC picks up any *_mqc.csv with this YAML comment header."""
    first_line = [
        "# id: 'tb_tool_comparison'",
        "# section_name: 'Resistance & lineage: tool comparison'",
        "# description: 'TB-Profiler vs Mykrobe vs tbtAMR. NA = the tool does not test that drug.'",
        "# plot_type: 'table'",
        "# pconfig:",
        "#     id: 'tb_tool_comparison_table'",
        "#     namespace: 'TB-Genomica'",
    ]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        for l in first_line:
            fh.write(l + "\n")
        w = csv.writer(fh)
        hdr = ["Sample"] + ["%s lineage" % t for t in active] + [
            "Lineage agreement", "DR type", "Drugs discordant", "Discordant drugs"]
        w.writerow(hdr)
        for s in samples:
            meta = {t: T[t]["meta"].get(s, {}) for t in active}
            lin_txt = [meta[t].get("lineage") or "NA" for t in active]
            mains = {t: main_lineage(meta[t].get("lineage") or "") for t in active}
            seen = sorted({m for m in mains.values() if m})
            lin_agree = ("DISCORDANT" if len(seen) > 1
                         else ("AGREE" if seen else "NO_LINEAGE"))
            disc = []
            for dr in drugs:
                calls = [T[t]["call"].get((s, dr), "") for t in active
                         if dr in T[t]["drugs"]]
                bases = [base_call(c) for c in calls]
                real = [b for b in bases if b in "RS"]
                if real.count("R") and real.count("S"):
                    disc.append(dr)
            w.writerow([s] + lin_txt + [
                lin_agree,
                meta.get("tbprofiler", {}).get("drtype", "") or "NA",
                len(disc),
                "; ".join(disc) if disc else "none",
            ])


def write_hits(path, active, T, samples, drugs):
    """Only sample x drug combinations where at least one caller called
    resistance, with the mutation behind it. The short list for reporting."""
    n = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "drug", "callers_calling_R", "callers_testing",
                    "agreement"]
                   + ["%s_call" % t for t in active]
                   + ["%s_mutation" % t for t in active])
        for s in samples:
            for dr in drugs:
                testing = [t for t in active if dr in T[t]["drugs"]]
                calls = {t: T[t]["call"].get((s, dr), "") for t in testing}
                rs = [t for t in testing if is_resistant(calls[t])]
                if not rs:
                    continue
                bases = [base_call(calls[t]) for t in testing]
                real = [b for b in bases if b in "RS"]
                agree = ("DISCORDANT" if real.count("R") and real.count("S")
                         else ("SINGLE_TOOL" if len(testing) == 1 else "AGREE"))
                row = [s, dr, len(rs), len(testing), agree]
                for t in active:
                    row.append(calls.get(t, "NA") if t in testing else "NA")
                for t in active:
                    row.append(dr_mutation(calls.get(t, ""),
                                           T[t]["mut"].get((s, dr), ""))
                               if t in testing else "NA")
                w.writerow(row)
                n += 1
    return n

def print_tally(active, T, samples, drugs):
    """Compact end-of-step tally, for eyeballing in the terminal."""
    print("\nLineage calls per tool:")
    for t in active:
        counts = {}
        for s in samples:
            m = main_lineage(T[t]["meta"].get(s, {}).get("lineage", "")) or "-"
            counts[m] = counts.get(m, 0) + 1
        if list(counts) == ["-"]:
            print("  %-11s no lineage reported" % t)
        else:
            print("  %-11s %s" % (t, "  ".join(
                "%s:%d" % (k, v) for k, v in sorted(counts.items()))))
    print("\nResistant calls per drug (count of samples called R by any tool):")
    rows = []
    for dr in drugs:
        n = 0
        for s in samples:
            if any(base_call(T[t]["call"].get((s, dr), "")) == "R"
                   for t in active if dr in T[t]["drugs"]):
                n += 1
        cover = [t for t in active if dr in T[t]["drugs"]]
        if n or len(cover) < len(active):
            rows.append((dr, n, len(cover)))
    for dr, n, c in sorted(rows, key=lambda x: -x[1]):
        print("  %-26s %3d sample(s)   [tested by %d of %d tools]"
              % (dr, n, c, len(active)))

def main():
    out_csv = os.environ.get("OUT_CSV", "resistance_concordance.csv")
    drugs_all = (os.environ.get("DRUGS_ALL") or "1") == "1"   # default: all drugs, NA where a tool does not test one

    print("Reading:")
    T = {
        "tbprofiler": load_tool(os.environ.get("TBPROFILER_CSV", ""), "tbprofiler"),
        "mykrobe": load_tool(os.environ.get("MYKROBE_CSV", ""), "mykrobe"),
        "tbtamr": load_tool(os.environ.get("TBTAMR_CSV", ""), "tbtamr"),
    }
    active = [t for t in TOOLS if T[t]["samples"]]
    if len(active) < 2:
        print("ERROR: need at least two tools with data.", file=sys.stderr)
        return 1

    samples = sorted(set().union(*[T[t]["samples"] for t in active]))
    if drugs_all:
        drugs = [d for d in DRUGS if any(d in T[t]["drugs"] for t in active)]
    else:
        drugs = [d for d in DRUGS if all(d in T[t]["drugs"] for t in active)]
    if not drugs:
        print("ERROR: no drugs in common. Set DRUGS_ALL=1 to include partial coverage.",
              file=sys.stderr)
        return 1

    print("\n%d samples x %d drugs (%s)" %
          (len(samples), len(drugs),
           "all reported drugs" if drugs_all else "drugs reported by all tools"))

    hdr = (["sample", "drug", "n_tools_reporting"]
           + ["%s_call" % t for t in active]
           + ["agreement", "consensus"]
           + ["%s_mutation" % t for t in active]
           + ["mutation_agreement"]
           + ["%s_raw" % t for t in active])

    n_rows = n_disc = n_mut_diff = 0
    stats = {}   # drug -> counters
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)) or ".", exist_ok=True)
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        for s in samples:
            for dr in drugs:
                # "NA"  = this tool does not test this drug
                # ""     = tool tests it but made no call for this sample
                calls, muts, raws = [], [], []
                for t in active:
                    if dr not in T[t]["drugs"]:
                        calls.append("NA"); muts.append("NA"); raws.append("NA")
                    else:
                        _c = T[t]["call"].get((s, dr), "")
                        calls.append(_c)
                        muts.append(dr_mutation(_c, T[t]["mut"].get((s, dr), "")))
                        raws.append(T[t]["raw"].get((s, dr), ""))
                bases = [base_call(c) if c != "NA" else "NA" for c in calls]
                real = [b for b in bases if b in "RS"]
                nR, nS = real.count("R"), real.count("S")
                if nR and nS:
                    agreement = "DISCORDANT"; n_disc += 1
                elif len(real) == len([c for c in calls if c != "NA"]) and real:
                    agreement = "FULL_AGREE"
                else:
                    agreement = "PARTIAL"
                consensus = "R" if nR > nS else ("S" if nS > nR else "TIE")

                found = [m for m in muts if m and m != "NA"]
                if not found:
                    mut_agree = "NO_MUTATIONS"
                elif len(set(found)) == 1 and len(found) == len(active):
                    mut_agree = "IDENTICAL"
                elif len(set(found)) == 1:
                    mut_agree = "IDENTICAL_WHERE_REPORTED"
                else:
                    mut_agree = "DIFFERENT"; n_mut_diff += 1

                if not real:
                    agreement = "NO_CALL"; consensus = ""
                    w.writerow([s, dr, 0] + calls + [agreement, consensus]
                               + muts + [mut_agree] + raws)
                    n_rows += 1
                    continue

                st = stats.setdefault(dr, {
                    "total": 0, "full": 0, "partial": 0, "disc": 0,
                    "R_consensus": 0, "mut_diff": 0,
                    "reason_not_reportable": 0, "reason_detection": 0,
                    "reason_conflict": 0})
                st["total"] += 1
                if agreement == "DISCORDANT":
                    st["disc"] += 1
                    # why do they disagree?
                    if any(c.startswith("S(nr)") for c in calls):
                        st["reason_not_reportable"] += 1
                    elif any(m == "" for m in muts):
                        st["reason_detection"] += 1
                    else:
                        st["reason_conflict"] += 1
                elif agreement == "FULL_AGREE":
                    st["full"] += 1
                else:
                    st["partial"] += 1
                if consensus == "R":
                    st["R_consensus"] += 1
                if mut_agree == "DIFFERENT":
                    st["mut_diff"] += 1

                w.writerow([s, dr, len(real)] + calls + [agreement, consensus]
                           + muts + [mut_agree] + raws)
                n_rows += 1

    # ---- per-drug summary (sorted by % discordant, for easy plotting) ----
    out_sum = os.environ.get("OUT_SUMMARY", "")
    if not out_sum:
        base = os.path.dirname(os.path.abspath(out_csv))
        out_sum = os.path.join(base, "discordance_by_drug.csv")
    with open(out_sum, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["drug", "n_comparisons", "n_full_agree", "n_partial",
                    "n_discordant", "pct_discordant", "pct_agreement",
                    "n_resistant_consensus", "pct_resistant",
                    "n_mutations_differ", "pct_mutations_differ",
                    "disc_tbtamr_not_reportable", "disc_detection_difference",
                    "disc_true_conflict"])
        ordered = sorted(stats.items(),
                         key=lambda kv: (-(100.0 * kv[1]["disc"] / kv[1]["total"]
                                           if kv[1]["total"] else 0), kv[0]))
        for dr, st in ordered:
            tot = st["total"] or 1
            w.writerow([
                dr, st["total"], st["full"], st["partial"], st["disc"],
                "%.1f" % (100.0 * st["disc"] / tot),
                "%.1f" % (100.0 * (tot - st["disc"]) / tot),
                st["R_consensus"], "%.1f" % (100.0 * st["R_consensus"] / tot),
                st["mut_diff"], "%.1f" % (100.0 * st["mut_diff"] / tot),
                st["reason_not_reportable"], st["reason_detection"],
                st["reason_conflict"],
            ])

    print("\nWrote %s" % os.path.abspath(out_csv))
    print("  rows                  : %d" % n_rows)
    print("  discordant calls      : %d (%.1f%%)"
          % (n_disc, 100.0 * n_disc / n_rows if n_rows else 0))
    print("  differing mutations   : %d (%.1f%%)"
          % (n_mut_diff, 100.0 * n_mut_diff / n_rows if n_rows else 0))
    print("Wrote %s" % os.path.abspath(out_sum))
    top = sorted(stats.items(),
                 key=lambda kv: -(100.0 * kv[1]["disc"] / kv[1]["total"]
                                  if kv[1]["total"] else 0))[:5]
    if top:
        print("\n  most discordant drugs:")
        for dr, st in top:
            if not st["disc"]:
                continue
            print("    %-22s %5.1f%%  (%d/%d)"
                  % (dr, 100.0 * st["disc"] / st["total"], st["disc"], st["total"]))
    master = os.path.join(os.path.dirname(os.path.abspath(out_csv)),
                          "tool_comparison_master.csv")
    n_lin_disc = write_master(master, active, T, samples, drugs)
    print("Wrote %s" % master)
    print("  one row per sample: lineage per tool, then every drug x every tool")
    print("  lineage disagreements : %d of %d sample(s)" % (n_lin_disc, len(samples)))

    mqc_dir = os.environ.get("MQC_DIR", "")
    if mqc_dir:
        os.makedirs(mqc_dir, exist_ok=True)
        mqc = os.path.join(mqc_dir, "tb_tool_comparison_mqc.csv")
        write_multiqc(mqc, active, T, samples, drugs)
        print("Wrote %s  (MultiQC custom content)" % mqc)

    hits = os.path.join(os.path.dirname(os.path.abspath(out_csv)),
                        "resistance_hits_only.csv")
    n_hits = write_hits(hits, active, T, samples, drugs)
    print("Wrote %s" % hits)
    print("  %d sample x drug combination(s) with a resistance call" % n_hits)
    if os.environ.get("DR_MUTATIONS_ONLY", "1") == "1":
        print("  mutations shown are resistance-associated only "
              "(DR_MUTATIONS_ONLY=0 to keep every reported variant)")

    print_tally(active, T, samples, drugs)

    print("\nCall codes: R, S, U | R(low)=Mykrobe minor call, "
          "S(nr)=tbtAMR not reportable, R(low-level)=tbtAMR low-level")
    print("Discordance reasons in the summary file:")
    print("  tbtamr_not_reportable = tbtAMR graded the variant Uncertain and declined to call")
    print("  detection_difference  = one tool reported no mutation while others did")
    print("  true_conflict         = all reported mutations but calls still differ")
    return 0


if __name__ == "__main__":
    sys.exit(main())
