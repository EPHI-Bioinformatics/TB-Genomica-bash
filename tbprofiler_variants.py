#!/usr/bin/env python3
"""Per-variant detail from the TB-Profiler JSONs, as one flat table.

The sample report could show a protein substitution but not the nucleotide
behind it, because the concordance table carries only each caller's
normalised string and an amino-acid change does not determine a nucleotide.
TB-Profiler already records both, along with the WHO confidence grading, in
its per-sample JSON; nothing downstream was reading them.

Field names follow the same defensive chains as detect_mixed_infection.py,
which was written against this pipeline's own TB-Profiler output.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys

THREE2ONE = {
    "ala": "A", "arg": "R", "asn": "N", "asp": "D", "cys": "C", "glu": "E",
    "gln": "Q", "gly": "G", "his": "H", "ile": "I", "leu": "L", "lys": "K",
    "met": "M", "phe": "F", "pro": "P", "ser": "S", "thr": "T", "trp": "W",
    "tyr": "Y", "val": "V", "ter": "*", "stop": "*",
}


def one_letter(change):
    """p.Ser315Thr -> S315T, so this joins to the concordance table's form.

    Anything that is not a plain three-letter substitution is returned
    unchanged: inventing a short form for an indel or a frameshift would
    create a key that matches the wrong row.
    """
    c = (change or "").strip()
    c = c[2:] if c[:2].lower() == "p." else c
    m = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*)", c)
    if not m:
        return change or ""
    a = THREE2ONE.get(m.group(1).lower())
    b = "*" if m.group(3) == "*" else THREE2ONE.get(m.group(3).lower())
    return "%s%s%s" % (a, m.group(2), b) if a and b else (change or "")


def drug_names(v):
    d = v.get("drugs") or v.get("gene_associated_drugs") or []
    if isinstance(d, str):
        return d
    names = []
    for x in d if isinstance(d, list) else []:
        if isinstance(x, dict):
            n = x.get("drug") or x.get("name") or ""
        else:
            n = str(x)
        if n:
            names.append(str(n))
    return "; ".join(sorted(set(names)))


# Worst first: a variant graded differently for different drugs is
# summarised by its most serious grading, never its mildest.
_CONF_RANK = ("assoc w r", "assoc w r - interim", "uncertain significance",
              "not assoc w r - interim", "not assoc w r")


def _conf_rank(c):
    c = (c or "").strip().lower()
    for i, k in enumerate(_CONF_RANK):
        if c == k:
            return i
    return len(_CONF_RANK) + 1 if c else len(_CONF_RANK) + 2


def confidence_pairs(v):
    """Every (drug, grading) TB-Profiler recorded for one variant.

    The real schema puts these in `annotation`, a list of who_confidence
    entries, one per drug -- not on the variant and not under `drugs`.
    A grading of "Uncertain significance" whose comment says the variant
    was not found in the catalogue is reported as exactly that, because
    "uncertain" would imply the catalogue weighed it and did not.
    """
    pairs = []
    sources = [v.get("annotation") or []]
    for c in (v.get("consequences") or []):
        if isinstance(c, dict):
            sources.append(c.get("annotation") or [])
    for ann in sources:
        for a in ann if isinstance(ann, list) else []:
            if not isinstance(a, dict):
                continue
            if a.get("type") and a.get("type") != "who_confidence":
                continue
            conf = (a.get("confidence") or a.get("grade") or "").strip()
            if not conf:
                continue
            if "not found in who catalogue" in (a.get("comment") or "").lower():
                conf = "not in WHO catalogue"
            drug = (a.get("drug") or "").strip()
            if (drug, conf) not in pairs:
                pairs.append((drug, conf))
    if not pairs:      # older or differently shaped builds
        c = v.get("confidence") or v.get("grade") or ""
        if c:
            pairs.append(("", str(c)))
        for x in (v.get("drugs") or []):
            if isinstance(x, dict):
                c = x.get("confidence") or x.get("grade") or ""
                if c and (x.get("drug", ""), str(c)) not in pairs:
                    pairs.append((x.get("drug") or "", str(c)))
    return pairs


def confidence_of(v):
    """The most serious WHO grading recorded for this variant."""
    pairs = confidence_pairs(v)
    if not pairs:
        return ""
    return sorted({c for _, c in pairs}, key=_conf_rank)[0]


def confidence_detail(v):
    """Each distinct grading with the drugs it was given for."""
    pairs = confidence_pairs(v)
    if not pairs:
        return ""
    by = {}
    for drug, conf in pairs:
        by.setdefault(conf, [])
        if drug and drug not in by[conf]:
            by[conf].append(drug)
    if len(by) == 1 and not any(by.values()):
        return list(by)[0]
    return "; ".join(
        "%s (%s)" % (c, ", ".join(sorted(by[c]))) if by[c] else c
        for c in sorted(by, key=_conf_rank))


def rows_for(path, sample):
    try:
        with open(path) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return []
    # some builds nest everything under the sample name
    if isinstance(data, dict) and sample in data and \
            isinstance(data[sample], dict):
        data = data[sample]
    out = []
    for key, kind in (("dr_variants", "resistance"),
                      ("other_variants", "other"),
                      ("qc_fail_variants", "qc_fail")):
        for v in (data.get(key) or []):
            if not isinstance(v, dict):
                continue
            gene = (v.get("gene") or v.get("gene_name")
                    or v.get("locus_tag") or "")
            change = v.get("change") or ""
            gpos = (v.get("genome_pos") or v.get("pos")
                    or v.get("position") or "")
            # One genomic site can sit in two genes' coordinate systems, and
            # the callers do not agree on which to name: the inhA promoter
            # variant is inhA c.-777C>T to TB-Profiler and fabG1 pos-15 to
            # Mykrobe, both at 1673425.  TB-Profiler records every such
            # reading under "consequences", so each becomes a row of its
            # own carrying the same genomic position.  Without them a
            # caller's name for the variant finds nothing.
            for c in (v.get("consequences") or []):
                if not isinstance(c, dict):
                    continue
                cg = (c.get("gene_name") or c.get("gene_id") or "")
                cn = (c.get("nucleotide_change") or "")
                cp = (c.get("protein_change") or "")
                if not cg or (cg == gene and cn == v.get("nucleotide_change")):
                    continue        # the primary reading, already emitted
                cc = cp or cn
                out.append({
                    "Sample": sample,
                    "Gene": cg,
                    "Locus_tag": c.get("gene_id") or "",
                    "Variant_class": kind + "_consequence",
                    "Change": cc,
                    "Change_short": one_letter(cc),
                    "Nucleotide_change": cn,
                    "Genome_position": gpos,
                    "Type": c.get("type") or "",
                    "Frequency": v.get("freq", v.get("frequency",
                                                     v.get("af", ""))),
                    "Drugs": drug_names(v),
                    "WHO_confidence": confidence_of(c) or confidence_of(v),
                    "WHO_confidence_drugs": (confidence_detail(c)
                                             or confidence_detail(v)),
                })
            out.append({
                "Sample": sample,
                "Gene": gene,
                "Locus_tag": v.get("locus_tag") or v.get("gene_id") or "",
                "Variant_class": kind,
                "Change": change,
                "Change_short": one_letter(change),
                "Nucleotide_change": (v.get("nucleotide_change")
                                      or v.get("nucleotide") or ""),
                "Genome_position": gpos,
                "Type": v.get("type") or v.get("consequence") or "",
                "Frequency": v.get("freq", v.get("frequency",
                                                 v.get("af", ""))),
                "Drugs": drug_names(v),
                "WHO_confidence": confidence_of(v),
                "WHO_confidence_drugs": confidence_detail(v),
            })
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json-dir", required=True,
                    help="directory holding SAMPLE.results.json")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default="",
                    help="optional list file, one sample per line")
    a = ap.parse_args()

    keep = set()
    if a.samples and os.path.exists(a.samples):
        with open(a.samples) as fh:
            keep = {l.split()[0] for l in fh if l.strip()}

    rows = []
    files = sorted(glob.glob(os.path.join(a.json_dir, "*.results.json"))
                   or glob.glob(os.path.join(a.json_dir, "*.json")))
    for p in files:
        sample = re.sub(r"\.results$", "",
                        os.path.splitext(os.path.basename(p))[0])
        if keep and sample not in keep:
            continue
        rows.extend(rows_for(p, sample))

    cols = ["Sample", "Gene", "Locus_tag", "Variant_class", "Change",
            "Change_short", "Nucleotide_change", "Genome_position", "Type",
            "Frequency", "Drugs", "WHO_confidence",
            "WHO_confidence_drugs"]
    os.makedirs(os.path.dirname(os.path.abspath(a.out)) or ".", exist_ok=True)
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    n_nt = sum(1 for r in rows if r["Nucleotide_change"])
    n_conf = sum(1 for r in rows if r["WHO_confidence"])
    print("   \u2705 %s  (%d variant(s) from %d sample(s))"
          % (a.out, len(rows), len({r["Sample"] for r in rows})))
    print("      %d carry a nucleotide change, %d a WHO confidence grade"
          % (n_nt, n_conf))
    if rows and not n_nt:
        print("      \u26a0 no nucleotide_change field in these JSONs; the "
              "report will leave that column empty rather than guess")
    return 0


if __name__ == "__main__":
    sys.exit(main())
