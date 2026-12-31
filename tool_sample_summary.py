#!/usr/bin/env python3
"""one-line per-sample summary for Mykrobe / tbtAMR, for the terminal."""
import csv, json, glob, os, sys

RES_WORDS = ("r", "resistant", "r(low)", "low-level", "r(low-level)")

def mykrobe(path, sample):
    with open(path) as f:
        js = json.load(f)
    d = js.get(sample) or (list(js.values())[0] if js else {})
    lin = d.get("phylogenetics", {}).get("lineage", {}).get("lineage", [])
    lin = ", ".join(lin) if lin else "NA"
    res = [drug for drug, info in (d.get("susceptibility") or {}).items()
           if str(info.get("predict", "")).strip().lower() in ("r", "r(low)")]
    return lin, res, len(d.get("susceptibility") or {})

def tbtamr(path, sample):
    rows = list(csv.DictReader(open(path, newline="")))
    if not rows:
        return "NA", [], 0
    r = rows[0]
    low = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items()}
    lin = low.get("lineage") or low.get("main_lineage") or low.get("species") or "NA"
    skip = {"seq_id", "sample", "id", "species", "lineage", "main_lineage",
            "sub_lineage", "organism", "db_version", "software_version"}
    drugs, res = 0, []
    for k, v in low.items():
        if k in skip or not k or k.endswith(("_mutations", "_mutation", "_variants")):
            continue
        vl = v.lower()
        if vl in ("resistant", "susceptible", "uncertain", "not reportable",
                  "r", "s", "u", "low-level"):
            drugs += 1
            if vl in RES_WORDS:
                res.append(k)
    return lin, res, drugs

if __name__ == "__main__":
    tool, path, sample = sys.argv[1], sys.argv[2], sys.argv[3]
    try:
        lin, res, n = (mykrobe if tool == "mykrobe" else tbtamr)(path, sample)
    except Exception as e:
        print("summary unavailable (%s)" % e.__class__.__name__)
        sys.exit(0)
    profile = ", ".join(sorted(res)) if res else "no resistance called"
    print("lineage %s | %d drug(s) tested | %s" % (lin, n, profile))
