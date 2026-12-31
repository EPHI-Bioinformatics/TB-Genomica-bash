#!/usr/bin/env python3
# =========================================================================
# detect_mixed_infection.py — flag samples that look like two strains
#
# M. tuberculosis is haploid and clonal, so a pure sample should have very
# few sites where reads carry both alleles. Two signals are combined:
#
#   1. heterozygous-site fraction from the Snippy VCFs, counted outside the
#      masked repetitive regions (where mapping artefacts pile up)
#   2. TB-Profiler lineage calls: more than one lineage at a real fraction
#
# Kraken2 cannot see this: two MTBC strains are still 100% MTBC.
#
# Standard library only; the figure is drawn if matplotlib is importable.
# =========================================================================
import argparse
import bisect
import csv
import datetime
import glob
import gzip
import json
import os
import statistics
import sys


# ------------------------------------------------------------------ mask ---
def load_mask(path):
    """BED -> {chrom: (sorted starts, ends)} for fast membership tests."""
    if not path or not os.path.isfile(path):
        return {}
    by_chrom = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                by_chrom.setdefault(f[0], []).append((int(f[1]), int(f[2])))
            except ValueError:
                continue
    out = {}
    for chrom, ivs in by_chrom.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[chrom] = ([m[0] for m in merged], [m[1] for m in merged])
    return out


def in_mask(mask, chrom, pos1):
    """pos1 is 1-based; BED is 0-based half-open."""
    entry = mask.get(chrom)
    if not entry:
        return False
    starts, ends = entry
    i = bisect.bisect_right(starts, pos1 - 1) - 1
    return i >= 0 and pos1 - 1 < ends[i]


# ------------------------------------------------------------------- vcf ---
def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def _first_int(value):
    """freebayes AO can be comma-separated for multi-allelic sites."""
    try:
        return max(int(v) for v in str(value).split(",") if v not in ("", "."))
    except ValueError:
        return None


def _hist20(afs):
    """Counts of allele fractions in twenty bins from 0 to 1."""
    bins = [0] * 20
    for a in afs:
        i = int(a * 20)
        bins[19 if i >= 20 else (0 if i < 0 else i)] += 1
    return bins


def het_pattern(m):
    """What the heterozygous fractions look like, in two or three words.

    This is a description of the data, not a verdict: a sample can be
    flagged on its het count and still show a noise-shaped pattern, and
    that combination is the one worth a human's eye.
    """
    n = m["het_sites"]
    if n < 10:
        return "too few het sites"
    bal, iqr, med = m["het_af_balanced"], m["het_af_iqr"], m["het_af_median"]
    if bal >= 0.5 and iqr <= 0.25:
        return "mixture-like (tight, balanced)"
    if bal >= 0.5:
        return "mixture-like (broad)"
    if med >= 0.75:
        # The fractions sit just under the upper cutoff, so a minority
        # population carries the other allele at roughly 1 - median. That
        # is a real second population, skewed rather than balanced, and
        # calling it "unclear" buried it. Whether it is a minor strain or
        # contamination from another sample is for the lineage call and
        # the species screen to settle, so this says only what was seen.
        return "minor population (~%d%% second allele)" % round((1 - med) * 100)
    if med <= 0.2:
        return "noise-like (at the low cutoff)"
    return "unclear"


def _pct(sorted_vals, q):
    """The q-th percentile of an already sorted list, linear interpolation.

    statistics.quantiles needs at least two points and raises below that,
    which a sample with one heterozygous site would hit.
    """
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    k = (len(sorted_vals) - 1) * (q / 100.0)
    lo = int(k)
    hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def vcf_metrics(path, mask, min_dp, het_lo, het_hi, dr_genes=None,
                min_alt_reads=0):
    """Count SNV sites and how many carry both alleles."""
    total = masked_out = low_dp = het = no_depth = 0
    afs = []
    depths = []
    het_records = []
    dr_het_records = []

    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, ref, alt, info = f[0], f[1], f[3], f[4], f[7]
            try:
                pos = int(pos)
            except ValueError:
                continue
            # SNVs only: indel allele fractions are far noisier
            if len(ref) != 1 or any(len(a) != 1 for a in alt.split(",")):
                continue
            # Step 7 merges the resistance genes INTO the tree mask, so a
            # masked site may still be a resistance gene. Those are exactly
            # where heteroresistance lives: measure them separately rather
            # than discarding them with the repetitive regions.
            is_masked = in_mask(mask, chrom, pos)
            in_dr = bool(dr_genes) and bool(gene_at(dr_genes, chrom, pos))
            if is_masked and not in_dr:
                masked_out += 1
                continue

            dp = ao = ro = None
            # FORMAT/sample first, then INFO
            if len(f) >= 10:
                keys = f[8].split(":")
                vals = f[9].split(":")
                kv = dict(zip(keys, vals))
                dp = _first_int(kv.get("DP")) if "DP" in kv else None
                ao = _first_int(kv.get("AO")) if "AO" in kv else None
                ro = _first_int(kv.get("RO")) if "RO" in kv else None
            if dp is None or ao is None:
                ikv = {}
                for item in info.split(";"):
                    if "=" in item:
                        k, v = item.split("=", 1)
                        ikv[k] = v
                dp = dp if dp is not None else _first_int(ikv.get("DP"))
                ao = ao if ao is not None else _first_int(ikv.get("AO"))
                ro = ro if ro is not None else _first_int(ikv.get("RO"))

            if ao is None:
                no_depth += 1
                continue
            denom = dp if dp else ((ao + ro) if ro is not None else None)
            if not denom:
                no_depth += 1
                continue
            depths.append(denom)
            if denom < min_dp:
                low_dp += 1
                continue

            af = ao / denom
            if af <= 0 or af > 1:
                continue
            is_het = (het_lo <= af <= het_hi) and ao >= min_alt_reads

            if is_masked:
                # Inside the mask: only of interest as heteroresistance.
                masked_out += 1
                if in_dr and is_het:
                    dr_het_records.append(
                        (chrom, pos, ref, alt, round(af, 3), denom))
                continue

            total += 1
            afs.append(af)
            if is_het:
                het += 1
                het_records.append((chrom, pos, ref, alt, round(af, 3), denom))
                if in_dr:
                    dr_het_records.append(
                        (chrom, pos, ref, alt, round(af, 3), denom))

    # The count of heterozygous sites cannot by itself tell a genuine
    # mixture from mapping noise, and the two call for opposite actions.
    # Their allele fractions differ in shape:
    #   two strains at ratio p -> het AFs cluster at p (and 1-p), so the
    #     spread is tight and the fractions sit away from the cutoffs
    #   noise or stray mismapped reads -> AFs pile up just above the low
    #     cutoff, broad and with no mode
    # So the fractions of the het sites are summarised, not those of every
    # site: the median over all sites is ~1.0 for any clonal sample and
    # says nothing.
    het_afs = sorted(r[4] for r in het_records)
    balanced = sum(1 for a in het_afs if 0.25 <= a <= 0.75)
    return {
        "sites_used": total,
        "sites_masked_out": masked_out,
        "sites_low_depth": low_dp,
        "sites_no_depth": no_depth,
        "het_sites": het,
        "het_fraction": (het / total) if total else 0.0,
        "median_depth": statistics.median(depths) if depths else 0,
        "median_af": statistics.median(afs) if afs else 0.0,
        "het_af_median": statistics.median(het_afs) if het_afs else 0.0,
        "het_af_iqr": (_pct(het_afs, 75) - _pct(het_afs, 25)) if het_afs else 0.0,
        "het_af_balanced": (balanced / len(het_afs)) if het_afs else 0.0,
        "het_afs": het_afs,
        # 20 bins is enough to show whether the fractions have a mode and
        # where it sits, and keeps the interactive page small: 107 samples
        # cost 2140 integers rather than every record.
        "het_af_hist": _hist20(het_afs),
        "het_records": het_records,
        "dr_het_records": dr_het_records,
    }


# ------------------------------------------------------------ tbprofiler ---
def _support_stats(entry):
    """How well one lineage level is evidenced.

    TB-Profiler calls a lineage from barcode SNPs and records each one it
    checked, with how many reads carried the marker allele. That list is
    the evidence for the call and the pipeline was throwing it away, so a
    sub-lineage resting on two markers read exactly like one resting on
    twenty.
    """
    sup = entry.get("support")
    pcts, depths = [], []
    if isinstance(sup, list):
        for x in sup:
            if not isinstance(x, dict):
                continue
            p = x.get("target_allele_percent")
            aac = x.get("all_allele_count")
            if p is None:
                tac = x.get("target_allele_count")
                p = (100.0 * tac / aac) if (tac is not None and aac) else None
            try:
                if p is not None:
                    pcts.append(float(p))
            except (TypeError, ValueError):
                pass
            try:
                if aac is not None:
                    depths.append(float(aac))
            except (TypeError, ValueError):
                pass
    pcts.sort()
    return {
        "n": len(pcts),
        "median": round(statistics.median(pcts), 1) if pcts else None,
        "min": round(pcts[0], 1) if pcts else None,
        "below90": sum(1 for p in pcts if p < 90.0),
        # reads at the marker positions: a share means little without it,
        # since 85% of 6 reads is not 85% of 200
        "depth": int(round(statistics.median(depths))) if depths else None,
    }


def lineage_verdict(levels):
    """What the markers say about the deepest call, in plain words.

    This grades the evidence, not the biology: a call can be right and
    thinly evidenced, and the reader is the one who should decide.
    """
    if not levels:
        return "no lineage call"
    # A branch end is a level no deeper level extends. Two branch ends mean
    # two lineages, whether or not they sit at the same depth: testing only
    # the deepest level missed lineage3.1.1 beside lineage4.2.2.2.
    allnames = [l["lineage"] for l in levels]
    ends = [l for l in levels
            if not any(o != l["lineage"] and o.startswith(l["lineage"] + ".")
                       for o in allnames)]
    if len(ends) > 1:
        thin = [e for e in ends if e["n_support"] < 5]
        note = ""
        if thin:
            note = (": %s rests on %d marker(s), too little to call a "
                    "second lineage on"
                    % (thin[0]["lineage"], thin[0]["n_support"]))
        elif max((e["median_pct"] or 0) for e in ends) < 50:
            note = ": neither accounts for most of the reads"
        elif min((e["median_pct"] or 0) for e in ends) < 15:
            note = (": the smaller is a few percent of reads, which is as "
                    "consistent with carry-over between libraries as with "
                    "a second strain")
        return ("%d separate lineages called (%s)%s"
                % (len(ends), "; ".join(sorted(e["lineage"] for e in ends)),
                   note))
    d = ends[0] if ends else max(levels, key=lambda l: l["depth"])
    n, lo, b90 = d["n_support"], d["min_pct"], d["n_below_90"]
    if n == 0:
        return "no supporting markers reported for the deepest call"
    if n == 1:
        return "one marker only: the deepest level is weakly evidenced"
    if n < 5:
        return "%d markers only: the deepest level is thinly evidenced" % n
    if b90:
        return ("%d markers, but %d below 90%% of reads: part of the "
                "population may not carry this lineage" % (n, b90))
    if lo is not None and lo >= 95:
        return "%d markers, all at 95%% of reads or more" % n
    return "%d markers, lowest at %.0f%% of reads" % (n, lo if lo else 0)


def lineage_metrics(json_path, min_fraction):
    """Lineage calls and their fractions, across TB-Profiler versions."""
    out = {"lineages": "", "n_lineages": 0, "n_main_lineages": 0,
           "min_lineage_fraction": "", "main_lineage": "",
           "sub_lineage": "", "levels": [], "verdict": "",
           "spol_family": "", "spol_sit": "", "spol_octal": ""}
    if not json_path or not os.path.isfile(json_path):
        return out
    try:
        with open(json_path) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return out

    entries = data.get("lineage")
    calls = []
    if isinstance(entries, list):
        for e in entries:
            if not isinstance(e, dict):
                continue
            name = e.get("lineage") or e.get("lin") or e.get("name") or ""
            frac = e.get("fraction", e.get("frac", None))
            try:
                frac = float(frac) if frac is not None else None
            except (TypeError, ValueError):
                frac = None
            if name:
                calls.append((str(name), frac))

    main = data.get("main_lineage") or data.get("main_lin") or ""
    out["main_lineage"] = str(main)

    if not calls and main:
        calls = [(m.strip(), None) for m in str(main).split(";") if m.strip()]

    # Keep calls above the fraction cut-off (fraction may be absent)
    kept = [(n, f) for n, f in calls if f is None or f >= min_fraction]
    names = sorted({n for n, _ in kept})
    # TB-Profiler reports a call at every depth, so one strain arrives as
    # lineage4; lineage4.2; lineage4.2.2; lineage4.2.2.2. Those are one
    # call, not four, and listing them all buried the answer: a genuine
    # two-lineage sample read as seven lineages. Keep only the end of each
    # branch, which is what the sub-lineage actually is.
    terminal = sorted(n for n in names
                      if not any(o != n and o.startswith(n + ".")
                                 for o in names))
    # A "main" lineage is the part before the first dot: lineage4.3.1 -> lineage4
    mains = sorted({n.split(".")[0] for n in names})

    fracs = [f for _, f in kept if f is not None]
    out["lineages"] = "; ".join(terminal)
    out["n_lineages"] = len(terminal)
    out["n_main_lineages"] = len(mains)
    out["min_lineage_fraction"] = round(min(fracs), 3) if fracs else ""

    # Per level, with its evidence, so a reader can see what the
    # sub-lineage actually rests on.
    levels = []
    if isinstance(entries, list):
        for e in entries:
            if not isinstance(e, dict):
                continue
            name = str(e.get("lineage") or e.get("lin") or e.get("name") or "")
            if not name:
                continue
            st = _support_stats(e)
            frac = e.get("fraction", e.get("frac", None))
            try:
                frac = round(float(frac), 3) if frac is not None else None
            except (TypeError, ValueError):
                frac = None
            levels.append({
                "lineage": name,
                "depth": name.count("."),
                "family": str(e.get("family") or ""),
                "rd": str(e.get("rd") or ""),
                "fraction": frac,
                "n_support": st["n"],
                "median_pct": st["median"],
                "min_pct": st["min"],
                "n_below_90": st["below90"],
                "median_depth": st["depth"],
            })
    def _order(l):
        """Group a branch together: lineage3, lineage3.1, lineage3.1.1,
        then lineage4... Sorting by depth first interleaved two branches."""
        parts = l["lineage"].replace("lineage", "", 1).split(".")
        return tuple((0, int(p)) if p.isdigit() else (1, p) for p in parts)
    levels.sort(key=_order)
    out["levels"] = levels
    out["verdict"] = lineage_verdict(levels)
    # The reported sub-lineage is the end of each branch. TB-Profiler's own
    # sub_lineage field names one, which is incomplete when two lineages
    # were called, so the branch ends win where they disagree.
    # Each branch end with the share of reads carrying its markers. In a
    # two-strain sample a lineage's own barcode SNPs are carried by about
    # that strain's share of the reads, so the shares say which is the
    # majority. Ordered majority first.
    ends = [l for l in levels if l["lineage"] in terminal]
    ends.sort(key=lambda l: (-(l["median_pct"] or 0), l["lineage"]))
    for i, e in enumerate(ends):
        e["role"] = ("" if len(ends) < 2
                     else ("majority" if i == 0 else "minority"))
    out["ends"] = ends
    out["sub_lineage"] = ("; ".join(e["lineage"] for e in ends) if ends
                          else str(data.get("sub_lineage")
                                   or data.get("sublin") or ""))
    # a compact form for the reason line: two lineages mean very
    # different things at 50/50 and at 100/12, and the bare names hid that
    # 232_S37's second lineage rests on a single barcode SNP at depth 33,
    # about three reads, and read exactly like one resting on ten. Say so
    # where the verdict is read, and do not call a 12% top share a
    # majority: in 501_S75 neither lineage accounts for most of the reads.
    def _one(e):
        t = ("%s %s%% of reads"
             % (e["lineage"],
                "?" if e["median_pct"] is None else ("%g" % e["median_pct"])))
        if e["n_support"] < 5:
            t += " on %d marker%s" % (e["n_support"],
                                      "" if e["n_support"] == 1 else "s")
        if e["median_depth"] is not None and e["median_depth"] < 50:
            t += " at depth %d" % e["median_depth"]
        return t
    top_pct = (ends[0]["median_pct"] or 0) if ends else 0
    out["ends_compact"] = "; ".join(_one(e) for e in ends)
    if len(ends) > 1 and top_pct < 50:
        out["ends_compact"] += "; neither accounts for most reads"
    out["shares"] = "; ".join(
        "%s %s%% of reads at %d marker(s), depth %s%s"
        % (e["lineage"],
           "?" if e["median_pct"] is None else ("%g" % e["median_pct"]),
           e["n_support"],
           "?" if e["median_depth"] is None else e["median_depth"],
           (" [%s]" % e["role"]) if e["role"] else "")
        for e in ends)

    # The spoligotype is an independent typing of the same isolate, so it
    # is carried alongside for the reader to compare. The two naming
    # systems do not map one to one, so no verdict is computed from it.
    spol = data.get("spoligotype")
    if isinstance(spol, dict):
        out["spol_family"] = str(spol.get("family") or "")
        out["spol_sit"] = str(spol.get("SIT") or spol.get("sit") or "")
        out["spol_octal"] = str(spol.get("octal") or "")
    return out


def load_species_screen(path, min_pct):
    """What the species screen found, per sample.

    Four of this cohort's heterozygous outliers carry a named
    non-tuberculous mycobacterium at 14-17%: M. simiae, M. fortuitum,
    M. chelonae. Those reads are mycobacterial, so they map to H37Rv at
    conserved loci and produce heterozygous sites. The count cannot tell
    that from a second TB strain, and the two call for opposite actions,
    so the screen now reads the species result rather than leaving the
    reader to join two tables.
    """
    out = {}
    if not path or not os.path.isfile(path):
        return out
    try:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                sample = (r.get("Sample") or "").strip()
                if not sample:
                    continue
                def num(k):
                    try:
                        return float(r.get(k) or 0)
                    except (TypeError, ValueError):
                        return 0.0
                myco = num("NonMTBC_Mycobacterium_pct")
                top, toppct = (r.get("Top_nonMTBC_species") or "").strip(), num("Top_nonMTBC_pct")
                note, myco_pct = "", 0.0
                if myco >= min_pct or (top and toppct >= min_pct and _looks_myco(top)):
                    name = top if (top and toppct >= min_pct) else "non-MTBC Mycobacterium"
                    pct = toppct if (top and toppct >= min_pct) else myco
                    myco_pct = pct
                    note = ("%s at %.1f%% in the species screen: its reads map "
                            "to conserved loci and can look heterozygous"
                            % (name, pct))
                elif top and toppct >= min_pct:
                    note = "%s at %.1f%% in the species screen" % (top, toppct)
                out[sample] = {
                    "note": note,
                    "mtbc_of_classified": num("MTBC_pct_of_classified"),
                    "top": top, "top_pct": toppct, "nonmtbc_myco": myco,
                    "myco_pct": myco_pct,
                }
    except (OSError, ValueError):
        return out
    return out


_MYCO_WORDS = ("mycobacter", "mycolicibact")


def _looks_myco(name):
    n = (name or "").lower()
    return any(w in n for w in _MYCO_WORDS)


def load_gene_bed(path):
    """BED with a gene name in column 4 -> {chrom: [(start, end, gene), ...]}."""
    genes = {}
    if not path or not os.path.isfile(path):
        return genes
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 3:
                continue
            try:
                genes.setdefault(f[0], []).append(
                    (int(f[1]), int(f[2]), f[3] if len(f) > 3 else "?"))
            except ValueError:
                continue
    for chrom in genes:
        genes[chrom].sort()
    return genes


def gene_at(genes, chrom, pos1):
    for start, end, name in genes.get(chrom, ()):
        if start <= pos1 - 1 < end:
            return name
        if start >= pos1:
            break
    return None


def catalogued_heteroresistance(json_path, sample, lo, hi):
    """
    Known resistance mutations that TB-Profiler called at an intermediate
    frequency: a resistant sub-population rather than a fixed mutation.
    """
    out = []
    if not json_path or not os.path.isfile(json_path):
        return out
    try:
        with open(json_path) as fh:
            data = json.load(fh)
    except (OSError, ValueError):
        return out

    variants = data.get("dr_variants")
    if not isinstance(variants, list):
        variants = []
    for v in variants:
        if not isinstance(v, dict):
            continue
        try:
            freq = float(v.get("freq", v.get("frequency", v.get("af", 1.0))))
        except (TypeError, ValueError):
            continue
        if not (lo <= freq <= hi):
            continue
        drugs = v.get("drugs") or v.get("gene_associated_drugs") or []
        if isinstance(drugs, list):
            names = []
            for d in drugs:
                if isinstance(d, dict):
                    names.append(str(d.get("drug", d.get("name", ""))))
                else:
                    names.append(str(d))
            drugs = "; ".join(n for n in names if n)
        out.append({
            "Sample": sample,
            "Gene": v.get("gene") or v.get("gene_name") or v.get("locus_tag") or "",
            "Change": v.get("change") or v.get("nucleotide_change") or "",
            "Frequency": round(freq, 3),
            "Drugs": drugs if isinstance(drugs, str) else "",
            "Confidence": v.get("confidence", v.get("grade", "")),
        })
    return out


# ---------------------------------------------------------------- figure ---
def draw_figure(rows, het_warn, het_fail, out_base,
                criterion="threshold", med=0.0, mad=0.0):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("ℹ matplotlib not available — skipping the figure")
        return False

    vals = [r["Het_percent"] for r in rows]
    colors = {"PASS": "#54A24B", "FLAG": "#D7301F"}

    # Draw the rule that actually decided the colours. Under the
    # cohort-relative criterion the status comes from the robust z, so
    # drawing the fixed 1% / 2.5% lines put green PASS points far to the
    # right of the red "FAIL" line and the figure argued with itself.
    if criterion == "outlier" and mad > 0:
        warn_x = (med + 2.0 * 1.4826 * mad) * 100
        fail_x = (med + 3.0 * 1.4826 * mad) * 100
        warn_lab, fail_lab = "flag  2 MAD", "3 MAD"
        rule = ("cohort-relative: median %.2f%%, 1 MAD %.2f%%"
                % (med * 100, 1.4826 * mad * 100))
    else:
        warn_x, fail_x = het_warn * 100, het_fail * 100
        warn_lab = "flag %g%%" % (het_warn * 100)
        fail_lab = "%g%%" % (het_fail * 100)
        rule = "fixed threshold"

    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(17, max(4.5, len(rows) * 0.13)),
        gridspec_kw={"width_ratios": [1, 1.5, 1]})

    ax1.hist(vals, bins=min(40, max(8, len(rows) // 3)),
             color="#4C78A8", edgecolor="white")
    ax1.axvline(warn_x, color="#F2B701", linestyle="--", lw=1.4,
                label=warn_lab)
    ax1.axvline(fail_x, color="#D7301F", linestyle=":", lw=1.1,
                label=fail_lab)
    ax1.set_xlabel("Heterozygous sites (% of usable SNV sites)")
    ax1.set_ylabel("Samples")
    ax1.set_title("Distribution across the run\n(%s)" % rule, fontsize=10)
    ax1.legend(fontsize=8, frameon=False)
    for sp in ("top", "right"):
        ax1.spines[sp].set_visible(False)

    order = sorted(range(len(rows)), key=lambda i: rows[i]["Het_percent"])
    y = range(len(order))
    ax2.scatter([vals[i] for i in order], y,
                c=[colors[rows[i]["Status"]] for i in order], s=26,
                edgecolors="#33394A", linewidths=0.4, zorder=3)
    ax2.axvline(warn_x, color="#F2B701", linestyle="--", lw=1.2)
    ax2.axvline(fail_x, color="#D7301F", linestyle=":", lw=1.0)
    ax2.set_yticks(list(y))
    ax2.set_yticklabels([rows[i]["Sample"] for i in order],
                        fontsize=min(8, max(3.5, 220 / max(len(rows), 1))))
    ax2.set_xlabel("Heterozygous sites (%)")
    ax2.set_title("Per sample, ranked", fontsize=10)
    ax2.grid(axis="x", alpha=0.25, zorder=0)
    for sp in ("top", "right", "left"):
        ax2.spines[sp].set_visible(False)

    import matplotlib.patches as mpatches
    ax2.legend(handles=[mpatches.Patch(color=c, label=s) for s, c in colors.items()],
               fontsize=8, frameon=False, loc="lower right")

    # A high heterozygous count means two different things depending on
    # where those fractions sit. Two strains at ratio p put them near p;
    # mismapped reads pile them just above the low cutoff. Plotting the
    # count against the median fraction separates the two, which the
    # count alone cannot.
    shown = [r for r in rows if r.get("Het_sites", 0) >= 10]
    if shown:
        ax3.scatter([r["Het_percent"] for r in shown],
                    [r.get("Het_AF_median", 0) for r in shown],
                    c=[colors[r["Status"]] for r in shown], s=28,
                    edgecolors="#33394A", linewidths=0.4, zorder=3)
        ax3.axhspan(0.25, 0.75, color="#4C78A8", alpha=0.08, zorder=0)
        ax3.text(0.98, 0.72, "balanced: two strains", transform=ax3.get_yaxis_transform(),
                 ha="right", va="bottom", fontsize=7, color="#4C78A8")
        ax3.axvline(warn_x, color="#F2B701", linestyle="--", lw=1.2)
        ax3.axvline(fail_x, color="#D7301F", linestyle=":", lw=1.0)
        ax3.set_ylim(0, 1)
        ax3.set_xlabel("Heterozygous sites (%)")
        ax3.set_ylabel("Median allele fraction of those sites")
        ax3.set_title("Count against shape\n(in the band = two strains; "
                      "below it = noise)", fontsize=10)
        ax3.grid(alpha=0.25, zorder=0)
    else:
        ax3.text(0.5, 0.5, "no sample has 10 or more\nheterozygous sites",
                 ha="center", va="center", fontsize=9, color="#667085")
        ax3.set_xticks([]); ax3.set_yticks([])
    for sp in ("top", "right"):
        ax3.spines[sp].set_visible(False)

    fig.suptitle("Mixed-infection screen: heterozygous site fraction",
                 fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    # same control the virulence figures use, so a paper-ready set can be
    # asked for once and apply to the whole run
    fmts = [x.strip() for x in
            (os.environ.get("TBG_FIGURE_FORMATS") or "png,pdf").split(",")
            if x.strip()]
    for ext in fmts:
        try:
            fig.savefig(f"{out_base}.{ext}", dpi=200, facecolor="white")
        except (ValueError, RuntimeError) as exc:
            print(f"   \u26a0 could not write the figure as .{ext}: {exc}")
    plt.close(fig)
    return True


# ------------------------------------------------------------------ main ---
def main():
    ap = argparse.ArgumentParser(description="Detect mixed M. tuberculosis infections")
    ap.add_argument("--snippy-dir", required=True)
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--mask-bed", default=None)
    ap.add_argument("--tbprofiler-dir", default=None,
                    help="Directory holding SAMPLE.results.json")
    ap.add_argument("--samples", default=None,
                    help="File listing the samples to screen")
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--het-lo", type=float, default=0.10)
    ap.add_argument("--het-hi", type=float, default=0.90)
    ap.add_argument("--het-warn", type=float, default=0.010)
    ap.add_argument("--het-fail", type=float, default=0.025)
    ap.add_argument("--min-het-count", type=int, default=10)
    ap.add_argument("--min-alt-reads", type=int, default=5,
                    help="minimum reads supporting the minor allele; at high "
                         "depth a 10%% allele fraction is reachable by "
                         "sequencing error alone, so a read-count floor "
                         "matters as much as the fraction")
    ap.add_argument("--min-lineage-fraction", type=float, default=0.10)
    ap.add_argument("--species-summary", default=None,
                    help="kraken2_summary.csv, so a heterozygous outlier "
                         "carrying a non-MTBC mycobacterium says so")
    ap.add_argument("--contam-af-ratio", type=float, default=2.5,
                    help="a contaminant is credited with the heterozygosity "
                         "only if the median allele fraction is within this "
                         "multiple of its read share (default 2.5)")
    ap.add_argument("--contam-max-balanced", type=float, default=30.0,
                    help="...and only if fewer than this %% of het sites are "
                         "balanced 0.25-0.75 (default 30)")
    ap.add_argument("--species-min-pct", type=float, default=5.0,
                    help="note a non-MTBC species at or above this percent")
    ap.add_argument("--dr-bed", default=None,
                    help="BED of drug-resistance genes (column 4 = gene name); "
                         "enables the heteroresistance tables")
    ap.add_argument("--min-sites", type=int, default=50,
                    help="Below this many usable sites the fraction is unreliable")
    args = ap.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    mask = load_mask(args.mask_bed)
    n_mask = sum(len(v[0]) for v in mask.values())
    if args.mask_bed:
        print(f"   Mask: {args.mask_bed} ({n_mask} regions)"
              if n_mask else f"⚠ Mask empty or unreadable: {args.mask_bed}")

    wanted = None
    if args.samples and os.path.isfile(args.samples):
        with open(args.samples) as fh:
            wanted = [ln.strip() for ln in fh if ln.strip()]

    if wanted is None:
        wanted = sorted(
            os.path.basename(d) for d in glob.glob(os.path.join(args.snippy_dir, "*"))
            if os.path.isdir(d) and os.path.basename(d) != "logs")
    if not wanted:
        sys.exit(f"No samples to screen in {args.snippy_dir}")
    print(f"   Screening {len(wanted)} sample(s)")

    dr_genes = load_gene_bed(args.dr_bed)
    if args.dr_bed:
        print(f"   Resistance genes: {args.dr_bed} "
              f"({sum(len(v) for v in dr_genes.values())} regions)"
              if dr_genes else f"⚠ No usable regions in {args.dr_bed}")

    species = load_species_screen(args.species_summary, args.species_min_pct)
    rows = []
    hetero_rows = []
    catalogued_rows = []
    n_raw = n_filtered = 0
    for sample in wanted:
        sdir = os.path.join(args.snippy_dir, sample)
        vcf = None
        source = ""
        for cand, tag in ((f"{sample}.raw.vcf", "raw"), (f"{sample}.raw.vcf.gz", "raw"),
                          ("snps.raw.vcf", "raw"), (f"{sample}.vcf", "filtered"),
                          (f"{sample}.vcf.gz", "filtered"), ("snps.vcf", "filtered")):
            p = os.path.join(sdir, cand)
            if os.path.isfile(p):
                vcf, source = p, tag
                break
        if vcf is None:
            print(f"⚠ {sample}: no Snippy VCF found — skipped")
            continue
        n_raw += source == "raw"
        n_filtered += source == "filtered"

        m = vcf_metrics(vcf, mask, args.min_dp, args.het_lo, args.het_hi,
                        dr_genes=dr_genes,
                        min_alt_reads=args.min_alt_reads)

        jpath = None
        if args.tbprofiler_dir:
            for cand in (f"{sample}.results.json", f"{sample}.json"):
                p = os.path.join(args.tbprofiler_dir, cand)
                if os.path.isfile(p):
                    jpath = p
                    break
        lin = lineage_metrics(jpath, args.min_lineage_fraction)

        # Heteroresistance: heterozygous sites inside a resistance gene.
        # These positions are masked out of the tree, but a sub-clonal
        # resistance mutation is a clinically important finding in itself.
        if dr_genes:
            for chrom, pos, ref, alt, af, dp in m["dr_het_records"]:
                gene = gene_at(dr_genes, chrom, pos)
                if gene:
                    hetero_rows.append({
                        "Sample": sample, "Gene": gene, "Chrom": chrom,
                        "Position": pos, "Ref": ref, "Alt": alt,
                        "Allele_fraction": af, "Depth": dp,
                    })
        catalogued_rows.extend(
            catalogued_heteroresistance(jpath, sample, args.het_lo, args.het_hi))

        sp_note = (species.get(sample) or {}).get("note", "")
        status, reasons = "PASS", []
        if m["sites_used"] == 0 and m["sites_no_depth"] > 0:
            status = "FLAG"
            reasons.append(f"VCF carries no AO/DP fields ({m['sites_no_depth']} "
                           "sites) — allele fractions cannot be computed")
        elif m["sites_used"] < args.min_sites:
            status = "FLAG"
            reasons.append(f"only {m['sites_used']} usable sites")
        else:
            if (m["het_fraction"] >= args.het_fail
                    and m["het_sites"] >= args.min_het_count):
                status = "FLAG"
                reasons.append(f"{m['het_fraction']*100:.2f}% heterozygous sites")
            elif (m["het_fraction"] >= args.het_warn
                    and m["het_sites"] >= args.min_het_count):
                status = "FLAG"
                reasons.append(f"{m['het_fraction']*100:.2f}% heterozygous sites")
        if lin["n_main_lineages"] >= 2:
            status = "FLAG"
            reasons.append(f"{lin['n_main_lineages']} main lineages "
                           f"({lin.get('ends_compact') or lin['lineages']})")
        elif lin["n_lineages"] >= 2:
            status = "FLAG"
            reasons.append(f"{lin['n_lineages']} sub-lineages "
                           f"({lin.get('ends_compact') or lin['lineages']})")

        if sp_note and status != "PASS":
            reasons.append(sp_note)

        # What the flag means.  A non-MTBC mycobacterium maps to H37Rv at
        # conserved loci, so its reads surface as heterozygous sites -- the
        # signal this screen keys on.  But a contaminant at X% of the library
        # puts those sites near allele fraction X, so the allele fractions,
        # not the contaminant's mere presence, say whether it accounts for
        # them.  In this cohort that test is sharp: for the three samples
        # whose sites sit at the low cutoff the ratio of median allele
        # fraction to contaminant share is 1.10, 0.78 and 1.01, while 105_S2
        # sits at 4.7 with 64% of its sites balanced between 0.25 and 0.75 --
        # a 7.7% minority cannot do that, so 105_S2 is a real mixture that an
        # earlier version of this rule wrongly excused.  A contaminant is
        # credited only when both tests agree.
        sp = species.get(sample) or {}
        myco_pct = sp.get("myco_pct") or 0.0
        af_med = m["het_af_median"]
        balanced = m["het_af_balanced"] * 100.0
        af_ratio = (af_med / (myco_pct / 100.0)) if myco_pct > 0 and af_med else None
        contam_explains = bool(
            myco_pct >= args.species_min_pct
            and balanced < args.contam_max_balanced
            and af_ratio is not None and af_ratio <= args.contam_af_ratio)
        contam_too_small = bool(myco_pct >= args.species_min_pct
                                and not contam_explains)

        het_flag = any("heterozygous sites" in r for r in reasons)
        quality = any(("usable sites" in r) or ("AO/DP" in r) for r in reasons)
        lin_flag = lin["n_lineages"] >= 2
        interp = []
        if status != "PASS":
            if quality:
                interp.append("too little usable data to judge")
            else:
                if lin_flag:
                    interp.append("more than one lineage called")
                if het_flag and contam_explains:
                    interp.append(
                        "allele fractions match the %.1f%% contaminant's read "
                        "share (%.1fx): contamination, not a second strain"
                        % (myco_pct, af_ratio))
                elif het_flag and contam_too_small:
                    interp.append(
                        "a %.1f%% contaminant is present but cannot account "
                        "for these allele fractions (%.1fx its share, %.0f%% "
                        "balanced): consistent with two strains"
                        % (myco_pct, af_ratio if af_ratio else 0.0, balanced))
                elif het_flag and balanced >= args.contam_max_balanced:
                    interp.append("allele fractions balanced in %.0f%% of "
                                  "sites: consistent with two strains"
                                  % balanced)
                elif het_flag:
                    interp.append("heterozygosity with no species explanation")
        ntm_explained = bool(het_flag and contam_explains and not quality)
        rows.append({
            "Sample": sample,
            "VCF_source": source,
            "Sites_used": m["sites_used"],
            "Sites_masked_out": m["sites_masked_out"],
            "Sites_low_depth": m["sites_low_depth"],
            "Sites_no_depth_info": m["sites_no_depth"],
            "Het_sites": m["het_sites"],
            "Het_fraction": round(m["het_fraction"], 5),
            "Het_percent": round(m["het_fraction"] * 100, 3),
            "Median_depth": m["median_depth"],
            "Median_allele_fraction": round(m["median_af"], 3),
            # the shape of the heterozygous fractions, which is what tells
            # a mixture from noise; see vcf_metrics
            "Het_AF_median": round(m["het_af_median"], 3),
            "Het_AF_IQR": round(m["het_af_iqr"], 3),
            "Het_AF_balanced_pct": round(m["het_af_balanced"] * 100, 1),
            "Het_pattern": het_pattern(m),
            "Het_AF_hist": m["het_af_hist"],
            "Sub_lineage": lin["sub_lineage"],
            "Lineage_support": lin["verdict"],
            "Lineage_shares": lin.get("shares", ""),
            "Species_screen_note": (species.get(sample) or {}).get("note", ""),
            "Spoligotype_family": lin["spol_family"],
            "Spoligotype_SIT": lin["spol_sit"],
            "Lineage_levels": lin["levels"],
            "Main_lineage": lin["main_lineage"],
            "Lineages_called": lin["lineages"],
            "N_lineages": lin["n_lineages"],
            "N_main_lineages": lin["n_main_lineages"],
            "Min_lineage_fraction": lin["min_lineage_fraction"],
            "Status": status,
            "Interpretation": "; ".join(interp),
            "NTM_explained": "yes" if ntm_explained else "",
            "Reason": "; ".join(reasons),
        })

    if not rows:
        sys.exit("No sample could be screened.")

    # Cohort-relative outlier score. A fixed threshold is comparable between
    # runs but says nothing about what is normal for THIS library prep and
    # depth; if the whole cohort sits above it, the threshold is wrong rather
    # than every sample being mixed. The median absolute deviation is not
    # dragged up by the outliers it is meant to find.
    _f = [r["Het_fraction"] for r in rows]
    _med = statistics.median(_f)
    _mad = statistics.median([abs(x - _med) for x in _f])
    for r in rows:
        if _mad > 0:
            z = (r["Het_fraction"] - _med) / (1.4826 * _mad)
        else:
            z = 0.0
        r["Het_robust_z"] = round(z, 2)
        r["Cohort_outlier"] = "YES" if z >= 3.0 else "no"

    # The fixed threshold is cohort-blind: if a whole run sits above it, it is
    # the threshold that is wrong, not every sample that is mixed. Decide the
    # reported Status cohort-relatively when the cohort is big enough for the
    # MAD to mean anything, and keep the threshold verdict in its own column
    # so nothing is lost and runs stay comparable.
    criterion = (os.environ.get("MIXED_CRITERION") or "auto").lower()
    n_ok = len(rows) >= 20 and _mad > 0
    if criterion == "auto":
        criterion = "outlier" if n_ok else "threshold"
    elif criterion == "outlier" and not n_ok:
        print(f"   ℹ MIXED_CRITERION=outlier needs >=20 samples and a non-zero "
              f"MAD ({len(rows)} sample(s), MAD={_mad:.5f}) — using the fixed "
              f"threshold instead.")
        criterion = "threshold"

    for r in rows:
        r["Status_fixed_threshold"] = r["Status"]
        if criterion == "threshold":
            continue
        z = r["Het_robust_z"]
        lineage_mixed = "main lineages" in (r.get("Reason") or "")
        keep = [x for x in (r.get("Reason") or "").split("; ")
                if x and "heterozygous sites" not in x]
        if z >= 2.0:
            r["Status"] = "FLAG"
            keep.insert(0, f"{r['Het_percent']:.2f}% het sites, "
                           f"{z:.1f} MAD above the cohort median")
        else:
            r["Status"] = "PASS"
        # a second lineage is independent evidence and stands on its own,
        # whatever the heterozygous count says
        if lineage_mixed:
            r["Status"] = "FLAG"
        r["Reason"] = "; ".join(keep)
    print(f"   Mixed-infection criterion: {criterion}"
          + ("" if criterion == "threshold" else
             f" (median {_med*100:.3f}%, MAD {_mad*100:.3f}%)"))

    # The histogram rides on the row for the interactive page only; a list
    # in a CSV cell would be written as a Python repr and read back as text.
    cols = [c for c in rows[0].keys()
            if c not in ("Het_AF_hist", "Lineage_levels")]
    summary = os.path.join(args.output_dir, "mixed_infection_summary.csv")
    flagged_path = os.path.join(args.output_dir, "mixed_infection_flagged.csv")
    # extrasaction="ignore": the rows also carry Het_AF_hist for the page
    with open(summary, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(rows)
    flagged = [r for r in rows if r["Status"] != "PASS"]
    with open(flagged_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader(); w.writerows(flagged)

    n_flag = sum(1 for r in rows if r["Status"] != "PASS")
    n_ntm = sum(1 for r in rows if r.get("NTM_explained") == "yes")
    # The headline count is what a reader will quote, so the samples whose
    # heterozygosity a contaminating mycobacterium accounts for are named
    # here rather than left inside the FLAG total as mixed infections.
    _ntm_tail = (f" — of these {n_ntm} attributable to non-MTBC mycobacterial "
                 f"reads, not to a second strain" if n_ntm else "")
    hets = sorted(r["Het_fraction"] for r in rows)
    med = statistics.median(hets)

    report = os.path.join(args.output_dir, "mixed_infection_report.txt")
    with open(report, "w") as fh:
        fh.write("TB-Genomica mixed-infection screen\n")
        fh.write("=" * 46 + "\n\n")
        fh.write(f"Samples screened   : {len(rows)}\n")
        fh.write(f"VCF source         : {n_raw} raw, {n_filtered} filtered\n")
        n_nodepth = sum(1 for r in rows if r["Sites_used"] == 0
                        and r["Sites_no_depth_info"] > 0)
        if n_nodepth:
            fh.write(f"\n  WARNING: {n_nodepth} sample(s) had no AO/DP fields in\n"
                     "  their VCF, so no allele fraction could be computed. Check\n"
                     "  that Snippy wrote SAMPLE.raw.vcf with freebayes INFO fields.\n")
        if n_filtered:
            fh.write("  NOTE: a filtered Snippy VCF has already dropped most\n"
                     "  low-fraction calls, so its heterozygous count is an\n"
                     "  underestimate. Keep SAMPLE.raw.vcf for a full screen.\n")
        fh.write(f"\nThresholds\n")
        fh.write(f"  heterozygous if {args.het_lo:.2f} <= allele fraction <= {args.het_hi:.2f}\n")
        fh.write(f"  minimum depth per site : {args.min_dp}\n")
        fh.write(f"  flag at >= {args.het_warn*100:g}% het sites\n")
        fh.write(f"  (and at least {args.min_het_count} heterozygous sites)\n")
        fh.write(f"  flag on 2 or more lineages, whatever the count\n\n")
        fh.write(f"PASS {len(rows)-n_flag} | FLAG {n_flag} (for review)"
                 f"{_ntm_tail}\n\n")
        fh.write("Heterozygous-site fraction across the run\n")
        fh.write(f"  median {med*100:.3f}%, min {hets[0]*100:.3f}%, max {hets[-1]*100:.3f}%\n")
        q = lambda p: hets[min(len(hets) - 1, int(p * len(hets)))]
        fh.write(f"  75th pct {q(0.75)*100:.3f}%, 90th pct {q(0.90)*100:.3f}%, "
                 f"95th pct {q(0.95)*100:.3f}%\n")
        fh.write("\n  The defaults are literature heuristics. Look at the figure:\n"
                 "  pure samples usually form one tight low cluster, and a mixed\n"
                 "  sample sits clearly away from it. Set the thresholds at that\n"
                 "  break for your own data and sequencing depth.\n")
        if flagged:
            fh.write("\nFlagged samples\n---------------\n")
            fh.write("A high heterozygous count is not by itself a mixture.\n"
                     "Two strains at ratio p leave their shared sites at an\n"
                     "allele fraction near p, so the fractions cluster and sit\n"
                     "away from the cutoffs. Mismapped reads leave them just\n"
                     "above the low cutoff, spread out and with no mode. The\n"
                     "pattern below says which of the two each sample looks\n"
                     "like; a flagged sample whose pattern is noise-like is\n"
                     "usually a mapping problem, not a second strain.\n\n")
            for r in flagged:
                fh.write(f"{r['Status']:4s} {r['Sample']}: het {r['Het_percent']}% "
                         f"({r['Het_sites']}/{r['Sites_used']} sites), "
                         f"lineages: {r['Lineages_called'] or r['Main_lineage'] or 'NA'}\n")
                fh.write(f"     allele fraction of those sites: median "
                         f"{r['Het_AF_median']}, IQR {r['Het_AF_IQR']}, "
                         f"{r['Het_AF_balanced_pct']}% balanced "
                         f"-> {r['Het_pattern']}\n")
                fh.write(f"       {r['Reason']}\n")
        else:
            fh.write("\nNo sample was flagged.\n")

    # ---- heteroresistance tables ----
    hetero_path = os.path.join(args.output_dir, "heteroresistance_sites.csv")
    with open(hetero_path, "w", newline="") as fh:
        hcols = ["Sample", "Gene", "Chrom", "Position", "Ref", "Alt",
                 "Allele_fraction", "Depth"]
        w = csv.DictWriter(fh, fieldnames=hcols); w.writeheader()
        w.writerows(sorted(hetero_rows, key=lambda r: (r["Sample"], r["Position"])))

    cat_path = os.path.join(args.output_dir, "heteroresistance_catalogued.csv")
    with open(cat_path, "w", newline="") as fh:
        ccols = ["Sample", "Gene", "Change", "Frequency", "Drugs", "Confidence"]
        w = csv.DictWriter(fh, fieldnames=ccols); w.writeheader()
        w.writerows(sorted(catalogued_rows, key=lambda r: (r["Sample"], r["Gene"])))

    if dr_genes:
        n_s = len({r["Sample"] for r in hetero_rows})
        print(f"✅ Heteroresistance sites: {hetero_path} "
              f"({len(hetero_rows)} site(s) in {n_s} sample(s))")
    if catalogued_rows:
        n_s = len({r["Sample"] for r in catalogued_rows})
        print(f"⚠ Catalogued resistance mutations at sub-clonal frequency: "
              f"{len(catalogued_rows)} in {n_s} sample(s) → {cat_path}")

    fig_base = os.path.join(args.output_dir, "mixed_infection_het_distribution")
    drew = draw_figure(rows, args.het_warn, args.het_fail, fig_base,
                       criterion, _med, _mad)

    # An interactive page: the static figure ranks every sample on one axis,
    # so chasing one of them means carrying its name to three CSVs.
    lin_path = os.path.join(args.output_dir, "lineage_support.csv")
    lin_cols = ["Sample", "Lineage", "Depth", "Family", "RD", "Fraction",
                "Supporting_markers", "Median_marker_pct", "Min_marker_pct",
                "Markers_below_90pct", "Median_marker_depth",
                "Is_final_sublineage", "Branch_role"]
    with open(lin_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=lin_cols)
        w.writeheader()
        for r in rows:
            lv = r.get("Lineage_levels") or []
            names = [x["lineage"] for x in lv]
            for x in lv:
                # a final sub-lineage is one no deeper call extends, which
                # is not the same as the deepest level in the sample: with
                # two lineages, one branch ends higher than the other
                final = not any(o != x["lineage"]
                                and o.startswith(x["lineage"] + ".")
                                for o in names)
                w.writerow({
                    "Sample": r["Sample"], "Lineage": x["lineage"],
                    "Depth": x["depth"], "Family": x["family"], "RD": x["rd"],
                    "Fraction": x["fraction"],
                    "Supporting_markers": x["n_support"],
                    "Median_marker_pct": x["median_pct"],
                    "Min_marker_pct": x["min_pct"],
                    "Markers_below_90pct": x["n_below_90"],
                    "Median_marker_depth": x.get("median_depth"),
                    "Is_final_sublineage": "yes" if final else "no",
                    "Branch_role": x.get("role", ""),
                })
    n_lv = sum(len(r.get("Lineage_levels") or []) for r in rows)
    if n_lv:
        print("\u2705 Lineage: %s  (%d level(s) across %d sample(s))"
              % (lin_path, n_lv, sum(1 for r in rows if r.get("Lineage_levels"))))

    html_path = os.path.join(args.output_dir, "mixed_infection.html")
    try:
        import mixed_infection_html
        if criterion == "outlier" and _mad > 0:
            rule = ("cohort-relative: median %.2f%%, 1 MAD %.2f%%; "
                    "flagged at 2 MAD or more"
                    % (_med * 100, 1.4826 * _mad * 100))
            fail_x = (_med + 2.0 * 1.4826 * _mad) * 100
        else:
            rule = ("fixed threshold: flagged at %g%% or more"
                    % (args.het_warn * 100,))
            fail_x = args.het_warn * 100
        mixed_infection_html.write_html(
            rows, hetero_rows,
            {"rule": rule, "fail_x": fail_x, "criterion": criterion,
             "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
             "version": os.environ.get("TBG_VERSION", "")},
            html_path)
        print("\u2705 Page:    %s" % html_path)
    except Exception as exc:                       # never fail the step for it
        print("   \u26a0 could not write the interactive page: %s" % exc)
        html_path = None

    print(f"✅ Summary: {summary}")
    print(f"   PASS {len(rows)-n_flag} | FLAG {n_flag} (for review)")
    if n_ntm:
        print(f"   of the {n_flag} flagged, {n_ntm} carry a non-MTBC "
              "mycobacterium that accounts for the heterozygosity;")
        print("   those are contamination, not mixed infections")
    print(f"   Heterozygous-site fraction: median {med*100:.3f}%, max {hets[-1]*100:.3f}%")
    if drew:
        print(f"✅ Figure:  {fig_base}.png")
    print(f"✅ Report:  {report}")
    if flagged:
        print(f"⚠ Flagged ({len(flagged)}) → {flagged_path}")
        for r in flagged[:12]:
            print(f"   {r['Status']:4s} {r['Sample']}: {r['Reason']}")
        if len(flagged) > 12:
            print(f"   … and {len(flagged)-12} more")


if __name__ == "__main__":
    sys.exit(main())
