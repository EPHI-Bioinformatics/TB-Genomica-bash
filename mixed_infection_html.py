#!/usr/bin/env python3
"""Interactive page for the mixed-infection screen.

The static figure ranks 107 samples on one axis, so a reader who wants to
know what is wrong with one of them has to carry its name to three CSVs.
This writes a self-contained page where a sample is clicked and its own
evidence appears: the metrics, the shape of its heterozygous allele
fractions, and its heterozygous sites inside resistance genes.

No network and no libraries: a pipeline output is opened from disk, often
on a machine with no internet, so everything is inlined.

Part of TB-Genomica. Standard library only.
"""

import html
import json
import os

# Same colours as the static figure, so the two read as one result.
COLORS = {"PASS": "#54A24B", "FLAG": "#D7301F"}

# Columns worth showing, with names a reader does not have to decode.
LABELS = [
    ("Reason", "Flagged because"),
    ("Het_pattern", "Pattern of the allele fractions"),
    ("Interpretation", "What the flag means"),
    ("Species_screen_note", "Species screen"),
    ("Sites_used", "Usable SNV sites"),
    ("Het_sites", "Heterozygous sites"),
    ("Het_percent", "Heterozygous sites (% of usable)"),
    ("Het_AF_median", "Median allele fraction of those sites"),
    ("Het_AF_IQR", "Interquartile range of those fractions"),
    ("Het_AF_balanced_pct", "Of those, balanced 0.25-0.75 (%)"),
    ("Het_robust_z", "Deviation from the cohort (MAD)"),
    ("Cohort_outlier", "Cohort outlier"),
    ("Median_depth", "Median depth at those sites (x)"),
    ("Sites_masked_out", "Sites in masked regions"),
    ("Sites_low_depth", "Sites below the depth minimum"),
    ("Main_lineage", "Main lineage"),
    ("Lineages_called", "Lineages called"),
    ("N_main_lineages", "Main lineages detected"),
    ("Min_lineage_fraction", "Smallest lineage fraction"),
    ("VCF_source", "Variant source"),
]


def _esc(x):
    return html.escape(str(x if x is not None else ""), quote=True)


def _payload(obj):
    """JSON safe to sit inside a <script> element."""
    return json.dumps(obj, separators=(",", ":")).replace("</", "<\\/")


def write_html(rows, dr_sites, meta, path):
    """Write the page.

    rows      per-sample summary dicts, each with a Het_AF_hist list
    dr_sites  heteroresistance site dicts, each with a Sample key
    meta      cohort numbers: criterion, median, mad, thresholds
    """
    by_sample = {}
    for d in dr_sites or []:
        by_sample.setdefault(d.get("Sample"), []).append(d)

    data = []
    for r in rows:
        data.append({
            "s": r.get("Sample", ""),
            "st": r.get("Status", ""),
            "het": float(r.get("Het_percent") or 0),
            "af": float(r.get("Het_AF_median") or 0),
            "hist": r.get("Het_AF_hist") or [],
            "f": {k: r.get(k, "") for k, _ in LABELS if k in r},
            "sub": r.get("Sub_lineage", ""),
            "lv": r.get("Lineage_levels") or [],
            "lvv": r.get("Lineage_support", ""),
            "spf": r.get("Spoligotype_family", ""),
            "sps": r.get("Spoligotype_SIT", ""),
            "dr": [{"g": d.get("Gene", ""), "p": d.get("Position", ""),
                    "r": d.get("Ref", ""), "a": d.get("Alt", ""),
                    "af": d.get("Allele_fraction", ""),
                    "dp": d.get("Depth", "")}
                   for d in by_sample.get(r.get("Sample"), [])],
        })
    data.sort(key=lambda d: -d["het"])

    counts = {"PASS": sum(1 for d in data if d["st"] == "PASS"),
              "FLAG": sum(1 for d in data if d["st"] != "PASS")}

    doc = _TEMPLATE
    for token, value in (
            ("@@LABELS@@", _payload([[k, v] for k, v in LABELS])),
            ("@@DATA@@", _payload(data)),
            ("@@META@@", _payload(meta)),
            ("@@COLORS@@", _payload(COLORS)),
            ("@@N@@", str(len(data))),
            ("@@NPASS@@", str(counts["PASS"])),
            ("@@NFLAG@@", str(counts["FLAG"])),
            ("@@RULE@@", _esc(meta.get("rule", ""))),
            ("@@GENERATED@@", _esc(meta.get("generated", ""))),
            ("@@VERSION@@", _esc(meta.get("version", "")))):
        doc = doc.replace(token, value)
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)
    return path


_TEMPLATE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>TB-Genomica mixed-infection screen</title>
<style>
  :root {
    --navy:#0a1f3d; --navy2:#123059; --teal:#0f9b8e; --bg:#f4f6fb;
    --card:#fff; --border:#e3e8f2; --soft:#edf1f8; --text:#16213a;
    --muted:#667085; --pass:#54A24B; --warn:#F2B701; --fail:#D7301F;
  }
  *{box-sizing:border-box}
  body{margin:0;background:var(--bg);color:var(--text);line-height:1.5;
    font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
  header{background:linear-gradient(135deg,var(--navy),var(--navy2));color:#fff;
    padding:1.3rem 1.5rem}
  header h1{margin:0;font-size:1.15rem;letter-spacing:-.01em}
  header .sub{opacity:.8;font-size:.82rem;margin-top:.25rem}
  .tallies{display:flex;gap:.5rem;margin-top:.8rem;flex-wrap:wrap}
  .tally{background:rgba(255,255,255,.1);border:1px solid rgba(255,255,255,.2);
    border-radius:999px;padding:.2rem .75rem;font-size:.8rem;font-weight:700}
  .layout{display:grid;grid-template-columns:260px 1fr;gap:1rem;padding:1rem 1.5rem 3rem;
    align-items:start}
  @media(max-width:900px){.layout{grid-template-columns:1fr}}
  .panel{background:var(--card);border:1px solid var(--border);border-radius:12px;
    padding:1rem 1.1rem;box-shadow:0 1px 2px rgba(10,31,61,.05)}
  .panel h2{margin:0 0 .7rem;font-size:.9rem;color:var(--navy)}
  #q{width:100%;padding:.4rem .6rem;border:1px solid var(--border);border-radius:8px;
    font-size:.85rem;margin-bottom:.5rem}
  #list{max-height:70vh;overflow:auto;margin:0;padding:0;list-style:none}
  #list li{display:flex;align-items:center;gap:.45rem;padding:.28rem .4rem;
    border-radius:6px;cursor:pointer;font-size:.8rem}
  #list li:hover{background:var(--soft)}
  #list li.sel{background:#e6f7f5;font-weight:700}
  .dot{width:9px;height:9px;border-radius:50%;flex:none}
  .nm{flex:1;font-family:ui-monospace,Menlo,Consolas,monospace}
  .pc{color:var(--muted);font-variant-numeric:tabular-nums}
  svg{display:block;max-width:100%;height:auto}
  .pt{cursor:pointer}
  .pt:hover{stroke:#16213a;stroke-width:2}
  .ax{stroke:#c9d2e3;stroke-width:1}
  .axlab{font-size:11px;fill:var(--muted)}
  .gl{stroke:#eef1f6;stroke-width:1}
  table{border-collapse:collapse;width:100%;font-size:.82rem}
  th,td{padding:.35rem .5rem;text-align:left;border-bottom:1px solid var(--soft);
    vertical-align:top}
  th{color:var(--muted);font-weight:600;width:48%}
  .pill{display:inline-block;padding:.12rem .6rem;border-radius:999px;
    font-weight:700;font-size:.78rem;color:#fff}
  .hint{color:var(--muted);font-size:.8rem;margin:.2rem 0 .8rem}
  .btn{background:var(--teal);color:#fff;border:0;border-radius:8px;
    padding:.4rem .9rem;font-size:.82rem;font-weight:600;cursor:pointer}
  .btn:hover{background:#0b7b71}
  .grid2{display:grid;grid-template-columns:1fr 1fr;gap:1rem}
  @media(max-width:1100px){.grid2{grid-template-columns:1fr}}
  footer{color:var(--muted);font-size:.76rem;padding:0 1.5rem 2rem}
  /* The verdict column was being squeezed to a few characters wide while
     the family column took the room; its container scrolls, so give the
     table a floor and keep the numbers on one line. */
  #lintab{min-width:1080px}
  #lintab th,#lintab td{white-space:nowrap}
  #lintab th:nth-child(2),#lintab td:nth-child(2),
  #lintab th:last-child,#lintab td:last-child{white-space:normal}
  #lintab th:last-child,#lintab td:last-child{min-width:230px}
</style>
</head>
<body>
<header>
  <h1>Mixed-infection screen</h1>
  <div class="sub">@@N@@ samples &middot; @@RULE@@</div>
  <div class="tallies">
    <span class="tally">PASS @@NPASS@@</span>
    <span class="tally">FLAG @@NFLAG@@ &middot; for review</span>
  </div>
</header>

<div class="layout">
  <div class="panel">
    <h2>Samples</h2>
    <input id="q" placeholder="filter by name or status">
    <ul id="list"></ul>
  </div>

  <div>
    <div class="panel" style="margin-bottom:1rem">
      <h2>Count against shape</h2>
      <p class="hint">Each point is one sample. Across the shaded band the two
        alleles are near balanced, which is what two strains look like. Well
        below it the fractions sit at the detection cutoff, which is what
        mismapped reads look like. Well above it a minority population carries
        the other allele. Click a point.</p>
      <div id="scatter"></div>
    </div>
    <div class="panel" id="detail"></div>

    <div class="panel" style="margin-top:1rem">
      <h2>Sub-lineage call and what it rests on, every sample</h2>
      <p class="hint">TB-Profiler names a lineage from barcode SNPs and records
        every marker it checked. The count and the read percentages below are
        that record. A call on two markers is not wrong, but it is not the same
        evidence as a call on twenty, and the reported sub-lineage never said
        which it was. Markers below 90% of reads mean part of the read
        population does not carry the marker, which is what a mixture looks
        like. The spoligotype is an independent typing: the two naming systems
        do not map one to one, so compare them yourself rather than expecting
        agreement. Click a row.</p>
      <input id="lq" placeholder="filter by sample, sub-lineage or family"
             style="width:100%;padding:.4rem .6rem;border:1px solid var(--border);
                    border-radius:8px;font-size:.85rem;margin-bottom:.6rem">
      <div style="overflow:auto;max-height:60vh"><table id="lintab"></table></div>
      <p style="margin-top:.8rem"><button class="btn" onclick="saveLin()">
        Download the sub-lineage table as CSV</button></p>
    </div>
  </div>
</div>

<footer>Generated by TB-Genomica @@VERSION@@ on @@GENERATED@@. The verdict is a
screen, not a diagnosis: read it beside the lineage call and the species
screen.</footer>

<script>
const LABELS = @@LABELS@@;
const DATA   = @@DATA@@;
const META   = @@META@@;
const COLORS = @@COLORS@@;
let sel = null;

const esc = s => String(s == null ? "" : s)
  .replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;")
  .replace(/"/g,"&quot;");

/* ---------------------------------------------------- sample list --- */
function drawList() {
  const q = document.getElementById("q").value.trim().toLowerCase();
  const ul = document.getElementById("list");
  ul.innerHTML = "";
  DATA.filter(d => !q || d.s.toLowerCase().includes(q) ||
                    d.st.toLowerCase().includes(q))
      .forEach(d => {
    const li = document.createElement("li");
    if (sel === d.s) li.className = "sel";
    li.innerHTML = '<span class="dot" style="background:' + COLORS[d.st] +
      '"></span><span class="nm">' + esc(d.s) +
      '</span><span class="pc">' + d.het.toFixed(2) + '%</span>';
    li.onclick = () => select(d.s);
    ul.appendChild(li);
  });
}

/* -------------------------------------------------------- scatter --- */
const W = 760, H = 420, M = {t: 14, r: 18, b: 44, l: 58};
function niceStep(span, want) {
  const raw = span / want;
  const mag = Math.pow(10, Math.floor(Math.log10(raw)));
  for (const m of [1, 2, 2.5, 5, 10]) if (raw <= m * mag) return m * mag;
  return 10 * mag;
}
function sx(v, maxx) { return M.l + (v / maxx) * (W - M.l - M.r); }
function sy(v)       { return H - M.b - v * (H - M.t - M.b); }

function drawScatter() {
  const maxx = Math.max(10, Math.ceil(Math.max(...DATA.map(d => d.het)) / 10) * 10);
  let p = '<svg viewBox="0 0 ' + W + ' ' + H + '" role="img">';
  /* the balanced band */
  p += '<rect x="' + M.l + '" y="' + sy(0.75) + '" width="' + (W - M.l - M.r) +
       '" height="' + (sy(0.25) - sy(0.75)) + '" fill="#4C78A8" opacity="0.07"/>';
  p += '<text x="' + (W - M.r - 4) + '" y="' + (sy(0.75) + 14) +
       '" text-anchor="end" font-size="10" fill="#4C78A8">balanced: two strains</text>';
  /* gridlines and ticks */
  for (let i = 0; i <= 5; i++) {
    const v = i / 5, y = sy(v);
    p += '<line class="gl" x1="' + M.l + '" y1="' + y + '" x2="' + (W - M.r) + '" y2="' + y + '"/>';
    p += '<text class="axlab" x="' + (M.l - 8) + '" y="' + (y + 4) + '" text-anchor="end">' +
         v.toFixed(1) + '</text>';
  }
  /* ticks on round numbers: maxx/7 gave 0 3 6 9 11 14 17 20 */
  const step = niceStep(maxx, 7);
  for (let v = 0; v <= maxx + 1e-9; v += step) {
    p += '<text class="axlab" x="' + sx(v, maxx) + '" y="' + (H - M.b + 16) +
         '" text-anchor="middle">' + (+v.toFixed(2)) + '</text>';
  }
  /* the threshold actually in force */
  if (META.fail_x != null) {
    const x = sx(META.fail_x, maxx);
    p += '<line x1="' + x + '" y1="' + M.t + '" x2="' + x + '" y2="' + (H - M.b) +
         '" stroke="#D7301F" stroke-dasharray="5 4" stroke-width="1.2"/>';
  }
  p += '<line class="ax" x1="' + M.l + '" y1="' + (H - M.b) + '" x2="' + (W - M.r) +
       '" y2="' + (H - M.b) + '"/>';
  p += '<line class="ax" x1="' + M.l + '" y1="' + M.t + '" x2="' + M.l + '" y2="' + (H - M.b) + '"/>';
  p += '<text class="axlab" x="' + (M.l + (W - M.l - M.r) / 2) + '" y="' + (H - 8) +
       '" text-anchor="middle">Heterozygous sites (% of usable)</text>';
  p += '<text class="axlab" transform="translate(14,' + (M.t + (H - M.t - M.b) / 2) +
       ') rotate(-90)" text-anchor="middle">Median allele fraction of those sites</text>';
  /* points, the flagged ones last so they sit on top */
  DATA.slice().sort((a, b) => (a.st === "PASS" ? 0 : 1) - (b.st === "PASS" ? 0 : 1))
      .forEach(d => {
    p += '<circle class="pt" data-s="' + esc(d.s) + '" cx="' + sx(d.het, maxx) +
         '" cy="' + sy(d.af) + '" r="' + (sel === d.s ? 8 : 5) + '" fill="' +
         COLORS[d.st] + '" stroke="' + (sel === d.s ? "#16213a" : "#33394A") +
         '" stroke-width="' + (sel === d.s ? 2 : 0.6) + '"><title>' + esc(d.s) +
         '\\n' + d.het.toFixed(2) + '% het, median AF ' + d.af.toFixed(3) +
         '</title></circle>';
  });
  p += '</svg>';
  const box = document.getElementById("scatter");
  box.innerHTML = p;
  box.querySelectorAll(".pt").forEach(c =>
    c.onclick = () => select(c.getAttribute("data-s")));
}

/* ------------------------------------------- one sample's evidence --- */
function histSvg(hist) {
  const w = 360, h = 150, m = {t: 10, r: 10, b: 30, l: 34};
  const max = Math.max(1, ...hist);
  let p = '<svg viewBox="0 0 ' + w + ' ' + h + '">';
  p += '<rect x="' + (m.l + (w - m.l - m.r) * 0.25) + '" y="' + m.t + '" width="' +
       ((w - m.l - m.r) * 0.5) + '" height="' + (h - m.t - m.b) +
       '" fill="#4C78A8" opacity="0.07"/>';
  hist.forEach((c, i) => {
    const bw = (w - m.l - m.r) / 20;
    const bh = (c / max) * (h - m.t - m.b);
    p += '<rect x="' + (m.l + i * bw + 0.6) + '" y="' + (h - m.b - bh) +
         '" width="' + (bw - 1.2) + '" height="' + bh + '" fill="#4C78A8"><title>' +
         (i / 20).toFixed(2) + '-' + ((i + 1) / 20).toFixed(2) + ': ' + c +
         ' site(s)</title></rect>';
  });
  p += '<line class="ax" x1="' + m.l + '" y1="' + (h - m.b) + '" x2="' + (w - m.r) +
       '" y2="' + (h - m.b) + '"/>';
  [0, 0.25, 0.5, 0.75, 1].forEach(v => {
    const x = m.l + v * (w - m.l - m.r);
    p += '<text class="axlab" x="' + x + '" y="' + (h - m.b + 14) +
         '" text-anchor="middle">' + v + '</text>';
  });
  p += '<text class="axlab" x="' + (m.l + (w - m.l - m.r) / 2) + '" y="' + (h - 2) +
       '" text-anchor="middle">Allele fraction</text>';
  p += '<text class="axlab" x="' + (m.l - 6) + '" y="' + (m.t + 10) +
       '" text-anchor="end">' + max + '</text>';
  p += '</svg>';
  return p;
}

function select(name) {
  sel = name;
  drawList(); drawScatter();
  const d = DATA.find(x => x.s === name);
  const box = document.getElementById("detail");
  if (!d) { box.innerHTML = ""; return; }

  let rows = "";
  LABELS.forEach(([k, lab]) => {
    if (d.f[k] === undefined || d.f[k] === "") return;
    let v = esc(d.f[k]);
    rows += "<tr><th>" + esc(lab) + "</th><td>" + v + "</td></tr>";
  });

  let dr = '<p class="hint">No heterozygous site inside a resistance gene.</p>';
  if (d.dr.length) {
    dr = '<table><tr><th style="width:auto">Gene</th><th>Position</th>' +
         '<th>Change</th><th>Allele fraction</th><th>Depth</th></tr>' +
         d.dr.map(x => "<tr><td>" + esc(x.g) + "</td><td>" + esc(x.p) + "</td><td>" +
           esc(x.r) + " to " + esc(x.a) + "</td><td>" + esc(x.af) + "</td><td>" +
           esc(x.dp) + "</td></tr>").join("") + "</table>";
  }

  box.innerHTML =
    '<h2>' + esc(d.s) + '</h2>' +
    '<div class="grid2"><div><table>' + rows + '</table></div>' +
    '<div><h2 style="margin-top:0">Allele fractions of its heterozygous sites</h2>' +
    '<p class="hint">Two strains at ratio p put a mode near p. Mismapped reads ' +
    'pile up at the left-hand cutoff.</p>' + histSvg(d.hist) +
    '<h2 style="margin-top:1rem">Heterozygous sites in resistance genes</h2>' + dr +
    '</div></div>' + linBlock(d) +
    '<p style="margin-top:1rem"><button class="btn" onclick="saveOne()">' +
    'Download this sample as CSV</button></p>';
  box.scrollIntoView({behavior: "smooth", block: "nearest"});
}

/* The sub-lineage for this one sample, level by level, so a reader can
   see where the chain of calls becomes thin. */
function linBlock(d) {
  if (!d.lv || !d.lv.length)
    return '<h2 style="margin-top:1.2rem">Sub-lineage</h2>' +
           '<p class="hint">No lineage call for this sample.</p>';
  const endNames = branchEnds(d).map(l => l.lineage);
  const body = d.lv.map(l => {
    const deep = endNames.includes(l.lineage);
    const tone = !l.n_support ? "var(--fail)"
               : (l.n_support < 5 || l.n_below_90) ? "var(--warn)" : "var(--pass)";
    return '<tr' + (deep ? ' style="background:#f4f8ff"' : '') + '>' +
      '<td style="width:auto">' + (deep ? '<strong>' : '') + esc(l.lineage) +
        (deep ? '</strong> <span style="color:var(--muted);font-size:.74rem">' +
        'final sub-lineage' + (endNames.length > 1 ?
          ((l.median_pct || 0) >= Math.max(...branchEnds(d).map(x => x.median_pct || 0))
            ? ", majority" : ", minority") : "") + '</span>' : '') + '</td>' +
      '<td>' + esc(l.family || "-") + '</td>' +
      '<td style="text-align:right">' + (l.fraction == null ? "-" : l.fraction) + '</td>' +
      '<td style="text-align:right"><span style="display:inline-block;width:9px;' +
        'height:9px;border-radius:50%;background:' + tone + ';margin-right:.35rem">' +
        '</span>' + l.n_support + '</td>' +
      '<td style="text-align:right">' + (l.median_pct == null ? "-" : l.median_pct) + '</td>' +
      '<td style="text-align:right">' + (l.min_pct == null ? "-" : l.min_pct) + '</td>' +
      '<td style="text-align:right">' + l.n_below_90 + '</td>' +
      '<td style="text-align:right">' + (l.median_depth == null ? "-" : l.median_depth) +
      '</td></tr>';
  }).join("");
  return '<h2 style="margin-top:1.2rem">Sub-lineage, level by level</h2>' +
    '<p class="hint">Each row is one level of the same call, from the main ' +
    'lineage down. Markers are the barcode SNPs TB-Profiler checked; the ' +
    'percentages are how much of the read population carried them. ' +
    '<strong>' + esc(d.lvv || "") + '</strong></p>' +
    '<table><tr><th style="width:auto">Level</th><th>Family</th>' +
    '<th style="text-align:right">Fraction</th><th style="text-align:right">Markers</th>' +
    '<th style="text-align:right">Median %</th><th style="text-align:right">Min %</th>' +
    '<th style="text-align:right">&lt;90%</th>' +
    '<th style="text-align:right">Read depth</th></tr>' + body + '</table>' +
    '<p class="hint" style="margin-top:.6rem">Spoligotype for comparison: ' +
    esc(d.spf || "not typed") + (d.sps ? ' (SIT ' + esc(d.sps) + ')' : '') +
    '. An independent typing of the same isolate; the two systems do not map ' +
    'one to one.</p>';
}

function saveOne() {
  const d = DATA.find(x => x.s === sel);
  if (!d) return;
  const q = v => '"' + String(v == null ? "" : v).replace(/"/g, '""') + '"';
  let out = "Field,Value\\n";
  LABELS.forEach(([k, lab]) => {
    if (d.f[k] !== undefined && d.f[k] !== "")
      out += q(lab) + "," + q(d.f[k]) + "\\n";
  });
  out += "\\nAllele fraction bin,Heterozygous sites\\n";
  d.hist.forEach((c, i) => {
    out += q((i / 20).toFixed(2) + "-" + ((i + 1) / 20).toFixed(2)) + "," + c + "\\n";
  });
  if (d.dr.length) {
    out += "\\nGene,Position,Ref,Alt,Allele fraction,Depth\\n";
    d.dr.forEach(x => {
      out += [x.g, x.p, x.r, x.a, x.af, x.dp].map(q).join(",") + "\\n";
    });
  }
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([out], {type: "text/csv"}));
  a.download = d.s + "_mixed_infection.csv";
  a.click();
  URL.revokeObjectURL(a.href);
}

/* ------------------------------------- sub-lineage, every sample --- */
function branchEnds(d) {
  if (!d.lv || !d.lv.length) return [];
  const names = d.lv.map(l => l.lineage);
  return d.lv.filter(l =>
    !names.some(o => o !== l.lineage && o.startsWith(l.lineage + ".")));
}
/* Grade the weakest branch: with two lineages called, the better
   evidenced one must not speak for both. */
function deepest(d) {
  const e = branchEnds(d);
  if (!e.length) return null;
  return e.slice().sort((a, b) => (a.n_support || 0) - (b.n_support || 0))[0];
}

/* Amber where the evidence is thin or split, red where there is none.
   This grades the evidence, never the lineage itself. */
function supportTone(d) {
  const x = deepest(d);
  if (!x || !x.n_support) return "var(--fail)";
  if (x.n_support < 5 || x.n_below_90) return "var(--warn)";
  return "var(--pass)";
}

function drawLin() {
  const q = (document.getElementById("lq").value || "").trim().toLowerCase();
  const rowsHtml = DATA.filter(d => d.lv && d.lv.length)
    .filter(d => !q || d.s.toLowerCase().includes(q) ||
                 (d.sub || "").toLowerCase().includes(q) ||
                 ((deepest(d) || {}).family || "").toLowerCase().includes(q))
    .sort((a, b) => {
      const A2 = deepest(a) || {}, B2 = deepest(b) || {};
      return (A2.n_support || 0) - (B2.n_support || 0);   /* weakest first */
    })
    .map(d => {
      const x = deepest(d) || {};
      /* majority first: a lineage's own markers are carried by about
         that strain's share of the reads */
      const ends = branchEnds(d).slice()
        .sort((a, b) => (b.median_pct || 0) - (a.median_pct || 0));
      /* one chain per branch, so two lineages do not interleave */
      const chain = (ends.length ? ends : [{lineage: ""}]).map(e =>
        d.lv.filter(l => e.lineage === l.lineage ||
                         e.lineage.startsWith(l.lineage + "."))
            .map(l => esc(l.lineage)).join(" &rarr; ")
      ).filter(Boolean).join(" &nbsp;|&nbsp; ");
      const sub = ends.length ? ends.map(l => esc(l.lineage)).join("; ")
                              : esc(d.sub || "-");
      return '<tr data-s="' + esc(d.s) + '" style="cursor:pointer">' +
        '<td style="font-family:ui-monospace,Menlo,monospace">' + esc(d.s) + '</td>' +
        '<td>' + (ends.length ? ends.map((l, i) =>
            '<div><strong>' + esc(l.lineage) + '</strong> ' +
            '<span style="color:var(--muted);font-size:.76rem">' +
            (l.median_pct == null ? "?" : l.median_pct) + '% of reads' +
            (l.median_depth == null ? "" : ", depth " + l.median_depth) +
            '</span>' + (ends.length > 1 ?
              ' <span style="font-size:.7rem;font-weight:700;color:' +
              (i === 0 ? "var(--navy)" : "var(--fail)") + '">' +
              (i === 0 ? "majority" : "minority") + '</span>' : '') +
            '</div>').join("") : '<strong>-</strong>') +
          '<div style="color:var(--muted);font-size:.72rem;margin-top:.2rem">' +
          'all levels: ' + chain + '</div></td>' +
        '<td>' + esc(x.family || "-") + '</td>' +
        '<td style="text-align:right"><span style="display:inline-block;width:9px;' +
          'height:9px;border-radius:50%;background:' + supportTone(d) +
          ';margin-right:.35rem"></span>' + (x.n_support == null ? "-" : x.n_support) + '</td>' +
        '<td style="text-align:right">' + (x.median_pct == null ? "-" : x.median_pct) + '</td>' +
        '<td style="text-align:right">' + (x.min_pct == null ? "-" : x.min_pct) + '</td>' +
        '<td style="text-align:right">' + (x.n_below_90 == null ? "-" : x.n_below_90) + '</td>' +
        '<td>' + esc(d.spf || "-") + (d.sps ? " (SIT " + esc(d.sps) + ")" : "") + '</td>' +
        '<td style="font-size:.76rem">' + esc(d.lvv || "") + '</td></tr>';
    }).join("");
  const t = document.getElementById("lintab");
  t.innerHTML =
    '<tr><th style="width:auto">Sample</th><th>Sub-lineage (chain of calls)</th>' +
    '<th>Family</th><th style="text-align:right">Markers</th>' +
    '<th style="text-align:right">Median %</th><th style="text-align:right">Min %</th>' +
    '<th style="text-align:right">&lt;90%</th><th>Spoligotype</th>' +
    '<th>What the deepest call rests on</th></tr>' + rowsHtml;
  t.querySelectorAll("tr[data-s]").forEach(tr =>
    tr.onclick = () => select(tr.getAttribute("data-s")));
}

function saveLin() {
  const q = v => '"' + String(v == null ? "" : v).replace(/"/g, '""') + '"';
  let out = ["Sample", "Lineage", "Depth", "Family", "Fraction",
             "Supporting_markers", "Median_marker_pct", "Min_marker_pct",
             "Markers_below_90pct", "Is_deepest_call", "Spoligotype_family",
             "Spoligotype_SIT", "Evidence_for_deepest_call"].join(",") + "\\n";
  DATA.filter(d => d.lv && d.lv.length).forEach(d => {
    const mx = Math.max(...d.lv.map(l => l.depth));
    d.lv.forEach(l => {
      out += [d.s, l.lineage, l.depth, l.family, l.fraction, l.n_support,
              l.median_pct, l.min_pct, l.n_below_90,
              l.depth === mx ? "yes" : "no", d.spf, d.sps,
              l.depth === mx ? d.lvv : ""].map(q).join(",") + "\\n";
    });
  });
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([out], {type: "text/csv"}));
  a.download = "lineage_support.csv";
  a.click();
  URL.revokeObjectURL(a.href);
}

document.getElementById("lq").oninput = drawLin;
document.getElementById("q").oninput = drawList;
drawList();
drawScatter();
drawLin();
select(DATA.length ? DATA[0].s : null);
</script>
</body>
</html>
"""
