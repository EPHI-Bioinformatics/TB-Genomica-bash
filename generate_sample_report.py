#!/usr/bin/env python3
"""
generate_sample_report.py — one self-contained HTML (+ PDF) report per sample.

Synthesises the coverage-gate verdict, the lineage/resistance calls with
cross-caller concordance, and every QC screen's result (species screen,
mixed infection, heteroresistance) into one page per sample, plus an index.

Every input is optional: a missing or empty file simply leaves its section
marked "not available", exactly as in the Nextflow process this mirrors.
PDF rendering via weasyprint is best-effort — if it is not importable the
HTML is still written.

Standard library only (weasyprint is used only when present).
"""
import argparse
import csv
import html
import os
import re
import sys
from collections import OrderedDict, defaultdict

STATUS_ORDER = {"FAIL": 0, "REJECTED": 0, "WARN": 1, "PASS": 2, "": 3}


# ----------------------------------------------------------------- input ---
def read_table(path):
    """CSV or TSV -> (fieldnames, rows). Missing/empty/placeholder -> ([], [])."""
    if not path or path in ("[]", "null", "NO_FILE") or not os.path.isfile(path):
        return [], []
    if os.path.getsize(path) == 0:
        return [], []
    with open(path, newline="", encoding="utf-8-sig", errors="replace") as fh:
        head = fh.read(16384)
        fh.seek(0)
        delim = "\t" if head.count("\t") > head.count(",") else ","
        rd = csv.DictReader(fh, delimiter=delim)
        return (rd.fieldnames or []), list(rd)


def pick(fields, candidates):
    lower = {str(f).strip().lower(): f for f in fields}
    for c in candidates:
        if c in lower:
            return lower[c]
    return None


def clean_sample(s):
    return re.sub(r"(\.results)+$", "", str(s or "").strip())


def index_by_sample(fields, rows, keys=("sample", "sample_id", "isolate", "id",
                                        "seq_id", "strain")):
    col = pick(fields, keys)
    out = {}
    if not col:
        return out
    for r in rows:
        s = clean_sample(r.get(col, ""))
        if s:
            out[s] = r
    return out



def _main_lineage(text):
    """'lineage4.3.4.2' / 'L4.3' / '4.3' -> 'L4'; '' when not a lineage call."""
    t = (text or "").strip()
    if not t or t.upper() in ("NA", "N/A", "NONE", "-"):
        return ""
    m = re.search(r"(?:lineage|\bL)\s*\.?\s*(\d+)", t, re.I)
    if m:
        return "L" + m.group(1)
    m = re.match(r"\s*(\d+)", t)
    return "L" + m.group(1) if m else ""



_CALLISH = {"r", "s", "u", "na", "n/a", "-", "", "resistant", "susceptible",
            "uncertain", "not reportable", "low-level", "r(low)", "s(nr)",
            "r(low-level)", "none"}


def _is_mutation(text):
    """A mutation string, not merely a susceptibility call echoed back."""
    return (text or "").strip().lower() not in _CALLISH


def group_by_sample(fields, rows, keys=("sample", "sample_id", "isolate", "id")):
    col = pick(fields, keys)
    out = defaultdict(list)
    if not col:
        return out
    for r in rows:
        s = clean_sample(r.get(col, ""))
        if s:
            out[s].append(r)
    return out


# ------------------------------------------------------------------ html ---
def esc(v):
    return html.escape("" if v is None else str(v))


CSS = r"""

  :root {
    --navy-900: #0a1f3d; --navy-800: #123059; --navy-700: #1b4a86;
    --teal: #0f9b8e; --teal-dark: #0b7b71; --teal-bg: #e6f7f5;
    --bg: #f4f6fb; --card: #ffffff; --border: #e3e8f2; --border-soft: #edf1f8;
    --text: #16213a; --muted: #667085; --muted-soft: #94a0b8;
    --green: #157a4a; --green-bg: #e6f8ee;
    --red: #b3261e; --red-bg: #fcebe9;
    --amber: #92650a; --amber-bg: #fdf3dc;
    --gray-bg: #eef1f6;
    --radius-lg: 16px; --radius-md: 10px;
    --shadow-sm: 0 1px 2px rgba(10,31,61,.05);
    --shadow-md: 0 2px 6px rgba(10,31,61,.06), 0 10px 24px -6px rgba(10,31,61,.12);
  }
  * { box-sizing: border-box; }
  html { -webkit-text-size-adjust: 100%; }
  body {
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    background: var(--bg); color: var(--text); margin: 0; padding: 0 0 3rem; line-height: 1.55;
    font-feature-settings: "tnum" 1, "cv11" 1; -webkit-font-smoothing: antialiased;
  }
  .page { max-width: 1040px; margin: 0 auto; padding: 0 1.5rem; }
  a { color: var(--teal-dark); text-decoration: none; }
  a:hover { text-decoration: underline; }
  h1, h2, h3 { font-family: inherit; }
  table { border-collapse: collapse; width: 100%; font-size: .87rem; }
  th, td { padding: .6rem .75rem; text-align: left; border-bottom: 1px solid var(--border-soft); vertical-align: top; }
  thead th, table > tr:first-child th {
    background: var(--gray-bg); font-weight: 700; color: var(--navy-800);
    white-space: nowrap; font-size: .74rem; text-transform: uppercase; letter-spacing: .04em;
    border-bottom: 1px solid var(--border);
  }
  tbody tr:nth-child(even), table > tr:nth-child(even) { background: #fafbfd; }
  tbody tr:hover, table > tr:hover { background: var(--teal-bg); }
  .table-scroll { overflow-x: auto; border-radius: var(--radius-md); border: 1px solid var(--border); }
  .table-scroll table { border: none; }
  table.kv th {
    width: 240px; background: transparent; color: var(--muted); font-weight: 600;
    text-transform: none; letter-spacing: 0; font-size: .87rem; border-bottom: 1px solid var(--border-soft);
  }
  table.kv tr:last-child th, table.kv tr:last-child td { border-bottom: none; }
  .muted { color: var(--muted); font-style: italic; }
  code {
    background: var(--gray-bg); border: 1px solid var(--border); border-radius: 5px;
    padding: .12rem .4rem; font-size: .8rem; font-family: ui-monospace, "SF Mono", Menlo, Consolas, monospace;
  }
  .pill {
    display: inline-flex; align-items: center; gap: .3rem; padding: .2rem .65rem .2rem .5rem;
    border-radius: 999px; font-size: .78rem; font-weight: 700; line-height: 1.4; white-space: nowrap;
    border: 1px solid transparent;
  }
  .pill::before { font-size: .75em; line-height: 1; }
  .pill-R { background: var(--red-bg); color: var(--red); border-color: rgba(179,38,30,.15); }
  .pill-R::before { content: "\2717"; }
  .pill-S { background: var(--green-bg); color: var(--green); border-color: rgba(21,122,74,.15); }
  .pill-S::before { content: "\2713"; }
  .pill-U, .pill-NA {
    background: var(--gray-bg); color: var(--muted); font-weight: 600; font-style: italic;
    border-color: var(--border);
  }
  .pill-U::before, .pill-NA::before { content: "\2013"; font-style: normal; }
  .pill-agree-FULL_AGREE { background: var(--green-bg); color: var(--green); border-color: rgba(21,122,74,.15); }
  .pill-agree-FULL_AGREE::before { content: "\2713"; }
  .pill-agree-DISCORDANT { background: var(--red-bg); color: var(--red); border-color: rgba(179,38,30,.15); }
  .pill-agree-DISCORDANT::before { content: "\2717"; }
  .pill-agree-PARTIAL { background: var(--amber-bg); color: var(--amber); border-color: rgba(146,101,10,.15); }
  .pill-agree-PARTIAL::before { content: "\2248"; }
  .pill-agree-NA { background: var(--gray-bg); color: var(--muted); font-weight: 600; font-style: italic; border-color: var(--border); }
  .pill-agree-NA::before { content: "\2013"; font-style: normal; }
  .drug-name { font-weight: 700; color: var(--navy-900); }
  .flag-CLONAL, .flag-present { color: var(--green); font-weight: 600; }
  .flag-POSSIBLE_MIXED, .flag-CLOSE_RELATIVE { color: var(--amber); font-weight: 700; }
  .flag-POSSIBLE_DUPLICATE { color: var(--red); font-weight: 700; }
  .verdict-PASS { color: var(--green); font-weight: 700; }
  .verdict-FAIL { color: var(--red); font-weight: 700; }

  /* -- icon badges on section/card headings ------------------------- */
  .icon-badge {
    display: inline-flex; align-items: center; justify-content: center; flex: none;
    width: 1.9rem; height: 1.9rem; border-radius: 9px;
  }
  .icon-badge svg { width: 1.05rem; height: 1.05rem; }
  .tone-blue   .icon-badge { background: #e7f0fe; color: #1d5fd6; }
  .tone-teal   .icon-badge { background: var(--teal-bg); color: var(--teal-dark); }
  .tone-navy   .icon-badge { background: #e9edf8; color: var(--navy-700); }
  .tone-amber  .icon-badge { background: var(--amber-bg); color: var(--amber); }
  .tone-slate  .icon-badge { background: var(--gray-bg); color: var(--muted); }

  /* -- verdict pill in an index/summary table ------------------------ */
  .verdict-pill {
    display: inline-flex; align-items: center; gap: .35rem; padding: .22rem .7rem;
    border-radius: 999px; font-weight: 700; font-size: .82rem;
  }
  .verdict-pill svg { width: .95em; height: .95em; flex: none; }
  .verdict-pill.ok   { background: var(--green-bg); color: var(--green); }
  .verdict-pill.fail { background: var(--red-bg); color: var(--red); }
  .verdict-pill.unk  { background: var(--gray-bg); color: var(--muted); }

  header.hero {
    position: relative; overflow: hidden;
    background:
      radial-gradient(1100px 420px at 85% -10%, rgba(15,155,142,.35), transparent 60%),
      linear-gradient(135deg, var(--navy-900) 0%, var(--navy-800) 55%, var(--navy-700) 100%);
    color: #fff; padding: 2.4rem 1.5rem 4.8rem; margin-bottom: -3.2rem;
  }
  header.hero .hero-inner { max-width: 1040px; margin: 0 auto; position: relative; z-index: 1; }
  header.hero .eyebrow {
    text-transform: uppercase; letter-spacing: .12em; font-size: .72rem; opacity: .78; font-weight: 700;
    display: flex; align-items: center; gap: .45rem;
  }
  header.hero .eyebrow .dash { display: inline-block; width: 1.1rem; height: 2px; background: var(--teal); }
  header.hero h1 { margin: .35rem 0 0; font-size: 2rem; font-weight: 800; letter-spacing: -.015em; }
  .verdict-badge {
    background: #fff; color: var(--text); display: inline-flex; align-items: center; gap: .5rem;
    padding: .5rem 1.1rem .5rem .8rem; border-radius: 999px; font-weight: 700; margin-top: 1.1rem;
    box-shadow: var(--shadow-md); font-size: .92rem;
  }
  .verdict-badge .badge-icon { width: 1.3rem; height: 1.3rem; display: inline-flex; }
  .verdict-badge .badge-icon svg { width: 100%; height: 100%; }
  .verdict-badge.PASS { color: var(--green); }
  .verdict-badge.FAIL { color: var(--red); }
  .verdict-badge.UNKNOWN { color: var(--muted); }
  .stats-grid {
    display: grid; grid-template-columns: repeat(auto-fit, minmax(155px, 1fr));
    gap: .8rem; margin-top: 1.5rem;
  }
  .stat {
    background: rgba(255,255,255,.08); border: 1px solid rgba(255,255,255,.16); border-radius: var(--radius-md);
    padding: .75rem .9rem; display: flex; align-items: flex-start; gap: .6rem;
  }
  .stat .stat-icon {
    width: 1.7rem; height: 1.7rem; flex: none; border-radius: 8px; margin-top: .05rem;
    background: rgba(15,155,142,.28); display: flex; align-items: center; justify-content: center;
  }
  .stat .stat-icon svg { width: 1rem; height: 1rem; }
  .stat .label { font-size: .66rem; text-transform: uppercase; letter-spacing: .06em; opacity: .78; }
  .stat .value { font-size: 1.12rem; font-weight: 800; margin-top: .15rem; letter-spacing: -.01em; }
  .quicknav {
    display: flex; flex-wrap: wrap; gap: .5rem; margin-top: 1.6rem; padding-top: 1.3rem;
    border-top: 1px solid rgba(255,255,255,.14);
  }
  .quicknav a {
    color: rgba(255,255,255,.88); background: rgba(255,255,255,.08); border: 1px solid rgba(255,255,255,.16);
    padding: .3rem .8rem; border-radius: 999px; font-size: .78rem; font-weight: 600; text-decoration: none;
  }
  .quicknav a:hover { background: rgba(255,255,255,.18); text-decoration: none; }
  section.card {
    background: var(--card); border: 1px solid var(--border); border-radius: var(--radius-lg);
    box-shadow: var(--shadow-md); padding: 1.5rem 1.7rem; margin: 1.5rem 0; position: relative; z-index: 1;
    scroll-margin-top: 1.2rem;
  }
  section.card:first-of-type { margin-top: 0; }
  section.card h2 {
    margin: 0 0 1.2rem; font-size: 1.05rem; color: var(--navy-900); font-weight: 750;
    display: flex; align-items: center; gap: .7rem; letter-spacing: -.005em;
  }
  .res-summary { display: flex; flex-wrap: wrap; gap: .5rem; margin: 0 0 1.1rem; }
  .chip {
    background: var(--gray-bg); color: var(--navy-800); font-size: .8rem; font-weight: 700;
    padding: .32rem .75rem; border-radius: 999px; border: 1px solid var(--border);
  }
  .chip-r { background: var(--red-bg); color: var(--red); border-color: rgba(179,38,30,.15); }
  .chip-d { background: var(--amber-bg); color: var(--amber); border-color: rgba(146,101,10,.15); }
  footer {
    max-width: 1040px; margin: 2.2rem auto 0; padding: 1.2rem 1.5rem 0; color: var(--muted-soft);
    font-size: .78rem; border-top: 1px solid var(--border-soft); letter-spacing: .01em;
  }
  @media (max-width: 560px) {
    header.hero h1 { font-size: 1.6rem; }
    section.card { padding: 1.2rem 1.15rem; }
  }
  /* -- added: detailed heteroresistance ----------------------------- */
  .af-bar { display:inline-block; width:62px; height:7px; border-radius:4px;
            background: var(--gray-bg); vertical-align:middle; margin-right:.4rem;
            overflow:hidden; border:1px solid var(--border); }
  .af-bar > i { display:block; height:100%; background: var(--amber); }
  .subhead { margin:1.3rem 0 .6rem; font-size:.84rem; font-weight:750;
             color: var(--navy-800); text-transform:uppercase; letter-spacing:.05em; }
  .subhead:first-of-type { margin-top:0; }

  /* -- mutation links, single-caller flag, legend -------------------- */
  a.mut-link { text-decoration: none; }
  a.mut-link code { border-color: #cfdcf3; }
  a.mut-link:hover code { background: var(--teal-bg); border-color: var(--teal); }
  sup.mut-flag { color: var(--amber); font-weight: 800; margin-left: .08rem; }
  p.mut-legend { font-style: normal; font-size: .78rem; margin: .7rem 0 0;
                 color: var(--muted); }
  p.mut-legend code { font-size: .74rem; }
  code.spol { font-size: .76rem; letter-spacing: .04em; word-break: break-all; }
  /* one mutation and its dagger stay together and never split across
     lines; a cell breaks between mutations, at the "; " separator */
  .mut-item { display: inline-block; }


"""


# ----------------------------------------------------------- print / pdf ---
# A4 portrait rendering for weasyprint (and for Ctrl-P in a browser).
#
# Two things force a separate print sheet rather than reusing the screen CSS:
#
#   1. weasyprint has no CSS-grid support, so `.stats-grid` collapses to six
#      full-width blocks and the hero alone fills page 1.
#   2. The screen layout is built for a 1040px column.  A4 minus margins is
#      ~190mm (~718px), so the drug tables overflow the page box and the three
#      mutation columns are clipped off the right edge -- silently, with no
#      scrollbar to hint that anything is missing.
#
# Everything below therefore uses inline-block and table layout only (no grid,
# no flex), so it renders the same on old and new weasyprint alike.
PRINT_CSS = r"""
@media print {
  @page {
    size: A4 portrait;
    margin: 11mm 10mm 13mm;
    @bottom-left  { content: "TB-Genomica sample report: " string(doctitle);
                    font-family: Helvetica, Arial, sans-serif;
                    font-size: 6.6pt; color: #94a0b8; }
    @bottom-right { content: "page " counter(page) " of " counter(pages);
                    font-family: Helvetica, Arial, sans-serif;
                    font-size: 6.6pt; color: #94a0b8; }
  }

  /* -- page box ---------------------------------------------------- */
  html, body { background: #fff; }
  body { font-size: 8.4pt; line-height: 1.42; padding: 0; margin: 0;
         print-color-adjust: exact; -webkit-print-color-adjust: exact; }
  .page { max-width: none; width: 100%; padding: 0; margin: 0; }
  a { color: var(--teal-dark); text-decoration: none; }

  /* -- hero: a banner, not a full page ----------------------------- */
  header.hero {
    padding: 7mm 8mm 6mm; margin: 0 0 4mm; border-radius: 12px;
    break-inside: avoid; break-after: avoid;
  }
  header.hero .hero-inner { max-width: none; }
  header.hero .eyebrow { display: block; font-size: 6.2pt; }
  header.hero .eyebrow .dash { display: none; }
  header.hero h1 { font-size: 17pt; margin: .2rem 0 0;
                   string-set: doctitle content(text); }
  .verdict-badge { margin-top: .55rem; padding: .3rem .8rem; font-size: 8pt;
                   box-shadow: none; }
  .verdict-badge .badge-icon { width: .95rem; height: .95rem;
                               vertical-align: middle; }

  /* six stat cards as two rows of three, without grid */
  .stats-grid { display: block; margin-top: .75rem; font-size: 0; }
  .stats-grid .stat {
    display: inline-block; vertical-align: top; width: 32.4%;
    margin: 0 1.4% 1.4% 0; padding: .4rem .5rem; font-size: 7pt;
    break-inside: avoid;
  }
  .stats-grid .stat:nth-child(3n) { margin-right: 0; }
  .stat .stat-icon { display: inline-block; vertical-align: top;
                     width: 1.25rem; height: 1.25rem; border-radius: 6px;
                     text-align: center; }
  .stat .stat-icon svg { width: .78rem; height: .78rem; margin-top: .22rem; }
  .stat > div { display: inline-block; vertical-align: top;
                width: 78%; padding-left: .35rem; }
  .stat .label { font-size: 5.6pt; }
  .stat .value { font-size: 8.4pt; margin-top: .05rem; }

  /* quicknav: real internal links in the PDF, so keep them, compactly */
  .quicknav { display: block; margin-top: .85rem; padding-top: .7rem; }
  .quicknav a { display: inline-block; margin: 0 .25rem .25rem 0;
                padding: .14rem .5rem; font-size: 6.4pt; }

  /* -- cards -------------------------------------------------------- */
  section.card {
    padding: 4.5mm 5mm; margin: 0 0 3.5mm; border-radius: 10px;
    box-shadow: none; border: 1px solid var(--border);
    break-inside: avoid;
  }
  /* a card holding a long table has to be allowed to split */
  section.card#first-line, section.card#second-line,
  section.card#heteroresistance-detail,
  section.card#mutation-details { break-inside: auto; }
  /* in print a link cannot be followed, so show the flag but drop the
     link colour that would read as an underline on paper */
  a.mut-link, a.mut-link code { color: inherit; }
  sup.mut-flag { font-size: 5.6pt; }
  p.mut-legend { font-size: 6.4pt; margin: .35rem 0 0; }
  section.card h2 { display: block; font-size: 9.2pt; margin: 0 0 .7rem; }
  section.card h2 .icon-badge { display: inline-block; vertical-align: middle;
                                width: 1.35rem; height: 1.35rem;
                                border-radius: 7px; text-align: center;
                                margin-right: .4rem; }
  section.card h2 .icon-badge svg { width: .78rem; height: .78rem;
                                    margin-top: .28rem; }
  .res-summary { display: block; margin-bottom: .6rem; }
  .chip { display: inline-block; margin: 0 .3rem .25rem 0;
          padding: .18rem .5rem; font-size: 6.8pt; }
  p.muted { font-size: 7.2pt; margin: .3rem 0 .55rem; }

  /* -- tables: fit the page box, never clip ------------------------- */
  .table-scroll { overflow: visible; border-radius: 8px; }
  table { font-size: 6.9pt; table-layout: fixed; width: 100%; }
  th, td { padding: .24rem .3rem; overflow-wrap: anywhere; word-break: break-word; }
  thead th, table > tr:first-child th { font-size: 5.7pt; white-space: normal;
                                        letter-spacing: .02em; padding: .22rem .22rem;
                                        overflow-wrap: normal; word-break: normal; }
  thead { display: table-header-group; }   /* repeat the header after a break */
  tfoot { display: table-footer-group; }
  tr { break-inside: avoid; }
  table.kv th { width: 38%; font-size: 7.4pt; }
  table.kv td { font-size: 7.4pt; }
  code { font-size: 6.4pt; padding: .05rem .22rem; overflow-wrap: anywhere; }
  .pill { padding: .1rem .36rem .1rem .3rem; font-size: 6.3pt; gap: .18rem;
          display: inline-block; }
  .pill::before { margin-right: .15rem; }
  .drug-name { font-size: 6.9pt; }
  .af-bar { width: 44px; height: 6px; }

  /* Mutation details has 11 columns; shared out evenly by
     table-layout:fixed each gets ~9%, too little for the text
     columns and far more than Codon needs. */
  #mutation-details col.c-mut  { width: 12%; }
  #mutation-details col.c-gene { width: 6%; }
  #mutation-details col.c-tag  { width: 9%; }
  #mutation-details col.c-type { width: 11%; }
  #mutation-details col.c-aa   { width: 15%; }
  #mutation-details col.c-cod  { width: 9%; }
  #mutation-details col.c-nt   { width: 9%; }
  #mutation-details col.c-pos  { width: 10%; }
  #mutation-details col.c-who  { width: 8%; }
  #mutation-details col.c-by   { width: 11%; }
  #mutation-details td { overflow-wrap: break-word; word-break: normal; }

  /* -- footer ------------------------------------------------------- */
  footer { margin: 3mm 0 0; padding: 2.5mm 0 0; font-size: 6.6pt;
           break-before: avoid; max-width: none; }
}
"""

CSS = CSS + PRINT_CSS


def chip(status):
    s = (status or "").strip().upper()
    cls = s if s in ("PASS", "WARN", "FAIL", "REJECTED") else "NA"
    return '<span class="chip %s">%s</span>' % (cls, esc(s or "n/a"))


def card(label, value, detail="", status=None):
    v = chip(status) if status else esc(value)
    if status and value:
        v = "%s &nbsp;%s" % (chip(status), esc(value))
    return ('<div class="card"><div class="label">%s</div>'
            '<div class="value">%s</div><div class="detail">%s</div></div>'
            % (esc(label), v, esc(detail)))


def table(headers, rows, classes=None):
    if not rows:
        return '<p class="none">Nothing to report.</p>'
    out = ["<table><thead><tr>"]
    out += ["<th>%s</th>" % esc(h) for h in headers]
    out.append("</tr></thead><tbody>")
    for i, r in enumerate(rows):
        cls = (classes or {}).get(i, "")
        out.append('<tr class="%s">' % cls)
        for cell in r:
            out.append("<td>%s</td>" % (cell if str(cell).startswith("<span")
                                        else esc(cell)))
        out.append("</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def kv(pairs):
    body = "".join("<div>%s</div><div>%s</div>" % (esc(k), esc(v)) for k, v in pairs)
    return '<div class="kv">%s</div>' % body


# ---------------------------------------------------------------- report ---
ICONS = {
    "cov": '<path d="M12 14 15.5 9"/><path d="M4.6 17a8.5 8.5 0 1 1 14.8 0"/>',
    "lin": '<path d="M6 4c0 5 12 5 12 10s-12 5-12 10"/><path d="M18 4c0 5-12 5-12 10s12 5 12 10"/><path d="M8 8h8M7.5 12h9M8 16h8"/>',
    "sub": '<circle cx="6" cy="5.5" r="2.2"/><circle cx="6" cy="18.5" r="2.2"/><circle cx="18" cy="9.5" r="2.2"/><path d="M6 7.7v8.6M6 12c4 0 6-1 6-4.5"/>',
    "dr":  '<path d="M12 3.3 19.5 6v6.2c0 4.7-3.2 7.6-7.5 8.8-4.3-1.2-7.5-4.1-7.5-8.8V6L12 3.3Z"/>',
    "pill":'<path d="M9 3h6"/><path d="M10 3v6.2L4.8 18a2 2 0 0 0 1.7 3h11a2 2 0 0 0 1.7-3L14 9.2V3"/><path d="M7.5 15h9"/>',
    "cal": '<rect x="3.5" y="5" width="17" height="15.5" rx="2.2"/><path d="M8 3v4M16 3v4M3.5 10h17"/>',
    "warn":'<path d="M12 3.5 21.5 20h-19L12 3.5Z"/><path d="M12 10v4.2M12 17.3h.01"/>',
    "mix": '<path d="m12 3 9 5-9 5-9-5 9-5Z"/><path d="m3 13 9 5 9-5"/>',
    "tick":'<circle cx="12" cy="12" r="9"/><path d="m8.5 12.2 2.3 2.3 4.7-5"/>',
    "cross":'<circle cx="12" cy="12" r="9"/><path d="m9 9 6 6M15 9l-6 6"/>',
    "dna": '<path d="M6 4c0 5 12 5 12 10s-12 5-12 10"/><path d="M8 8h8M7.5 12h9M8 16h8"/>',
}


def svg(key):
    return ('<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" '
            'stroke-width="2" stroke-linecap="round" stroke-linejoin="round">%s</svg>'
            % ICONS.get(key, ""))


def stat(label, value, icon="dna"):
    return ('<div class="stat"><span class="stat-icon">%s</span><div>'
            '<div class="label">%s</div><div class="value">%s</div></div></div>'
            % (svg(icon), esc(label), esc(value if value not in (None, "") else "NA")))


def sect(sid, tone, icon, title, body):
    return ('<section class="card tone-%s" id="%s"><h2><span class="icon-badge">%s'
            '</span>%s</h2>\n%s\n</section>\n' % (tone, sid, svg(icon), esc(title), body))


class Raw(str):
    """A value already escaped, to be written into the cell as-is."""


def kvt(pairs):
    rows = "".join("<tr><th>%s</th><td>%s</td></tr>"
                   % (esc(k), v if isinstance(v, Raw) else esc(v))
                   for k, v in pairs)
    return '<table class="kv">%s</table>' % rows


def _spolcode(v):
    """A spoligotype code in monospace, so the 43 spacers line up."""
    v = (v or "").strip()
    return Raw("<code class='spol'>%s</code>" % esc(v)) if v and v != "NA" \
        else "NA"


def _pill(v):
    """R / S / U / NA as the attached report renders them."""
    t = (v or "").strip()
    if not t:
        return "&ndash;"
    base = t.upper()
    cls = "R" if base.startswith("R") else "S" if base.startswith("S") else \
          "NA" if base in ("NA", "N/A", "") else "U"
    return "<span class='pill pill-%s'>%s</span>" % (cls, esc(t))


def _agree_pill(v):
    t = (v or "").strip() or "NA"
    known = ("FULL_AGREE", "DISCORDANT", "PARTIAL", "SINGLE_TOOL", "NA")
    cls = t if t in known else "NA"
    return "<span class='pill pill-agree-%s'>%s</span>" % (cls, esc(t))


def _deepest_lineage(value):
    """The end of each branch in a semicolon list of nested calls.

    lineage4; lineage4.2; lineage4.2.2 is one call reported at three
    depths, so only the last is shown. But an isolate carrying two
    lineages has two branch ends, and returning the single deepest hid
    lineage3.1.1 behind lineage4.2.2.2 and reported a mixed infection as
    one strain.
    """
    parts = [p.strip() for p in str(value or "").split(";") if p.strip()]
    if not parts:
        return value
    ends = [p for p in parts
            if not any(o != p and o.startswith(p + ".") for o in parts)]
    return "; ".join(sorted(ends)) if ends else value


# Gene -> locus tag, read from resistance_genes.tsv beside this script, so a
# mutation can link out to the gene's record.  Verified pattern:
# https://mycobrowser.epfl.ch/genes/Rv1908c is katG in H37Rv.
_LOCUS_BY_GENE = {}


def load_locus_tags(path=None, gff=None):
    """Gene -> locus tag, from resistance_genes.tsv and then the GFF.

    The callers report genes the pipeline does not track as resistance loci
    (fabG1, hadA, rrs, bacA, PPE35 here), so the TSV alone leaves those
    without a link.  The GFF has them, and reading the tag from the
    annotation is the only way to get it right -- writing locus tags from
    memory is how a wrong Rv number reaches a report.
    """
    import os
    path = path or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "resistance_genes.tsv")
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0].strip() and f[1].strip():
                    _LOCUS_BY_GENE.setdefault(f[1].strip().lower(),
                                              f[0].strip())
    except OSError:
        pass
    if gff:
        # any feature carrying both a gene name and a locus tag: rrs is an
        # rRNA and PPE35 a CDS, so this cannot be limited to one type
        try:
            with open(gff) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 9:
                        continue
                    g = re.search(r"(?:^|;)gene=([^;]+)", f[8])
                    t = re.search(r"(?:^|;)locus_tag=([^;]+)", f[8])
                    if g and t:
                        _LOCUS_BY_GENE.setdefault(g.group(1).strip().lower(),
                                                  t.group(1).strip())
        except OSError:
            pass
    return _LOCUS_BY_GENE


def split_muts(text):
    """The individual mutations in one caller's cell."""
    if not _is_mutation(text):
        return []
    return [m.strip() for m in str(text).split(";") if m.strip()]


# IUPAC amino-acid codes: one-letter -> (three-letter, name).  A fixed,
# standard table, not an interpretation of the data.
AA_CODE = {
    "A": ("Ala", "Alanine"), "R": ("Arg", "Arginine"),
    "N": ("Asn", "Asparagine"), "D": ("Asp", "Aspartic acid"),
    "C": ("Cys", "Cysteine"), "E": ("Glu", "Glutamic acid"),
    "Q": ("Gln", "Glutamine"), "G": ("Gly", "Glycine"),
    "H": ("His", "Histidine"), "I": ("Ile", "Isoleucine"),
    "L": ("Leu", "Leucine"), "K": ("Lys", "Lysine"),
    "M": ("Met", "Methionine"), "F": ("Phe", "Phenylalanine"),
    "P": ("Pro", "Proline"), "S": ("Ser", "Serine"),
    "T": ("Thr", "Threonine"), "W": ("Trp", "Tryptophan"),
    "Y": ("Tyr", "Tyrosine"), "V": ("Val", "Valine"),
    "*": ("Ter", "stop codon"), "X": ("Xaa", "unknown residue"),
}
_AA_FROM3 = {v[0].upper(): k for k, v in AA_CODE.items()}


def parse_change(raw):
    """Pull the protein and nucleotide detail out of a caller's string.

    Returns (kind, aa_from, aa_to, codon, nt_from, nt_to, position).

    Whatever cannot be read confidently comes back empty rather than
    guessed.  Two limits are deliberate and matter:
      * a protein substitution does not say which nucleotide changed --
        several codons give the same amino-acid swap -- so the nucleotide
        fields stay empty for one;
      * a position written without alleles (inhA c.-777, Mykrobe's pos-15)
        does not say what the alleles were, so only the position is given.
    """
    t = (raw or "").strip()
    if not t:
        return ("",) * 7
    body = t.split(":", 1)[1] if ":" in t else t
    m = re.search(r"_([ncgp])\.(.+)$", body)
    if m:
        body = m.group(2)
    p = body[2:] if body[:2].lower() == "p." else body
    n = body[2:] if body[:2].lower() in ("c.", "n.", "g.") else body

    m = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3}|\*)", p)
    if m and m.group(1).upper() in _AA_FROM3:
        b = "*" if m.group(3) == "*" else _AA_FROM3.get(m.group(3).upper())
        if b:
            return ("protein substitution", _AA_FROM3[m.group(1).upper()], b,
                    m.group(2), "", "", "")
    m = re.fullmatch(r"([A-Z*])(\d+)([A-Z*])", p)
    if m and m.group(1) in AA_CODE and m.group(3) in AA_CODE:
        return ("protein substitution", m.group(1), m.group(3),
                m.group(2), "", "", "")
    # start codon lost, written by TB-Profiler as Met1? / M1?
    m = re.fullmatch(r"(?:Met|M)(\d+)\?", p, flags=re.I)
    if m:
        return ("start codon lost", "M", "", m.group(1), "", "", "")
    m = re.fullmatch(r"(-?\d+)([ACGT]+)>([ACGT]+)", n, flags=re.I)
    if m:
        kind = ("promoter or upstream" if m.group(1).startswith("-")
                else "nucleotide substitution")
        return (kind, "", "", "", m.group(2).upper(), m.group(3).upper(),
                m.group(1))
    m = re.fullmatch(r"(-?\d+(?:_-?\d+)?)(ins|del|dup|delins)([ACGT]*)",
                     n, flags=re.I)
    if m:
        return (m.group(2).lower(), "", "", "", "", m.group(3).upper(),
                m.group(1))
    # frameshift recorded against a genomic coordinate
    m = re.fullmatch(r"fs@(\d+)", p, flags=re.I)
    if m:
        return ("frameshift", "", "", "", "", "", m.group(1))
    m = re.fullmatch(r"(?:pos)?(-?\d+)", n, flags=re.I)
    if m:
        return ("position only", "", "", "", "", "", m.group(1))
    return ("",) * 7


def _aa_long(code):
    if not code:
        return ""
    three, name = AA_CODE.get(code, ("", ""))
    return "%s (%s)" % (three, name) if three else code


def mut_anchor(mut):
    import re as _re
    return "mut-" + _re.sub(r"[^A-Za-z0-9]+", "-", mut).strip("-").lower()


def mut_discordance(row):
    """Compare the three callers' mutation sets for one drug.

    Two different things were being collapsed into one "discordant" count:
    the callers disagreeing on the resistance CALL (R vs S), and the callers
    agreeing on the call but reporting different mutations behind it.  The
    second is common and useful -- tbtAMR reports bacA and rrs changes the
    others do not -- and it is not a disagreement about resistance.

    Returns (verdict, detail) where verdict is one of:
      "same"       every caller that reported a mutation reported the same set
      "additional" one caller's set contains another's, plus extra
      "different"  the sets diverge in both directions
      ""           fewer than two callers reported any mutation
    """
    label = {"tbp_m": "TB-Profiler", "myk_m": "Mykrobe", "tbt_m": "tbtAMR"}
    sets = {label[k]: set(split_muts(row.get(k, "")))
            for k in ("tbp_m", "myk_m", "tbt_m")}
    sets = {k: v for k, v in sets.items() if v}
    if len(sets) < 2:
        return "", ""
    allm = set().union(*sets.values())
    if all(v == allm for v in sets.values()):
        return "same", ""
    union_only = []
    for caller, v in sorted(sets.items()):
        extra = sorted(v - set().union(*(w for c, w in sets.items()
                                         if c != caller)))
        if extra:
            union_only.append("%s only: %s" % (caller, ", ".join(extra)))
    shared = set.intersection(*sets.values())
    if shared:
        detail = "shared: %s" % ", ".join(sorted(shared))
        if union_only:
            detail += "; " + "; ".join(union_only)
        return "additional", detail
    # With nothing common to all three, listing only the caller-unique
    # entries hides a mutation that two of three agree on, so give each
    # caller's full set.
    return "different", " | ".join(
        "%s: %s" % (c, ", ".join(sorted(v))) for c, v in sorted(sets.items()))


def mut_discordance_table(rows):
    """Drugs where the callers reported different mutation sets."""
    out = []
    for r in rows:
        verdict, detail = mut_discordance(r)
        if verdict in ("additional", "different"):
            out.append((r["drug"], verdict, detail))
    if not out:
        return ("<p class='muted'>Every caller that reported a mutation "
                "reported the same set, for every drug.</p>")
    body = "".join(
        "<tr><td><span class='drug-name'>%s</span></td>"
        "<td><span class='pill pill-agree-%s'>%s</span></td><td>%s</td></tr>"
        % (esc(d.replace("_", " ").title()),
           "PARTIAL" if v == "additional" else "DISCORDANT",
           "additional mutation" if v == "additional"
           else "different mutation", esc(t))
        for d, v, t in out)
    return (
        "<p class='muted'>The callers agreed on the resistance call for these "
        "drugs but did not report the same mutations. <b>Additional "
        "mutation</b> means one caller reported everything the others did and "
        "more; <b>different mutation</b> means no mutation was common to all "
        "of them. Callers also name the same change differently, so compare "
        "the entries rather than the strings alone.</p>"
        '<div class="table-scroll"><table><thead><tr><th>Drug</th>'
        "<th>Mutation agreement</th><th>What differs</th></tr></thead>"
        "<tbody>%s</tbody></table></div>" % body)


def mut_raws(rows):
    """Every caller's unnormalised string for this sample, by caller."""
    out = {"tbp_m": [], "myk_m": [], "tbt_m": []}
    pair = {"tbp_m": "tbp_raw", "myk_m": "myk_raw", "tbt_m": "tbt_raw"}
    for r in rows:
        for k, rk in pair.items():
            v = (r.get(rk) or "").strip()
            if v and v != "NA":
                out[k].append(v)
    return out


def mut_support(rows):
    """How many callers reported each exact mutation string, per drug row.

    Matching is on the string as each caller wrote it.  Callers name the same
    variant differently -- TB-Profiler's inhA:c.-777 and Mykrobe's
    fabG1:pos-15 are one promoter change -- so a mutation reported by one
    caller is not necessarily absent from the others.  The legend says so.
    """
    support = {}
    for r in rows:
        for key in ("tbp_m", "myk_m", "tbt_m"):
            for m in split_muts(r.get(key, "")):
                support.setdefault(m, set()).add(key)
    return support


def _mut(v, support=None):
    """Render one caller's mutation cell.

    Each mutation links to its row in the Mutation details card, and one
    reported by a single caller carries a dagger so it can be traced.
    """
    muts = split_muts(v)
    if not muts:
        return "&ndash;"
    out = []
    for m in muts:
        lone = support is not None and len(support.get(m, ())) == 1
        out.append(
            '<span class="mut-item"><a class="mut-link" href="#%s">'
            '<code>%s</code></a>%s</span>'
            % (mut_anchor(m), esc(m),
               '<sup class="mut-flag" title="reported by one caller only">'
               '\u2020</sup>' if lone else ""))
    return "; ".join(out)


FIRST_LINE = ("rifampicin", "rifapentine", "isoniazid", "ethambutol",
              "pyrazinamide", "streptomycin")

DRUG_COLS = ('<colgroup><col style="width:11.00%"><col style="width:6.00%">'
             '<col style="width:6.00%"><col style="width:6.00%">'
             '<col style="width:6.00%"><col style="width:11.00%">'
             '<col style="width:18.00%"><col style="width:18.00%">'
             '<col style="width:18.00%"></colgroup>')


MUT_LEGEND = (
    "<p class='muted mut-legend'>"
    "Each mutation links to its entry in <b>Mutation details</b> at the end "
    "of this report. A dagger (<sup>\u2020</sup>) marks a mutation reported "
    "by only one of the three callers. Callers name the same change "
    "differently. TB-Profiler's <code>inhA:c.-777</code> and Mykrobe's "
    "<code>fabG1:pos-15</code> are one promoter variant under two names, so "
    "a dagger means the exact string was unique to one caller, not "
    "necessarily that the others missed the variant."
    "</p>")


def nt_from_raw(gene, position, raws):
    """Ref/alt nucleotides for a mutation, from a caller's original string.

    06d's normaliser turns a Mykrobe key into gene:posN and throws the
    alleles away, so a promoter variant arrives with a position and no
    change.  The alleles are still in the preserved raw string.  Only two
    unambiguous shapes are read:

        <gene>_<REF><pos><ALT>...      fabG1_C-15T-...
        ...-<REF seq><genomic pos><ALT seq>   -GCT2155168GGT

    Anything else returns nothing rather than a guess, and the caller's
    original string is not displayed, so a shape this does not recognise
    leaves the nucleotide columns empty rather than filling them wrongly.
    """
    g = re.escape(gene)
    for raw in raws:
        for piece in re.split(r"[;,]\s*", raw or ""):
            piece = piece.strip()
            if not piece or not re.match(r"^%s[_ ]" % g, piece, flags=re.I):
                continue
            m = re.match(r"^%s[_ ]+([ACGT])(-?\d+)([ACGT])(?:[-_]|$)" % g,
                         piece, flags=re.I)
            if m and (position is None or m.group(2) == str(position)):
                # gene-relative: fabG1_C-15T is 15 bases before the start
                return (m.group(1).upper(), m.group(3).upper(),
                        m.group(2), piece, False)
            m = re.search(r"-([ACGT]+)(\d+)([ACGT]+)$", piece, flags=re.I)
            if m and len(m.group(1)) == len(m.group(3)):
                # genomic: katG_S315T-GCT2155168GGT is an H37Rv coordinate
                return (m.group(1).upper(), m.group(3).upper(),
                        m.group(2), piece, True)
            return "", "", "", piece, False
    return "", "", "", "", False


def change_forms(change):
    """Every spelling of one change that a caller might key it under.

    The callers write one variant several ways.  TB-Profiler records the
    inhA promoter variant as c.-777C>T, the concordance table shortens it
    to c.-777, and Mykrobe calls the same site fabG1 pos-15.  Matching on
    the exact string alone leaves the row unresolved, so each change is
    reduced to its position and indexed under every spelling of it.
    Returned most specific first, so an exact match is never displaced by
    a loose one.
    """
    c = (change or "").strip().lower()
    if not c:
        return []
    out = [c]
    if c.startswith("p."):
        out.append(c[2:])
    m = re.match(r"^(?:([cn])\.)?(?:pos)?(-?\d+)", c)
    if m and (m.group(1) or c.startswith("pos")
              or re.match(r"^-?\d+$", c)):
        p = m.group(2)
        out.extend(["%s.%s" % (m.group(1) or "c", p), "c.%s" % p,
                    "n.%s" % p, "pos%s" % p, p])
    seen, uniq = set(), []
    for f in out:
        if f and f not in seen:
            seen.add(f)
            uniq.append(f)
    return uniq


def tbp_variant_index(rows):
    """TB-Profiler's own detail, keyed so a caller's string can find it.

    The concordance table holds katG:S315T; TB-Profiler records the same
    variant as p.Ser315Thr with nucleotide_change c.944G>C, a genome
    position and a WHO confidence grade.  Indexing on gene plus both the
    long and short form lets the report fill what the caller's string left
    out.
    """
    idx = {}
    # two passes, so an exact spelling is never displaced by a loose
    # position-only key from a different variant in the same gene
    for loose in (False, True):
        for r in rows or []:
            gene = (r.get("Gene") or "").strip().lower()
            if not gene:
                continue
            for form in (r.get("Change_short"), r.get("Change"),
                         r.get("Nucleotide_change")):
                keys = change_forms(form)
                for i, f in enumerate(keys):
                    if (i > 0) == loose:
                        idx.setdefault((gene, f), r)
    return idx


def mutation_details(support, gff=None, raws=None, tbpvar=None):
    """One row per distinct mutation, with the change spelled out."""
    if not support:
        return ("<p class='muted'>No resistance mutation was reported for "
                "this sample.</p>")
    load_locus_tags(gff=gff)
    label = {"tbp_m": "TB-Profiler", "myk_m": "Mykrobe", "tbt_m": "tbtAMR"}
    none = "<span class='muted'>not stated by the caller</span>"
    rows = []
    for mut in sorted(support, key=lambda m: m.lower()):
        gene = mut.split(":")[0].split("_")[0].strip()
        tag = _LOCUS_BY_GENE.get(gene.lower(), "")
        kind, aa1, aa2, codon, nt1, nt2, pos = parse_change(mut)
        gpos = ""   # an H37Rv coordinate, kept apart from a gene-relative one
        # Where the normalised string carries no alleles, recover them from
        # the caller's original string, which 06d preserved.
        orig = ""
        if not nt1 and raws:
            mine = [x for k, v in (raws or {}).items() if k in support[mut]
                    for x in v]
            r1, r2, rpos, orig, r_genomic = nt_from_raw(
                gene, pos or None, mine)
            if r1 and r2:
                nt1, nt2 = r1, r2
                if r_genomic:
                    gpos = gpos or rpos
                elif not pos:
                    pos = rpos
                if not kind or kind == "position only":
                    kind = ("promoter or upstream"
                            if str(pos).startswith("-")
                            else "nucleotide substitution")
        # TB-Profiler's own record for this variant, where there is one
        tv = None
        if tbpvar:
            short = mut.split(":", 1)[1] if ":" in mut else mut
            for form in change_forms(short):
                tv = tbpvar.get((gene.lower(), form))
                if tv:
                    break
        if tv:
            if not tag:
                tag = (tv.get("Locus_tag") or "").strip()
            ntc = (tv.get("Nucleotide_change") or "").strip()
            m2 = re.fullmatch(r"[a-z]\.(-?\d+)([ACGT]+)>([ACGT]+)", ntc,
                              flags=re.I)
            if m2 and not nt1:
                nt1, nt2 = m2.group(2).upper(), m2.group(3).upper()
                pos = pos or m2.group(1)
                kind = kind or ("promoter or upstream"
                                if m2.group(1).startswith("-")
                                else "nucleotide substitution")
            gpos = gpos or str(tv.get("Genome_position") or "").strip()
            kind = kind or (tv.get("Type") or "").replace("_", " ")
        conf = (tv.get("WHO_confidence") or "").strip() if tv else ""
        # one variant can be graded differently for different drugs; the
        # cell shows the most serious, the tooltip the full breakdown
        conf_detail = (tv.get("WHO_confidence_drugs") or "").strip() if tv else ""
        callers = ", ".join(label[k] for k in ("tbp_m", "myk_m", "tbt_m")
                            if k in support[mut])
        if aa1 and aa2:
            prot = "%s to %s" % (_aa_long(aa1), _aa_long(aa2))
        elif aa1:
            prot = "%s lost" % _aa_long(aa1)
        else:
            prot = none
        cod = ("codon %s" % esc(codon)) if codon else none
        if nt1 and nt2:
            nuc = "%s to %s" % (esc(nt1), esc(nt2))
        elif nt2:
            nuc = "%s %s" % (esc(kind), esc(nt2))
        else:
            nuc = none
        # The genomic coordinate is what locates a variant unambiguously,
        # so it is what the column reports.  A gene-relative position
        # (fabG1 -15, in the promoter) is never printed as if it were one.
        if gpos:
            npos = esc(gpos)
        elif pos:
            npos = ("%s <span class='muted'>(relative to the gene, "
                    "not genomic)</span>" % esc(pos))
        else:
            npos = none
        link = ('<a href="https://mycobrowser.epfl.ch/genes/%s" '
                'target="_blank" rel="noopener">%s</a>' % (esc(tag), esc(tag))
                if tag else "<span class='muted'>not in the annotation</span>")
        rows.append(
            '<tr id="%s"><td><code>%s</code>%s</td><td>%s</td><td>%s</td>'
            '<td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>'
            '<td>%s</td><td>%s</td></tr>'
            % (mut_anchor(mut), esc(mut),
               "<sup class='mut-flag'>\u2020</sup>"
               if len(support[mut]) == 1 else "",
               esc(gene), link, esc(kind) or none,
               prot, cod, nuc, npos,
               (("<span title='%s'>%s</span>"
                 % (esc(conf_detail), esc(conf)))
                if conf and conf_detail and conf_detail != conf
                else esc(conf)) if conf
               else "<span class='muted'>not graded</span>", esc(callers)))
    return (
        "<p class='muted'>Every distinct mutation string reported by any "
        "caller for this sample, with the change spelled out. The locus tag "
        "links to the gene's record in Mycobrowser.</p>"
        "<p class='muted'>Two gaps are deliberate rather than missing work. "
        "A protein substitution does not say which nucleotide changed, "
        "because several codons give the same amino-acid swap, so the "
        "nucleotide columns stay empty for one. A caller that gives a "
        "position without alleles (<code>inhA:c.-777</code>, "
        "<code>fabG1:pos-15</code>) does not say what the alleles were, so "
        "only the position is shown. Nothing here is inferred beyond what "
        "the caller wrote.</p>"
        "<p class='muted'>Positions are H37Rv genomic coordinates. Where no "
        "caller gave one, the gene-relative position is shown and marked as "
        "such. WHO confidence is TB-Profiler's grading from the WHO "
        "mutation catalogue; a variant TB-Profiler did not report is not "
        "graded here.</p>"
        '<div class="table-scroll"><table>'
        "<colgroup><col class='c-mut'><col class='c-gene'>"
        "<col class='c-tag'><col class='c-type'><col class='c-aa'>"
        "<col class='c-cod'><col class='c-nt'><col class='c-pos'>"
        "<col class='c-who'><col class='c-by'>"
        "</colgroup>"
        "<thead><tr><th>Mutation</th>"
        "<th>Gene</th><th>Locus tag</th><th>Type</th>"
        "<th>Amino acid change</th><th>Codon</th>"
        "<th>Nucleotide change</th><th>Genomic position</th>"
        "<th>WHO confidence</th><th>Reported by</th>"
        "</tr></thead><tbody>%s</tbody></table></div>"
        % "".join(rows))


def drug_table(rows, support=None):
    head = ("<thead><tr><th>Drug</th><th>TB-Profiler</th><th>Mykrobe</th>"
            "<th>tbtAMR</th><th>Consensus</th><th>Agreement</th>"
            "<th>TB-Profiler mutation</th><th>Mykrobe mutation</th>"
            "<th>tbtAMR mutation</th></tr></thead>")
    body = []
    for r in rows:
        body.append(
            "<tr><td><span class='drug-name'>%s</span></td>"
            "<td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>"
            "<td>%s</td><td>%s</td><td>%s</td></tr>"
            % (esc(r["drug"].replace("_", " ").title()),
               _pill(r["tbp"]), _pill(r["myk"]), _pill(r["tbt"]),
               _pill(r["cons"]), _agree_pill(r["agree"]),
               _mut(r["tbp_m"], support), _mut(r["myk_m"], support),
               _mut(r["tbt_m"], support)))
    return ('<div class="table-scroll"><table class="res-table">%s%s<tbody>%s'
            '</tbody></table></div>' % (DRUG_COLS, head, "".join(body)))


def build_report(sample, data, report_date, version):
    cov = data["coverage"].get(sample, {})
    tbp = data["tbprofiler"].get(sample, {})
    myk = data["mykrobe"].get(sample, {})
    tbt = data["tbtamr"].get(sample, {})
    spec = data["species"].get(sample, {})
    mix = data["mixed"].get(sample, {})
    conc = data["concordance"].get(sample, [])
    drcov = data["drcov"].get(sample, [])
    hets = data["hetero"].get(sample, [])
    cats = data["hetero_cat"].get(sample, [])

    cov_status = (cov.get(data["cov_status_col"], "") if cov else "").upper()
    spec_status = (spec.get("Status", "") if spec else "").upper()
    mix_status = (mix.get("Status", "") if mix else "").upper()
    worst = min([STATUS_ORDER.get(s, 3) for s in
                 (cov_status, spec_status, mix_status)] or [3])
    overall = {0: "FAIL", 1: "WARN", 2: "PASS", 3: "UNKNOWN"}[worst]

    def g(d, names):
        return d.get(pick(list(d), names) or "", "") if d else ""

    lineage = g(tbp, ["main_lineage", "lineage"])
    sublin = g(tbp, ["sublineage", "sub_lineage"])
    drtype = g(tbp, ["drtype", "dr_type"])

    # --- split the concordance rows into first and second line -----------
    rows = []
    for r in sorted(conc, key=lambda x: (x.get("drug", "") or "").lower()):
        rows.append({
            "drug": r.get("drug", ""),
            "tbp": r.get("tbprofiler_call", ""), "myk": r.get("mykrobe_call", ""),
            "tbt": r.get("tbtamr_call", ""), "cons": r.get("consensus", ""),
            "agree": r.get("agreement", ""),
            "tbp_m": r.get("tbprofiler_mutation", ""),
            "myk_m": r.get("mykrobe_mutation", ""),
            "tbt_m": r.get("tbtamr_mutation", ""),
            # 06d already preserves each caller's unnormalised string.  The
            # normaliser reduces a Mykrobe key to gene:posN and drops the
            # nucleotides, so the raw column is where that detail survives.
            "tbp_raw": r.get("tbprofiler_raw", ""),
            "myk_raw": r.get("mykrobe_raw", ""),
            "tbt_raw": r.get("tbtamr_raw", ""),
        })
    first = [r for r in rows if (r["drug"] or "").lower() in FIRST_LINE]
    second = [r for r in rows if (r["drug"] or "").lower() not in FIRST_LINE]
    first.sort(key=lambda r: FIRST_LINE.index(r["drug"].lower()))

    def n_res(rr):
        return sum(1 for r in rr if (r["cons"] or "").upper().startswith("R"))

    def n_disc(rr):
        return sum(1 for r in rr if r["agree"] == "DISCORDANT")

    def n_mut_disc(rr):
        return sum(1 for r in rr
                   if mut_discordance(r)[0] in ("additional", "different"))

    # --- hero -------------------------------------------------------------
    badge_icon = "tick" if overall == "PASS" else "cross" if overall == "FAIL" else "warn"
    hero = (
        '<header class="hero"><div class="hero-inner">'
        '<div class="eyebrow"><span class="dash"></span>TB-Genomica &middot; sample report</div>'
        '<h1>%s</h1>'
        '<div class="stats-grid">%s%s%s%s%s%s</div>'
        '<nav class="quicknav">%s</nav>'
        '</div></header>'
        % (esc(sample),
           stat("Main lineage", lineage, "lin"),
           stat("Sub-lineage", sublin, "sub"),
           stat("Drug-resistance type", drtype, "dr"),
           stat("1st-line resistant", str(n_res(first)), "pill"),
           stat("2nd-line resistant", str(n_res(second)), "pill"),
           stat("Date analyzed", report_date, "cal"),
           "".join('<a href="#%s">%s</a>' % (i, t) for i, t in (
               ("coverage", "Coverage"), ("lineage", "Lineage"),
               ("dr-type", "DR type"), ("first-line", "1st-line drugs"),
               ("second-line", "2nd-line drugs"),
               ("gene-coverage", "Gene coverage"),
               ("heteroresistance-detail", "Heteroresistance detail"),
               ("mixed-infection", "Mixed infection"),
               ("mutation-discordance", "Mutation discordance"),
               ("mutation-details", "Mutation details")))))

    parts = [hero, '<div class="page">']

    # --- coverage gate ----------------------------------------------------
    # Breadth at three thresholds, labelled.  A raw dump of the CSV columns
    # showed "Genome_10X" and, once 20X and 30X were added, three near-
    # identical rows no reader could tell apart.
    if cov:
        _bl = {"genome_10x": "Breadth at 10x (% of genome)",
               "genome_20x": "Breadth at 20x (% of genome)",
               "genome_30x": "Breadth at 30x (% of genome)",
               "depth": "Mean depth (x)"}
        cov_rows = [(_bl.get(k.strip().lower(), k), v) for k, v in cov.items()]
        inner = kvt(cov_rows)
        if not any(k.strip().lower() in ("genome_20x", "genome_30x")
                   for k in cov):
            inner += ("<p class='muted'>Breadth at 20x and 30x needs step 5b "
                      "from v1.74.0 or later; re-run it to add them.</p>")
    else:
        inner = '<p class="muted">No coverage record for this sample.</p>'
    parts.append(sect("coverage", "blue", "cov", "Coverage gate", inner))

    # --- lineage + DR type -------------------------------------------------
    parts.append('<div class="lineage-drtype-col">')
    parts.append(sect("lineage", "teal", "lin", "Lineage and sub-lineage", kvt([
        ("Main lineage", lineage), ("Sub-lineage", sublin),
        ("Spoligotype binary", _spolcode(g(tbp, ["binary",
                                                 "spoligotype_binary"]))),
        ("Spoligotype octal", _spolcode(g(tbp, ["octal",
                                                "spoligotype_octal"]))),
        ("Spoligotype family", g(tbp, ["family", "spoligotype_family"]) or "NA"),
        ("Spoligotype SIT", g(tbp, ["sit", "spoligotype_sit"]) or "None")])))
    by_method = [("TB-Profiler", drtype)]
    if myk:
        by_method.append(("Mykrobe", g(myk, ["drtype", "dr_type", "susceptibility"])))
    if tbt:
        by_method.append(("tbtAMR", g(tbt, ["drtype", "dr_type", "resistance"])))
    parts.append(sect("dr-type", "amber", "dr",
                      "Drug-resistance type by method",
                      kvt([(k, v) for k, v in by_method if v != ""])))
    parts.append('</div>')

    # --- drug tables -------------------------------------------------------
    # One support map over both tables, so the dagger means the same thing in
    # each: a drug called only in the second-line table still counts.
    support = mut_support(list(first) + list(second))
    for sid, title, rr in (("first-line", "First-line anti-TB drugs", first),
                           ("second-line", "Second-line anti-TB drugs", second)):
        if not rr:
            continue
        summary = ("<div class='res-summary'><span class='chip'>%d drug(s) assessed"
                   "</span><span class='chip chip-r'>%d resistant (consensus)</span>"
                   "<span class='chip chip-d'>%d discordant: resistance call"
                   "</span>"
                   "<span class='chip chip-d'>%d discordant: mutations"
                   "</span></div>"
                   % (len(rr), n_res(rr), n_disc(rr), n_mut_disc(rr)))
        parts.append(sect(sid, "navy", "pill",
                          "%s: resistance calls (cross-caller concordance)" % title,
                          summary + drug_table(rr, support)
                          + MUT_LEGEND))

    # --- resistance-gene coverage -----------------------------------------
    if drcov:
        bad = [r for r in drcov if (r.get("verdict", "") or "").upper() != "ADEQUATE"]
        if bad:
            head = ("<thead><tr><th>Gene</th><th>Mean depth</th><th>Breadth 10x</th>"
                    "<th>Bases 0x</th><th>Verdict</th></tr></thead>")
            body = "".join(
                "<tr><td><span class='drug-name'>%s</span></td><td>%s</td>"
                "<td>%s</td><td>%s</td><td>%s</td></tr>"
                % (esc(r.get("Gene", r.get("gene", ""))), esc(r.get("mean_depth", "")),
                   esc(r.get("pct_10x", "")), esc(r.get("bases_0x", "")),
                   esc(r.get("verdict", "")))
                for r in sorted(bad, key=lambda r: float(r.get("pct_10x") or 0)))
            inner = ("<div class='res-summary'><span class='chip chip-d'>%d gene(s) "
                     "below the coverage threshold</span></div>"
                     "<p class='muted'>A resistance call on a gene with inadequate "
                     "coverage rests on too few reads; treat those calls with "
                     "caution.</p>"
                     "<div class=\"table-scroll\"><table class=\"res-table\">%s"
                     "<tbody>%s</tbody></table></div>" % (len(bad), head, body))
        else:
            inner = ("<p class='muted'>All measured resistance genes have adequate "
                     "coverage.</p>")
        parts.append(sect("gene-coverage", "slate", "cov",
                          "Resistance-gene coverage", inner))

    # --- detailed heteroresistance (every het site in a resistance gene) ---
    if hets:
        def af(h):
            try:
                return float(h.get("Allele_fraction") or 0)
            except ValueError:
                return 0.0
        shown = sorted(hets, key=af, reverse=True)
        genes = sorted({h.get("Gene", "") for h in shown if h.get("Gene")})
        head = ("<thead><tr><th>Gene</th><th>Position</th><th>Ref&rarr;Alt</th>"
                "<th>Allele fraction</th><th>Depth</th></tr></thead>")
        body = "".join(
            "<tr><td><span class='drug-name'>%s</span></td><td>%s</td>"
            "<td><code>%s&rarr;%s</code></td>"
            "<td><span class='af-bar'><i style='width:%d%%'></i></span>%s</td>"
            "<td>%s</td></tr>"
            % (esc(h.get("Gene", "")), esc(h.get("Position", "")),
               esc(h.get("Ref", "")), esc(h.get("Alt", "")),
               min(100, int(af(h) * 100)), esc(h.get("Allele_fraction", "")),
               esc(h.get("Depth", "")))
            for h in shown[:120])
        more = ("<p class='muted'>&hellip; and %d further site(s); the full list is "
                "in heteroresistance_sites.csv.</p>" % (len(shown) - 120)
                if len(shown) > 120 else "")
        inner = ("<div class='res-summary'><span class='chip chip-d'>%d "
                 "heterozygous site(s)</span><span class='chip'>%d resistance "
                 "gene(s) affected</span></div>"
                 "<p class='muted'>Every heterozygous site inside a resistance "
                 "gene, whether or not the change is catalogued. These are masked "
                 "out of the phylogeny but are exactly where a resistant "
                 "sub-population would first appear, so they are reported in full "
                 "here. A high allele fraction on a single site is not by itself "
                 "evidence of heteroresistance: read it beside the mixed-infection "
                 "screen below.</p>"
                 "<div class=\"table-scroll\"><table class=\"res-table\">%s<tbody>%s"
                 "</tbody></table></div>%s"
                 % (len(shown), len(genes), head, body, more))
    else:
        inner = ("<p class='muted'>No heterozygous site was found inside a "
                 "resistance gene for this sample.</p>")
    parts.append(sect("heteroresistance-detail", "amber", "warn",
                      "Heteroresistance: every site in a resistance gene", inner))

    # --- mixed infection ---------------------------------------------------
    # Raw column names ("Sites_used", "Het_robust_z") read as a database
    # dump; and the median allele fraction over all sites is ~1.0 for any
    # clonal sample, so it filled a row and told the reader nothing. The
    # fractions of the heterozygous sites are what separate a real mixture
    # from mapping noise, so those are shown instead.
    _ml = {
        "Sites_used": "Usable SNV sites",
        "Het_sites": "Heterozygous sites",
        "Het_percent": "Heterozygous sites (% of usable)",
        "Het_AF_median": "Median allele fraction of those sites",
        "Het_AF_balanced_pct": "Of those, balanced 0.25-0.75 (%)",
        "Het_pattern": "Pattern",
        "Interpretation": "What the flag means",
        "Het_robust_z": "Deviation from the cohort (MAD)",
        "Cohort_outlier": "Cohort outlier",
        "Median_depth": "Median depth at those sites (x)",
        "Main_lineage": "Main lineage",
        "Lineages_called": "Sub-lineage called",
        "N_main_lineages": "Main lineages detected",
        "VCF_source": "Variant source",
        "Status": "Status",
        "Reason": "Reason",
    }
    mix_pairs = []
    for k in ("Sites_used", "Het_sites", "Het_percent", "Het_AF_median",
              "Het_AF_balanced_pct", "Het_pattern", "Het_robust_z",
              "Cohort_outlier", "Median_depth",
              "Main_lineage", "Lineages_called", "N_main_lineages",
              "VCF_source", "Status", "Interpretation", "Reason"):
        if mix and k in mix:
            v = mix[k]
            if k == "Lineages_called":
                # "lineage4; lineage4.2; lineage4.2.1" is one call reported at
                # three depths.  Show the deepest, which is the sub-lineage
                # actually assigned; the rest are its parents.
                v = _deepest_lineage(v)
            mix_pairs.append((_ml.get(k, k), v))
    if spec:
        # Top_nonMTBC_species/pct and the screen's own Status are left
        # out of the report: a top non-MTBC hit at 0.0% reads as a finding
        # when it is nothing.  MTBC_pct carries the same information in a
        # form the reader can judge.
        for k in ("MTBC_pct",):
            if k in spec:
                mix_pairs.append(("Species screen: %s" % k, spec[k]))
    parts.append(sect("mixed-infection", "amber", "mix", "Mixed-infection screen",
                      kvt(mix_pairs) if mix_pairs else
                      '<p class="muted">No mixed-infection record for this sample.</p>'))

    parts.append(sect("mutation-discordance", "amber", "warn",
                      "Mutation-level discordance between callers",
                      mut_discordance_table(list(first) + list(second))))

    parts.append(sect("mutation-details", "slate", "cov",
                      "Mutation details",
                      mutation_details(support, data.get("gff"),
                                       mut_raws(list(first) + list(second)),
                                       tbp_variant_index(
                                           data["tbpvar"].get(sample, [])))))

    parts.append('</div>')
    parts.append('<footer>Generated by - TB-Genomica %s - '
                 'Betselot Zerihun Ayano (author).<br>'
                 'Note: Resistance calls are WGS predictions and do not '
                 'replace phenotypic DST.</footer>' % esc(version))

    return ('<!doctype html>\n<html>\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
            '<title>TB-Genomica report: %s</title>\n<style>%s</style>\n'
            '</head>\n<body>\n%s\n</body>\n</html>\n'
            % (esc(sample), CSS, "".join(parts)))


def build_index(samples, data, report_date, version):
    rows = []
    counts = defaultdict(int)
    for s in samples:
        cov = (data["coverage"].get(s, {}) or {}).get(data["cov_status_col"], "")
        spec = (data["species"].get(s, {}) or {}).get("Status", "")
        mix = (data["mixed"].get(s, {}) or {}).get("Status", "")
        worst = min([STATUS_ORDER.get((x or "").upper(), 3) for x in (cov, spec, mix)])
        overall = {0: "FAIL", 1: "WARN", 2: "PASS", 3: ""}[worst]
        counts[overall or "n/a"] += 1
        tbp = data["tbprofiler"].get(s, {})
        rows.append([
            '<span class="mono"><a href="%s/%s_report.html">%s</a></span>'
            % (esc(s), esc(s), esc(s)),
            chip(overall), chip(cov), chip(spec), chip(mix),
            tbp.get(pick(list(tbp), ["main_lineage", "lineage"]) or "", "") if tbp else "",
            tbp.get(pick(list(tbp), ["drtype", "dr_type"]) or "", "") if tbp else "",
        ])
    summary = " &middot; ".join("%s: %d" % (k, counts[k]) for k in
                                ("PASS", "WARN", "FAIL", "n/a") if counts.get(k))
    body = ['<h1>TB-Genomica sample reports</h1>',
            '<div class="sub">%d sample(s) &middot; %s &middot; generated %s</div>'
            % (len(samples), summary, esc(report_date)),
            table(["Sample", "Overall", "Coverage", "Species", "Mixed",
                   "Lineage", "Resistance"], rows),
            '<div class="foot">TB-Genomica %s</div>' % esc(version)]
    return ("<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<title>TB-Genomica sample reports</title><style>%s</style></head>"
            "<body>%s</body></html>" % (CSS, "".join(body)))


# ------------------------------------------------------------------ main ---
def main():
    ap = argparse.ArgumentParser(description="Per-sample TB-Genomica reports")
    ap.add_argument("--coverage-qc", default="")
    ap.add_argument("--concordance", default="")
    ap.add_argument("--tbprofiler-summary", default="")
    ap.add_argument("--mykrobe-summary", default="")
    ap.add_argument("--tbtamr-summary", default="")
    ap.add_argument("--mash-flags", default="",
                    help="Species screen (Kraken2 summary in this pipeline)")
    ap.add_argument("--mixed-infection", default="")
    ap.add_argument("--heteroresistance", default="")
    ap.add_argument("--heteroresistance-catalogued", default="")
    ap.add_argument("--tbprofiler-variants", default="",
                    help="tbprofiler_variants.csv: per-variant nucleotide "
                         "change, genome position and WHO confidence")
    ap.add_argument("--gff", default="",
                    help="Reference GFF, to resolve a gene name to its locus "
                         "tag for the Mutation details links")
    ap.add_argument("--dr-gene-coverage", default="",
                    help="dr_gene_coverage_long.csv from step 6e")
    ap.add_argument("--report-date", default="")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--outdir-name", default="")
    ap.add_argument("--version", default=os.environ.get("PIPELINE_VERSION", ""))
    ap.add_argument("--pdf", default="1")
    ap.add_argument("--samples", default="",
                    help="File listing the samples to report on; everything "
                         "else found in the tables is left out")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    cov_f, cov_r = read_table(args.coverage_qc)
    data = {
        "coverage": index_by_sample(cov_f, cov_r),
        "tbprofiler": index_by_sample(*read_table(args.tbprofiler_summary)),
        "mykrobe": index_by_sample(*read_table(args.mykrobe_summary)),
        "tbtamr": index_by_sample(*read_table(args.tbtamr_summary)),
        "species": index_by_sample(*read_table(args.mash_flags)),
        "mixed": index_by_sample(*read_table(args.mixed_infection)),
        "concordance": group_by_sample(*read_table(args.concordance)),
        "drcov": group_by_sample(*read_table(args.dr_gene_coverage)),
        "hetero": group_by_sample(*read_table(args.heteroresistance)),
        "hetero_cat": group_by_sample(*read_table(args.heteroresistance_catalogued)),
        "gff": args.gff,
        "tbpvar": group_by_sample(*read_table(args.tbprofiler_variants)),
        "cov_status_col": pick(cov_f, ["status", "verdict", "qc", "pass"]) or "Status",
        "cov_depth_col": pick(cov_f, ["depth", "mean_depth", "coverage"]) or "Depth",
        "cov_breadth_col": pick(cov_f, ["genome_10x", "genome_≥10x", "breadth",
                                        "coverage_10x"]) or "Genome_10X",
    }

    for name, path in (("coverage QC", args.coverage_qc),
                       ("concordance", args.concordance),
                       ("TB-Profiler", args.tbprofiler_summary),
                       ("Mykrobe", args.mykrobe_summary),
                       ("tbtAMR", args.tbtamr_summary),
                       ("species screen", args.mash_flags),
                       ("mixed infection", args.mixed_infection),
                       ("heteroresistance", args.heteroresistance),
                       ("catalogued heteroresistance", args.heteroresistance_catalogued)):
        key = {"coverage QC": "coverage", "concordance": "concordance",
               "TB-Profiler": "tbprofiler", "Mykrobe": "mykrobe", "tbtAMR": "tbtamr",
               "species screen": "species", "mixed infection": "mixed",
               "heteroresistance": "hetero",
               "catalogued heteroresistance": "hetero_cat"}[name]
        n = len(data[key])
        print("  %-28s %s" % (name + ":", "%d sample(s)" % n if n else
                              "not available (%s)" % (path or "no file")))

    samples = sorted(set().union(*[set(data[k]) for k in
                                   ("coverage", "tbprofiler", "mykrobe", "tbtamr",
                                    "species", "mixed", "concordance")]) or set())
    if args.samples and os.path.isfile(args.samples):
        with open(args.samples) as fh:
            wanted = {ln.strip() for ln in fh if ln.strip()}
        before = len(samples)
        samples = [s for s in samples if s in wanted]
        print("\n  Restricted to %d of %d sample(s) from %s"
              % (len(samples), before, args.samples))
    if not samples:
        print("ERROR: no sample found in any input table.", file=sys.stderr)
        return 1
    print("\nWriting %d sample report(s) to %s" % (len(samples), args.outdir))

    try:
        import weasyprint
        pdf_ok = args.pdf == "1"
    except Exception:
        weasyprint = None
        pdf_ok = False

    n_pdf = 0
    for s in samples:
        sdir = os.path.join(args.outdir, s)
        os.makedirs(sdir, exist_ok=True)
        html_path = os.path.join(sdir, "%s_report.html" % s)
        doc = build_report(s, data, args.report_date, args.version)
        with open(html_path, "w", encoding="utf-8") as fh:
            fh.write(doc)
        if pdf_ok:
            try:
                weasyprint.HTML(string=doc).write_pdf(
                    os.path.join(sdir, "%s_report.pdf" % s))
                n_pdf += 1
            except Exception as e:
                if n_pdf == 0:
                    print("  [warning] PDF rendering failed: %s" % e)
                pdf_ok = False

    index_path = os.path.join(args.outdir, "index.html")
    with open(index_path, "w", encoding="utf-8") as fh:
        fh.write(build_index(samples, data, args.report_date, args.version))

    print("  HTML reports : %d" % len(samples))
    print("  PDF reports  : %s" % (n_pdf if n_pdf else "none (weasyprint unavailable)"))
    print("  Index        : %s" % index_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
