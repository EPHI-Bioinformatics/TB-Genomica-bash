#!/usr/bin/env python3

import csv
import os
import re
import colorsys
from collections import defaultdict


# ============================================================
# PATHS
# ============================================================
# Taken from the environment (set by 06a2_generate_itol_files.sh) or from
# --input / --itol-dir, so this runs from anywhere in the project.

import argparse
import sys

_ap = argparse.ArgumentParser(
    description="Generate iTOL annotation files from the TB-Profiler summary")
_ap.add_argument("--input", "-i", default=os.environ.get("TBPROFILER_SUMMARY", ""))
_ap.add_argument("--itol-dir", "-o", default=os.environ.get("ITOL_DIR", ""))
_args = _ap.parse_args()

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_PROJECT = os.path.dirname(_SCRIPT_DIR)

INPUT_CSV = _args.input or os.path.join(
    _PROJECT, "results", "tbprofiler_results", "tbprofiler_summary_final.csv")
ITOL_DIR = _args.itol_dir or os.path.join(
    _PROJECT, "results", "tbprofiler_results", "itol")

MAIN_LINEAGE_ITOL = os.path.join(ITOL_DIR, "tbprofiler.lineage.itol.txt")
SUBLINEAGE_OUT = os.path.join(ITOL_DIR, "tbprofiler.sublineage.itol.txt")
FAMILY_OUT = os.path.join(ITOL_DIR, "tbprofiler.family.itol.txt")
SIT_OUT = os.path.join(ITOL_DIR, "tbprofiler.sit.itol.txt")
BINARY_OUT = os.path.join(ITOL_DIR, "tbprofiler.spacer_binary.itol.txt")
DRTYPE_OUT = os.path.join(ITOL_DIR, "tbprofiler.drtype.itol.txt")

if not os.path.isfile(INPUT_CSV):
    sys.exit("TB-Profiler summary not found: %s\nRun step 6a first." % INPUT_CSV)

os.makedirs(ITOL_DIR, exist_ok=True)


# ============================================================
# GENERAL FUNCTIONS
# ============================================================

def clean_sample(sample):
    """Remove .results from sample IDs."""
    sample = str(sample).strip()
    return re.sub(r"\.results$", "", sample)


def normalize_value(value):
    """
    Normalize CSV values.

    IMPORTANT:
    Unknown is NOT automatically added to legends.
    It is only represented if it actually occurs
    as an empty/missing value in the CSV.
    """
    if value is None:
        return "Unknown"

    value = str(value).strip()

    if value == "":
        return "Unknown"

    return value


def hex_to_rgb(hex_color):
    """Convert #RRGGBB to RGB values between 0 and 1."""
    hex_color = hex_color.strip().lstrip("#")

    if len(hex_color) != 6:
        raise ValueError(
            f"Invalid color: #{hex_color}"
        )

    return (
        int(hex_color[0:2], 16) / 255.0,
        int(hex_color[2:4], 16) / 255.0,
        int(hex_color[4:6], 16) / 255.0,
    )


def rgb_to_hex(rgb):
    """Convert RGB values between 0 and 1 to #RRGGBB."""
    return "#{:02x}{:02x}{:02x}".format(
        max(0, min(255, round(rgb[0] * 255))),
        max(0, min(255, round(rgb[1] * 255))),
        max(0, min(255, round(rgb[2] * 255))),
    )


# ============================================================
# LEGEND DISPLAY NAME
# ============================================================

def legend_name(value):
    """
    Replace 'lineage' with 'L' ONLY in the legend.

    Examples:

    lineage4
        -> L4

    lineage4.2.2.2
        -> L4.2.2.2

    lineage3;lineage4.2.2.2
        -> L3;L4.2.2.2

    The actual CSV/data values are NOT changed.
    """

    return re.sub(
        r"(?i)\blineage",
        "L",
        str(value)
    )


# ============================================================
# READ MAIN-LINEAGE COLORS
# ============================================================

DEFAULT_MAIN_COLORS = {
    "lineage1": "#8C6D1F", "lineage2": "#E8B000", "lineage3": "#1B9E77",
    "lineage4": "#1F4E79", "lineage5": "#B4595C", "lineage6": "#8677B0",
    "lineage7": "#A0342C", "lineage8": "#5A82A0", "lineage9": "#6E9482",
    "La1": "#9C755F", "La2": "#B279A2", "La3": "#D67AB1", "Unknown": "#9E9E9E",
}

FALLBACK_PALETTE = [
    "#4C78A8", "#F58518", "#54A24B", "#B279A2", "#E45756", "#72B7B2",
    "#EECA3B", "#9D755D", "#7F3C8D", "#11A579", "#3969AC", "#E73F74",
]


def write_main_lineage_itol(filepath, main_lineages):
    """
    Build the main-lineage colorstrip when it does not exist yet, so this
    script never depends on a file made by another pipeline.
    """
    colors = {}
    spare = list(FALLBACK_PALETTE)
    for lineage in main_lineages:
        if lineage in DEFAULT_MAIN_COLORS:
            colors[lineage] = DEFAULT_MAIN_COLORS[lineage]
        else:
            first = lineage.split(";")[0].strip()
            colors[lineage] = DEFAULT_MAIN_COLORS.get(
                first, spare.pop(0) if spare else "#808080")

    categories = sorted(colors)
    with open(filepath, "w", encoding="utf-8") as out:
        out.write("DATASET_COLORSTRIP\n")
        out.write("SEPARATOR TAB\n")
        out.write("DATASET_LABEL\tMain lineage\n")
        out.write("COLOR\t#000000\n\n")
        out.write("LEGEND_TITLE\tMain lineage\n")
        out.write("LEGEND_SHAPES\t" + "\t".join(["1"] * len(categories)) + "\n")
        out.write("LEGEND_LABELS\t" + "\t".join(legend_name(c) for c in categories) + "\n")
        out.write("LEGEND_COLORS\t" + "\t".join(colors[c] for c in categories) + "\n\n")
        out.write("DATA\n")
        for r in rows:
            if r["main_lineage"] in colors:
                out.write("%s\t%s\n" % (r["sample"], colors[r["main_lineage"]]))
    print("Wrote main-lineage dataset: %s" % filepath)
    return colors


def read_main_lineage_colors(filepath):

    lineage_colors = {}

    if not os.path.exists(filepath):
        print("Main-lineage iTOL file not found; creating it.")
        return write_main_lineage_itol(
            filepath, sorted({r["main_lineage"] for r in rows}))

    labels = None
    colors = None

    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("LEGEND_LABELS"):
                labels = line.split("\t")[1:]
            elif line.startswith("LEGEND_COLORS"):
                colors = line.split("\t")[1:]

    if labels is None or colors is None or len(labels) != len(colors):
        print("Main-lineage iTOL file is unusable; rebuilding it.")
        return write_main_lineage_itol(
            filepath, sorted({r["main_lineage"] for r in rows}))

    for label, color in zip(labels, colors):
        lineage_colors[label.strip()] = color.strip()

    # Legends store L4 while the data holds lineage4: keep both as keys.
    for label, color in list(lineage_colors.items()):
        if label.startswith("L") and not label.lower().startswith("lineage"):
            lineage_colors["lineage" + label[1:]] = color

    return lineage_colors


# ============================================================
# GENERATE DISTINCT COLORS
# ============================================================

def generate_distinct_related_colors(base_color, n):
    """
    Generate visually distinguishable colors related to
    the main-lineage color.

    The colors remain associated with the same lineage
    color family, but are deliberately separated in
    lightness/saturation so that sublineages are not
    confusingly similar.
    """

    if n <= 0:
        return []

    if n == 1:
        return [base_color]

    r, g, b = hex_to_rgb(base_color)

    h, l, s = colorsys.rgb_to_hls(
        r,
        g,
        b
    )

    # Strongly separated lightness values.
    lightness_values = [
        0.28,
        0.38,
        0.48,
        0.58,
        0.68,
        0.78,
        0.88,
        0.33,
        0.53,
        0.73,
    ]

    # Corresponding saturation values.
    saturation_values = [
        0.85,
        0.80,
        0.78,
        0.75,
        0.72,
        0.68,
        0.62,
        0.90,
        0.82,
        0.70,
    ]

    colors = []

    for i in range(n):

        if i < len(lightness_values):

            new_l = lightness_values[i]
            new_s = saturation_values[i]
            new_h = h

        else:

            # If there are more than 10 categories,
            # slightly rotate hue while retaining
            # the general lineage color family.
            cycle = i % len(lightness_values)

            new_l = lightness_values[cycle]
            new_s = saturation_values[cycle]

            new_h = (
                h + ((i // len(lightness_values)) * 0.035)
            ) % 1.0

        rgb = colorsys.hls_to_rgb(
            new_h,
            new_l,
            new_s
        )

        colors.append(
            rgb_to_hex(rgb)
        )

    return colors


# ============================================================
# READ CSV
# ============================================================

rows = []


def pick_column(fieldnames, candidates):
    lower = {str(f).strip().lower(): f for f in fieldnames}
    for c in candidates:
        if c in lower:
            return lower[c]
    return None


with open(INPUT_CSV, "r", encoding="utf-8-sig", newline="") as f:

    reader = csv.DictReader(f)

    if reader.fieldnames is None:
        raise ValueError("Could not read CSV header.")

    col_sample = pick_column(reader.fieldnames, ["sample", "sample_id", "isolate", "id"])
    col_main   = pick_column(reader.fieldnames, ["main_lineage", "lineage", "main lineage"])
    col_sub    = pick_column(reader.fieldnames, ["sub_lineage", "sublineage", "sub lineage"])
    col_family = pick_column(reader.fieldnames, ["family", "spoligotype_family", "clade"])
    col_sit    = pick_column(reader.fieldnames, ["sit", "spoligotype_sit"])
    col_binary = pick_column(reader.fieldnames, ["binary", "spoligotype_binary", "spacer_binary"])
    col_drtype = pick_column(reader.fieldnames, ["drtype", "dr_type", "resistance"])

    if col_sample is None:
        raise ValueError("No Sample column in " + INPUT_CSV)

    missing = [n for n, c in (("main_lineage", col_main), ("sub_lineage", col_sub),
                              ("Family", col_family), ("SIT", col_sit),
                              ("Binary", col_binary), ("drtype", col_drtype)) if c is None]
    if missing:
        print("Columns absent from the summary (their datasets are skipped): "
              + ", ".join(missing))

    for row in reader:

        sample = clean_sample(row[col_sample])

        if not sample:
            continue

        rows.append({
            "sample": sample,
            "main_lineage": normalize_value(row.get(col_main) if col_main else None),
            "sublineage":   normalize_value(row.get(col_sub) if col_sub else None),
            "family":       normalize_value(row.get(col_family) if col_family else None),
            "sit":          normalize_value(row.get(col_sit) if col_sit else None),
            "binary":       normalize_value(row.get(col_binary) if col_binary else None),
            "drtype":       normalize_value(row.get(col_drtype) if col_drtype else None),
        })

if not rows:
    sys.exit("No sample rows in " + INPUT_CSV)


# ============================================================
# READ MAIN-LINEAGE COLORS
# ============================================================

main_colors = read_main_lineage_colors(
    MAIN_LINEAGE_ITOL
)

print()
print("=" * 70)
print("MAIN-LINEAGE COLORS")
print("=" * 70)

for lineage, color in main_colors.items():
    print(
        f"{lineage:30s} {color}"
    )


# ============================================================
# GET MAIN LINEAGE COLOR
# ============================================================

def get_main_color(main_lineage):

    # Exact match
    if main_lineage in main_colors:
        return main_colors[main_lineage]

    # Multiple lineage value
    #
    # Example:
    # lineage3;lineage4.2.2.2
    #
    # Keep the value unchanged.
    # For color generation, use the first
    # recognized lineage color.
    if ";" in main_lineage:

        components = [
            x.strip()
            for x in main_lineage.split(";")
        ]

        for component in components:

            if component in main_colors:
                return main_colors[component]

    # Fallback only for genuinely unrecognized
    # lineage values.
    return "#808080"


# ============================================================
# SUBLINEAGE COLORS
# ============================================================

sublineages_by_main = defaultdict(set)

for row in rows:

    sub = row["sublineage"]
    main = row["main_lineage"]

    # Do NOT automatically create Unknown.
    # Only skip it if it actually occurs.
    if sub == "Unknown":
        continue

    # IMPORTANT:
    #
    # Keep the original main lineage exactly.
    #
    # Example:
    # lineage3;lineage4.2.2.2
    #
    # remains:
    # lineage3;lineage4.2.2.2
    #
    # It is NEVER converted to:
    # Mixed/Multiple
    sublineages_by_main[main].add(sub)


sublineage_colors = {}

for main, sublineages in sorted(
    sublineages_by_main.items()
):

    sublineages = sorted(
        sublineages
    )

    base_color = get_main_color(
        main
    )

    colors = generate_distinct_related_colors(
        base_color,
        len(sublineages)
    )

    for sub, color in zip(
        sublineages,
        colors
    ):

        sublineage_colors[sub] = color


# ============================================================
# FAMILY COLORS
# ============================================================

families_by_main = defaultdict(set)

for row in rows:

    family = row["family"]
    main = row["main_lineage"]

    if family == "Unknown":
        continue

    families_by_main[main].add(
        family
    )


family_colors = {}

for main, families in sorted(
    families_by_main.items()
):

    families = sorted(
        families
    )

    base_color = get_main_color(
        main
    )

    colors = generate_distinct_related_colors(
        base_color,
        len(families)
    )

    for family, color in zip(
        families,
        colors
    ):

        family_colors[family] = color


# ============================================================
# SIT COLORS
# ============================================================

sits_by_family = defaultdict(set)

for row in rows:

    sit = row["sit"]
    family = row["family"]

    if sit == "Unknown":
        continue

    sits_by_family[family].add(
        sit
    )


sit_colors = {}

for family, sits in sorted(
    sits_by_family.items()
):

    sits = sorted(
        sits,
        key=lambda x: str(x)
    )

    family_color = family_colors.get(
        family,
        "#808080"
    )

    colors = generate_distinct_related_colors(
        family_color,
        len(sits)
    )

    for sit, color in zip(
        sits,
        colors
    ):

        sit_colors[sit] = color


# ============================================================
# WRITE COLORSTRIP DATASET
# ============================================================

def write_colorstrip(
    output_file,
    dataset_label,
    legend_title,
    category_colors,
    sample_key
):

    categories = sorted(
        category_colors.keys()
    )

    with open(
        output_file,
        "w",
        encoding="utf-8"
    ) as out:

        out.write(
            "DATASET_COLORSTRIP\n"
        )

        out.write(
            "SEPARATOR TAB\n"
        )

        out.write(
            f"DATASET_LABEL\t{dataset_label}\n"
        )

        out.write(
            "COLOR\t#000000\n\n"
        )

        # Legend
        out.write(
            f"LEGEND_TITLE\t{legend_title}\n"
        )

        out.write(
            "LEGEND_SHAPES\t"
            + "\t".join(
                ["1"] * len(categories)
            )
            + "\n"
        )

        # Only legend display changes.
        display_categories = [
            legend_name(x)
            for x in categories
        ]

        out.write(
            "LEGEND_LABELS\t"
            + "\t".join(
                display_categories
            )
            + "\n"
        )

        out.write(
            "LEGEND_COLORS\t"
            + "\t".join(
                category_colors[x]
                for x in categories
            )
            + "\n\n"
        )

        # Data
        out.write(
            "DATA\n"
        )

        for row in rows:

            sample = row["sample"]

            category = row[
                sample_key
            ]

            # Only use categories that actually
            # exist in the generated legend.
            if category not in category_colors:
                continue

            color = category_colors[
                category
            ]

            out.write(
                f"{sample}\t{color}\n"
            )


# ============================================================
# GENERATE SUBLINEAGE FILE
# ============================================================

write_colorstrip(
    SUBLINEAGE_OUT,
    "Sublineage",
    "Sublineage",
    sublineage_colors,
    "sublineage"
)


# ============================================================
# GENERATE FAMILY FILE
# ============================================================

write_colorstrip(
    FAMILY_OUT,
    "Spoligotype Family",
    "Family",
    family_colors,
    "family"
)


# ============================================================
# GENERATE SIT FILE
# ============================================================

write_colorstrip(
    SIT_OUT,
    "Spoligotype SIT",
    "SIT",
    sit_colors,
    "sit"
)


# ============================================================
# GENERATE DRUG-RESISTANCE TYPE FILE
# ============================================================

DR_FIXED = {
    "Susceptible": "#9CCFA2", "Sensitive": "#9CCFA2",
    "HR-TB": "#F2B701", "RR-TB": "#6BAED6", "MDR-TB": "#D7301F",
    "MDR-TB+BDQ": "#00897B", "Pre-XDR-TB": "#9E7BB5", "XDR-TB": "#4D4D4D",
    "Other": "#BAB0AC", "Unknown": "#E8E8E8",
}

drtypes = sorted({r["drtype"] for r in rows if r["drtype"] != "Unknown"})
if drtypes:
    drtype_colors = {}
    _spare = list(FALLBACK_PALETTE)
    for _d in drtypes:
        drtype_colors[_d] = DR_FIXED.get(_d, _spare.pop(0) if _spare else "#808080")
    write_colorstrip(
        DRTYPE_OUT,
        "Drug resistance",
        "Drug resistance",
        drtype_colors,
        "drtype"
    )


# ============================================================
# GENERATE SPOLIGOTYPE BINARY FILE
# ============================================================

NUM_SPACERS = 43

binary_warning_count = 0
binary_written_count = 0

with open(
    BINARY_OUT,
    "w",
    encoding="utf-8"
) as out:

    # ========================================================
    # HEADER
    # ========================================================

    out.write(
        "DATASET_BINARY\n"
    )

    out.write(
        "SEPARATOR TAB\n"
    )

    out.write(
        "DATASET_LABEL\tSpoligo_Binary_Corrected\n"
    )

    out.write(
        "COLOR\t#000000\n\n"
    )

    # ========================================================
    # FIELD SHAPES
    #
    # EXACTLY following your working example.
    #
    # 1 = square in the iTOL binary dataset configuration
    # you provided.
    # ========================================================

    out.write(
        "FIELD_SHAPES\t"
        + "\t".join(
            ["1"] * NUM_SPACERS
        )
        + "\n"
    )

    # ========================================================
    # FIELD LABELS
    #
    # 1 2 3 ... 43
    # ========================================================

    out.write(
        "FIELD_LABELS\t"
        + "\t".join(
            str(i)
            for i in range(
                1,
                NUM_SPACERS + 1
            )
        )
        + "\n"
    )

    # ========================================================
    # FIELD COLORS
    # ========================================================

    out.write(
        "FIELD_COLORS\t"
        + "\t".join(
            ["#000000"] * NUM_SPACERS
        )
        + "\n\n"
    )

    # ========================================================
    # LABEL / LEGEND SETTINGS
    # ========================================================

    out.write(
        "SHOW_LABELS\t0\n"
    )

    out.write(
        "LEGEND_TITLE\tSpacers\n"
    )

    out.write(
        "LEGEND_SHAPES\t1\t1\n"
    )

    out.write(
        "LEGEND_LABELS\tPresent\tAbsent\n"
    )

    out.write(
        "LEGEND_COLORS\t#000000\t#ffffff\n\n"
    )

    # ========================================================
    # DATA
    # ========================================================

    out.write(
        "DATA\n"
    )

    for row in rows:

        binary = row["binary"]

        # Remove whitespace
        binary = re.sub(
            r"\s+",
            "",
            binary
        )

        binary_numeric = []

        for char in binary:

            # Filled square
            if char == "■":
                binary_numeric.append("1")

            # Empty square
            elif char == "□":
                binary_numeric.append("0")

            # Already numeric
            elif char == "1":
                binary_numeric.append("1")

            elif char == "0":
                binary_numeric.append("0")

        # ====================================================
        # Require exactly 43 spacer positions
        # ====================================================

        if len(binary_numeric) != NUM_SPACERS:

            binary_warning_count += 1

            print(
                f"WARNING: {row['sample']} has "
                f"{len(binary_numeric)} binary positions "
                f"instead of {NUM_SPACERS}. "
                f"Skipping."
            )

            continue

        out.write(
            row["sample"]
            + "\t"
            + "\t".join(
                binary_numeric
            )
            + "\n"
        )

        binary_written_count += 1


# ============================================================
# SUMMARY
# ============================================================

print()
print("=" * 70)
print("iTOL DATASETS GENERATED")
print("=" * 70)

print(
    f"Samples                  : {len(rows)}"
)

print(
    f"Sublineages              : {len(sublineage_colors)}"
)

print(
    f"Families                 : {len(family_colors)}"
)

print(
    f"SITs                     : {len(sit_colors)}"
)

print(
    f"Spoligotype spacers      : {NUM_SPACERS}"
)

print(
    f"Binary records written   : {binary_written_count}"
)

print(
    f"Binary records skipped   : {binary_warning_count}"
)

print()
print("Output files:")
print()

print(
    f"  {SUBLINEAGE_OUT}"
)

print(
    f"  {FAMILY_OUT}"
)

print(
    f"  {SIT_OUT}"
)

print(
    f"  {BINARY_OUT}"
)

print(
    f"  {MAIN_LINEAGE_ITOL}"
)

if drtypes:
    print(
        f"  {DRTYPE_OUT}"
    )

print()
print("=" * 70)
print("DONE")
print("=" * 70)
