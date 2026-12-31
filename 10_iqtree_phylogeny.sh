#!/bin/bash
set -euo pipefail

# =========================================
# Step 10: IQ-TREE maximum-likelihood phylogeny
#   - resume now compares the tree against a recorded sample list instead of
#     parsing the IQ-TREE log, so a finished tree is no longer rebuilt on every run
#   - optional SNP-only mode for large datasets (IQTREE_SNP_ONLY=1)
# =========================================
echo -e "\n🌳 Running Step 10: IQ-TREE Maximum-Likelihood Phylogeny\n"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

IQTREE_SNP_ONLY="${IQTREE_SNP_ONLY:-0}"
IQTREE_BOOTSTRAP="${IQTREE_BOOTSTRAP:-1000}"
IQTREE_THREADS="${IQTREE_THREADS:-AUTO}"

conda_activate "$ENV_IQTREE"
IQTREE_BIN=""
for b in iqtree3 iqtree2 iqtree; do
    command -v "$b" >/dev/null && { IQTREE_BIN="$b"; break; }
done
[[ -n "$IQTREE_BIN" ]] || { echo "❌ No iqtree binary found in $ENV_IQTREE"; exit 1; }
echo "✅ Using $IQTREE_BIN ($("$IQTREE_BIN" --version 2>&1 | head -n1))"

WATCH_PID=""
on_interrupt() { echo -e "\n⛔ Interrupted — stopping IQ-TREE."; stop_pid_tree "$WATCH_PID"; exit 130; }
trap on_interrupt INT TERM
trap 'conda deactivate 2>/dev/null || true' EXIT

INPUT_MSA_FILE="$MSA_DIR/mafft_aligned.fasta"
if [[ ! -s "$INPUT_MSA_FILE" ]]; then
    echo -e "\e[31m❌ No alignment found at $INPUT_MSA_FILE. Run step 9 first.\e[0m"
    exit 1
fi

mkdir -p "$IQTREE_DIR"
PREFIX="$IQTREE_DIR/mafft_aligned"
TREE_FILE="${PREFIX}.treefile"
SAMPLE_RECORD="${PREFIX}.samples.txt"
STAMP_FILE="${PREFIX}.alignment.md5"

# Fingerprint the alignment this run would actually use.  Taxon names alone do
# not decide whether a tree is current: re-calling a sample in step 4 or
# rebuilding a consensus in step 8 changes the sequence data while every name
# stays identical, and the tree reused on that basis would be stale -- as would
# every cluster, figure and report downstream of it.  The SNP alignment is a
# few MB and is what IQ-TREE is given, so hashing it is cheap; fall back to the
# full MSA when step 9 has not written one.
ALN_STAMP_SRC="$INPUT_MSA_FILE"
[[ -s "$MSA_DIR/snp_alignment.fasta" ]] && ALN_STAMP_SRC="$MSA_DIR/snp_alignment.fasta"
ALN_STAMP=$(md5sum "$ALN_STAMP_SRC" 2>/dev/null | awk '{print $1}')

MSA_IDS=$(grep "^>" "$INPUT_MSA_FILE" | sed 's/^>//' | sed 's/\r//g' | sort -uV)
MSA_COUNT=$(echo "$MSA_IDS" | wc -l)

if (( MSA_COUNT < 4 )); then
    echo -e "\e[33m⚠ Only $MSA_COUNT sequences — a bootstrapped ML tree needs at least 4. Skipping.\e[0m"
    exit 0
fi
echo "📊 $MSA_COUNT sequences in the alignment"

# -------------------------
# Resume: does a finished tree cover exactly these samples?
# -------------------------
if [[ -s "$TREE_FILE" && -s "$SAMPLE_RECORD" ]]; then
    if ! diff <(echo "$MSA_IDS") <(sort -uV "$SAMPLE_RECORD") >/dev/null 2>&1; then
        echo "⚠️  Sample set has changed since the last run — rebuilding the tree."
    elif [[ -z "$ALN_STAMP" ]]; then
        echo "⚠️  Could not fingerprint $ALN_STAMP_SRC — rebuilding the tree to be safe."
    elif [[ ! -s "$STAMP_FILE" ]]; then
        echo "⚠️  No alignment fingerprint from the last run — rebuilding the tree."
    elif [[ "$(cat "$STAMP_FILE")" != "$ALN_STAMP" ]]; then
        echo "⚠️  Same samples, but the alignment has changed — rebuilding the tree."
    else
        echo "✅ Existing tree matches the current alignment — reusing it."
        echo -e "\n✅ STEP 10 COMPLETE (unchanged): $TREE_FILE"
        exit 0
    fi
    rm -f "${PREFIX}".*
fi
rm -f "${PREFIX}".* 2>/dev/null || true

# -------------------------
# Optional SNP-only alignment (much faster on whole genomes)
# -------------------------
ALN="$INPUT_MSA_FILE"
MODEL="GTR+F+I+G4"
EXTRA=()

# Step 9 writes snp_alignment.fasta; use it rather than extracting again.
STEP9_SNP="$MSA_DIR/snp_alignment.fasta"
if [[ "$IQTREE_SNP_ONLY" == "1" && -s "$STEP9_SNP" ]]; then
    ALN="$STEP9_SNP"
    SNP_ALN="$STEP9_SNP"
    NSITES=$(awk '/^>/ {if (n) {print n; exit}; next} {n += length($0)}' "$SNP_ALN")
    echo "🔬 SNP-only mode: using step 9's alignment ($NSITES sites)"
    if [[ -s "$STEP9_SNP.constant_sites" ]]; then
        FCONST=$(tr -d '[:space:]' < "$STEP9_SNP.constant_sites")
        EXTRA+=(-fconst "$FCONST")
        MODEL="GTR+F+G4"
        echo "   Constant sites supplied to IQ-TREE: -fconst $FCONST"
        echo "   (more accurate than +ASC, which only corrects for their absence)"
    else
        MODEL="GTR+F+ASC+G4"
    fi
elif [[ "$IQTREE_SNP_ONLY" == "1" ]]; then
    echo "🔬 SNP-only mode: extracting variable sites..."
    SNP_ALN="$IQTREE_DIR/variable_sites.fasta"
    python3 -I - "$INPUT_MSA_FILE" "$SNP_ALN" <<'PY'
import sys
import numpy as np

inp, out = sys.argv[1], sys.argv[2]
names, seqs, cur = [], [], []
with open(inp) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
            names.append(line[1:].split()[0])
        else:
            cur.append(line.upper())
if cur:
    seqs.append("".join(cur))

lengths = {len(s) for s in seqs}
if len(lengths) != 1:
    sys.exit("sequences differ in length: %s" % sorted(lengths))

arr = np.frombuffer("".join(seqs).encode("ascii"), dtype="S1").reshape(len(seqs), -1)
known = (arr != b"N") & (arr != b"-")
# A site is variable if it holds more than one distinct known base
counts = np.zeros(arr.shape[1], dtype=np.int8)
for base in (b"A", b"C", b"G", b"T"):
    counts += ((arr == base) & known).any(axis=0).astype(np.int8)
keep = np.flatnonzero(counts > 1)

with open(out, "w") as fh:
    for nm, row in zip(names, arr[:, keep]):
        fh.write(">%s\n%s\n" % (nm, row.tobytes().decode("ascii")))
print("   Variable sites kept: %d of %d" % (len(keep), arr.shape[1]))
PY
    if [[ -s "$SNP_ALN" ]]; then
        ALN="$SNP_ALN"
        MODEL="GTR+F+ASC+G4"
        echo "   Using $SNP_ALN with $MODEL"
    else
        echo -e "\e[33m   ⚠ SNP extraction failed — falling back to the full alignment.\e[0m"
    fi
fi

# -------------------------
# Optional outgroup rooting (only if it is in the alignment)
# -------------------------
if [[ -s "$OUTGROUP" ]]; then
    OUTGROUP_NAME=$(awk '/^>/ {sub(/^>/,""); print $1; exit}' "$OUTGROUP")
    if [[ -n "$OUTGROUP_NAME" ]] && echo "$MSA_IDS" | grep -qx "$OUTGROUP_NAME"; then
        EXTRA+=(-o "$OUTGROUP_NAME")
        echo "🌱 Rooting on outgroup: $OUTGROUP_NAME"
    elif [[ -n "$OUTGROUP_NAME" ]]; then
        echo -e "\e[33m⚠ Outgroup $OUTGROUP_NAME is not in the alignment — tree will be unrooted.\e[0m"
    fi
fi

# -------------------------
# Run IQ-TREE
# -------------------------
echo "🚀 Running $IQTREE_BIN ($MSA_COUNT samples, model $MODEL, $IQTREE_BOOTSTRAP bootstraps)..."
RC=0
run_watched "$IQTREE_DIR/iqtree_run.log" \
    "$IQTREE_BIN" -s "$ALN" \
        -T "$IQTREE_THREADS" \
        -m "$MODEL" \
        -bb "$IQTREE_BOOTSTRAP" \
        --alrt "$IQTREE_BOOTSTRAP" \
        -safe \
        -pre "$PREFIX" \
        "${EXTRA[@]}" || RC=$?
ELAPSED=$(fmt_time "$WATCH_SECONDS")

if (( RC != 0 )) || [[ ! -s "$TREE_FILE" ]]; then
    if   (( WATCH_STALLED == 1 )); then REASON="Stalled (no disk activity for ${FASTP_STALL_MIN} min)"
    else                                REASON="IQ-TREE exit code $RC"
    fi
    echo -e "\e[31m❌ $REASON after $ELAPSED. Last lines of the log:\e[0m"
    tail -n 15 "${PREFIX}.log" 2>/dev/null | sed 's/^/   /' || \
        tail -n 15 "$IQTREE_DIR/iqtree_run.log" 2>/dev/null | sed 's/^/   /' || true
    exit 1
fi

echo "$MSA_IDS" > "$SAMPLE_RECORD"
[[ -n "$ALN_STAMP" ]] && printf '%s\n' "$ALN_STAMP" > "$STAMP_FILE"

echo -e "\n================================================"
echo "✅ STEP 10 COMPLETE"
echo "   Runtime:  $ELAPSED"
echo "   Samples:  $MSA_COUNT"
echo "   Tree:     $TREE_FILE"
echo "   Report:   ${PREFIX}.iqtree"
echo "================================================"
