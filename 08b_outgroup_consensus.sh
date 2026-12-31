#!/usr/bin/env bash
# 08b_outgroup_consensus.sh — build an outgroup consensus in H37Rv coordinates.
#
# H37Rv is lineage 4, so it sits INSIDE an L3/L4 dataset and cannot root it.
# The standard MTBC outgroup is M. canettii. Point OUTGROUP_CONTIGS at a
# canettii assembly and this step maps it to H37Rv with snippy --ctgs, applies
# the same mask as step 8, and writes a consensus of identical length, so it
# drops straight into the alignment as one more taxon.
#
#   OUTGROUP_CONTIGS=/path/M_canettii.fna bash 08b_outgroup_consensus.sh
#
# Already have a consensus in H37Rv coordinates? Put it at $OUTGROUP and this
# step just validates its length.
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/00_config.sh"

echo -e "\n🌱 Running Step 8b: Outgroup consensus"

REF_LEN=$(awk '/^>/ {next} {n += length($0)} END {print n+0}' "$REFERENCE_GENOME")

validate() {
    local f="$1"
    local n
    n=$(awk '/^>/ {next} {n += length($0)} END {print n+0}' "$f")
    if (( n != REF_LEN )); then
        echo -e "\e[31m❌ $f is ${n} bp but the reference is ${REF_LEN} bp.\e[0m"
        echo "   An outgroup must be in H37Rv coordinates, same length as the"
        echo "   sample consensuses. Give OUTGROUP_CONTIGS instead and let this"
        echo "   step build it."
        return 1
    fi
    echo "   Length check: ${n} bp, matches the reference ✅"
    return 0
}

# ---- already supplied ----------------------------------------------------
if [[ -s "$OUTGROUP" && -z "${OUTGROUP_CONTIGS:-}" ]]; then
    echo "📄 Using the existing consensus: $OUTGROUP"
    sed -i "1s|.*|>${OUTGROUP_LABEL}|" "$OUTGROUP"
    validate "$OUTGROUP" || exit 1
    echo "✅ Step 08b complete (existing outgroup)"
    exit 0
fi

if [[ -z "${OUTGROUP_CONTIGS:-}" ]]; then
    echo "ℹ️  No OUTGROUP_CONTIGS set and no $OUTGROUP present."
    echo "   The tree will be midpoint-rooted and labelled as such."
    echo
    echo "   To root properly, fetch an M. canettii assembly, e.g.:"
    echo "     datasets download genome accession GCF_000253375.1"
    echo "   then re-run with:"
    echo "     OUTGROUP_CONTIGS=/path/to/M_canettii.fna bash 08b_outgroup_consensus.sh"
    exit 0
fi

[[ -s "$OUTGROUP_CONTIGS" ]] || { echo -e "\e[31m❌ Not found: $OUTGROUP_CONTIGS\e[0m"; exit 1; }
[[ -s "$MERGED_MASK_FILE" ]] || {
    echo -e "\e[31m❌ Mask not found: $MERGED_MASK_FILE — run step 7 first.\e[0m"; exit 1; }

conda_activate "$ENV_SNIPPY"
require_bin snippy
for t in bcftools bgzip tabix; do require_bin "$t"; done

WORK="$SCRATCH_DIR/outgroup"
rm -rf "$WORK"; mkdir -p "$WORK" "$(dirname "$OUTGROUP")"

echo "🧬 Mapping $(basename "$OUTGROUP_CONTIGS") to $(basename "$REFERENCE_GENOME")..."
RC=0
run_watched "$WORK/snippy.log" \
    snippy --outdir "$WORK/snippy" --ref "$REFERENCE_GENOME" \
           --ctgs "$OUTGROUP_CONTIGS" --cpus "$THREADS" --force || RC=$?
if (( RC != 0 )) || [[ ! -s "$WORK/snippy/snps.vcf" ]]; then
    echo -e "\e[31m❌ snippy --ctgs failed (exit $RC). Last lines:\e[0m"
    tail -n 12 "$WORK/snippy.log" 2>/dev/null | sed 's/^/   /'
    exit 1
fi

VCF="$WORK/snippy/snps.vcf"
bgzip -c "$VCF" > "$WORK/og.vcf.gz" && tabix -f -p vcf "$WORK/og.vcf.gz"
bcftools view -v snps "$WORK/og.vcf.gz" -Oz -o "$WORK/og.snps.vcf.gz"
tabix -f -p vcf "$WORK/og.snps.vcf.gz"
bcftools consensus -f "$REFERENCE_GENOME" -m "$MERGED_MASK_FILE" --missing N \
    -o "$OUTGROUP" "$WORK/og.snps.vcf.gz"
sed -i "1s|.*|>${OUTGROUP_LABEL}|" "$OUTGROUP"

N_SNP=$(grep -vc '^#' "$VCF" 2>/dev/null || echo 0)
echo "   Variants vs H37Rv: $N_SNP"
validate "$OUTGROUP" || exit 1

echo -e "\n================================================"
echo "✅ STEP 08b COMPLETE"
echo "   Outgroup: $OUTGROUP  (label: $OUTGROUP_LABEL)"
echo "   Step 9 will include it; step 10 will root on it."
echo "================================================"
