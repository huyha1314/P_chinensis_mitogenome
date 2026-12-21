#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

mkdir -p "$OUT_ROOT" "$LOG_DIR"
LOG="$LOG_DIR/00_preflight.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 0] Preflight Check ($(date -Iseconds)) ==="
echo "THREADS=$THREADS | SORT_THREADS=$SORT_THREADS | SORT_MEM=$SORT_MEM"

# 1. Disk space check
AVAIL_GB=$(df -BG "$BASE" | awk 'NR==2 {gsub(/G/,"",$4); print $4}')
echo "Available disk on $BASE: ${AVAIL_GB} GB"
if [ "$AVAIL_GB" -lt "$MIN_FREE_GB" ]; then
    echo "ERROR: Less than ${MIN_FREE_GB} GB free on $BASE!" >&2
    exit 1
fi

# 2. Verify all required input files exist
REQ_FILES=(
    "$VN1_ONT_ALL" "$VN1_ONT_MT" "$VN1_R1" "$VN1_R2"
    "$VN1_MT_CHR1" "$VN1_MT_CHR2" "$VN1_MT_R4" "$VN1_MT_GFA"
    "$VN1_MT_GB1" "$VN1_MT_GB2" "$CH1_MT_R4" "$CH1_MT_GFA" "$CH1_MT_GB"
    "$CH2_MT_R4" "$CH2_MT_GFA" "$CH2_MT_GB"
    "$VN1_CP_FASTA" "$VN1_CP_GB" "$VN1_NUC_PURGED" "$VN1_EVM_GFF3"
    "$RNA_EDIT_TSV" "$RNA_EDIT_CHR1" "$RNA_EDIT_CHR2" "$NC_TREE"
)

MISSING=0
for f in "${REQ_FILES[@]}"; do
    if [ ! -e "$f" ]; then
        echo "MISSING: $f" >&2
        MISSING=$((MISSING + 1))
    fi
done

if [ "$MISSING" -gt 0 ]; then
    echo "ERROR: $MISSING required input file(s) missing." >&2
    exit 1
fi
echo "All ${#REQ_FILES[@]} required input files verified."

# 3. Record exact tool versions (fixes Reviewer 1 Minor #5; avoids SIGPIPE under pipefail)
VER_TSV="$OUT_ROOT/step0_software_versions.tsv"
{
    echo -e "tool\tversion\tdate_checked"
    TODAY=$(date +%Y-%m-%d)
    for cmd in python3 Rscript minimap2 bwa-mem2 samtools bcftools bedtools blastn flye seqtk nucmer mafft trimal iqtree3 iqtree2 hyphy; do
        if command -v "$cmd" >/dev/null 2>&1; then
            case "$cmd" in
                python3)   raw=$(python3 --version 2>&1 || true) ;;
                Rscript)   raw=$(Rscript --version 2>&1 || true) ;;
                minimap2)  raw=$(minimap2 --version 2>&1 || true) ;;
                bwa-mem2)  raw=$(bwa-mem2 version 2>&1 || true) ;;
                samtools)  raw=$(samtools --version 2>&1 || true) ;;
                bcftools)  raw=$(bcftools --version 2>&1 || true) ;;
                bedtools)  raw=$(bedtools --version 2>&1 || true) ;;
                blastn)    raw=$(blastn -version 2>&1 || true) ;;
                flye)      raw=$(flye --version 2>&1 || true) ;;
                seqtk)     raw=$(seqtk 2>&1 || true) ;;
                nucmer)    raw=$(nucmer --version 2>&1 || true) ;;
                mafft)     raw=$(mafft --version 2>&1 || true) ;;
                trimal)    raw=$(trimal --version 2>&1 || true) ;;
                iqtree3)   raw=$(iqtree3 --version 2>&1 || true) ;;
                iqtree2)   raw=$(iqtree2 --version 2>&1 || true) ;;
                hyphy)     raw=$(hyphy --version 2>&1 || true) ;;
            esac
            if [ "$cmd" = "seqtk" ]; then
                v=$(printf '%s\n' "$raw" | awk '/Version:/{print; found=1} END{if(!found) print "unknown"}')
            else
                v=$(printf '%s\n' "$raw" | awk 'NF && !found {print; found=1} END{if(!found) print "unknown"}')
            fi
            echo -e "${cmd}\t${v}\t${TODAY}"
        fi
    done
} > "$VER_TSV"

echo "Recorded software versions to: $VER_TSV"
cat "$VER_TSV"
echo "=== [Step 0] Preflight Check PASSED ==="
