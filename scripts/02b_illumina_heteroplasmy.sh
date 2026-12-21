#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step2b_heteroplasmy"
STEP1_OUT="$OUT_ROOT/step1_reconcile"
CANON_MT="$STEP1_OUT/VN1_mt_canonical.fasta"
MT_BAM="$STEP1_OUT/VN1_illumina_mt_competitive.bam"
mkdir -p "$OUT" "$LOG_DIR"
LOG="$LOG_DIR/02b_heteroplasmy.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 2b] Competitive Illumina Coverage Uniformity & Clean Heteroplasmy ($(date -Iseconds)) ==="

if [ ! -f "$MT_BAM" ]; then
    echo "ERROR: Run step1 first ($MT_BAM not found)." >&2
    exit 1
fi

# 1. Build strict BED mask for MTPTs AND all NUMTs (>=80% identity, >=80 bp) to prevent
#    80-94% older nuclear NUMT bleed-through into heteroplasmy calls!
blastn -query "$VN1_CP_FASTA" -subject "$CANON_MT" -evalue 1e-5 \
    -outfmt "6 sseqid sstart send pident length" \
    | awk '$4>=80 && $5>=80 {s=$2; e=$3; if(s>e){t=s;s=e;e=t}; print $1"\t"(s-1)"\t"e}' \
    > "$OUT/mask_mtpt.raw.bed"

blastn -query "$CANON_MT" -subject "$VN1_NUC_PURGED" -evalue 1e-5 \
    -outfmt "6 qseqid qstart qend pident length" \
    | awk '$4>=80 && $5>=80 {s=$2; e=$3; if(s>e){t=s;s=e;e=t}; print $1"\t"(s-1)"\t"e}' \
    > "$OUT/mask_numt80.raw.bed"

cat "$OUT/mask_mtpt.raw.bed" "$OUT/mask_numt80.raw.bed" \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i - > "$OUT/mask_igt_exclusion.bed" || true

echo "Masked IGT bp on mtDNA: $(awk '{s+=$3-$2} END{print s+0}' "$OUT/mask_igt_exclusion.bed") bp"

# 2. Compute per-base depth on competitive MAPQ>=30 BAM & call clean low-frequency variants
samtools depth -a "$MT_BAM" > "$OUT/illumina_per_base_depth.tsv"

bcftools mpileup -f "$CANON_MT" -Q 25 -q 30 -d 10000 -a INFO/AD,FORMAT/AD,FORMAT/DP -Ou "$MT_BAM" \
    | bcftools norm -f "$CANON_MT" -m -any -Ov - > "$OUT/raw_mpileup_variants.vcf"

python3 "$PY_DIR/02b_heteroplasmy_analysis.py" \
    --depth-tsv "$OUT/illumina_per_base_depth.tsv" \
    --vcf "$OUT/raw_mpileup_variants.vcf" \
    --mask-bed "$OUT/mask_igt_exclusion.bed" \
    --out-dir "$OUT"

echo "=== [Step 2b] Complete ==="
