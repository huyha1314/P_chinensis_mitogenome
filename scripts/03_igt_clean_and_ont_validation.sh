#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step3_igt_validation"
STEP1_OUT="$OUT_ROOT/step1_reconcile"
CANON_MT="$STEP1_OUT/VN1_mt_canonical.fasta"
mkdir -p "$OUT" "$LOG_DIR"
LOG="$LOG_DIR/03_igt_validation.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 3] Clean 3-Compartment IGT Atlas & ONT Junction Validation ($(date -Iseconds)) ==="

if [ ! -f "$CANON_MT" ]; then
    echo "ERROR: Run step1 first ($CANON_MT not found)." >&2
    exit 1
fi

# 1. Extract the 7 nuclear pseudochromosomes (scf00000000..06 -> Chr1..Chr7)
NUC7="$OUT/VN1_7chr.fasta"
python3 - <<PYEOF
from Bio import SeqIO

mapping = {
    "scf00000000": "Chr1", "scf00000001": "Chr2", "scf00000002": "Chr3",
    "scf00000003": "Chr4", "scf00000004": "Chr5", "scf00000005": "Chr6",
    "scf00000006": "Chr7",
}
recs = []
for r in SeqIO.parse("$VN1_NUC_PURGED", "fasta"):
    if r.id in mapping:
        r.id = mapping[r.id]
        r.description = ""
        recs.append(r)
recs.sort(key=lambda x: x.id)
SeqIO.write(recs, "$NUC7", "fasta")
print("Wrote 7 nuclear chromosomes:", [(r.id, len(r.seq)) for r in recs])
PYEOF

# 2. Run clean BLASTN across the 3 compartments
blastn -query "$VN1_CP_FASTA" -subject "$CANON_MT" -evalue 1e-5 \
    -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore" \
    > "$OUT/raw_mtpt_blast.tsv"

blastn -query "$VN1_CP_FASTA" -subject "$NUC7" -evalue 1e-5 -num_threads "$THREADS" \
    -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore" \
    > "$OUT/raw_nupt_blast.tsv"

blastn -query "$CANON_MT" -subject "$NUC7" -evalue 1e-5 -num_threads "$THREADS" \
    -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore" \
    > "$OUT/raw_numt_blast.tsv"

# 3. Deduplicate IR hits, classify EVM gene intersections, and write +/-5 kb junction BED
python3 "$PY_DIR/03_clean_igt_and_validate.py" \
    --mode prepare \
    --out-dir "$OUT" \
    --evm-gff3 "$VN1_EVM_GFF3" \
    --func-tsv "$VN1_FUNC_TSV" \
    --nuc-fasta "$NUC7"

# 4. Stream 8.5 GB VN1 ONT reads onto 7 nuclear chromosomes, extract only +/-5 kb IGT junction reads
echo "--- Mapping all VN1 ONT (8.5 GB) onto 7 nuclear chromosomes for IGT junction validation ---"
minimap2 -ax map-ont -t "$THREADS" "$NUC7" "$VN1_ONT_ALL" \
    | samtools view -@ 8 -b -F 2308 -q 20 - \
    | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -o "$OUT/tmp_ont_7chr.bam" -
samtools index -@ "$SORT_THREADS" "$OUT/tmp_ont_7chr.bam"

samtools view -@ 8 -b -L "$OUT/igt_junction_windows.bed" "$OUT/tmp_ont_7chr.bam" > "$OUT/ont_igt_junctions.bam"
samtools index -@ 8 "$OUT/ont_igt_junctions.bam"
rm -f "$OUT/tmp_ont_7chr.bam" "$OUT/tmp_ont_7chr.bam.bai"

# 5. Count ONT physical junction-spanning reads (flank>=500bp + insert>=500bp) & generate Figure
python3 "$PY_DIR/03_clean_igt_and_validate.py" \
    --mode validate \
    --out-dir "$OUT" \
    --bam "$OUT/ont_igt_junctions.bam"

echo "=== [Step 3] Complete ==="
