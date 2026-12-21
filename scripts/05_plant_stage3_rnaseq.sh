#!/usr/bin/env bash
set -euo pipefail

BASE="/worker_data2/huyha/precisiongene/thai_nguyen_cp"
PIXI="/home/huyha/.pixi/bin/pixi run --manifest-path $BASE/revision_pipeline/pixi.toml"
RNA_DIR="$BASE/revision_pipeline/data/rnaseq_CH1"
OUT="$BASE/revision_pipeline/results/step5_plant_stage3_rnaseq"
REF_DIR="$OUT/ref"
R1="$RNA_DIR/13wangtianshu-Parashoreachinensis_W237-02-T13_good_1.fq.gz"
R2="$RNA_DIR/13wangtianshu-Parashoreachinensis_W237-02-T13_good_2.fq.gz"
THREADS=32

echo "=== [Plant Stage 3] Competitive RNA-seq Mapping & Functional Audit ($(date -Iseconds)) ==="

# 1. Unmasked mtDNA-only HISAT2 alignment (baseline for competitive masking comparison)
echo "[1/4] Unmasked mtDNA-only HISAT2 alignment..."
$PIXI hisat2 -p "$THREADS" --no-unal -x "$REF_DIR/VN1_mt_only_idx" -1 "$R1" -2 "$R2" 2> "$OUT/hisat2_mt_only.log" \
  | $PIXI samtools sort -@ 8 -o "$OUT/rna_unmasked_mt_only.bam" -
$PIXI samtools index "$OUT/rna_unmasked_mt_only.bam"

# 2. Competitive 3-compartment HISAT2 alignment (Nuclear [NUMT_block_051 masked] + Plastid + Mitogenome)
# Also capture unmapped pairs (--un-conc-gz) so trans-spliced mtDNA reads (e.g. nad1/nad2/nad5 across >50 kb) are retained!
echo "[2/4] Competitive 3-compartment HISAT2 alignment..."
$PIXI hisat2 -p "$THREADS" --dta --no-unal --un-conc-gz "$OUT/unmapped_conc_R%.fq.gz" \
  -x "$REF_DIR/VN1_3comp_idx" -1 "$R1" -2 "$R2" 2> "$OUT/hisat2_3comp.log" \
  | $PIXI samtools sort -@ 12 -o "$OUT/rna_comp_3comp.bam" -
$PIXI samtools index "$OUT/rna_comp_3comp.bam"

# Extract competitive mitochondrial paired reads (MAPQ>=20) + unmapped reads for mature cis-/trans-splicing validation
$PIXI samtools view -@ 8 -b -F 2308 -q 20 "$OUT/rna_comp_3comp.bam" MT_Chr1 MT_Chr2 \
  | $PIXI samtools sort -@ 8 -n - \
  | $PIXI samtools fastq -@ 8 -1 "$OUT/comp_mt_only_R1.fq.gz" -2 "$OUT/comp_mt_only_R2.fq.gz" -0 /dev/null -s /dev/null -
cat "$OUT/comp_mt_only_R1.fq.gz" "$OUT/unmapped_conc_R1.fq.gz" > "$OUT/comp_mt_R1.fq.gz"
cat "$OUT/comp_mt_only_R2.fq.gz" "$OUT/unmapped_conc_R2.fq.gz" > "$OUT/comp_mt_R2.fq.gz"

# 3. StringTie transcript assembly on nuclear scaffolds (for chimeric nuclear-IGT transcript confirmation)
echo "[3/4] Running StringTie on competitive 3-compartment BAM..."
$PIXI stringtie "$OUT/rna_comp_3comp.bam" -p "$THREADS" -o "$OUT/stringtie_comp_transcripts.gtf"

# 4. Run full Python Stage-3 audit (Masking Gate + Empirical C-to-U Editing + Cis/Trans-Splicing + Chimeric IGTs)
echo "[4/4] Running 05_analyze_plant_rnaseq.py..."
$PIXI python "$BASE/revision_pipeline/scripts/py/05_analyze_plant_rnaseq.py" \
  --unmasked-bam "$OUT/rna_unmasked_mt_only.bam" \
  --comp-bam "$OUT/rna_comp_3comp.bam" \
  --mt-r1 "$OUT/comp_mt_R1.fq.gz" \
  --mt-r2 "$OUT/comp_mt_R2.fq.gz" \
  --ref-fa "$REF_DIR/VN1_3comp_artifact_masked.fasta" \
  --exons-tsv "$REF_DIR/VN1_mt_CDS_exons_canonical.tsv" \
  --mature-fa "$REF_DIR/VN1_mt_mature_CDS.fasta" \
  --deepred-tsv "$BASE/genome/pro_ref/compare/mt/VN1/results/01.Annotation/VN.merge.tsv" \
  --s4-tsv "$BASE/revision_pipeline/results/step3_igt_validation/Table_S4_NUPTs_dedup_validated.tsv" \
  --s5-tsv "$BASE/revision_pipeline/results/step3_igt_validation/Table_S5_NUMTs_dedup_validated.tsv" \
  --stringtie-gtf "$OUT/stringtie_comp_transcripts.gtf" \
  --out-dir "$OUT"

echo "=== [Plant Stage 3] COMPLETE ($(date -Iseconds)) ==="
