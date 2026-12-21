#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step1_reconcile"
mkdir -p "$OUT/tmp" "$LOG_DIR"
LOG="$LOG_DIR/01_reconcile.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 1] Assembly Reconciliation, Competitive Mt Extraction & Clean Gene Tables ($(date -Iseconds)) ==="

# 1. Reconcile all VN1/CH1/CH2 versions, build canonical FASTA, and audit GB gene tables + MTPT overlap
python3 "$PY_DIR/01_audit_assemblies.py" --out-dir "$OUT"

CANON_MT="$OUT/VN1_mt_canonical.fasta"
CANON_3COMP="$OUT/tmp/VN1_3comp_ref.fasta"

# 2. Build competitive 3-compartment reference (Nuclear purged + Plastid + Mt Chr1/Chr2)
python3 - <<PYEOF
from Bio import SeqIO

records = []
for rec in SeqIO.parse("$VN1_NUC_PURGED", "fasta"):
    rec.id = f"NUC_{rec.id}"
    rec.description = ""
    records.append(rec)
for rec in SeqIO.parse("$VN1_CP_FASTA", "fasta"):
    rec.id = "CP_VN1"
    rec.description = ""
    records.append(rec)
for rec in SeqIO.parse("$CANON_MT", "fasta"):
    rec.id = f"MT_{rec.id}"
    rec.description = ""
    records.append(rec)

SeqIO.write(records, "$CANON_3COMP", "fasta")
print(f"Wrote 3-compartment reference ({len(records)} sequences) to $CANON_3COMP")
PYEOF

# 3. Map VN1 Illumina PE150 competitively onto 3-compartment reference (Table 1 + clean MT BAM for Step 2b)
echo "--- Competitive mapping of VN1 Illumina PE150 onto 3-compartment reference ---"
bwa-mem2 index "$CANON_3COMP"
bwa-mem2 mem -t "$THREADS" "$CANON_3COMP" "$VN1_R1" "$VN1_R2" \
    | samtools view -@ 8 -b -F 2308 - \
    | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -o "$OUT/tmp/VN1_illumina_3comp.bam" -
samtools index -@ "$SORT_THREADS" "$OUT/tmp/VN1_illumina_3comp.bam"
samtools coverage "$OUT/tmp/VN1_illumina_3comp.bam" > "$OUT/cov_illumina_3comp.tsv"

# Extract competitive primary Illumina reads on MT_Chr1/MT_Chr2 (both mates on mtDNA, renamed to Chr1/Chr2) for Step 2b
samtools view -@ 8 -h -q 30 "$OUT/tmp/VN1_illumina_3comp.bam" MT_Chr1 MT_Chr2 \
    | awk 'BEGIN{OFS="\t"} /^@SQ/{if($2=="SN:MT_Chr1" || $2=="SN:MT_Chr2"){sub("SN:MT_Chr","SN:Chr",$2); print}; next} /^@/{print; next} ($7=="=" || $7=="MT_Chr1" || $7=="MT_Chr2"){sub("^MT_Chr","Chr",$3); if($7 ~ /^MT_Chr/) sub("^MT_Chr","Chr",$7); print}' \
    | samtools view -@ 8 -b - \
    | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -o "$OUT/VN1_illumina_mt_competitive.bam" -
samtools index -@ 8 "$OUT/VN1_illumina_mt_competitive.bam"
samtools coverage "$OUT/VN1_illumina_mt_competitive.bam" > "$OUT/cov_illumina_mt_competitive.tsv"
rm -f "$OUT/tmp/VN1_illumina_3comp.bam" "$OUT/tmp/VN1_illumina_3comp.bam.bai"

# 4. Map all VN1 ONT (8.5 GB) competitively onto 3-compartment reference & extract real mtDNA ONT reads
echo "--- Competitive mapping of all VN1 ONT (8.5 GB) onto 3-compartment reference ---"
minimap2 -ax map-ont -t "$THREADS" "$CANON_3COMP" "$VN1_ONT_ALL" \
    | samtools view -@ 8 -b -F 2308 - \
    | samtools sort -@ "$SORT_THREADS" -m "$SORT_MEM" -o "$OUT/tmp/VN1_ont_3comp.bam" -
samtools index -@ "$SORT_THREADS" "$OUT/tmp/VN1_ont_3comp.bam"
samtools coverage "$OUT/tmp/VN1_ont_3comp.bam" > "$OUT/cov_ont_3comp.tsv"

# Extract competitive mitochondrial ONT reads (~63,664 reads, ~175x depth) for Step 2a & Step 2c
samtools view -@ 8 -b "$OUT/tmp/VN1_ont_3comp.bam" MT_Chr1 MT_Chr2 \
    | samtools fastq -@ 8 - \
    | gzip -c > "$OUT/VN1_ont_mt_competitive.fastq.gz"
echo "Extracted competitive mtDNA ONT reads: $(zcat "$OUT/VN1_ont_mt_competitive.fastq.gz" | awk 'NR%4==1{n++} END{print n}') reads"

rm -rf "$OUT/tmp"

# 5. Summarize true mapped coverage into Table1_corrected_depths.tsv
python3 - <<PYEOF
import pandas as pd

def summarize_cov(tsv_path, label):
    df = pd.read_csv(tsv_path, sep="\t")
    df.columns = [c.lstrip("#") for c in df.columns]
    rows = []
    nuc = df[df["rname"].str.startswith("NUC_")]
    if len(nuc):
        tot_len = nuc["endpos"].sum()
        mean_dp = (nuc["meandepth"] * nuc["endpos"]).sum() / tot_len
        rows.append({"dataset": label, "compartment": "Nuclear (purged)", "length_bp": int(tot_len),
                     "mapped_reads": int(nuc["numreads"].sum()), "mean_depth_x": round(mean_dp, 2)})
    cp = df[df["rname"].str.startswith("CP_")]
    if len(cp):
        tot_len = cp["endpos"].sum()
        mean_dp = (cp["meandepth"] * cp["endpos"]).sum() / tot_len
        rows.append({"dataset": label, "compartment": "Plastid", "length_bp": int(tot_len),
                     "mapped_reads": int(cp["numreads"].sum()), "mean_depth_x": round(mean_dp, 2)})
    for _, r in df[df["rname"].str.startswith("MT_") | df["rname"].str.startswith("Chr")].iterrows():
        rows.append({"dataset": label, "compartment": f"Mitogenome ({r['rname']})", "length_bp": int(r["endpos"]),
                     "mapped_reads": int(r["numreads"]), "mean_depth_x": round(float(r["meandepth"]), 2)})
    return rows

all_rows = summarize_cov("$OUT/cov_illumina_3comp.tsv", "VN1_Illumina_PE150_competitive")
all_rows += summarize_cov("$OUT/cov_ont_3comp.tsv", "VN1_ONT_all_competitive")
all_rows += summarize_cov("$OUT/cov_illumina_mt_competitive.tsv", "VN1_Illumina_mt_competitive_MAPQ30")

out_df = pd.DataFrame(all_rows)
out_df.to_csv("$OUT/Table1_corrected_depths.tsv", sep="\t", index=False)
print("\n=== Table 1 Corrected Mapping Depths ===")
print(out_df.to_string(index=False))
PYEOF

echo "=== [Step 1] Complete ==="
