#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step2a_repeats_synteny"
STEP1_OUT="$OUT_ROOT/step1_reconcile"
CANON_MT="$STEP1_OUT/VN1_mt_canonical.fasta"
COMP_ONT="$STEP1_OUT/VN1_ont_mt_competitive.fastq.gz"
mkdir -p "$OUT/synteny" "$LOG_DIR"
LOG="$LOG_DIR/02a_repeats_synteny.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 2a] Repeat Catalog, ONT Recombination Isomers & Oriented Synteny ($(date -Iseconds)) ==="

if [ ! -f "$CANON_MT" ] || [ ! -f "$COMP_ONT" ]; then
    echo "ERROR: Run step1 first ($CANON_MT and $COMP_ONT required)." >&2
    exit 1
fi

# 1. Self-BLAST to find all repeats >=100 bp (>=90% identity), build per-repeat 4-conformation
#    junction panels, map REAL competitive VN1 mtDNA ONT reads (~175x), and quantify isomers.
python3 "$PY_DIR/02a_recombination_isomers.py" \
    --mt-fasta "$CANON_MT" \
    --ont-fastq "$COMP_ONT" \
    --out-dir "$OUT" \
    --threads "$THREADS" \
    --min-repeat-len 100 \
    --min-pident 90.0 \
    --flank 2000 \
    --min-overhang 200

# 2. Build oriented CH2 FASTA (reverse-complement CH2 Chr1 to match VN1 orientation)
CH2_ORIENTED="$OUT/synteny/CH2_oriented.fasta"
python3 - <<PYEOF
from Bio import SeqIO
recs = list(SeqIO.parse("$CH2_MT_R4", "fasta"))
out_recs = []
for r in recs:
    if len(r.seq) > 200000:  # Chr1 (~241 kb) -> reverse complement
        r.seq = r.seq.reverse_complement()
        r.id = f"{r.id}_rc"
        r.description = "reverse_complemented_to_match_VN1"
    out_recs.append(r)
SeqIO.write(out_recs, "$CH2_ORIENTED", "fasta")
print("Wrote oriented CH2 FASTA:", "$CH2_ORIENTED")
PYEOF

# 3. Clean pairwise nucmer synteny (no T. cacao 5-way Mauve shattering)
run_nucmer_pair() {
    local qry="$1"
    local prefix="$2"
    nucmer --maxmatch -l 50 -c 100 -t "$THREADS" -p "$OUT/synteny/$prefix" "$CANON_MT" "$qry"
    delta-filter -m -i 85 -l 100 "$OUT/synteny/${prefix}.delta" > "$OUT/synteny/${prefix}.m.delta"
    show-coords -rclTH "$OUT/synteny/${prefix}.m.delta" > "$OUT/synteny/${prefix}.coords.tsv"
    echo "Pairwise synteny complete: $prefix ($(wc -l < "$OUT/synteny/${prefix}.coords.tsv") blocks)"
}

run_nucmer_pair "$CH1_MT_R4" "VN1_vs_CH1"
run_nucmer_pair "$CH2_ORIENTED" "VN1_vs_CH2_oriented"
run_nucmer_pair "$MT_COMBINED_DIR/10_Sro_combined.fasta" "VN1_vs_S_roxburghii"
run_nucmer_pair "$MT_COMBINED_DIR/12_Hod_combined.fasta" "VN1_vs_H_odorata"
run_nucmer_pair "$MT_COMBINED_DIR/06_Dal_combined.fasta" "VN1_vs_D_alatus"
run_nucmer_pair "$MT_COMBINED_DIR/01_Vra_combined.fasta" "VN1_vs_V_rassak"

# 4. Summarize synteny block orientation & coverage
python3 - <<PYEOF
import glob, os
import pandas as pd

rows = []
for p in sorted(glob.glob("$OUT/synteny/*.coords.tsv")):
    name = os.path.basename(p).replace(".coords.tsv", "")
    cols = ["S1", "E1", "S2", "E2", "LEN1", "LEN2", "IDY", "LENR", "LENQ", "COVR", "COVQ", "REF", "QRY"]
    df = pd.read_csv(p, sep="\t", names=cols)
    if df.empty:
        continue
    df["strand"] = df.apply(lambda r: "+" if r["S2"] < r["E2"] else "-", axis=1)
    fwd = df[df["strand"] == "+"]
    inv = df[df["strand"] == "-"]
    rows.append({
        "comparison": name,
        "total_blocks": len(df),
        "collinear_blocks": len(fwd),
        "inverted_blocks": len(inv),
        "collinear_bp_on_VN1": int(fwd["LEN1"].sum()),
        "inverted_bp_on_VN1": int(inv["LEN1"].sum()),
        "mean_identity": round(float(df["IDY"].mean()), 2),
    })

sdf = pd.DataFrame(rows)
sdf.to_csv("$OUT/synteny/synteny_summary.tsv", sep="\t", index=False)
print("\n=== Clean Pairwise Synteny Summary ===")
print(sdf.to_string(index=False))
PYEOF

echo "=== [Step 2a] Complete ==="
