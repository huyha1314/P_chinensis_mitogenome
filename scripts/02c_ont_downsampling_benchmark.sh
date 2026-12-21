#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step2c_downsampling"
STEP1_OUT="$OUT_ROOT/step1_reconcile"
COMP_ONT="$STEP1_OUT/VN1_ont_mt_competitive.fastq.gz"
mkdir -p "$OUT" "$LOG_DIR"
LOG="$LOG_DIR/02c_downsampling.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 2c] VN1 Competitive ONT Coverage Downsampling Benchmark ($(date -Iseconds)) ==="

if [ ! -f "$COMP_ONT" ]; then
    echo "ERROR: Run step1 first ($COMP_ONT not found)." >&2
    exit 1
fi

# Clean any prior runs from before competitive ONT fix
rm -rf "$OUT"/d*_rep*

TOTAL_BASES=$(python3 - <<PYEOF
import gzip
bases = 0
with gzip.open("$COMP_ONT", "rt") as f:
    for i, line in enumerate(f):
        if i % 4 == 1:
            bases += len(line.strip())
print(bases)
PYEOF
)
echo "VN1_ont_mt_competitive total bases: $TOTAL_BASES (~$((TOTAL_BASES / 413247))x)"

TARGET_LEN=413247
DEPTHS=(150 100 50 25 15)

for d in "${DEPTHS[@]}"; do
    for rep in $(seq 1 "$FLY_REPS"); do
        seed=$((d * 100 + rep))
        run_dir="$OUT/d${d}_rep${rep}"
        mkdir -p "$run_dir"
        frac=$(python3 -c "print(min(1.0, ($d * $TARGET_LEN) / $TOTAL_BASES))")
        echo "--- Running depth=${d}x rep=${rep} (seed=${seed}, frac=${frac}) ---"
        sub_fq="$run_dir/sub.fastq.gz"
        seqtk sample -s "$seed" "$COMP_ONT" "$frac" | gzip -c > "$sub_fq"

        # VN1 uses ONT Native Barcoding V14 (median Q37.2), so --nano-hq matches read chemistry
        flye --nano-hq "$sub_fq" --out-dir "$run_dir/flye_tmp" --genome-size 450k --threads "$THREADS" --meta || true

        if [ -f "$run_dir/flye_tmp/assembly_info.txt" ]; then
            cp "$run_dir/flye_tmp/assembly_info.txt" "$run_dir/assembly_info.txt"
            cp "$run_dir/flye_tmp/assembly_graph.gfa" "$run_dir/assembly_graph.gfa"
        else
            echo -e "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path" > "$run_dir/assembly_info.txt"
        fi
        rm -rf "$run_dir/flye_tmp" "$sub_fq"
    done
done

python3 "$PY_DIR/02c_summarize_downsampling.py" --in-dir "$OUT"
echo "=== [Step 2c] Complete ==="
