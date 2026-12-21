#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../config/paths.env"

OUT="$OUT_ROOT/step4_phylogenomics"
mkdir -p "$OUT"/{cp,mito/genes_nt,mito/genes_aa,mito/single_trees,selection,trees} "$LOG_DIR"
LOG="$LOG_DIR/04_phylogenomics.log"
exec > >(tee -a "$LOG") 2>&1

echo "=== [Step 4] Plastid Fix (15 GenBank), 4-Matrix Mito Sensitivity, gCF/sCF, AU Test & Clean Selection ($(date -Iseconds)) ==="

IQTREE_BIN="iqtree3"
if ! command -v iqtree3 >/dev/null 2>&1; then
    IQTREE_BIN="iqtree2"
fi
echo "Using IQ-TREE binary: $IQTREE_BIN"

# 1. Build clean 15-taxon Plastid CDS, 4 Mitochondrial sensitivity matrices, & harmonized Nuclear trees
python3 "$PY_DIR/04_prep_phylogenomics.py" \
    --cp-ref-dir "$CP_REF_DIR" \
    --mt-dir "$MT_COMBINED_DIR" \
    --rna-edit-tsv "$RNA_EDIT_TSV" \
    --nc-tree "$NC_TREE" \
    --out-dir "$OUT" \
    --threads "$THREADS"

# 2. Infer clean 15-taxon Plastid CDS tree (100% GenBank .gb plastomes, no noisy D. zeylanicus draft)
echo "--- Running IQ-TREE on clean 15-taxon Plastid CDS supermatrix ---"
"$IQTREE_BIN" -s "$OUT/cp/cp_cds_supermatrix.fasta" -p "$OUT/cp/cp_cds_partitions.nex" \
    -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max 16 -o "Theobroma_cacao" \
    --prefix "$OUT/trees/cp_cds_clean" --redo

"$IQTREE_BIN" -S "$OUT/cp/genes_aln" -m MFP -T AUTO --threads-max 16 --prefix "$OUT/trees/cp_loci" --redo
"$IQTREE_BIN" -t "$OUT/trees/cp_cds_clean.treefile" --gcf "$OUT/trees/cp_loci.treefile" \
    -s "$OUT/cp/cp_cds_supermatrix.fasta" --scf 100 -T 16 \
    --prefix "$OUT/trees/cp_cds_concordance" --redo

# 3. Infer 4 Mitochondrial sensitivity trees (16 taxa)
echo "--- Running 4-Matrix Mitochondrial Sensitivity Analyses ---"
"$IQTREE_BIN" -s "$OUT/mito/M1_NT_unpartitioned.fasta" \
    -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max 16 -o "Theobroma_cacao" \
    --prefix "$OUT/trees/M1_NT_unpartitioned" --redo

"$IQTREE_BIN" -s "$OUT/mito/M1_NT_unpartitioned.fasta" -p "$OUT/mito/M2_codon_partitions.nex" \
    -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max 16 -o "Theobroma_cacao" \
    --prefix "$OUT/trees/M2_NT_codon_part" --redo

"$IQTREE_BIN" -s "$OUT/mito/M3_NT_RNAedit_masked.fasta" -p "$OUT/mito/M2_codon_partitions.nex" \
    -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max 16 -o "Theobroma_cacao" \
    --prefix "$OUT/trees/M3_NT_RNAedit_masked" --redo

"$IQTREE_BIN" -s "$OUT/mito/M4_AA_protein.fasta" \
    -m MFP -B 1000 --alrt 1000 -T AUTO --threads-max 16 -o "Theobroma_cacao" \
    --prefix "$OUT/trees/M4_AA_protein" --redo

# 4. Single-gene mitochondrial trees + gCF/sCF mapped onto BOTH Mito tree and Nuclear 16-taxon topology
"$IQTREE_BIN" -S "$OUT/mito/genes_nt_aln" -m MFP -T AUTO --threads-max 16 --prefix "$OUT/trees/mito_loci" --redo

"$IQTREE_BIN" -t "$OUT/trees/M2_NT_codon_part.treefile" --gcf "$OUT/trees/mito_loci.treefile" \
    -s "$OUT/mito/M1_NT_unpartitioned.fasta" --scf 100 -T 16 \
    --prefix "$OUT/trees/mito_on_mito_concordance" --redo

"$IQTREE_BIN" -t "$OUT/mito/nuclear_topology_16taxa.nwk" --gcf "$OUT/trees/mito_loci.treefile" \
    -s "$OUT/mito/M1_NT_unpartitioned.fasta" --scf 100 -T 16 \
    --prefix "$OUT/trees/mito_on_nuclear_concordance" --redo

# 5A. 16-taxon AU Topology Test: Mitochondrial (M2) vs. Nuclear (16 taxa)
cat "$OUT/trees/M2_NT_codon_part.treefile" \
    "$OUT/mito/nuclear_topology_16taxa.nwk" > "$OUT/trees/candidate_topologies_16taxa.trees"

"$IQTREE_BIN" -s "$OUT/mito/M1_NT_unpartitioned.fasta" -p "$OUT/mito/M2_codon_partitions.nex" \
    -z "$OUT/trees/candidate_topologies_16taxa.trees" -n 0 -zb 10000 -au -T AUTO --threads-max 16 \
    --prefix "$OUT/trees/mito_AU_test_16taxa" --redo

# 5B. 15-taxon AU Topology Test: Mitochondrial (M2 pruned) vs. Nuclear (15) vs. Plastid (15)
python3 - <<PYEOF
from Bio import Phylo
t = Phylo.read("$OUT/trees/M2_NT_codon_part.treefile", "newick")
t.prune("Dipterocarpus_zeylanicus")
Phylo.write(t, "$OUT/trees/M2_15taxa_pruned.nwk", "newick")
PYEOF

cat "$OUT/trees/M2_15taxa_pruned.nwk" \
    "$OUT/mito/nuclear_topology_15taxa.nwk" \
    "$OUT/trees/cp_cds_clean.treefile" > "$OUT/trees/candidate_topologies_15taxa.trees"

"$IQTREE_BIN" -s "$OUT/mito/M1_NT_15taxa.fasta" -p "$OUT/mito/M2_codon_partitions.nex" \
    -z "$OUT/trees/candidate_topologies_15taxa.trees" -n 0 -zb 10000 -au -T AUTO --threads-max 16 \
    --prefix "$OUT/trees/mito_AU_test_15taxa" --redo

# 6. Clean RNA Editing & HyPhy Selection (intact native PCGs, per-gene pruned tree, RNA-edit overlap, BH-FDR)
python3 "$PY_DIR/04_selection_and_rna_edit.py" \
    --genes-dir "$OUT/mito/genes_nt_aln" \
    --species-tree "$OUT/mito/nuclear_topology_16taxa.nwk" \
    --rna-edit-tsv "$RNA_EDIT_TSV" \
    --edit-map-tsv "$OUT/mito/rna_edit_alignment_map.tsv" \
    --out-dir "$OUT/selection" \
    --threads "$THREADS"

echo "=== [Step 4] Complete ==="
