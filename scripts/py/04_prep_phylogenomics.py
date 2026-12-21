#!/usr/bin/env python3
"""
Step 4 helper (part 1, fixed):
1. Extract intact shared plastid CDS from the 15 complete GenBank (.gb) plastomes in CP_REF_DIR
   (excluding the unpolished noisy draft Dipterocarpus_zeylanicus_cp.fasta with ~5% frameshift indels),
   codon-align via AA translation + MAFFT, and emit supermatrix + gene partitions.
2. Extract intact native mitochondrial PCGs from MT_COMBINED_DIR (excluding MTPT ndhB and truncated
   pseudogenes sdh3/sdh4), codon-align via AA translation + MAFFT, and emit 4 sensitivity matrices:
     - M1_NT_unpartitioned.fasta (16 taxa) + M1_NT_15taxa.fasta (matching 15-taxon plastid tree)
     - M2_codon_partitions.nex (1st+2nd vs 3rd codon positions)
     - M3_NT_RNAedit_masked.fasta (masks predicted C-to-U edited positions to N)
     - M4_AA_protein.fasta
3. Properly parse nc.treefile (normalizing unquoted spaces BEFORE Newick parsing so Biopython
   does not truncate names!) and emit verified nuclear_topology_16taxa.nwk & nuclear_topology_15taxa.nwk.
"""

import argparse
import copy
import glob
import io
import os
import re
import subprocess
import pandas as pd
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


TAXON_MAP_CP = {
    "Anthoshorea_henryana_MZ160995.1": "Shorea_henryana",
    "Anthoshorea_roxburghii_MZ160996.1": "Shorea_roxburghii",
    "Rubroshorea_leprosula_MZ160997.1": "Shorea_leprosula",
    "CH1": "CH1_Parashorea_chinensis",
    "CH2": "CH2_Parashorea_chinensis",
    "VN1": "VN1_Parashorea_chinensis",
    "Dipterocarpus_alatus_NC_058777.1": "Dipterocarpus_alatus",
    "Dipterocarpus_gracilis_MZ160991.1": "Dipterocarpus_gracilis",
    "Dipterocarpus_intricatus_MZ160992.1": "Dipterocarpus_intricatus",
    "Hopea_mollissima_MZ160993.1": "Hopea_mollissima",
    "Hopea_odorata_MZ160994.1": "Hopea_odorata",
    "Vatica_odorata_NC_054172.1": "Vatica_odorata",
    "Vatica_rassak_NC_058774.1": "Vatica_rassak",
    "Vatica_xishuangbannaensis_NC_058773.1": "Vatica_xishuangbannaensis",
    "cacao_cp": "Theobroma_cacao",
}

TAXON_MAP_MT = {
    "01_Vra_combined": "Vatica_rassak",
    "02_Vod_combined": "Vatica_odorata",
    "03_Vxi_combined": "Vatica_xishuangbannaensis",
    "04_Dgr_combined": "Dipterocarpus_gracilis",
    "05_Din_combined": "Dipterocarpus_intricatus",
    "06_Dal_combined": "Dipterocarpus_alatus",
    "07_Dze_combined": "Dipterocarpus_zeylanicus",
    "09_Sle_combined": "Shorea_leprosula",
    "10_Sro_combined": "Shorea_roxburghii",
    "11_She_combined": "Shorea_henryana",
    "12_Hod_combined": "Hopea_odorata",
    "13_Hmo_combined": "Hopea_mollissima",
    "CH1": "CH1_Parashorea_chinensis",
    "CH2": "CH2_Parashorea_chinensis",
    "VN1": "VN1_Parashorea_chinensis",
    "cacao_mt": "Theobroma_cacao",
}

EXCLUDED_MT_GENES = {"ndhb", "sdh3", "sdh4", "orf516", "orf413"}


def run_mafft(in_fa, out_fa, threads):
    cmd = ["mafft", "--quiet", "--thread", str(min(threads, 16)), "--auto", in_fa]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    with open(out_fa, "w") as f:
        f.write(res.stdout)


def codon_align_gene(nt_records, tmp_dir, gene, threads, table=11):
    aa_recs = []
    clean_nt = {}
    for taxon, nt_seq in nt_records.items():
        seq_str = str(nt_seq).upper().replace("-", "")
        trim_len = (len(seq_str) // 3) * 3
        seq_str = seq_str[:trim_len]
        if trim_len < 90:
            continue
        aa = str(Seq(seq_str).translate(table=table))
        if aa.endswith("*"):
            aa = aa[:-1]
            seq_str = seq_str[:-3]
        if aa.count("*") > 2:
            continue
        aa = aa.replace("*", "X")
        aa_recs.append(SeqRecord(Seq(aa), id=taxon, description=""))
        clean_nt[taxon] = seq_str

    if len(aa_recs) < 10:
        return None, None

    aa_in = os.path.join(tmp_dir, f"{gene}.aa.raw.fasta")
    aa_aln = os.path.join(tmp_dir, f"{gene}.aa.aln.fasta")
    SeqIO.write(aa_recs, aa_in, "fasta")
    run_mafft(aa_in, aa_aln, threads)

    aligned_aa = {r.id: str(r.seq) for r in SeqIO.parse(aa_aln, "fasta")}
    aligned_nt = {}
    for taxon, aa_str in aligned_aa.items():
        raw = clean_nt[taxon]
        codons = []
        idx = 0
        for ch in aa_str:
            if ch == "-":
                codons.append("---")
            else:
                codons.append(raw[idx:idx + 3])
                idx += 3
        aligned_nt[taxon] = "".join(codons)
    return aligned_nt, aligned_aa


def trim_gap_columns(aligned_nt, aligned_aa, max_gap_frac=0.5):
    taxa = list(aligned_nt.keys())
    aln_len = len(aligned_nt[taxa[0]])
    n_codons = aln_len // 3
    kept_codons = []
    for c in range(n_codons):
        gaps = sum(1 for t in taxa if aligned_nt[t][3*c:3*c+3] == "---")
        if gaps / len(taxa) <= max_gap_frac:
            kept_codons.append(c)
    if not kept_codons:
        return None, None, []
    nt_out = {t: "".join(aligned_nt[t][3*c:3*c+3] for c in kept_codons) for t in taxa}
    aa_out = {t: "".join(aligned_aa[t][c] for c in kept_codons) for t in taxa}
    return nt_out, aa_out, kept_codons


def prepare_plastid_cds(cp_ref_dir, out_cp_dir, threads):
    """Extract clean plastid CDS from the 15 complete GenBank (.gb) plastomes (excluding noisy draft D. zeylanicus)."""
    genes_by_taxon = {}
    for gb_path in sorted(glob.glob(os.path.join(cp_ref_dir, "*.gb"))):
        base = os.path.basename(gb_path).replace(".gb", "")
        taxon = TAXON_MAP_CP.get(base, base)
        genes_by_taxon[taxon] = {}
        for rec in SeqIO.parse(gb_path, "genbank"):
            for feat in rec.features:
                if feat.type != "CDS":
                    continue
                g = feat.qualifiers.get("gene", [""])[0].strip().lower()
                if not g or g in genes_by_taxon[taxon]:
                    continue
                try:
                    seq = str(feat.extract(rec.seq)).upper()
                    genes_by_taxon[taxon][g] = seq
                except Exception:
                    continue

    all_taxa = sorted(genes_by_taxon.keys())
    all_genes = sorted({g for td in genes_by_taxon.values() for g in td})
    genes_aln_dir = os.path.join(out_cp_dir, "genes_aln")
    os.makedirs(genes_aln_dir, exist_ok=True)
    os.makedirs(os.path.join(out_cp_dir, "tmp"), exist_ok=True)
    # Remove stale gene alignments from prior run
    for old_f in glob.glob(os.path.join(genes_aln_dir, "*.fasta")):
        os.remove(old_f)

    concat = {t: [] for t in all_taxa}
    parts = []
    pos = 1
    for g in all_genes:
        present = {t: genes_by_taxon[t][g] for t in all_taxa if g in genes_by_taxon[t]}
        if len(present) < len(all_taxa) - 1:
            continue
        nt_aln, aa_aln = codon_align_gene(present, os.path.join(out_cp_dir, "tmp"), g, threads, table=11)
        if not nt_aln:
            continue
        nt_trim, _, _ = trim_gap_columns(nt_aln, aa_aln)
        if not nt_trim:
            continue
        L = len(next(iter(nt_trim.values())))
        gene_fa = os.path.join(genes_aln_dir, f"{g}.fasta")
        SeqIO.write([SeqRecord(Seq(nt_trim[t]), id=t, description="") for t in sorted(nt_trim)], gene_fa, "fasta")
        for t in all_taxa:
            concat[t].append(nt_trim[t] if t in nt_trim else "-" * L)
        parts.append(f"charset {g} = {pos}-{pos + L - 1};")
        pos += L

    super_fa = os.path.join(out_cp_dir, "cp_cds_supermatrix.fasta")
    SeqIO.write([SeqRecord(Seq("".join(concat[t])), id=t, description="") for t in all_taxa], super_fa, "fasta")
    with open(os.path.join(out_cp_dir, "cp_cds_partitions.nex"), "w") as f:
        f.write("#nexus\nbegin sets;\n" + "\n".join(parts) + "\nend;\n")
    print(f"Plastid clean CDS supermatrix: {len(all_taxa)} taxa (15 complete GenBank plastomes), {len(parts)} genes, {pos-1} nt")
    return all_taxa


def parse_rna_edit_sites(tsv_path):
    edits = {}
    with open(tsv_path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            m = re.match(r"chr\d+_([^_]+)_CDS.*!(\d+)$", parts[0])
            if m:
                edits.setdefault(m.group(1).lower(), set()).add(int(m.group(2)))
    return edits


def prepare_mito_matrices(mt_dir, rna_edit_tsv, out_mt_dir, threads):
    genes_by_taxon = {}
    for fa in sorted(glob.glob(os.path.join(mt_dir, "*_CDS.fasta"))):
        base = os.path.basename(fa).replace("_CDS.fasta", "")
        taxon = TAXON_MAP_MT.get(base)
        if not taxon:
            continue
        genes_by_taxon[taxon] = {}
        for rec in SeqIO.parse(fa, "fasta"):
            g = rec.id.replace(f"{base}_", "").strip().lower()
            if g in EXCLUDED_MT_GENES:
                continue
            seq = str(rec.seq).upper()
            if g not in genes_by_taxon[taxon] or len(seq) > len(genes_by_taxon[taxon][g]):
                genes_by_taxon[taxon][g] = seq

    all_taxa = sorted(genes_by_taxon.keys())
    all_genes = sorted({g for td in genes_by_taxon.values() for g in td})
    edits = parse_rna_edit_sites(rna_edit_tsv)

    os.makedirs(os.path.join(out_mt_dir, "genes_nt_aln"), exist_ok=True)
    os.makedirs(os.path.join(out_mt_dir, "genes_aa_aln"), exist_ok=True)
    os.makedirs(os.path.join(out_mt_dir, "tmp"), exist_ok=True)

    m1_concat = {t: [] for t in all_taxa}
    m3_concat = {t: [] for t in all_taxa}
    m4_concat = {t: [] for t in all_taxa}
    c12_ranges, c3_ranges = [], []
    edit_map_rows = []
    pos_nt = 1

    kept_genes = 0
    for g in all_genes:
        lens = [len(genes_by_taxon[t][g]) for t in all_taxa if g in genes_by_taxon[t]]
        if len(lens) < 12:
            continue
        med_len = sorted(lens)[len(lens) // 2]
        if med_len < 150:
            continue
        present = {t: genes_by_taxon[t][g] for t in all_taxa
                   if g in genes_by_taxon[t] and len(genes_by_taxon[t][g]) >= 0.5 * med_len}
        if len(present) < 12:
            continue

        nt_aln, aa_aln = codon_align_gene(present, os.path.join(out_mt_dir, "tmp"), g, threads, table=1)
        if not nt_aln:
            continue
        nt_trim, aa_trim, kept_codons = trim_gap_columns(nt_aln, aa_aln)
        if not nt_trim:
            continue

        kept_genes += 1
        L = len(next(iter(nt_trim.values())))
        Laa = len(next(iter(aa_trim.values())))

        SeqIO.write([SeqRecord(Seq(nt_trim[t]), id=t, description="") for t in sorted(nt_trim)],
                    os.path.join(out_mt_dir, "genes_nt_aln", f"{g}.fasta"), "fasta")
        SeqIO.write([SeqRecord(Seq(aa_trim[t]), id=t, description="") for t in sorted(aa_trim)],
                    os.path.join(out_mt_dir, "genes_aa_aln", f"{g}.fasta"), "fasta")

        masked_nt = {t: list(nt_trim[t]) if t in nt_trim else ["-"] * L for t in all_taxa}
        if "VN1_Parashorea_chinensis" in nt_aln and g in edits:
            vn_full = nt_aln["VN1_Parashorea_chinensis"]
            kept_set = {orig_c: new_c for new_c, orig_c in enumerate(kept_codons)}
            vn_pos = 0
            for orig_idx, base_ch in enumerate(vn_full):
                if base_ch != "-":
                    vn_pos += 1
                    if vn_pos in edits[g]:
                        orig_c = orig_idx // 3
                        off = orig_idx % 3
                        if orig_c in kept_set:
                            trim_c = kept_set[orig_c]
                            trim_nt_idx = 3 * trim_c + off
                            for t in all_taxa:
                                if masked_nt[t][trim_nt_idx] != "-":
                                    masked_nt[t][trim_nt_idx] = "N"
                            edit_map_rows.append({"gene": g, "vn1_cds_pos": vn_pos, "trimmed_codon_1based": trim_c + 1})

        for t in all_taxa:
            m1_concat[t].append(nt_trim[t] if t in nt_trim else "-" * L)
            m3_concat[t].append("".join(masked_nt[t]))
            m4_concat[t].append(aa_trim[t] if t in aa_trim else "-" * Laa)

        c12_ranges.append(f"{pos_nt}-{pos_nt + L - 1}\\3")
        c12_ranges.append(f"{pos_nt + 1}-{pos_nt + L - 1}\\3")
        c3_ranges.append(f"{pos_nt + 2}-{pos_nt + L - 1}\\3")
        pos_nt += L

    SeqIO.write([SeqRecord(Seq("".join(m1_concat[t])), id=t, description="") for t in all_taxa],
                os.path.join(out_mt_dir, "M1_NT_unpartitioned.fasta"), "fasta")
    SeqIO.write([SeqRecord(Seq("".join(m1_concat[t])), id=t, description="") for t in all_taxa if t != "Dipterocarpus_zeylanicus"],
                os.path.join(out_mt_dir, "M1_NT_15taxa.fasta"), "fasta")
    SeqIO.write([SeqRecord(Seq("".join(m3_concat[t])), id=t, description="") for t in all_taxa],
                os.path.join(out_mt_dir, "M3_NT_RNAedit_masked.fasta"), "fasta")
    SeqIO.write([SeqRecord(Seq("".join(m4_concat[t])), id=t, description="") for t in all_taxa],
                os.path.join(out_mt_dir, "M4_AA_protein.fasta"), "fasta")

    with open(os.path.join(out_mt_dir, "M2_codon_partitions.nex"), "w") as f:
        f.write("#nexus\nbegin sets;\n")
        f.write("charset pos12 = " + " ".join(c12_ranges) + ";\n")
        f.write("charset pos3 = " + " ".join(c3_ranges) + ";\n")
        f.write("end;\n")

    pd.DataFrame(edit_map_rows).to_csv(os.path.join(out_mt_dir, "rna_edit_alignment_map.tsv"), sep="\t", index=False)
    print(f"Mito sensitivity matrices: {len(all_taxa)} taxa, {kept_genes} intact native PCGs, {pos_nt-1} nt, {len(edit_map_rows)} mapped RNA-edit sites masked in M3")
    return all_taxa


def harmonize_nuclear_tree(nc_tree_path, out_nwk_16, out_nwk_15, expected_16):
    """Fix Biopython unquoted-space truncation by converting spaces inside taxon labels BEFORE parsing."""
    raw = open(nc_tree_path).read().strip()

    # Replace spaces inside Newick tip labels (segments between '(' or ',' and ':')
    def fix_label(m):
        prefix, label = m.group(1), m.group(2).strip()
        label = re.sub(r"\s+", "_", label)
        if label == "Outgroup_Theobroma_cacao":
            label = "Theobroma_cacao"
        return f"{prefix}{label}:"

    fixed_raw = re.sub(r"([,(])([^():,;]+):", fix_label, raw)
    tree16 = Phylo.read(io.StringIO(fixed_raw), "newick")
    for clade in tree16.get_nonterminals():
        clade.confidence = None
        clade.name = None

    tips16 = sorted(c.name for c in tree16.get_terminals())
    if tips16 != sorted(expected_16):
        raise ValueError(f"Nuclear tree tips mismatch!\nTree: {tips16}\nExpected: {sorted(expected_16)}")

    Phylo.write(tree16, out_nwk_16, "newick")

    tree15 = copy.deepcopy(tree16)
    tree15.prune("Dipterocarpus_zeylanicus")
    Phylo.write(tree15, out_nwk_15, "newick")
    print(f"Verified harmonized nuclear topologies: 16-taxon ({len(tips16)} tips) & 15-taxon (pruned D. zeylanicus)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cp-ref-dir", required=True)
    ap.add_argument("--mt-dir", required=True)
    ap.add_argument("--rna-edit-tsv", required=True)
    ap.add_argument("--nc-tree", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    prepare_plastid_cds(args.cp_ref_dir, os.path.join(args.out_dir, "cp"), args.threads)
    mt_taxa = prepare_mito_matrices(args.mt_dir, args.rna_edit_tsv, os.path.join(args.out_dir, "mito"), args.threads)
    harmonize_nuclear_tree(
        args.nc_tree,
        os.path.join(args.out_dir, "mito", "nuclear_topology_16taxa.nwk"),
        os.path.join(args.out_dir, "mito", "nuclear_topology_15taxa.nwk"),
        mt_taxa,
    )


if __name__ == "__main__":
    main()
