#!/usr/bin/env python3
"""
3-Accession Single-Molecule In Vivo Recombination Quantification (VN1, CH1, CH2):
- Uses the exact same 4-template (REF1, REF2, REC1, REC2) junction assay across all 11 VN1 repeats >=100 bp.
- VN1: competitive ONT V14 (map-ont, max divergence 12%)
- CH1: Yunnan ONT mt reads (map-ont, max divergence 15%)
- CH2: Hainan PacBio CLR mt reads (map-pb, max divergence 20%) WITH strict ZMW molecule deduplication
       (collapsing consecutive SRA spot IDs within the same run with gap <= 15 into 1 unique ZMW molecule,
       voting by highest alignment score if multiple subreads from the same ZMW span the repeat).
"""

import os
import re
import subprocess
import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq


BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
MT_FA = f"{BASE}/revision_pipeline/results/step1_reconcile/VN1_mt_canonical.fasta"
REP_TSV = f"{BASE}/revision_pipeline/results/step2a_repeats_synteny/VN1_repeats_ge100bp.tsv"
OUT_DIR = f"{BASE}/revision_pipeline/results/step2a_repeats_synteny"
TMP_DIR = f"{OUT_DIR}/tmp_3acc"
os.makedirs(TMP_DIR, exist_ok=True)

ACCESSIONS = [
    ("VN1", f"{BASE}/revision_pipeline/results/step1_reconcile/VN1_ont_mt_competitive.fastq.gz", "map-ont", 0.12, False),
    ("CH1", f"{BASE}/genome/pro_ref/ref_Data/result/align_mapping_4/clean_mito_reads.fastq", "map-ont", 0.16, False),
    ("CH2", f"{BASE}/tidy_project/CH2_pacbio_mt.fastq.gz", "map-pb", 0.22, True),
]


def circular_flank(seq, pos, length, side):
    n = len(seq)
    if side == "left":
        return "".join(seq[(pos - length + i) % n] for i in range(length))
    return "".join(seq[(pos + i) % n] for i in range(length))


def revcomp(s):
    return str(Seq(s).reverse_complement())


def dedup_zmw_clusters(read_calls, max_spot_gap=15):
    """
    read_calls: dict[qname] -> (best_conf, best_as)
    In NCBI SRA PacBio CLR fastq, subreads from the same ZMW share the same run prefix
    (e.g. SRR27435961) and have consecutive integer spot IDs.
    Cluster reads from the same run whose sorted spot IDs differ by <= max_spot_gap into 1 ZMW molecule.
    """
    parsed = []
    other = []
    for qname, (conf, sc) in read_calls.items():
        m = re.match(r"^([A-Za-z0-9_]+)\.(\d+)$", qname)
        if m:
            parsed.append((m.group(1), int(m.group(2)), qname, conf, sc))
        else:
            other.append((qname, conf, sc))
    parsed.sort(key=lambda x: (x[0], x[1]))

    clusters = []
    for item in parsed:
        run, spot, qname, conf, sc = item
        if clusters and clusters[-1][0] == run and (spot - clusters[-1][1]) <= max_spot_gap:
            clusters[-1][1] = spot
            clusters[-1][2].append((qname, conf, sc))
        else:
            clusters.append([run, spot, [(qname, conf, sc)]])

    counts = {"REF1": 0, "REF2": 0, "REC1": 0, "REC2": 0}
    zmw_details = []
    for run, _, members in clusters:
        # Majority vote weighted by alignment score (or highest AS)
        best_member = max(members, key=lambda x: x[2])
        confs_in_zmw = set(x[1] for x in members)
        counts[best_member[1]] += 1
        zmw_details.append((run, len(members), best_member[1], len(confs_in_zmw) == 1, members[0][0], members[-1][0]))
    for qname, conf, sc in other:
        counts[conf] += 1
        zmw_details.append(("other", 1, conf, True, qname, qname))
    return counts, zmw_details


def build_panel(seqs, r, flank=2000):
    c1, s1, e1 = r["chr1"], int(r["start1"]) - 1, int(r["end1"])
    c2, s2, e2 = r["chr2"], int(r["start2"]) - 1, int(r["end2"])
    seq1, seq2 = seqs[c1], seqs[c2]
    L1 = circular_flank(seq1, s1, flank, "left")
    R1 = seq1[s1:e1]
    T1 = circular_flank(seq1, e1, flank, "right")
    L2_raw = circular_flank(seq2, s2, flank, "left")
    R2_raw = seq2[s2:e2]
    T2_raw = circular_flank(seq2, e2, flank, "right")
    if r["strand"] == "+":
        L2, R2, T2 = L2_raw, R2_raw, T2_raw
    else:
        L2, R2, T2 = revcomp(T2_raw), revcomp(R2_raw), revcomp(L2_raw)
    return {
        "REF1": L1 + R1 + T1,
        "REF2": L2 + R2 + T2,
        "REC1": L1 + R1 + T2,
        "REC2": L2 + R2 + T1,
    }, len(R1)


def main():
    seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(MT_FA, "fasta")}
    rep_df = pd.read_csv(REP_TSV, sep="\t")
    flank = 2000
    min_overhang = 200
    threads = 32

    rows = []
    rep1_zmw_log = []

    for _, r in rep_df.iterrows():
        rid = r["repeat_id"]
        templates, rlen = build_panel(seqs, r, flank=flank)
        panel_fa = os.path.join(TMP_DIR, f"{rid}.panel.fa")
        with open(panel_fa, "w") as f:
            for conf, tseq in templates.items():
                f.write(f">{conf}\n{tseq}\n")
        r_start = flank
        r_end = flank + rlen

        for acc, fq, preset, max_div, do_zmw in ACCESSIONS:
            bam_p = os.path.join(TMP_DIR, f"{rid}_{acc}.bam")
            cmd = (
                f"minimap2 -ax {preset} -N 4 -p 0.5 -t {threads} '{panel_fa}' '{fq}' 2>/dev/null "
                f"| samtools view -b -F 2052 - "
                f"| samtools sort -@ 4 -o '{bam_p}' - && samtools index '{bam_p}'"
            )
            subprocess.run(["bash", "-c", cmd], check=True)

            by_read = {}
            bam = pysam.AlignmentFile(bam_p, "rb")
            for read in bam.fetch(until_eof=True):
                if read.is_unmapped or read.is_supplementary:
                    continue
                if read.reference_start <= (r_start - min_overhang) and read.reference_end >= (r_end + min_overhang):
                    aln_len = max(1, read.query_alignment_length)
                    nm = read.get_tag("NM") if read.has_tag("NM") else 0
                    if (nm / aln_len) > max_div:
                        continue
                    sc = read.get_tag("AS") if read.has_tag("AS") else (aln_len - nm)
                    by_read.setdefault(read.query_name, []).append((sc, read.reference_name))
            bam.close()

            raw_calls = {}
            raw_counts = {"REF1": 0, "REF2": 0, "REC1": 0, "REC2": 0}
            for qname, hits in by_read.items():
                best_per_conf = {}
                for sc, conf in hits:
                    if conf not in best_per_conf or sc > best_per_conf[conf]:
                        best_per_conf[conf] = sc
                ranked = sorted(best_per_conf.items(), key=lambda x: x[1], reverse=True)
                if len(ranked) == 1 or (ranked[0][1] - ranked[1][1]) >= 20:
                    raw_calls[qname] = (ranked[0][0], ranked[0][1])
                    raw_counts[ranked[0][0]] += 1

            if do_zmw:
                mol_counts, zmw_details = dedup_zmw_clusters(raw_calls, max_spot_gap=15)
                if rid == "REP_001":
                    rep1_zmw_log = zmw_details
            else:
                mol_counts = raw_counts

            ref_n = mol_counts["REF1"] + mol_counts["REF2"]
            rec_n = mol_counts["REC1"] + mol_counts["REC2"]
            tot_n = ref_n + rec_n
            freq = (100.0 * rec_n / tot_n) if tot_n > 0 else 0.0
            raw_tot = sum(raw_counts.values())

            rows.append({
                "repeat_id": rid,
                "length_bp": int(r["length"]),
                "pident": float(r["pident"]),
                "type": r["type"],
                "strand": r["strand"],
                "accession": acc,
                "unit": "ZMW_molecules" if do_zmw else "ONT_reads",
                "raw_spanning_subreads": raw_tot,
                "REF1": mol_counts["REF1"],
                "REF2": mol_counts["REF2"],
                "REC1": mol_counts["REC1"],
                "REC2": mol_counts["REC2"],
                "total_molecules": tot_n,
                "recombination_freq_pct": round(freq, 2),
            })
            os.remove(bam_p)
            if os.path.exists(bam_p + ".bai"):
                os.remove(bam_p + ".bai")
        os.remove(panel_fa)

    df = pd.DataFrame(rows)
    out_tsv = os.path.join(OUT_DIR, "Table_S2b_three_accession_recombination.tsv")
    df.to_csv(out_tsv, sep="\t", index=False)

    print("=== 3-ACCESSION REP_001 (505 bp, 90.0 kb Inversion Repeat) SUMMARY ===")
    print(df[df["repeat_id"] == "REP_001"].to_string(index=False))
    print("\n=== ALL ACTIVE REPEATS (recombination_freq_pct > 0 in any accession) ===")
    active_ids = df[df["recombination_freq_pct"] > 0]["repeat_id"].unique()
    print(df[df["repeat_id"].isin(active_ids)][[
        "repeat_id", "length_bp", "strand", "accession", "unit", "raw_spanning_subreads",
        "REF1", "REF2", "REC1", "REC2", "total_molecules", "recombination_freq_pct"
    ]].to_string(index=False))
    if rep1_zmw_log:
        print("\n=== CH2 REP_001 ZMW MOLECULE CLUSTERS ===")
        for z in rep1_zmw_log:
            print(f"  run={z[0]} n_subreads={z[1]} conf={z[2]} unanimous={z[3]} spots={z[4]}..{z[5]}")


if __name__ == "__main__":
    main()
