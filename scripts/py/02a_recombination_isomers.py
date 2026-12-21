#!/usr/bin/env python3
"""
Step 2a helper (fixed):
1. Find all intra- and inter-chromosomal repeats >= min_repeat_len (>= min_pident) via self-BLAST.
2. For EACH repeat pair independently, build a 4-template junction reference (REF1, REF2, REC1, REC2)
   so unrelated repeats never compete for MAPQ, and map competitive VN1 mtDNA ONT reads without a
   hard MAPQ>=10 cutoff (which previously dropped valid spanning reads sharing 2 kb flanks).
3. Assign each read to its single highest-scoring conformation (by alignment score AS tag) if it
   spans >= min_overhang bp into unique sequence on BOTH sides of the repeat with <=12% divergence.
4. Compute exact recombination frequency (%) and plot active repeat-mediated isomers (Fig S1).
"""

import argparse
import os
import subprocess
import matplotlib.pyplot as plt
import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq


def circular_flank(seq, pos, length, side):
    n = len(seq)
    if side == "left":
        return "".join(seq[(pos - length + i) % n] for i in range(length))
    return "".join(seq[(pos + i) % n] for i in range(length))


def revcomp(s):
    return str(Seq(s).reverse_complement())


def find_repeats(mt_fasta, min_len, min_pident):
    cmd = [
        "blastn", "-query", mt_fasta, "-subject", mt_fasta,
        "-task", "blastn", "-evalue", "1e-5",
        "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    seen = set()
    pairs = []
    for line in res.stdout.strip().splitlines():
        q, s, pid, aln_len, qs, qe, ss, se = line.split("\t")
        pid, aln_len = float(pid), int(aln_len)
        qs, qe, ss, se = int(qs), int(qe), int(ss), int(se)
        if aln_len < min_len or pid < min_pident:
            continue
        if q == s and qs == ss and qe == se:
            continue
        q1, q2 = min(qs, qe), max(qs, qe)
        s1, s2 = min(ss, se), max(ss, se)
        strand = "+" if ss < se else "-"
        if q == s and abs(q1 - s1) < 50:
            continue
        key = tuple(sorted([(q, q1, q2), (s, s1, s2)]))
        if key in seen:
            continue
        seen.add(key)
        pairs.append({
            "chr1": q, "start1": q1, "end1": q2,
            "chr2": s, "start2": s1, "end2": s2,
            "strand": strand, "length": aln_len, "pident": pid,
            "type": "Intra-chromosomal" if q == s else "Inter-chromosomal",
        })
    df = pd.DataFrame(pairs)
    if not df.empty:
        df = df.sort_values(["length", "pident"], ascending=[False, False]).reset_index(drop=True)
        df.insert(0, "repeat_id", [f"REP_{i+1:03d}" for i in range(len(df))])
    return df


def evaluate_repeat(seqs, r, ont_fastq, tmp_dir, flank, min_overhang, threads):
    rid = r["repeat_id"]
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
        L2 = revcomp(T2_raw)
        R2 = revcomp(R2_raw)
        T2 = revcomp(L2_raw)

    templates = {
        "REF1": L1 + R1 + T1,
        "REF2": L2 + R2 + T2,
        "REC1": L1 + R1 + T2,
        "REC2": L2 + R2 + T1,
    }
    panel_fa = os.path.join(tmp_dir, f"{rid}.panel.fasta")
    bam_path = os.path.join(tmp_dir, f"{rid}.bam")
    with open(panel_fa, "w") as f:
        for conf, tseq in templates.items():
            f.write(f">{conf}\n{tseq}\n")

    # Keep primary + secondary alignments on this 4-template panel so we can strictly verify
    # that the winning conformation beats all other conformations in alignment score (AS).
    cmd = (
        f"minimap2 -ax map-ont -N 4 -p 0.5 -t {min(threads, 32)} '{panel_fa}' '{ont_fastq}' "
        f"| samtools view -b -F 2052 - "
        f"| samtools sort -@ 4 -o '{bam_path}' - && samtools index '{bam_path}'"
    )
    subprocess.run(["bash", "-c", cmd], check=True)

    r_start = flank
    r_end = flank + len(R1)
    # Collect spanning candidates per read: read_name -> list[(AS, conf)]
    by_read = {}
    bam = pysam.AlignmentFile(bam_path, "rb")
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped or read.is_supplementary:
            continue
        if read.reference_start <= (r_start - min_overhang) and read.reference_end >= (r_end + min_overhang):
            aln_len = max(1, read.query_alignment_length)
            nm = read.get_tag("NM") if read.has_tag("NM") else 0
            if (nm / aln_len) > 0.12:
                continue
            as_score = read.get_tag("AS") if read.has_tag("AS") else aln_len - nm
            conf = read.reference_name
            by_read.setdefault(read.query_name, []).append((as_score, conf))
    bam.close()

    counts = {"REF1": 0, "REF2": 0, "REC1": 0, "REC2": 0}
    for qname, hits in by_read.items():
        # Deduplicate per conformation keeping highest AS
        best_per_conf = {}
        for sc, conf in hits:
            if conf not in best_per_conf or sc > best_per_conf[conf]:
                best_per_conf[conf] = sc
        ranked = sorted(best_per_conf.items(), key=lambda x: x[1], reverse=True)
        # Require winning conformation to strictly beat runner-up by >= 20 AS points (unambiguous flank)
        if len(ranked) == 1 or (ranked[0][1] - ranked[1][1]) >= 20:
            counts[ranked[0][0]] += 1

    os.remove(panel_fa)
    os.remove(bam_path)
    if os.path.exists(bam_path + ".bai"):
        os.remove(bam_path + ".bai")
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mt-fasta", required=True)
    ap.add_argument("--ont-fastq", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--min-repeat-len", type=int, default=100)
    ap.add_argument("--min-pident", type=float, default=90.0)
    ap.add_argument("--flank", type=int, default=2000)
    ap.add_argument("--min-overhang", type=int, default=200)
    args = ap.parse_args()

    tmp_dir = os.path.join(args.out_dir, "tmp_panels")
    os.makedirs(tmp_dir, exist_ok=True)

    seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(args.mt_fasta, "fasta")}
    rep_df = find_repeats(args.mt_fasta, args.min_repeat_len, args.min_pident)
    rep_tsv = os.path.join(args.out_dir, "VN1_repeats_ge100bp.tsv")
    rep_df.to_csv(rep_tsv, sep="\t", index=False)
    print(f"Found {len(rep_df)} repeat pairs >= {args.min_repeat_len} bp (>= {args.min_pident}% id).")
    if rep_df.empty:
        return

    res_rows = []
    for _, r in rep_df.iterrows():
        c = evaluate_repeat(seqs, r, args.ont_fastq, tmp_dir, args.flank, args.min_overhang, args.threads)
        ref_tot = c["REF1"] + c["REF2"]
        rec_tot = c["REC1"] + c["REC2"]
        tot = ref_tot + rec_tot
        rec_freq = (100.0 * rec_tot / tot) if tot > 0 else 0.0
        near_90kb = (r["chr1"] == "Chr1" and r["chr2"] == "Chr1" and
                     min(abs(r["start1"] - 63418), abs(r["start2"] - 63418),
                         abs(r["start1"] - 153425), abs(r["start2"] - 153425)) < 5000)
        res_rows.append({
            **r.to_dict(),
            "REF1_reads": c["REF1"], "REF2_reads": c["REF2"],
            "REC1_reads": c["REC1"], "REC2_reads": c["REC2"],
            "total_spanning": tot,
            "recombination_freq_pct": round(rec_freq, 2),
            "near_90kb_CH2_inversion": near_90kb,
        })

    out_df = pd.DataFrame(res_rows)
    out_tsv = os.path.join(args.out_dir, "Table_S2_active_repeats_isomers.tsv")
    out_df.to_csv(out_tsv, sep="\t", index=False)
    print("\n=== Repeat-Mediated Recombination Frequencies (VN1 Competitive ONT) ===")
    print(out_df[["repeat_id", "type", "strand", "length", "pident", "REF1_reads", "REF2_reads",
                  "REC1_reads", "REC2_reads", "recombination_freq_pct", "near_90kb_CH2_inversion"]].to_string(index=False))

    plot_df = out_df[out_df["total_spanning"] >= 10].head(20).copy()
    if not plot_df.empty:
        fig, ax = plt.subplots(figsize=(10, max(4, 0.4 * len(plot_df))))
        labels = [f"{r.repeat_id} ({r.length} bp, {r.type[:5]}, {r.strand}, n={r.total_spanning})" for _, r in plot_df.iterrows()]
        colors = ["#d95f02" if r.near_90kb_CH2_inversion else "#2b8cbe" for _, r in plot_df.iterrows()]
        ax.barh(labels[::-1], plot_df["recombination_freq_pct"].values[::-1], color=colors[::-1], edgecolor="black")
        ax.set_xlabel("Recombined conformation frequency (% of unambiguous spanning ONT reads)")
        ax.set_title("In Vivo Repeat-Mediated Recombination in VN1 Mitogenome (Orange = 90 kb CH2 Inversion Repeat)")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        plt.tight_layout()
        plt.savefig(os.path.join(args.out_dir, "Fig_S1_recombination_isomers.pdf"))
        plt.savefig(os.path.join(args.out_dir, "Fig_S1_recombination_isomers.png"), dpi=300)
        plt.close()


if __name__ == "__main__":
    main()
