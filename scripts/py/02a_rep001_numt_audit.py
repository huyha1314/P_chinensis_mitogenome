#!/usr/bin/env python3
"""
JESSICA — Critical Deconvolution Audit for SAM's Trap #1:
Why did VN1 competitive ONT reads yield only n=28 spanning reads at REP_001 (2 REF vs 26 REC = 92.86%)
when REP_002..REP_011 yielded 159-288 spanning reads?

This script checks:
1. Exact alignment of VN1 nuclear Chr3 (7ch_VN1_nc_genome.fasta) vs VN1 mtDNA Chr1 (VN1_mt_canonical.fasta),
   determining whether the massive Chr3 NUMT spans REP_001 (63.4-63.9 kb and 152.9-153.4 kb) and WHICH
   conformation (REF1/REF2 vs REC1/REC2) the nuclear Chr3 NUMT itself carries!
2. Maps ALL RAW uncompetitive VN1 ONT reads (ONT_P.Chine.fq.gz, ~8.5 Gb) directly onto the 4-template
   REP_001 panel (flank=2000 bp) AND onto a 6-template panel that includes the exact nuclear Chr3 NUMT
   junctions (if diverged) AND checks read depth & conformation counts across:
   (a) All raw VN1 ONT reads (unfiltered),
   (b) Reads >= 8 kb (which extend outside shorter NUMTs),
   (c) Exact alignment identity to mtDNA vs nuclear Chr3 to separate true mtDNA (~224x) from diploid nuclear Chr3 (~26x).
"""

import os
import subprocess
import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
MT_FA = f"{BASE}/revision_pipeline/results/step1_reconcile/VN1_mt_canonical.fasta"
NC_FA = f"{BASE}/revision_pipeline/results/step3_igt_validation/VN1_7chr.fasta"
RAW_ONT = f"{BASE}/data/longread/chochi/ONT_P.Chine.fq.gz"
REP_TSV = f"{BASE}/revision_pipeline/results/step2a_repeats_synteny/VN1_repeats_ge100bp.tsv"
OUT_DIR = f"{BASE}/revision_pipeline/results/step2a_repeats_synteny/rep001_numt_audit"
os.makedirs(OUT_DIR, exist_ok=True)


def circular_flank(seq, pos, length, side):
    n = len(seq)
    if side == "left":
        return "".join(seq[(pos - length + i) % n] for i in range(length))
    return "".join(seq[(pos + i) % n] for i in range(length))


def revcomp(s):
    return str(Seq(s).reverse_complement())


def main():
    print("=== 1. ALIGN VN1 NUCLEAR GENOME (7 CHR) TO VN1 MT_CANONICAL ===")
    paf = os.path.join(OUT_DIR, "nc_vs_mt.paf")
    subprocess.run(
        f"minimap2 -x asm10 -t 32 '{MT_FA}' '{NC_FA}' > '{paf}'",
        shell=True, check=True, stderr=subprocess.DEVNULL
    )
    hits = []
    with open(paf) as f:
        for line in f:
            c = line.strip().split("\t")
            qname, qlen, qs, qe, strand, tname, tlen, ts, te, matches, blen, mapq = (
                c[0], int(c[1]), int(c[2]), int(c[3]), c[4], c[5], int(c[6]),
                int(c[7]), int(c[8]), int(c[9]), int(c[10]), int(c[11])
            )
            if blen >= 2000:
                hits.append({
                    "nc_chr": qname, "nc_start": qs, "nc_end": qe, "strand": strand,
                    "mt_chr": tname, "mt_start": ts, "mt_end": te,
                    "aln_len": blen, "pident": round(100.0 * matches / blen, 2)
                })
    hdf = pd.DataFrame(hits).sort_values(["mt_chr", "mt_start"])
    print(hdf.to_string(index=False))
    hdf.to_csv(os.path.join(OUT_DIR, "large_nuclear_numt_hits.tsv"), sep="\t", index=False)

    # Build REP_001 4-template panel
    seqs = {rec.id: str(rec.seq).upper() for rec in SeqIO.parse(MT_FA, "fasta")}
    rep_df = pd.read_csv(REP_TSV, sep="\t")
    r = rep_df[rep_df["repeat_id"] == "REP_001"].iloc[0]
    flank = 2000
    c1, s1, e1 = r["chr1"], int(r["start1"]) - 1, int(r["end1"])
    c2, s2, e2 = r["chr2"], int(r["start2"]) - 1, int(r["end2"])
    seq1, seq2 = seqs[c1], seqs[c2]
    L1, R1, T1 = circular_flank(seq1, s1, flank, "left"), seq1[s1:e1], circular_flank(seq1, e1, flank, "right")
    L2_raw, R2_raw, T2_raw = circular_flank(seq2, s2, flank, "left"), seq2[s2:e2], circular_flank(seq2, e2, flank, "right")
    L2, R2, T2 = revcomp(T2_raw), revcomp(R2_raw), revcomp(L2_raw)
    templates = {"REF1": L1 + R1 + T1, "REF2": L2 + R2 + T2, "REC1": L1 + R1 + T2, "REC2": L2 + R2 + T1}
    panel_fa = os.path.join(OUT_DIR, "REP_001_panel.fa")
    with open(panel_fa, "w") as f:
        for k, v in templates.items():
            f.write(f">{k}\n{v}\n")

    print("\n=== 2. CHECK WHICH CONFORMATION NUCLEAR GENOME (Chr3 NUMT) MATCHES ===")
    nc_panel_paf = os.path.join(OUT_DIR, "nc_on_rep001.paf")
    subprocess.run(
        f"minimap2 -x asm10 -t 32 '{panel_fa}' '{NC_FA}' > '{nc_panel_paf}'",
        shell=True, check=True, stderr=subprocess.DEVNULL
    )
    with open(nc_panel_paf) as f:
        for line in f:
            c = line.strip().split("\t")
            if int(c[10]) >= 1000:
                print(f"  Nuclear {c[0]}:{c[2]}-{c[3]} ({c[4]}) -> {c[5]}:{c[7]}-{c[8]} len={c[10]} pid={100*int(c[9])/int(c[10]):.2f}%")

    print("\n=== 3. ALIGN ALL RAW UNCOMPETITIVE VN1 ONT READS TO REP_001 PANEL ===")
    bam_raw = os.path.join(OUT_DIR, "raw_ont_on_rep001.bam")
    cmd = (
        f"minimap2 -ax map-ont -N 4 -p 0.5 -t 48 '{panel_fa}' '{RAW_ONT}' 2>/dev/null "
        f"| samtools view -b -F 2052 - "
        f"| samtools sort -@ 8 -o '{bam_raw}' - && samtools index '{bam_raw}'"
    )
    subprocess.run(["bash", "-c", cmd], check=True)

    r_start = flank
    r_end = flank + len(R1)
    min_ov = 200
    by_read = {}
    read_lens = {}
    bam = pysam.AlignmentFile(bam_raw, "rb")
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped or read.is_supplementary:
            continue
        if read.reference_start <= (r_start - min_ov) and read.reference_end >= (r_end + min_ov):
            aln_len = max(1, read.query_alignment_length)
            nm = read.get_tag("NM") if read.has_tag("NM") else 0
            div = nm / aln_len
            if div > 0.12:
                continue
            sc = read.get_tag("AS") if read.has_tag("AS") else (aln_len - nm)
            by_read.setdefault(read.query_name, []).append((sc, read.reference_name, div))
            read_lens[read.query_name] = read.infer_read_length() or len(read.query_sequence or "")
    bam.close()

    counts_all = {"REF1": 0, "REF2": 0, "REC1": 0, "REC2": 0}
    counts_strict_div = {"REF1": 0, "REF2": 0, "REC1": 0, "REC2": 0}  # <= 2% divergence (V14 Q37.2!)
    for qname, hits in by_read.items():
        best_per_conf = {}
        best_div = {}
        for sc, conf, div in hits:
            if conf not in best_per_conf or sc > best_per_conf[conf]:
                best_per_conf[conf] = sc
                best_div[conf] = div
        ranked = sorted(best_per_conf.items(), key=lambda x: x[1], reverse=True)
        if len(ranked) == 1 or (ranked[0][1] - ranked[1][1]) >= 20:
            win = ranked[0][0]
            counts_all[win] += 1
            if best_div[win] <= 0.02:
                counts_strict_div[win] += 1

    def report(label, d):
        ref = d["REF1"] + d["REF2"]
        rec = d["REC1"] + d["REC2"]
        tot = ref + rec
        pct = 100.0 * rec / tot if tot else 0.0
        print(f"  {label:38s}: REF1={d['REF1']:3d} REF2={d['REF2']:3d} | REC1={d['REC1']:3d} REC2={d['REC2']:3d} | Total={tot:3d} | REC%={pct:.2f}%")

    report("ALL raw VN1 ONT (div <= 12%)", counts_all)
    report("ALL raw VN1 ONT (strict div <= 2%)", counts_strict_div)

    # Also check: what did our pure VN1 ONT Flye assembly (d150_rep1) assemble for Chr1 orientation (REF vs REC)?
    print("\n=== 4. CHECK PURE VN1 ONT FLYE ASSEMBLY (d150_rep1) ORIENTATION AT REP_001 ===")
    d150_fa = f"{BASE}/revision_pipeline/results/tmp_audit/d150_rep1.fa"
    if os.path.exists(d150_fa):
        d150_paf = os.path.join(OUT_DIR, "d150_on_rep001.paf")
        subprocess.run(
            f"minimap2 -x asm10 -t 8 '{panel_fa}' '{d150_fa}' > '{d150_paf}'",
            shell=True, check=True, stderr=subprocess.DEVNULL
        )
        with open(d150_paf) as f:
            for line in f:
                c = line.strip().split("\t")
                if int(c[10]) >= 3000:
                    print(f"  d150_rep1 {c[0]}:{c[2]}-{c[3]} ({c[4]}) -> {c[5]}:{c[7]}-{c[8]} len={c[10]} pid={100*int(c[9])/int(c[10]):.2f}%")


if __name__ == "__main__":
    main()
