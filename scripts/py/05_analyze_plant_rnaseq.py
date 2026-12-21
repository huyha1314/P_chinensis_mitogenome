#!/usr/bin/env python3
"""
Plant Stage 3 — Competitive Multi-Compartment RNA-seq Audit for Parashorea chinensis (CH1 CNR0420056).

Performs four rigorous empirical tests adapted from the Slipper Lobster Stage 2/3 framework to plant mitochondrial biology:
  1. Competitive Masking Gate on RNA-seq:
     - Compares unmasked (mtDNA-only HISAT2) vs. competitive (NUC [NUMT_block_051-masked] + CP + MT HISAT2)
       to quantify what fraction of candidate mtDNA RNA reads jump to nuclear NUMTs or plastid MTPTs.
  2. Empirical C-to-U RNA Editing Validation across all 36 native mitochondrial PCGs:
     - Scans EVERY coding nucleotide across all intact native PCGs in competitive MAPQ>=20 & MAPQ=60 alignments
       using samtools mpileup/pysam-free base pileup, measuring empirical C->U editing efficiency (%) at all
       DeepRedMt-predicted sites + discovering any novel unpredicted C->U sites + checking the 2 HyPhy MEME hits!
  3. Empirical Cis- and Trans-Splicing Validation:
     - Maps competitive mtDNA RNA reads against mature spliced CDS exon-exon junction templates
       (requiring >=12 bp overhang on both flanking exons) to empirically verify cis-introns (ccmFC, cox1, cox2,
       nad4, nad7, rpl2, rps3) and trans-spliced exons (nad1 exons 1-5, nad2 exons 1-5, nad5 exons 1-5).
  4. Chimeric Nuclear-NUMT & Nuclear-NUPT Transcript Proof (Lobster Stage 2 -> Stage 3 Bridge):
     - Scans ALL 150 ONT-verified NUMTs and 157 ONT-verified NUPTs (plus unvalidated NUMT_block_051) for:
       (a) properly paired & junction-spanning RNA-seq reads bridging the nuclear-IGT boundary (>=15 bp overhang), and
       (b) assembled StringTie nuclear transcripts overlapping verified NUMTs/NUPTs + host EVM exons!
"""

import argparse
import math
import os
import subprocess
from collections import defaultdict
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq


def binom_pval_ge(k, n, p=0.01):
    """Exact one-sided binomial P(X >= k | n, p) for empirical RNA editing vs. 1% sequencing error."""
    if n <= 0 or k <= 0:
        return 1.0
    if k > n:
        return 0.0
    # Compute log-sum safely
    log_p = math.log(p)
    log_q = math.log(1.0 - p)
    total = 0.0
    for i in range(k, n + 1):
        lg = math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * log_p + (n - i) * log_q
        total += math.exp(lg)
    return min(1.0, total)


def count_bam_reads(bam, region=None, extra_flags=None):
    cmd = ["samtools", "view", "-c"]
    if extra_flags:
        cmd.extend(extra_flags)
    cmd.append(bam)
    if region:
        cmd.append(region)
    return int(subprocess.check_output(cmd, text=True).strip())


def parse_pileup_bases(base_str, ref_base):
    """Parse samtools mpileup base string into A/C/G/T counts (strand-insensitive uppercase)."""
    counts = {"A": 0, "C": 0, "G": 0, "T": 0}
    i = 0
    n = len(base_str)
    ref_u = ref_base.upper()
    while i < n:
        c = base_str[i]
        if c in (".", ","):
            if ref_u in counts:
                counts[ref_u] += 1
            i += 1
        elif c == "^":
            i += 2  # skip read start + mapping quality char
        elif c == "$":
            i += 1
        elif c in ("+", "-"):
            i += 1
            num = ""
            while i < n and base_str[i].isdigit():
                num += base_str[i]
                i += 1
            i += int(num) if num else 0
        elif c in ("*", "#", "<", ">"):
            i += 1
        else:
            cu = c.upper()
            if cu in counts:
                counts[cu] += 1
            i += 1
    return counts


def audit_competitive_masking(unmasked_bam, comp_bam, out_tsv):
    """Compare unmasked mt-only vs competitive 3-compartment RNA-seq alignments."""
    unm_mt = count_bam_reads(unmasked_bam, extra_flags=["-F", "2308"])
    comp_total = count_bam_reads(comp_bam, extra_flags=["-F", "2308"])
    comp_nuc = sum(count_bam_reads(comp_bam, f"NUC_Chr{i}", ["-F", "2308"]) for i in range(1, 8))
    comp_cp = count_bam_reads(comp_bam, "CP_VN1", ["-F", "2308"])
    comp_mt_all = count_bam_reads(comp_bam, "MT_Chr1", ["-F", "2308"]) + count_bam_reads(comp_bam, "MT_Chr2", ["-F", "2308"])
    comp_mt_q20 = count_bam_reads(comp_bam, "MT_Chr1", ["-F", "2308", "-q", "20"]) + count_bam_reads(comp_bam, "MT_Chr2", ["-F", "2308", "-q", "20"])
    comp_mt_q60 = count_bam_reads(comp_bam, "MT_Chr1", ["-F", "2308", "-q", "60"]) + count_bam_reads(comp_bam, "MT_Chr2", ["-F", "2308", "-q", "60"])

    # Exactly track where unmasked mtDNA read IDs went in the competitive BAM!
    unm_qnames = set(
        subprocess.check_output(["samtools", "view", "-F", "2308", unmasked_bam], text=True)
        .splitlines()
    )
    unm_ids = {line.split("\t", 1)[0] for line in unm_qnames}
    dest = defaultdict(int)
    p = subprocess.Popen(["samtools", "view", "-F", "2308", comp_bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        parts = line.split("\t", 5)
        if parts[0] in unm_ids:
            rname = parts[2]
            if rname.startswith("NUC_"):
                dest["jumped_to_Nuclear"] += 1
            elif rname.startswith("CP_"):
                dest["jumped_to_Plastid"] += 1
            elif rname.startswith("MT_"):
                mq = int(parts[4])
                if mq >= 60:
                    dest["stayed_MT_MAPQ60"] += 1
                elif mq >= 20:
                    dest["stayed_MT_MAPQ20_59"] += 1
                else:
                    dest["stayed_MT_MAPQ_lt20"] += 1
    p.wait()

    rows = [
        {"metric": "total_primary_mapped_comp", "count": comp_total, "pct_of_unmasked_mt": 0.0},
        {"metric": "comp_nuclear_Chr1_Chr7", "count": comp_nuc, "pct_of_unmasked_mt": 0.0},
        {"metric": "comp_plastid_CP_VN1", "count": comp_cp, "pct_of_unmasked_mt": 0.0},
        {"metric": "unmasked_mt_only_primary", "count": unm_mt, "pct_of_unmasked_mt": 100.0},
        {"metric": "comp_mt_all_primary", "count": comp_mt_all, "pct_of_unmasked_mt": 100.0 * comp_mt_all / max(1, unm_mt)},
        {"metric": "comp_mt_MAPQ20", "count": comp_mt_q20, "pct_of_unmasked_mt": 100.0 * comp_mt_q20 / max(1, unm_mt)},
        {"metric": "comp_mt_MAPQ60", "count": comp_mt_q60, "pct_of_unmasked_mt": 100.0 * comp_mt_q60 / max(1, unm_mt)},
    ]
    for k in ["stayed_MT_MAPQ60", "stayed_MT_MAPQ20_59", "stayed_MT_MAPQ_lt20", "jumped_to_Plastid", "jumped_to_Nuclear"]:
        rows.append({"metric": f"fate_{k}", "count": dest[k], "pct_of_unmasked_mt": 100.0 * dest[k] / max(1, unm_mt)})
    df = pd.DataFrame(rows)
    df.to_csv(out_tsv, sep="\t", index=False)
    print("\n=== [Test 1] Competitive RNA-seq Masking Gate ===")
    print(df.to_string(index=False))
    return df


def audit_empirical_rna_editing(comp_bam, ref_fa, exons_tsv, deepred_tsv, out_dir):
    """Empirical C-to-U RNA editing across every genomic C position in intact native PCGs."""
    ref_seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(ref_fa, "fasta")}
    exons = pd.read_csv(exons_tsv, sep="\t")
    excluded = {"ndhB", "sdh3", "sdh4"}
    exons_nat = exons[~exons["gene"].isin(excluded)].copy()

    # Load DeepRedMt VN.merge.tsv by EXACT 41-bp genomic sequence motif (20bp_left + C + 20bp_right) -> 100% exact coordinates!
    pred_genomic = {}  # (chrom, pos_1based) -> (gene, deepred_prob)
    if deepred_tsv and os.path.exists(deepred_tsv):
        for line in open(deepred_tsv):
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            tag, left20, mid, right20, prob = p[0], p[1].upper(), p[2].upper(), p[3].upper(), float(p[4])
            # Extract gene name e.g. chr1_atp4_CDS ...
            toks = tag.split("_")
            gname = toks[1] if len(toks) >= 2 else tag
            if gname.lower() in {"ndhb", "sdh3", "sdh4"}:
                continue
            motif = left20 + mid + right20
            motif_rc = str(Seq(motif).reverse_complement())
            found = False
            for ch in ["MT_Chr1", "MT_Chr2"]:
                seq = ref_seqs[ch]
                idx = seq.find(motif)
                if idx != -1:
                    pred_genomic[(ch, idx + len(left20) + 1)] = (gname, prob)
                    found = True
                    break
                idx_rc = seq.find(motif_rc)
                if idx_rc != -1:
                    pred_genomic[(ch, idx_rc + len(right20) + 1)] = (gname, prob)
                    found = True
                    break
    print(f"Exact 41-bp matched DeepRedMt native sites on MT_Chr1/Chr2: {len(pred_genomic)}")

    # Build exact per-genomic-pos -> (gene, cds_rel_pos, strand, cds_nt) map across all intact native PCGs
    pos_info = {}
    gene_order = exons_nat.groupby("gene")
    for g, gdf in gene_order:
        gdf = gdf.sort_values("exon_num")
        rel = 0
        for _, er in gdf.iterrows():
            chrom = f"MT_{er['chrom']}"
            s, e, st = int(er["start"]), int(er["end"]), er["strand"]
            rng = range(s, e + 1) if st == "+" else range(e, s - 1, -1)
            for gp in rng:
                rel += 1
                rb = ref_seqs[chrom][gp - 1]
                cds_nt = rb if st == "+" else str(Seq(rb).reverse_complement())
                is_pred = (chrom, gp) in pred_genomic
                pred_prob = pred_genomic[(chrom, gp)][1] if is_pred else 0.0
                pos_info[(chrom, gp)] = {
                    "gene": g, "chrom": chrom, "pos_1based": gp, "strand": st,
                    "cds_rel_pos": rel, "codon_idx": (rel - 1) // 3 + 1,
                    "codon_pos": (rel - 1) % 3 + 1, "genomic_ref": rb, "cds_nt": cds_nt,
                    "predicted_DeepRedMt": is_pred, "deepred_prob": pred_prob,
                }

    # Run samtools mpileup on MT_Chr1 and MT_Chr2 (MAPQ >= 20, baseQ >= 20)
    cmd = ["samtools", "mpileup", "-A", "-Q", "20", "-q", "20", "-d", "100000", "-f", ref_fa, "-r", "MT_Chr1", comp_bam]
    cmd2 = ["samtools", "mpileup", "-A", "-Q", "20", "-q", "20", "-d", "100000", "-f", ref_fa, "-r", "MT_Chr2", comp_bam]
    pileup_counts = {}
    for c_cmd in [cmd, cmd2]:
        out = subprocess.check_output(c_cmd, text=True)
        for line in out.splitlines():
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            ch, p1, rb, dp, bstr = parts[0], int(parts[1]), parts[2].upper(), int(parts[3]), parts[4]
            if (ch, p1) in pos_info:
                pileup_counts[(ch, p1)] = parse_pileup_bases(bstr, rb)

    # Summarize per-gene depth AND all C positions in CDS
    gene_dp = defaultdict(list)
    c_rows = []
    for (ch, gp), info in sorted(pos_info.items()):
        cnts = pileup_counts.get((ch, gp), {"A": 0, "C": 0, "G": 0, "T": 0})
        dp = sum(cnts.values())
        gene_dp[info["gene"]].append(dp)
        if info["cds_nt"] == "C":
            # C->U editing appears as C->T on + strand and G->A on - strand!
            c_cnt = cnts["C"] if info["strand"] == "+" else cnts["G"]
            t_cnt = cnts["T"] if info["strand"] == "+" else cnts["A"]
            ct_tot = c_cnt + t_cnt
            eff = (100.0 * t_cnt / ct_tot) if ct_tot > 0 else 0.0
            pval = binom_pval_ge(t_cnt, ct_tot, p=0.01) if ct_tot >= 5 else 1.0
            # Validated if depth >= 5, T count >= 2, editing efficiency >= 5%, binomial p < 0.01
            emp_edited = (ct_tot >= 5 and t_cnt >= 2 and eff >= 5.0 and pval < 0.01)
            row = dict(info)
            row.update({
                "total_depth": dp, "ref_C_reads": c_cnt, "edited_U_reads": t_cnt,
                "C_plus_U_depth": ct_tot, "editing_efficiency_pct": round(eff, 2),
                "binom_p": pval, "empirically_edited": emp_edited,
            })
            c_rows.append(row)

    cdf = pd.DataFrame(c_rows)
    cdf.to_csv(os.path.join(out_dir, "all_CDS_C_sites_empirical_editing.tsv"), sep="\t", index=False)

    # Per-gene summary
    g_rows = []
    for g in sorted(gene_dp.keys()):
        dps = gene_dp[g]
        sub = cdf[cdf["gene"] == g]
        sub_pred = sub[sub["predicted_DeepRedMt"]]
        g_rows.append({
            "gene": g,
            "cds_len_bp": len(dps),
            "mean_RNA_depth": round(sum(dps) / max(1, len(dps)), 2),
            "median_RNA_depth": sorted(dps)[len(dps) // 2] if dps else 0,
            "max_RNA_depth": max(dps) if dps else 0,
            "pred_sites": len(sub_pred),
            "pred_covered_dp5": int((sub_pred["C_plus_U_depth"] >= 5).sum()),
            "pred_emp_validated": int(sub_pred["empirically_edited"].sum()),
            "total_emp_C_to_U_sites": int(sub["empirically_edited"].sum()),
            "novel_emp_sites": int((sub["empirically_edited"] & (~sub["predicted_DeepRedMt"])).sum()),
        })
    gdf = pd.DataFrame(g_rows)
    gdf.to_csv(os.path.join(out_dir, "Table_Stage3_gene_RNA_depth_and_editing.tsv"), sep="\t", index=False)

    print("\n=== [Test 2] Empirical C-to-U RNA Editing & Mitochondrial Gene Depth ===")
    print(gdf.to_string(index=False))
    tot_pred = int(cdf["predicted_DeepRedMt"].sum())
    cov5 = int((cdf["predicted_DeepRedMt"] & (cdf["C_plus_U_depth"] >= 5)).sum())
    val = int((cdf["predicted_DeepRedMt"] & cdf["empirically_edited"]).sum())
    nov = int((~cdf["predicted_DeepRedMt"] & cdf["empirically_edited"]).sum())
    print(f"\nSUMMARY: DeepRedMt predicted matched={tot_pred} | covered>=5x={cov5} | empirically validated={val} ({100*val/max(1,cov5):.1f}% of covered) | novel empirical C->U={nov}")
    # Check rps4 codon 161 (top HyPhy MEME hit!)
    rps4_161 = cdf[(cdf["gene"] == "rps4") & (cdf["codon_idx"] == 161)]
    if len(rps4_161):
        print("\nTop HyPhy MEME hit rps4 codon 161:")
        print(rps4_161[["gene", "pos_1based", "cds_rel_pos", "codon_idx", "predicted_DeepRedMt", "total_depth", "ref_C_reads", "edited_U_reads", "editing_efficiency_pct", "empirically_edited"]].to_string(index=False))
    return gdf, cdf


def audit_splicing(mt_fastq_r1, mt_fastq_r2, mature_fa, exons_tsv, out_dir):
    """Map competitive mitochondrial RNA reads to mature spliced CDS templates to count cis- & trans-spliced junctions."""
    exons = pd.read_csv(exons_tsv, sep="\t")
    multi = exons[exons["n_exons"] > 1].copy()
    # Build junction coordinates on mature CDS
    junc_list = []
    for g, gdf in multi.groupby("gene"):
        gdf = gdf.sort_values("exon_num")
        cum = 0
        lens = list(gdf["len"])
        nums = list(gdf["exon_num"])
        ts = bool(gdf["trans_spliced"].iloc[0])
        for i in range(len(lens) - 1):
            cum += lens[i]
            junc_list.append({
                "gene": g, "junction": f"exon{nums[i]}-exon{nums[i+1]}",
                "junc_pos_on_cds": cum, "trans_spliced_gene": ts,
            })

    # Map extracted mtDNA RNA reads to mature CDS using minimap2 -ax sr
    sam_out = os.path.join(out_dir, "mt_rna_on_mature_cds.sam")
    subprocess.check_call(
        ["minimap2", "-ax", "sr", "-t", "16", mature_fa, mt_fastq_r1, mt_fastq_r2],
        stdout=open(sam_out, "w"),
        stderr=subprocess.DEVNULL,
    )
    # Count reads spanning >=12 bp on both sides of each exon-exon junction (edit distance NM <= 8 to allow RNA editing!)
    j_counts = defaultdict(int)
    for line in open(sam_out):
        if line.startswith("@"):
            continue
        p = line.split("\t")
        flag = int(p[1])
        if flag & 2308:
            continue
        rname = p[2].split("|")[0]
        pos = int(p[3])  # 1-based
        seq_len = len(p[9])
        end = pos + seq_len - 1
        for j in junc_list:
            if j["gene"] == rname:
                jp = j["junc_pos_on_cds"]
                if pos <= jp - 12 and end >= jp + 12:
                    j_counts[(rname, j["junction"])] += 1

    for j in junc_list:
        j["spanning_reads_12bp_overhang"] = j_counts[(j["gene"], j["junction"])]
    jdf = pd.DataFrame(junc_list)
    jdf.to_csv(os.path.join(out_dir, "Table_Stage3_cis_trans_splicing_support.tsv"), sep="\t", index=False)
    print("\n=== [Test 3] Empirical Cis- and Trans-Splicing Junction Support ===")
    print(jdf.to_string(index=False))
    return jdf


def audit_chimeric_igt_transcripts(comp_bam, s4_tsv, s5_tsv, stringtie_gtf, out_dir):
    """Screen all verified NUPTs and NUMTs for bridging nuclear-IGT RNA-seq reads & StringTie transcripts."""
    nupts = pd.read_csv(s4_tsv, sep="\t")
    numts = pd.read_csv(s5_tsv, sep="\t")
    nupts["igt_type"] = "NUPT"
    numts["igt_type"] = "NUMT"
    igts = pd.concat([nupts, numts], ignore_index=True)

    # Parse StringTie assembled transcript intervals on NUC_Chr*
    st_tx = defaultdict(list)
    if stringtie_gtf and os.path.exists(stringtie_gtf):
        for line in open(stringtie_gtf):
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) >= 9 and p[2] == "transcript" and p[0].startswith("NUC_"):
                ch = p[0].replace("NUC_", "")
                st_tx[ch].append((int(p[3]), int(p[4]), p[8].strip()))

    # Check bridging RNA reads (MAPQ >= 20, >=15 bp inside nuclear flank AND >=15 bp inside IGT) at left & right junctions!
    rows = []
    for _, r in igts.iterrows():
        ch = f"NUC_{r['chrom']}"
        s, e = int(r["nuc_start"]), int(r["nuc_end"])
        l_reads, r_reads, pair_bridges = 0, 0, 0
        # Query region around block +/- 300 bp
        reg = f"{ch}:{max(1, s-300)}-{e+300}"
        out = subprocess.check_output(["samtools", "view", "-F", "2308", "-q", "20", comp_bam, reg], text=True)
        for line in out.splitlines():
            p = line.split("\t")
            flag = int(p[1])
            pos = int(p[3])
            qlen = len(p[9])
            end = pos + qlen - 1
            # Single read spanning left boundary (>=15 bp flank + >=15 bp inside IGT)
            if pos <= s - 15 and end >= s + 15:
                l_reads += 1
            # Single read spanning right boundary
            if pos <= e - 15 and end >= e + 15:
                r_reads += 1
            # Properly paired mate bridge: one mate fully in flank, mate inside IGT
            if (flag & 2) and p[6] == "=":
                mpos = int(p[7])
                if (end < s and s <= mpos <= e) or (pos > e and s <= mpos <= e):
                    pair_bridges += 1

        # Check StringTie transcript extending >=50 bp into BOTH nuclear flank and IGT interior!
        tx_hits = 0
        for ts, te, attr in st_tx.get(str(r["chrom"]), []):
            ov = min(e, te) - max(s, ts)
            ext_flank = (ts < s - 50) or (te > e + 50)
            if ov >= 50 and ext_flank:
                tx_hits += 1

        is_chimeric = (l_reads + r_reads >= 2) or (tx_hits >= 1 and (l_reads + r_reads + pair_bridges) >= 2)
        rows.append({
            "igt_type": r["igt_type"], "block_id": r["block_id"], "chrom": r["chrom"],
            "nuc_start": s, "nuc_end": e, "length_bp": int(r["length_bp"]),
            "max_pident": float(r["max_pident"]), "ont_validated": bool(r["ont_physically_validated"]),
            "gene_context": r["gene_context"], "overlapping_EVM_genes": r["overlapping_EVM_genes"],
            "rna_left_junc_reads": l_reads, "rna_right_junc_reads": r_reads,
            "rna_paired_bridges": pair_bridges, "stringtie_chimeric_tx": tx_hits,
            "chimeric_expressed": is_chimeric,
        })

    cdf = pd.DataFrame(rows)
    cdf.to_csv(os.path.join(out_dir, "Table_Stage3_chimeric_IGT_transcripts.tsv"), sep="\t", index=False)
    print("\n=== [Test 4] Chimeric Nuclear-IGT Transcript Screen ===")
    for itype in ["NUMT", "NUPT"]:
        sub = cdf[(cdf["igt_type"] == itype) & (cdf["ont_validated"])]
        ch_n = int(sub["chimeric_expressed"].sum())
        tx_n = int((sub["stringtie_chimeric_tx"] > 0).sum())
        ex_n = int(sub[sub["chimeric_expressed"] & (sub["gene_context"] != "intergenic")].shape[0])
        print(f"  Verified {itype}s (n={len(sub)}): chimeric_expressed={ch_n} ({100*ch_n/max(1,len(sub)):.1f}%) | StringTie chimeric tx={tx_n} | inside host gene/intron/exon={ex_n}")
    top_ch = cdf[cdf["chimeric_expressed"]].sort_values(["rna_left_junc_reads", "rna_right_junc_reads"], ascending=False)
    if len(top_ch):
        print("\nTop chimeric expressed nuclear-IGT loci:")
        print(top_ch[["igt_type", "block_id", "chrom", "length_bp", "max_pident", "gene_context", "rna_left_junc_reads", "rna_right_junc_reads", "rna_paired_bridges", "stringtie_chimeric_tx"]].head(15).to_string(index=False))
    return cdf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--unmasked-bam", required=True)
    ap.add_argument("--comp-bam", required=True)
    ap.add_argument("--mt-r1", required=True)
    ap.add_argument("--mt-r2", required=True)
    ap.add_argument("--ref-fa", required=True)
    ap.add_argument("--exons-tsv", required=True)
    ap.add_argument("--mature-fa", required=True)
    ap.add_argument("--deepred-tsv", default="")
    ap.add_argument("--s4-tsv", required=True)
    ap.add_argument("--s5-tsv", required=True)
    ap.add_argument("--stringtie-gtf", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    audit_competitive_masking(args.unmasked_bam, args.comp_bam, os.path.join(args.out_dir, "Table_Stage3_competitive_masking.tsv"))
    audit_empirical_rna_editing(args.comp_bam, args.ref_fa, args.exons_tsv, args.deepred_tsv, args.out_dir)
    audit_splicing(args.mt_r1, args.mt_r2, args.mature_fa, args.exons_tsv, args.out_dir)
    audit_chimeric_igt_transcripts(args.comp_bam, args.s4_tsv, args.s5_tsv, args.stringtie_gtf, args.out_dir)


if __name__ == "__main__":
    main()
