#!/usr/bin/env python3
"""
Step 3 helper:
Mode 'prepare':
  - Deduplicate plastid IRa/IRb double-hits in NUPTs and merge overlapping nuclear BLAST intervals.
  - Intersect deduplicated NUPTs/NUMTs against EVM nuclear genes & exons.
  - Distinguish putative unmasked organellar ORFs inside IGTs (>=80% gene covered by insertion)
    from true host gene exon/intron intersections.
  - Export +/- 5 kb BED windows around IGT boundaries for ONT BAM extraction.
Mode 'validate':
  - Count ONT long reads (MAPQ>=20) physically spanning >=500 bp into unique nuclear flank
    AND >=500 bp into the NUMT/NUPT insertion at left/right boundaries (or full insertion span).
  - Plot IGT sequence-identity age profile and physical validation summary.
"""

import argparse
import os
import matplotlib.pyplot as plt
import pandas as pd
import pysam
from Bio import SeqIO


SCF_MAP = {
    "scf00000000": "Chr1", "scf00000001": "Chr2", "scf00000002": "Chr3",
    "scf00000003": "Chr4", "scf00000004": "Chr5", "scf00000005": "Chr6",
    "scf00000006": "Chr7",
}


def load_blast(path, min_len=100, min_pid=80.0):
    cols = ["qseqid", "sseqid", "pident", "length", "qstart", "qend", "sstart", "send", "bitscore"]
    df = pd.read_csv(path, sep="\t", names=cols)
    df = df[(df["length"] >= min_len) & (df["pident"] >= min_pid)].copy()
    if df.empty:
        return df
    df["s_start"] = df[["sstart", "send"]].min(axis=1)
    df["s_end"] = df[["sstart", "send"]].max(axis=1)
    df["q_start"] = df[["qstart", "qend"]].min(axis=1)
    df["q_end"] = df[["qstart", "qend"]].max(axis=1)
    return df


def deduplicate_nuclear_hits(df, prefix, merge_gap=50):
    """Collapse IRa/IRb double hits and overlapping BLAST fragments on the same nuclear locus."""
    if df.empty:
        return df
    df = df.sort_values(["sseqid", "s_start", "s_end", "bitscore"], ascending=[True, True, True, False])
    merged = []
    for chrom, sub in df.groupby("sseqid", sort=False):
        cur = None
        for _, r in sub.iterrows():
            if cur is None:
                cur = {
                    "chrom": chrom, "nuc_start": int(r["s_start"]), "nuc_end": int(r["s_end"]),
                    "org_source": r["qseqid"], "org_start": int(r["q_start"]), "org_end": int(r["q_end"]),
                    "max_pident": float(r["pident"]), "max_bitscore": float(r["bitscore"]),
                    "raw_hits_collapsed": 1,
                }
            elif int(r["s_start"]) <= cur["nuc_end"] + merge_gap:
                cur["nuc_end"] = max(cur["nuc_end"], int(r["s_end"]))
                cur["raw_hits_collapsed"] += 1
                if float(r["bitscore"]) > cur["max_bitscore"]:
                    cur["org_source"] = r["qseqid"]
                    cur["org_start"] = int(r["q_start"])
                    cur["org_end"] = int(r["q_end"])
                    cur["max_pident"] = float(r["pident"])
                    cur["max_bitscore"] = float(r["bitscore"])
            else:
                merged.append(cur)
                cur = {
                    "chrom": chrom, "nuc_start": int(r["s_start"]), "nuc_end": int(r["s_end"]),
                    "org_source": r["qseqid"], "org_start": int(r["q_start"]), "org_end": int(r["q_end"]),
                    "max_pident": float(r["pident"]), "max_bitscore": float(r["bitscore"]),
                    "raw_hits_collapsed": 1,
                }
        if cur is not None:
            merged.append(cur)
    out = pd.DataFrame(merged)
    out["length_bp"] = out["nuc_end"] - out["nuc_start"] + 1
    out["ge95pct"] = out["max_pident"] >= 95.0
    out.insert(0, "block_id", [f"{prefix}_block_{i+1:03d}" for i in range(len(out))])
    return out


def parse_evm_genes_and_exons(gff3_path):
    genes = {}
    exons_by_gene = {}
    mrna_to_gene = {}
    with open(gff3_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            scaf, _, ftype, s, e, _, strand, _, attrs = parts
            if scaf not in SCF_MAP:
                continue
            chrom = SCF_MAP[scaf]
            s, e = int(s), int(e)
            ad = {}
            for item in attrs.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    ad[k] = v
            if ftype == "gene":
                gid = ad.get("ID", "")
                genes[gid] = {"chrom": chrom, "start": s, "end": e, "strand": strand}
            elif ftype == "mRNA":
                mid, pid = ad.get("ID", ""), ad.get("Parent", "")
                if mid and pid:
                    mrna_to_gene[mid] = pid
            elif ftype == "exon":
                pid = ad.get("Parent", "")
                gid = mrna_to_gene.get(pid, pid)
                exons_by_gene.setdefault(gid, []).append((s, e))
    return genes, exons_by_gene


def annotate_intersections(igt_df, genes, exons_by_gene, func_map):
    by_chrom = {}
    for gid, g in genes.items():
        by_chrom.setdefault(g["chrom"], []).append((gid, g))

    classes, hits_str, exon_hits = [], [], []
    for _, r in igt_df.iterrows():
        c, s1, s2 = r["chrom"], int(r["nuc_start"]), int(r["nuc_end"])
        matched_genes = []
        max_gene_cov = 0.0
        any_exon = False
        for gid, g in by_chrom.get(c, []):
            ov = min(s2, g["end"]) - max(s1, g["start"]) + 1
            if ov > 0:
                g_len = g["end"] - g["start"] + 1
                cov = ov / max(1, g_len)
                max_gene_cov = max(max_gene_cov, cov)
                ex_ov = any(min(s2, es) - max(s1, ee) + 1 > 0 for ee, es in exons_by_gene.get(gid, []))
                any_exon = any_exon or ex_ov
                desc = func_map.get(gid, "")
                matched_genes.append(f"{gid}({cov:.0%}{':'+desc if desc else ''})")
        if not matched_genes:
            classes.append("intergenic")
        elif max_gene_cov >= 0.80:
            classes.append("putative_organellar_ORF_inside_IGT")
        elif any_exon:
            classes.append("host_gene_exon_overlap")
        else:
            classes.append("host_gene_intron_overlap")
        hits_str.append("; ".join(matched_genes) if matched_genes else "-")
        exon_hits.append(any_exon)

    igt_df["gene_context"] = classes
    igt_df["overlapping_EVM_genes"] = hits_str
    igt_df["overlaps_exon"] = exon_hits
    return igt_df


def prepare_mode(args):
    # 1. Clean MTPTs
    mtpt_raw = load_blast(os.path.join(args.out_dir, "raw_mtpt_blast.tsv"))
    mtpt_clean = deduplicate_nuclear_hits(mtpt_raw, "MTPT", merge_gap=50)
    mtpt_clean.rename(columns={"chrom": "mt_chr", "nuc_start": "mt_start", "nuc_end": "mt_end"}, inplace=True)
    mtpt_clean.to_csv(os.path.join(args.out_dir, "Table_S3_MTPTs_clean.tsv"), sep="\t", index=False)

    # 2. Load functional hints (optional)
    func_map = {}
    if args.func_tsv and os.path.exists(args.func_tsv):
        fdf = pd.read_csv(args.func_tsv, sep="\t")
        id_col = [c for c in fdf.columns if "EVM" in c or "Target" in c]
        pref_col = [c for c in fdf.columns if "Preferred" in c or "Name" in c]
        if id_col:
            for _, r in fdf.iterrows():
                gid = str(r[id_col[0]])
                pname = str(r[pref_col[0]]) if pref_col else ""
                if pname and pname != "-" and pname != "nan":
                    func_map[gid] = pname

    genes, exons_by_gene = parse_evm_genes_and_exons(args.evm_gff3)
    chr_lens = {rec.id: len(rec.seq) for rec in SeqIO.parse(args.nuc_fasta, "fasta")}

    # 3. Clean & deduplicate NUPTs and NUMTs
    nupt_df = annotate_intersections(
        deduplicate_nuclear_hits(load_blast(os.path.join(args.out_dir, "raw_nupt_blast.tsv")), "NUPT"),
        genes, exons_by_gene, func_map,
    )
    numt_df = annotate_intersections(
        deduplicate_nuclear_hits(load_blast(os.path.join(args.out_dir, "raw_numt_blast.tsv")), "NUMT"),
        genes, exons_by_gene, func_map,
    )

    nupt_df.to_csv(os.path.join(args.out_dir, "nupts_prepared.tsv"), sep="\t", index=False)
    numt_df.to_csv(os.path.join(args.out_dir, "numts_prepared.tsv"), sep="\t", index=False)

    # 4. Write +/- 5 kb BED windows for ONT BAM extraction
    bed_lines = []
    for df in (nupt_df, numt_df):
        for _, r in df.iterrows():
            c = r["chrom"]
            w1 = max(0, int(r["nuc_start"]) - 5000)
            w2 = min(chr_lens.get(c, int(r["nuc_end"]) + 5000), int(r["nuc_end"]) + 5000)
            bed_lines.append(f"{c}\t{w1}\t{w2}\t{r['block_id']}\n")
    with open(os.path.join(args.out_dir, "igt_junction_windows.bed"), "w") as f:
        f.writelines(bed_lines)

    print(f"Prepared MTPTs={len(mtpt_clean)}, deduplicated NUPTs={len(nupt_df)}, deduplicated NUMTs={len(numt_df)}")


def count_junction_reads(bam, chrom, start1, end1, flank=500, min_inside=500):
    """Count ONT reads spanning nuclear flank -> IGT boundary (or full insertion if shorter)."""
    left_n, right_n, full_n = 0, 0, 0
    ins_len = end1 - start1 + 1
    req_in = min(min_inside, max(100, ins_len // 2))
    seen_q = set()
    for read in bam.fetch(chrom, max(0, start1 - flank), end1 + flank):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.mapping_quality < 20:
            continue
        if read.query_name in seen_q:
            continue
        seen_q.add(read.query_name)
        rs, re = read.reference_start + 1, read.reference_end
        spans_left = (rs <= start1 - flank) and (re >= start1 + req_in)
        spans_right = (rs <= end1 - req_in) and (re >= end1 + flank)
        if spans_left:
            left_n += 1
        if spans_right:
            right_n += 1
        if (rs <= start1 - flank) and (re >= end1 + flank):
            full_n += 1
    return left_n, right_n, full_n


def validate_mode(args):
    bam = pysam.AlignmentFile(args.bam, "rb")
    nupt_df = pd.read_csv(os.path.join(args.out_dir, "nupts_prepared.tsv"), sep="\t")
    numt_df = pd.read_csv(os.path.join(args.out_dir, "numts_prepared.tsv"), sep="\t")

    for df, out_name in [
        (nupt_df, "Table_S4_NUPTs_dedup_validated.tsv"),
        (numt_df, "Table_S5_NUMTs_dedup_validated.tsv"),
    ]:
        l_cnts, r_cnts, f_cnts, val_flags = [], [], [], []
        for _, r in df.iterrows():
            lc, rc, fc = count_junction_reads(bam, r["chrom"], int(r["nuc_start"]), int(r["nuc_end"]))
            l_cnts.append(lc)
            r_cnts.append(rc)
            f_cnts.append(fc)
            val_flags.append((lc > 0 and rc > 0) or fc > 0)
        df["ont_left_junction_reads"] = l_cnts
        df["ont_right_junction_reads"] = r_cnts
        df["ont_full_span_reads"] = f_cnts
        df["ont_physically_validated"] = val_flags
        df.to_csv(os.path.join(args.out_dir, out_name), sep="\t", index=False)

    bam.close()

    # Summary stats
    sum_rows = []
    for name, df in [("NUPT", nupt_df), ("NUMT", numt_df)]:
        sum_rows.append({
            "type": name,
            "total_dedup_blocks": len(df),
            "ge95pct_blocks": int(df["ge95pct"].sum()),
            "total_bp": int(df["length_bp"].sum()),
            "ont_validated_blocks": int(df["ont_physically_validated"].sum()),
            "putative_organellar_ORFs": int((df["gene_context"] == "putative_organellar_ORF_inside_IGT").sum()),
            "host_exon_overlaps": int((df["gene_context"] == "host_gene_exon_overlap").sum()),
            "host_intron_overlaps": int((df["gene_context"] == "host_gene_intron_overlap").sum()),
        })
    sdf = pd.DataFrame(sum_rows)
    sdf.to_csv(os.path.join(args.out_dir, "IGT_summary_stats.tsv"), sep="\t", index=False)
    print("\n=== Deduplicated & ONT-Validated IGT Summary ===")
    print(sdf.to_string(index=False))

    # Plot identity distribution (age proxy) + Chr1 vs Chr2 NUMT donation
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].hist(nupt_df["max_pident"], bins=15, alpha=0.65, label="NUPTs", color="#1b9e77", edgecolor="black")
    axes[0].hist(numt_df["max_pident"], bins=15, alpha=0.65, label="NUMTs", color="#d95f02", edgecolor="black")
    axes[0].axvline(95.0, color="black", linestyle="--", linewidth=1)
    axes[0].set_xlabel("BLAST Sequence Identity to Organelle (%)")
    axes[0].set_ylabel("Number of Deduplicated Blocks")
    axes[0].set_title("Nuclear Transfer Age Profile (Identity Proxy)")
    axes[0].legend()

    ctx_counts = pd.DataFrame({
        "NUPT": nupt_df["gene_context"].value_counts(),
        "NUMT": numt_df["gene_context"].value_counts(),
    }).fillna(0)
    ctx_counts.plot(kind="barh", ax=axes[1], color=["#1b9e77", "#d95f02"], edgecolor="black")
    axes[1].set_xlabel("Number of Blocks")
    axes[1].set_title("Genomic Context of Nuclear Transfers")
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "Fig_IGT_validation_and_age.pdf"))
    plt.savefig(os.path.join(args.out_dir, "Fig_IGT_validation_and_age.png"), dpi=300)
    plt.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["prepare", "validate"], required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--evm-gff3", default="")
    ap.add_argument("--func-tsv", default="")
    ap.add_argument("--nuc-fasta", default="")
    ap.add_argument("--bam", default="")
    args = ap.parse_args()
    if args.mode == "prepare":
        prepare_mode(args)
    else:
        validate_mode(args)


if __name__ == "__main__":
    main()
