#!/usr/bin/env python3
"""
Step 1 helper:
1. Reconcile all VN1, CH1, and CH2 mitogenome versions (GFA, R4, contig_whole, PMGA, .gb).
2. Optionally query NCBI GenBank for PZ311196 and PZ311197 to check deposited lengths.
3. Write canonical VN1_mt_canonical.fasta (Chr1 + Chr2).
4. Audit all genes in VN1, CH1, and CH2 GenBank annotations and classify into:
   - intact_native_PCG
   - pseudogene_or_fragment
   - native_rRNA
   - native_tRNA
   - MTPT_plastid_derived
"""

import argparse
import os
import subprocess
import urllib.request
import pandas as pd
from Bio import SeqIO


def fasta_stats(path):
    recs = list(SeqIO.parse(path, "fasta"))
    out = []
    for r in recs:
        seq = str(r.seq).upper()
        gc = 100.0 * (seq.count("G") + seq.count("C")) / max(len(seq), 1)
        out.append((r.id, len(seq), round(gc, 2), seq))
    return out


def gfa_stats(path):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("S\t"):
                parts = line.rstrip("\n").split("\t")
                name, seq = parts[1], parts[2].upper()
                tags = " ".join(parts[3:])
                gc = 100.0 * (seq.count("G") + seq.count("C")) / max(len(seq), 1)
                out.append((name, len(seq), round(gc, 2), tags))
    return out


def fetch_ncbi_len(acc):
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    try:
        with urllib.request.urlopen(url, timeout=8) as resp:
            txt = resp.read().decode("utf-8", errors="ignore")
        lines = [l.strip() for l in txt.splitlines() if l.strip()]
        if lines and lines[0].startswith(">"):
            seq = "".join(l for l in lines[1:] if not l.startswith(">"))
            return len(seq), lines[0]
    except Exception as e:
        return None, str(e)
    return None, "empty"


def run_blast_mtpt(canon_fasta, cp_fasta, out_tsv):
    cmd = [
        "blastn", "-query", cp_fasta, "-subject", canon_fasta,
        "-evalue", "1e-5", "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    intervals = {}
    rows = []
    for line in res.stdout.strip().splitlines():
        q, s, pid, aln_len, qs, qe, ss, se = line.split("\t")
        pid, aln_len = float(pid), int(aln_len)
        s1, s2 = sorted((int(ss), int(se)))
        if aln_len >= 100 and pid >= 80.0:
            intervals.setdefault(s, []).append((s1, s2))
            rows.append({"cp": q, "mt_chr": s, "pident": pid, "len": aln_len,
                         "cp_start": int(qs), "cp_end": int(qe), "mt_start": s1, "mt_end": s2})
    pd.DataFrame(rows).to_csv(out_tsv, sep="\t", index=False)
    return intervals


def overlaps_mtpt(chrom, start, end, mtpt_intervals):
    for s1, s2 in mtpt_intervals.get(chrom, []):
        ov = min(end, s2) - max(start, s1)
        if ov > 0 and ov >= 0.5 * max(1, (end - start)):
            return True
    return False


def parse_gb_genes(gb_path, accession, chrom_override=None, mtpt_intervals=None):
    rows = []
    for rec in SeqIO.parse(gb_path, "genbank"):
        chrom = chrom_override or rec.id
        for feat in rec.features:
            if feat.type not in ("CDS", "tRNA", "rRNA"):
                continue
            gene = feat.qualifiers.get("gene", feat.qualifiers.get("product", ["unknown"]))[0]
            start = int(feat.location.start) + 1
            end = int(feat.location.end)
            length = len(feat.location)
            is_pseudo = "pseudo" in feat.qualifiers or "pseudogene" in feat.qualifiers
            in_mtpt = overlaps_mtpt(chrom, start, end, mtpt_intervals or {})
            if feat.type == "rRNA":
                cat = "MTPT_plastid_derived" if (in_mtpt or "16S" in gene or "23S" in gene) else "native_rRNA"
            elif feat.type == "tRNA":
                cat = "MTPT_plastid_derived" if in_mtpt else "native_tRNA"
            else:
                if in_mtpt or gene.lower().startswith("ndh"):
                    cat = "MTPT_plastid_derived"
                elif is_pseudo or (gene.lower() in ("sdh3", "sdh4") and length < 150) or (gene.lower() == "rps12" and length < 300):
                    cat = "pseudogene_or_fragment"
                else:
                    cat = "intact_native_PCG"
            rows.append({
                "accession": accession,
                "chrom": chrom,
                "feature_type": feat.type,
                "gene": gene,
                "start": start,
                "end": end,
                "nt_length": length,
                "category": cat,
                "overlaps_MTPT": in_mtpt,
            })
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    out = args.out_dir
    os.makedirs(out, exist_ok=True)

    # 1. Version reconciliation table
    inv = []
    fasta_checks = [
        ("VN1_contig_whole", [os.environ["VN1_MT_CHR1"], os.environ["VN1_MT_CHR2"]]),
        ("VN1_polypolish_R4", [os.environ["VN1_MT_R4"]]),
        ("VN1_PMGA_fasta", [os.environ["VN1_MT_PMGA_FA"]]),
        ("CH1_polypolish_R4", [os.environ["CH1_MT_R4"]]),
        ("CH2_polypolish_R4", [os.environ["CH2_MT_R4"]]),
    ]
    for label, paths in fasta_checks:
        tot = 0
        details = []
        for p in paths:
            for cid, clen, gc, _ in fasta_stats(p):
                tot += clen
                details.append(f"{cid}:{clen}bp(GC={gc}%)")
        inv.append({"source": label, "total_bp": tot, "contigs": "; ".join(details), "path": "; ".join(paths)})

    for label, p in [("VN1_GFA", os.environ["VN1_MT_GFA"]),
                     ("CH1_GFA", os.environ["CH1_MT_GFA"]),
                     ("CH2_GFA", os.environ["CH2_MT_GFA"])]:
        segs = gfa_stats(p)
        tot = sum(s[1] for s in segs)
        details = "; ".join(f"{s[0]}:{s[1]}bp({s[3]})" for s in segs)
        inv.append({"source": label, "total_bp": tot, "contigs": details, "path": p})

    for acc in ["PZ311195", "PZ311196", "PZ311197"]:
        nlen, info = fetch_ncbi_len(acc)
        inv.append({"source": f"NCBI_{acc}", "total_bp": nlen if nlen else -1, "contigs": str(info), "path": "NCBI_efetch"})

    inv_df = pd.DataFrame(inv)
    inv_df.to_csv(os.path.join(out, "assembly_version_reconciliation.tsv"), sep="\t", index=False)
    print("\n=== Assembly Version Reconciliation ===")
    print(inv_df[["source", "total_bp", "contigs"]].to_string(index=False))

    # 2. Build canonical VN1 mitogenome FASTA from VN.contig1_whole + VN.contig2_whole (matches .gb files)
    c1 = list(SeqIO.parse(os.environ["VN1_MT_CHR1"], "fasta"))[0]
    c2 = list(SeqIO.parse(os.environ["VN1_MT_CHR2"], "fasta"))[0]
    c1.id, c1.description = "Chr1", "Parashorea_chinensis_VN1_mitochondrial_Chr1"
    c2.id, c2.description = "Chr2", "Parashorea_chinensis_VN1_mitochondrial_Chr2"
    canon_fa = os.path.join(out, "VN1_mt_canonical.fasta")
    SeqIO.write([c1, c2], canon_fa, "fasta")

    # 3. Identify MTPT intervals on canonical VN1 mitogenome & audit all GB annotations
    mtpt_intervals = run_blast_mtpt(canon_fa, os.environ["VN1_CP_FASTA"], os.path.join(out, "VN1_MTPT_blast.tsv"))

    gene_rows = []
    gene_rows += parse_gb_genes(os.environ["VN1_MT_GB1"], "VN1", chrom_override="Chr1", mtpt_intervals=mtpt_intervals)
    gene_rows += parse_gb_genes(os.environ["VN1_MT_GB2"], "VN1", chrom_override="Chr2", mtpt_intervals=mtpt_intervals)
    gene_rows += parse_gb_genes(os.environ["CH1_MT_GB"], "CH1", chrom_override=None, mtpt_intervals=None)
    gene_rows += parse_gb_genes(os.environ["CH2_MT_GB"], "CH2", chrom_override=None, mtpt_intervals=None)

    gdf = pd.DataFrame(gene_rows)
    gdf.to_csv(os.path.join(out, "Table2_and_S1_gene_audit.tsv"), sep="\t", index=False)

    summary = gdf.groupby(["accession", "category"]).size().unstack(fill_value=0)
    summary["TOTAL"] = summary.sum(axis=1)
    summary.to_csv(os.path.join(out, "Table2_gene_count_summary.tsv"), sep="\t")
    print("\n=== Clean Gene Category Audit (Table 2 / S1) ===")
    print(summary.to_string())


if __name__ == "__main__":
    main()
