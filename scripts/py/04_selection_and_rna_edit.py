#!/usr/bin/env python3
"""
Step 4 helper (part 2, fixed):
1. Summarize predicted C-to-U RNA editing sites across intact native VN1 mitochondrial PCGs
   (excluding MTPT ndhB and pseudogenes sdh3/sdh4).
2. For each gene alignment, PRUNE the species tree to match the exact taxa present in that gene
   (preventing HyPhy taxon-mismatch failures), strip internal/trailing stop codons, and run HyPhy MEME.
3. Cross-check every MEME site (p < 0.05) against predicted RNA editing codons, and apply
   Benjamini-Hochberg FDR correction across all tested codon sites.
4. Generate clean Fig 8 replacement (Fig_8_clean_rna_edit_and_selection.pdf).
"""

import argparse
import copy
import glob
import json
import os
import re
import subprocess
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


EXCLUDED = {"ndhb", "sdh3", "sdh4"}


def bh_fdr(pvals):
    n = len(pvals)
    if n == 0:
        return []
    order = np.argsort(pvals)
    ranked = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        q = min(prev, pvals[idx] * n / (i + 1))
        ranked[idx] = q
        prev = q
    return ranked.tolist()


def strip_stops_for_hyphy(in_fa, out_fa):
    recs = []
    taxa = []
    for r in SeqIO.parse(in_fa, "fasta"):
        s = str(r.seq).upper()
        codons = []
        for i in range(0, len(s) - 2, 3):
            c = s[i:i+3]
            if c in ("TAA", "TAG", "TGA"):
                codons.append("---")
            else:
                codons.append(c)
        recs.append(SeqRecord(Seq("".join(codons)), id=r.id, description=""))
        taxa.append(r.id)
    SeqIO.write(recs, out_fa, "fasta")
    return set(taxa)


def prune_tree_for_taxa(base_tree, keep_taxa, out_nwk):
    t = copy.deepcopy(base_tree)
    for tip in list(t.get_terminals()):
        if tip.name not in keep_taxa:
            t.prune(tip)
    Phylo.write(t, out_nwk, "newick")


def summarize_rna_editing(tsv_path, out_tsv):
    rows = []
    with open(tsv_path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            m = re.match(r"(chr\d+)_([^_]+)_CDS.*!(\d+)$", parts[0])
            if not m:
                continue
            chrom, gene, pos = m.group(1), m.group(2), int(m.group(3))
            if gene.lower() in EXCLUDED:
                continue
            prob = float(parts[-1]) if len(parts) >= 5 else 1.0
            rows.append({"chrom": chrom.replace("chr", "Chr"), "gene": gene, "cds_pos": pos, "prob": prob})
    df = pd.DataFrame(rows)
    counts = df.groupby(["chrom", "gene"]).size().reset_index(name="editing_sites")
    counts.to_csv(out_tsv, sep="\t", index=False)
    return counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes-dir", required=True)
    ap.add_argument("--species-tree", required=True)
    ap.add_argument("--rna-edit-tsv", required=True)
    ap.add_argument("--edit-map-tsv", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    hyphy_in = os.path.join(args.out_dir, "hyphy_inputs")
    hyphy_out = os.path.join(args.out_dir, "hyphy_json")
    os.makedirs(hyphy_in, exist_ok=True)
    os.makedirs(hyphy_out, exist_ok=True)

    rna_counts = summarize_rna_editing(args.rna_edit_tsv, os.path.join(args.out_dir, "clean_rna_editing_counts.tsv"))
    base_tree = Phylo.read(args.species_tree, "newick")

    edit_map = {}
    if os.path.exists(args.edit_map_tsv) and os.path.getsize(args.edit_map_tsv) > 0:
        edf = pd.read_csv(args.edit_map_tsv, sep="\t")
        for _, r in edf.iterrows():
            edit_map.setdefault(str(r["gene"]).lower(), set()).add(int(r["trimmed_codon_1based"]))

    meme_rows = []
    fel_summary = []
    for fa in sorted(glob.glob(os.path.join(args.genes_dir, "*.fasta"))):
        gene = os.path.basename(fa).replace(".fasta", "")
        if gene.lower() in EXCLUDED:
            continue
        clean_fa = os.path.join(hyphy_in, f"{gene}.clean.fasta")
        gene_taxa = strip_stops_for_hyphy(fa, clean_fa)
        gene_tree = os.path.join(hyphy_in, f"{gene}.tree.nwk")
        prune_tree_for_taxa(base_tree, gene_taxa, gene_tree)

        meme_json = os.path.join(hyphy_out, f"{gene}.MEME.json")
        if not os.path.exists(meme_json):
            cmd = ["hyphy", f"CPU={min(args.threads, 8)}", "meme", "--alignment", clean_fa,
                   "--tree", gene_tree, "--output", meme_json]
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0 or not os.path.exists(meme_json):
                print(f"Warning: HyPhy MEME failed for {gene}: {res.stderr[:250]}")
                continue

        data = json.load(open(meme_json))
        headers = [h[0] for h in data["MLE"]["headers"]]
        pval_idx = next(i for i, h in enumerate(headers) if "p-value" in h.lower())
        alpha_idx = next(i for i, h in enumerate(headers) if "alpha" in h.lower())
        beta_idx = next(i for i, h in enumerate(headers) if "beta" in h.lower() and "+" in h)
        rows = data["MLE"]["content"]["0"]
        n_sig = 0
        for site_i, vals in enumerate(rows, start=1):
            pv = float(vals[pval_idx])
            if pv < 0.05:
                n_sig += 1
            meme_rows.append({
                "gene": gene,
                "codon_site": site_i,
                "alpha": float(vals[alpha_idx]),
                "beta_plus": float(vals[beta_idx]),
                "p_value": pv,
                "overlaps_VN1_RNA_edit": site_i in edit_map.get(gene.lower(), set()),
            })

        omega = None
        fits = data.get("fits", {})
        for k, v in fits.items():
            if "MG94" in k and "Rate Distributions" in v:
                rd = v["Rate Distributions"]
                for rk, rv in rd.items():
                    if "non-synonymous/synonymous" in rk:
                        if isinstance(rv, list) and rv and isinstance(rv[0], list):
                            omega = float(rv[0][0])
                        elif isinstance(rv, (int, float)):
                            omega = float(rv)
                        break
        fel_summary.append({
            "gene": gene,
            "n_taxa": len(gene_taxa),
            "tested_codons": len(rows),
            "raw_p05_sites": n_sig,
            "global_dNdS": omega,
        })

    mdf = pd.DataFrame(meme_rows)
    if not mdf.empty:
        mdf["fdr_q_value"] = bh_fdr(mdf["p_value"].tolist())
        mdf.to_csv(os.path.join(args.out_dir, "Table_S6_MEME_all_sites_FDR.tsv"), sep="\t", index=False)
        sig_df = mdf[mdf["p_value"] < 0.05].sort_values("p_value")
        sig_df.to_csv(os.path.join(args.out_dir, "Table_S6_MEME_p05_candidates.tsv"), sep="\t", index=False)
        print(f"\n=== Clean HyPhy MEME Summary ({len(mdf)} total codons tested across {len(fel_summary)} intact PCGs) ===")
        print(f"Raw p < 0.05 sites: {len(sig_df)} | Overlaps VN1 RNA edit: {int(sig_df['overlaps_VN1_RNA_edit'].sum())} | FDR q < 0.05 sites: {int((mdf['fdr_q_value'] < 0.05).sum())}")
        if not sig_df.empty:
            print(sig_df.head(20).to_string(index=False))

    fdf = pd.DataFrame(fel_summary)
    fdf.to_csv(os.path.join(args.out_dir, "Table_gene_dNdS_summary.tsv"), sep="\t", index=False)

    fig, axes = plt.subplots(2, 1, figsize=(11, 7.5))
    rna_sorted = rna_counts.sort_values(["chrom", "editing_sites"], ascending=[True, False])
    colors = ["#2b8cbe" if c == "Chr1" else "#e6550d" for c in rna_sorted["chrom"]]
    axes[0].bar(rna_sorted["gene"], rna_sorted["editing_sites"], color=colors, edgecolor="black", linewidth=0.5)
    axes[0].set_ylabel("Predicted C-to-U RNA Editing Sites")
    axes[0].set_title("A. RNA Editing Across Intact Native Mitochondrial PCGs (Chr1=Blue, Chr2=Orange)")
    axes[0].tick_params(axis="x", rotation=60)

    if not fdf.empty and fdf["global_dNdS"].notna().any():
        fplot = fdf.dropna(subset=["global_dNdS"]).sort_values("global_dNdS", ascending=False)
        axes[1].bar(fplot["gene"], fplot["global_dNdS"], color="#636363", edgecolor="black", linewidth=0.5)
        axes[1].axhline(1.0, color="red", linestyle="--", linewidth=1, label="Neutral evolution (dN/dS = 1)")
        axes[1].set_ylabel("Gene-wide dN/dS (MG94)")
        axes[1].set_title("B. Dominant Purifying Selection Across Dipterocarpoideae Native Mt PCGs")
        axes[1].tick_params(axis="x", rotation=60)
        axes[1].legend()

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "Fig_8_clean_rna_edit_and_selection.pdf"))
    plt.savefig(os.path.join(args.out_dir, "Fig_8_clean_rna_edit_and_selection.png"), dpi=300)
    plt.close()


if __name__ == "__main__":
    main()
