#!/usr/bin/env python3
"""
Step 2b helper:
1. Summarize Illumina coverage uniformity (mean, median, SD, CV, 1-kb windows) across Chr1 & Chr2.
2. Filter bcftools mpileup calls for genuine intra-individual heteroplasmy outside MTPT/NUMT masks:
   - DP >= 200, minor allele count >= 10, MAF >= 1.0% and < 95.0%, biallelic SNV, outside mask_igt_exclusion.bed.
"""

import argparse
import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def load_mask(bed_path):
    masks = {}
    if not os.path.exists(bed_path) or os.path.getsize(bed_path) == 0:
        return masks
    with open(bed_path) as f:
        for line in f:
            c, s, e = line.strip().split("\t")[:3]
            masks.setdefault(c, []).append((int(s) + 1, int(e)))
    return masks


def in_mask(chrom, pos, masks):
    for s, e in masks.get(chrom, []):
        if s <= pos <= e:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--depth-tsv", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--mask-bed", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    df_dp = pd.read_csv(args.depth_tsv, sep="\t", names=["chrom", "pos", "depth"])
    cov_rows = []
    win_rows = []
    for chrom, sub in df_dp.groupby("chrom"):
        vals = sub["depth"].values
        cov_rows.append({
            "chrom": chrom,
            "length_bp": int(len(vals)),
            "mean_depth": round(float(np.mean(vals)), 2),
            "median_depth": round(float(np.median(vals)), 2),
            "sd_depth": round(float(np.std(vals)), 2),
            "cv_pct": round(100.0 * float(np.std(vals)) / max(float(np.mean(vals)), 1e-6), 2),
            "pct_ge_100x": round(100.0 * float(np.mean(vals >= 100)), 2),
        })
        sub = sub.copy()
        sub["win"] = (sub["pos"] - 1) // 1000
        w = sub.groupby("win")["depth"].mean().reset_index()
        w["chrom"] = chrom
        w["mid_kb"] = w["win"] + 0.5
        win_rows.append(w)

    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(os.path.join(args.out_dir, "coverage_uniformity_summary.tsv"), sep="\t", index=False)
    print("\n=== Illumina Coverage Uniformity Summary ===")
    print(cov_df.to_string(index=False))

    masks = load_mask(args.mask_bed)
    het_rows = []
    with open(args.vcf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, pos, _, ref, alt, qual, _, info, fmt, sample = parts[:10]
            pos = int(pos)
            if alt == "<*>" or alt == "." or len(ref) != 1 or len(alt) != 1:
                continue
            if in_mask(chrom, pos, masks):
                continue
            fmt_keys = fmt.split(":")
            samp_vals = sample.split(":")
            if "AD" not in fmt_keys:
                continue
            ad_str = samp_vals[fmt_keys.index("AD")]
            ads = [int(x) for x in ad_str.split(",") if x.isdigit()]
            if len(ads) < 2:
                continue
            dp = sum(ads)
            ref_c, alt_c = ads[0], ads[1]
            maf = alt_c / dp if dp > 0 else 0.0
            if dp >= 200 and alt_c >= 10 and 0.01 <= maf < 0.95:
                het_rows.append({
                    "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                    "total_dp": dp, "ref_count": ref_c, "alt_count": alt_c,
                    "alt_freq_pct": round(100.0 * maf, 2),
                })

    het_df = pd.DataFrame(het_rows)
    het_df.to_csv(os.path.join(args.out_dir, "Table_heteroplasmy_candidates.tsv"), sep="\t", index=False)
    print(f"\nCandidate clean heteroplasmic SNVs (DP>=200, alt>=10, 1%-95%, outside MTPT/NUMT mask): {len(het_df)}")
    if not het_df.empty:
        print(het_df.head(20).to_string(index=False))

    # Plot 1-kb sliding coverage across Chr1 & Chr2
    win_df = pd.concat(win_rows, ignore_index=True)
    fig, axes = plt.subplots(2, 1, figsize=(11, 5.5), sharex=False)
    for ax, chrom in zip(axes, sorted(win_df["chrom"].unique())):
        sub = win_df[win_df["chrom"] == chrom]
        ax.plot(sub["mid_kb"], sub["depth"], color="#1b7837", linewidth=1.0)
        ax.set_ylabel("Illumina Depth (x)")
        ax.set_title(f"{chrom} — 1 kb Window Coverage Uniformity")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    axes[-1].set_xlabel("Position (kb)")
    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "Fig_coverage_and_heteroplasmy.pdf"))
    plt.savefig(os.path.join(args.out_dir, "Fig_coverage_and_heteroplasmy.png"), dpi=300)
    plt.close()


if __name__ == "__main__":
    main()
