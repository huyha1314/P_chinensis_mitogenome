#!/usr/bin/env python3
"""
Step 2c helper: Summarize Flye circular closure across downsampled ONT depths (200x -> 15x).
"""

import argparse
import glob
import os
import re
import matplotlib.pyplot as plt
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", required=True)
    args = ap.parse_args()

    rows = []
    for info in sorted(glob.glob(os.path.join(args.in_dir, "d*_rep*", "assembly_info.txt"))):
        tag = os.path.basename(os.path.dirname(info))
        m = re.match(r"d(\d+)_rep(\d+)", tag)
        if not m:
            continue
        target_depth, rep = int(m.group(1)), int(m.group(2))
        df = pd.read_csv(info, sep="\t")
        # Filter contigs >= 50 kb (representing major mitochondrial chromosomes)
        major = df[df["length"] >= 50000] if not df.empty else df
        n_circ = int((major["circ."] == "Y").sum()) if not major.empty else 0
        max_len = int(major["length"].max()) if not major.empty else 0
        tot_len = int(major["length"].sum()) if not major.empty else 0
        rows.append({
            "target_depth_x": target_depth,
            "replicate": rep,
            "total_contigs": int(len(df)),
            "major_contigs_ge50kb": int(len(major)),
            "circular_major_contigs": n_circ,
            "both_circles_closed": (n_circ >= 2 and len(major) == 2),
            "longest_contig_bp": max_len,
            "total_major_bp": tot_len,
        })

    out_df = pd.DataFrame(rows).sort_values(["target_depth_x", "replicate"], ascending=[False, True])
    out_df.to_csv(os.path.join(args.in_dir, "Table_downsampling_benchmark.tsv"), sep="\t", index=False)
    print("\n=== ONT Downsampling Flye Closure Benchmark ===")
    print(out_df.to_string(index=False))

    agg = out_df.groupby("target_depth_x").agg(
        mean_circular=("circular_major_contigs", "mean"),
        pct_both_closed=("both_circles_closed", lambda s: 100.0 * s.mean()),
    ).reset_index()

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(agg["target_depth_x"], agg["pct_both_closed"], marker="o", linewidth=2, color="#7570b3")
    ax.axvline(24, color="red", linestyle="--", label="CH2 PacBio CLR depth (~24x)")
    ax.set_xlabel("Subsampled ONT Sequencing Depth (x)")
    ax.set_ylabel("Replicates Closing Both Circles (%)")
    ax.set_title("Mitogenome Circular Closure vs. Long-Read Depth (VN1 Benchmark)")
    ax.set_ylim(-5, 105)
    ax.legend()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    plt.savefig(os.path.join(args.in_dir, "Fig_downsampling_closure.pdf"))
    plt.savefig(os.path.join(args.in_dir, "Fig_downsampling_closure.png"), dpi=300)
    plt.close()


if __name__ == "__main__":
    main()
