#!/usr/bin/env python3
"""
Generate a minimalist, publication-grade Springer Nature Journal Graphical Abstract
for Parashorea chinensis (Functional & Integrative Genomics / Tree Genetics & Genomes).

Design principles:
  - Pure white background (#FFFFFF), zero dashboard chrome, zero URLs/DOIs/paper title
  - Semantic 3-hue Okabe-Ito palette bound consistently to biological meaning:
      * Blue (#0072B2): Native reference / clean mitochondrial signal
      * Teal (#009E73): Validated biological signal / organismal anchor
      * Vermilion (#D55E00): Artifact / inverted REC isomer / non-mt contamination
  - ~60 words total, large legible fonts readable even as a journal TOC thumbnail
  - Minimalist biological anchor on far left: emergent Parashorea chinensis canopy tree
    silhouette + 3-compartment (nuclear, plastid, bipartite 2-circle mtDNA) schematic
  - Four enlarged real-data panels plotted directly from verified pipeline TSVs
"""

import os
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Circle, Wedge, Polygon, FancyArrowPatch, Arc

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
RES = f"{BASE}/revision_pipeline/results"
OUT = f"{BASE}/revision_pipeline/publication_outputs/figures"
HP_FIG = f"{BASE}/HANDOVER_PACKAGE_TGG_Parashorea_chinensis/02_Publication_Figures"
os.makedirs(OUT, exist_ok=True)

BLUE = "#0072B2"
TEAL = "#009E73"
VERM = "#D55E00"
SLATE = "#1E293B"
MUTED = "#64748B"
LINE = "#E2E8F0"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.9,
    "axes.edgecolor": SLATE,
    "xtick.color": SLATE,
    "ytick.color": SLATE,
})


def draw_tree_and_compartments(ax):
    """Minimalist emergent tropical canopy tree (Parashorea chinensis) + true-circle 3-compartment schematic."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 18.5)
    ax.set_aspect("equal", adjustable="box")
    ax.axis("off")

    # 1. Emergent dipterocarp canopy tree silhouette (buttressed trunk + wide emergent rainforest crown)
    trunk = Polygon(
        [(4.20, 10.6), (4.62, 11.7), (4.70, 14.3), (5.30, 14.3), (5.38, 11.7), (5.80, 10.6),
         (5.22, 10.85), (4.78, 10.85)],
        closed=True, facecolor="#5C4033", edgecolor="none", zorder=2
    )
    ax.add_patch(trunk)
    ax.plot([5.0, 3.1], [13.4, 14.7], color="#5C4033", lw=2.0, solid_capstyle="round", zorder=2)
    ax.plot([5.0, 6.9], [13.5, 14.7], color="#5C4033", lw=2.0, solid_capstyle="round", zorder=2)
    # Wide layered emergent crown (true circles!)
    crown_circles = [
        (2.4, 15.1, 1.55, "#1B6B53"),
        (7.6, 15.1, 1.55, "#1B6B53"),
        (3.8, 16.0, 1.75, "#008762"),
        (6.2, 16.0, 1.75, "#008762"),
        (5.0, 16.4, 1.90, TEAL),
        (5.0, 14.9, 1.65, TEAL),
    ]
    for cx, cy, r, col in crown_circles:
        ax.add_patch(Circle((cx, cy), r, facecolor=col, edgecolor="none", alpha=0.95, zorder=3))
    ax.plot([1.8, 8.2], [10.6, 10.6], color="#CBD5E1", lw=1.0, zorder=1)

    ax.text(5.0, 9.55, r"$\it{Parashorea\ chinensis}$", fontsize=9.8, fontweight="bold",
            color=SLATE, ha="center", va="center")
    ax.text(5.0, 8.55, "3-Compartment Resource", fontsize=7.6, color=MUTED, ha="center", va="center")

    # 2. Compact 3-compartment diagram (true circles!)
    nuc_y = 6.55
    for idx, ch_h in enumerate([1.35, 1.22, 1.12, 1.02, 0.92, 0.82, 0.72]):
        cx = 1.25 + idx * 0.42
        ax.plot([cx, cx], [nuc_y - ch_h/2, nuc_y + ch_h/2], color="#64748B", lw=2.6, solid_capstyle="round")
    ax.text(2.51, 5.45, "Nuclear\n322.7 Mb", fontsize=7.2, fontweight="bold", color="#475569", ha="center", va="top")

    cp_c = Circle((7.65, 6.55), 0.92, facecolor="none", edgecolor=TEAL, lw=2.5)
    ax.add_patch(cp_c)
    ax.text(7.65, 5.45, "Plastid\n152.0 kb", fontsize=7.2, fontweight="bold", color=TEAL, ha="center", va="top")

    # Bipartite 2-circle Mitogenome (true geometric circles!)
    c1 = Circle((3.10, 2.35), 1.48, facecolor="none", edgecolor=BLUE, lw=2.8)
    ax.add_patch(c1)
    inv_arc = Arc((3.10, 2.35), 2.96, 2.96, angle=0, theta1=20, theta2=155, color=VERM, lw=2.9)
    ax.add_patch(inv_arc)
    c2 = Circle((7.15, 2.35), 1.15, facecolor="none", edgecolor=BLUE, lw=2.6)
    ax.add_patch(c2)
    ax.text(3.10, 2.35, "Chr1\n242 kb", fontsize=6.8, fontweight="bold", color=BLUE, ha="center", va="center")
    ax.text(7.15, 2.35, "Chr2\n171 kb", fontsize=6.6, fontweight="bold", color=BLUE, ha="center", va="center")
    ax.text(5.05, 0.25, "Bipartite mtDNA (413.2 kb)", fontsize=7.6, fontweight="bold", color=BLUE, ha="center", va="center")


def build_journal_graphical_abstract():
    ds_df = pd.read_csv(f"{RES}/step2c_downsampling/Table_downsampling_benchmark.tsv", sep="\t")
    rep3_df = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2b_three_accession_recombination.tsv", sep="\t")
    gate_df = pd.read_csv(f"{RES}/step3_igt_validation/IGT_2D_ONT_diagnostic_gate.tsv", sep="\t")
    mask_df = pd.read_csv(f"{RES}/step5_plant_stage3_rnaseq/Table_Stage3_competitive_masking_EXACT.tsv", sep="\t").set_index("category")

    fig = plt.figure(figsize=(13.2, 4.7), facecolor="#FFFFFF")

    # Clean background layer for thin 0.6 pt vertical dividers & panel headers/takeaways
    bg = fig.add_axes([0, 0, 1, 1], zorder=0)
    bg.set_xlim(0, 1)
    bg.set_ylim(0, 1)
    bg.axis("off")

    # Layout x-boundaries: [Anchor: 0.01..0.175] | [P1: 0.19..0.38] | [P2: 0.40..0.585] | [P3: 0.605..0.795] | [P4: 0.81..0.99]
    div_xs = [0.183, 0.391, 0.594, 0.803]
    for dx in div_xs:
        bg.plot([dx, dx], [0.06, 0.94], color=LINE, lw=0.8, zorder=1)

    # Small minimalist arrow from organism anchor into Panel 1
    arr = FancyArrowPatch(
        (0.171, 0.50), (0.194, 0.50),
        arrowstyle="-|>,head_length=5,head_width=3.5",
        color=MUTED, lw=1.4, zorder=3
    )
    bg.add_patch(arr)

    # Panel centers, headers, and single bold takeaways (~60 words total!)
    centers = [0.287, 0.493, 0.699, 0.901]
    headers = [
        "1. Depth Depletion",
        "2. In Vivo SSS (REP_001)",
        "3. 2D ONT IGT Gate",
        "4. Competitive RNA-seq",
    ]
    takeaways = [
        ("≤50× mimics linear Chr1", VERM),
        ("2.2% vs. 99.1–100% REC", VERM),
        ("105.3 kb artifact caught", VERM),
        ("77.8% unmasked RNA = artifacts", VERM),
    ]
    for cx, hdr, (tk, tk_col) in zip(centers, headers, takeaways):
        bg.text(cx, 0.935, hdr, fontsize=10.5, fontweight="bold", color=SLATE, ha="center", va="center")
        bg.text(cx, 0.055, tk, fontsize=9.2, fontweight="bold", color=tk_col, ha="center", va="center")

    # =========================================================================
    # LEFT ANCHOR: Parashorea chinensis Tree + 3-Compartment Schematic
    # =========================================================================
    ax0 = fig.add_axes([0.008, 0.04, 0.168, 0.91], zorder=4)
    ax0.set_facecolor("none")
    draw_tree_and_compartments(ax0)

    # =========================================================================
    # PANEL 1: Depth Depletion Benchmark (VN1 ONT 150x -> 15x vs CH2 23x)
    # =========================================================================
    ax1 = fig.add_axes([0.228, 0.225, 0.148, 0.625], zorder=5)
    ax1.set_facecolor("none")
    agg = ds_df.groupby("target_depth_x").agg(
        pct_both=("both_circles_closed", lambda s: 100.0 * s.mean()),
    ).reset_index().sort_values("target_depth_x")

    ax1.axvspan(10, 50, color=VERM, alpha=0.08, zorder=0)
    ax1.fill_between(agg["target_depth_x"], agg["pct_both"], color=BLUE, alpha=0.12)
    ax1.plot(agg["target_depth_x"], agg["pct_both"], marker="o", markersize=6.2, lw=2.3, color=BLUE, zorder=4)
    ax1.axvline(23, color=VERM, linestyle="--", lw=1.8, zorder=3)

    ax1.text(28, 97, "CH2 CLR\n23× mtDNA", fontsize=8.0, fontweight="bold", color=VERM, va="top", ha="left")
    ax1.annotate("50×: 0/3\n(1-circ + 1-lin)", xy=(53, 1), xytext=(116, 11),
                 ha="center", va="center", fontsize=7.2, fontweight="bold", color=SLATE,
                 arrowprops=dict(arrowstyle="->", color=SLATE, lw=1.0))

    ax1.set_xlim(10, 162)
    ax1.set_ylim(-6, 110)
    ax1.set_xticks([15, 50, 100, 150])
    ax1.set_yticks([0, 50, 100])
    ax1.tick_params(labelsize=8.0)
    ax1.set_xlabel("VN1 ONT Depth (×)", fontsize=8.5, fontweight="bold", color=SLATE)
    ax1.set_ylabel("2 Circles Closed (%)", fontsize=8.5, fontweight="bold", color=BLUE)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # =========================================================================
    # PANEL 2: Single-Molecule In Vivo SSS at REP_001
    # =========================================================================
    ax2 = fig.add_axes([0.432, 0.225, 0.148, 0.595], zorder=5)
    ax2.set_facecolor("none")
    r1 = rep3_df[rep3_df["repeat_id"] == "REP_001"].set_index("accession").loc[["CH1", "VN1", "CH2"]]
    xc = np.arange(3)
    rec_pct = r1["recombination_freq_pct"].values
    ref_pct = 100.0 - rec_pct

    ax2.bar(xc, ref_pct, width=0.56, color=BLUE, edgecolor=SLATE, lw=0.7, label="REF")
    ax2.bar(xc, rec_pct, bottom=ref_pct, width=0.56, color=VERM, edgecolor=SLATE, lw=0.7, label="REC (90 kb)")
    for i, pct in enumerate(rec_pct):
        ax2.text(i, 104, f"{pct:.1f}%", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold", color=VERM if pct > 50 else SLATE)

    ax2.set_xticks(xc)
    ax2.set_xticklabels(["CH1\n(wild)", "VN1\n(wild)", "CH2\n(ex-situ)"], fontsize=8.0, fontweight="bold")
    ax2.set_ylim(0, 120)
    ax2.set_yticks([0, 50, 100])
    ax2.tick_params(axis="y", labelsize=8.0)
    ax2.set_ylabel("In Vivo Isomer (%)", fontsize=8.5, fontweight="bold", color=SLATE)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, 1.00), ncol=2, frameon=False,
               fontsize=7.8, handlelength=1.1, columnspacing=0.9)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # =========================================================================
    # PANEL 3: 2D ONT Physical Verification Gate (316 Raw Blocks, Clean 1000 Tick!)
    # =========================================================================
    ax3 = fig.add_axes([0.638, 0.225, 0.150, 0.625], zorder=5)
    ax3.set_facecolor("none")
    val_all = gate_df[gate_df["ont_validated"]]
    rej = gate_df[~gate_df["ont_validated"]]
    b51 = gate_df[gate_df["block_id"] == "NUMT_block_051"].iloc[0]

    ax3.scatter(val_all["interior_ont_depth"] + 1, val_all["min_junc_reads"] + 1,
                s=14, alpha=0.62, color=TEAL, edgecolor="#0B3D2E", lw=0.25, label="Verified (307)")
    ax3.scatter(rej["interior_ont_depth"] + 1, rej["min_junc_reads"] + 1,
                s=26, marker="X", color="#64748B", edgecolor=SLATE, lw=0.4, zorder=6, label="Rejected (9)")
    ax3.scatter([b51["interior_ont_depth"] + 1], [b51["min_junc_reads"] + 1],
                s=115, marker="*", color=VERM, edgecolor=SLATE, lw=0.6, zorder=8)

    ax3.axhline(4.0, color=VERM, linestyle="--", lw=1.0)
    ax3.axhspan(0.65, 4.0, color=VERM, alpha=0.08, zorder=0)
    ax3.annotate("105.3 kb\nartifact", xy=(b51["interior_ont_depth"] + 1, 1.18), xytext=(12, 2.2),
                 fontsize=7.6, fontweight="bold", color=VERM, ha="center", va="center",
                 arrowprops=dict(arrowstyle="->", color=VERM, lw=1.1), zorder=9)

    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlim(0.6, 2600)
    ax3.set_ylim(0.65, 140)
    ax3.set_xticks([1, 11, 101, 1001])
    ax3.set_xticklabels(["0", "10", "100", "1000"], fontsize=7.8)
    ax3.set_yticks([1, 4, 21, 101])
    ax3.set_yticklabels(["0", "3", "20", "100"], fontsize=7.8)
    ax3.set_xlabel("Interior ONT Depth (×)", fontsize=8.5, fontweight="bold", color=SLATE)
    ax3.set_ylabel("Bridging ONT Reads", fontsize=8.5, fontweight="bold", color=SLATE)
    ax3.legend(loc="upper left", frameon=False, fontsize=7.4, handletextpad=0.2, borderpad=0.1)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # =========================================================================
    # PANEL 4: Competitive RNA-seq Gate + 3 Bold Frameless Numeric Proof Rows
    # =========================================================================
    ax4 = fig.add_axes([0.818, 0.655, 0.168, 0.165], zorder=5)
    ax4.set_facecolor("none")
    mt_clean = float(mask_df.loc["Unique_Mito_MAPQ60", "pct_of_unmasked_mt"])
    artifacts = 100.0 - mt_clean  # 77.79% exact (65.0% plastid + 6.0% NUMT + 6.8% amb./unm.)

    ax4.barh([0], [artifacts], height=0.58, color=VERM, edgecolor=SLATE, lw=0.7)
    ax4.barh([0], [mt_clean], left=[artifacts], height=0.58, color=BLUE, edgecolor=SLATE, lw=0.7)
    ax4.text(artifacts * 0.5, 0, "Artifacts\n77.8%", ha="center", va="center",
             color="white", fontsize=8.0, fontweight="bold")
    ax4.text(artifacts + mt_clean * 0.5, 0, "Clean\n22.2%", ha="center", va="center",
             color="white", fontsize=7.2, fontweight="bold")

    ax4.set_xlim(0, 100)
    ax4.set_ylim(-0.55, 0.55)
    ax4.set_yticks([])
    ax4.set_xticks([0, 50, 100])
    ax4.set_xticklabels(["0%", "50%", "100%"], fontsize=7.6)
    ax4.set_title("Unmasked mt RNA (n = 20,911)", fontsize=8.0, fontweight="bold", color=SLATE, pad=4)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)
    ax4.spines["left"].set_visible(False)

    # Three bold, frameless, typography-first empirical badges (readable at thumbnail size!)
    stat_rows = [
        (0.495, "48/50", "C-to-U edits (96%)", TEAL),
        (0.355, "13", "splice junctions (2 trans)", BLUE),
        (0.215, "18", "chimeric IGT loci", TEAL),
    ]
    for sy, big_num, desc, col in stat_rows:
        bg.text(0.868, sy, big_num, fontsize=12.6, fontweight="bold", color=col, ha="right", va="center")
        bg.text(0.876, sy, desc, fontsize=8.2, fontweight="bold", color=SLATE, ha="left", va="center")
        if sy > 0.25:
            bg.plot([0.822, 0.985], [sy - 0.068, sy - 0.068], color="#F1F5F9", lw=0.8)

    for ext, kw in [
        ("pdf", dict(bbox_inches="tight", pad_inches=0.14)),
        ("png", dict(dpi=600, bbox_inches="tight", pad_inches=0.14)),
        ("tiff", dict(dpi=600, bbox_inches="tight", pad_inches=0.14, pil_kwargs={"compression": "tiff_lzw"})),
    ]:
        p = f"{OUT}/Graphical_Abstract.{ext}"
        fig.savefig(p, facecolor="#FFFFFF", **kw)
        print(f"Saved {p}")

    shutil.copy2(f"{OUT}/Graphical_Abstract.png", f"{HP_FIG}/PNG_for_Review_and_Slides/Graphical_Abstract.png")
    shutil.copy2(f"{OUT}/Graphical_Abstract.pdf", f"{HP_FIG}/TIFF_and_PDF_for_Journal_Upload/Graphical_Abstract.pdf")
    shutil.copy2(f"{OUT}/Graphical_Abstract.tiff", f"{HP_FIG}/TIFF_and_PDF_for_Journal_Upload/Graphical_Abstract.tiff")
    plt.close(fig)
    print("Synced clean Journal Graphical Abstract into Handover Package!")


if __name__ == "__main__":
    build_journal_graphical_abstract()
