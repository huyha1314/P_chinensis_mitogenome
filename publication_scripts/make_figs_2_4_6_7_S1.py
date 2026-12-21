#!/usr/bin/env python3
"""
Generate Springer / Tree Genetics & Genomes publication-ready figures:
  - Fig_2: Assembly Graphs (Bandage A-D) + ONT Downsampling Circular-Closure Benchmark (E)
  - Fig_4: Oriented Synteny (VN1 vs CH1, oriented CH2, Dipterocarpoideae) + In Vivo Recombination Isomers
  - Fig_6: Clean 3-Compartment IGT Atlas & ONT Physical Flanking-Junction Validation
  - Fig_7: Post-Transcriptional RNA Editing (33 Intact Native PCGs) & Purifying Selection (dN/dS + MEME FDR)
  - Fig_S1: Competitive Illumina Depth Uniformity + Per-Repeat ONT Spanning Read Breakdown
Outputs: Vector PDF + 600 DPI PNG + 600 DPI LZW TIFF for every figure.
"""

import os
import shutil
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.path import Path
import numpy as np
import pandas as pd
from PIL import Image

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
RES = f"{BASE}/revision_pipeline/results"
OUT = f"{BASE}/revision_pipeline/publication_outputs/figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_all(fig, stem):
    pdf_p = os.path.join(OUT, f"{stem}.pdf")
    png_p = os.path.join(OUT, f"{stem}.png")
    tif_p = os.path.join(OUT, f"{stem}.tiff")
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    fig.savefig(png_p, dpi=600, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    im = Image.open(png_p).convert("RGB")
    im.save(tif_p, dpi=(600, 600), compression="tiff_lzw")
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .png, .tiff)")


def panel_label(ax, letter, x=-0.08, y=1.08):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="top", ha="left", color="#111111")


# =============================================================================
# FIGURE 2: Bandage Graphs (A-D) + ONT Downsampling Benchmark (E)
# =============================================================================
def build_fig2():
    fig2_dir = f"{BASE}/P_chinensis_mitogenome/fig2"
    ds_df = pd.read_csv(f"{RES}/step2c_downsampling/Table_downsampling_benchmark.tsv", sep="\t")

    fig = plt.figure(figsize=(7.8, 8.4))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.0, 1.0, 1.25], hspace=0.48, wspace=0.18)

    panels = [
        (gs[0, 0], "A", "VN1 short-read graph (fragmented)", f"{fig2_dir}/VN1_short.png"),
        (gs[0, 1], "B", "VN1 ONT V14 graph (2 circles, 157-170x)", f"{RES}/step1_reconcile/VN1_pure_ONT.png"),
        (gs[1, 0], "C", "CH1 Yunnan ONT graph (2 circles: 1,803x / 1,546x)", f"{fig2_dir}/CH1.png"),
        (gs[1, 1], "D", "CH2 PacBio CLR (21-24x mt: 1 circle + 1 linear)", f"{fig2_dir}/CH2.png"),
    ]
    for slot, letter, title, img_path in panels:
        ax = fig.add_subplot(slot)
        im = Image.open(img_path)
        ax.imshow(im)
        ax.set_title(title, fontsize=8.0, pad=5, loc="center")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cccccc")
            sp.set_linewidth(0.6)
        ax.text(0.02, 0.96, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold",
                va="top", ha="left", color="#111111",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cccccc", lw=0.6, alpha=0.92))

    # Panel E: Downsampling benchmark
    ax_e = fig.add_subplot(gs[2, :])
    agg = ds_df.groupby("target_depth_x").agg(
        pct_both=("both_circles_closed", lambda s: 100.0 * s.mean()),
        mean_circ=("circular_major_contigs", "mean"),
        mean_max_kb=("longest_contig_bp", lambda s: s.mean() / 1000.0),
    ).reset_index().sort_values("target_depth_x")

    ax_e2 = ax_e.twinx()
    l1, = ax_e.plot(agg["target_depth_x"], agg["pct_both"], marker="o", markersize=6.5,
                    linewidth=2.2, color="#0072B2", label="Replicates closing both circles (%)")
    l2, = ax_e2.plot(agg["target_depth_x"], agg["mean_max_kb"], marker="s", markersize=5.5,
                     linewidth=1.8, linestyle="--", color="#009E73", label="Mean longest contig (kb)")

    ax_e.axvline(24, color="#D55E00", linestyle=":", linewidth=1.8)
    ax_e.text(26.5, 110, "CH2 PacBio CLR\n(21-24x depth)\n0% both closed",
              color="#D55E00", fontsize=7.3, fontweight="bold", va="top",
              bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#D55E00", lw=0.6, alpha=0.95))
    ax_e.annotate("50x: 3/3 yield exact\n'1-circle + 1-linear'",
                  xy=(50, 0), xytext=(64, 30),
                  arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
                  fontsize=7.3, fontweight="bold", color="#222222",
                  bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e7", ec="#888888", lw=0.6))

    ax_e.set_xlabel("Subsampled VN1 ONT V14 Read Depth (x; 3 replicates per depth)")
    ax_e.set_ylabel("Both Circles Closed (%)", color="#0072B2")
    ax_e2.set_ylabel("Mean Longest Contig (kb)", color="#009E73")
    ax_e.set_ylim(-6, 122)
    ax_e2.set_ylim(150, 275)
    ax_e.set_xticks([15, 25, 50, 100, 150])
    ax_e.set_title("VN1 In-Silico ONT Downsampling Benchmark (Flye --nano-hq)", pad=14)
    ax_e.spines["top"].set_visible(False)
    ax_e2.spines["top"].set_visible(False)
    ax_e.legend(handles=[l1, l2], loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#cccccc")
    panel_label(ax_e, "E", x=-0.09, y=1.18)

    save_all(fig, "Fig_2_Assembly_Graphs_and_Downsampling")


# =============================================================================
# FIGURE 3: Copy canonical circular maps from Final_submit3 (exact 413,247 bp)
# =============================================================================
def build_fig3():
    shutil.copy2(f"{BASE}/Final_submit3/Fig_3.pdf", os.path.join(OUT, "Fig_3_Circular_Mitogenome_Maps.pdf"))
    shutil.copy2(f"{BASE}/Final_submit3/Fig_3.tif", os.path.join(OUT, "Fig_3_Circular_Mitogenome_Maps.tiff"))
    im = Image.open(f"{BASE}/Final_submit3/Fig_3.tif").convert("RGB")
    im.save(os.path.join(OUT, "Fig_3_Circular_Mitogenome_Maps.png"), dpi=(600, 600))
    print("Saved Fig_3_Circular_Mitogenome_Maps (.pdf, .png, .tiff)")


# =============================================================================
# FIGURE 4: Clean Oriented Synteny (A) + In Vivo Recombination Isomers (B)
# =============================================================================
def draw_ribbon(ax, x1a, x1b, y1, x2a, x2b, y2, color, alpha=0.45):
    ym = (y1 + y2) / 2.0
    verts = [
        (x1a, y1), (x1a, ym), (x2a, ym), (x2a, y2),
        (x2b, y2), (x2b, ym), (x1b, ym), (x1b, y1), (x1a, y1)
    ]
    codes = [
        Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
        Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY
    ]
    ax.add_patch(mpatches.PathPatch(Path(verts, codes), facecolor=color, edgecolor="none", alpha=alpha))


def build_fig4():
    syn_dir = f"{RES}/step2a_repeats_synteny/synteny"
    rep3_df = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2b_three_accession_recombination.tsv", sep="\t")
    sum_df = pd.read_csv(f"{syn_dir}/synteny_summary.tsv", sep="\t")

    fig = plt.figure(figsize=(8.4, 9.6))
    gs_top = gridspec.GridSpec(2, 1, top=0.96, bottom=0.40, left=0.25, right=0.98, height_ratios=[1.15, 0.90], hspace=0.56)
    gs_bot = gridspec.GridSpec(1, 2, top=0.28, bottom=0.06, left=0.09, right=0.98, width_ratios=[1.0, 1.35], wspace=0.62)

    # Panel A: Strictly Exact Intraspecific Oriented Synteny anchored directly to VN1 (center)
    ax_a = fig.add_subplot(gs_top[0])
    vn1_c1, vn1_c2 = 242.413, 170.834
    gap_kb = 12.0

    def vn1_pos(ref, bp):
        return (bp / 1000.0) if ref == "Chr1" else (vn1_c1 + gap_kb + bp / 1000.0)

    tracks = [
        ("CH1 (Yunnan, wild)\n97.8% REF in vivo | 0 inv. vs path", f"{syn_dir}/VN1_vs_CH1.coords.tsv", 2.0),
        ("VN1 (deposited PZ311196 REF path)\n99.1% REC in vivo (matches CH2)", None, 1.0),
        ("CH2 (Hainan, ex-situ)\n100% REC in vivo | 90.0 kb inv. vs path", f"{syn_dir}/VN1_vs_CH2_oriented.coords.tsv", 0.0),
    ]
    cols = ["S1", "E1", "S2", "E2", "LEN1", "LEN2", "IDY", "LENR", "LENQ", "COVR", "COVQ", "REF", "QRY"]

    for label, coords_p, y in tracks:
        if coords_p is None:
            ax_a.plot([0, vn1_c1], [y, y], color="#111111", lw=4.5, solid_capstyle="butt")
            ax_a.plot([vn1_c1 + gap_kb, vn1_c1 + gap_kb + vn1_c2], [y, y], color="#444444", lw=4.5, solid_capstyle="butt")
            ax_a.text(vn1_c1 / 2, y + 0.12, "Chr1 (242.4 kb)", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
            ax_a.text(vn1_c1 + gap_kb + vn1_c2 / 2, y + 0.12, "Chr2 (170.8 kb)", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
            ax_a.plot([63.65, 153.18], [y, y], marker="v", markersize=5.5, linestyle="none", color="#D55E00", zorder=6)
        else:
            ax_a.plot([0, vn1_c1], [y, y], color="#999999", lw=2.6, solid_capstyle="butt")
            ax_a.plot([vn1_c1 + gap_kb, vn1_c1 + gap_kb + vn1_c2], [y, y], color="#999999", lw=2.6, solid_capstyle="butt")

    def plot_pair_ribbons(coords_p, y_vn1, y_qry, min_len=1000):
        df = pd.read_csv(coords_p, sep="\t", names=cols)
        df = df[df["LEN1"] >= min_len].copy()
        q_lens = df.groupby("QRY")["LENQ"].first().to_dict()
        q_order = sorted(q_lens.keys(), key=lambda k: q_lens[k], reverse=True)
        q_off = {}
        cur = 0.0
        for qk in q_order:
            q_off[qk] = cur
            cur += q_lens[qk] / 1000.0 + gap_kb
        for _, r in df.iterrows():
            x1a, x1b = vn1_pos(r["REF"], r["S1"]), vn1_pos(r["REF"], r["E1"])
            x2a = q_off[r["QRY"]] + r["S2"] / 1000.0
            x2b = q_off[r["QRY"]] + r["E2"] / 1000.0
            is_inv = r["S2"] > r["E2"]
            col = "#D55E00" if is_inv else "#0072B2"
            alp = 0.65 if is_inv else 0.42
            draw_ribbon(ax_a, x1a, x1b, y_vn1, x2a, x2b, y_qry, col, alpha=alp)

    plot_pair_ribbons(f"{syn_dir}/VN1_vs_CH1.coords.tsv", 1.06, 1.95, min_len=1000)
    plot_pair_ribbons(f"{syn_dir}/VN1_vs_CH2_oriented.coords.tsv", 0.94, 0.05, min_len=1000)

    ax_a.annotate("Single 90.0 kb inversion\nflanked by REP_001 (505 bp)",
                  xy=(108, 0.50), xytext=(280, 0.50),
                  arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.2),
                  fontsize=7.3, fontweight="bold", color="#B23A00",
                  bbox=dict(boxstyle="round,pad=0.25", fc="#fff4ee", ec="#D55E00", lw=0.7))

    ax_a.set_yticks([t[2] for t in tracks])
    ax_a.set_yticklabels([t[0] for t in tracks], fontsize=7.5)
    ax_a.set_xlim(-5, vn1_c1 + gap_kb + vn1_c2 + 10)
    ax_a.set_ylim(-0.32, 2.38)
    ax_a.set_xlabel("Genomic Coordinate (kb)")
    ax_a.set_title("Intraspecific Synteny (Deposited PZ311196 REF Path; VN1 & CH2 Share REC In Vivo)", pad=7, fontsize=8.4)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_visible(False)
    ax_a.tick_params(axis="y", length=0)
    leg_patches = [
        mpatches.Patch(color="#0072B2", alpha=0.55, label="Collinear block"),
        mpatches.Patch(color="#D55E00", alpha=0.70, label="Inverted block (90.0 kb isomer)"),
    ]
    ax_a.legend(handles=leg_patches, loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)
    panel_label(ax_a, "A", x=-0.32, y=1.10)

    # Panel B: Intraspecific vs. Interspecific Structural Divergence Summary (100% direct pairwise vs VN1)
    ax_b = fig.add_subplot(gs_top[1])
    comp_keys = [
        ("VN1_vs_CH1", "VN1 vs. CH1 (intraspecific)"),
        ("VN1_vs_CH2_oriented", "VN1 vs. CH2 oriented (intraspecific)"),
        ("VN1_vs_S_roxburghii", "VN1 vs. S. roxburghii (Shoreae)"),
        ("VN1_vs_H_odorata", "VN1 vs. H. odorata (Shoreae)"),
        ("VN1_vs_D_alatus", "VN1 vs. D. alatus (Dipterocarpeae)"),
        ("VN1_vs_V_rassak", "VN1 vs. V. rassak (Dipterocarpeae)"),
    ]
    rows_b = []
    for key, lbl in comp_keys:
        sub = sum_df[sum_df["comparison"] == key].iloc[0]
        c_kb = sub["collinear_bp_on_VN1"] / 1000.0
        i_kb = sub["inverted_bp_on_VN1"] / 1000.0
        rows_b.append((lbl, c_kb, i_kb, int(sub["inverted_blocks"]), sub["mean_identity"]))
    yb = np.arange(len(rows_b))
    col_kb = [r[1] for r in rows_b]
    inv_kb = [r[2] for r in rows_b]
    ax_b.barh(yb, col_kb, color="#0072B2", alpha=0.80, edgecolor="#222222", lw=0.5, label="Collinear aligned DNA (kb)")
    ax_b.barh(yb, inv_kb, left=col_kb, color="#D55E00", alpha=0.85, edgecolor="#222222", lw=0.5, label="Inverted aligned DNA (kb)")
    for i, r in enumerate(rows_b):
        tot = r[1] + r[2]
        if "CH2 oriented" in r[0]:
            inv_txt = "1 inversion (90.0 kb)"
        else:
            inv_txt = f"{r[3]} inv. blocks"
        ax_b.text(tot + 6, i, f"{tot:.1f} kb | {inv_txt} | {r[4]:.2f}% id",
                  va="center", ha="left", fontsize=7.0, color="#222222")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=7.2)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 620)
    ax_b.set_xlabel("Pairwise Aligned Mitochondrial Sequence on VN1 (kb; nucmer 1-to-1)")
    ax_b.set_title("Intraspecific Conservation vs. Interspecific Dipterocarpoideae Rearrangement", pad=22)
    ax_b.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=7.2)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.32, y=1.24)

    # Panel C: 3-Accession Stoichiometric Shifting at REP_001 (505 bp, 90.0 kb inversion repeat)
    ax_c = fig.add_subplot(gs_bot[0])
    r1 = rep3_df[rep3_df["repeat_id"] == "REP_001"].set_index("accession").loc[["CH1", "VN1", "CH2"]]
    x_c = np.arange(3)
    rec_pct = r1["recombination_freq_pct"].values
    ref_pct = 100.0 - rec_pct
    ax_c.bar(x_c, ref_pct, width=0.56, color="#56B4E9", edgecolor="#222222", lw=0.6, label="REF (PZ311196 path)")
    ax_c.bar(x_c, rec_pct, bottom=ref_pct, width=0.56, color="#D55E00", edgecolor="#222222", lw=0.6, label="REC (90 kb isomer)")
    acc_lbls = [
        "CH1\n(Yunnan wild\nONT)",
        "VN1\n(Vietnam wild\nONT V14)",
        "CH2\n(Hainan ex-situ\nCLR ZMWs)",
    ]
    for i, acc in enumerate(["CH1", "VN1", "CH2"]):
        row = r1.loc[acc]
        rec_n = int(row["REC1"] + row["REC2"])
        tot_n = int(row["total_molecules"])
        pct = row["recombination_freq_pct"]
        ax_c.text(i, 103, f"{pct:.1f}%\n({rec_n}/{tot_n})", ha="center", va="bottom",
                  fontsize=7.0, fontweight="bold", color="#B23A00" if pct > 50 else "#222222")
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(acc_lbls, fontsize=7.1, fontweight="bold")
    ax_c.set_ylim(0, 126)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_ylabel("In Vivo Isomer Composition (%)")
    ax_c.set_title("REP_001 (505 bp) Stoichiometric Shift", fontsize=8.6, pad=22)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=6.9)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.24, y=1.24)

    # Panel D: Reproducible Low-Frequency Active Repeats Across Wild VN1 & CH1 ONT
    ax_d = fig.add_subplot(gs_bot[1])
    minor_ids = ["REP_009", "REP_003", "REP_005", "REP_004", "REP_008", "REP_011", "REP_010"]
    sub_m = rep3_df[(rep3_df["repeat_id"].isin(minor_ids)) & (rep3_df["accession"].isin(["VN1", "CH1"]))]
    vn_vals = [float(sub_m[(sub_m["repeat_id"] == rid) & (sub_m["accession"] == "VN1")]["recombination_freq_pct"].iloc[0]) for rid in minor_ids]
    ch_vals = [float(sub_m[(sub_m["repeat_id"] == rid) & (sub_m["accession"] == "CH1")]["recombination_freq_pct"].iloc[0]) for rid in minor_ids]
    meta_lbls = []
    for rid in minor_ids:
        rm = sub_m[sub_m["repeat_id"] == rid].iloc[0]
        meta_lbls.append(f"{rid} ({int(rm['length_bp'])} bp, {rm['type'][:5]}, {rm['strand']})")

    yd = np.arange(len(minor_ids))
    hd = 0.36
    ax_d.barh(yd - hd/2, vn_vals, hd, color="#0072B2", edgecolor="#222222", lw=0.5, label="VN1 (Vietnam ONT)")
    ax_d.barh(yd + hd/2, ch_vals, hd, color="#009E73", edgecolor="#222222", lw=0.5, label="CH1 (Yunnan ONT)")
    for i, (vv, cv) in enumerate(zip(vn_vals, ch_vals)):
        if vv > 0:
            ax_d.text(vv + 0.03, i - hd/2, f"{vv:.2f}%", va="center", ha="left", fontsize=6.6, color="#005587")
        if cv > 0:
            ax_d.text(cv + 0.03, i + hd/2, f"{cv:.2f}%", va="center", ha="left", fontsize=6.6, color="#006b4e")
    ax_d.text(0.55, 5.2,
              "VN1 detection limit (~165x ONT):\n0/163-263 reads at REP_008/011/010\n(depth-limited vs. >1,500x CH1)",
              fontsize=6.3, color="#444444", style="italic", va="center", ha="left",
              bbox=dict(boxstyle="round,pad=0.25", fc="#f7f9fb", ec="#bbbbbb", lw=0.6))
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(meta_lbls, fontsize=7.0)
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, 1.65)
    ax_d.set_xlabel("In Vivo Recombined Frequency (% spanning ONT reads)")
    ax_d.set_title("Conserved Minor Active Repeats (VN1 vs. CH1)", fontsize=8.6, pad=22)
    ax_d.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=7.0)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.42, y=1.24)

    save_all(fig, "Fig_4_Synteny_and_InVivo_Recombination")


# =============================================================================
# FIGURE 6: Clean 3-Compartment IGT Atlas & ONT Physical Validation
# =============================================================================
def build_fig6():
    igt_dir = f"{RES}/step3_igt_validation"
    nupts = pd.read_csv(f"{igt_dir}/Table_S4_NUPTs_dedup_validated.tsv", sep="\t")
    numts = pd.read_csv(f"{igt_dir}/Table_S5_NUMTs_dedup_validated.tsv", sep="\t")
    mtpts = pd.read_csv(f"{igt_dir}/Table_S3_MTPTs_clean.tsv", sep="\t")

    fig = plt.figure(figsize=(8.0, 6.9))
    gs = gridspec.GridSpec(2, 2, hspace=0.42, wspace=0.54)

    # Panel A: Sequence identity (age proxy)
    ax_a = fig.add_subplot(gs[0, 0])
    bins = np.linspace(80, 100, 15)
    ax_a.hist(nupts["max_pident"], bins=bins, alpha=0.65, color="#009E73", edgecolor="#222222", lw=0.5,
              label=f"NUPTs (n={len(nupts)})")
    ax_a.hist(numts["max_pident"], bins=bins, alpha=0.65, color="#D55E00", edgecolor="#222222", lw=0.5,
              label=f"NUMTs (n={len(numts)})")
    ax_a.axvline(95.0, color="#333333", linestyle="--", lw=1.0)
    ax_a.text(94.4, ax_a.get_ylim()[1] * 0.88, "Recent\n(>=95%)", ha="right", va="top", fontsize=7.0, fontweight="bold")
    ax_a.set_xlabel("Sequence Identity to Organelle (%)")
    ax_a.set_ylabel("Deduplicated Blocks")
    ax_a.set_title("Nuclear Transfer Age Profile")
    ax_a.legend(loc="upper left", frameon=False, fontsize=7.2)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.18, y=1.12)

    # Panel B: Genomic Context (separating putative organellar ORFs from host overlaps)
    ax_b = fig.add_subplot(gs[0, 1])
    ctx_order = [
        ("intergenic", "Intergenic"),
        ("host_gene_intron_overlap", "Host intron overlap"),
        ("host_gene_exon_overlap", "Host exon overlap"),
        ("putative_organellar_ORF_inside_IGT", "Putative organellar ORF\ninside IGT (>=80%)"),
    ]
    nupt_c = [int((nupts["gene_context"] == k).sum()) for k, _ in ctx_order]
    numt_c = [int((numts["gene_context"] == k).sum()) for k, _ in ctx_order]
    y = np.arange(len(ctx_order))
    h = 0.36
    ax_b.barh(y + h/2, nupt_c, h, color="#009E73", edgecolor="#222222", lw=0.5, label="NUPTs")
    ax_b.barh(y - h/2, numt_c, h, color="#D55E00", edgecolor="#222222", lw=0.5, label="NUMTs")
    for i, (vc, vm) in enumerate(zip(nupt_c, numt_c)):
        ax_b.text(vc + 2, i + h/2, str(vc), va="center", fontsize=7.0)
        ax_b.text(vm + 2, i - h/2, str(vm), va="center", fontsize=7.0)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([lbl for _, lbl in ctx_order], fontsize=7.2)
    ax_b.set_xlim(0, max(max(nupt_c), max(numt_c)) * 1.20)
    ax_b.set_xlabel("Number of Blocks")
    ax_b.set_title("Nuclear Insertion Context")
    ax_b.legend(frameon=False, loc="upper right", fontsize=7.3)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.38, y=1.12)

    # Panel C: Per-chromosome distribution across Chr1-Chr7
    ax_c = fig.add_subplot(gs[1, 0])
    chrs = [f"Chr{i}" for i in range(1, 8)]
    nupt_chr = [int((nupts["chrom"] == c).sum()) for c in chrs]
    numt_chr = [int((numts["chrom"] == c).sum()) for c in chrs]
    x = np.arange(len(chrs))
    w = 0.36
    ax_c.bar(x - w/2, nupt_chr, w, color="#009E73", edgecolor="#222222", lw=0.5, label="NUPTs (59.7 kb val.)")
    ax_c.bar(x + w/2, numt_chr, w, color="#D55E00", edgecolor="#222222", lw=0.5, label="NUMTs (53.0 kb val.)")
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(chrs)
    ax_c.set_ylabel("Deduplicated Blocks")
    ax_c.set_xlabel("VN1 Nuclear Pseudochromosome")
    ax_c.set_title("Chromosomal Distribution of IGTs")
    ax_c.legend(frameon=False, fontsize=7.2)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.18, y=1.12)

    # Panel D: ONT Physical Junction Validation Rates & Spanning Read Depth
    ax_d = fig.add_subplot(gs[1, 1])
    val_nupt = int(nupts["ont_physically_validated"].sum())
    val_numt = int(numts["ont_physically_validated"].sum())
    pct_nupt = 100.0 * val_nupt / len(nupts)
    pct_numt = 100.0 * val_numt / len(numts)

    cats = [f"NUPTs\n({val_nupt}/{len(nupts)})", f"NUMTs\n({val_numt}/{len(numts)})"]
    pcts = [pct_nupt, pct_numt]
    unval = [100.0 - pct_nupt, 100.0 - pct_numt]
    x2 = np.arange(2)
    ax_d.bar(x2, pcts, width=0.5, color=["#009E73", "#D55E00"], edgecolor="#222222", lw=0.6, label="ONT junction-validated")
    ax_d.bar(x2, unval, width=0.5, bottom=pcts, color="#dddddd", edgecolor="#222222", lw=0.6, label="Unconfirmed")
    for i, p in enumerate(pcts):
        ax_d.text(i, p / 2, f"{p:.1f}%", ha="center", va="center", color="white", fontsize=9.5, fontweight="bold")
    med_nupt = int(nupts["ont_left_junction_reads"].median())
    med_numt = int(numts["ont_left_junction_reads"].median())
    ax_d.text(0.5, 118, f"Median ONT reads/junction: NUPT={med_nupt}, NUMT={med_numt}\nNon-redundant MTPTs: {len(mtpts)} blocks ({int(mtpts['length_bp'].sum()):,} bp)",
              ha="center", va="bottom", fontsize=6.7, color="#222222")
    ax_d.annotate("5 unvalidated NUMTs\n(incl. 105.3 kb Chr3 artifact)",
                  xy=(1.0, 99.0), xytext=(0.45, 108.5),
                  ha="center", va="center", fontsize=6.4, fontweight="bold", color="#8C2D04",
                  arrowprops=dict(arrowstyle="->", color="#8C2D04", lw=0.9),
                  bbox=dict(boxstyle="round,pad=0.20", fc="#fff4ee", ec="#D55E00", lw=0.6))
    ax_d.set_xticks(x2)
    ax_d.set_xticklabels(cats, fontweight="bold")
    ax_d.set_ylim(0, 136)
    ax_d.set_yticks([0, 20, 40, 60, 80, 100])
    ax_d.set_ylabel("Physically Validated Blocks (%)")
    ax_d.set_title("ONT Flanking-Junction Validation")
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.18, y=1.12)

    save_all(fig, "Fig_6_IGT_Atlas_and_ONT_Validation")


# =============================================================================
# FIGURE 7: Clean RNA Editing (463 sites, 33 Edited Native PCGs) & Selection (dN/dS)
# =============================================================================
def build_fig7():
    sel_dir = f"{RES}/step4_phylogenomics/selection"
    rna_df = pd.read_csv(f"{sel_dir}/clean_rna_editing_counts.tsv", sep="\t")
    dnds_df = pd.read_csv(f"{sel_dir}/Table_gene_dNdS_summary.tsv", sep="\t")
    meme_df = pd.read_csv(f"{sel_dir}/Table_S6_MEME_p05_candidates.tsv", sep="\t")

    case_map = {
        "ccmb": "ccmB", "ccmc": "ccmC", "ccmfc": "ccmFC", "ccmfn": "ccmFN",
        "matr": "matR", "mttb": "mttB", "nad4l": "nad4L",
    }
    dnds_df["gene_fmt"] = dnds_df["gene"].map(lambda g: case_map.get(g.lower(), g))

    fig = plt.figure(figsize=(7.6, 7.0))
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.0, 1.05], hspace=0.45)

    # Panel A: RNA Editing across 33 edited native PCGs
    ax_a = fig.add_subplot(gs[0])
    rna_sorted = rna_df.sort_values(["chrom", "editing_sites"], ascending=[True, False]).reset_index(drop=True)
    x = np.arange(len(rna_sorted))
    cols = ["#0072B2" if c == "Chr1" else "#E69F00" for c in rna_sorted["chrom"]]
    ax_a.bar(x, rna_sorted["editing_sites"], color=cols, edgecolor="#222222", linewidth=0.5)
    for i, val in enumerate(rna_sorted["editing_sites"]):
        ax_a.text(i, val + 0.6, str(val), ha="center", va="bottom", fontsize=6.5)
    c1_n = int((rna_sorted["chrom"] == "Chr1").sum())
    ax_a.axvline(c1_n - 0.5, color="#555555", linestyle="--", lw=0.9)
    c1_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr1"]["editing_sites"].sum())
    c2_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr2"]["editing_sites"].sum())
    ax_a.text(c1_n / 2 - 0.5, 38.5, f"Chr1 ({c1_n} PCGs, {c1_sum} sites)", ha="center", fontweight="bold", color="#0072B2", fontsize=8.0)
    ax_a.text(c1_n + (len(rna_sorted) - c1_n) / 2 - 0.5, 38.5, f"Chr2 ({len(rna_sorted)-c1_n} PCGs, {c2_sum} sites)", ha="center", fontweight="bold", color="#B87600", fontsize=8.0)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(rna_sorted["gene"], rotation=55, ha="right", fontsize=7.3, style="italic")
    ax_a.set_ylim(0, 42)
    ax_a.set_ylabel("Predicted C-to-U Editing Sites")
    ax_a.set_title(f"Predicted RNA Editing Across 33 Native Mt PCGs in VN1 (Total = {c1_sum + c2_sum} sites)", pad=8)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.09, y=1.12)

    # Panel B: Global dN/dS (MG94) across 33 orthologous intact native PCGs + MEME BH-FDR summary
    ax_b = fig.add_subplot(gs[1])
    dnds_sorted = dnds_df.dropna(subset=["global_dNdS"]).sort_values("global_dNdS", ascending=True).reset_index(drop=True)
    x2 = np.arange(len(dnds_sorted))
    d_cols = ["#009E73" if v < 1.0 else "#CC79A7" for v in dnds_sorted["global_dNdS"]]
    ax_b.bar(x2, dnds_sorted["global_dNdS"], color=d_cols, edgecolor="#222222", linewidth=0.5)
    ax_b.axhline(1.0, color="#D55E00", linestyle="--", lw=1.3, label="Neutral evolution (dN/dS = 1.0)")
    n_purif = int((dnds_sorted["global_dNdS"] < 1.0).sum())
    n_edit_ov = int(meme_df["overlaps_VN1_RNA_edit"].sum())
    ax_b.text(0.02, 0.95,
              f"Purifying selection (dN/dS < 1): {n_purif}/{len(dnds_sorted)} orthologous PCGs\n"
              f"HyPhy MEME (10,112 codons): {len(meme_df)} raw p<0.05 ({n_edit_ov} overlap RNA-edit sites)\n"
              f"After BH-FDR correction: 0 sites significant (all q = 1.0)",
              transform=ax_b.transAxes, va="top", ha="left", fontsize=7.2,
              bbox=dict(boxstyle="round,pad=0.32", fc="#f8f9fa", ec="#aaaaaa", lw=0.6))
    ax_b.set_xticks(x2)
    ax_b.set_xticklabels(dnds_sorted["gene_fmt"], rotation=55, ha="right", fontsize=7.3, style="italic")
    ax_b.set_ylim(0, 4.15)
    ax_b.set_ylabel("Gene-wide dN/dS (MG94)")
    ax_b.set_title("Evolutionary Constraint Across 33 Orthologous Dipterocarpoideae Mt PCGs", pad=8)
    ax_b.legend(loc="upper left", bbox_to_anchor=(0.01, 0.62), frameon=False, fontsize=7.5)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.09, y=1.12)

    save_all(fig, "Fig_7_RNA_Editing_and_Selection")


# =============================================================================
# FIGURE S1: Competitive Illumina Coverage Uniformity (A, B) + Repeat Spanning Breakdown (C)
# =============================================================================
def build_figS1():
    dp_df = pd.read_csv(f"{RES}/step2b_heteroplasmy/illumina_per_base_depth.tsv", sep="\t", names=["chrom", "pos", "depth"])
    rep_df = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2_active_repeats_isomers.tsv", sep="\t")

    fig = plt.figure(figsize=(7.6, 8.2))
    gs = gridspec.GridSpec(3, 1, height_ratios=[0.95, 0.95, 1.32], hspace=0.62)

    for idx, (chrom, letter, col, title) in enumerate([
        ("Chr1", "A", "#0072B2", "Chr1 (242.4 kb) - Competitive Illumina Depth (MAPQ >= 30)"),
        ("Chr2", "B", "#009E73", "Chr2 (170.8 kb) - Competitive Illumina Depth (MAPQ >= 30; mean 634x, CV = 24.3%)"),
    ]):
        ax = fig.add_subplot(gs[idx])
        sub = dp_df[dp_df["chrom"] == chrom].copy()
        sub["kb"] = (sub["pos"] - 1) // 1000
        w = sub.groupby("kb")["depth"].mean().reset_index()
        ax.fill_between(w["kb"], w["depth"], color=col, alpha=0.25)
        ax.plot(w["kb"], w["depth"], color=col, lw=1.0)
        if chrom == "Chr1":
            ax.axvspan(56.7, 161.3, color="#eeeeee", alpha=0.85, zorder=0)
            ax.text(109.0, 520, "~105.3 kb unvalidated NUMT_block_051 footprint\n(0 ONT junctions; multi-mapping filtered at MAPQ >= 30)",
                    ha="center", va="center", fontsize=7.0, fontweight="bold", color="#555555",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bbbbbb", lw=0.6))
        ax.set_ylabel("Depth (x)")
        ax.set_xlabel("Position (kb)")
        ax.set_title(title, fontsize=8.4, pad=6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        panel_label(ax, letter, x=-0.10, y=1.18)

    ax_c = fig.add_subplot(gs[2])
    y = np.arange(len(rep_df))
    ref_tot = rep_df["REF1_reads"] + rep_df["REF2_reads"]
    rec_tot = rep_df["REC1_reads"] + rep_df["REC2_reads"]
    ax_c.barh(y, ref_tot, color="#56B4E9", edgecolor="#222222", lw=0.5, label="Reference conformation (REF1+REF2)")
    ax_c.barh(y, rec_tot, left=ref_tot, color="#D55E00", edgecolor="#222222", lw=0.5, label="Recombined conformation (REC1+REC2)")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([f"{r.repeat_id} ({r.length} bp, {r.strand})" for _, r in rep_df.iterrows()], fontsize=7.2)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 320)
    ax_c.set_xlabel("Unambiguous Spanning VN1 ONT Reads (overhang >= 200 bp)")
    ax_c.set_title("Per-Repeat Spanning ONT Read Counts Across All 11 Repeats (>=100 bp)", fontsize=8.5, pad=22)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=7.3)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.10, y=1.22)

    save_all(fig, "Fig_S1_Coverage_and_Repeat_Reads")


if __name__ == "__main__":
    build_fig2()
    build_fig3()
    build_fig4()
    build_fig6()
    build_fig7()
    build_figS1()
    print("All Python publication figures built cleanly!")
