#!/usr/bin/env python3
"""
Generate Springer publication-ready figures at true double-column print width (~178 mm):
  - Fig_2: Pure-vector Panel A Bandage graph (zero label collisions) + Bandage B-D +
           ONT Downsampling Benchmark (E) with individual n=3 replicate points & mean ± SD
  - Fig_4: Oriented Synteny + 3-Accession REP_001 Shift + Conserved Minor Active Repeats
  - Fig_S1: Competitive Illumina Depth Uniformity (Chr1=Blue, Chr2=Gold matching Fig. 7A) +
            Per-Repeat ONT Spanning Read Breakdown (explicit inv./dir. orientation)
Outputs: Vector PDF + 600 DPI PNG + 600 DPI LZW TIFF for every figure.
"""

import os
import re
import xml.etree.ElementTree as ET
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
    "font.size": 7.5,
    "axes.titlesize": 8.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.6,
    "axes.labelweight": "bold",
    "xtick.labelsize": 6.8,
    "ytick.labelsize": 6.8,
    "legend.fontsize": 6.6,
    "axes.linewidth": 0.75,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_all(fig, stem):
    pdf_p = os.path.join(OUT, f"{stem}.pdf")
    png_p = os.path.join(OUT, f"{stem}.png")
    tif_p = os.path.join(OUT, f"{stem}.tiff")
    fig.savefig(pdf_p, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    fig.savefig(png_p, dpi=600, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    im = Image.open(png_p).convert("RGB")
    im.save(tif_p, dpi=(600, 600), compression="tiff_lzw")
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .png, .tiff)")


def panel_label(ax, letter, x=-0.09, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
            va="top", ha="left", color="#111111")


def parse_svg_path_to_mpl(d_str, scale=8.62008, tx=-110.0, ty=-127.0):
    """Parse Qt Bandage SVG path ('M', 'L', 'C') into Matplotlib Path in pixel coords."""
    tokens = re.findall(r"[MLC]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d_str)
    verts, codes = [], []
    i = 0
    cmd = None
    while i < len(tokens):
        if tokens[i] in ("M", "L", "C"):
            cmd = tokens[i]
            i += 1
        if cmd == "M":
            x, y = float(tokens[i]) * scale + tx, float(tokens[i + 1]) * scale + ty
            verts.append((x, y))
            codes.append(Path.MOVETO)
            i += 2
            cmd = "L"
        elif cmd == "L":
            x, y = float(tokens[i]) * scale + tx, float(tokens[i + 1]) * scale + ty
            verts.append((x, y))
            codes.append(Path.LINETO)
            i += 2
        elif cmd == "C":
            for _ in range(3):
                x, y = float(tokens[i]) * scale + tx, float(tokens[i + 1]) * scale + ty
                verts.append((x, y))
                codes.append(Path.CURVE4)
                i += 2
        else:
            i += 1
    return Path(verts, codes)


def draw_vn1_short_clean(ax, svg_path):
    """Render exact Bandage VN1_short.svg graph ribbons in pure vector with ZERO colliding labels."""
    tree = ET.parse(svg_path)
    root = tree.getroot()
    ns = {"s": "http://www.w3.org/2000/svg"}

    for g in root.findall(".//s:g", ns):
        tr = g.attrib.get("transform", "")
        if "8.62008" not in tr:
            continue
        fill = g.attrib.get("fill", "none")
        stroke = g.attrib.get("stroke", "none")
        for ch in g:
            if not ch.tag.endswith("path"):
                continue
            d = ch.attrib.get("d", "")
            if not d:
                continue
            p = parse_svg_path_to_mpl(d)
            if fill not in ("", "none", "#ffffff"):
                ax.add_patch(mpatches.PathPatch(p, facecolor=fill, edgecolor="none", zorder=2))
            elif stroke not in ("", "none"):
                lw = 0.6 if stroke == "#000000" else 0.45
                ax.add_patch(mpatches.PathPatch(p, facecolor="none", edgecolor=stroke, lw=lw, zorder=3))

    # Crisp, non-overlapping labels on major contigs (derived from exact Bandage GFA lengths & coords)
    major_labels = [
        (315, 118, "70.4 kb", "center"),
        (1205, 695, "142.3 kb", "center"),
        (715, 535, "65.2 kb", "center"),
        (100, 815, "46.7 kb", "center"),
        (385, 585, "42.6 kb", "center"),
        (295, 765, "17.2 kb", "center"),
        (930, 85, "10.9 kb", "center"),
        (1245, 130, "5.7 kb", "center"),
    ]
    for lx, ly, txt, ha in major_labels:
        ax.text(lx, ly, txt, ha=ha, va="center", fontsize=6.0, fontweight="bold", color="#111111",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.86), zorder=5)

    ax.text(0.50, 0.03, "13 contigs (4 repeat junctions: 125–491 bp)", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=5.6, style="italic", color="#444444",
            bbox=dict(boxstyle="round,pad=0.16", fc="#f8f9fa", ec="#cccccc", lw=0.5, alpha=0.95), zorder=6)

    ax.set_xlim(15, 1365)
    ax.set_ylim(1045, 20)  # Extra bottom whitespace so summary box never touches 46.7 kb
    ax.set_aspect("equal", adjustable="box")


def draw_bandage_svg_clean(ax, svg_path, labels, xlim=(-20, 1410), ylim=(900, 50)):
    """Render exact Bandage SVG graph paths in pure vector (skipping tiny Bandage text paths)
    and overlay clean, centered Matplotlib annotations."""
    tree = ET.parse(svg_path)
    root = tree.getroot()
    ns = {"s": "http://www.w3.org/2000/svg"}

    for g in root.findall(".//s:g", ns):
        tr = g.attrib.get("transform", "")
        m = re.match(r"matrix\(([^,]+),0,0,([^,]+),([^,]+),([^)]+)\)", tr)
        if not m:
            continue
        sc, _, tx, ty = [float(v) for v in m.groups()]
        if sc < 3.0:  # Skip outlined Bandage text-glyph transforms (~1.3x)
            continue
        fill = g.attrib.get("fill", "none")
        stroke = g.attrib.get("stroke", "none")
        for ch in g:
            if not ch.tag.endswith("path"):
                continue
            d = ch.attrib.get("d", "")
            if not d:
                continue
            p = parse_svg_path_to_mpl(d, scale=sc, tx=tx, ty=ty)
            if fill not in ("", "none", "#ffffff"):
                ax.add_patch(mpatches.PathPatch(p, facecolor=fill, edgecolor="#333333", lw=0.35, zorder=2))
            elif stroke not in ("", "none"):
                ax.add_patch(mpatches.PathPatch(p, facecolor="none", edgecolor=stroke, lw=0.75, zorder=3))

    for lx, ly, txt, col, fsz in labels:
        ax.text(lx, ly, txt, ha="center", va="center", fontsize=fsz, fontweight="bold", color=col,
                linespacing=1.18, zorder=6)

    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal", adjustable="box")


# =============================================================================
# FIGURE 2: Bandage Graphs (A-D) + ONT Downsampling Benchmark (E, n=3 points + SD)
# =============================================================================
def build_fig2():
    fig2_dir = f"{BASE}/P_chinensis_mitogenome/fig2"
    ds_df = pd.read_csv(f"{RES}/step2c_downsampling/Table_downsampling_benchmark.tsv", sep="\t")

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 7.5))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.0, 1.0, 1.32], hspace=0.44, wspace=0.14)

    # Panel A: Pure-vector de-overlapped Bandage graph
    ax_a = fig.add_subplot(gs[0, 0])
    draw_vn1_short_clean(ax_a, f"{fig2_dir}/VN1_short.svg")
    ax_a.set_title("VN1 short-read graph (fragmented)", fontsize=7.6, pad=4, loc="center")
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ax_a.spines.values():
        sp.set_edgecolor("#cccccc")
        sp.set_linewidth(0.6)
    ax_a.text(0.025, 0.96, "A", transform=ax_a.transAxes, fontsize=10.5, fontweight="bold",
              va="top", ha="left", color="#111111",
              bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cccccc", lw=0.5, alpha=0.94))

    panels = [
        (gs[0, 1], "B", "VN1 ONT V14 (2 circles: 170× / 157×)", f"{fig2_dir}/VN1.svg",
         [(353.2, 481.3, "Chr1\n242,485 bp\n170.0×", "#111111", 6.4),
          (1100.9, 481.3, "Chr2\n170,343 bp\n157.0×", "#111111", 5.5)],
         (-10, 1385), (900, 60)),
        (gs[1, 0], "C", "CH1 Yunnan ONT (2 circles: 1,803× / 1,546×)", f"{fig2_dir}/CH1.svg",
         [(352.4, 481.1, "Chr1\n241,446 bp\n1,803×", "#111111", 6.4),
          (1100.0, 481.1, "Chr2\n170,041 bp\n1,546×", "#111111", 5.5)],
         (-10, 1385), (900, 60)),
        (gs[1, 1], "D", "CH2 PacBio CLR (21–24×: 1 circle + 1 linear)", f"{fig2_dir}/CH2.svg",
         [(760.0, 135.0, "Linear Chr1: 241,236 bp (24.0×)", "#B23A00", 6.4),
          (645.3, 512.0, "Chr2\n170,324 bp\n21.0×", "#111111", 5.3)],
         (-20, 1415), (820, 10)),
    ]
    for slot, letter, title, svg_path, annots, xl, yl in panels:
        ax = fig.add_subplot(slot)
        draw_bandage_svg_clean(ax, svg_path, annots, xlim=xl, ylim=yl)
        ax.set_title(title, fontsize=7.6, pad=4, loc="center")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cccccc")
            sp.set_linewidth(0.6)
        ax.text(0.025, 0.96, letter, transform=ax.transAxes, fontsize=10.5, fontweight="bold",
                va="top", ha="left", color="#111111",
                bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#cccccc", lw=0.5, alpha=0.94))

    # Panel E: Downsampling benchmark with individual n=3 replicate points + mean ± SD (Rule 4!)
    ax_e = fig.add_subplot(gs[2, :])
    agg = ds_df.groupby("target_depth_x").agg(
        pct_both=("both_circles_closed", lambda s: 100.0 * s.mean()),
        mean_max_kb=("longest_contig_bp", lambda s: s.mean() / 1000.0),
        sd_max_kb=("longest_contig_bp", lambda s: s.std(ddof=1) / 1000.0),
    ).reset_index().sort_values("target_depth_x")

    ax_e2 = ax_e.twinx()
    l1, = ax_e.plot(agg["target_depth_x"], agg["pct_both"], marker="o", markersize=6.0,
                    linewidth=2.0, color="#0072B2", label="Replicates closing both circles (%)", zorder=5)

    # Individual replicate scatter (n=3 per depth, tiny deterministic horizontal jitter so all 3 points visible!)
    jitter_map = {1: -1.6, 2: 0.0, 3: 1.6}
    jx = ds_df["target_depth_x"] + ds_df["replicate"].map(jitter_map)
    jy = ds_df["longest_contig_bp"] / 1000.0
    sc_pts = ax_e2.scatter(jx, jy, s=22, facecolors="white", edgecolors="#009E73", linewidths=1.0,
                           alpha=0.95, zorder=4, label="Individual replicates (n = 3/depth)")
    eb = ax_e2.errorbar(agg["target_depth_x"], agg["mean_max_kb"], yerr=agg["sd_max_kb"],
                        marker="s", markersize=4.8, linewidth=1.6, linestyle="--", color="#009E73",
                        capsize=3.0, capthick=0.9, elinewidth=1.0, label="Longest contig mean ± SD (kb)", zorder=3)

    ax_e.axvline(24, color="#D55E00", linestyle=":", linewidth=1.6)
    ax_e.text(26.5, 112, "CH2 PacBio CLR\n(21–24× depth)\n0/3 both closed",
              color="#D55E00", fontsize=6.7, fontweight="bold", va="top",
              bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="#D55E00", lw=0.6, alpha=0.95))
    ax_e.annotate("50×: 3/3 yield exact\n'1-circle + 1-linear'",
                  xy=(50, 0), xytext=(64, 34),
                  arrowprops=dict(arrowstyle="->", color="#444444", lw=0.95),
                  fontsize=6.7, fontweight="bold", color="#222222",
                  bbox=dict(boxstyle="round,pad=0.22", fc="#fff8e7", ec="#888888", lw=0.55))

    ax_e.set_xlabel("Subsampled VN1 ONT V14 Read Depth (×; n = 3 replicates per depth)")
    ax_e.set_ylabel("Both Circles Closed (%)", color="#0072B2")
    ax_e2.set_ylabel("Longest Contig Length (kb)", color="#009E73")
    ax_e.set_ylim(-6, 122)
    ax_e2.set_ylim(150, 278)
    ax_e.set_xticks([15, 25, 50, 100, 150])
    ax_e.set_xticklabels(["15×", "25×", "50×", "100×", "150×"])
    ax_e.set_title("VN1 In Silico ONT Downsampling Benchmark (n = 15 assemblies)", pad=10)
    ax_e.spines["top"].set_visible(False)
    ax_e2.spines["top"].set_visible(False)
    ax_e.legend(handles=[l1, eb, sc_pts], loc="lower right", frameon=True,
                facecolor="white", framealpha=0.95, edgecolor="#cccccc", fontsize=6.2)
    panel_label(ax_e, "E", x=-0.09, y=1.15)

    save_all(fig, "Fig_2_Assembly_Graphs_and_Downsampling")


# =============================================================================
# FIGURE 4: Oriented Synteny (A, B) + In Vivo Recombination Isomers (C, D) — 178 mm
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

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 8.2))
    gs_top = gridspec.GridSpec(2, 1, top=0.96, bottom=0.40, left=0.28, right=0.98, height_ratios=[1.15, 0.92], hspace=0.58)
    gs_bot = gridspec.GridSpec(1, 2, top=0.28, bottom=0.06, left=0.09, right=0.98, width_ratios=[1.0, 1.38], wspace=0.68)

    # Panel A
    ax_a = fig.add_subplot(gs_top[0])
    vn1_c1, vn1_c2 = 242.413, 170.834
    gap_kb = 12.0

    def vn1_pos(ref, bp):
        return (bp / 1000.0) if ref == "Chr1" else (vn1_c1 + gap_kb + bp / 1000.0)

    tracks = [
        ("CH1 (Yunnan, wild)\n97.8% REF in vivo | 0 inv.", f"{syn_dir}/VN1_vs_CH1.coords.tsv", 2.0),
        ("VN1 (PZ311196 REF path)\n99.1% REC in vivo (= CH2)", None, 1.0),
        ("CH2 (Hainan, ex situ)\n100% REC in vivo | 90 kb inv.", f"{syn_dir}/VN1_vs_CH2_oriented.coords.tsv", 0.0),
    ]
    cols = ["S1", "E1", "S2", "E2", "LEN1", "LEN2", "IDY", "LENR", "LENQ", "COVR", "COVQ", "REF", "QRY"]

    for label, coords_p, y in tracks:
        if coords_p is None:
            ax_a.plot([0, vn1_c1], [y, y], color="#111111", lw=4.0, solid_capstyle="butt")
            ax_a.plot([vn1_c1 + gap_kb, vn1_c1 + gap_kb + vn1_c2], [y, y], color="#444444", lw=4.0, solid_capstyle="butt")
            ax_a.text(vn1_c1 / 2, y + 0.13, "Chr1 (242.4 kb)", ha="center", va="bottom", fontsize=6.6, fontweight="bold")
            ax_a.text(vn1_c1 + gap_kb + vn1_c2 / 2, y + 0.13, "Chr2 (170.8 kb)", ha="center", va="bottom", fontsize=6.6, fontweight="bold")
            ax_a.plot([63.65, 153.18], [y, y], marker="v", markersize=4.8, linestyle="none", color="#D55E00", zorder=6)
        else:
            ax_a.plot([0, vn1_c1], [y, y], color="#999999", lw=2.3, solid_capstyle="butt")
            ax_a.plot([vn1_c1 + gap_kb, vn1_c1 + gap_kb + vn1_c2], [y, y], color="#999999", lw=2.3, solid_capstyle="butt")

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
                  xy=(108, 0.50), xytext=(274, 0.50),
                  arrowprops=dict(arrowstyle="->", color="#D55E00", lw=1.1),
                  fontsize=6.4, fontweight="bold", color="#B23A00",
                  bbox=dict(boxstyle="round,pad=0.22", fc="#fff4ee", ec="#D55E00", lw=0.65))

    ax_a.set_yticks([t[2] for t in tracks])
    ax_a.set_yticklabels([t[0] for t in tracks], fontsize=6.6)
    ax_a.set_xlim(-5, vn1_c1 + gap_kb + vn1_c2 + 10)
    ax_a.set_ylim(-0.32, 2.40)
    ax_a.set_xlabel("Genomic Coordinate (kb)")
    ax_a.set_title("Intraspecific Synteny (Deposited PZ311196 Path; VN1 & CH2 Share REC In Vivo)", pad=6, fontsize=7.6)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_visible(False)
    ax_a.tick_params(axis="y", length=0)
    leg_patches = [
        mpatches.Patch(color="#0072B2", alpha=0.55, label="Collinear block"),
        mpatches.Patch(color="#D55E00", alpha=0.70, label="Inverted block (90.0 kb isomer)"),
    ]
    ax_a.legend(handles=leg_patches, loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.3)
    panel_label(ax_a, "A", x=-0.38, y=1.10)

    # Panel B
    ax_b = fig.add_subplot(gs_top[1])
    comp_keys = [
        ("VN1_vs_CH1", "VN1 vs. CH1 (intraspecific)"),
        ("VN1_vs_CH2_oriented", "VN1 vs. CH2 oriented (intraspecific)"),
        ("VN1_vs_S_roxburghii", r"VN1 vs. $\it{S.\ roxburghii}$ (Shoreae)"),
        ("VN1_vs_H_odorata", r"VN1 vs. $\it{H.\ odorata}$ (Shoreae)"),
        ("VN1_vs_D_alatus", r"VN1 vs. $\it{D.\ alatus}$ (Dipterocarpeae)"),
        ("VN1_vs_V_rassak", r"VN1 vs. $\it{V.\ rassak}$ (Dipterocarpeae)"),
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
    ax_b.barh(yb, col_kb, color="#0072B2", alpha=0.82, edgecolor="#222222", lw=0.45, label="Collinear aligned DNA (kb)")
    ax_b.barh(yb, inv_kb, left=col_kb, color="#D55E00", alpha=0.85, edgecolor="#222222", lw=0.45, label="Inverted aligned DNA (kb)")
    for i, r in enumerate(rows_b):
        tot = r[1] + r[2]
        inv_txt = "1 inv. (90.0 kb)" if "CH2 oriented" in r[0] else f"{r[3]} inv. blocks"
        ax_b.text(tot + 6, i, f"{tot:.1f} kb | {inv_txt} | {r[4]:.2f}% id",
                  va="center", ha="left", fontsize=6.1, color="#222222")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=6.4)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 645)
    ax_b.set_xlabel("Pairwise Aligned Mitochondrial Sequence on VN1 (kb; 1-to-1)")
    ax_b.set_title("Intraspecific Conservation vs. Dipterocarpoideae Rearrangement", pad=20, fontsize=7.6)
    ax_b.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=6.4)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.38, y=1.24)

    # Panel C
    ax_c = fig.add_subplot(gs_bot[0])
    r1 = rep3_df[rep3_df["repeat_id"] == "REP_001"].set_index("accession").loc[["CH1", "VN1", "CH2"]]
    x_c = np.arange(3)
    rec_pct = r1["recombination_freq_pct"].values
    ref_pct = 100.0 - rec_pct
    ax_c.bar(x_c, ref_pct, width=0.56, color="#56B4E9", edgecolor="#222222", lw=0.55, label="REF (PZ311196)")
    ax_c.bar(x_c, rec_pct, bottom=ref_pct, width=0.56, color="#D55E00", edgecolor="#222222", lw=0.55, label="REC (90 kb inv.)")
    acc_lbls = ["CH1\n(Yunnan\nONT)", "VN1\n(Vietnam\nONT V14)", "CH2\n(Hainan\nCLR ZMWs)"]
    for i, acc in enumerate(["CH1", "VN1", "CH2"]):
        row = r1.loc[acc]
        rec_n = int(row["REC1"] + row["REC2"])
        tot_n = int(row["total_molecules"])
        pct = row["recombination_freq_pct"]
        ax_c.text(i, 103, f"{pct:.1f}%\n({rec_n}/{tot_n})", ha="center", va="bottom",
                  fontsize=6.2, fontweight="bold", color="#B23A00" if pct > 50 else "#222222")
    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(acc_lbls, fontsize=6.4, fontweight="bold")
    ax_c.set_ylim(0, 128)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_ylabel("In Vivo Isomer Composition (%)")
    ax_c.set_title("REP_001 (505 bp) Stoichiometric Shift", fontsize=7.6, pad=20)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=6.1)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.27, y=1.24)

    # Panel D: Plain-English repeat labels (intra/inter, inv./dir.) & clean 0% direct labels (no prose box!)
    ax_d = fig.add_subplot(gs_bot[1])
    minor_ids = ["REP_009", "REP_003", "REP_005", "REP_004", "REP_008", "REP_011", "REP_010"]
    sub_m = rep3_df[(rep3_df["repeat_id"].isin(minor_ids)) & (rep3_df["accession"].isin(["VN1", "CH1"]))]
    vn_rows = {rid: sub_m[(sub_m["repeat_id"] == rid) & (sub_m["accession"] == "VN1")].iloc[0] for rid in minor_ids}
    ch_rows = {rid: sub_m[(sub_m["repeat_id"] == rid) & (sub_m["accession"] == "CH1")].iloc[0] for rid in minor_ids}
    vn_vals = [float(vn_rows[rid]["recombination_freq_pct"]) for rid in minor_ids]
    ch_vals = [float(ch_rows[rid]["recombination_freq_pct"]) for rid in minor_ids]
    meta_lbls = []
    for rid in minor_ids:
        rm = vn_rows[rid]
        loc_s = "intra" if "intra" in str(rm["type"]).lower() else "inter"
        ori_s = "inv." if str(rm["strand"]).strip() == "-" else "dir."
        meta_lbls.append(f"{rid} ({int(rm['length_bp'])} bp, {loc_s}, {ori_s})")

    yd = np.arange(len(minor_ids))
    hd = 0.36
    ax_d.barh(yd - hd/2, vn_vals, hd, color="#0072B2", edgecolor="#222222", lw=0.45, label="VN1 (Vietnam, ~165×)")
    ax_d.barh(yd + hd/2, ch_vals, hd, color="#009E73", edgecolor="#222222", lw=0.45, label="CH1 (Yunnan, >1,500×)")
    for i, rid in enumerate(minor_ids):
        vv, cv = vn_vals[i], ch_vals[i]
        vn_tot = int(vn_rows[rid]["total_molecules"])
        if vv > 0:
            ax_d.text(vv + 0.03, i - hd/2, f"{vv:.2f}%", va="center", ha="left", fontsize=5.9, color="#005587")
        else:
            ax_d.text(0.03, i - hd/2, f"0% (0/{vn_tot})", va="center", ha="left", fontsize=5.6, style="italic", color="#666666")
        if cv > 0:
            ax_d.text(cv + 0.03, i + hd/2, f"{cv:.2f}%", va="center", ha="left", fontsize=5.9, color="#006b4e")
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(meta_lbls, fontsize=6.1)
    ax_d.invert_yaxis()
    ax_d.set_xlim(0, 1.55)
    ax_d.set_xlabel("In Vivo Recombined Frequency (% spanning ONT reads)")
    ax_d.set_title("Conserved Minor Active Repeats (VN1 vs. CH1)", fontsize=7.6, pad=20)
    ax_d.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=6.1)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.48, y=1.24)

    save_all(fig, "Fig_4_Synteny_and_InVivo_Recombination")


# =============================================================================
# FIGURE S1: Coverage Uniformity (Chr1=Blue, Chr2=Gold matching Fig. 7A) + Repeat Reads
# =============================================================================
def build_figS1():
    dp_df = pd.read_csv(f"{RES}/step2b_heteroplasmy/illumina_per_base_depth.tsv", sep="\t", names=["chrom", "pos", "depth"])
    rep_df = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2_active_repeats_isomers.tsv", sep="\t")

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 7.5))
    gs = gridspec.GridSpec(3, 1, height_ratios=[0.95, 0.95, 1.32], hspace=0.60)

    # Lock Chr1=Blue (#0072B2) and Chr2=Gold (#D68F00) matching Fig. 7A (never Plastid-Teal!)
    for idx, (chrom, letter, col, title) in enumerate([
        ("Chr1", "A", "#0072B2", "Chr1 (242.4 kb) — Competitive Illumina Depth (MAPQ ≥ 30)"),
        ("Chr2", "B", "#D68F00", "Chr2 (170.8 kb) — Competitive Illumina Depth (MAPQ ≥ 30; mean 634×, CV = 24.3%)"),
    ]):
        ax = fig.add_subplot(gs[idx])
        sub = dp_df[dp_df["chrom"] == chrom].copy()
        sub["kb"] = (sub["pos"] - 1) // 1000
        w = sub.groupby("kb")["depth"].mean().reset_index()
        ax.fill_between(w["kb"], w["depth"], color=col, alpha=0.24)
        ax.plot(w["kb"], w["depth"], color=col, lw=1.0)
        if chrom == "Chr1":
            ax.axvspan(56.7, 161.3, color="#eeeeee", alpha=0.85, zorder=0)
            ax.text(109.0, 500, "~105.3 kb unvalidated NUMT_block_051 footprint\n(0 ONT junctions; multi-mapping filtered at MAPQ ≥ 30)",
                    ha="center", va="center", fontsize=6.4, fontweight="bold", color="#555555",
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#bbbbbb", lw=0.55))
        ax.set_ylabel("Depth (×)")
        ax.set_xlabel("Position (kb)")
        ax.set_title(title, fontsize=7.8, pad=5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        panel_label(ax, letter, x=-0.10, y=1.18)

    ax_c = fig.add_subplot(gs[2])
    y = np.arange(len(rep_df))
    ref_tot = rep_df["REF1_reads"] + rep_df["REF2_reads"]
    rec_tot = rep_df["REC1_reads"] + rep_df["REC2_reads"]
    ax_c.barh(y, ref_tot, color="#56B4E9", edgecolor="#222222", lw=0.45, label="Reference conformation (REF1 + REF2)")
    ax_c.barh(y, rec_tot, left=ref_tot, color="#D55E00", edgecolor="#222222", lw=0.45, label="Recombined conformation (REC1 + REC2)")
    ax_c.set_yticks(y)
    ax_c.set_yticklabels([f"{r.repeat_id} ({r.length} bp, {'inv.' if str(r.strand).strip() == '-' else 'dir.'})" for _, r in rep_df.iterrows()], fontsize=6.5)
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 320)
    ax_c.set_xlabel("Unambiguous Spanning VN1 ONT Reads (overhang ≥ 200 bp)")
    ax_c.set_title("Per-Repeat Spanning ONT Read Counts Across All 11 Repeats (≥100 bp)", fontsize=7.8, pad=20)
    ax_c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=6.6)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.10, y=1.22)

    save_all(fig, "Fig_S1_Coverage_and_Repeat_Reads")


if __name__ == "__main__":
    build_fig2()
    build_fig4()
    build_figS1()
    print("Built print-width Fig_2, Fig_4, and Fig_S1 cleanly!")
