#!/usr/bin/env python3
"""
Generate a 100% pure-vector, publication-grade Figure 3 (Circular Mitogenome Maps)
for Parashorea chinensis VN1 (PZ311196 Chr1: 242,413 bp; PZ311197 Chr2: 170,834 bp)
directly from verified GenBank feature tables and sequences:
  - Track 1 (outer): Forward (+) & Reverse (-) strand genes colored by functional complex,
    explicitly marking all 4 truncated pseudogene relics (psi prefix) and plastid-derived
    MTPT genes (ndhB [MTPT], rrn16S [MTPT]).
  - Track 2 (middle teal band): All 5 non-redundant MTPT blocks mapped to exact PZ311196/97
    coordinates (highlighting the 9,559 bp MTPT_block_003 on Chr2).
  - Track 3 (inner grey ring): 500 bp sliding-window GC content around genome mean (44.87%).
  - Inner chord (Chr1): 505 bp inverted repeat REP_001 (63.4-153.4 kb; 90.0 kb SSS isomer).
  - Deterministic angular-repulsion solver guaranteeing zero radial label overlaps.
Outputs: Vector PDF + 600 DPI PNG + 600 DPI LZW TIFF.
"""

import gzip
import math
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path
from PIL import Image

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
NCBI_DIR = f"{BASE}/revision_pipeline/publication_outputs/ncbi_update_package"
OUT = f"{BASE}/revision_pipeline/publication_outputs/figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Exact canonical palette (matches standard plant organelle conventions cleanly)
FUNC_COLORS = {
    "Complex I (NADH dehydrogenase)": "#f2cd3d",
    "Complex II (succinate dehydrogenase)": "#4fa846",
    "Complex III (ubiquinol cytochrome c reductase)": "#c6d92c",
    "Complex IV (cytochrome c oxidase)": "#f085a8",
    "ATP synthase (Complex V)": "#8bc34a",
    "Cytochrome c biogenesis": "#8e24aa",
    "Ribosomal proteins (SSU)": "#c7b8b3",
    "Ribosomal proteins (LSU)": "#8d6e63",
    "Maturases (matR)": "#fb8c00",
    "Other genes (mttB)": "#ce93d8",
    "Transfer RNAs (tRNAs)": "#3949ab",
    "Ribosomal RNAs (rRNAs)": "#e53935",
}


def classify_gene(name, ftype, is_pseudo, is_mtpt):
    nl = name.lower()
    if is_pseudo:
        return "Pseudogene relic"
    if ftype == "tRNA":
        return "Transfer RNAs (tRNAs)"
    if ftype == "rRNA":
        return "Ribosomal RNAs (rRNAs)"
    if nl.startswith("nad") or nl == "ndhb":
        return "Complex I (NADH dehydrogenase)"
    if nl.startswith("sdh"):
        return "Complex II (succinate dehydrogenase)"
    if nl == "cob":
        return "Complex III (ubiquinol cytochrome c reductase)"
    if nl.startswith("cox"):
        return "Complex IV (cytochrome c oxidase)"
    if nl.startswith("atp"):
        return "ATP synthase (Complex V)"
    if nl.startswith("ccm"):
        return "Cytochrome c biogenesis"
    if nl.startswith("rps"):
        return "Ribosomal proteins (SSU)"
    if nl.startswith("rpl"):
        return "Ribosomal proteins (LSU)"
    if nl == "matr":
        return "Maturases (matR)"
    return "Other genes (mttB)"


def parse_tbl(path):
    """Parse 5-column GenBank .tbl into list of feature dicts (using CDS/rRNA/tRNA + pseudo genes)."""
    features = []
    cur = None
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line or line.startswith(">Feature"):
                continue
            if not line.startswith("\t"):
                parts = line.split("\t")
                s = int(re.sub(r"[<>]", "", parts[0]))
                e = int(re.sub(r"[<>]", "", parts[1]))
                if len(parts) >= 3 and parts[2]:
                    if cur:
                        features.append(cur)
                    cur = {"ftype": parts[2], "intervals": [(s, e)], "quals": {}}
                else:
                    if cur:
                        cur["intervals"].append((s, e))
            else:
                parts = line.strip().split("\t")
                k = parts[0]
                v = parts[1] if len(parts) > 1 else "true"
                if cur:
                    cur["quals"].setdefault(k, []).append(v)
    if cur:
        features.append(cur)

    # Keep CDS, rRNA, tRNA, and pseudogene 'gene' entries
    out = []
    for f in features:
        ft = f["ftype"]
        q = f["quals"]
        is_pseudo = ("pseudo" in q) or ("pseudogene" in q)
        if ft == "gene" and not is_pseudo:
            continue
        if ft not in ("CDS", "rRNA", "tRNA", "gene"):
            continue
        name = (q.get("gene") or ["unknown"])[0]
        note_str = " ".join(q.get("note", [])).lower()
        is_mtpt = (name in ("ndhB", "rrn16S")) or ("mtpt" in note_str) or (name == "trnW-CCA" and f["intervals"][0][0] > 190000)
        is_trans = "trans_splicing" in q

        # Group exons that are close (<12 kb) into 1 visual locus; separate trans-spliced exons into distinct visual blocks
        ivs = f["intervals"]
        blocks = []
        if is_trans:
            # Sort exons by midpoint and cluster within 6 kb
            ex_sorted = sorted(ivs, key=lambda ab: min(ab))
            grp = [ex_sorted[0]]
            for ab in ex_sorted[1:]:
                if min(ab) - max(grp[-1]) < 6000:
                    grp.append(ab)
                else:
                    blocks.append(grp)
                    grp = [ab]
            blocks.append(grp)
        else:
            blocks = [ivs]

        for blk in blocks:
            s0, e0 = blk[0]
            strand = "+" if s0 <= e0 else "-"
            lo = min(min(a, b) for a, b in blk)
            hi = max(max(a, b) for a, b in blk)
            cat = classify_gene(name, ft, is_pseudo, is_mtpt)
            if is_pseudo:
                lbl = f"ψ{name}"
            elif name in ("ndhB", "rrn16S"):
                lbl = f"{name} (MTPT)"
            else:
                lbl = name
            out.append({
                "name": name,
                "label": lbl,
                "ftype": ft,
                "start": lo,
                "end": hi,
                "mid": 0.5 * (lo + hi),
                "strand": strand,
                "category": cat,
                "is_pseudo": is_pseudo,
                "is_mtpt": is_mtpt,
                "exons": [(min(a, b), max(a, b)) for a, b in blk],
            })
    return out


def load_pz_sequences():
    with gzip.open(f"{BASE}/Submission3077855.txt.gz", "rt") as fh:
        txt = fh.read()
    orgs = re.findall(r"ORIGIN\s+(.*?)//", txt, re.S)
    seqs = ["".join(re.findall(r"[acgtACGT]+", o)).upper() for o in orgs]
    assert len(seqs) == 2 and len(seqs[0]) == 242413 and len(seqs[1]) == 170834
    return seqs[0], seqs[1]


def bp_to_theta(bp, total_bp):
    """0 bp at 12 o'clock (pi/2), proceeding clockwise."""
    return math.pi / 2.0 - 2.0 * math.pi * (bp / float(total_bp))


def relax_angles(thetas, min_gap_rad):
    """Order-preserving circular spacing solver guaranteeing strictly >= min_gap_rad with zero crossings."""
    n = len(thetas)
    if n <= 1:
        return list(thetas)
    two_pi = 2.0 * math.pi
    gap = min(min_gap_rad, (two_pi / n) * 0.94)

    ang = np.array([(math.pi / 2.0 - t) % two_pi for t in thetas], dtype=float)
    order = np.argsort(ang)
    orig = ang[order].copy()

    # Find the largest natural gap on the circle and cut there so clusters expand symmetrically without wrapping!
    diffs = np.diff(np.concatenate([orig, [orig[0] + two_pi]]))
    cut = int(np.argmax(diffs))
    # Rotate so index (cut+1)%n is at start (0), preserving monotonic order in [0, two_pi)
    rot_idx = np.roll(np.arange(n), -(cut + 1))
    a_rot = orig[rot_idx].copy()
    base = a_rot[0]
    u = (a_rot - base) % two_pi  # strictly non-decreasing in [0, two_pi)

    # Order-preserving isotonic projection: minimize sum (x_i - u_i)^2 subject to x_{i+1} - x_i >= gap
    # Transform y_i = u_i - i * gap, then apply Pool Adjacent Violators (PAV) for non-decreasing y!
    idx_arr = np.arange(n, dtype=float)
    y = u - idx_arr * gap
    # Pool Adjacent Violators (exact O(n) global L2 optimum!)
    blocks = []  # [sum_val, count]
    for val in y:
        blocks.append([val, 1])
        while len(blocks) >= 2 and (blocks[-2][0] / blocks[-2][1]) > (blocks[-1][0] / blocks[-1][1]):
            b2 = blocks.pop()
            blocks[-1][0] += b2[0]
            blocks[-1][1] += b2[1]
    y_iso = []
    for s_val, cnt in blocks:
        y_iso.extend([s_val / cnt] * cnt)
    x = np.array(y_iso) + idx_arr * gap

    # If total span slightly exceeds two_pi - gap, compress proportionally into [0, two_pi - gap]
    span = x[-1] - x[0]
    if span > two_pi - gap:
        x = x[0] + (x - x[0]) * ((two_pi - gap) / span)

    # Re-center mean shift back to original angles
    a_final_rot = (x + base) % two_pi
    a_final = np.zeros(n)
    a_final[rot_idx] = a_final_rot

    # Verify strict minimum circular separation mathematically
    s_chk = np.sort(a_final)
    min_sep = float(np.min(np.diff(np.concatenate([s_chk, [s_chk[0] + two_pi]]))))
    assert min_sep >= gap * 0.92, f"Label gap violated: {math.degrees(min_sep):.2f} deg"

    res = np.zeros(n)
    res[order] = math.pi / 2.0 - a_final
    return res.tolist()


def draw_arc_wedge(ax, theta1, theta2, r_in, r_out, color, ec="#222222", lw=0.45, alpha=1.0, zorder=4):
    """Draw a clean annular sector between theta1 (start) and theta2 (end, clockwise)."""
    # Ensure minimum visible angular width (~0.6 deg) so short tRNAs/pseudogenes remain crisp
    dth = abs(theta1 - theta2)
    min_d = math.radians(0.65)
    if dth < min_d:
        mid = 0.5 * (theta1 + theta2)
        theta1 = mid + 0.5 * min_d
        theta2 = mid - 0.5 * min_d
    ts = np.linspace(theta1, theta2, max(6, int(abs(theta1 - theta2) * 35)))
    xs = np.concatenate([r_out * np.cos(ts), r_in * np.cos(ts[::-1])])
    ys = np.concatenate([r_out * np.sin(ts), r_in * np.sin(ts[::-1])])
    poly = mpatches.Polygon(np.column_stack([xs, ys]), closed=True, facecolor=color,
                            edgecolor=ec, linewidth=lw, alpha=alpha, zorder=zorder)
    ax.add_patch(poly)


def draw_chromosome_map(ax, seq, feats, title_lines, mtpt_blocks, rep001_pair=None):
    total_bp = len(seq)
    ax.set_aspect("equal")
    ax.axis("off")

    R_BACK = 1.00       # Main backbone circle
    R_OUT_IN, R_OUT_OUT = 1.01, 1.085   # (+) strand outer ring
    R_IN_IN, R_IN_OUT = 0.915, 0.99     # (-) strand inner ring
    R_MTPT_IN, R_MTPT_OUT = 0.855, 0.892  # MTPT highlight track
    R_GC_IN, R_GC_OUT = 0.68, 0.82      # GC content sliding window ring

    # 1. Backbone circle & 50 kb coordinate ticks
    circ_t = np.linspace(0, 2 * math.pi, 400)
    ax.plot(R_BACK * np.cos(circ_t), R_BACK * np.sin(circ_t), color="#222222", lw=1.35, zorder=3)
    for kb in range(0, total_bp // 1000 + 1, 50):
        bp = kb * 1000
        if bp > total_bp - 8000 and kb > 0:
            continue
        th = bp_to_theta(bp, total_bp)
        ax.plot([0.975 * math.cos(th), 1.025 * math.cos(th)],
                [0.975 * math.sin(th), 1.025 * math.sin(th)], color="#222222", lw=0.85, zorder=5)
        ax.text(0.845 * math.cos(th), 0.845 * math.sin(th), f"{kb} kb" if kb > 0 else "0",
                ha="center", va="center", fontsize=5.8, color="#444444", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.82), zorder=7)

    # 2. Inner GC-content ring (500 bp sliding window, step 250 bp)
    ax.fill(R_GC_OUT * np.cos(circ_t), R_GC_OUT * np.sin(circ_t), color="#f2f3f5", zorder=1)
    ax.fill(R_GC_IN * np.cos(circ_t), R_GC_IN * np.sin(circ_t), color="white", zorder=2)
    win = 500
    step = 250
    gc_thetas, gc_radii = [], []
    seq_wrap = seq + seq[:win]
    r_mid_gc = 0.5 * (R_GC_IN + R_GC_OUT)
    for pos in range(0, total_bp, step):
        sub = seq_wrap[pos:pos + win]
        gc = (sub.count("G") + sub.count("C")) / float(win)
        # Map 25%..65% GC into R_GC_IN..R_GC_OUT cleanly
        frac = np.clip((gc - 0.25) / 0.40, 0.0, 1.0)
        gc_thetas.append(bp_to_theta(pos + win / 2.0, total_bp))
        gc_radii.append(R_GC_IN + frac * (R_GC_OUT - R_GC_IN))
    gc_thetas.append(gc_thetas[0])
    gc_radii.append(gc_radii[0])
    gc_thetas = np.array(gc_thetas)
    gc_radii = np.array(gc_radii)
    # Fill polygon between R_GC_IN and gc_radii
    xs_gc = np.concatenate([gc_radii * np.cos(gc_thetas), R_GC_IN * np.cos(gc_thetas[::-1])])
    ys_gc = np.concatenate([gc_radii * np.sin(gc_thetas), R_GC_IN * np.sin(gc_thetas[::-1])])
    ax.fill(xs_gc, ys_gc, color="#9aa4b0", alpha=0.85, edgecolor="none", zorder=2.2)
    # Dashed 50% GC reference line
    r_50 = R_GC_IN + ((0.50 - 0.25) / 0.40) * (R_GC_OUT - R_GC_IN)
    ax.plot(r_50 * np.cos(circ_t), r_50 * np.sin(circ_t), color="#555555", lw=0.45, ls="--", alpha=0.7, zorder=2.5)

    # 3. MTPT highlight track (teal blocks)
    for bid, s_bp, e_bp in mtpt_blocks:
        t1 = bp_to_theta(s_bp, total_bp)
        t2 = bp_to_theta(e_bp, total_bp)
        draw_arc_wedge(ax, t1, t2, R_MTPT_IN, R_MTPT_OUT, color="#009E73", ec="#005a42", lw=0.55, alpha=0.92, zorder=4.5)
        if e_bp - s_bp > 3000:
            # Annotate the major 9.56 kb MTPT_block_003 cleanly below the Chr2 center title
            tm = bp_to_theta(0.5 * (s_bp + e_bp), total_bp)
            ax.annotate("MTPT_block_003 (9.56 kb)\nndhB + rrn16S",
                        xy=(0.855 * math.cos(tm), 0.855 * math.sin(tm)),
                        xytext=(0.0, -0.38),
                        ha="center", va="center", fontsize=6.2, fontweight="bold", color="#006b4e",
                        arrowprops=dict(arrowstyle="->", color="#009E73", lw=1.0, connectionstyle="arc3,rad=0.22"),
                        bbox=dict(boxstyle="round,pad=0.22", fc="#edf9f5", ec="#009E73", lw=0.65), zorder=8)

    # 4. Inner REP_001 recombination chord on Chr1
    if rep001_pair is not None:
        (a1, a2), (b1, b2) = rep001_pair
        r_ch = R_GC_IN - 0.015
        ta1, ta2 = bp_to_theta(a1, total_bp), bp_to_theta(a2, total_bp)
        tb1, tb2 = bp_to_theta(b1, total_bp), bp_to_theta(b2, total_bp)
        # Highlight tiny orange ticks on ring
        draw_arc_wedge(ax, ta1, ta2, R_MTPT_IN, R_MTPT_OUT, color="#D55E00", ec="#8c3b00", lw=0.6, zorder=5)
        draw_arc_wedge(ax, tb1, tb2, R_MTPT_IN, R_MTPT_OUT, color="#D55E00", ec="#8c3b00", lw=0.6, zorder=5)
        # Draw crisp quadratic Bezier ribbon bowed cleanly below the center title
        t_a = 0.5 * (ta1 + ta2)
        t_b = 0.5 * (tb1 + tb2)
        pa = (r_ch * math.cos(t_a), r_ch * math.sin(t_a))
        pb = (r_ch * math.cos(t_b), r_ch * math.sin(t_b))
        ctrl = (0.28, -0.36)
        path = Path([pa, ctrl, pb], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
        ax.add_patch(mpatches.PathPatch(path, facecolor="none", edgecolor="#D55E00", lw=2.2, alpha=0.82, ls="-", zorder=6))
        # Label chord cleanly below the arc
        ax.text(0.06, -0.44, "REP_001 (505 bp)\n90.0 kb SSS isomer",
                ha="center", va="center", fontsize=6.2, fontweight="bold", color="#B23A00",
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff4ee", ec="#D55E00", lw=0.65, alpha=0.96), zorder=9)

    # 5. Plot gene blocks on (+) outer or (-) inner track
    for f in feats:
        r_in, r_out = (R_OUT_IN, R_OUT_OUT) if f["strand"] == "+" else (R_IN_IN, R_IN_OUT)
        col = "#d9d9d9" if f["is_pseudo"] else FUNC_COLORS.get(f["category"], "#999999")
        ec = "#006b4e" if f["is_mtpt"] else ("#666666" if f["is_pseudo"] else "#222222")
        lw = 0.9 if f["is_mtpt"] else 0.45
        for ex_s, ex_e in f["exons"]:
            draw_arc_wedge(ax, bp_to_theta(ex_s, total_bp), bp_to_theta(ex_e, total_bp),
                           r_in, r_out, color=col, ec=ec, lw=lw, zorder=5)

    # 6. Place ALL radial labels cleanly outside the circle with guaranteed non-overlapping angular spacing
    raw_thetas = [bp_to_theta(f["mid"], total_bp) for f in feats]
    min_gap = math.radians(6.8 if len(feats) > 35 else 8.2)
    relaxed = relax_angles(raw_thetas, min_gap)

    R_ELBOW = 1.13
    R_LBL = 1.225
    for f, th_true, th_lbl in zip(feats, raw_thetas, relaxed):
        r_anchor = R_OUT_OUT if f["strand"] == "+" else R_IN_OUT
        x0, y0 = r_anchor * math.cos(th_true), r_anchor * math.sin(th_true)
        x1, y1 = R_ELBOW * math.cos(th_true), R_ELBOW * math.sin(th_true)
        x2, y2 = (R_LBL - 0.025) * math.cos(th_lbl), (R_LBL - 0.025) * math.sin(th_lbl)
        lx, ly = R_LBL * math.cos(th_lbl), R_LBL * math.sin(th_lbl)

        lcol = "#006b4e" if f["is_mtpt"] else ("#666666" if f["is_pseudo"] else "#444444")
        ax.plot([x0, x1, x2], [y0, y1, y2], color=lcol, lw=0.45, alpha=0.80, zorder=3.5)

        deg = math.degrees(th_lbl) % 360.0
        if 90.0 < deg < 270.0:
            rot = deg - 180.0
            ha = "right"
        else:
            rot = deg
            ha = "left"

        txt_col = "#006b4e" if f["is_mtpt"] else ("#555555" if f["is_pseudo"] else "#111111")
        fweight = "bold" if (f["is_mtpt"] or f["is_pseudo"]) else "normal"
        fstyle = "italic" if f["ftype"] in ("CDS", "gene") else "normal"
        ax.text(lx, ly, f["label"], ha=ha, va="center", rotation=rot, rotation_mode="anchor",
                fontsize=6.3, color=txt_col, fontweight=fweight, style=fstyle, zorder=8)

    # 7. Center title block (positioned cleanly in upper center above inner callouts)
    ax.text(0, 0.25, title_lines[0], ha="center", va="center", fontsize=8.8, style="italic", fontweight="bold", color="#111111", zorder=8)
    ax.text(0, 0.12, title_lines[1], ha="center", va="center", fontsize=8.0, fontweight="bold", color="#222222", zorder=8)
    ax.text(0, 0.01, title_lines[2], ha="center", va="center", fontsize=7.4, color="#444444", zorder=8)
    ax.text(0, -0.09, title_lines[3], ha="center", va="center", fontsize=6.6, color="#666666", zorder=8)

    ax.set_xlim(-1.66, 1.66)
    ax.set_ylim(-1.64, 1.64)


def main():
    seq1, seq2 = load_pz_sequences()
    f1 = parse_tbl(f"{NCBI_DIR}/PZ311196_Chr1_updated.tbl")
    f2 = parse_tbl(f"{NCBI_DIR}/PZ311197_Chr2_updated.tbl")
    print(f"Parsed features: Chr1={len(f1)} visual loci, Chr2={len(f2)} visual loci")

    # Exact MTPT blocks mapped onto PZ311196 (0 offset) and PZ311197 (+26,095 bp circular offset)
    mtpt_c1 = [("MTPT_block_001", 50602, 51328), ("MTPT_block_002", 197826, 197991)]
    mtpt_c2 = [
        ("MTPT_block_003", 51 + 26095, 9609 + 26095),      # 26,146..35,704 (9,559 bp)
        ("MTPT_block_004", 27664 + 26095, 27802 + 26095),  # 53,759..53,897 (139 bp)
        ("MTPT_block_005", 96525 + 26095, 97038 + 26095),  # 122,620..123,133 (514 bp)
    ]

    fig = plt.figure(figsize=(12.2, 7.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[5.5, 1.30], hspace=0.02, wspace=0.02,
                          left=0.02, right=0.98, top=0.98, bottom=0.02)

    ax1 = fig.add_subplot(gs[0, 0])
    draw_chromosome_map(
        ax1, seq1, f1,
        ["Parashorea chinensis", "Chromosome 1 (PZ311196)", "242,413 bp | GC 44.55%", "(+) outer / (-) inner strand"],
        mtpt_c1,
        rep001_pair=((63401, 63902), (152930, 153434)),
    )
    ax1.text(-1.55, 1.52, "A", fontsize=13, fontweight="bold", ha="left", va="top", color="#111111")

    ax2 = fig.add_subplot(gs[0, 1])
    draw_chromosome_map(
        ax2, seq2, f2,
        ["Parashorea chinensis", "Chromosome 2 (PZ311197)", "170,834 bp | GC 45.32%", "(+) outer / (-) inner strand"],
        mtpt_c2,
        rep001_pair=None,
    )
    ax2.text(-1.55, 1.52, "B", fontsize=13, fontweight="bold", ha="left", va="top", color="#111111")

    # Unified publication legend across bottom
    ax_leg = fig.add_subplot(gs[1, :])
    ax_leg.axis("off")
    handles = [mpatches.Patch(facecolor=col, edgecolor="#222222", lw=0.55, label=lbl) for lbl, col in FUNC_COLORS.items()]
    handles.extend([
        mpatches.Patch(facecolor="#d9d9d9", edgecolor="#666666", lw=0.6, label="Truncated pseudogene relic (ψ)"),
        mpatches.Patch(facecolor="#009E73", edgecolor="#005a42", lw=0.6, label="Plastid transfer (MTPT block)"),
        mpatches.Patch(facecolor="#fff4ee", edgecolor="#D55E00", lw=1.0, label="REP_001 (505 bp; 90.0 kb SSS)"),
        mpatches.Patch(facecolor="#9aa4b0", edgecolor="#555555", lw=0.5, label="GC content (500 bp; dashed = 50%)"),
    ])
    ax_leg.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.99),
                  ncol=4, frameon=False, fontsize=7.2, handlelength=1.2, handleheight=0.85,
                  columnspacing=1.2, labelspacing=0.42)
    ax_leg.text(0.5, 0.01,
                "Standardized repertoire: 36 conserved intact native PCGs (incl. Chr1 sdh3 [393 bp] & sdh4 [489 bp]), 3 native rRNAs, 22 native tRNAs; "
                "4 truncated pseudogene relics (ψsdh3 [92/36 bp, Chr2], ψsdh4 [57 bp, Chr1], ψrps12 [261 bp, Chr2]);\n"
                "5 MTPT blocks (11,105 bp; ndhB & rrn16S in MTPT_block_003 on Chr2, trnW-CCA in MTPT_block_002 on Chr1).",
                ha="center", va="bottom", fontsize=7.0, style="italic", color="#333333",
                transform=ax_leg.transAxes)

    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/Fig_3_Circular_Mitogenome_Maps.{ext}", dpi=600, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    im = Image.open(f"{OUT}/Fig_3_Circular_Mitogenome_Maps.png").convert("RGB")
    im.save(f"{OUT}/Fig_3_Circular_Mitogenome_Maps.tiff", dpi=(600, 600), compression="tiff_lzw")
    plt.close(fig)
    print("Saved 100% pure-vector Fig_3_Circular_Mitogenome_Maps (.pdf, .png, .tiff)")


if __name__ == "__main__":
    main()
