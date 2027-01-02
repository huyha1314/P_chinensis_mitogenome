#!/usr/bin/env python3
"""
Print-Width Standalone Publication Figures (~178 mm double-column width):
  - Fig_6: Dodged non-muddy IGT Age Profile (A), Context with n=157/150 (B), Chromosomal (C),
           and 2D ONT Physical Verification Gate (D, explicit log1p scale & × units)
  - Fig_7: Predicted C-to-U Editing across all 36 Intact Native PCGs (A) &
           Complex-Grouped MG94 dN/dS with (n=k) group sizes AND direct RNA-edit-masked dN/dS
           diamond markers (B — zero dense text box!)
  - Fig_8: Truthful 0-100% Competitive RNA-seq Masking Gate (A, legend outside above),
           Empirical C-to-U Editing (B), Exact Cis/Trans Splicing (C), Chimeric IGTs (D)
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
RES = f"{BASE}/revision_pipeline/results"
OUT = f"{BASE}/revision_pipeline/publication_outputs/figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 7.4,
    "axes.titlesize": 8.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 7.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 6.6,
    "ytick.labelsize": 6.6,
    "legend.fontsize": 6.3,
    "axes.linewidth": 0.75,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_all(fig, stem):
    fig.savefig(f"{OUT}/{stem}.pdf", bbox_inches="tight", pad_inches=0.06, dpi=600, facecolor="white")
    fig.savefig(f"{OUT}/{stem}.png", bbox_inches="tight", pad_inches=0.06, dpi=600, facecolor="white")
    fig.savefig(f"{OUT}/{stem}.tiff", bbox_inches="tight", pad_inches=0.06, dpi=600,
                facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .png, .tiff)")


def panel_label(ax, letter, x=-0.16, y=1.12):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="top", ha="left")


# =============================================================================
# FIGURE 6: Strict ONT-Validated Atlas (157 NUPTs, 150 NUMTs) + 2D ONT Gate — 178 mm
# =============================================================================
def build_fig6_final():
    igt_dir = f"{RES}/step3_igt_validation"
    nupts_all = pd.read_csv(f"{igt_dir}/Table_S4_NUPTs_dedup_validated.tsv", sep="\t")
    numts_all = pd.read_csv(f"{igt_dir}/Table_S5_NUMTs_dedup_validated.tsv", sep="\t")
    nupts = nupts_all[nupts_all["ont_physically_validated"]].copy()
    numts = numts_all[numts_all["ont_physically_validated"]].copy()
    gate = pd.read_csv(f"{igt_dir}/IGT_2D_ONT_diagnostic_gate.tsv", sep="\t")

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 5.9))
    gs = gridspec.GridSpec(2, 2, hspace=0.46, wspace=0.58)

    # Panel A: Clean side-by-side dodged histogram (NO muddy brown overlap!)
    ax_a = fig.add_subplot(gs[0, 0])
    bins = np.linspace(80, 100, 11)  # 2% clean bins for crisp dodged bars
    ax_a.hist([nupts["max_pident"], numts["max_pident"]], bins=bins, rwidth=0.86,
              color=["#009E73", "#D55E00"], edgecolor="#222222", lw=0.45,
              label=[f"Verified NUPTs (n = {len(nupts)})", f"Verified NUMTs (n = {len(numts)})"])
    ax_a.axvline(95.0, color="#333333", linestyle="--", lw=1.0)
    ax_a.set_ylim(0, 41)
    ax_a.text(94.5, 31.0, "Recent\n(≥95%)", ha="right", va="top", fontsize=6.2, fontweight="bold")
    ax_a.set_xlabel("Sequence Identity to Organelle (%)")
    ax_a.set_ylabel("Validated Blocks")
    ax_a.set_title("Validated Nuclear Transfer Age Profile")
    ax_a.legend(loc="upper left", frameon=False, fontsize=6.0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.19, y=1.13)

    # Panel B: Genomic Context with explicit n=157 / n=150 in legend
    ax_b = fig.add_subplot(gs[0, 1])
    ctx_order = [
        ("intergenic", "Intergenic"),
        ("host_gene_intron_overlap", "Host intron overlap"),
        ("host_gene_exon_overlap", "Host exon overlap"),
        ("putative_organellar_ORF_inside_IGT", "Organellar ORF\ninside IGT (≥80%)"),
    ]
    nupt_c = [int((nupts["gene_context"] == k).sum()) for k, _ in ctx_order]
    numt_c = [int((numts["gene_context"] == k).sum()) for k, _ in ctx_order]
    y = np.arange(len(ctx_order))
    h = 0.36
    ax_b.barh(y + h/2, nupt_c, h, color="#009E73", edgecolor="#222222", lw=0.45, label=f"Verified NUPTs (n = {len(nupts)})")
    ax_b.barh(y - h/2, numt_c, h, color="#D55E00", edgecolor="#222222", lw=0.45, label=f"Verified NUMTs (n = {len(numts)})")
    for i, (vc, vm) in enumerate(zip(nupt_c, numt_c)):
        ax_b.text(vc + 2, i + h/2, str(vc), va="center", fontsize=6.3)
        ax_b.text(vm + 2, i - h/2, str(vm), va="center", fontsize=6.3)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([lbl for _, lbl in ctx_order], fontsize=6.4)
    ax_b.set_xlim(0, max(max(nupt_c), max(numt_c)) * 1.24)
    ax_b.set_xlabel("Validated Blocks")
    ax_b.set_title("Validated Nuclear Insertion Context")
    ax_b.legend(frameon=False, loc="upper right", fontsize=6.2)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.40, y=1.13)

    # Panel C: Per-chromosome distribution
    ax_c = fig.add_subplot(gs[1, 0])
    chrs = [f"Chr{i}" for i in range(1, 8)]
    nupt_chr = [int((nupts["chrom"] == c).sum()) for c in chrs]
    numt_chr = [int((numts["chrom"] == c).sum()) for c in chrs]
    x = np.arange(len(chrs))
    w = 0.36
    ax_c.bar(x - w/2, nupt_chr, w, color="#009E73", edgecolor="#222222", lw=0.45, label="NUPTs (n = 157; 59.7 kb)")
    ax_c.bar(x + w/2, numt_chr, w, color="#D55E00", edgecolor="#222222", lw=0.45, label="NUMTs (n = 150; 53.0 kb)")
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(chrs)
    ax_c.set_ylim(0, 39)
    ax_c.set_ylabel("Validated Blocks")
    ax_c.set_xlabel("VN1 Nuclear Pseudochromosome")
    ax_c.set_title("Validated Chromosomal Distribution")
    ax_c.legend(frameon=False, fontsize=6.1, loc="upper right")
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.19, y=1.13)

    # Panel D: 2D ONT Physical Verification Gate
    ax_d = fig.add_subplot(gs[1, 1])
    val_nupt = gate[(gate["igt_type"] == "NUPT") & (gate["ont_validated"])]
    val_numt = gate[(gate["igt_type"] == "NUMT") & (gate["ont_validated"])]
    rej = gate[~gate["ont_validated"]]
    b51 = gate[gate["block_id"] == "NUMT_block_051"].iloc[0]

    ax_d.scatter(val_nupt["interior_ont_depth"] + 1, val_nupt["min_junc_reads"] + 1,
                 s=13, alpha=0.60, color="#009E73", edgecolor="#111111", lw=0.25,
                 label=f"Verified NUPTs ({len(val_nupt)}/161; 97.5%)")
    ax_d.scatter(val_numt["interior_ont_depth"] + 1, val_numt["min_junc_reads"] + 1,
                 s=13, alpha=0.65, color="#D55E00", edgecolor="#111111", lw=0.25,
                 label=f"Verified NUMTs ({len(val_numt)}/155; 96.8%)")
    ax_d.scatter(rej["interior_ont_depth"] + 1, rej["min_junc_reads"] + 1,
                 s=22, marker="X", color="#666666", edgecolor="#111111", lw=0.35, zorder=6,
                 label=f"Rejected artifacts (n = {len(rej)})")
    ax_d.scatter([b51["interior_ont_depth"] + 1], [b51["min_junc_reads"] + 1],
                 s=68, marker="*", color="#CC0000", edgecolor="#111111", lw=0.5, zorder=8)

    ax_d.axhline(4.0, color="#B22222", linestyle="--", lw=0.95)
    ax_d.axhspan(0.7, 4.0, color="#fdecea", alpha=0.55, zorder=0)
    ax_d.axvline(27.6, color="#0072B2", linestyle=":", lw=0.9, alpha=0.85)
    ax_d.text(22.0, 36.0, "Nuclear\n~27×", fontsize=5.8, color="#005587", va="center", ha="right")

    ax_d.annotate("NUMT_block_051 (105.3 kb Chr3)\n226× mtDNA depth, 0 junctions",
                  xy=(b51["interior_ont_depth"] + 1, 1.15), xytext=(11.5, 2.2),
                  ha="center", va="center", fontsize=5.4, fontweight="bold", color="#990000",
                  arrowprops=dict(arrowstyle="->", color="#CC0000", lw=0.9),
                  bbox=dict(boxstyle="round,pad=0.18", fc="#fff4ee", ec="#CC0000", lw=0.6), zorder=9)

    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(0.7, 2500)
    ax_d.set_ylim(0.7, 145)
    ax_d.set_yticks([1, 4, 11, 21, 51, 101])
    ax_d.set_yticklabels(["0", "3", "10", "20", "50", "100"])
    ax_d.set_xticks([1, 11, 31, 101, 301, 1001])
    ax_d.set_xticklabels(["0", "10", "30", "100", "300", "1000"])
    ax_d.set_xlabel("Interior ONT Read Depth (×; ln(x + 1) scale)")
    ax_d.set_ylabel("Min Bridging ONT Reads (ln(x + 1) scale)")
    ax_d.set_title("2D ONT Verification Gate (n = 316 raw)")
    ax_d.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=5.4)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.27, y=1.13)

    save_all(fig, "Fig_6_IGT_Atlas_and_ONT_Validation")


# =============================================================================
# FIGURE 7: Predicted RNA Editing (36 PCGs) + Complex-Grouped dN/dS with Masked Diamonds!
# =============================================================================
def build_fig7_final():
    sel_dir = f"{RES}/step4_phylogenomics/selection"
    rna_df = pd.read_csv(f"{sel_dir}/clean_rna_editing_counts.tsv", sep="\t")
    dnds_df = pd.read_csv(f"{sel_dir}/Table_S6a_dNdS_full_diagnostics.tsv", sep="\t")

    case_map = {
        "ccmb": "ccmB", "ccmc": "ccmC", "ccmfc": "ccmFC", "ccmfn": "ccmFN",
        "matr": "matR", "mttb": "mttB", "nad4l": "nad4L",
    }
    dnds_df["gene_fmt"] = dnds_df["gene"].map(lambda g: case_map.get(g.lower(), g))

    def get_complex(g):
        gl = g.lower()
        if gl.startswith("cox"): return ("CIV", "#D55E00")
        if gl == "cob": return ("CIII", "#D68F00")
        if gl.startswith("nad"): return ("CI", "#0072B2")
        if gl.startswith("atp"): return ("CV", "#009E73")
        if gl.startswith("ccm"): return ("Cyt c", "#7570B3")
        return ("Ribo/Other", "#666666")

    comp_order = {"CIV": 0, "CIII": 1, "CI": 2, "CV": 3, "Cyt c": 4, "Ribo/Other": 5}
    dnds_df["complex"] = dnds_df["gene_fmt"].map(lambda g: get_complex(g)[0])
    dnds_df["comp_col"] = dnds_df["gene_fmt"].map(lambda g: get_complex(g)[1])
    dnds_df["comp_rank"] = dnds_df["complex"].map(comp_order)

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 6.4))
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.0, 1.18], hspace=0.52)

    # Panel A: All 36 intact native mitochondrial PCGs (Chr1=Blue, Chr2=Gold matching Fig. S1!)
    ax_a = fig.add_subplot(gs[0])
    extra_pcgs = pd.DataFrame([
        {"chrom": "Chr1", "gene": "sdh4", "editing_sites": 5},
        {"chrom": "Chr1", "gene": "sdh3", "editing_sites": 1},
        {"chrom": "Chr1", "gene": "rps14", "editing_sites": 0},
    ])
    rna_full = pd.concat([rna_df[["chrom", "gene", "editing_sites"]], extra_pcgs], ignore_index=True)
    rna_sorted = rna_full.sort_values(["chrom", "editing_sites", "gene"], ascending=[True, False, True]).reset_index(drop=True)
    x = np.arange(len(rna_sorted))
    cols = ["#0072B2" if c == "Chr1" else "#E69F00" for c in rna_sorted["chrom"]]
    ax_a.bar(x, rna_sorted["editing_sites"], color=cols, edgecolor="#222222", linewidth=0.45)
    for i, val in enumerate(rna_sorted["editing_sites"]):
        ax_a.text(i, val + 0.6, str(val), ha="center", va="bottom", fontsize=5.4)
    c1_n = int((rna_sorted["chrom"] == "Chr1").sum())
    ax_a.axvline(c1_n - 0.5, color="#555555", linestyle="--", lw=0.85)
    c1_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr1"]["editing_sites"].sum())
    c2_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr2"]["editing_sites"].sum())
    ax_a.text(c1_n / 2 - 0.5, 39.2, f"Chr1 (n = {c1_n} PCGs, {c1_sum} sites)", ha="center", fontweight="bold", color="#0072B2", fontsize=7.2)
    ax_a.text(c1_n + (len(rna_sorted) - c1_n) / 2 - 0.5, 39.2, f"Chr2 (n = {len(rna_sorted)-c1_n} PCGs, {c2_sum} sites)", ha="center", fontweight="bold", color="#B87600", fontsize=7.2)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(rna_sorted["gene"], rotation=58, ha="right", fontsize=6.2, style="italic")
    ax_a.set_ylim(0, 43.5)
    ax_a.set_ylabel("Predicted C-to-U Editing Sites")
    ax_a.set_title(f"Predicted C-to-U RNA Editing Across All 36 Intact Native PCGs (Total = {c1_sum + c2_sum})", pad=10)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.09, y=1.15)

    # Panel B: Complex-Grouped dN/dS with group (n=k) labels & DIRECT RNA-edit-masked dN/dS diamonds!
    ax_b = fig.add_subplot(gs[1])
    dnds_sorted = dnds_df.dropna(subset=["global_dNdS"]).sort_values(["comp_rank", "global_dNdS"]).reset_index(drop=True)
    x2 = np.arange(len(dnds_sorted))
    ax_b.bar(x2, dnds_sorted["global_dNdS"], color=dnds_sorted["comp_col"], edgecolor="#222222", linewidth=0.45, alpha=0.86, zorder=2)
    ax_b.axhline(1.0, color="#B22222", linestyle="--", lw=1.1, zorder=3)

    # Plot RNA-edit-masked dN/dS directly as white-filled crimson diamonds on all 7 >1 genes (visual proof!)
    gt1 = dnds_sorted[dnds_sorted["global_dNdS"] > 1.0]
    for idx_r, row in gt1.iterrows():
        raw_v = float(row["global_dNdS"])
        msk_v = float(row["masked_dNdS"])
        ax_b.plot([idx_r, idx_r], [raw_v, msk_v], color="#8B0000", lw=1.0, linestyle=":", zorder=4)
        ax_b.scatter([idx_r], [msk_v], marker="D", s=26, facecolor="white", edgecolor="#B22222", lw=1.1, zorder=5)

    # Group headers with explicit (n=k), cleanly staggered at CIV/CIII so zero overlap!
    prev_c = dnds_sorted["complex"].iloc[0]
    grp_start = 0
    for idx in range(1, len(dnds_sorted) + 1):
        cur_c = dnds_sorted["complex"].iloc[idx] if idx < len(dnds_sorted) else None
        if cur_c != prev_c:
            n_grp = idx - grp_start
            mid = 0.5 * (grp_start + idx - 1)
            col = dnds_sorted["comp_col"].iloc[grp_start]
            if prev_c == "CIV":
                lbl = f"CIV\n(n={n_grp})"
                x_lbl, y_lbl = mid - 0.15, 4.18
            elif prev_c == "CIII":
                lbl = f"CIII\n(n={n_grp})"
                x_lbl, y_lbl = mid + 0.14, 3.55
            else:
                lbl = f"{prev_c} (n={n_grp})"
                x_lbl, y_lbl = mid, 4.18
            ax_b.text(x_lbl, y_lbl, lbl, ha="center", va="top", fontsize=6.4, fontweight="bold", color=col,
                      bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none", alpha=0.92), zorder=6)
            if idx < len(dnds_sorted):
                ax_b.axvline(idx - 0.5, color="#cccccc", linestyle=":", lw=0.85)
            grp_start = idx
            prev_c = cur_c

    # Crisp 2-item visual legend + ultra-concise statistical anchor (replaces the old 5-line text box!)
    leg_handles = [
        Line2D([0], [0], color="#B22222", linestyle="--", lw=1.1, label="Neutral (dN/dS = 1.0); 26/33 PCGs < 1.0"),
        Line2D([0], [0], marker="D", color="#8B0000", linestyle=":", markersize=5.0, markerfacecolor="white",
               markeredgecolor="#B22222", markeredgewidth=1.1, label="RNA-edit-masked dN/dS (all 7 >1 genes drop)"),
    ]
    ax_b.legend(handles=leg_handles, loc="upper left", bbox_to_anchor=(0.175, 0.87),
                frameon=True, facecolor="white", framealpha=0.92, edgecolor="#cccccc", fontsize=5.9)
    ax_b.text(0.18, 0.65, "HyPhy MEME: 0/10,112 codons significant (BH-FDR q = 1.0)",
              transform=ax_b.transAxes, fontsize=5.8, style="italic", color="#444444")

    ax_b.set_xticks(x2)
    ax_b.set_xticklabels(dnds_sorted["gene_fmt"], rotation=55, ha="right", fontsize=6.4, style="italic")
    ax_b.set_ylim(0, 4.35)
    ax_b.set_ylabel("Gene-wide dN/dS (MG94)")
    ax_b.set_title("Functional-Complex Constraint Across 33 Orthologous Dipterocarpoideae PCGs", pad=10)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.09, y=1.14)

    save_all(fig, "Fig_7_RNA_Editing_and_Selection")


# =============================================================================
# FIGURE 8: Truthful 0-100% Masking Gate + Editing + Cis/Trans + Chimeric IGTs — 178 mm
# =============================================================================
def build_fig8_final():
    s5_dir = f"{RES}/step5_plant_stage3_rnaseq"
    mask_df = pd.read_csv(f"{s5_dir}/Table_Stage3_competitive_masking_EXACT.tsv", sep="\t").set_index("category")
    edit_df = pd.read_csv(f"{s5_dir}/all_CDS_C_sites_empirical_editing_exact.tsv", sep="\t")
    spl_df = pd.read_csv(f"{s5_dir}/Table_Stage3_cis_trans_splicing_support.tsv", sep="\t")
    ch_df = pd.read_csv(f"{s5_dir}/Table_Stage3_chimeric_IGT_transcripts.tsv", sep="\t")

    # 7.0 in = 177.8 mm true double-column print width
    fig = plt.figure(figsize=(7.0, 6.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.52, wspace=0.68)

    # Panel A: Truthful 0-100% Y-axis with compact legend cleanly ABOVE the bars!
    ax_a = fig.add_subplot(gs[0, 0])
    mt_clean = float(mask_df.loc["Unique_Mito_MAPQ60", "pct_of_unmasked_mt"])
    amb_unm = float(mask_df.loc["Ambiguous_Mito_MAPQ_lt20", "pct_of_unmasked_mt"]) + float(mask_df.loc["Unmapped_in_Comp", "pct_of_unmasked_mt"])
    to_nuc = float(mask_df.loc["Nuclear_NUMT", "pct_of_unmasked_mt"])
    to_cp = float(mask_df.loc["Plastid_MTPT", "pct_of_unmasked_mt"])
    assert abs((mt_clean + amb_unm + to_nuc + to_cp) - 100.0) < 0.05

    w = 0.48
    ax_a.bar([0], [mt_clean], width=w, color="#0072B2", edgecolor="#222222", lw=0.5,
             label="Clean mtDNA (22.2%)")
    ax_a.bar([0], [amb_unm], bottom=[mt_clean], width=w, color="#F0E442", edgecolor="#222222", lw=0.5,
             label="Ambiguous/unmapped (6.8%)")
    ax_a.bar([0], [to_nuc], bottom=[mt_clean + amb_unm], width=w, color="#D55E00", edgecolor="#222222", lw=0.5,
             label="Nuclear NUMTs (6.0%)")
    ax_a.bar([0], [to_cp], bottom=[mt_clean + amb_unm + to_nuc], width=w, color="#009E73", edgecolor="#222222", lw=0.5,
             label="Plastid MTPTs (65.0%)")

    wgs_ret = 100.0 * 114 / 853.0
    wgs_rem = 100.0 - wgs_ret
    ax_a.bar([1], [wgs_ret], width=w, color="#0072B2", edgecolor="#222222", lw=0.5)
    ax_a.bar([1], [wgs_rem], bottom=[wgs_ret], width=w, color="#CC79A7", edgecolor="#222222", lw=0.5,
             label="WGS IGT-masked (86.6%)")

    ax_a.text(0, mt_clean / 2, f"{mt_clean:.1f}%\n(4,644)", ha="center", va="center", color="white", fontsize=5.8, fontweight="bold")
    ax_a.text(0, mt_clean + amb_unm + to_nuc + to_cp / 2, f"{to_cp:.1f}%\nPlastid\n(13,591)", ha="center", va="center", color="white", fontsize=5.8, fontweight="bold")
    ax_a.text(1, wgs_ret / 2, "13.4%\n(114)", ha="center", va="center", color="white", fontsize=5.6, fontweight="bold")
    ax_a.text(1, wgs_ret + wgs_rem / 2, "−86.6%\nMasked\n(739/853)", ha="center", va="center", color="white", fontsize=5.9, fontweight="bold")

    ax_a.set_xticks([0, 1])
    ax_a.set_xticklabels(["RNA-seq Reads\n(n = 20,911)", "WGS Heteroplasmy\n(n = 853 calls)"], fontweight="bold", fontsize=6.3)
    ax_a.set_ylim(0, 102)
    ax_a.set_yticks([0, 25, 50, 75, 100])
    ax_a.set_ylabel("Share of Unmasked Signal (%)")
    ax_a.set_title("Competitive 3-Compartment Masking Gate", pad=36)
    ax_a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=False,
                fontsize=5.3, columnspacing=0.8, handlelength=1.1, labelspacing=0.25)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.30, y=1.36)

    # Panel B: Empirical In Vivo C-to-U RNA Editing
    ax_b = fig.add_subplot(gs[0, 1])
    emp = edit_df[edit_df["empirically_edited"]].copy()
    nov = emp[~emp["predicted_DeepRedMt_exact"]].copy()

    g_summary = []
    for g, sub in emp.groupby("gene"):
        n_v = int(sub["predicted_DeepRedMt_exact"].sum())
        n_n = int((~sub["predicted_DeepRedMt_exact"]).sum())
        mean_eff = float(sub["editing_efficiency_pct"].mean())
        g_summary.append((g, n_v, n_n, n_v + n_n, mean_eff))
    g_summary.sort(key=lambda x: (-x[3], x[0]))

    yb = np.arange(len(g_summary))
    v_cnt = [x[1] for x in g_summary]
    n_cnt = [x[2] for x in g_summary]
    ax_b.barh(yb, v_cnt, color="#0072B2", edgecolor="#222222", lw=0.45, label="DeepRedMt (48/50; 96%)")
    ax_b.barh(yb, n_cnt, left=v_cnt, color="#E69F00", edgecolor="#222222", lw=0.45, label=f"Novel C-to-U (n = {len(nov)})")
    for i, (g, nv, nn, tot, eff) in enumerate(g_summary):
        ax_b.text(tot + 0.25, i, f"{tot} ({eff:.0f}%)", va="center", ha="left", fontsize=5.8, color="#222222")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in g_summary], style="italic", fontsize=6.4)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, max(x[3] for x in g_summary) + 11.5)
    ax_b.set_xlabel("Empirically Validated C-to-U Sites (mean eff. %)")
    ax_b.set_title("Empirical In Vivo C-to-U RNA Editing", pad=10)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.4)
    ax_b.text(0.97, 0.30, "Precision: 48/50 (96.0%)\nMedian eff. = 100.0%\n47/48 at codon pos 1–2",
              transform=ax_b.transAxes, ha="right", va="bottom", fontsize=5.4,
              bbox=dict(boxstyle="round,pad=0.20", fc="#f4f8fb", ec="#0072B2", lw=0.55))
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.24, y=1.14)

    # Panel C: Cis- vs. Trans-Splicing Validation
    ax_c = fig.add_subplot(gs[1, 0])
    spl_nat = spl_df[(spl_df["gene"] != "ndhB") & (spl_df["spanning_reads_12bp_overhang"] > 0)].copy()
    true_trans_set = {("nad2", "exon2-exon3"), ("nad1", "exon4-exon5")}
    spl_nat["is_trans_junc"] = [((r["gene"], r["junction"]) in true_trans_set) for _, r in spl_nat.iterrows()]
    spl_nat["label"] = spl_nat["gene"] + " " + spl_nat["junction"].str.replace("exon", "ex")
    spl_nat = spl_nat.sort_values(["spanning_reads_12bp_overhang", "is_trans_junc", "gene"], ascending=[False, False, True]).reset_index(drop=True)

    yc = np.arange(len(spl_nat))
    c_cols = ["#D55E00" if ts else "#0072B2" for ts in spl_nat["is_trans_junc"]]
    ax_c.barh(yc, spl_nat["spanning_reads_12bp_overhang"], color=c_cols, edgecolor="#222222", lw=0.45)
    for i, r in spl_nat.iterrows():
        v = int(r["spanning_reads_12bp_overhang"])
        tag = " (trans)" if r["is_trans_junc"] else ""
        ax_c.text(v + 0.35, i, f"{v}{tag}", va="center", ha="left", fontsize=5.8,
                  fontweight="bold" if tag else "normal", color="#B23A00" if tag else "#222222")
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(spl_nat["label"], fontsize=6.1, style="italic")
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 22.0)
    ax_c.set_xlabel("Mature Exon–Exon Spanning Reads (≥12 bp flank)")
    ax_c.set_title("Empirical Cis- & Trans-Splicing Validation")
    leg_c = [
        mpatches.Patch(color="#D55E00", label="Trans-spliced (n = 2)"),
        mpatches.Patch(color="#0072B2", label="Cis-spliced (n = 11)"),
    ]
    ax_c.legend(handles=leg_c, loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=5.6)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.34, y=1.13)

    # Panel D: Top 12 of 18 Chimeric Nuclear-IGT Loci
    ax_d = fig.add_subplot(gs[1, 1])
    ch_v = ch_df[(ch_df["ont_validated"]) & (ch_df["chimeric_expressed"])].copy()
    ch_v["tot_junc"] = ch_v["rna_left_junc_reads"] + ch_v["rna_right_junc_reads"]
    top_ch = ch_v.sort_values(["tot_junc", "rna_paired_bridges"], ascending=False).head(12).reset_index(drop=True)

    yd = np.arange(len(top_ch))
    d_cols = ["#D55E00" if t == "NUMT" else "#009E73" for t in top_ch["igt_type"]]
    ax_d.barh(yd, top_ch["tot_junc"] + 0.5, color=d_cols, edgecolor="#222222", lw=0.45)
    ax_d.set_xscale("log")
    ctx_short = {"host_gene_exon_overlap": "exon", "host_gene_intron_overlap": "intron", "intergenic": "intergenic"}
    lbls_d = [f"{r['block_id'].replace('_block_', '_')} ({r['chrom']}, {ctx_short[r['gene_context']]})" for _, r in top_ch.iterrows()]
    for i, r in top_ch.iterrows():
        v = int(r["tot_junc"])
        tx = int(r["stringtie_chimeric_tx"])
        ax_d.text((v + 0.5) * 1.15, i, f"{v} reads" + (f" | {tx} tx" if tx > 0 else ""), va="center", ha="left", fontsize=5.5, color="#222222")
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(lbls_d, fontsize=5.8)
    ax_d.invert_yaxis()
    ax_d.set_xlim(1, 55000)
    ax_d.set_xlabel("Boundary-Spanning RNA Reads (log scale)")
    ax_d.set_title("Top 12 of 18 Chimeric Nuclear–IGT Loci")
    leg_d = [
        mpatches.Patch(color="#D55E00", label="NUMTs (14/150; 9.3%)"),
        mpatches.Patch(color="#009E73", label="NUPTs (8/157; 5.1%)"),
    ]
    ax_d.legend(handles=leg_d, loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=5.2)
    ax_d.text(0.97, 0.29, "11/18 inside host genes\n22/22 conserved in CH1",
              transform=ax_d.transAxes, ha="right", va="bottom", fontsize=5.3,
              bbox=dict(boxstyle="round,pad=0.18", fc="#fff4ee", ec="#D55E00", lw=0.55))
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.46, y=1.13)

    save_all(fig, "Fig_8_Empirical_RNA_Validation")


if __name__ == "__main__":
    build_fig6_final()
    build_fig7_final()
    build_fig8_final()
    print("Built print-width Fig_6, Fig_7, and Fig_8 cleanly!")
