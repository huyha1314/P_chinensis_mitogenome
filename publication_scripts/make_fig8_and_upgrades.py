#!/usr/bin/env python3
"""
Final Reviewer-Polished Figures:
  - Fig_6: Strict ONT-Validated IGT Atlas (157 NUPTs, 150 NUMTs) + Zero-Overlap 2D ONT Gate (log1p scale)
  - Fig_7: Predicted C-to-U Editing + Complex-Grouped dN/dS (clean CIV/CIII spacing & top padding)
  - Fig_8: Exact 20,911 (100.0%) Competitive RNA-seq Masking Gate, Empirical C-to-U Editing,
           Mechanism-Exact Cis- vs. Trans-Splicing (2 trans, 11 cis), & Top 12 of 18 Chimeric IGT Loci
  - Fig_3: Padded left margin + OGDRAW 'ubichinol' -> 'ubiquinol' clean patch
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
RES = f"{BASE}/revision_pipeline/results"
OUT = f"{BASE}/revision_pipeline/publication_outputs/figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.0,
    "axes.titlesize": 9.1,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.2,
    "axes.labelweight": "bold",
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "legend.fontsize": 7.1,
    "axes.linewidth": 0.85,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def save_all(fig, stem):
    fig.savefig(f"{OUT}/{stem}.pdf", bbox_inches="tight", pad_inches=0.18, dpi=600)
    fig.savefig(f"{OUT}/{stem}.png", bbox_inches="tight", pad_inches=0.18, dpi=600)
    fig.savefig(f"{OUT}/{stem}.tiff", bbox_inches="tight", pad_inches=0.18, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .png, .tiff)")


def panel_label(ax, letter, x=-0.16, y=1.10):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=11.5, fontweight="bold", va="top", ha="left")


# =============================================================================
# FIGURE 6: Strict ONT-Validated Atlas (157 NUPTs, 150 NUMTs) + 2D ONT Gate
# =============================================================================
def build_fig6_final():
    igt_dir = f"{RES}/step3_igt_validation"
    nupts_all = pd.read_csv(f"{igt_dir}/Table_S4_NUPTs_dedup_validated.tsv", sep="\t")
    numts_all = pd.read_csv(f"{igt_dir}/Table_S5_NUMTs_dedup_validated.tsv", sep="\t")
    # Strictly filter Panels A, B, C to ONT-physically-validated blocks (157 NUPTs, 150 NUMTs)!
    nupts = nupts_all[nupts_all["ont_physically_validated"]].copy()
    numts = numts_all[numts_all["ont_physically_validated"]].copy()
    gate = pd.read_csv(f"{igt_dir}/IGT_2D_ONT_diagnostic_gate.tsv", sep="\t")

    fig = plt.figure(figsize=(9.4, 7.5))
    gs = gridspec.GridSpec(2, 2, hspace=0.45, wspace=0.62)

    # Panel A: Sequence identity (strictly ONT-validated 157 NUPTs & 150 NUMTs)
    ax_a = fig.add_subplot(gs[0, 0])
    bins = np.linspace(80, 100, 15)
    ax_a.hist(nupts["max_pident"], bins=bins, alpha=0.65, color="#009E73", edgecolor="#222222", lw=0.5,
              label=f"Verified NUPTs (n={len(nupts)})")
    ax_a.hist(numts["max_pident"], bins=bins, alpha=0.65, color="#D55E00", edgecolor="#222222", lw=0.5,
              label=f"Verified NUMTs (n={len(numts)})")
    ax_a.axvline(95.0, color="#333333", linestyle="--", lw=1.0)
    ax_a.text(94.4, ax_a.get_ylim()[1] * 0.88, "Recent\n(>=95%)", ha="right", va="top", fontsize=7.0, fontweight="bold")
    ax_a.set_xlabel("Sequence Identity to Organelle (%)")
    ax_a.set_ylabel("Validated Blocks")
    ax_a.set_title("Validated Nuclear Transfer Age Profile")
    ax_a.legend(loc="upper left", frameon=False, fontsize=7.0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.18, y=1.12)

    # Panel B: Genomic Context (strictly ONT-validated: 157 NUPTs, 150 NUMTs)
    ax_b = fig.add_subplot(gs[0, 1])
    ctx_order = [
        ("intergenic", "Intergenic"),
        ("host_gene_intron_overlap", "Host intron overlap"),
        ("host_gene_exon_overlap", "Host exon overlap"),
        ("putative_organellar_ORF_inside_IGT", "Organellar ORF\ninside IGT (>=80%)"),
    ]
    nupt_c = [int((nupts["gene_context"] == k).sum()) for k, _ in ctx_order]
    numt_c = [int((numts["gene_context"] == k).sum()) for k, _ in ctx_order]
    y = np.arange(len(ctx_order))
    h = 0.36
    ax_b.barh(y + h/2, nupt_c, h, color="#009E73", edgecolor="#222222", lw=0.5, label="Verified NUPTs")
    ax_b.barh(y - h/2, numt_c, h, color="#D55E00", edgecolor="#222222", lw=0.5, label="Verified NUMTs")
    for i, (vc, vm) in enumerate(zip(nupt_c, numt_c)):
        ax_b.text(vc + 2, i + h/2, str(vc), va="center", fontsize=7.0)
        ax_b.text(vm + 2, i - h/2, str(vm), va="center", fontsize=7.0)
    ax_b.set_yticks(y)
    ax_b.set_yticklabels([lbl for _, lbl in ctx_order], fontsize=7.2)
    ax_b.set_xlim(0, max(max(nupt_c), max(numt_c)) * 1.22)
    ax_b.set_xlabel("Validated Blocks")
    ax_b.set_title("Validated Nuclear Insertion Context")
    ax_b.legend(frameon=False, loc="upper right", fontsize=7.1)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.38, y=1.12)

    # Panel C: Per-chromosome distribution (strictly ONT-validated 157 NUPTs & 150 NUMTs -> matches 59.7 & 53.0 kb!)
    ax_c = fig.add_subplot(gs[1, 0])
    chrs = [f"Chr{i}" for i in range(1, 8)]
    nupt_chr = [int((nupts["chrom"] == c).sum()) for c in chrs]
    numt_chr = [int((numts["chrom"] == c).sum()) for c in chrs]
    x = np.arange(len(chrs))
    w = 0.36
    ax_c.bar(x - w/2, nupt_chr, w, color="#009E73", edgecolor="#222222", lw=0.5, label="NUPTs (157; 59.7 kb)")
    ax_c.bar(x + w/2, numt_chr, w, color="#D55E00", edgecolor="#222222", lw=0.5, label="NUMTs (150; 53.0 kb)")
    ax_c.set_xticks(x)
    ax_c.set_xticklabels(chrs)
    ax_c.set_ylabel("Validated Blocks")
    ax_c.set_xlabel("VN1 Nuclear Pseudochromosome")
    ax_c.set_title("Validated Chromosomal Distribution")
    ax_c.legend(frameon=False, fontsize=7.0)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.18, y=1.12)

    # Panel D: 2D ONT Physical Verification Gate (explicit log1p scale on both axes!)
    ax_d = fig.add_subplot(gs[1, 1])
    val_nupt = gate[(gate["igt_type"] == "NUPT") & (gate["ont_validated"])]
    val_numt = gate[(gate["igt_type"] == "NUMT") & (gate["ont_validated"])]
    rej = gate[~gate["ont_validated"]]
    b51 = gate[gate["block_id"] == "NUMT_block_051"].iloc[0]

    ax_d.scatter(val_nupt["interior_ont_depth"] + 1, val_nupt["min_junc_reads"] + 1,
                 s=16, alpha=0.60, color="#009E73", edgecolor="#111111", lw=0.3,
                 label=f"Verified NUPTs ({len(val_nupt)}/161; 97.5%)")
    ax_d.scatter(val_numt["interior_ont_depth"] + 1, val_numt["min_junc_reads"] + 1,
                 s=16, alpha=0.65, color="#D55E00", edgecolor="#111111", lw=0.3,
                 label=f"Verified NUMTs ({len(val_numt)}/155; 96.8%)")
    ax_d.scatter(rej["interior_ont_depth"] + 1, rej["min_junc_reads"] + 1,
                 s=26, marker="X", color="#666666", edgecolor="#111111", lw=0.4, zorder=6,
                 label=f"Rejected artifacts (n={len(rej)})")
    ax_d.scatter([b51["interior_ont_depth"] + 1], [b51["min_junc_reads"] + 1],
                 s=78, marker="*", color="#CC0000", edgecolor="#111111", lw=0.6, zorder=8)

    ax_d.axhline(4.0, color="#B22222", linestyle="--", lw=1.0)
    ax_d.axhspan(0.7, 4.0, color="#fdecea", alpha=0.55, zorder=0)
    ax_d.axvline(27.6, color="#0072B2", linestyle=":", lw=0.9, alpha=0.8)
    ax_d.text(22.0, 36.0, "Nuclear\n~27x", fontsize=6.4, color="#005587", va="center", ha="right")

    ax_d.annotate("NUMT_block_051 (105.3 kb Chr3)\n226x mtDNA depth, 0 ONT junctions",
                  xy=(b51["interior_ont_depth"] + 1, 1.15), xytext=(12.0, 2.2),
                  ha="center", va="center", fontsize=6.2, fontweight="bold", color="#990000",
                  arrowprops=dict(arrowstyle="->", color="#CC0000", lw=1.0),
                  bbox=dict(boxstyle="round,pad=0.22", fc="#fff4ee", ec="#CC0000", lw=0.7), zorder=9)

    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(0.7, 2500)
    ax_d.set_ylim(0.7, 135)
    ax_d.set_yticks([1, 4, 11, 21, 51, 101])
    ax_d.set_yticklabels(["0", "3", "10", "20", "50", "100"])
    ax_d.set_xticks([1, 11, 31, 101, 301, 1001])
    ax_d.set_xticklabels(["0", "10", "30", "100", "300", "1000"])
    ax_d.set_xlabel("Interior ONT Read Depth (x; log1p scale)")
    ax_d.set_ylabel("Min Bridging ONT Reads (log1p scale)")
    ax_d.set_title("2D ONT Verification Gate (316 Raw)")
    ax_d.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.1)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.18, y=1.12)

    save_all(fig, "Fig_6_IGT_Atlas_and_ONT_Validation")


# =============================================================================
# FIGURE 7: Predicted RNA Editing + Complex-Grouped dN/dS (clean CIV/CIII spacing)
# =============================================================================
def build_fig7_final():
    sel_dir = f"{RES}/step4_phylogenomics/selection"
    rna_df = pd.read_csv(f"{sel_dir}/clean_rna_editing_counts.tsv", sep="\t")
    dnds_df = pd.read_csv(f"{sel_dir}/Table_gene_dNdS_summary.tsv", sep="\t")
    meme_df = pd.read_csv(f"{sel_dir}/Table_S6_MEME_p05_candidates.tsv", sep="\t")

    case_map = {
        "ccmb": "ccmB", "ccmc": "ccmC", "ccmfc": "ccmFC", "ccmfn": "ccmFN",
        "matr": "matR", "mttb": "mttB", "nad4l": "nad4L",
    }
    dnds_df["gene_fmt"] = dnds_df["gene"].map(lambda g: case_map.get(g.lower(), g))

    def get_complex(g):
        gl = g.lower()
        if gl.startswith("cox"): return ("CIV", "#D55E00")
        if gl == "cob": return ("CIII", "#E69F00")
        if gl.startswith("nad"): return ("CI", "#0072B2")
        if gl.startswith("atp"): return ("CV", "#009E73")
        if gl.startswith("ccm"): return ("Cyt c", "#7570B3")
        return ("Ribo/Other", "#666666")

    comp_order = {"CIV": 0, "CIII": 1, "CI": 2, "CV": 3, "Cyt c": 4, "Ribo/Other": 5}
    dnds_df["complex"] = dnds_df["gene_fmt"].map(lambda g: get_complex(g)[0])
    dnds_df["comp_col"] = dnds_df["gene_fmt"].map(lambda g: get_complex(g)[1])
    dnds_df["comp_rank"] = dnds_df["complex"].map(comp_order)

    fig = plt.figure(figsize=(8.2, 7.4))
    gs = gridspec.GridSpec(2, 1, height_ratios=[1.0, 1.15], hspace=0.50)

    # Panel A: All 36 intact native mitochondrial PCGs (35 edited + unedited rps14 [0] = 469 total sites!)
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
    ax_a.bar(x, rna_sorted["editing_sites"], color=cols, edgecolor="#222222", linewidth=0.5)
    for i, val in enumerate(rna_sorted["editing_sites"]):
        ax_a.text(i, val + 0.6, str(val), ha="center", va="bottom", fontsize=6.1)
    c1_n = int((rna_sorted["chrom"] == "Chr1").sum())
    ax_a.axvline(c1_n - 0.5, color="#555555", linestyle="--", lw=0.9)
    c1_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr1"]["editing_sites"].sum())
    c2_sum = int(rna_sorted[rna_sorted["chrom"] == "Chr2"]["editing_sites"].sum())
    ax_a.text(c1_n / 2 - 0.5, 39.2, f"Chr1 ({c1_n} PCGs, {c1_sum} sites)", ha="center", fontweight="bold", color="#0072B2", fontsize=8.0)
    ax_a.text(c1_n + (len(rna_sorted) - c1_n) / 2 - 0.5, 39.2, f"Chr2 ({len(rna_sorted)-c1_n} PCGs, {c2_sum} sites)", ha="center", fontweight="bold", color="#B87600", fontsize=8.0)
    ax_a.set_xticks(x)
    ax_a.set_xticklabels(rna_sorted["gene"], rotation=58, ha="right", fontsize=7.0, style="italic")
    ax_a.set_ylim(0, 43)
    ax_a.set_ylabel("Predicted C-to-U Editing Sites")
    ax_a.set_title(f"Predicted C-to-U RNA Editing Across All 36 Intact Native Mt PCGs in VN1 (Total = {c1_sum + c2_sum} sites)", pad=14)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.09, y=1.14)

    # Panel B
    ax_b = fig.add_subplot(gs[1])
    dnds_sorted = dnds_df.dropna(subset=["global_dNdS"]).sort_values(["comp_rank", "global_dNdS"]).reset_index(drop=True)
    x2 = np.arange(len(dnds_sorted))
    ax_b.bar(x2, dnds_sorted["global_dNdS"], color=dnds_sorted["comp_col"], edgecolor="#222222", linewidth=0.5, alpha=0.88)
    ax_b.axhline(1.0, color="#B22222", linestyle="--", lw=1.2)

    prev_c = dnds_sorted["complex"].iloc[0]
    grp_start = 0
    for idx in range(1, len(dnds_sorted) + 1):
        cur_c = dnds_sorted["complex"].iloc[idx] if idx < len(dnds_sorted) else None
        if cur_c != prev_c:
            mid = 0.5 * (grp_start + idx - 1)
            col = dnds_sorted["comp_col"].iloc[grp_start]
            # Nudge CIV slightly left and CIII slightly right/higher so they never crowd
            x_lbl = mid - 0.25 if prev_c == "CIV" else (mid + 0.15 if prev_c == "CIII" else mid)
            y_lbl = 4.02 if prev_c == "CIII" else 3.98
            ax_b.text(x_lbl, y_lbl, prev_c, ha="center", va="top", fontsize=7.1, fontweight="bold", color=col)
            if idx < len(dnds_sorted):
                ax_b.axvline(idx - 0.5, color="#cccccc", linestyle=":", lw=0.9)
            grp_start = idx
            prev_c = cur_c

    n_purif = int((dnds_sorted["global_dNdS"] < 1.0).sum())
    n_edit_ov = int(meme_df["overlaps_VN1_RNA_edit"].sum())
    ax_b.text(0.015, 0.85,
              f"Purifying constraint (dN/dS < 1): {n_purif}/{len(dnds_sorted)} PCGs\n"
              f"RNA-edit masking lowers dN/dS in all 7 >1 genes\n"
              f"  (nad7: 1.40 -> 0.85; ccmB: 2.19 -> 1.01)\n"
              f"HyPhy MEME (10,112 codons): {len(meme_df)} raw p<0.05,\n"
              f"  0 after BH-FDR (q = 1.0; {n_edit_ov} on edit sites)",
              transform=ax_b.transAxes, va="top", ha="left", fontsize=6.4,
              bbox=dict(boxstyle="round,pad=0.26", fc="#f8f9fa", ec="#aaaaaa", lw=0.6))
    ax_b.set_xticks(x2)
    ax_b.set_xticklabels(dnds_sorted["gene_fmt"], rotation=55, ha="right", fontsize=7.3, style="italic")
    ax_b.set_ylim(0, 4.30)
    ax_b.set_ylabel("Gene-wide dN/dS (MG94)")
    ax_b.set_title("Functional-Complex Constraint Hierarchy Across 33 Orthologous Dipterocarpoideae PCGs", pad=10)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.09, y=1.13)

    save_all(fig, "Fig_7_RNA_Editing_and_Selection")


# =============================================================================
# FIGURE 8: EXACT 100.0% Masking Gate + Empirical Editing + EXACT Cis/Trans + Chimeric IGTs
# =============================================================================
def build_fig8_final():
    s5_dir = f"{RES}/step5_plant_stage3_rnaseq"
    mask_df = pd.read_csv(f"{s5_dir}/Table_Stage3_competitive_masking_EXACT.tsv", sep="\t").set_index("category")
    edit_df = pd.read_csv(f"{s5_dir}/all_CDS_C_sites_empirical_editing_exact.tsv", sep="\t")
    spl_df = pd.read_csv(f"{s5_dir}/Table_Stage3_cis_trans_splicing_support.tsv", sep="\t")
    ch_df = pd.read_csv(f"{s5_dir}/Table_Stage3_chimeric_IGT_transcripts.tsv", sep="\t")

    fig = plt.figure(figsize=(9.8, 8.0))
    gs = gridspec.GridSpec(2, 2, hspace=0.46, wspace=0.66)

    # Panel A: EXACT 100.00% Mutually Exclusive Masking Gate (20,911 == 20,911!)
    ax_a = fig.add_subplot(gs[0, 0])
    mt_clean = float(mask_df.loc["Unique_Mito_MAPQ60", "pct_of_unmasked_mt"])          # 22.21%
    amb_unm = float(mask_df.loc["Ambiguous_Mito_MAPQ_lt20", "pct_of_unmasked_mt"]) + float(mask_df.loc["Unmapped_in_Comp", "pct_of_unmasked_mt"])  # 6.80%
    to_nuc = float(mask_df.loc["Nuclear_NUMT", "pct_of_unmasked_mt"])                  # 6.00%
    to_cp = float(mask_df.loc["Plastid_MTPT", "pct_of_unmasked_mt"])                   # 64.99%
    assert abs((mt_clean + amb_unm + to_nuc + to_cp) - 100.0) < 0.05

    w = 0.50
    ax_a.bar([0], [mt_clean], width=w, color="#0072B2", edgecolor="#222222", lw=0.6,
             label=f"Clean mtDNA MAPQ=60 ({mt_clean:.1f}%; 4,644)")
    ax_a.bar([0], [amb_unm], bottom=[mt_clean], width=w, color="#F0E442", edgecolor="#222222", lw=0.6,
             label=f"Ambiguous/unmapped ({amb_unm:.1f}%; 1,421)")
    ax_a.bar([0], [to_nuc], bottom=[mt_clean + amb_unm], width=w, color="#D55E00", edgecolor="#222222", lw=0.6,
             label=f"Jumped to Nuclear NUMTs ({to_nuc:.1f}%; 1,255)")
    ax_a.bar([0], [to_cp], bottom=[mt_clean + amb_unm + to_nuc], width=w, color="#009E73", edgecolor="#222222", lw=0.6,
             label=f"Jumped to Plastid MTPTs ({to_cp:.1f}%; 13,591)")

    wgs_ret = 100.0 * 114 / 853.0
    wgs_rem = 100.0 - wgs_ret
    ax_a.bar([1], [wgs_ret], width=w, color="#0072B2", edgecolor="#222222", lw=0.6)
    ax_a.bar([1], [wgs_rem], bottom=[wgs_ret], width=w, color="#CC79A7", edgecolor="#222222", lw=0.6,
             label="WGS calls removed by IGT mask (86.6%)")

    ax_a.text(0, mt_clean / 2, f"{mt_clean:.1f}%\n(4,644)", ha="center", va="center", color="white", fontsize=6.6, fontweight="bold")
    ax_a.text(0, mt_clean + amb_unm + to_nuc + to_cp / 2, f"{to_cp:.1f}%\nPlastid\n(13,591)", ha="center", va="center", color="white", fontsize=6.6, fontweight="bold")
    ax_a.text(1, wgs_ret / 2, "13.4%\n(114)", ha="center", va="center", color="white", fontsize=6.6, fontweight="bold")
    ax_a.text(1, wgs_ret + wgs_rem / 2, "-86.6%\nMasked\n(739/853)", ha="center", va="center", color="white", fontsize=6.8, fontweight="bold")

    ax_a.set_xticks([0, 1])
    ax_a.set_xticklabels(["RNA-seq Reads\n(n=20,911 exact)", "WGS Heteroplasmy\n(n=853 raw calls)"], fontweight="bold", fontsize=7.0)
    ax_a.set_ylim(0, 152)
    ax_a.set_yticks([0, 25, 50, 75, 100])
    ax_a.set_ylabel("Share of Unmasked Signal (%)")
    ax_a.set_title("Competitive 3-Compartment Masking Gate")
    ax_a.legend(loc="upper center", ncol=1, frameon=True, facecolor="white", framealpha=0.92, fontsize=5.9)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    panel_label(ax_a, "A", x=-0.18, y=1.12)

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
    ax_b.barh(yb, v_cnt, color="#0072B2", edgecolor="#222222", lw=0.5, label="Validated DeepRedMt (48/50 = 96.0%)")
    ax_b.barh(yb, n_cnt, left=v_cnt, color="#E69F00", edgecolor="#222222", lw=0.5, label=f"Novel empirical C-to-U (n={len(nov)})")
    for i, (g, nv, nn, tot, eff) in enumerate(g_summary):
        ax_b.text(tot + 0.25, i, f"{tot} ({eff:.0f}%)", va="center", ha="left", fontsize=6.5, color="#222222")
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([x[0] for x in g_summary], style="italic", fontsize=7.2)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, max(x[3] for x in g_summary) + 5.0)
    ax_b.set_xlabel("Empirically Validated C-to-U Sites (mean eff. %)")
    ax_b.set_title("Empirical In Vivo C-to-U RNA Editing")
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.3)
    ax_b.text(0.97, 0.30, "DeepRedMt precision:\n48/50 (96.0%)\nMedian eff. = 100.0%\n47/48 at codon pos 1–2",
              transform=ax_b.transAxes, ha="right", va="bottom", fontsize=6.3,
              bbox=dict(boxstyle="round,pad=0.25", fc="#f4f8fb", ec="#0072B2", lw=0.6))
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    panel_label(ax_b, "B", x=-0.22, y=1.12)

    # Panel C: STRICTLY MECHANISM-COLORED Cis- vs. Trans-Splicing (2 genuine trans-spliced, 11 cis-spliced!)
    ax_c = fig.add_subplot(gs[1, 0])
    spl_nat = spl_df[(spl_df["gene"] != "ndhB") & (spl_df["spanning_reads_12bp_overhang"] > 0)].copy()
    true_trans_set = {("nad2", "exon2-exon3"), ("nad1", "exon4-exon5")}
    spl_nat["is_trans_junc"] = [((r["gene"], r["junction"]) in true_trans_set) for _, r in spl_nat.iterrows()]
    spl_nat["label"] = spl_nat["gene"] + " " + spl_nat["junction"].str.replace("exon", "ex")
    spl_nat = spl_nat.sort_values(["spanning_reads_12bp_overhang", "is_trans_junc", "gene"], ascending=[False, False, True]).reset_index(drop=True)

    yc = np.arange(len(spl_nat))
    c_cols = ["#D55E00" if ts else "#0072B2" for ts in spl_nat["is_trans_junc"]]
    ax_c.barh(yc, spl_nat["spanning_reads_12bp_overhang"], color=c_cols, edgecolor="#222222", lw=0.5)
    for i, r in spl_nat.iterrows():
        v = int(r["spanning_reads_12bp_overhang"])
        tag = " (trans)" if r["is_trans_junc"] else ""
        ax_c.text(v + 0.35, i, f"{v}{tag}", va="center", ha="left", fontsize=6.5,
                  fontweight="bold" if tag else "normal", color="#B23A00" if tag else "#222222")
    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(spl_nat["label"], fontsize=6.9, style="italic")
    ax_c.invert_yaxis()
    ax_c.set_xlim(0, 22.0)
    ax_c.set_xlabel("Mature Exon-Exon Spanning Reads (>=12 bp flank)")
    ax_c.set_title("Empirical Cis- & Trans-Splicing Validation")
    leg_c = [
        mpatches.Patch(color="#D55E00", label="Trans-spliced junctions (n=2)"),
        mpatches.Patch(color="#0072B2", label="Cis-spliced junctions (n=11)"),
    ]
    ax_c.legend(handles=leg_c, loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.1)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    panel_label(ax_c, "C", x=-0.30, y=1.12)

    # Panel D: Top 12 of 18 Non-Redundant Chimeric Nuclear-IGT Loci
    ax_d = fig.add_subplot(gs[1, 1])
    ch_v = ch_df[(ch_df["ont_validated"]) & (ch_df["chimeric_expressed"])].copy()
    ch_v["tot_junc"] = ch_v["rna_left_junc_reads"] + ch_v["rna_right_junc_reads"]
    top_ch = ch_v.sort_values(["tot_junc", "rna_paired_bridges"], ascending=False).head(12).reset_index(drop=True)

    yd = np.arange(len(top_ch))
    d_cols = ["#D55E00" if t == "NUMT" else "#009E73" for t in top_ch["igt_type"]]
    ax_d.barh(yd, top_ch["tot_junc"] + 0.5, color=d_cols, edgecolor="#222222", lw=0.5)
    ax_d.set_xscale("log")
    ctx_short = {
        "host_gene_exon_overlap": "exon",
        "host_gene_intron_overlap": "intron",
        "intergenic": "intergenic",
    }
    lbls_d = [f"{r['block_id'].replace('_block_', '_')} ({r['chrom']}, {ctx_short[r['gene_context']]})" for _, r in top_ch.iterrows()]
    for i, r in top_ch.iterrows():
        v = int(r["tot_junc"])
        tx = int(r["stringtie_chimeric_tx"])
        ax_d.text((v + 0.5) * 1.14, i, f"{v} reads" + (f" | {tx} tx" if tx > 0 else ""), va="center", ha="left", fontsize=6.2, color="#222222")
    ax_d.set_yticks(yd)
    ax_d.set_yticklabels(lbls_d, fontsize=6.6)
    ax_d.invert_yaxis()
    ax_d.set_xlim(1, 5500)
    ax_d.set_xlabel("Boundary-Spanning RNA Reads (log10)")
    ax_d.set_title("Top 12 of 18 Chimeric Nuclear-IGT Loci")
    leg_d = [
        mpatches.Patch(color="#D55E00", label="Verified NUMTs (14/150; 9.3%)"),
        mpatches.Patch(color="#009E73", label="Verified NUPTs (8/157; 5.1%)"),
    ]
    ax_d.legend(handles=leg_d, loc="lower right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.0)
    ax_d.text(0.97, 0.28, "18 non-redundant loci\n(11/18 inside host genes;\n22/22 conserved in CH1)",
              transform=ax_d.transAxes, ha="right", va="bottom", fontsize=6.1,
              bbox=dict(boxstyle="round,pad=0.25", fc="#fff4ee", ec="#D55E00", lw=0.6))
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    panel_label(ax_d, "D", x=-0.40, y=1.12)

    save_all(fig, "Fig_8_Empirical_RNA_Validation")


# =============================================================================
# FIGURE 3: Clean margin padding + corrected legend (ubiquinol, no unused classes)
# =============================================================================
def pad_fig3():
    from PIL import Image
    src_tif = f"{BASE}/Final_submit3/Fig_3.tif"
    if not os.path.exists(src_tif):
        return
    im = Image.open(src_tif).convert("RGB")
    arr = np.array(im)
    # Crop just above the original OGDRAW legend strip (~83.5% of height)
    crop_h = int(im.height * 0.832)
    circles_im = im.crop((0, 0, im.width, crop_h))

    fig = plt.figure(figsize=(10.6, 6.2))
    gs = gridspec.GridSpec(2, 1, height_ratios=[5.0, 1.15], hspace=0.04,
                           left=0.04, right=0.96, top=0.97, bottom=0.03)
    ax_img = fig.add_subplot(gs[0])
    ax_img.imshow(circles_im)
    ax_img.axis("off")

    ax_leg = fig.add_subplot(gs[1])
    ax_leg.axis("off")
    # Exact OGDRAW functional colors for the 12 classes present in VN1 (fixed ubiquinol typo, dropped 4 unused)
    legend_items = [
        ("#f3d243", "Complex I (NADH dehydrogenase)"),
        ("#4fa846", "Complex II (succinate dehydrogenase)"),
        ("#cde038", "Complex III (ubiquinol cytochrome c reductase)"),
        ("#f48fb1", "Complex IV (cytochrome c oxidase)"),
        ("#8bc34a", "ATP synthase (Complex V)"),
        ("#8e24aa", "Cytochrome c biogenesis"),
        ("#d2c4c0", "Ribosomal proteins (SSU)"),
        ("#8d6e63", "Ribosomal proteins (LSU)"),
        ("#fb8c00", "Maturases (matR)"),
        ("#ce93d8", "Other genes (mttB)"),
        ("#3f51b5", "Transfer RNAs (tRNAs)"),
        ("#e53935", "Ribosomal RNAs (rRNAs)"),
    ]
    handles = [mpatches.Patch(facecolor=col, edgecolor="#222222", lw=0.6, label=lbl) for col, lbl in legend_items]
    ax_leg.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.98),
                  ncol=4, frameon=False, fontsize=7.6, handlelength=1.2, handleheight=0.9,
                  columnspacing=1.3, labelspacing=0.45)
    ax_leg.text(0.5, 0.04,
                "Repertoire note: 36 conserved intact native PCGs (incl. Chr1 sdh3 [393 bp] & sdh4 [489 bp]); "
                "4 truncated pseudogene relics (Chr2 sdh3 [92/36 bp], Chr1 sdh4 [57 bp], Chr2 rps12 [261 bp]); "
                "Chr2 ndhB & rrn16S are plastid-derived MTPTs.",
                ha="center", va="bottom", fontsize=7.0, style="italic", color="#333333",
                transform=ax_leg.transAxes)

    save_all(fig, "Fig_3_Circular_Mitogenome_Maps")
    print("Rebuilt Fig_3_Circular_Mitogenome_Maps (generous margins + corrected ubiquinol legend)")


if __name__ == "__main__":
    build_fig6_final()
    build_fig7_final()
    build_fig8_final()
    # Fig_3 is now generated as 100% pure vector via make_fig3_vector.py
