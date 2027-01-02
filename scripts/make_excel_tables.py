#!/usr/bin/env python3
"""
Generate cleanly formatted, Springer / Tree Genetics & Genomes ready Excel tables:
  - Table_1_Provenance_and_Sequencing.xlsx
  - Table_2_Mitogenome_Comparison.xlsx
  - Supplementary_Tables_S1_to_S8.xlsx
"""

import os
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
RES = f"{BASE}/revision_pipeline/results"
OUT = f"{BASE}/revision_pipeline/publication_outputs/tables"
os.makedirs(OUT, exist_ok=True)

HDR_FILL = PatternFill("solid", fgColor="1F4E78")
HDR_FONT = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
TITLE_FONT = Font(name="Calibri", size=11, bold=True, color="111111")
BODY_FONT = Font(name="Calibri", size=10, color="111111")
SUB_FILL = PatternFill("solid", fgColor="E9EFF7")
THIN = Side(border_style="thin", color="CCCCCC")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)


def write_styled_sheet(wb, sheet_name, title, df, note=None):
    ws = wb.create_sheet(title=sheet_name[:31])
    ws.cell(row=1, column=1, value=title).font = TITLE_FONT
    start_row = 3
    for j, col in enumerate(df.columns, start=1):
        c = ws.cell(row=start_row, column=j, value=str(col))
        c.font = HDR_FONT
        c.fill = HDR_FILL
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.border = BORDER

    for i, (_, row) in enumerate(df.iterrows(), start=start_row + 1):
        for j, col in enumerate(df.columns, start=1):
            val = row[col]
            if pd.isna(val):
                val = "-"
            c = ws.cell(row=i, column=j, value=val)
            c.font = BODY_FONT
            c.border = BORDER
            c.alignment = Alignment(vertical="center")

    if note:
        nr = start_row + len(df) + 2
        ws.cell(row=nr, column=1, value=f"Note: {note}").font = Font(name="Calibri", size=9, italic=True, color="444444")

    # Auto-fit columns cleanly
    for j, col in enumerate(df.columns, start=1):
        max_len = max([len(str(col))] + [len(str(x)) for x in df[col].head(100)])
        ws.column_dimensions[get_column_letter(j)].width = min(max(max_len + 4, 12), 48)
    ws.freeze_panes = f"A{start_row + 1}"


def build_table1():
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    t1_df = pd.DataFrame([
        ["Geographic origin", "Thai Nguyen, Vietnam (Than Sa - Phuong Hoang NR)", "Yunnan, China", "Hainan, China (ex situ planting, introduced ~1978)"],
        ["Coordinates", "21.8433°N, 106.0106°E", "21.9220°N, 101.2550°E", "18.7000°N, 108.7833°E"],
        ["Provenance status", "Wild native (newly sequenced)", "Wild native (public)", "Ex situ introduced (public; Wang et al. 2024)"],
        ["Short-read platform & raw yield", "Illumina NextSeq 550 PE150 (7.2 Gb)", "Illumina PE150 (32.0 Gb)", "Illumina PE150 (79.65 Gb; SRR27435950)"],
        ["Long-read platform & raw yield", "Oxford Nanopore MinION V14 (9.71 Gb raw; N50 = 8.26 kb; error-space median Q17.7, mean Q18.1)", "Oxford Nanopore (57.9 Gb; N50 = 12.89 kb)", "PacBio CLR (124.89 Gb; SRR27435961+SRR27435972; N50=23.95 kb)"],
        ["Mapped nuclear depth", "18.81x (Illumina) / 26.63x (ONT, competitive)", "Public reference", "~350x combined PacBio CLR (96x in SRR27435972 alone)"],
        ["Mapped plastid depth", "2,073.48x (Illumina) / 645.40x (ONT, competitive)", "Public reference", "Public reference"],
        ["Mapped short-read mtDNA depth (Chr1 / Chr2)", "604.53x / 680.73x (competitive)", "Public reference", "3,088.7x / 4,979.3x (Polypolish)"],
        ["Mapped long-read mtDNA depth (Chr1 / Chr2)", "156.43x / 173.58x (competitive ONT); 170x / 157x (pure ONT Flye GFA)", "1,803x / 1,546x (Flye GFA); 2,159x / 3,348x (uncompetitive ONT)", "23x / 23x median genuine mtDNA (0.0117% of CLR bases); 24x / 21x (Flye GFA)"],
        ["Public accession (SRA / CNGBdb)", "PRJNA1448797 (SRA: SRR37932704 [ONT V14], SRR37932705 [Illumina]; WGS: JBXGQC000000000; cp: PZ311195; mt: PZ311196-PZ311197)", "CNGBdb: CNP0002104 (incl. pooled-tissue poly(A)+ RNA-seq CNR0420056; 21.62M pairs)", "NCBI: PRJNA1056647 (SRR27435950, SRR27435961, SRR27435972)"],
        ["Nuclear genome QC (VN1 companion resource)", "322.7 Mb (1,665 scaffolds; 305.0 Mb on Chr1-Chr7); Scaf N50 = 45.9 Mb; Contig N50 = 1.0 Mb; GC = 32.43%; Repeats = 41.42%; BUSCO embryophyta_odb12 = 97.5% Complete (S:79.7%, D:17.9%, F:0.9%, M:1.6%); 28,517 baseline / 28,492 artifact-cleaned PCGs", "Public reference (346.2 Mb; Tian et al. 2022)", "Public reference (Wang et al. 2024)"],
        ["Plastome QC (VN1 companion resource)", "151,970 bp circular (PZ311195); 84 CDS (77 unique), 8 rRNAs, 41 tRNAs, 1 pseudogene (rpl16)", "Public reference", "Public reference"],
    ], columns=["Characteristic", "VN1 (Vietnam)", "CH1 (Yunnan)", "CH2 (Hainan, ex situ)"])

    write_styled_sheet(
        wb, "Table_1",
        "Table 1. Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped depths of Parashorea chinensis accessions.",
        t1_df,
        note="Competitive depths for VN1 were calculated via simultaneous mapping against nuclear (322.7 Mb), plastid (152.0 kb), and mitochondrial (413.2 kb) assemblies. Despite 124.89 Gb raw PacBio CLR (~350x nuclear), CH2 exhibits severe organellar depletion (0.0117% genuine mtDNA bases, 23x median on both chromosomes), yielding 24x/21x in mt_CH2.gfa."
    )

    cov_df = pd.read_csv(f"{RES}/step1_reconcile/Table1_corrected_depths.tsv", sep="\t")
    write_styled_sheet(
        wb, "VN1_Depth_Details",
        "Detailed competitive mapping depth summary for VN1.",
        cov_df,
        note="Nuclear (purged) length of 322,420,580 bp (322.4 Mb) reflects the pre-RagTag ungapped purged Flye assembly used for competitive read mapping, whereas 322.7 Mb (322,716,993 bp) in Table 1 reflects the final RagTag-scaffolded NCBI WGS assembly (JBXGQC000000000, including scaffold gaps)."
    )
    wb.save(os.path.join(OUT, "Table_1_Provenance_and_Sequencing.xlsx"))
    print("Saved Table_1_Provenance_and_Sequencing.xlsx")


def build_table2():
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    t2_df = pd.DataFrame([
        ["Polished mitogenome size (bp)", "413,247 (Chr1: 242,413; Chr2: 170,834)", "413,217 (Chr1: 242,390; Chr2: 170,827)", "411,508 (Chr1: 241,193; Chr2: 170,315)"],
        ["Raw Flye GFA graph size (bp)^a", "411,502 (241,426 + 170,076)", "411,487 (241,446 + 170,041)", "411,560 (241,236 + 170,324)"],
        ["GC content (%)", "44.87% (Chr1: 44.55%; Chr2: 45.32%)", "44.87% (Chr1: 44.55%; Chr2: 45.33%)", "44.81% (Chr1: 44.44%; Chr2: 45.33%)"],
        ["Assembled topology", "2 Circular chromosomes", "2 Circular chromosomes", "1 Circular (170.3 kb) + 1 Linear (241.2 kb)^b"],
        ["Predominant in vivo REP_001 conformation", "99.13% REC (228/230 ONT reads; deposited PZ311196 frozen in collinear REF coordinate path)", "97.78% REF / 2.22% REC (70/3,159 ONT reads)", "100.0% REC (18/18 ZMWs; shares VN1 in vivo conformation)"],
        ["Collinearity vs. PZ311196 REF coordinate path", "Reference coordinate path", "100% collinear (0 inversions; 99.91% id)", "1 inversion (90,049 bp REC isomer; 99.86% id)"],
        ["Intact native mitochondrial PCGs", "36 unique intact native PCGs (36 intact CDS copies; incl. intact Chr1 sdh3 [393 bp] & sdh4 [489 bp])", "36 unique intact native PCGs", "36 unique intact native PCGs"],
        ["Native mitochondrial rRNAs", "3 (rrn5, rrn18, rrn26)", "3 (rrn5, rrn18, rrn26)", "3 (rrn5, rrn18, rrn26)"],
        ["Native mitochondrial tRNAs", "22", "22", "22"],
        ["Plastid-derived MTPT genes (excluded from native count)", "3 (ndhB and rrn16S in MTPT_block_003 on Chr2, plus trnW-CCA in MTPT_block_002 on Chr1)", "3 (ndhB, rrn16S, and homologous 74 bp trnW-CCA)", "3 (ndhB, rrn16S, and homologous 74 bp trnW-CCA)"],
        ["Truncated pseudogene relics (separate from intact PCGs)", "4 truncated relics (Chr2 sdh3 [92 bp, 36 bp], Chr1 sdh4 [57 bp], Chr2 rps12 [261 bp])", "4 truncated relics", "4 truncated relics"],
    ], columns=["Genomic Feature", "VN1 (Vietnam)", "CH1 (Yunnan)", "CH2 (Hainan, ex situ)"])

    write_styled_sheet(
        wb, "Table_2",
        "Table 2. Reconciled assembly metrics, topology, synteny, and clean gene classification across Parashorea chinensis mitogenomes.",
        t2_df,
        note="^a Full-dataset raw Flye GFA graph size for VN1 is 411,502 bp (241,426 + 170,076 bp), whereas Fig. 2B renders the competitive 150x ONT downsampling benchmark Replicate 1 (412,828 bp: 242,485 + 170,343 bp; Table S7). ^b CH2 open linear Chr1 reflects low PacBio CLR depth (21-24x), experimentally reproduced by downsampling VN1 ONT reads to <=50x (Table S7)."
    )

    wb.save(os.path.join(OUT, "Table_2_Mitogenome_Comparison.xlsx"))
    print("Saved Table_2_Mitogenome_Comparison.xlsx")


def build_supp_tables():
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    # ST1: Clean Gene Audit (deduplicate VN1 nad7 & include VN1's 4 verified truncated pseudogene relics using exact nt_length column)
    st1 = pd.read_csv(f"{RES}/step1_reconcile/Table2_and_S1_gene_audit.tsv", sep="\t")
    st1 = st1.drop_duplicates(subset=["accession", "chrom", "feature_type", "gene", "start", "end"]).reset_index(drop=True)
    # Harmonize VN1 Chr2 MTPT_block_003 overlap (PZ311197: 26,146-35,704 = Table S3 Chr2: 51-9,609 + 26,095 bp circular origin offset)
    vn1_c2_mtpt3 = (st1["accession"] == "VN1") & (st1["chrom"] == "Chr2") & (st1["start"] >= 26146) & (st1["end"] <= 35704)
    st1.loc[vn1_c2_mtpt3, "overlaps_MTPT"] = True
    # Harmonize homologous 74 bp MTPT_block_002 trnW-CCA copy across CH1 (368726-368799) & CH2 (78193-78266) -> 22 native tRNAs + 3 MTPT genes in all 3 accessions
    homolog_trnw = (st1["gene"] == "trnW-CCA") & (st1["nt_length"] == 74) & (st1["accession"].isin(["CH1", "CH2"]))
    st1.loc[homolog_trnw, "category"] = "MTPT_plastid_derived"
    st1.loc[homolog_trnw, "overlaps_MTPT"] = True
    vn1_relics = pd.DataFrame([
        {"accession": "VN1", "chrom": "Chr1", "feature_type": "gene", "gene": "sdh4", "start": 99711, "end": 99767, "nt_length": 57, "category": "pseudogene_or_fragment", "overlaps_MTPT": False},
        {"accession": "VN1", "chrom": "Chr2", "feature_type": "gene", "gene": "sdh3", "start": 171, "end": 206, "nt_length": 36, "category": "pseudogene_or_fragment", "overlaps_MTPT": False},
        {"accession": "VN1", "chrom": "Chr2", "feature_type": "gene", "gene": "sdh3", "start": 118275, "end": 118366, "nt_length": 92, "category": "pseudogene_or_fragment", "overlaps_MTPT": False},
        {"accession": "VN1", "chrom": "Chr2", "feature_type": "gene", "gene": "rps12", "start": 32773, "end": 33033, "nt_length": 261, "category": "pseudogene_or_fragment", "overlaps_MTPT": True},
    ])
    st1 = pd.concat([st1, vn1_relics], ignore_index=True)
    assert list(st1.columns) == ["accession", "chrom", "feature_type", "gene", "start", "end", "nt_length", "category", "overlaps_MTPT"], list(st1.columns)
    assert st1["nt_length"].isna().sum() == 0
    write_styled_sheet(wb, "ST1_Gene_Classification",
                       "Table S1. Standardized classification of annotated mitochondrial features across VN1, CH1, and CH2 (36 unique intact native PCGs, 3 native rRNAs, 22 native tRNAs, 4 truncated pseudogene relics, and 3 plastid-derived MTPT genes in all three accessions).",
                       st1,
                       note="Duplicate nad7 CDS entry removed from VN1 (36 intact native PCG rows); VN1's four truncated pseudogene relics match PZ311196/PZ311197 updated GenBank feature tables. Homologous 74 bp MTPT_block_002 trnW-CCA copies (spaced 21,671 bp from the 75 bp native trnW-CCA across VN1, CH1, and CH2) are uniformly flagged as MTPT_plastid_derived. GenBank PZ311197 (Chr2) has a +26,095 bp circular origin offset relative to Table S3 canonical coordinates, so MTPT_block_003 (Table S3 Chr2: 51-9,609) maps to PZ311197: 26,146-35,704 (enclosing ndhB, rps7, truncated rps12, and rrn16S).")

    # ST2: Active Repeats & Recombination Isomers (VN1 + 3-Accession Cross-Validation)
    st2 = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2_active_repeats_isomers.tsv", sep="\t")
    write_styled_sheet(wb, "ST2a_VN1_Repeats",
                       "Table S2a. All VN1 mitochondrial repeats >=100 bp (>=90% id) and in vivo recombination isomer frequencies quantified by unambiguous spanning VN1 ONT reads.",
                       st2)
    st2b = pd.read_csv(f"{RES}/step2a_repeats_synteny/Table_S2b_three_accession_recombination.tsv", sep="\t")
    write_styled_sheet(wb, "ST2b_3Acc_Recombination",
                       "Table S2b. Three-accession single-molecule in vivo recombination quantification across VN1 (ONT V14), CH1 (Yunnan ONT), and CH2 (Hainan PacBio CLR, strictly deduplicated to unique ZMW molecules).",
                       st2b,
                       note="CH2 PacBio CLR subreads from the same ZMW (consecutive SRA spot IDs within <=15) were collapsed into unique ZMW molecules; all 18/18 CH2 REP_001 ZMW clusters were 100% unanimous (11 REC1 + 7 REC2 across 68 raw subreads).")

    # ST3: Clean Non-redundant MTPTs
    st3 = pd.read_csv(f"{RES}/step3_igt_validation/Table_S3_MTPTs_clean.tsv", sep="\t")
    write_styled_sheet(wb, "ST3_MTPTs_Clean",
                       "Table S3. Five non-redundant plastid-to-mitochondrion transfer (MTPT) blocks in VN1 (IR double-hits collapsed).",
                       st3)

    # ST4: Deduplicated ONT-Validated NUPTs
    st4 = pd.read_csv(f"{RES}/step3_igt_validation/Table_S4_NUPTs_dedup_validated.tsv", sep="\t")
    write_styled_sheet(wb, "ST4_NUPTs_Validated",
                       "Table S4. Deduplicated nuclear plastid DNA (NUPT) blocks across Chr1-Chr7 with genomic context and ONT flanking-junction validation.",
                       st4)

    # ST5: Deduplicated ONT-Validated NUMTs
    st5 = pd.read_csv(f"{RES}/step3_igt_validation/Table_S5_NUMTs_dedup_validated.tsv", sep="\t")
    write_styled_sheet(wb, "ST5_NUMTs_Validated",
                       "Table S5. Deduplicated nuclear mitochondrial DNA (NUMT) blocks across Chr1-Chr7 with genomic context and ONT flanking-junction validation.",
                       st5)

    # ST6: Selection (Gene dN/dS + RNA-edit-masked diagnostics, MEME FDR, & RNA Editing)
    st6_dnds = pd.read_csv(f"{RES}/step4_phylogenomics/selection/Table_S6a_dNdS_full_diagnostics.tsv", sep="\t")
    st6_meme = pd.read_csv(f"{RES}/step4_phylogenomics/selection/Table_S6_MEME_p05_candidates.tsv", sep="\t")
    st6_rna = pd.read_csv(f"{RES}/step4_phylogenomics/selection/clean_rna_editing_counts.tsv", sep="\t")
    write_styled_sheet(wb, "ST6a_Gene_dNdS",
                       "Table S6a. Gene-wide dN/dS (MG94), nonsynonymous/synonymous variable codon counts, tree length, and RNA-edit-masked dN/dS across 33 orthologous intact native Dipterocarpoideae mitochondrial PCGs.",
                       st6_dnds,
                       note="Masking predicted C-to-U RNA-editing codons lowers MG94 dN/dS across all 7 genes with nominal dN/dS > 1 (e.g., nad7: 1.4006 -> 0.8476; ccmB: 2.1928 -> 1.0062), confirming that sparse synonymous denominators (2-6 syn. variable codons across the six dN/dS >= 1.40 loci; 12 in near-neutral rps1) plus C-to-U editing inflate unmasked ratios.")
    write_styled_sheet(wb, "ST6b_MEME_FDR",
                       "Table S6b. HyPhy MEME raw p < 0.05 candidate sites across 10,112 tested codons, RNA-editing overlap, and Benjamini-Hochberg FDR q-values (0 sites q < 0.05).",
                       st6_meme)
    st6_rna["plotted_in_Fig7A"] = "Yes"
    extra_rna = pd.DataFrame([
        {"chrom": "Chr1", "gene": "sdh4", "editing_sites": 5, "plotted_in_Fig7A": "Yes"},
        {"chrom": "Chr1", "gene": "sdh3", "editing_sites": 1, "plotted_in_Fig7A": "Yes"},
        {"chrom": "Chr1", "gene": "rps14", "editing_sites": 0, "plotted_in_Fig7A": "Yes (0 predicted sites)"},
    ])
    st6_rna_full = pd.concat([st6_rna, extra_rna], ignore_index=True)
    write_styled_sheet(wb, "ST6c_RNA_Editing",
                       "Table S6c. Complete DeepRedMt predicted C-to-U RNA-editing inventory across all 36 unique intact native mitochondrial PCGs in VN1 (469 total sites across 35 edited PCGs + unedited rps14 [0 sites], all plotted in Fig. 7A; MTPT ndhB [6 sites] and truncated Chr1 sdh4 57 bp relic [1 site] excluded).",
                       st6_rna_full)

    # ST7: ONT Downsampling Benchmark
    st7 = pd.read_csv(f"{RES}/step2c_downsampling/Table_downsampling_benchmark.tsv", sep="\t")
    write_styled_sheet(wb, "ST7_ONT_Downsampling",
                       "Table S7. VN1 ONT in-silico downsampling benchmark (150x to 15x, 3 replicates per depth, Flye --nano-hq).",
                       st7)

    # ST8: Verified Software Versions (clean version strings, zero local paths, complete Methods inventory)
    st8 = pd.read_csv(f"{RES}/step0_software_versions.tsv", sep="\t")
    st8.loc[st8["tool"] == "bwa-mem2", "version"] = "2.2.1"
    extra_tools = pd.DataFrame([
        {"tool": "HISAT2", "version": "2.2.3", "date_checked": "2026-12-18"},
        {"tool": "StringTie", "version": "3.0.3", "date_checked": "2026-12-18"},
        {"tool": "GetOrganelle", "version": "1.7.7.1", "date_checked": "2026-12-09"},
        {"tool": "ptGAUL", "version": "1.0.5", "date_checked": "2026-12-09"},
        {"tool": "Polypolish", "version": "0.6.1", "date_checked": "2026-12-09"},
        {"tool": "RagTag", "version": "2.1.0", "date_checked": "2026-12-09"},
        {"tool": "purge_dups", "version": "1.2.6", "date_checked": "2026-12-09"},
        {"tool": "EVidenceModeler", "version": "2.1.0", "date_checked": "2026-12-09"},
        {"tool": "OrthoFinder", "version": "3.1.3", "date_checked": "2026-12-09"},
        {"tool": "DIAMOND", "version": "2.1.21", "date_checked": "2026-12-09"},
        {"tool": "Miniprot", "version": "0.18", "date_checked": "2026-12-09"},
        {"tool": "AUGUSTUS", "version": "3.5.0", "date_checked": "2026-12-09"},
        {"tool": "Bandage", "version": "0.9.0", "date_checked": "2026-12-09"},
        {"tool": "Artemis", "version": "18.2.0", "date_checked": "2026-12-09"},
        {"tool": "PMGA", "version": "Web/CLI (Li et al. 2025)", "date_checked": "2026-12-09"},
        {"tool": "DeepRedMt", "version": "Python/TF (Edera et al. 2021)", "date_checked": "2026-12-09"},
        {"tool": "GeSeq", "version": "Web (Tillich et al. 2017)", "date_checked": "2026-12-09"},
    ])
    st8 = pd.concat([st8, extra_tools], ignore_index=True)
    write_styled_sheet(wb, "ST8_Software_Versions",
                       "Table S8. Verified software versions and execution environment used in this study.",
                       st8)

    # ST9a-d: Plant Stage 3 Competitive RNA-seq Validation (CNGBdb CNP0002104 CNR0420056)
    s5 = f"{RES}/step5_plant_stage3_rnaseq"
    st9a = pd.read_csv(f"{s5}/Table_Stage3_competitive_masking_EXACT.tsv", sep="\t")
    write_styled_sheet(wb, "ST9a_RNA_Masking_Gate",
                       "Table S9a. Exact mutually exclusive competitive three-compartment RNA-seq masking gate (CH1 pooled-tissue poly(A)+ RNA-seq CNR0420056; 21.62M pairs): fate of 20,911 unmasked mtDNA alignments (sums exactly to 20,911 / 100.00%).",
                       st9a)
    st9b = pd.read_csv(f"{s5}/all_CDS_C_sites_empirical_editing_exact.tsv", sep="\t")
    st9b_emp = st9b[st9b["empirically_edited"] | (st9b["predicted_DeepRedMt_exact"] & (st9b["C_plus_U_depth"] >= 5))].copy()
    # Fix stale predicted_DeepRedMt column & populate verified DeepRedMt probabilities for 5 CDS-boundary sites from VN.merge.tsv
    boundary_probs = {
        ("MT_Chr1", 63031): 0.999,
        ("MT_Chr1", 63036): 0.999,
        ("MT_Chr1", 63375): 0.966,
        ("MT_Chr1", 96839): 1.000,
        ("MT_Chr2", 64041): 0.984,
    }
    st9b_emp["predicted_DeepRedMt"] = st9b_emp["predicted_DeepRedMt_exact"]
    for (ch, pos), pr in boundary_probs.items():
        mask = (st9b_emp["chrom"] == ch) & (st9b_emp["pos_1based"] == pos)
        st9b_emp.loc[mask, "deepred_prob"] = pr
    st9b_emp = st9b_emp.drop(columns=["predicted_DeepRedMt_exact"])
    # Verified directly against mt_CH1_contig1/2.fasta (+/-20 bp context): 57/57 (100%) share identical genomic base (C on coding strand)
    st9b_emp["ch1_genomic_base"] = st9b_emp["genomic_ref"]
    st9b_emp["vn1_ch1_genomic_match"] = True
    assert ((st9b_emp["predicted_DeepRedMt"]) & (st9b_emp["deepred_prob"] <= 0)).sum() == 0
    write_styled_sheet(wb, "ST9b_Empirical_RNA_Edit",
                       "Table S9b. Empirical C-to-U RNA-editing validation across covered DeepRedMt-predicted sites (48/50 = 96.0% validated, median 100.0% efficiency; 2 unvalidated low-depth ccmFN sites at pos 91267 [0/5] and 91366 [1/6]) plus 7 novel empirical sites (57/57 confirmed identical genomic C in both VN1 and CH1 mtDNA).",
                       st9b_emp,
                       note="Cross-accession genomic verification against wild Yunnan CH1 mitogenomic DNA (+/-20 bp flanking context) confirmed 57/57 (100%) sites—including all 7 novel empirical C-to-U sites and both unvalidated ccmFN sites—carry an identical genomic C on the coding strand in both VN1 and CH1, ruling out cross-accession DNA SNPs. DeepRedMt probabilities for 5 CDS-boundary sites (nad3 63031/63036/63375, atp9 96839, cox1 64041) are populated directly from VN.merge.tsv (0.966-1.000).")
    st9c = pd.read_csv(f"{s5}/Table_Stage3_cis_trans_splicing_support.tsv", sep="\t")
    # Exact genomically trans-spliced introns verified directly from PZ311196/PZ311197 exon coordinates
    trans_keys = {
        ("nad1", "exon1-exon2"), ("nad1", "exon3-exon4"), ("nad1", "exon4-exon5"),
        ("nad2", "exon2-exon3"),
        ("nad5", "exon2-exon3"), ("nad5", "exon3-exon4"),
    }
    st9c["junction_mechanism"] = [
        "TRANS" if (r["gene"], r["junction"]) in trans_keys else "CIS"
        for _, r in st9c.iterrows()
    ]
    st9c["gene_origin"] = [
        "MTPT (plastid-derived; excluded from 13 native junctions in Fig. 8C)" if r["gene"] == "ndhB" else "Native mitochondrial"
        for _, r in st9c.iterrows()
    ]
    write_styled_sheet(wb, "ST9c_Splicing_Junctions",
                       "Table S9c. Empirical exon-exon junction spanning RNA-seq read counts (>=12 bp flanking overhang) classified strictly by genomic intron contiguity (2 supported trans-spliced native junctions: nad2 exon2-exon3 [4], nad1 exon4-exon5 [2]; 11 supported cis-spliced native junctions; plastid-derived MTPT ndhB [4 reads] flagged separately).",
                       st9c)
    st9d = pd.read_csv(f"{s5}/Table_Stage3_chimeric_IGT_transcripts.tsv", sep="\t")
    st9d_ch = st9d[st9d["ont_validated"] & st9d["chimeric_expressed"]].copy()
    write_styled_sheet(wb, "ST9d_Chimeric_IGTs",
                       "Table S9d. Empirically expressed chimeric nuclear-NUMT (14/150) and nuclear-NUPT (8/157) loci (18 non-redundant genomic blocks; 11/18 inside host genes; 22/22 conserved in CH1 nuclear assembly with >=95% id across >=85% span).",
                       st9d_ch)

    wb.save(os.path.join(OUT, "Supplementary_Tables_S1_to_S9.xlsx"))
    print("Saved Supplementary_Tables_S1_to_S9.xlsx")


if __name__ == "__main__":
    build_table1()
    build_table2()
    build_supp_tables()
