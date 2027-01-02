#!/usr/bin/env python3
"""
Build a 100% Elsevier Genomics (ISSN 0888-7543; JIF 3.6; Hybrid $0) compliant submission package
directly from the verified single source of truth (build_dual_journal_packages.py), strictly
enforcing every rule in the official Guide for Authors:
  1. Single-column editable .docx, numbered sections (1., 2.1, 3.1, 4.1, 5.; Abstract unnumbered)
  2. Title page with LOWERCASE SUPERSCRIPT LETTERS (a-g) for affiliations, SINGLE corresponding author
     (Dr. Phuc-Loi Luu), full postal addresses + country, and NO Acknowledgments on Title Page
  3. Standalone Highlights_Genomics.docx (5 bullets, strictly <=85 characters each incl. spaces)
  4. Standalone Declaration_of_Competing_Interest_Genomics.docx (Elsevier mandatory upload item)
  5. Editable Word Tables (Table 1 & Table 2) with ZERO cell shading and ZERO vertical rules
  6. Exact mandatory Elsevier back-matter before References:
       - CRediT authorship contribution statement (per-author Elsevier format, all 12 authors)
       - Declaration of competing interest
       - Funding (exact verbatim Elsevier no-grant sentence)
       - Data availability (Option C repository links + accessions)
       - Declaration of generative AI and AI-assisted technologies in the manuscript preparation process
       - Acknowledgments (placed directly before References ONLY)
       - Appendix A. Supplementary data (Elsevier Supplementary Table S1-S9 / Fig. S1-S2 naming;
         zero Springer 'Online Resource' strings!)
  7. Tailored Cover_letter_Genomics.docx explicitly addressing Genomics' three scope guardrails:
       (i) NOT a simple single-organelle report (new hybrid 3-compartment genome + open Pixi pipeline),
       (ii) NOT differential-expression RNA-seq (qualitative post-transcriptional validation),
       (iii) Direct fit with Genomics' comparative plant mitogenomics & methodology scope.
"""

import os
import re
import sys
import shutil
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
SCRIPTS = f"{BASE}/revision_pipeline/publication_outputs/scripts"
sys.path.insert(0, SCRIPTS)
import build_dual_journal_packages as src

PUB = f"{BASE}/revision_pipeline/publication_outputs"
HP = f"{BASE}/HANDOVER_PACKAGE_TGG_Parashorea_chinensis"

ELSEVIER_JOURNALS = {
    "Genomics": {
        "name": "Genomics",
        "code": "Genomics",
        "out_dir": f"{PUB}/Submission_03_Genomics_Elsevier",
        "hp_dir": f"{HP}/01_Manuscript_Ready_to_Polish_and_Submit/Version_C_Genomics_Elsevier_LIVE",
        "salutation": "Dear Editors-in-Chief,\n*Genomics*",
        "scope_pitch": (
            "We carefully reviewed *Genomics*'s Aims and Scope—specifically noting that simple reports of single "
            "organelle genomes or public-data-only re-analyses are unsuitable—and designed this study specifically "
            "around **new matched three-compartment hybrid sequencing** (Oxford Nanopore V14 + Illumina PE150 for "
            "wild Vietnamese *Parashorea chinensis* VN1: 322.7 Mb nuclear genome with 97.5% BUSCO completeness, "
            "151,970 bp plastome, and 413,247 bp bipartite circular mitogenome) coupled with an **open-source, "
            "Pixi-locked computational validation framework** (https://github.com/huyha1314/P_chinensis_mitogenome). "
            "In addition, our competitive RNA-seq module performs qualitative post-transcriptional validation "
            "(cross-compartment read-fate masking, C-to-U RNA editing, exon–exon splicing, and chimeric nuclear–IGT "
            "junction detection) rather than differential expression testing."
        ),
    },
    "Gene": {
        "name": "Gene",
        "code": "Gene",
        "out_dir": f"{PUB}/Submission_04_Gene_Elsevier",
        "hp_dir": f"{HP}/01_Manuscript_Ready_to_Polish_and_Submit/Version_D_Gene_Elsevier_BACKUP",
        "salutation": "Dear Editors-in-Chief,\n*Gene*",
        "scope_pitch": (
            "We carefully reviewed *Gene*'s Aims and Scope—which welcomes plant, evolutionary, comparative, and "
            "computational genomics studies supported by compelling validation while discouraging purely descriptive "
            "organelle announcements—and designed this work around **new matched three-compartment hybrid sequencing** "
            "of wild Vietnamese *Parashorea chinensis* (VN1: 322.7 Mb nuclear genome [97.5% BUSCO], 151,970 bp "
            "plastome, and 413,247 bp bipartite circular mitogenome) combined with experimental *in-silico* "
            "downsampling, single-molecule repeat phasing, physical long-read junction validation, and empirical "
            "competitive RNA-seq validation of *in vivo* C-to-U editing, splicing, and chimeric nuclear–organellar "
            "co-transcription. All newly generated raw data, assemblies, and our open-source Pixi pipeline are "
            "deposited in public repositories owned/submitted by the authors (NCBI, Figshare, and GitHub)."
        ),
    },
}
for _cfg in ELSEVIER_JOURNALS.values():
    os.makedirs(_cfg["out_dir"], exist_ok=True)
    os.makedirs(_cfg["hp_dir"], exist_ok=True)


def set_elsevier_defaults(doc):
    for section in doc.sections:
        section.top_margin = Inches(1.0)
        section.bottom_margin = Inches(1.0)
        section.left_margin = Inches(1.0)
        section.right_margin = Inches(1.0)
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.paragraph_format.line_spacing = 1.5
    normal.paragraph_format.space_after = Pt(6)


def add_heading_els(doc, text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14 if level == 1 else 10)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    run = p.add_run(text)
    run.font.name = "Times New Roman"
    if level == 1:
        run.bold = True
        run.font.size = Pt(12.5)
        run.font.color.rgb = RGBColor(0x00, 0x00, 0x00)
    else:
        run.bold = True
        run.italic = (level >= 3)
        run.font.size = Pt(11.5 if level == 2 else 11)
        run.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
    return p


def set_three_line_table_borders(table):
    """Strict Elsevier Genomics rule: NO vertical rules and NO shading within table cells!"""
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for side, val, sz, col in [
        ("top", "single", "12", "000000"),
        ("bottom", "single", "12", "000000"),
        ("insideH", "none", "0", "auto"),
        ("left", "none", "0", "auto"),
        ("right", "none", "0", "auto"),
        ("insideV", "none", "0", "auto"),
    ]:
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:val"), val)
        el.set(qn("w:sz"), sz)
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), col)
        borders.append(el)
    tblPr.append(borders)


def set_row_bottom_border(row, sz="6", col="000000"):
    for cell in row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcBorders = OxmlElement("w:tcBorders")
        bot = OxmlElement("w:bottom")
        bot.set(qn("w:val"), "single")
        bot.set(qn("w:sz"), sz)
        bot.set(qn("w:space"), "0")
        bot.set(qn("w:color"), col)
        tcBorders.append(bot)
        tcPr.append(tcBorders)


def add_elsevier_word_table(doc, caption, headers, rows, note):
    """Elsevier Genomics-compliant editable table: zero vertical rules, zero cell shading."""
    src.add_rich_paragraph(doc, caption, font_size=10, space_before=10, space_after=4)
    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.autofit = True
    set_three_line_table_borders(tbl)
    col_widths = [Inches(1.65), Inches(1.95), Inches(1.45), Inches(1.45)]
    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    set_row_bottom_border(hdr_row, sz="8", col="000000")
    for j, h in enumerate(headers):
        cell = hdr_row.cells[j]
        cell.width = col_widths[j]
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.line_spacing = 1.15
        run = p.add_run(h)
        run.bold = True
        run.font.name = "Times New Roman"
        run.font.size = Pt(9)
    for i, rdata in enumerate(rows):
        row = tbl.rows[i + 1]
        for j, val in enumerate(rdata):
            cell = row.cells[j]
            cell.width = col_widths[j]
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.line_spacing = 1.15
            run = p.add_run(val)
            run.bold = (j == 0)
            run.font.name = "Times New Roman"
            run.font.size = Pt(8.5)
    # Clean horizontal light divider on bottom is handled by tblBorders bottom=12
    src.add_rich_paragraph(doc, note, italic=True, font_size=8.5, space_before=4, space_after=10)


def convert_online_resources_to_elsevier(text):
    """Replace Springer 'Online Resource N' citations with Elsevier 'Supplementary ...' citations."""
    text = text.replace("Online Resource 1, Tables S1 and S3", "Supplementary Tables S1 and S3")
    text = text.replace("Online Resource 1, Table S", "Supplementary Table S")
    text = text.replace("Online Resource 2, Fig. S1C", "Supplementary Fig. S1C")
    text = text.replace("Online Resource 3, Fig. S2A", "Supplementary Fig. S2A")
    text = text.replace("Online Resource 3, Fig. S2", "Supplementary Fig. S2")
    text = re.sub(r"\bTable S(\d)", r"Supplementary Table S\1", text)
    text = text.replace("Supplementary Supplementary Table", "Supplementary Table")
    text = re.sub(r"\bTables S(\d)", r"Supplementary Tables S\1", text)
    text = text.replace("Supplementary Supplementary Tables", "Supplementary Tables")
    text = re.sub(r"(?<!Supplementary )Fig\. S(\d)", r"Supplementary Fig. S\1", text)
    return text


GENOMICS_TITLE = (
    "Competitive three-compartment validation resolves bipartite mitogenome recombination, "
    "intracellular gene transfer artifacts, and RNA editing in *Parashorea chinensis*"
)

GENOMICS_HIGHLIGHTS = [
    "Matched nuclear, plastid, and bipartite mitogenome assembly for Parashorea chinensis",
    "Organellar depletion (<=50x) reproduces CH2 open linear Chr1 graph in 3/3 runs",
    "Single-molecule phasing resolves 90 kb REP_001 inversion shift (2.2% vs 99-100%)",
    "2D Nanopore bridge gate verifies 307/316 nuclear transfers and catches 105 kb error",
    "Competitive RNA-seq removes 77.8% noise, validating 48/50 edits and 13 splices",
]

# Elsevier per-author CRediT statement (all 12 authors, exact 14-role taxonomy!)
ELSEVIER_CREDIT = (
    "**Thi Thai Ha Dang:** Conceptualization, Methodology, Writing – review & editing. "
    "**Gia-Huy Ha:** Conceptualization, Methodology, Software, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. "
    "**Dai-Phu Ngo:** Methodology, Validation, Writing – review & editing. "
    "**Duc-Phuc Tran:** Methodology, Validation, Writing – review & editing. "
    "**Quang-Khai Nguyen:** Software, Formal analysis, Visualization, Writing – original draft, Writing – review & editing. "
    "**Thu Ngan Thi Ngo:** Validation, Writing – review & editing. "
    "**Hoang Nguyen Bui:** Investigation, Writing – review & editing. "
    "**Duc Thang Tran:** Investigation, Writing – review & editing. "
    "**Van Hung Hoang:** Resources, Writing – review & editing. "
    "**Thi Thanh Huong Le:** Resources, Writing – review & editing. "
    "**Phu Hung Nguyen:** Conceptualization, Methodology, Supervision, Writing – review & editing. "
    "**Phuc-Loi Luu:** Conceptualization, Methodology, Formal analysis, Supervision, Writing – original draft, Writing – review & editing."
)

ELSEVIER_COI = (
    "The authors declare that they have no known competing financial interests or personal "
    "relationships that could have appeared to influence the work reported in this paper."
)

ELSEVIER_FUNDING = (
    "This research did not receive any specific grant from funding agencies in the public, "
    "commercial, or not-for-profit sectors."
)

ELSEVIER_GENAI = (
    "During the preparation of this work the authors used large language model-assisted tools "
    "strictly for language polishing, formatting, and bioinformatics workflow structuring. "
    "After using these tools, the authors independently executed all analyses, verified all "
    "analytical outputs, statistical tests, figures, and biological interpretations, reviewed "
    "and edited the content as needed, and take full responsibility for the content of the "
    "published article."
)


def build_highlights(cfg):
    doc = Document()
    set_elsevier_defaults(doc)
    add_heading_els(doc, "Highlights", level=1)
    for idx, h in enumerate(GENOMICS_HIGHLIGHTS, 1):
        n_ch = len(h)
        assert n_ch <= 85, f"Highlight {idx} exceeds 85 chars ({n_ch}): {h}"
        p = doc.add_paragraph(style="List Bullet")
        p.paragraph_format.space_after = Pt(4)
        p.paragraph_format.line_spacing = 1.3
        run = p.add_run(h)
        run.font.name = "Times New Roman"
        run.font.size = Pt(11)
        if cfg["code"] == "Genomics":
            print(f"  Highlight {idx} ({n_ch:2d}/85 chars): {h}")
    out_p = os.path.join(cfg["out_dir"], f"Highlights_{cfg['code']}.docx")
    doc.save(out_p)
    return out_p


def build_coi_standalone(cfg):
    doc = Document()
    set_elsevier_defaults(doc)
    add_heading_els(doc, "Declaration of Interests", level=1)
    src.add_rich_paragraph(doc, f"**Manuscript title:** {GENOMICS_TITLE}", space_after=8)
    src.add_rich_paragraph(doc, "☑ " + ELSEVIER_COI, space_after=8)
    src.add_rich_paragraph(
        doc,
        "Submitted on behalf of all authors (Thi Thai Ha Dang, Gia-Huy Ha, Dai-Phu Ngo, Duc-Phuc Tran, "
        "Quang-Khai Nguyen, Thu Ngan Thi Ngo, Hoang Nguyen Bui, Duc Thang Tran, Van Hung Hoang, "
        "Thi Thanh Huong Le, Phu Hung Nguyen, and Phuc-Loi Luu).",
        italic=True, font_size=10, space_after=4
    )
    out_p = os.path.join(cfg["out_dir"], f"Declaration_of_Competing_Interest_{cfg['code']}.docx")
    doc.save(out_p)
    return out_p


def build_title_page_genomics(cfg):
    """Strict Elsevier Title Page: lowercase letters a-g, SINGLE corresponding author, NO Acknowledgments!"""
    doc = Document()
    set_elsevier_defaults(doc)
    src.add_rich_paragraph(doc, GENOMICS_TITLE, bold=True, font_size=14, space_after=10)
    src.add_rich_paragraph(
        doc,
        "Thi Thai Ha Dang^a,1^, Gia-Huy Ha^b,1^, Dai-Phu Ngo^b^, Duc-Phuc Tran^c^, Quang-Khai Nguyen^b^, "
        "Thu Ngan Thi Ngo^d^, Hoang Nguyen Bui^e^, Duc Thang Tran^e^, Van Hung Hoang^f^, "
        "Thi Thanh Huong Le^f^, Phu Hung Nguyen^f^, Phuc-Loi Luu^g,\\*^",
        font_size=11, space_after=10
    )

    affs = [
        "^a^ International School, Thai Nguyen University, Tan Thinh Ward, Thai Nguyen City, Thai Nguyen Province, Vietnam",
        "^b^ Precision Gene Joint Stock Company, 592/1B Lac Long Quan Street, Ho Chi Minh City, Vietnam",
        "^c^ Nong Lam University, Linh Trung Ward, Thu Duc City, Ho Chi Minh City, Vietnam",
        "^d^ Dong Thap University, 783 Pham Huu Lau Street, Cao Lanh City, Dong Thap Province, Vietnam",
        "^e^ Vietnam Petroleum Institute Branch – Center for Research and Development of Petroleum Safety and Environment, Ho Chi Minh City, Vietnam",
        "^f^ Institute for Excellence in Education and Research, Thai Nguyen University, Tan Thinh Ward, Thai Nguyen City, Thai Nguyen Province, Vietnam",
        "^g^ Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, 01 Ly Thuong Kiet Street, Tan Son Nhat Ward, Ho Chi Minh City, Vietnam",
    ]
    for a in affs:
        src.add_rich_paragraph(doc, a, font_size=10, space_after=3)

    src.add_rich_paragraph(
        doc,
        "^1^These authors contributed equally to this work.",
        italic=True, font_size=10, space_before=6, space_after=4
    )
    src.add_rich_paragraph(
        doc,
        "^\\*^Corresponding author: Dr. Phuc-Loi Luu, Institute for Applied Research in Health Sciences and Aging (ARiHA), "
        "Thong Nhat Hospital, 01 Ly Thuong Kiet Street, Tan Son Nhat Ward, Ho Chi Minh City, Vietnam. "
        "Tel.: +84 28 3869 0277; Fax: +84 28 3865 6715. E-mail address: loilp@bvtn.org.vn",
        font_size=10, space_after=8
    )

    add_heading_els(doc, "Author ORCID iDs", level=2)
    for o in [
        "Gia-Huy Ha: https://orcid.org/0009-0000-1621-4554",
        "Dai-Phu Ngo: https://orcid.org/0009-0000-1027-939X",
        "Quang-Khai Nguyen: https://orcid.org/0009-0003-4884-1722",
        "Thu Ngan Thi Ngo: https://orcid.org/0009-0009-4859-9482",
        "Phu Hung Nguyen: https://orcid.org/0009-0004-3130-6405",
        "Phuc-Loi Luu: https://orcid.org/0000-0001-8045-718X",
    ]:
        src.add_rich_paragraph(doc, o, font_size=10, space_after=2)

    out_p = os.path.join(cfg["out_dir"], f"Title_page_{cfg['code']}.docx")
    doc.save(out_p)
    return out_p


def build_cover_letter_genomics(cfg):
    doc = Document()
    set_elsevier_defaults(doc)
    for section in doc.sections:
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)

    src.add_rich_paragraph(doc, "January 2, 2027", font_size=10.5, space_after=6)
    src.add_rich_paragraph(doc, cfg["salutation"], font_size=10.5, space_after=6)
    src.add_rich_paragraph(
        doc,
        f"We are pleased to submit our original Research Article entitled \"**{GENOMICS_TITLE}**\" for "
        f"consideration in *{cfg['name']}*.",
        font_size=10.5, space_after=6
    )
    src.add_rich_paragraph(doc, cfg["scope_pitch"], font_size=10, space_after=6)
    src.add_rich_paragraph(doc, "Our study delivers four generalizable methodological and comparative-genomics advances:", font_size=10, space_after=3)

    bullets = [
        "**1. Experimental proof that organellar depletion mimics linear chromosomes:** Auditing 124.89 Gb of public CH2 PacBio CLR data exposed extreme technical depletion (0.0117% genuine mtDNA; 23× median), and controlled VN1 ONT downsampling (150× to 15×; 15 assemblies) reproduced CH2's exact \"1-circle + 1-linear\" graph in 3/3 replicates at ≤50×.",
        "**2. Single-molecule phasing of repeat-mediated substoichiometric shifting:** ZMW-deduplicated and NUMT-deconvolved phasing across inverted repeat REP_001 (505 bp) proved that wild Vietnam VN1 (99.13% REC) and *ex-situ* Hainan CH2 (100.0% REC; 18 unique ZMWs) share the predominant 90 kb inverted conformation opposite wild Yunnan CH1 (2.22% REC), alongside four conserved minor active repeats.",
        "**3. 2D ONT physical IGT gate and competitive three-compartment RNA-seq masking:** Our ONT bridge-and-depth gate verified 157 NUPTs and 150 NUMTs while exposing a 105.3 kb mis-scaffolded Chr3 nuclear artifact absent from CH1. Competitive RNA-seq masking (21.62M pairs) proved 77.8% of unmasked mtDNA RNA alignments represent plastid, nuclear, or ambiguous reads, empirically validated 48/50 covered C-to-U edits (96.0%) plus seven DNA-verified novel edits (57/57 identical genomic C in VN1 and CH1) and 13 splice junctions (2 trans, 11 cis), and resolved 18 chimeric nuclear–IGT loci (22/22 conserved in CH1).",
        "**4. Multi-matrix phylogenomics and RNA-edit-controlled selection analysis:** A curated 69-gene plastid CDS phylogeny achieved 100% concordance with the nuclear species tree across Dipterocarpoideae, while four mitochondrial matrices, AU tests, gCF/sCF mapping, RNA-edit-masked *dN/dS*, and BH-FDR HyPhy MEME (0/10,112 codons significant) confirmed pervasive purifying constraint.",
    ]
    for b in bullets:
        p = src.add_rich_paragraph(doc, b, font_size=9.8, space_after=3)
        p.paragraph_format.line_spacing = 1.22

    src.add_rich_paragraph(
        doc,
        "All raw reads, assemblies, annotations, and our Pixi-locked pipeline are deposited in NCBI "
        "(PRJNA1448797: SRR37932704–SRR37932705; JBXGQC000000000; PZ311195–PZ311197), Figshare "
        "(https://doi.org/10.6084/m9.figshare.31938579), and GitHub. This manuscript is original, "
        "unpublished, not under consideration elsewhere, approved by all 12 authors, and free of "
        "competing interests.",
        font_size=9.8, space_before=4, space_after=6
    )
    src.add_rich_paragraph(
        doc,
        "Sincerely,\n**Dr. Phuc-Loi Luu** (Corresponding Author, on behalf of all co-authors)\n"
        "Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, "
        "Ho Chi Minh City, Vietnam | Email: loilp@bvtn.org.vn",
        font_size=10, space_after=2
    )

    out_p = os.path.join(cfg["out_dir"], f"Cover_letter_{cfg['code']}.docx")
    doc.save(out_p)
    wc = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Cover letter = {wc} words (~1 page)")
    return out_p


def build_standalone_elsevier_tables(cfg):
    t1_doc = Document()
    set_elsevier_defaults(t1_doc)
    add_elsevier_word_table(
        t1_doc,
        "**Table 1.** Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped sequencing depths of analyzed *Parashorea chinensis* accessions.",
        src.TABLE1_HEADERS, src.TABLE1_ROWS, convert_online_resources_to_elsevier(src.TABLE1_NOTE)
    )
    p1 = os.path.join(cfg["out_dir"], f"Table_1_Provenance_and_Sequencing_{cfg['code']}.docx")
    t1_doc.save(p1)

    t2_doc = Document()
    set_elsevier_defaults(t2_doc)
    add_elsevier_word_table(
        t2_doc,
        "**Table 2.** Reconciled assembly metrics, topology, predominant *in vivo* conformation vs. deposited coordinate path, and standardized gene classification across *Parashorea chinensis* mitogenomes.",
        src.TABLE2_HEADERS, src.TABLE2_ROWS, convert_online_resources_to_elsevier(src.TABLE2_NOTE)
    )
    p2 = os.path.join(cfg["out_dir"], f"Table_2_Mitogenome_Comparison_{cfg['code']}.docx")
    t2_doc.save(p2)
    return p1, p2


def build_main_manuscript_genomics(cfg):
    """Extract verified paragraphs from FIG manuscript source and apply exact Elsevier Genomics structure & numbering."""
    fig_src = os.path.join(src.FIG_DIR, "Main_manuscript_FIG.docx")
    assert os.path.exists(fig_src), "Run build_dual_journal_packages.py first!"
    in_doc = Document(fig_src)

    # Map every heading cleanly into numbered Elsevier Genomics hierarchy!
    heading_map = {
        "Introduction": ("1. Introduction", 1),
        "Materials and Methods": ("2. Materials and methods", 1),
        "Plant Material, Sequencing, and Comparative Datasets": ("2.1. Plant material, sequencing, and comparative datasets", 2),
        "Three-Compartment Assembly, Competitive Depth Profiling, and Standardized Annotation": ("2.2. Three-compartment assembly, competitive depth profiling, and standardized annotation", 2),
        "In-Silico ONT Downsampling Benchmark": ("2.3. In-silico ONT downsampling benchmark", 2),
        "Oriented Synteny, Three-Accession Single-Molecule Recombination, and Competitive Heteroplasmy": ("2.4. Oriented synteny, three-accession single-molecule recombination, and competitive heteroplasmy", 2),
        "Three-Compartment Phylogenomics, Concordance Factors, RNA Editing, and Selection Analysis": ("2.5. Three-compartment phylogenomics, concordance factors, RNA editing, and selection analysis", 2),
        "Deduplicated Three-Compartment IGT Atlas and Physical ONT Junction Validation": ("2.6. Deduplicated three-compartment IGT atlas and physical ONT junction validation", 2),
        "Competitive Three-Compartment RNA-seq Validation": ("2.7. Competitive three-compartment RNA-seq validation", 2),
        "Results": ("3. Results", 1),
        "Conserved Bipartite Mitogenome Architecture and Standardized Gene Repertoire": ("3.1. Conserved bipartite mitogenome architecture and standardized gene repertoire", 2),
        "Organellar Depletion Explains CH2's Open Assembly Graph": ("3.2. Organellar depletion explains CH2's open assembly graph", 2),
        "Intraspecific Collinearity and Single-Molecule Substoichiometric Shifting": ("3.3. Intraspecific collinearity and single-molecule substoichiometric shifting", 2),
        "Nuclear–Plastid Concordance Versus Localized Mitochondrial Discordance": ("3.4. Nuclear–plastid concordance versus localized mitochondrial discordance", 2),
        "Physically Validated Three-Compartment IGT Atlas and Artifact Detection": ("3.5. Physically validated three-compartment IGT atlas and artifact detection", 2),
        "C-to-U RNA Editing and Pervasive Purifying Selection": ("3.6. C-to-U RNA editing and pervasive purifying selection", 2),
        "Empirical RNA-seq Masking Gate, In Vivo RNA Editing, Trans-Splicing, and Chimeric Nuclear–IGT Co-Transcription": ("3.7. Empirical RNA-seq masking gate, in vivo RNA editing, trans-splicing, and chimeric nuclear–IGT co-transcription", 2),
        "Discussion": ("4. Discussion", 1),
        "Why Organellar Depletion Mimics Linear Chromosomes in Tree WGS Datasets": ("4.1. Why organellar depletion mimics linear chromosomes in tree WGS datasets", 2),
        "Repeat-Mediated Substoichiometric Shifting Shapes Intraspecific Plasticity": ("4.2. Repeat-mediated substoichiometric shifting shapes intraspecific plasticity", 2),
        "Explaining Cytonuclear Concordance, Mitochondrial Discordance, and Purifying Constraint": ("4.3. Explaining cytonuclear concordance, mitochondrial discordance, and purifying constraint", 2),
        "Physical Long-Read Validation and Competitive RNA-seq Safeguard IGT and Transcriptomic Interpretation": ("4.4. Physical long-read validation and competitive RNA-seq safeguard IGT and transcriptomic interpretation", 2),
        "Conclusions": ("5. Conclusions", 1),
    }

    doc = Document()
    set_elsevier_defaults(doc)
    src.add_page_number_footer(doc)

    # Integrated single-blind title block (cleanly matching Title_page_Genomics.docx, NO Acknowledgments!)
    src.add_rich_paragraph(doc, GENOMICS_TITLE, bold=True, font_size=14, space_after=8)
    src.add_rich_paragraph(
        doc,
        "Thi Thai Ha Dang^a,1^, Gia-Huy Ha^b,1^, Dai-Phu Ngo^b^, Duc-Phuc Tran^c^, Quang-Khai Nguyen^b^, "
        "Thu Ngan Thi Ngo^d^, Hoang Nguyen Bui^e^, Duc Thang Tran^e^, Van Hung Hoang^f^, "
        "Thi Thanh Huong Le^f^, Phu Hung Nguyen^f^, Phuc-Loi Luu^g,\\*^",
        font_size=10.5, space_after=6
    )
    src.add_rich_paragraph(
        doc,
        "^a^International School, Thai Nguyen University, Thai Nguyen, Vietnam; "
        "^b^Precision Gene Joint Stock Company, Ho Chi Minh City, Vietnam; "
        "^c^Nong Lam University, Ho Chi Minh City, Vietnam; "
        "^d^Dong Thap University, Dong Thap, Vietnam; "
        "^e^Vietnam Petroleum Institute Branch – Center for Research and Development of Petroleum Safety and Environment, Ho Chi Minh City, Vietnam; "
        "^f^Institute for Excellence in Education and Research, Thai Nguyen University, Thai Nguyen, Vietnam; "
        "^g^Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, Ho Chi Minh City, Vietnam. "
        "^1^Equal contribution. ^\\*^Corresponding author: loilp@bvtn.org.vn",
        italic=True, font_size=9.5, space_after=10
    )

    # Unnumbered Abstract (strictly <=250 words) & Keywords (1-7)
    abs_text = src.JOURNAL_CONFIGS["FIG"]["abstract"]
    abs_wc = len(re.sub(r"\*|\^|\{sub:|\}", "", abs_text).split())
    assert abs_wc <= 250, f"Genomics Abstract exceeds 250 words ({abs_wc})"
    add_heading_els(doc, "Abstract", level=1)
    src.add_rich_paragraph(doc, abs_text, space_after=8)
    src.add_rich_paragraph(doc, "**Keywords:** " + "; ".join(src.JOURNAL_CONFIGS["FIG"]["keywords"]), space_after=12)

    # Copy body paragraphs (Introduction through Conclusions) preserving exact run formatting (italics/sup/sub)!
    in_body = False
    for p_in in in_doc.paragraphs:
        txt = p_in.text.strip()
        if not txt:
            continue
        if txt == "Introduction":
            in_body = True
        if txt == "Statements and Declarations":
            break
        if not in_body:
            continue
        if txt in heading_map:
            h_txt, lvl = heading_map[txt]
            add_heading_els(doc, h_txt, level=lvl)
        else:
            p_out = doc.add_paragraph()
            p_out.paragraph_format.space_after = Pt(6)
            p_out.paragraph_format.line_spacing = 1.5
            # Copy exact runs while substituting Springer 'Online Resource' -> Elsevier 'Supplementary'
            for r in p_in.runs:
                r_txt = convert_online_resources_to_elsevier(r.text)
                nr = p_out.add_run(r_txt)
                nr.bold = r.bold
                nr.italic = r.italic
                nr.font.superscript = r.font.superscript
                nr.font.subscript = r.font.subscript
                nr.font.name = "Times New Roman"
                nr.font.size = Pt(11)

    # MANDATORY ELSEVIER GENOMICS BACK-MATTER (STRICT ORDER BEFORE REFERENCES!)
    add_heading_els(doc, "CRediT authorship contribution statement", level=1)
    src.add_rich_paragraph(doc, ELSEVIER_CREDIT, space_after=6)

    add_heading_els(doc, "Declaration of competing interest", level=1)
    src.add_rich_paragraph(doc, ELSEVIER_COI, space_after=6)

    add_heading_els(doc, "Funding", level=1)
    src.add_rich_paragraph(doc, ELSEVIER_FUNDING, space_after=6)

    add_heading_els(doc, "Ethical statement", level=1)
    src.add_rich_paragraph(doc, src.ETHICAL_TEXT, space_after=6)

    add_heading_els(doc, "Data availability", level=1)
    src.add_rich_paragraph(
        doc,
        "Raw VN1 sequencing reads are deposited in the NCBI Sequence Read Archive under BioProject PRJNA1448797 "
        "(SRR37932704 for Oxford Nanopore V14; SRR37932705 for Illumina PE150); the unfiltered baseline nuclear "
        "WGS assembly used for 2D ONT artifact benchmarking is available at DDBJ/ENA/GenBank under JBXGQC000000000 "
        "(version JBXGQC010000000); finalized VN1 plastid and mitochondrial assemblies are deposited under GenBank "
        "PZ311195 and PZ311196–PZ311197, respectively. Public CH1 and CH2 reads were obtained from CNGBdb "
        "(CNP0002104; RNA-seq run CNR0420056) and NCBI SRA (PRJNA1056647: SRR27435950, SRR27435961, SRR27435972). "
        "Comparative mitogenomes (including the predominant *in vivo* REC-oriented VN1 Chr1 FASTA), Bandage graphs, "
        "GFF3 annotations, and supplementary tables are archived on Figshare (https://doi.org/10.6084/m9.figshare.31938579), "
        "and the complete Pixi-locked pipeline is publicly available at https://github.com/huyha1314/P_chinensis_mitogenome.",
        space_after=6
    )

    add_heading_els(doc, "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process", level=1)
    src.add_rich_paragraph(doc, ELSEVIER_GENAI, space_after=6)

    # Acknowledgments MUST appear directly before References (and NOWHERE else!)
    add_heading_els(doc, "Acknowledgments", level=1)
    src.add_rich_paragraph(doc, src.ACK_TEXT, space_after=8)

    # REFERENCES (Elsevier format-free initial submission: clean consistent author-year with full DOIs)
    add_heading_els(doc, "References", level=1)
    for r in src.REFS:
        p = src.add_rich_paragraph(doc, r, font_size=9.5, space_after=3)
        p.paragraph_format.left_indent = Inches(0.35)
        p.paragraph_format.first_line_indent = Inches(-0.35)
        p.paragraph_format.line_spacing = 1.2

    # APPENDIX A. SUPPLEMENTARY DATA (Elsevier standard naming!)
    add_heading_els(doc, "Appendix A. Supplementary data", level=1)
    supp_els = [
        "**Supplementary Data 1 (Supplementary_Tables_S1_to_S9.xlsx).** Multi-sheet Excel workbook containing Supplementary Tables S1–S9 (15 sheets): standardized feature classification across VN1, CH1, and CH2 (Table S1), VN1 repeat inventory and three-accession single-molecule *in vivo* recombination stoichiometry with ZMW deduplication for CH2 (Tables S2a–b), deduplicated and ONT-validated MTPT/NUPT/NUMT atlases flagging unvalidated NUMT_block_051 (Tables S3–S5), MG94 *dN/dS* with RNA-edit-masked sensitivity diagnostics, HyPhy MEME BH-FDR results, and DeepRedMt C-to-U editing counts across all 36 intact PCGs (Tables S6a–c), VN1 ONT downsampling benchmark (Table S7), locked software versions (Table S8), and competitive three-compartment RNA-seq masking, empirical editing with CH1 genomic verification, cis-/trans-splicing, and chimeric nuclear–IGT loci (Tables S9a–d).",
        "**Supplementary Fig. S1 (Fig_S1_Coverage_and_Repeat_Reads.pdf).** **Competitive Illumina coverage uniformity across VN1 mitogenome chromosomes and per-repeat ONT spanning read counts.** **A** Chromosome 1 (242.4 kb; blue) competitive Illumina read depth (mapping quality [MAPQ] ≥ 30; 1 kb windows), highlighting the grey-shaded ~105.3 kb multi-mapping dip caused by the unvalidated Chr3 scaffolding artifact NUMT_block_051 (0 ONT bridging junctions). **B** Chromosome 2 (170.8 kb; gold, matching Fig. 7A) competitive Illumina depth (MAPQ ≥ 30; uniform mean 634.3×, coefficient of variation [CV] = 24.3%). **C** Unambiguous spanning VN1 Oxford Nanopore Technologies (ONT) read counts (≥200 bp unique flanking overhang) partitioned into reference conformation (REF1 + REF2, light blue) versus recombined conformation (REC1 + REC2, orange) across all 11 repeats ≥100 bp (Y-axis labels specify repeat length and orientation: inv. = inverted, dir. = direct).",
        "**Supplementary Fig. S2 (Fig_S2_Mito_16Taxa_gCF_sCF.pdf).** **Full 16-taxon Dipterocarpoideae mitochondrial M2 phylogeny and nuclear species tree annotated with concordance factors (including *Dipterocarpus zeylanicus*).** **A** 16-taxon codon-partitioned mitochondrial nucleotide tree (M2; 33 orthologous intact native protein-coding genes [PCGs], 147 parsimony-informative [inf.] sites); blue node boxes report ultrafast bootstrap / gene concordance factor / site concordance factor (UFBoot / gCF / sCF, %). **B** 16-taxon nuclear single-copy ortholog species topology with mitochondrial gCF / sCF (%) mapped onto internal branches in red boxes (Approximately Unbiased [AU] topology test *p* = 2.6 × 10^-117^). Tip colors denote *Parashorea chinensis* accessions (orange: VN1, CH1, CH2) and strongly discordant taxa (magenta: *Hopea mollissima* and *Dipterocarpus zeylanicus*).",
    ]
    for s in supp_els:
        src.add_rich_paragraph(doc, s, font_size=10, space_after=4)

    # FIGURE CAPTIONS (Copied cleanly from our upgraded Cover-the-Text captions with Elsevier Supplementary naming!)
    add_heading_els(doc, "Figure Captions", level=1)
    in_cap = False
    for p_in in in_doc.paragraphs:
        t = p_in.text.strip()
        if t == "Figure Captions":
            in_cap = True
            continue
        if t == "Supplementary Information (Online Resources)":
            break
        if in_cap and t:
            p_out = doc.add_paragraph()
            p_out.paragraph_format.space_after = Pt(5)
            p_out.paragraph_format.line_spacing = 1.4
            for r in p_in.runs:
                r_txt = convert_online_resources_to_elsevier(r.text)
                nr = p_out.add_run(r_txt)
                nr.bold = r.bold
                nr.italic = r.italic
                nr.font.superscript = r.font.superscript
                nr.font.subscript = r.font.subscript
                nr.font.name = "Times New Roman"
                nr.font.size = Pt(10)
            # Ensure clean trailing period for Elsevier captions
            if p_out.runs and not p_out.text.rstrip().endswith("."):
                r_dot = p_out.add_run(".")
                r_dot.font.name = "Times New Roman"
                r_dot.font.size = Pt(10)

    # EDITABLE THREE-LINE TABLES AT END OF MANUSCRIPT (ZERO SHADING, ZERO VERTICAL RULES!)
    doc.add_page_break()
    add_heading_els(doc, "Tables", level=1)
    add_elsevier_word_table(
        doc,
        "**Table 1.** Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped sequencing depths of analyzed *Parashorea chinensis* accessions.",
        src.TABLE1_HEADERS, src.TABLE1_ROWS, convert_online_resources_to_elsevier(src.TABLE1_NOTE)
    )
    add_elsevier_word_table(
        doc,
        "**Table 2.** Reconciled assembly metrics, topology, predominant *in vivo* conformation vs. deposited coordinate path, and standardized gene classification across *Parashorea chinensis* mitogenomes.",
        src.TABLE2_HEADERS, src.TABLE2_ROWS, convert_online_resources_to_elsevier(src.TABLE2_NOTE)
    )

    out_p = os.path.join(cfg["out_dir"], f"Main_manuscript_{cfg['code']}.docx")
    doc.save(out_p)
    w_count = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Saved {out_p} | Abstract = {abs_wc} words | Tables = {len(doc.tables)} | Total = {w_count} words")
    return out_p


def qc_elsevier_package(cfg):
    code = cfg["code"]
    od = cfg["out_dir"]
    ms_p = os.path.join(od, f"Main_manuscript_{code}.docx")
    tp_p = os.path.join(od, f"Title_page_{code}.docx")
    hl_p = os.path.join(od, f"Highlights_{code}.docx")
    cl_p = os.path.join(od, f"Cover_letter_{code}.docx")
    coi_p = os.path.join(od, f"Declaration_of_Competing_Interest_{code}.docx")

    # 1. Main manuscript checks
    doc = Document(ms_p)
    full = "\n".join(p.text for p in doc.paragraphs)
    for bad in ["**", "{sub:", "`", "Online Resource", "[Insert", "[insert", "Tree Genetics & Genomes"]:
        assert bad not in full, f"QC FAIL in Main_manuscript_{code}.docx: found forbidden token {bad!r}"
    for req in [
        "1. Introduction", "2. Materials and methods", "3. Results", "4. Discussion", "5. Conclusions",
        "CRediT authorship contribution statement", "Declaration of competing interest",
        "This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process",
        "Acknowledgments", "Appendix A. Supplementary data", "Thu Ngan Thi Ngo",
    ]:
        assert req in full, f"QC FAIL: missing mandatory {code} section/text {req!r}"

    ack_idx = full.index("Acknowledgments")
    ref_idx = full.index("\nReferences\n")
    assert ack_idx < ref_idx and (ref_idx - ack_idx) < 400, f"QC FAIL ({code}): Acknowledgments not immediately before References!"

    assert len(doc.tables) == 2
    for ti, tbl in enumerate(doc.tables, 1):
        assert "w:shd" not in tbl._tbl.xml, f"QC FAIL ({code}): Table {ti} contains cell shading!"

    body_pre_cap = full.split("Figure Captions")[0].split("Appendix A. Supplementary data")[0]
    main_s, supp_s = [], []
    for m in re.finditer(r"Fig\.\s*(S?\d+)", body_pre_cap):
        tok = m.group(1)
        if tok.startswith("S"):
            if tok not in supp_s: supp_s.append(tok)
        else:
            if tok not in main_s: main_s.append(tok)
    assert main_s == [str(k) for k in range(1, 9)], f"QC FAIL ({code}): main Fig order {main_s}"
    assert supp_s == ["S1", "S2"], f"QC FAIL ({code}): supp Fig order {supp_s}"

    tp_txt = "\n".join(p.text for p in Document(tp_p).paragraphs)
    assert "Acknowledgments" not in tp_txt, f"QC FAIL ({code}): Acknowledgments must NOT appear on Title Page!"
    assert "Dong Thap University" in tp_txt and "Thu Ngan Thi Ngo" in tp_txt
    assert "Corresponding author: Dr. Phuc-Loi Luu" in tp_txt

    hl_paras = [p.text.strip() for p in Document(hl_p).paragraphs if p.text.strip() and p.text.strip() != "Highlights"]
    assert 3 <= len(hl_paras) <= 5
    for h in hl_paras:
        assert len(h) <= 85, f"QC FAIL ({code}): Highlight > 85 chars ({len(h)}): {h}"

    for path in (cl_p, coi_p):
        t = "\n".join(p.text for p in Document(path).paragraphs)
        assert "**" not in t and "`" not in t

    print(f"  [QC PASS] {code} (Elsevier) -> Main, Title Page, Highlights (<=85ch), COI, Cover Letter, 3-line shade-free tables, Fig 1-8 order 100% VERIFIED!")


def main():
    for cfg in ELSEVIER_JOURNALS.values():
        build_highlights(cfg)
        build_coi_standalone(cfg)
        build_title_page_genomics(cfg)
        build_cover_letter_genomics(cfg)
        build_standalone_elsevier_tables(cfg)
        build_main_manuscript_genomics(cfg)
        qc_elsevier_package(cfg)
        for fn in os.listdir(cfg["out_dir"]):
            shutil.copy2(os.path.join(cfg["out_dir"], fn), os.path.join(cfg["hp_dir"], fn))
        print(f"  Synced 7 files -> {cfg['hp_dir']}")


if __name__ == "__main__":
    main()
