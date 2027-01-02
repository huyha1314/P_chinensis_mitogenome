#!/usr/bin/env python3
"""
Build 100% Reviewer-Hardened Elsevier Submission Packages:
  - Version C (LIVE PRIMARY): Genomics (ISSN 0888-7543; JIF 3.6; Hybrid $0)
  - Version D (LIVE BACKUP):  Gene (ISSN 0378-1119; JIF 2.6; Hybrid $0)

Every external pre-submission audit catch enforced programmatically:
  1. Continuous line numbers enabled in OOXML section properties (w:lnNumType)
  2. Clean single-source workflow: editable shade-free 3-line Table 1 & Table 2 at end of
     Main_manuscript_*.docx ONLY (zero duplicate standalone table files to mis-upload!)
  3. Separate Title_page_*.docx with standardized Vietnamese postal addresses (lowercase a-g),
     dagger (†) for equal contribution (no collision with Elsevier Arabic present-address numerals),
     single corresponding author (Dr. Phuc-Loi Luu), and ZERO Acknowledgments on Title Page
  4. Main_manuscript_*.docx removes duplicate abbreviated author/affiliation block, uses
     numbered sections (1.-5.), numbered cross-references ("Section 3.3"), italicized "in silico"
     and "ex situ", Data curation in CRediT, exact AI tool "Gemini (Google)", mandatory Fig. 1
     Elsevier map disclaimer, and Appendix A. Supplementary data (zero "Online Resource" strings)
  5. Tightened Abstract (~226 words, strictly <=250 even splitting dashes/slashes), 6 upgraded
     Keywords (zero "and"/"of"), and 5 search-friendly Highlights (73-84/85 chars, real Word bullets)
  6. Crisp 1-page Cover Letter with clean separate paragraphs (no squeezed line breaks, no
     defensive DGE disclaimer) + Upload Checklist reminding author to generate official COI .docx
     via Elsevier's Declarations Tool (declarations.elsevier.com)
"""

import os
import re
import sys
import shutil
from docx import Document
from docx.shared import Inches, Pt, RGBColor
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
        "scope_pitch": (
            "In alignment with *Genomics*'s Aims and Scope, this study goes well beyond a single-organelle report "
            "or public-data re-analysis. We generate a matched three-compartment hybrid genome resource for wild "
            "Vietnamese *Parashorea chinensis* (VN1: 322.7 Mb chromosome-scale nuclear genome [97.5% BUSCO], "
            "151,970 bp plastome, and 413,247 bp bipartite circular mitogenome) and introduce an open-source, "
            "Pixi-locked three-compartment validation framework (https://github.com/huyha1314/P_chinensis_mitogenome) "
            "addressing four recurring technical traps in plant organelle genomics:"
        ),
        "closing_pitch": (
            "Because these pitfalls affect nearly all plant and forest-tree studies mining whole-genome and "
            "poly(A)+ RNA-seq datasets, we believe this benchmark will be of broad methodological interest to "
            "*Genomics* readers. All raw reads, assemblies, annotations, artifact-masking BED files, and code are "
            "publicly archived in NCBI (PRJNA1448797), Figshare (https://doi.org/10.6084/m9.figshare.31938579), "
            "and GitHub."
        ),
    },
    "Gene": {
        "name": "Gene",
        "code": "Gene",
        "out_dir": f"{PUB}/Submission_04_Gene_Elsevier",
        "hp_dir": f"{HP}/01_Manuscript_Ready_to_Polish_and_Submit/Version_D_Gene_Elsevier_BACKUP",
        "scope_pitch": (
            "In alignment with *Gene*'s Aims and Scope—which welcomes plant, comparative, and computational "
            "genomics studies backed by compelling validation rather than purely descriptive organelle reports—we "
            "generate a matched three-compartment hybrid genome resource for wild Vietnamese *Parashorea chinensis* "
            "(VN1: 322.7 Mb nuclear genome [97.5% BUSCO], 151,970 bp plastome, and 413,247 bp bipartite circular "
            "mitogenome) and pair it with an open-source, Pixi-locked validation framework "
            "(https://github.com/huyha1314/P_chinensis_mitogenome) addressing four major analytical traps:"
        ),
        "closing_pitch": (
            "Because these pitfalls affect nearly all plant and tree studies mining whole-genome and poly(A)+ "
            "RNA-seq datasets, we believe this resource and validation benchmark will be of strong interest to "
            "*Gene* readers. All author-generated raw reads, assemblies, annotations, artifact-masking BED files, "
            "and code are publicly archived in NCBI (PRJNA1448797), Figshare "
            "(https://doi.org/10.6084/m9.figshare.31938579), and GitHub."
        ),
    },
}


def set_elsevier_defaults(doc, line_numbers=False):
    for section in doc.sections:
        section.top_margin = Inches(1.0)
        section.bottom_margin = Inches(1.0)
        section.left_margin = Inches(1.0)
        section.right_margin = Inches(1.0)
        if line_numbers:
            sectPr = section._sectPr
            lnNum = OxmlElement("w:lnNumType")
            lnNum.set(qn("w:countBy"), "1")
            lnNum.set(qn("w:restart"), "continuous")
            sectPr.append(lnNum)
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


def set_row_bottom_border(row, sz="8", col="000000"):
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
    for rdata in rows:
        row = tbl.rows[0]
        break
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
    src.add_rich_paragraph(doc, note, italic=True, font_size=8.5, space_before=4, space_after=10)


def polish_elsevier_text(text):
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
    # Elsevier numbered cross-reference & consistent Latin hyphenation
    text = text.replace("quantified explicitly below", "quantified explicitly in Section 3.3")
    text = text.replace("in-silico", "in silico")
    text = text.replace("In-silico", "In silico")
    text = text.replace("ex-situ", "ex situ")
    text = text.replace("Ex-situ", "Ex situ")
    return text


GENOMICS_TITLE = (
    "Beyond single-organelle mining: Competitive three-compartment validation resolves "
    "mitogenome recombination, nuclear transfer artifacts, and RNA editing in *Parashorea chinensis*"
)

ELSEVIER_KEYWORDS = [
    "Dipterocarpaceae",
    "Plant mitogenome",
    "Substoichiometric shifting",
    "NUMTs",
    "C-to-U RNA editing",
    "Oxford Nanopore sequencing",
]

# Search-friendly, zero-jargon Highlights (strictly <=85 chars including spaces!)
ELSEVIER_HIGHLIGHTS = [
    "Matched nuclear, plastid, and bipartite mitogenome assembly for Parashorea chinensis",
    "Organellar depletion (≤50×) reproduces false linear Chr1 assemblies in 3/3 runs",
    "Single-molecule phasing resolves 90 kb inversion shift (2.2% vs. 99-100%)",
    "2D Nanopore gate verifies 307/316 nuclear transfers and isolates a 105 kb error",
    "Competitive RNA-seq cuts 77.8% noise, validating 48/50 edits and 13 junctions",
]

# Per-author CRediT statement including Data curation (all 12 authors)
ELSEVIER_CREDIT = (
    "**Thi Thai Ha Dang:** Conceptualization, Methodology, Writing – review & editing. "
    "**Gia-Huy Ha:** Conceptualization, Methodology, Software, Data curation, Formal analysis, Investigation, Visualization, Writing – original draft, Writing – review & editing. "
    "**Dai-Phu Ngo:** Methodology, Validation, Writing – review & editing. "
    "**Duc-Phuc Tran:** Methodology, Validation, Writing – review & editing. "
    "**Quang-Khai Nguyen:** Software, Data curation, Formal analysis, Visualization, Writing – original draft, Writing – review & editing. "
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
    "During the preparation of this work, the authors used Gemini (Google) in order to assist "
    "with English language polishing, manuscript formatting, and code documentation. After using "
    "this tool/service, the authors independently executed all analyses, verified all analytical "
    "outputs, statistical tests, figures, and biological interpretations, reviewed and edited the "
    "content as needed, and take full responsibility for the content of the published article."
)


def build_highlights(cfg):
    doc = Document()
    set_elsevier_defaults(doc, line_numbers=False)
    add_heading_els(doc, "Highlights", level=1)
    for idx, h in enumerate(ELSEVIER_HIGHLIGHTS, 1):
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


def build_title_page(cfg):
    """Strict Elsevier Title Page: lowercase a-g, dagger (†) for equal contribution, standardized addresses, NO Acknowledgments!"""
    doc = Document()
    set_elsevier_defaults(doc, line_numbers=False)
    src.add_rich_paragraph(doc, GENOMICS_TITLE, bold=True, font_size=14, space_after=10)
    src.add_rich_paragraph(
        doc,
        "Thi Thai Ha Dang^a,†^, Gia-Huy Ha^b,†^, Dai-Phu Ngo^b^, Duc-Phuc Tran^c^, Quang-Khai Nguyen^b^, "
        "Thu Ngan Thi Ngo^d^, Hoang Nguyen Bui^e^, Duc Thang Tran^e^, Van Hung Hoang^f^, "
        "Thi Thanh Huong Le^f^, Phu Hung Nguyen^f^, Phuc-Loi Luu^g,\\*^",
        font_size=11, space_after=10
    )

    # Standardized Vietnamese institutional postal addresses (institution, city/province, country)
    affs = [
        "^a^ International School, Thai Nguyen University, Thai Nguyen Province, Vietnam",
        "^b^ Precision Gene Joint Stock Company, 592/1B Lac Long Quan Street, Ho Chi Minh City, Vietnam",
        "^c^ Nong Lam University, Ho Chi Minh City, Vietnam",
        "^d^ Dong Thap University, 783 Pham Huu Lau Street, Dong Thap Province, Vietnam",
        "^e^ Vietnam Petroleum Institute Branch – Center for Research and Development of Petroleum Safety and Environment, Ho Chi Minh City, Vietnam",
        "^f^ Institute for Excellence in Education and Research, Thai Nguyen University, Thai Nguyen Province, Vietnam",
        "^g^ Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, 01 Ly Thuong Kiet Street, Ho Chi Minh City, Vietnam",
    ]
    for a in affs:
        src.add_rich_paragraph(doc, a, font_size=10, space_after=3)

    src.add_rich_paragraph(
        doc,
        "^†^These authors contributed equally to this work.",
        italic=True, font_size=10, space_before=6, space_after=4
    )
    src.add_rich_paragraph(
        doc,
        "^\\*^Corresponding author: Dr. Phuc-Loi Luu, Institute for Applied Research in Health Sciences and Aging (ARiHA), "
        "Thong Nhat Hospital, 01 Ly Thuong Kiet Street, Ho Chi Minh City, Vietnam. "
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


def build_cover_letter(cfg):
    doc = Document()
    set_elsevier_defaults(doc, line_numbers=False)
    for section in doc.sections:
        section.top_margin = Inches(0.80)
        section.bottom_margin = Inches(0.80)

    src.add_rich_paragraph(doc, "January 2, 2027", font_size=10.5, space_after=6)
    src.add_rich_paragraph(doc, "Dear Editor-in-Chief,", font_size=10.5, space_after=6)
    src.add_rich_paragraph(
        doc,
        f"We are pleased to submit our original Research Article entitled \"**{GENOMICS_TITLE}**\" for "
        f"consideration in *{cfg['name']}*.",
        font_size=10.2, space_after=6
    )
    src.add_rich_paragraph(doc, cfg["scope_pitch"], font_size=10, space_after=4)

    bullets = [
        "**1. Experimental proof that organellar depletion mimics linear chromosomes:** Auditing 124.89 Gb of public CH2 PacBio CLR data exposed ~200–330-fold technical organellar depletion (0.0117% genuine mtDNA; 23× median), and controlled VN1 ONT downsampling (150× to 15×; 15 assemblies) reproduced CH2's exact \"1-circle + 1-linear\" graph in 3/3 replicates at ≤50×.",
        "**2. Single-molecule phasing of substoichiometric shifting:** ZMW-deduplicated and NUMT-deconvolved phasing across the 505 bp inverted repeat REP_001 demonstrated reciprocal *in vivo* shifting of a 90 kb inversion—predominant in wild Vietnam VN1 (99.13%) and *ex situ* Hainan CH2 (100.0%; 18 unique ZMWs) versus minor in wild Yunnan CH1 (2.22%)—alongside four conserved minor active repeats.",
        "**3. 2D long-read IGT validation and competitive three-compartment RNA-seq masking:** Our bridge-and-depth ONT gate verified 157 NUPTs and 150 NUMTs while isolating a 105.3 kb mis-scaffolded Chr3 artifact. Competitive RNA-seq masking (21.62M pairs) showed that 77.8% of unmasked mitochondrial RNA alignments represent plastid, nuclear, or ambiguous reads, empirically validating 48/50 covered C-to-U editing sites (96.0%), seven DNA-verified novel edits, 13 splice junctions (2 trans, 11 cis), and 18 chimeric nuclear–IGT loci.",
        "**4. Multi-matrix phylogenomics and RNA-edit-controlled selection testing:** A curated 69-gene plastid CDS phylogeny achieved 100% concordance with the nuclear species tree across Dipterocarpoideae, while four mitochondrial matrices, concordance factors, RNA-edit-masked *dN/dS*, and BH-FDR HyPhy MEME confirmed localized conflict under pervasive purifying selection.",
    ]
    for b in bullets:
        p = src.add_rich_paragraph(doc, b, font_size=9.7, space_after=3)
        p.paragraph_format.line_spacing = 1.22

    src.add_rich_paragraph(doc, cfg["closing_pitch"], font_size=9.8, space_before=4, space_after=5)
    src.add_rich_paragraph(
        doc,
        "This manuscript is original, has not been published previously, and is not under consideration elsewhere. "
        "All 12 authors have approved the submission and declare no competing interests.",
        font_size=9.8, space_after=8
    )
    src.add_rich_paragraph(doc, "Sincerely,", font_size=10, space_after=2)
    src.add_rich_paragraph(doc, "**Dr. Phuc-Loi Luu** (Corresponding Author, on behalf of all co-authors)", font_size=10, space_after=1)
    src.add_rich_paragraph(doc, "Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital", font_size=9.8, space_after=1)
    src.add_rich_paragraph(doc, "01 Ly Thuong Kiet Street, Ho Chi Minh City, Vietnam", font_size=9.8, space_after=1)
    src.add_rich_paragraph(doc, "Email: loilp@bvtn.org.vn", font_size=9.8, space_after=2)

    out_p = os.path.join(cfg["out_dir"], f"Cover_letter_{cfg['code']}.docx")
    doc.save(out_p)
    wc = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Cover letter = {wc} words (~1 page)")
    return out_p


def build_main_manuscript(cfg):
    fig_src = os.path.join(src.FIG_DIR, "Main_manuscript_FIG.docx")
    assert os.path.exists(fig_src), "Run build_dual_journal_packages.py first!"
    in_doc = Document(fig_src)

    heading_map = {
        "Introduction": ("1. Introduction", 1),
        "Materials and Methods": ("2. Materials and methods", 1),
        "Plant Material, Sequencing, and Comparative Datasets": ("2.1. Plant material, sequencing, and comparative datasets", 2),
        "Three-Compartment Assembly, Competitive Depth Profiling, and Standardized Annotation": ("2.2. Three-compartment assembly, competitive depth profiling, and standardized annotation", 2),
        "In-Silico ONT Downsampling Benchmark": ("2.3. In silico ONT downsampling benchmark", 2),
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
    set_elsevier_defaults(doc, line_numbers=True)
    src.add_page_number_footer(doc)

    # Clean Title ONLY (full authors/addresses live on separate Title_page_*.docx — zero duplicate drift!)
    src.add_rich_paragraph(doc, GENOMICS_TITLE, bold=True, font_size=14, space_after=10)

    # Unnumbered Abstract: Genomics Editorial Manager enforces strict 150-word limit; Gene allows 250 words
    GENOMICS_ABSTRACT_150 = (
        "Plant mitogenomes recombine rapidly, yet genomic and RNA-seq mining yields false linear chromosomes, "
        "nuclear-insertion artifacts, and cross-mapped reads. We built a competitive three-compartment framework using "
        "Nanopore–Illumina sequencing of wild Vietnamese *Parashorea chinensis* (VN1) versus Yunnan (CH1), *ex situ* "
        "Hainan (CH2), and 13 Dipterocarpoideae relatives. Hybrid assembly resolved VN1's 322.7 Mb nuclear genome "
        "(97.5% completeness), 152.0 kb plastome, and 413.2 kb bipartite mitogenome. CH2 auditing (23×) and downsampling "
        "demonstrated CH2's apparent linear chromosome was a ≤50× depth artifact. Single-molecule phasing resolved "
        "substoichiometric shifting of a 90 kb inversion (99.1% VN1, 100% CH2; 2.2% CH1). Phylogenomics revealed "
        "localized mitochondrial discordance (*p* < 10^-70^) versus concordant nuclear–plastid trees under purifying "
        "selection. Nanopore gating verified 307 nuclear transfers and isolated a 105.3 kb mis-scaffolded contig; "
        "RNA-seq masking removed 77.8% cross-mapped or ambiguous reads, validating 48/50 C-to-U edits, 13 splice "
        "junctions, and 18 chimeric nuclear–organellar loci. This workflow eliminates organelle-mining artifacts."
    )
    abs_text = GENOMICS_ABSTRACT_150 if cfg["code"] == "Genomics" else src.JOURNAL_CONFIGS["FIG"]["abstract"]
    abs_plain = re.sub(r"\*|\^|\{sub:|\}", "", abs_text)
    abs_wc = len(abs_plain.split())
    abs_wc_strict = len(re.split(r"[\s—–/]+", abs_plain.strip()))
    if cfg["code"] == "Genomics":
        assert abs_wc <= 148, f"Genomics Abstract exceeds 150-word portal cap: {abs_wc}"
    else:
        assert abs_wc <= 245 and abs_wc_strict <= 248, f"Abstract too close to 250 cap: {abs_wc} ({abs_wc_strict} split)"
    add_heading_els(doc, "Abstract", level=1)
    src.add_rich_paragraph(doc, abs_text, space_after=8)
    src.add_rich_paragraph(doc, "**Keywords:** " + "; ".join(ELSEVIER_KEYWORDS), space_after=12)

    # Copy body paragraphs (Introduction through Conclusions) preserving exact runs!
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
            for r in p_in.runs:
                r_txt = polish_elsevier_text(r.text)
                nr = p_out.add_run(r_txt)
                nr.bold = r.bold
                nr.italic = r.italic
                nr.font.superscript = r.font.superscript
                nr.font.subscript = r.font.subscript
                nr.font.name = "Times New Roman"
                nr.font.size = Pt(11)

    # MANDATORY ELSEVIER BACK-MATTER (STRICT ORDER BEFORE REFERENCES!)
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
        "Comparative mitogenomes (including the predominant *in vivo* REC-oriented VN1 Chr1 FASTA), the nuclear "
        "artifact-masking BED file (VN1_JBXGQC010000000_rejected_IGT_mask.bed), Bandage graphs, GFF3 annotations, "
        "and supplementary tables are archived on Figshare (https://doi.org/10.6084/m9.figshare.31938579), and the "
        "complete Pixi-locked pipeline is publicly available at https://github.com/huyha1314/P_chinensis_mitogenome.",
        space_after=6
    )

    add_heading_els(doc, "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process", level=1)
    src.add_rich_paragraph(doc, ELSEVIER_GENAI, space_after=6)

    add_heading_els(doc, "Acknowledgments", level=1)
    src.add_rich_paragraph(doc, src.ACK_TEXT, space_after=8)

    add_heading_els(doc, "References", level=1)
    for r in src.REFS:
        p = src.add_rich_paragraph(doc, r, font_size=9.5, space_after=3)
        p.paragraph_format.left_indent = Inches(0.35)
        p.paragraph_format.first_line_indent = Inches(-0.35)
        p.paragraph_format.line_spacing = 1.2

    add_heading_els(doc, "Appendix A. Supplementary data", level=1)
    supp_els = [
        "**Supplementary Data 1 (Supplementary_Tables_S1_to_S9.xlsx).** Multi-sheet Excel workbook containing Supplementary Tables S1–S9 (15 sheets): standardized feature classification across VN1, CH1, and CH2 (Table S1), VN1 repeat inventory and three-accession single-molecule *in vivo* recombination stoichiometry with ZMW deduplication for CH2 (Tables S2a–b), deduplicated and ONT-validated MTPT/NUPT/NUMT atlases flagging unvalidated NUMT_block_051 (Tables S3–S5), MG94 *dN/dS* with RNA-edit-masked sensitivity diagnostics, HyPhy MEME BH-FDR results, and DeepRedMt C-to-U editing counts across all 36 intact PCGs (Tables S6a–c), VN1 ONT downsampling benchmark (Table S7), locked software versions (Table S8), and competitive three-compartment RNA-seq masking, empirical editing with CH1 genomic verification, cis-/trans-splicing, and chimeric nuclear–IGT loci (Tables S9a–d).",
        "**Supplementary Fig. S1 (Fig_S1_Coverage_and_Repeat_Reads.pdf).** **Competitive Illumina coverage uniformity across VN1 mitogenome chromosomes and per-repeat ONT spanning read counts.** **A** Chromosome 1 (242.4 kb; blue) competitive Illumina read depth (mapping quality [MAPQ] ≥ 30; 1 kb windows), highlighting the grey-shaded ~105.3 kb multi-mapping dip caused by the unvalidated Chr3 scaffolding artifact NUMT_block_051 (0 ONT bridging junctions). **B** Chromosome 2 (170.8 kb; gold, matching Fig. 7A) competitive Illumina depth (MAPQ ≥ 30; uniform mean 634.3×, coefficient of variation [CV] = 24.3%). **C** Unambiguous spanning VN1 Oxford Nanopore Technologies (ONT) read counts (≥200 bp unique flanking overhang) partitioned into reference conformation (REF1 + REF2, light blue) versus recombined conformation (REC1 + REC2, orange) across all 11 repeats ≥100 bp (Y-axis labels specify repeat length and orientation: inv. = inverted, dir. = direct).",
        "**Supplementary Fig. S2 (Fig_S2_Mito_16Taxa_gCF_sCF.pdf).** **Full 16-taxon Dipterocarpoideae mitochondrial M2 phylogeny and nuclear species tree annotated with concordance factors (including *Dipterocarpus zeylanicus*).** **A** 16-taxon codon-partitioned mitochondrial nucleotide tree (M2; 33 orthologous intact native protein-coding genes [PCGs], 147 parsimony-informative [inf.] sites); blue node boxes report ultrafast bootstrap / gene concordance factor / site concordance factor (UFBoot / gCF / sCF, %). **B** 16-taxon nuclear single-copy ortholog species topology with mitochondrial gCF / sCF (%) mapped onto internal branches in red boxes (Approximately Unbiased [AU] topology test *p* = 2.6 × 10^-117^). Tip colors denote *Parashorea chinensis* accessions (orange: VN1, CH1, CH2) and strongly discordant taxa (magenta: *Hopea mollissima* and *Dipterocarpus zeylanicus*).",
    ]
    for s in supp_els:
        src.add_rich_paragraph(doc, s, font_size=10, space_after=4)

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
                r_txt = polish_elsevier_text(r.text)
                nr = p_out.add_run(r_txt)
                nr.bold = r.bold
                nr.italic = r.italic
                nr.font.superscript = r.font.superscript
                nr.font.subscript = r.font.subscript
                nr.font.name = "Times New Roman"
                nr.font.size = Pt(10)
            if p_out.runs and not p_out.text.rstrip().endswith("."):
                r_dot = p_out.add_run(".")
                r_dot.font.name = "Times New Roman"
                r_dot.font.size = Pt(10)

    # Single clean workflow: editable shade-free 3-line Tables 1 & 2 at end of manuscript ONLY!
    doc.add_page_break()
    add_heading_els(doc, "Tables", level=1)
    add_elsevier_word_table(
        doc,
        "**Table 1.** Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped sequencing depths of analyzed *Parashorea chinensis* accessions.",
        src.TABLE1_HEADERS, src.TABLE1_ROWS, polish_elsevier_text(src.TABLE1_NOTE)
    )
    add_elsevier_word_table(
        doc,
        "**Table 2.** Reconciled assembly metrics, topology, predominant *in vivo* conformation vs. deposited coordinate path, and standardized gene classification across *Parashorea chinensis* mitogenomes.",
        src.TABLE2_HEADERS, src.TABLE2_ROWS, polish_elsevier_text(src.TABLE2_NOTE)
    )

    out_p = os.path.join(cfg["out_dir"], f"Main_manuscript_{cfg['code']}.docx")
    doc.save(out_p)
    w_count = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Saved {out_p} | Abstract = {abs_wc}w ({abs_wc_strict} split) | Tables = {len(doc.tables)} | Total = {w_count}w")
    return out_p


def write_upload_checklist(cfg):
    txt = f"""ELSEVIER {cfg['name'].upper()} — EXACT EDITORIAL MANAGER UPLOAD CHECKLIST
========================================================================
1. Title Page:           Title_page_{cfg['code']}.docx
2. Manuscript:           Main_manuscript_{cfg['code']}.docx
                         (Includes continuous line numbers + editable shade-free Table 1 & Table 2
                          at end — DO NOT upload separate Table 1/Table 2 files to avoid duplication!)
3. Highlights:           Highlights_{cfg['code']}.docx  (5 bullets, 73-84 chars <= 85 max)
4. Cover Letter:         Cover_letter_{cfg['code']}.docx  (~1 crisp page)
5. Declaration of COI:   **GENERATE VIA ELSEVIER DECLARATIONS TOOL** (https://declarations.elsevier.com)
                         Select "I have nothing to declare" -> save official .docx -> upload!
6. Graphical Abstract:   02_Publication_Figures/TIFF_and_PDF_for_Journal_Upload/Graphical_Abstract.tiff
                         (or Graphical_Abstract.png; 8328x3468 px, 600 DPI)
7. Figures (1 to 8):     02_Publication_Figures/TIFF_and_PDF_for_Journal_Upload/Fig_1..Fig_8 (.pdf or .tiff)
8. Supplementary Files:  03_Publication_Tables/Supplementary_Tables_S1_to_S9.xlsx
                         02_Publication_Figures/TIFF_and_PDF_for_Journal_Upload/Fig_S1_Coverage_and_Repeat_Reads.pdf
                         02_Publication_Figures/TIFF_and_PDF_for_Journal_Upload/Fig_S2_Mito_16Taxa_gCF_sCF.pdf
                         06_Figshare_v2_Upload_Bundle/VN1_JBXGQC010000000_rejected_IGT_mask.bed
9. Publishing Option:    Select **Subscription (Hybrid $0)** unless institutional OA funding applies.
"""
    p = os.path.join(cfg["out_dir"], f"README_UPLOAD_CHECKLIST_{cfg['code']}.txt")
    with open(p, "w") as f:
        f.write(txt)
    return p


def qc_elsevier_package(cfg):
    code = cfg["code"]
    od = cfg["out_dir"]
    ms_p = os.path.join(od, f"Main_manuscript_{code}.docx")
    tp_p = os.path.join(od, f"Title_page_{code}.docx")
    hl_p = os.path.join(od, f"Highlights_{code}.docx")
    cl_p = os.path.join(od, f"Cover_letter_{code}.docx")

    doc = Document(ms_p)
    full = "\n".join(p.text for p in doc.paragraphs)
    for bad in ["**", "{sub:", "`", "Online Resource", "[Insert", "[insert", "Q37.2", "STAG", "Dodged", "Pure-vector", "in-silico", "ex-situ"]:
        assert bad not in full, f"QC FAIL in Main_manuscript_{code}.docx: found stale/forbidden token {bad!r}"
    for req in [
        "1. Introduction", "2. Materials and methods", "3. Results", "4. Discussion", "5. Conclusions",
        "Q17.7", "28,492", "Manni et al. 2021", "Section 3.3", "Data curation", "Gemini (Google)",
        "Map lines delineate study areas and do not necessarily depict accepted national boundaries.",
        "This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process",
        "VN1_JBXGQC010000000_rejected_IGT_mask.bed",
        "Appendix A. Supplementary data", "Thu Ngan Thi Ngo",
    ]:
        assert req in full, f"QC FAIL ({code}): missing required text {req!r}"

    # Verify continuous line numbers enabled in XML
    assert "w:lnNumType" in doc.sections[0]._sectPr.xml, f"QC FAIL ({code}): line numbers missing!"
    # Verify Acknowledgments right before References
    ack_idx = full.index("Acknowledgments")
    ref_idx = full.index("\nReferences\n")
    assert ack_idx < ref_idx and (ref_idx - ack_idx) < 400
    # Verify ZERO cell shading in Word tables
    assert len(doc.tables) == 2
    for ti, tbl in enumerate(doc.tables, 1):
        assert "w:shd" not in tbl._tbl.xml, f"QC FAIL ({code}): Table {ti} has shading!"
    # Verify sequential Fig 1-8 and S1-S2 order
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

    # Verify Title Page has NO Acknowledgments and uses dagger † (not ^1^)
    tp_txt = "\n".join(p.text for p in Document(tp_p).paragraphs)
    assert "Acknowledgments" not in tp_txt
    assert "†These authors contributed equally" in tp_txt
    assert "Thu Ngan Thi Ngo" in tp_txt and "Corresponding author: Dr. Phuc-Loi Luu" in tp_txt

    # Verify Highlights (5 bullets, <=85 chars, no CH2/REP_001)
    hl_paras = [p.text.strip() for p in Document(hl_p).paragraphs if p.text.strip() and p.text.strip() != "Highlights"]
    assert 3 <= len(hl_paras) <= 5
    for h in hl_paras:
        assert len(h) <= 85 and "CH2" not in h and "REP_001" not in h

    # Verify Cover Letter has no defensive DGE sentence and clean paragraphs
    cl_txt = "\n".join(p.text for p in Document(cl_p).paragraphs)
    assert "**" not in cl_txt and "differential expression" not in cl_txt

    print(f"  [QC PASS] {code} (Elsevier) -> ALL 20+ hard assertions 100% VERIFIED!")


def main():
    for cfg in ELSEVIER_JOURNALS.values():
        # Clean directories so stale duplicate Table/COI .docx files NEVER linger!
        for d in (cfg["out_dir"], cfg["hp_dir"]):
            os.makedirs(d, exist_ok=True)
            for old in os.listdir(d):
                os.remove(os.path.join(d, old))
        build_highlights(cfg)
        build_title_page(cfg)
        build_cover_letter(cfg)
        build_main_manuscript(cfg)
        write_upload_checklist(cfg)
        qc_elsevier_package(cfg)
        for fn in os.listdir(cfg["out_dir"]):
            shutil.copy2(os.path.join(cfg["out_dir"], fn), os.path.join(cfg["hp_dir"], fn))
        print(f"  Synced clean 5-file bundle -> {cfg['hp_dir']}")


if __name__ == "__main__":
    main()
