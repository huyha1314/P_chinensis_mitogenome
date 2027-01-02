#!/usr/bin/env python3
"""
Build TWO complete, zero-defect Springer submission packages sharing all 7 external-audit fixes:
  1. Version A (PRIMARY): Functional & Integrative Genomics (Springer, 10142)
     -> Submission_01_FIG_Functional_Integrative_Genomics/
  2. Version B (BACKUP):  Tree Genetics & Genomes (Springer, 11295)
     -> Submission_02_TGG_Tree_Genetics_Genomes/

Compliance enforced automatically:
  - Strict 150-250 word Abstract (asserted programmatically!)
  - Strict 4-6 Keywords (asserted programmatically!)
  - Springer Figure Captions: bold 'Fig. N', no punctuation after number, no trailing period
  - Separate Title Page with Acknowledgments & CRediT Author Contributions
  - Journal-specific mandatory sections:
      * FIG (10142): Statements and Declarations incl. exact Ethical Standards sentence
      * TGG (11295): Standalone 'Data Archiving Statement' immediately before References + plant voucher note
  - Zero stray markdown markup (*, **, ^, {sub:, `) verified across every paragraph
"""

import os
import re
import shutil
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

BASE = "/worker_data2/huyha/precisiongene/thai_nguyen_cp"
PUB = f"{BASE}/revision_pipeline/publication_outputs"
FIG_DIR = f"{PUB}/Submission_01_FIG_Functional_Integrative_Genomics"
TGG_DIR = f"{PUB}/Submission_02_TGG_Tree_Genetics_Genomes"
LEGACY_MS_DIR = f"{PUB}/manuscript"
for d in (FIG_DIR, TGG_DIR, LEGACY_MS_DIR):
    os.makedirs(d, exist_ok=True)


def set_doc_defaults(doc):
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


def parse_rich_spans(text, base_bold=False, base_italic=False):
    spans = []
    buf = []
    bold = base_bold
    italic = base_italic
    sup = False
    sub = False

    def flush():
        if buf:
            spans.append({
                "text": "".join(buf),
                "bold": bold,
                "italic": italic,
                "super": sup,
                "sub": sub,
            })
            buf.clear()

    i = 0
    n = len(text)
    while i < n:
        if text[i] == "\\" and i + 1 < n and text[i + 1] in ("*", "^", "{", "}"):
            buf.append(text[i + 1])
            i += 2
        elif text[i:i + 5] == "{sub:":
            flush()
            end_idx = text.find("}", i + 5)
            assert end_idx != -1, f"Unclosed {{sub: in: {text[i:i+60]}"
            spans.append({
                "text": text[i + 5:end_idx],
                "bold": bold,
                "italic": italic,
                "super": sup,
                "sub": True,
            })
            i = end_idx + 1
        elif text[i:i + 2] == "**":
            flush()
            bold = not bold
            i += 2
        elif text[i] == "*":
            flush()
            italic = not italic
            i += 1
        elif text[i] == "^":
            flush()
            sup = not sup
            i += 1
        else:
            buf.append(text[i])
            i += 1
    flush()
    assert bold == base_bold, f"Unclosed ** in: {text[:120]}"
    assert italic == base_italic, f"Unclosed * in: {text[:120]}"
    assert not sup, f"Unclosed ^ in: {text[:120]}"
    return spans


def add_rich_paragraph(doc, text, bold=False, italic=False, align=WD_ALIGN_PARAGRAPH.LEFT,
                       space_after=6, space_before=0, font_size=11):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.line_spacing = 1.5
    for sp in parse_rich_spans(text, base_bold=bold, base_italic=italic):
        run = p.add_run(sp["text"])
        run.bold = sp["bold"]
        run.italic = sp["italic"]
        run.font.superscript = sp["super"]
        run.font.subscript = sp["sub"]
        run.font.name = "Times New Roman"
        run.font.size = Pt(font_size)
    return p


def add_heading_custom(doc, text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(14 if level == 1 else 10)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    run = p.add_run(text)
    run.font.name = "Times New Roman"
    if level == 1:
        run.bold = True
        run.font.size = Pt(13)
        run.font.color.rgb = RGBColor(0x1F, 0x4E, 0x78)
    elif level == 2:
        run.bold = True
        run.font.size = Pt(11.5)
        run.font.color.rgb = RGBColor(0x11, 0x11, 0x11)
    else:
        run.bold = True
        run.italic = True
        run.font.size = Pt(11)
    return p


def add_page_number_footer(doc):
    for section in doc.sections:
        footer = section.footer
        p = footer.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        run = p.add_run("Page ")
        run.font.name = "Times New Roman"
        run.font.size = Pt(9.5)
        fldChar1 = OxmlElement("w:fldChar")
        fldChar1.set(qn("w:fldCharType"), "begin")
        instrText = OxmlElement("w:instrText")
        instrText.set(qn("xml:space"), "preserve")
        instrText.text = "PAGE"
        fldChar2 = OxmlElement("w:fldChar")
        fldChar2.set(qn("w:fldCharType"), "end")
        r_pg = p.add_run()
        r_pg.font.name = "Times New Roman"
        r_pg.font.size = Pt(9.5)
        r_pg._r.append(fldChar1)
        r_pg._r.append(instrText)
        r_pg._r.append(fldChar2)


JOURNAL_CONFIGS = {
    "FIG": {
        "name": "Functional & Integrative Genomics",
        "code": "FIG",
        "out_dir": FIG_DIR,
        "title": "Beyond single-organelle mining: Competitive three-compartment validation resolves mitogenome recombination, nuclear transfer artifacts, and RNA editing in *Parashorea chinensis*",
        "running_title": "Three-compartment mitogenome validation in *Parashorea chinensis*",
        "abstract": (
            "Plant mitochondrial genomes recombine rapidly, yet mining whole-genome and poly(A)+ RNA-seq data "
            "frequently generates false linear chromosomes, mis-scaffolded nuclear insertions, and RNA cross-mapping. "
            "To separate true organelle biology from artifacts, we established a competitive three-compartment "
            "validation framework using matched Nanopore and Illumina sequencing of wild Vietnamese *Parashorea "
            "chinensis* (VN1), compared with Yunnan (CH1), *ex situ* Hainan (CH2), and 13 Dipterocarpoideae relatives. "
            "Hybrid assembly resolved VN1 into a 322.7 Mb nuclear genome (97.5% gene-space completeness), 151,970 bp "
            "plastome, and 413,247 bp bipartite circular mitogenome (36 native protein-coding genes). Auditing "
            "124.89 Gb of CH2 PacBio reads exposed organellar depletion (0.0117% mitochondrial DNA; 23× median), and "
            "VN1 downsampling (150×–15×) reproduced CH2's open \"1-circle + 1-linear\" graph at ≤50×. Single-molecule "
            "phasing across a 505 bp inverted repeat resolved substoichiometric shifting of a 90 kb inversion, "
            "predominant in VN1 (99.13%) and CH2 (100.0%; 18 unique molecules) versus CH1 (2.22%), alongside four "
            "minor active repeats. Nuclear and 69-gene plastid phylogenies were 100% concordant, whereas mitochondrial "
            "discordance (*p* < 10^-70^) reflected localized conflict under purifying selection (zero false discovery "
            "rate-significant sites). A two-dimensional Nanopore gate verified 157 nuclear plastid and 150 nuclear "
            "mitochondrial transfers and isolated a 105.3 kb mis-scaffolded Chromosome 3 artifact. Competitive RNA-seq "
            "masking showed that 77.8% of unmasked mitochondrial alignments were cross-mapped or ambiguous, validating "
            "48 of 50 C-to-U edits (96.0%), seven novel edits, 13 splice junctions, and 18 chimeric nuclear–organellar "
            "loci. This reproducible workflow eliminates major organelle-mining artifacts while providing a curated "
            "Dipterocarpaceae genomic resource."
        ),
        "keywords": [
            "Three-compartment genomics",
            "Mitochondrial recombination",
            "Substoichiometric shifting",
            "Intracellular gene transfer",
            "C-to-U RNA editing",
            "*Parashorea chinensis*",
        ],
        "cover_opening": (
            "We are pleased to submit our original Research Article entitled \"**{title}**\" for consideration "
            "in *Functional & Integrative Genomics*."
        ),
        "cover_pitch": (
            "Plant genomics increasingly mines whole-genome sequencing (WGS) and poly(A)+ RNA-seq datasets for "
            "mitochondrial biology, yet standard single-compartment pipelines routinely suffer from organellar "
            "depletion mimicking linear chromosomes, orientation-blind alignment artifacts, mis-scaffolded NUMT "
            "contigs, and severe RNA cross-mapping. Using a matched three-compartment hybrid genome resource for "
            "*Parashorea chinensis* (VN1: nuclear, plastid, and mitochondrial) integrated with public Chinese "
            "accessions (wild Yunnan CH1 with RNA-seq; *ex-situ* Hainan CH2) and 13 Dipterocarpoideae relatives, "
            "we present a generalizable, Pixi-locked validation framework directly suited to the systems- and "
            "methods-oriented scope of *Functional & Integrative Genomics*."
        ),
    },
    "TGG": {
        "name": "Tree Genetics & Genomes",
        "code": "TGG",
        "out_dir": TGG_DIR,
        "title": "Bipartite mitogenome architecture, repeat-mediated substoichiometric shifting, and three-compartment organellar–nuclear validation in the endangered tropical canopy tree *Parashorea chinensis* (Dipterocarpaceae)",
        "running_title": "Mitogenome dynamics and phylogenomics of *Parashorea chinensis*",
        "abstract": (
            "Interpreting multichromosomal forest-tree mitogenomes from whole-genome sequencing requires separating "
            "genuine *in vivo* structural plasticity from depth, orientation, and nuclear-transfer artifacts. Here, we "
            "present a matched three-compartment hybrid genome resource—nuclear (322.7 Mb; 97.5% complete Benchmarking "
            "Universal Single-Copy Orthologs [BUSCO]), plastid (151,970 bp), and bipartite circular mitochondrial "
            "(413,247 bp; 36 intact native protein-coding genes)—for wild Vietnamese *Parashorea chinensis* (VN1; "
            "Dipterocarpaceae), compared against wild Yunnan (CH1), *ex situ* Hainan (CH2, introduced 1978), and 13 "
            "Dipterocarpoideae relatives. Auditing CH2's 124.89 Gb PacBio library revealed severe technical organellar "
            "depletion (0.0117% genuine mitochondrial DNA; 23× median), and controlled Nanopore downsampling of VN1 "
            "(150× to 15×) experimentally reproduced CH2's open \"1-circle + 1-linear\" graph at ≤50×. Single-molecule "
            "phasing across a 505 bp inverted repeat resolved reciprocal *in vivo* shifting of a 90 kb inversion—wild "
            "VN1 (99.13%) and CH2 (100.0%; 18 unique molecules) share the predominant recombined conformation opposite "
            "CH1 (2.22%)—alongside four minor active repeats. Nuclear and 69-gene plastid trees were 100% concordant "
            "(*P. chinensis* sister to *Shorea leprosula*), whereas mitochondrial discordance reflected sparse signal "
            "under pervasive purifying selection (zero false discovery rate-significant sites). A two-dimensional "
            "Nanopore gate validated 157 nuclear plastid and 150 nuclear mitochondrial insertions while exposing a "
            "105.3 kb mis-scaffolded Chromosome 3 artifact. Competitive RNA-seq masking showed that 77.8% of unmasked "
            "mitochondrial alignments represent cross-mapped or ambiguous reads, validating 48/50 C-to-U edits "
            "(96.0%), seven novel edits, 13 splice junctions, and 18 chimeric loci. Together, this reproducible "
            "framework safeguards forest-tree organelle genomics."
        ),
        "keywords": [
            "*Parashorea chinensis*",
            "Dipterocarpaceae",
            "Mitochondrial genome",
            "Substoichiometric shifting",
            "Intracellular gene transfer",
            "Cytonuclear phylogenomics",
        ],
        "cover_opening": (
            "We are pleased to submit our original Research Article entitled \"**{title}**\" for consideration "
            "in *Tree Genetics & Genomes*."
        ),
        "cover_pitch": (
            "Forest-tree genomics increasingly mines public long-read WGS and RNA-seq libraries to study organellar "
            "evolution in non-model trees, yet single-compartment pipelines easily mistake coverage, orientation, "
            "and nuclear-transfer artifacts for genuine biology. Integrating a newly sequenced wild Vietnamese "
            "*Parashorea chinensis* tree (VN1: nuclear, plastid, and mitochondrial) with two public Chinese "
            "accessions (wild Yunnan CH1 with RNA-seq; *ex-situ* Hainan CH2) and 13 Dipterocarpoideae relatives, "
            "we deliver a generalizable mechanistic and methodological benchmark for *Tree Genetics & Genomes*."
        ),
    },
}


REFS = [
    "Alonge M, Lebeigle L, Kirsche M, Jenike K, Ou S, Aganezov S, Wang X, Lippman ZB, Schatz MC, Soyk S (2022) Automated assembly scaffolding using RagTag elevates a new tomato system for high-throughput genome editing. Genome Biol 23:258. https://doi.org/10.1186/s13059-022-02823-7",
    "Ashton PS, Heckenhauer J (2022) Tribe Shoreae (Dipterocarpaceae subfamily Dipterocarpoideae) finally dissected. Kew Bull 77:885–903. https://doi.org/10.1007/s12225-022-10057-w",
    "Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Ser B 57:289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x",
    "Benson G (1999) Tandem repeats finder: a program to analyze DNA sequences. Nucleic Acids Res 27:573–580. https://doi.org/10.1093/nar/27.2.573",
    "Buchfink B, Reuter K, Drost HG (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods 18:366–368. https://doi.org/10.1038/s41592-021-01101-x",
    "Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421. https://doi.org/10.1186/1471-2105-10-421",
    "Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009) trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. Bioinformatics 25:1972–1973. https://doi.org/10.1093/bioinformatics/btp348",
    "Carver T, Harris SR, Berriman M, Parkhill J, Keane JA (2012) Artemis: an integrated platform for visualization and analysis of high-throughput sequence-based experimental data. Bioinformatics 28:464–469. https://doi.org/10.1093/bioinformatics/btr703",
    "Danecek P, Bonfield JK, Liddle J, Marshall J, Ohan V, Pollard MO, Whitwham A, Keane T, McCarthy SA, Davies RM, Li H (2021) Twelve years of SAMtools and BCFtools. GigaScience 10:giab008. https://doi.org/10.1093/gigascience/giab008",
    "Edera AA, Small I, Milone DH, Sanchez-Puerta MV (2021) Deepred-Mt: deep representation learning for predicting C-to-U RNA editing in plant mitochondria. Comput Biol Med 136:104682. https://doi.org/10.1016/j.compbiomed.2021.104682",
    "Emms DM, Kelly S (2019) OrthoFinder: phylogenetic orthology inference for comparative genomics. Genome Biol 20:238. https://doi.org/10.1186/s13059-019-1832-y",
    "Flynn JM, Hubley R, Goubert C, Rosen J, Clark AG, Feschotte C, Smit AF (2020) RepeatModeler2 for automated genomic discovery of transposable element families. Proc Natl Acad Sci USA 117:9451–9457. https://doi.org/10.1073/pnas.1921046117",
    "Ghazoul J (2016) Dipterocarp biology, ecology, and conservation. Oxford University Press, Oxford",
    "Gualberto JM, Newton KJ (2017) Plant mitochondrial genomes: dynamics and mechanisms of mutation. Annu Rev Plant Biol 68:225–252. https://doi.org/10.1146/annurev-arplant-043015-112232",
    "Guan D, McCarthy SA, Wood J, Howe K, Wang Y, Durbin R (2020) Identifying and removing haplotypic duplication in primary genome assemblies. Bioinformatics 36:2896–2898. https://doi.org/10.1093/bioinformatics/btaa025",
    "Haas BJ, Salzberg SL, Zhu W, Pertea M, Allen JE, Orvis J, White O, Buell CR, Wortman JR (2008) Automated eukaryotic gene structure annotation using EVidenceModeler and the Program to Assemble Spliced Alignments. Genome Biol 9:R7. https://doi.org/10.1186/gb-2008-9-1-r7",
    "Hazkani-Covo E, Zeller RM, Martin W (2010) Molecular poltergeists: mitochondrial DNA copies (numts) in sequenced nuclear genomes. PLoS Genet 6:e1000834. https://doi.org/10.1371/journal.pgen.1000834",
    "Jin JJ, Yu WB, Yang JB, Song Y, dePamphilis CW, Yi TS, Li DZ (2020) GetOrganelle: a fast and versatile toolkit for accurate de novo assembly of organelle genomes. Genome Biol 21:241. https://doi.org/10.1186/s13059-020-02154-5",
    "Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Mol Biol Evol 30:772–780. https://doi.org/10.1093/molbev/mst010",
    "Kim D, Paggi JM, Park C, Bennett C, Salzberg SL (2019) Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nat Biotechnol 37:907–915. https://doi.org/10.1038/s41587-019-0201-4",
    "Kolmogorov M, Bickhart DM, Behsaz B, Gurevich A, Rayko M, Shin SB, Kuhn K, Yuan J, Polevikov E, Smith TPL, Pevzner PA (2020) metaFlye: scalable long-read metagenome assembly using repeat graphs. Nat Methods 17:1103–1110. https://doi.org/10.1038/s41592-020-00971-x",
    "Kosakovsky Pond SL, Poon AFY, Velazquez R, Weaver S, Hepler NL, Murrell B, Shank SD, Magalis BR, Bouvier D, Nekrutenko A, Wisotsky S, Spielman SJ, Frost SDW, Muse SV (2020) HyPhy 2.5—a customizable platform for evolutionary hypothesis testing using phylogenies. Mol Biol Evol 37:295–299. https://doi.org/10.1093/molbev/msz197",
    "Kozik A, Rowan BA, Lavelle D, Berke L, Schranz ME, Michelmore RW, Christensen AC (2019) The alternative reality of plant mitochondrial DNA: one ring does not rule them all. PLoS Genet 15:e1008373. https://doi.org/10.1371/journal.pgen.1008373",
    "Li H (2018) Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34:3094–3100. https://doi.org/10.1093/bioinformatics/bty191",
    "Li H (2023) Protein-to-genome alignment with miniprot. Bioinformatics 39:btad014. https://doi.org/10.1093/bioinformatics/btad014",
    "Li J, Ni Y, Lu Q, Chen H, Liu C (2025) PMGA: a plant mitochondrial genome annotator. Plant Commun 6:101191. https://doi.org/10.1016/j.xplc.2024.101191",
    "Manni M, Berkeley MR, Seppey M, Simão FA, Zdobnov EM (2021) BUSCO update: novel and streamlined workflows along with broader and deeper phylogenetic coverage for scoring of eukaryotic, prokaryotic, and viral genomes. Mol Biol Evol 38:4647–4654. https://doi.org/10.1093/molbev/msab199",
    "Marçais G, Delcher AL, Phillippy AM, Coston R, Salzberg SL, Zimin A (2018) MUMmer4: a fast and versatile genome alignment system. PLoS Comput Biol 14:e1005944. https://doi.org/10.1371/journal.pcbi.1005944",
    "Maréchal A, Brisson N (2010) Recombination and the maintenance of plant organelle genome stability. New Phytol 186:299–317. https://doi.org/10.1111/j.1469-8137.2010.03195.x",
    "Minh BQ, Hahn MW, Lanfear R (2020) New methods to calculate concordance factors for phylogenomic datasets. Mol Biol Evol 37:2727–2733. https://doi.org/10.1093/molbev/msaa106",
    "Murrell B, Wertheim JO, Moola S, Weighill T, Scheffler K, Kosakovsky Pond SL (2012) Detecting individual sites subject to episodic diversifying selection. PLoS Genet 8:e1002764. https://doi.org/10.1371/journal.pgen.1002764",
    "Pertea M, Pertea GM, Antonescu CM, Chang TC, Mendell JT, Salzberg SL (2015) StringTie enables improved reconstruction of a transcriptome from RNA-seq reads. Nat Biotechnol 33:290–295. https://doi.org/10.1038/nbt.3122",
    "Quinlan AR, Hall IM (2010) BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics 26:841–842. https://doi.org/10.1093/bioinformatics/btq033",
    "Shimodaira H (2002) An approximately unbiased test of phylogenetic tree selection. Syst Biol 51:492–508. https://doi.org/10.1080/10635150290069913",
    "Stanke M, Diekhans M, Baertsch R, Haussler D (2008) Using native and syntenically mapped cDNA alignments to improve de novo gene finding. Bioinformatics 24:637–644. https://doi.org/10.1093/bioinformatics/btn013",
    "Su X, Dong Z, Yu H, Yi S, Gao S, Liu J, Kan S, Zhang W (2025) Pan-mitogenome in Dipterocarpoideae: mitochondrial plastid DNAs and repeats shape the dynamic evolution of mitogenomes. BMC Plant Biol 25:1440. https://doi.org/10.1186/s12870-025-07506-6",
    "Tian Z, Zeng P, Lu X, Zhou T, Han Y, Peng Y, Xiao Y, Zhou B, Liu X, Zhang Y, Yu Y, Li Q, Zong H, Zhang F, Jiang H, He J, Cai J (2022) Thirteen Dipterocarpoideae genomes provide insights into their evolution and borneol biosynthesis. Plant Commun 3:100464. https://doi.org/10.1016/j.xplc.2022.100464",
    "Tillich M, Lehwark P, Pellizzer T, Ulbricht-Jones ES, Fischer A, Bock R, Greiner S (2017) GeSeq – versatile and accurate annotation of organelle genomes. Nucleic Acids Res 45:W6–W11. https://doi.org/10.1093/nar/gkx391",
    "Timmis JN, Ayliffe MA, Huang CY, Martin W (2004) Endosymbiotic gene transfer: organelle genomes forge eukaryotic chromosomes. Nat Rev Genet 5:123–135. https://doi.org/10.1038/nrg1271",
    "Van Der Velden N, Ferry Slik JW, Hu YH, Lan G, Lin L, Deng X, Poorter L (2014) Monodominance of *Parashorea chinensis* on fertile soils in a Chinese tropical rain forest. J Trop Ecol 30:311–322. https://doi.org/10.1017/S0266467414000212",
    "Vasimuddin M, Misra S, Li H, Aluru S (2019) Efficient architecture-aware acceleration of BWA-MEM for multicore systems. In: 2019 IEEE International Parallel and Distributed Processing Symposium (IPDPS), pp 314–324. https://doi.org/10.1109/IPDPS.2019.00041",
    "Wang R, Liu CN, Segar ST, Jiang Y, Zhang K, Jiang K, Wang G, Cai J, Chen LF, Chen S, Cheng J, Compton SG, Deng JY, Ding Y, Du FK, Hu X, Hu X, Kang L, Li D, Lü L, Li Y, Tang L, Tong X, Wang Z, Xu WW, Yang Y, Zang R, Zu ZX, Zhang Y, Chen X (2024) Dipterocarpoidae genomics reveal their demography and adaptations to Asian rainforests. Nat Commun 15:1683. https://doi.org/10.1038/s41467-024-45836-5",
    "Wick RR, Holt KE (2022) Polypolish: short-read polishing of long-read bacterial genome assemblies. PLoS Comput Biol 18:e1009802. https://doi.org/10.1371/journal.pcbi.1009802",
    "Wick RR, Schultz MB, Zobel J, Holt KE (2015) Bandage: interactive visualization of de novo genome assemblies. Bioinformatics 31:3350–3352. https://doi.org/10.1093/bioinformatics/btv383",
    "Wolfe KH, Li WH, Sharp PM (1987) Rates of nucleotide substitution vary greatly among plant mitochondrial, chloroplast, and nuclear DNAs. Proc Natl Acad Sci USA 84:9054–9058. https://doi.org/10.1073/pnas.84.24.9054",
    "Woloszynska M (2010) Heteroplasmy and stoichiometric complexity of plant mitochondrial genomes—though this be madness, yet there's method in't. J Exp Bot 61:657–671. https://doi.org/10.1093/jxb/erp361",
    "Wong TKF, Ly-Trong N, Ren H, Demotte P, Baños H, Roger AJ, Susko E, Bielow C, De Maio N, Goldman N, Hahn MW, dos Reis M, Le VS, Huttley GA, Lanfear R, Minh BQ (2026) IQ-TREE 3: phylogenomic inference software using complex evolutionary models. Mol Biol Evol 43:msag117. https://doi.org/10.1093/molbev/msag117",
    "Xu Y, Liu S, Finnegan PM, Liu F, Ali I, Zhang H, Yang M (2024) Geographical variation and genetic diversity of *Parashorea chinensis* germplasm resources. Front Plant Sci 15:1452521. https://doi.org/10.3389/fpls.2024.1452521",
    "Zhou W, Armijos CE, Lee C, Lu R, Wang J, Ruhlman TA, Jansen RK, Jones AM, Jones CD (2023) Plastid genome assembly using long-read data. Mol Ecol Resour 23:1442–1457. https://doi.org/10.1111/1755-0998.13787",
]

# Shared verbatim declarations synchronized 100% between Title Page and Main Manuscript
ACK_TEXT = (
    "We thank the Management Board of Than Sa – Phuong Hoang Nature Reserve, Thai Nguyen Province, Vietnam, "
    "for permitting field leaf collection of *Parashorea chinensis* (VN1)."
)
CREDIT_TEXT = (
    "Conceptualization: Thi Thai Ha Dang, Phu Hung Nguyen, Phuc-Loi Luu; "
    "Methodology: Thi Thai Ha Dang, Gia-Huy Ha, Dai-Phu Ngo, Duc-Phuc Tran, Phu Hung Nguyen, Phuc-Loi Luu; "
    "Software and Formal Analysis: Gia-Huy Ha, Quang-Khai Nguyen, Phuc-Loi Luu; "
    "Investigation and Sequencing: Gia-Huy Ha, Hoang Nguyen Bui, Duc Thang Tran; "
    "Resources and Field Identification: Van Hung Hoang, Thi Thanh Huong Le; "
    "Validation: Dai-Phu Ngo, Duc-Phuc Tran, Thu Ngan Thi Ngo; "
    "Visualization: Gia-Huy Ha, Quang-Khai Nguyen; "
    "Writing – Original Draft: Gia-Huy Ha, Quang-Khai Nguyen, Phuc-Loi Luu; "
    "Writing – Review and Editing: All authors; "
    "Supervision: Phu Hung Nguyen, Phuc-Loi Luu. "
    "All authors read and approved the final manuscript."
)
COMPETING_TEXT = (
    "The authors declare that they have no competing financial or non-financial interests "
    "(no conflict of interest)."
)
ETHICAL_TEXT = (
    "Field leaf collection of *Parashorea chinensis* (VN1) in Than Sa – Phuong Hoang Nature Reserve, "
    "Thai Nguyen Province, Vietnam, was conducted with official permission from the reserve management board. "
    "The experiments comply with the current laws of the country in which they were performed. "
    "No human participants or animals were involved."
)
AI_TEXT = (
    "During the preparation of this work, the authors used Gemini (Google) in order to assist with English "
    "language polishing, manuscript formatting, and code documentation. After using this tool/service, the "
    "authors independently executed all analyses, verified all analytical outputs, statistical tests, figures, "
    "and biological interpretations, reviewed and edited the content as needed, and take full responsibility "
    "for the content of the published article."
)

TABLE1_HEADERS = ["Characteristic", "VN1 (Vietnam)", "CH1 (Yunnan)", "CH2 (Hainan, ex situ)"]
TABLE1_ROWS = [
    ["Geographic origin", "Thai Nguyen, Vietnam (Than Sa – Phuong Hoang NR)", "Yunnan, China", "Hainan, China (ex situ planting, introduced ~1978)"],
    ["Coordinates", "21.8433°N, 106.0106°E", "21.9220°N, 101.2550°E", "18.7000°N, 108.7833°E"],
    ["Provenance status", "Wild native (newly sequenced)", "Wild native (public)", "Ex situ introduced (public; Wang et al. 2024)"],
    ["Short-read platform & raw yield", "Illumina NextSeq 550 PE150 (7.2 Gb)", "Illumina PE150 (32.0 Gb)", "Illumina PE150 (79.65 Gb; SRR27435950)"],
    ["Long-read platform & raw yield", "Oxford Nanopore MinION V14 (9.71 Gb raw; N50 = 8.26 kb; error-space median Q17.7, mean Q18.1)", "Oxford Nanopore (57.9 Gb; N50 = 12.89 kb)", "PacBio CLR (124.89 Gb; SRR27435961 + SRR27435972; N50 = 23.95 kb)"],
    ["Mapped nuclear depth", "18.81× (Illumina) / 26.63× (ONT, competitive)", "Public reference", "~350× combined PacBio CLR (96× in SRR27435972 alone)"],
    ["Mapped plastid depth", "2,073.48× (Illumina) / 645.40× (ONT, competitive)", "Public reference", "Public reference"],
    ["Mapped short-read mtDNA depth (Chr1 / Chr2)", "604.53× / 680.73× (competitive)", "Public reference", "3,088.7× / 4,979.3× (Polypolish)"],
    ["Mapped long-read mtDNA depth (Chr1 / Chr2)", "156.43× / 173.58× (competitive ONT); 170× / 157× (150× downsampling Flye GFA Replicate 1)", "1,803× / 1,546× (Flye GFA); 2,159× / 3,348× (uncompetitive ONT)", "23× / 23× median genuine mtDNA (0.0117% of CLR bases); 24× / 21× (Flye GFA)"],
    ["Public accession (SRA / CNGBdb)", "PRJNA1448797 (SRA: SRR37932704 [ONT V14], SRR37932705 [Illumina]; WGS: JBXGQC000000000; cp: PZ311195; mt: PZ311196–PZ311197)", "CNGBdb: CNP0002104 (incl. pooled-tissue poly(A)+ RNA-seq CNR0420056; 21.62M pairs)", "NCBI: PRJNA1056647 (SRR27435950, SRR27435961, SRR27435972)"],
    ["Nuclear genome QC (VN1 companion resource)", "322.7 Mb (1,665 scaffolds; 305.0 Mb on Chr1–Chr7); Scaf N50 = 45.9 Mb; Contig N50 = 1.0 Mb; GC = 32.43%; Repeats = 41.42%; BUSCO embryophyta_odb12 = 97.5% Complete (S: 79.7%, D: 17.9%, F: 0.9%, M: 1.6%); 28,517 baseline / 28,492 artifact-cleaned PCGs", "Public reference (346.2 Mb; Tian et al. 2022)", "Public reference (Wang et al. 2024)"],
    ["Plastome QC (VN1 companion resource)", "151,970 bp circular (PZ311195); 84 CDS (77 unique), 8 rRNAs, 41 tRNAs, 1 pseudogene (rpl16)", "Public reference", "Public reference"],
]
TABLE1_NOTE = (
    "Competitive depths for VN1 were calculated via simultaneous mapping against nuclear (322.4 Mb pre-RagTag purged "
    "assembly; 322.7 Mb RagTag-scaffolded NCBI WGS JBXGQC000000000), plastid (152.0 kb), and mitochondrial (413.2 kb) "
    "assemblies. Despite 124.89 Gb raw PacBio CLR (~350× nuclear), CH2 exhibits severe organellar depletion (0.0117% "
    "genuine mtDNA bases, 23× median on both chromosomes), yielding 24×/21× in mt_CH2.gfa."
)

TABLE2_HEADERS = ["Genomic Feature", "VN1 (Vietnam)", "CH1 (Yunnan)", "CH2 (Hainan, ex situ)"]
TABLE2_ROWS = [
    ["Polished mitogenome size (bp)", "413,247 (Chr1: 242,413; Chr2: 170,834)", "413,217 (Chr1: 242,390; Chr2: 170,827)", "411,508 (Chr1: 241,193; Chr2: 170,315)"],
    ["Raw Flye GFA graph size (bp)ᵃ", "411,502 (241,426 + 170,076)", "411,487 (241,446 + 170,041)", "411,560 (241,236 + 170,324)"],
    ["GC content (%)", "44.87% (Chr1: 44.55%; Chr2: 45.32%)", "44.87% (Chr1: 44.55%; Chr2: 45.33%)", "44.81% (Chr1: 44.44%; Chr2: 45.33%)"],
    ["Assembled topology", "2 Circular chromosomes", "2 Circular chromosomes", "1 Circular (170.3 kb) + 1 Linear (241.2 kb)ᵇ"],
    ["Predominant in vivo REP_001 conformation", "99.13% REC (228/230 ONT reads; deposited PZ311196 frozen in collinear REF coordinate path)", "97.78% REF / 2.22% REC (70/3,159 ONT reads)", "100.0% REC (18/18 ZMWs; shares VN1 in vivo conformation)"],
    ["Collinearity vs. PZ311196 REF coordinate path", "Reference coordinate path", "100% collinear (0 inversions; 99.91% id)", "1 inversion (90,049 bp REC isomer; 99.86% id)"],
    ["Intact native mitochondrial PCGs", "36 unique intact native PCGs (36 intact CDS copies; incl. intact Chr1 sdh3 [393 bp] & sdh4 [489 bp])", "36 unique intact native PCGs", "36 unique intact native PCGs"],
    ["Native mitochondrial rRNAs", "3 (rrn5, rrn18, rrn26)", "3 (rrn5, rrn18, rrn26)", "3 (rrn5, rrn18, rrn26)"],
    ["Native mitochondrial tRNAs", "22", "22", "22"],
    ["Plastid-derived MTPT genes (excluded from native count)", "3 (ndhB and rrn16S in MTPT_block_003 on Chr2, plus trnW-CCA in MTPT_block_002 on Chr1)", "3 (ndhB, rrn16S, and homologous 74 bp trnW-CCA)", "3 (ndhB, rrn16S, and homologous 74 bp trnW-CCA)"],
    ["Truncated pseudogene relics (separate from intact PCGs)", "4 truncated relics (Chr2 sdh3 [92 bp, 36 bp], Chr1 sdh4 [57 bp], Chr2 rps12 [261 bp])", "4 truncated relics", "4 truncated relics"],
]
TABLE2_NOTE = (
    "ᵃFull-dataset raw Flye GFA graph size for VN1 is 411,502 bp (241,426 + 170,076 bp), whereas Fig. 2B renders the "
    "competitive 150× ONT downsampling benchmark Replicate 1 (412,828 bp: 242,485 + 170,343 bp; Online Resource 1, Table S7). "
    "ᵇCH2 open linear Chr1 reflects low PacBio CLR depth (21–24×), experimentally reproduced by downsampling VN1 ONT reads to ≤50×."
)


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill_hex)
    tcPr.append(shd)


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for side, val, sz, col in [
        ("top", "single", "12", "1F4E78"),
        ("bottom", "single", "12", "1F4E78"),
        ("insideH", "single", "4", "CCCCCC"),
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


def add_styled_word_table(doc, caption, headers, rows, note):
    add_rich_paragraph(doc, caption, font_size=10, space_before=10, space_after=4)
    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.autofit = True
    set_table_borders(tbl)
    col_widths = [Inches(1.65), Inches(1.95), Inches(1.45), Inches(1.45)]
    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    for j, h in enumerate(headers):
        cell = hdr_row.cells[j]
        cell.width = col_widths[j]
        set_cell_shading(cell, "1F4E78")
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        p.paragraph_format.line_spacing = 1.15
        run = p.add_run(h)
        run.bold = True
        run.font.name = "Times New Roman"
        run.font.size = Pt(9)
        run.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
    for i, rdata in enumerate(rows):
        row = tbl.rows[i + 1]
        bg = "F4F7FA" if i % 2 == 1 else "FFFFFF"
        for j, val in enumerate(rdata):
            cell = row.cells[j]
            cell.width = col_widths[j]
            if bg != "FFFFFF":
                set_cell_shading(cell, bg)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.line_spacing = 1.15
            run = p.add_run(val)
            run.bold = (j == 0)
            run.font.name = "Times New Roman"
            run.font.size = Pt(8.5)
    add_rich_paragraph(doc, note, italic=True, font_size=8.5, space_before=4, space_after=10)


def build_standalone_word_tables(out_dir):
    t1_doc = Document()
    set_doc_defaults(t1_doc)
    add_styled_word_table(
        t1_doc,
        "**Table 1** Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped sequencing depths of analyzed *Parashorea chinensis* accessions",
        TABLE1_HEADERS, TABLE1_ROWS, TABLE1_NOTE
    )
    p1 = os.path.join(out_dir, "Table_1_Provenance_and_Sequencing.docx")
    t1_doc.save(p1)

    t2_doc = Document()
    set_doc_defaults(t2_doc)
    add_styled_word_table(
        t2_doc,
        "**Table 2** Reconciled assembly metrics, topology, predominant *in vivo* conformation vs. deposited coordinate path, and standardized gene classification across *Parashorea chinensis* mitogenomes",
        TABLE2_HEADERS, TABLE2_ROWS, TABLE2_NOTE
    )
    p2 = os.path.join(out_dir, "Table_2_Mitogenome_Comparison.docx")
    t2_doc.save(p2)
    return p1, p2


def build_title_page(cfg):
    doc = Document()
    set_doc_defaults(doc)
    add_rich_paragraph(doc, cfg["title"], bold=True, font_size=14, space_after=8)
    add_rich_paragraph(doc, f"**Running Title:** {cfg['running_title']}", font_size=11, space_after=10)
    add_rich_paragraph(
        doc,
        "**Authors:** Thi Thai Ha Dang^1†^, Gia-Huy Ha^2†^, Dai-Phu Ngo^2^, Duc-Phuc Tran^3^, Quang-Khai Nguyen^2^, Thu Ngan Thi Ngo^4^, Hoang Nguyen Bui^5^, Duc Thang Tran^5^, Van Hung Hoang^6^, Thi Thanh Huong Le^6^, Phu Hung Nguyen^6\\*^, Phuc-Loi Luu^7\\*^",
        font_size=11, space_after=10
    )

    add_heading_custom(doc, "Affiliations", level=2)
    affs = [
        "^1^ International School, Thai Nguyen University, Thai Nguyen Province, Vietnam",
        "^2^ Precision Gene Joint Stock Company, Ho Chi Minh City, Vietnam",
        "^3^ Nong Lam University, Ho Chi Minh City, Vietnam",
        "^4^ Dong Thap University, Dong Thap Province, Vietnam",
        "^5^ Vietnam Petroleum Institute Branch – Center for Research and Development of Petroleum Safety and Environment, Vietnam",
        "^6^ Institute for Excellence in Education and Research, Thai Nguyen University, Thai Nguyen Province, Vietnam",
        "^7^ Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, Ho Chi Minh City, Vietnam",
    ]
    for a in affs:
        add_rich_paragraph(doc, a, font_size=10.5, space_after=3)

    add_rich_paragraph(
        doc,
        "^†^Equal Contribution: Thi Thai Ha Dang and Gia-Huy Ha contributed equally to this work and share first authorship.",
        italic=True, font_size=10.5, space_before=6, space_after=6
    )

    add_heading_custom(doc, "Corresponding Authors", level=2)
    add_rich_paragraph(
        doc,
        "^\\*^Dr. Phuc-Loi Luu (Lead Contact for Editorial Correspondence): Institute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, 01 Ly Thuong Kiet Street, Tan Son Nhat Ward, Ho Chi Minh City, Vietnam. Tel: (+84) 28 3869 0277. Fax: (+84) 28 3865 6715. Email: loilp@bvtn.org.vn",
        font_size=10.5, space_after=4
    )
    add_rich_paragraph(
        doc,
        "^\\*^Dr. Phu Hung Nguyen: Institute for Excellence in Education and Research, Thai Nguyen University, Thai Nguyen Province, Vietnam. Email: phuhungnguyen@tnu.edu.vn",
        font_size=10.5, space_after=8
    )

    add_heading_custom(doc, "Author ORCID iDs", level=2)
    for o in [
        "Gia-Huy Ha: https://orcid.org/0009-0000-1621-4554",
        "Dai-Phu Ngo: https://orcid.org/0009-0000-1027-939X",
        "Quang-Khai Nguyen: https://orcid.org/0009-0003-4884-1722",
        "Thu Ngan Thi Ngo: https://orcid.org/0009-0009-4859-9482",
        "Phu Hung Nguyen: https://orcid.org/0009-0004-3130-6405",
        "Phuc-Loi Luu: https://orcid.org/0000-0001-8045-718X",
    ]:
        add_rich_paragraph(doc, o, font_size=10.5, space_after=2)

    add_heading_custom(doc, "Acknowledgments", level=2)
    add_rich_paragraph(doc, ACK_TEXT, font_size=10.5, space_after=6)

    add_heading_custom(doc, "Author Contributions", level=2)
    add_rich_paragraph(doc, CREDIT_TEXT, font_size=10.5, space_after=6)

    add_heading_custom(doc, "Statements and Declarations", level=2)
    add_rich_paragraph(doc, "**Funding:** The authors declare that no funds, grants, or other external financial support were received during the preparation of this manuscript.", font_size=10.5, space_after=4)
    add_rich_paragraph(doc, f"**Competing Interests:** {COMPETING_TEXT}", font_size=10.5, space_after=4)
    add_rich_paragraph(doc, f"**Ethical Standards:** {ETHICAL_TEXT}", font_size=10.5, space_after=4)
    add_rich_paragraph(doc, f"**Declaration of Generative AI Assistance:** {AI_TEXT}", font_size=10.5, space_after=4)
    add_rich_paragraph(doc, "**Data and Code Availability:** Raw VN1 sequencing reads are deposited in NCBI SRA under BioProject PRJNA1448797 (SRR37932704, SRR37932705); the baseline nuclear WGS assembly is available at DDBJ/ENA/GenBank JBXGQC000000000 (version JBXGQC010000000); finalized VN1 plastid and mitochondrial assemblies are deposited under GenBank PZ311195 and PZ311196–PZ311197. Comparative mitogenomes (including the predominant *in vivo* REC-oriented VN1 Chr1 FASTA), Bandage graphs, GFF3 annotations, and supplementary tables are archived on Figshare (https://doi.org/10.6084/m9.figshare.31938579), and the complete Pixi-locked pipeline is openly available at https://github.com/huyha1314/P_chinensis_mitogenome.", font_size=10.5, space_after=4)

    out_p = os.path.join(cfg["out_dir"], f"Title_page_{cfg['code']}.docx")
    doc.save(out_p)
    return out_p


def build_cover_letter(cfg):
    doc = Document()
    set_doc_defaults(doc)
    for section in doc.sections:
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)

    add_rich_paragraph(doc, "December 23, 2026", font_size=10.5, space_after=6)
    add_rich_paragraph(doc, f"Dear Editor-in-Chief,\n*{cfg['name']}*", font_size=10.5, space_after=6)
    add_rich_paragraph(doc, cfg["cover_opening"].format(title=cfg["title"]), font_size=10.5, space_after=6)
    add_rich_paragraph(doc, cfg["cover_pitch"], font_size=10.5, space_after=6)
    add_rich_paragraph(doc, f"Our study delivers four concise, quantitative advances aligned with *{cfg['name']}*:", font_size=10.5, space_after=3)

    bullets = [
        "**1. Experimental proof that organellar depletion mimics linear chromosomes:** Auditing 124.89 Gb of CH2 PacBio CLR data revealed extreme technical depletion (0.0117% genuine mtDNA; 23× median), and controlled VN1 ONT downsampling (150× to 15×; 15 assemblies) reproduced CH2's exact \"1-circle + 1-linear\" graph in 3/3 replicates at ≤50×.",
        "**2. Single-molecule phasing of repeat-mediated substoichiometric shifting (SSS):** ZMW-deduplicated and NUMT-deconvolved phasing across inverted repeat REP_001 (505 bp) proved that wild Vietnam VN1 (99.13% REC) and *ex-situ* Hainan CH2 (100.0% REC; 18 unique ZMWs) share the same predominant *in vivo* conformation opposite wild Yunnan CH1 (2.22% REC), alongside four conserved minor active repeats.",
        "**3. 2D ONT physical IGT validation and competitive three-compartment RNA-seq masking:** Our ONT junction gate verified 157 NUPTs and 150 NUMTs while exposing a 105.3 kb mis-scaffolded Chr3 nuclear artifact absent from CH1. Competitive RNA-seq masking (21.62M pairs) proved 77.8% of unmasked mitochondrial RNA alignments are plastid, nuclear, or ambiguous artifacts, empirically validated 48/50 covered C-to-U editing sites (96.0%) plus seven genomically confirmed novel sites (57/57 identical genomic C in VN1 and CH1) and 13 splice junctions (2 trans, 11 cis), and documented 18 co-transcribed chimeric nuclear–IGT loci (22/22 conserved in CH1).",
        "**4. Multi-matrix phylogenomics and RNA-edit-controlled selection testing:** A 69-gene plastid CDS phylogeny achieved 100% concordance with the nuclear tree, while four mitochondrial matrices (including 459 masked RNA-editing sites), AU tests, gCF/sCF mapping, RNA-edit-masked *dN/dS*, and BH-FDR HyPhy MEME (0 significant codons) confirmed pervasive purifying selection.",
    ]
    for b in bullets:
        p = add_rich_paragraph(doc, b, font_size=10, space_after=3)
        p.paragraph_format.line_spacing = 1.25

    add_rich_paragraph(
        doc,
        "All data and our Pixi-locked pipeline are archived in NCBI (PRJNA1448797: SRR37932704–SRR37932705; JBXGQC000000000; PZ311195–PZ311197), Figshare (https://doi.org/10.6084/m9.figshare.31938579), and GitHub (https://github.com/huyha1314/P_chinensis_mitogenome). This manuscript is original, not under consideration elsewhere, approved by all authors, and free of competing interests.",
        font_size=10, space_before=4, space_after=6
    )
    add_rich_paragraph(doc, f"Thank you for considering our manuscript for *{cfg['name']}*.", font_size=10.5, space_after=6)
    add_rich_paragraph(
        doc,
        "Sincerely,\n**Dr. Phuc-Loi Luu** (on behalf of all co-authors)\nInstitute for Applied Research in Health Sciences and Aging (ARiHA), Thong Nhat Hospital, Ho Chi Minh City, Vietnam | Email: loilp@bvtn.org.vn",
        font_size=10, space_after=2
    )

    out_p = os.path.join(cfg["out_dir"], f"Cover_letter_{cfg['code']}.docx")
    doc.save(out_p)
    cl_wc = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Cover letter = {cl_wc} words (~1 page)")
    return out_p


def build_main_manuscript(cfg):
    doc = Document()
    set_doc_defaults(doc)
    add_page_number_footer(doc)

    # Assert strict Springer limits BEFORE building!
    abs_plain = re.sub(r"\*|\^|\{sub:|\}", "", cfg["abstract"])
    abs_wc = len(abs_plain.split())
    assert 150 <= abs_wc <= 250, f"{cfg['code']} Abstract word count {abs_wc} outside Springer 150-250 limit!"
    assert 4 <= len(cfg["keywords"]) <= 6, f"{cfg['code']} Keywords count {len(cfg['keywords'])} outside 4-6 limit!"

    # Title
    add_rich_paragraph(doc, cfg["title"], bold=True, font_size=14, space_after=10)

    # Abstract + Keywords
    add_heading_custom(doc, "Abstract", level=1)
    add_rich_paragraph(doc, cfg["abstract"], space_after=8)
    add_rich_paragraph(doc, "**Keywords:** " + "; ".join(cfg["keywords"]), space_after=12)

    # 1. INTRODUCTION
    add_heading_custom(doc, "Introduction", level=1)
    add_rich_paragraph(
        doc,
        "*Parashorea chinensis* Wang Hsie (Dipterocarpaceae, subfamily Dipterocarpoideae) is an endangered emergent canopy tree reaching 40–60 m in height across seasonal tropical rainforests of northern Vietnam and southwestern China (Van Der Velden et al. 2014; Ghazoul 2016). Belonging to tribe Shoreae (the *Shorea*–*Hopea*–*Parashorea* complex), *P. chinensis* sits within a rapid Cenozoic radiation characterized by complex evolutionary relationships, incomplete lineage sorting (ILS), and reticulation (Ashton and Heckenhauer 2022; Tian et al. 2022; Wang et al. 2024). Although chromosome-scale nuclear genomes and plastomes have clarified Dipterocarpoideae systematics (Tian et al. 2022; Wang et al. 2024), mitochondrial genome structure and intra-species recombination dynamics remain far less resolved (Su et al. 2025)."
    )
    add_rich_paragraph(
        doc,
        "Plant mitochondrial genomes (mitogenomes) display a classic evolutionary contrast: coding sequences evolve at remarkably low nucleotide substitution rates (Wolfe et al. 1987), yet chromosome structure rearranges rapidly through homologous recombination across repetitive DNA (Gualberto and Newton 2017; Kozik et al. 2019). Rather than existing as a single static master circle, many plant mitogenomes persist *in vivo* as multipartite circular or branched molecules whose alternative structural isomers shift sharply in relative abundance between individuals or generations—a nuclear-regulated process known as substoichiometric shifting (SSS) (Maréchal and Brisson 2010; Woloszynska 2010; Gualberto and Newton 2017). A recent Dipterocarpoideae pan-mitogenome survey confirmed widespread multichromosomal architectures, repeat proliferation, and mitochondrial plastid transfers (MTPTs) across *Shorea*, *Hopea*, *Dipterocarpus*, and *Vatica* (Su et al. 2025), making *P. chinensis* an ideal focal system to resolve how repeat-mediated recombination operates within a single species."
    )
    add_rich_paragraph(
        doc,
        "Crucially, however, comparative plant mitogenomics from whole-genome sequencing (WGS) and poly(A)+ RNA-seq datasets faces four recurring technical traps that can masquerade as biological divergence. First, long-read libraries optimized for nuclear assemblies often apply nuclei-enriched DNA extraction and >20 kb size selection, severely depleting organellar DNA even in >100 Gb datasets; low mitochondrial coverage can leave circular chromosomes unclosed and mimic linear molecules. Second, orientation-blind whole-genome alignments can shatter collinear chromosomes into artificial inversions. Third, nuclear genomes harbor abundant plastid (NUPT) and mitochondrial (NUMT) insertions (Timmis et al. 2004; Hazkani-Covo et al. 2010); without multi-compartment competitive mapping and physical long-read flanking validation, mis-scaffolded organellar contigs inflate NUMT catalogs and bias mitochondrial read mapping. Fourth, unmasked mitochondrial transcriptome alignments suffer massive cross-mapping from abundant chloroplast transcripts and co-transcribed nuclear NUMTs, while mitochondrial phylogenies and selection scans require explicit control for C-to-U RNA editing, pseudogenes, and multiple testing (Gualberto and Newton 2017; Kosakovsky Pond et al. 2020)."
    )
    add_rich_paragraph(
        doc,
        "To separate genuine mitochondrial biology from assembly and mapping artifacts, we generated a matched three-compartment hybrid genome resource (nuclear, plastid, and mitochondrial) for a wild native Vietnamese *P. chinensis* tree (VN1) and analyzed it alongside two public Chinese accessions—a wild native Yunnan tree (CH1, including its paired-end transcriptome) and an *ex-situ* tree introduced to Hainan Island in 1978 (CH2; Wang et al. 2024)—plus 13 Dipterocarpoideae relatives (Su et al. 2025). Specifically, we addressed four objectives: (1) establish the canonical bipartite architecture and standardized gene repertoire of *P. chinensis* and test experimentally whether organellar depletion explains CH2's open assembly graph; (2) quantify *in vivo* repeat-mediated isomerism and substoichiometric shifting at single-molecule resolution across all three accessions; (3) diagnose the evolutionary basis of cytonuclear and mitochondrial phylogenomic discordance while testing mitochondrial PCGs for RNA editing and purifying constraint; and (4) construct a physically ONT-validated three-compartment IGT atlas and empirically validate C-to-U RNA editing, cis-/trans-splicing, and chimeric nuclear–IGT co-transcription using competitively masked RNA-seq."
    )

    # 2. MATERIALS AND METHODS
    add_heading_custom(doc, "Materials and Methods", level=1)

    add_heading_custom(doc, "Plant Material, Sequencing, and Comparative Datasets", level=2)
    voucher_clause = (
        "Taxonomic identification of VN1 was confirmed in the field by co-authors Van Hung Hoang and Thi Thanh Huong Le "
        "(voucher specimen records archived at Thai Nguyen University; collection conducted in compliance with Vietnamese "
        "national biodiversity regulations and Nature Reserve permissions)."
    )
    add_rich_paragraph(
        doc,
        f"Fresh leaf tissue was collected from a single mature wild native *Parashorea chinensis* tree (designated VN1; ~40–60 m emergent canopy individual with buttressed trunk and fissured grayish-brown bark) in Than Sa – Phuong Hoang Nature Reserve, Thai Nguyen Province, Vietnam (21.8433°N, 106.0106°E; Fig. 1; Table 1) with permission from the reserve management board. {voucher_clause} High-molecular-weight genomic DNA was extracted using an optimized CTAB/in-house protocol, quantified via Qubit fluorometry and NanoDrop spectrophotometry (A260/280 ≥ 1.8), and subjected to paired-end short-read sequencing (Illumina NextSeq 550 PE150; NEBNext Ultra II DNA Library Prep Kit; 7.2 Gb raw yield) and long-read sequencing (Oxford Nanopore MinION with Native Barcoding Kit 24 V14, R10.4.1 chemistry, super-accuracy basecalling model dna_r10.4.1_e8.2_400bps_sup@v5.2.0; 9.71 Gb raw yield across 3,407,973 reads, N50 = 8.26 kb, error-space median read quality Q17.7, mean Q18.1)."
    )
    add_rich_paragraph(
        doc,
        "For intraspecific comparison, public whole-genome sequencing datasets and nuclear assemblies were retrieved for two Chinese *P. chinensis* accessions: (i) CH1, a wild native mainland individual from Yunnan, China (21.9220°N, 101.2550°E; CNGBdb: CNP0002104; 32.0 Gb Illumina PE150 and 57.9 Gb ONT reads, N50 = 12.89 kb), and (ii) CH2, an *ex-situ* planted individual sampled on Hainan Island, China, where *P. chinensis* has no natural wild populations following its introduction in 1978 (18.7000°N, 108.7833°E; NCBI BioProject PRJNA1056647; Wang et al. 2024; 79.65 Gb Illumina PE150 [SRR27435950] and 124.89 Gb combined PacBio CLR subreads across SRR27435961 [90.97 Gb] and SRR27435972 [33.92 Gb], N50 = 23.95 kb). For family-level phylogenomic and comparative analyses, mitogenomes, nuclear proteomes, and plastomes for 13 additional Dipterocarpoideae species and the Malvales outgroup *Theobroma cacao* were obtained from Su et al. (2025; Figshare DOI: 10.6084/m9.figshare.27999281) and NCBI GenBank RefSeq."
    )

    add_heading_custom(doc, "Three-Compartment Assembly, Competitive Depth Profiling, and Standardized Annotation", level=2)
    add_rich_paragraph(
        doc,
        "For VN1, the complete plastome (151,970 bp; 84 CDS [77 unique], 8 rRNAs, 41 tRNAs, and 1 pseudogene [*rpl16*]; deposited under GenBank PZ311195) was assembled via hybrid integration of GetOrganelle v1.7.7.1 (-F embplant_pt; Jin et al. 2020) and ptGAUL v1.0.5 (Zhou et al. 2023) guided by NC_046579.1 and annotated with GeSeq (Tillich et al. 2017) and Artemis v18.2.0 (Carver et al. 2012). The haploid nuclear genome (322.7 Mb final RagTag-scaffolded length across 1,665 scaffolds [322.4 Mb pre-RagTag purged contig length used for competitive baseline depth profiling]; 305.0 Mb anchored to seven chromosome-scale pseudomolecules Chr1–Chr7; scaffold N50 = 45.9 Mb, contig N50 = 1.0 Mb, GC = 32.43%, repeats = 41.42%, BUSCO *embryophyta_odb12* = 97.5% Complete [S: 79.7%, D: 17.9%, F: 0.9%, M: 1.6%; Manni et al. 2021], and 28,517 EVidenceModeler protein-coding genes in the unfiltered baseline [28,492 verified nuclear genes after excluding 25 spurious mitochondrial ORFs inside NUMT_block_051]; GenBank JBXGQC000000000, baseline version JBXGQC010000000; Table 1) was assembled from ONT reads using Flye v2.9.7-b1802 (Kolmogorov et al. 2020), purged for allelic redundancy with purge_dups v1.2.6 (Guan et al. 2020), scaffolded against the syntenic seven-chromosome CH1 nuclear backbone with RagTag v2.1.0 (Alonge et al. 2022), short-read polished using bwa-mem2 (Vasimuddin et al. 2019) and Polypolish v0.6.1 (Wick and Holt 2022), repeat-masked with RepeatModeler2/RepeatMasker (Flynn et al. 2020) and Tandem Repeats Finder (Benson 1999), and annotated by integrating homology alignments (DIAMOND v2.1.21, Miniprot v0.18; Buchfink et al. 2021; Li 2023) and *ab initio* AUGUSTUS v3.5.0 models (Stanke et al. 2008) in EVidenceModeler v2.1.0 (Haas et al. 2008). Preliminary mitochondrial graphs were constructed with GetOrganelle (short reads) and Flye (--meta, long reads), inspected in Bandage v0.9.0 (Wick et al. 2015), polished for three rounds with Polypolish, and annotated via PMGA (Li et al. 2025) with manual curation in Artemis and BLAST+ v2.17.0+ (Camacho et al. 2009)."
    )
    add_rich_paragraph(
        doc,
        "To prevent coverage inflation caused by dividing whole-genome base yields by organellar genome lengths, we performed simultaneous competitive mapping of VN1 Illumina PE150 reads (bwa-mem2 mem) and VN1 ONT V14 reads (minimap2 v2.31-r1302 -ax map-ont; Li 2018) against a concatenated three-compartment reference (VN1 nuclear + plastid + canonical 413,247 bp mitogenome; GenBank PZ311196–PZ311197). Primary alignments processed with SAMtools v1.24 (Danecek et al. 2021) and BEDTools v2.31.1 (Quinlan and Hall 2010) were used to quantify mapped depth per compartment and extract competitive mitochondrial read sets (61,106 primary ONT alignments across Chr1 and Chr2, corresponding to 63,664 total extracted alignment records including supplementary segments, plus competitive paired Illumina alignments). For CH2, genuine mitochondrial read fractions were quantified directly from all 124.89 Gb of raw PacBio CLR reads (SRR27435961 + SRR27435972) mapped via minimap2 (-ax map-pb) against the canonical VN1 mitogenome (filtering primary alignments with flag -F 2308 and ≥50% read alignment coverage to separate genuine mtDNA from partial nuclear NUMT and plastid MTPT spikes), and cross-checked against CH2 Polypolish Illumina depths (SRR27435950) and the CH2 Flye assembly graph. All annotated mitochondrial features across VN1, CH1, and CH2 were programmatically audited and standardized into five mutually exclusive categories: intact native PCGs, native rRNAs (*rrn5*, *rrn18*, *rrn26*), native tRNAs, pseudogenes/truncated fragments, and plastid-derived MTPT genes (*ndhB*, plastid-type *rrn16S*, and the homologous 74 bp MTPT_block_002 *trnW-CCA* copy uniformly excluded from native counts across all three accessions; Table 2; Table S1)."
    )

    add_heading_custom(doc, "In-Silico ONT Downsampling Benchmark", level=2)
    add_rich_paragraph(
        doc,
        "To test directly whether low long-read coverage alone reproduces CH2's \"1-circle + 1-linear\" assembly graph, competitive VN1 ONT V14 mitochondrial reads (78.35 Mb total raw bases across the extracted read set, corresponding to ~189× raw bases including soft-clipped flanks and 156.4×/173.6× aligned depth across Chr1/Chr2) were randomly subsampled by whole-read fraction using seqtk v1.5-r133 to five nominal target depths scaled to the 413,247 bp mitogenome—150× (sampling fraction 0.7912), 100×, 50×, 25× (matching CH2's genuine PacBio CLR depth), and 15×—with three independent random seeds per depth (15 assemblies total). Each replicate was assembled *de novo* using Flye v2.9.7-b1802 (--nano-hq --meta -g 450k) under identical parameters. Because seqtk subsamples intact long reads (including soft-clipped flanking bases), realized Flye graph coverage at the nominal 150× target reached 170.0× on Chr1 (242,485 bp) and 157.0× on Chr2 (170,343 bp) in Replicate 1 (412,828 bp total; full-dataset raw Flye graph = 411,502 bp; Table 2), which was rendered in Bandage v0.9.0 for visual comparison (Fig. 2B, E; Table S7)."
    )

    add_heading_custom(doc, "Oriented Synteny, Three-Accession Single-Molecule Recombination, and Competitive Heteroplasmy", level=2)
    add_rich_paragraph(
        doc,
        "To avoid multi-way alignment fragmentation and reverse-complement orientation artifacts, pairwise whole-mitogenome alignments were anchored to the standardized collinear coordinate path shared with wild Yunnan CH1; GenBank accession PZ311196 was frozen in this standardized collinear CH1 coordinate frame prior to single-molecule phasing to ensure consistent cross-accession indexing, while VN1's predominant *in vivo* REC isomer orientation is quantified explicitly below and archived as a standalone REC-oriented FASTA (mt_VN1_Chr1_REC_predominant_in_vivo.fasta, verified 100% collinear with zero inversions against CH2 Chr1 via nucmer) on Figshare and GitHub. Pairwise alignments were computed with nucmer v4.0.1 and delta-filter -1 (MUMmer4 1-to-1 best alignments; Marçais et al. 2018) against CH1, strand-oriented CH2 (reverse-complementing CH2 Chr1 to match the master coordinate strand), and four comparative Dipterocarpoideae mitogenomes (*Shorea roxburghii*, *Hopea odorata*, *Dipterocarpus alatus*, and *Vatica rassak*). All intra- and inter-chromosomal repeats ≥100 bp with ≥90% identity in VN1 were detected by self-BLASTN (E-value ≤ 1 × 10^-5^), identifying 11 non-redundant repeat pairs (REP_001–REP_011; Table S2a)."
    )
    add_rich_paragraph(
        doc,
        "To directly quantify *in vivo* repeat-mediated recombination stoichiometry without cross-repeat MAPQ competition, we constructed an independent four-template junction panel for each repeat pair—two reference conformations (REF1 = L1–R1–T1, REF2 = L2–R2–T2) and two reciprocal recombined conformations (REC1 = L1–R1–T2, REC2 = L2–R2–T1) with 2,000 bp circular flanks—and aligned long reads from all three accessions using minimap2 (-ax map-ont -N 4 -p 0.5 for VN1 and CH1; -ax map-pb for CH2). A read was counted as unambiguously spanning a conformation only if it extended ≥200 bp into unique flanking sequence on both sides of the repeat, met platform divergence thresholds (≤12% VN1 ONT V14, ≤16% CH1 ONT, ≤22% CH2 PacBio CLR), and beat the runner-up conformation by ≥20 alignment-score (AS) points. Two strict artifact controls were applied: (i) for CH2 PacBio CLR, consecutive SRA subreads from the same Zero-Mode Waveguide (ZMW) polymerase molecule (same SRA run, spot gap ≤15) were collapsed into single unique ZMW molecules; and (ii) for VN1 at REP_001, because an unvalidated 105.3 kb Chr3 scaffold artifact (NUMT_block_051) shares 100% homology across Chr1: 63.4–153.4 kb and diverted REC-conformation reads during competitive extraction, we audited both competitive and full raw uncompetitive VN1 ONT reads (≤12% and strict ≤2% divergence) alongside pure VN1 ONT Flye assembly orientation."
    )
    add_rich_paragraph(
        doc,
        "For short-read depth uniformity and heteroplasmy screening in VN1, competitive Illumina alignments were filtered strictly to properly paired primary reads (MAPQ ≥ 30), masking all mitochondrial intervals sharing ≥80% sequence identity with nuclear NUMTs or plastid MTPTs (BEDTools), followed by low-frequency variant calling in BCFtools v1.24 (Danecek et al. 2021; depth ≥50×, alternate allele count ≥5, minor allele frequency 2–48%, strand-bias filtered)."
    )

    add_heading_custom(doc, "Three-Compartment Phylogenomics, Concordance Factors, RNA Editing, and Selection Analysis", level=2)
    add_rich_paragraph(
        doc,
        "To resolve plastid phylogeny cleanly without whole-plastome small single-copy (SSC) inversion artifacts or draft-sequence contamination (the available *Dipterocarpus zeylanicus* draft plastome contained 86.89% gaps/frameshifts and was excluded from the plastid tree), 69 shared intact plastid protein-coding genes (57,006 nt) were extracted from 15 complete GenBank plastomes (VN1, CH1, CH2, 11 Dipterocarpoideae species, and *Theobroma cacao*), aligned with MAFFT v7.526 (--auto; Katoh and Standley 2013), trimmed with trimAl v1.5.rev1 (-automated1; Capella-Gutiérrez et al. 2009), and inferred under partitioned maximum likelihood in IQ-TREE v3.1.4 (-m MFP, 1,000 SH-aLRT and 1,000 UFBoot replicates; Wong et al. 2026) alongside single-locus gene trees for gene and site concordance factor estimation (gCF and sCF; Minh et al. 2020). The 16-taxon nuclear single-copy ortholog species tree inferred via OrthoFinder v3.1.3 (Emms and Kelly 2019; pruned to 15 taxa for direct plastid comparison) served as the nuclear species reference."
    )
    add_rich_paragraph(
        doc,
        "For mitochondrial phylogenomics, 33 intact orthologous native mitochondrial PCGs shared across ≥13/16 taxa (30,336 nt / 10,112 codons; excluding MTPT-derived *ndhB*, plus *sdh3*, *sdh4*, and *rps7*, which lack intact full-length orthologs across ≥13/16 comparative Dipterocarpoideae taxa) were codon-aligned via translated amino-acid alignments (MAFFT --auto) and back-translation. Four sensitivity matrices were analyzed in IQ-TREE v3.1.4: M1 (unpartitioned nucleotides), M2 (codon-position partitioned nucleotides), M3 (nucleotides with all 459 mapped VN1 C-to-U RNA-editing sites masked as N), and M4 (concatenated amino acids, 10,112 aa). Topological conflict between mitochondrial, nuclear, and plastid trees was formally tested using Approximately Unbiased (AU) tests (10,000 RELL replicates; Shimodaira 2002) on both 16-taxon and 15-taxon alignments, accompanied by mitochondrial gCF and sCF mapping onto both mitochondrial and nuclear topologies. Post-transcriptional C-to-U RNA-editing sites across all 36 unique intact native PCGs in VN1 were predicted using DeepRedMt (Edera et al. 2021; excluding MTPT *ndhB* and truncated pseudogene relics), yielding 469 predicted sites across 35 edited intact native PCGs plus unedited *rps14* (0 predicted sites; Table S6c). Episodic diversifying selection across all 33 orthologous intact PCGs (10,112 codons) was tested with HyPhy v2.5.104 MEME (Murrell et al. 2012; Kosakovsky Pond et al. 2020) using per-gene pruned species trees, followed by global Benjamini–Hochberg false discovery rate (BH-FDR) correction across all tested codons (Benjamini and Hochberg 1995), overlap checking against VN1 RNA-editing sites, extraction of gene-wide MG94 *dN/dS* ratios alongside nonsynonymous/synonymous variable codon counts and tree lengths, and an explicit sensitivity re-estimation of MG94 *dN/dS* after masking all predicted VN1 C-to-U RNA-editing codons as NNN (Table S6a–b)."
    )

    add_heading_custom(doc, "Deduplicated Three-Compartment IGT Atlas and Physical ONT Junction Validation", level=2)
    add_rich_paragraph(
        doc,
        "Inter-compartmental DNA transfers in VN1—MTPTs (plastid-to-mitochondrion), NUPTs (plastid-to-nucleus), and NUMTs (mitochondrion-to-nucleus)—were identified using BLASTN v2.17.0+ (E-value ≤ 1 × 10^-5^, ≥80% identity, ≥100 bp) with a strict single-IR plastome query (removing IRb) and BEDTools merge (gap ≤500 bp) to eliminate inverted-repeat double-counting and fragmented self-hits across nuclear Chr1–Chr7. Nuclear genomic insertion context was classified hierarchically using VN1 EVidenceModeler GFF3 annotations to explicitly separate predicted organellar ORFs residing inside recent IGT blocks (≥80% of gene span inside IGT) from true host nuclear exon overlaps, host intron overlaps, and intergenic insertions. To distinguish genuine nuclear integrations from mis-scaffolded organellar contigs, all VN1 ONT V14 reads were mapped to the unfiltered baseline seven-chromosome nuclear assembly (JBXGQC010000000; minimap2 -ax map-ont), constructing a two-dimensional physical verification gate combining interior/flanking ONT read depth with ≥3 independent primary ONT reads bridging ≥200 bp into both unique nuclear flank and IGT interior at left and right boundaries (Tables S3–S5)."
    )

    add_heading_custom(doc, "Competitive Three-Compartment RNA-seq Validation", level=2)
    add_rich_paragraph(
        doc,
        "To empirically validate mitochondrial post-transcriptional processing and chimeric nuclear–IGT expression without organellar-nuclear cross-mapping bias, we retrieved the public *P. chinensis* pooled-tissue poly(A)+ Illumina PE150 transcriptome from wild Yunnan CH1 (Tian et al. 2022; CNGBdb CNP0002104, run CNR0420056; 21,619,494 read pairs, MD5-verified). Reads were aligned with HISAT2 v2.2.3 (Kim et al. 2019) in two parallel modes: (i) unmasked against the canonical VN1 mitogenome alone, and (ii) competitively against a three-compartment reference (VN1 nuclear Chr1–Chr7 with the unvalidated 105.3 kb Chr3 artifact NUMT_block_051 N-masked so genuine mitochondrial transcripts were not diverted—while the remaining eight small unvalidated blocks (232–3,214 bp, totaling 7.9 kb) were excluded from the verified chimeric IGT screen and archived together with NUMT_block_051 in a reusable masking BED file (VN1_JBXGQC010000000_rejected_IGT_mask.bed on Figshare and GitHub)—plus VN1 plastome and canonical mitogenome; --dta --un-conc-gz). Mutually exclusive read-fate tracking keyed by exact (read-name, mate) identity partitioned all 20,911 primary unmasked mitochondrial alignments into non-overlapping categories summing to exactly 100.0%: plastid MTPT, nuclear NUMT, ambiguous mitochondrial (MAPQ < 20), unmapped in competitive mode, and clean uniquely mitochondrial (MAPQ = 60). Empirical C-to-U RNA editing across every coding cytosine of all intact native PCGs was quantified from competitive MAPQ ≥ 20 alignments (SAMtools mpileup -Q 20 -q 20), calling empirically edited sites at depth ≥5×, ≥2 edited reads, ≥5% efficiency, and one-sided binomial *p* < 0.01 against a 1% error floor, and cross-referencing against exact DeepRedMt predictions (populating boundary probabilities directly from DeepRedMt output; Table S9b). To eliminate any cross-accession (CH1 RNA-seq mapped to VN1 genome) DNA SNP confounding, all 57 empirically evaluated RNA-editing sites (48 validated, 7 novel, and 2 unvalidated *ccmFN* sites) were queried directly with ±20 bp flanking context against the CH1 mitogenome DNA assembly. Cis- and trans-spliced mature exon–exon junctions were quantified by mapping competitive mitochondrial plus unmapped pairs (minimap2 -ax sr) against constructed mature spliced CDS templates, requiring ≥12 bp overhang across both flanking exons, and classifying each individual junction strictly by genomic intron contiguity (cis-spliced vs. trans-spliced). Finally, chimeric nuclear–IGT co-transcription across all 150 verified NUMTs and 157 verified NUPTs was scored via competitive MAPQ ≥ 20 reads spanning ≥15 bp across nuclear–IGT boundaries alongside StringTie v3.0.3 transcript assemblies (Pertea et al. 2015; Table S9a–d); all chimeric verified IGT blocks plus ±200 bp nuclear flanks were verified against the public CH1 nuclear genome via BLASTN (requiring ≥95% identity across ≥85% span). All scripts ran inside a locked Pixi environment with verified software versions logged in Table S8."
    )

    # 3. RESULTS
    add_heading_custom(doc, "Results", level=1)

    add_heading_custom(doc, "Conserved Bipartite Mitogenome Architecture and Standardized Gene Repertoire", level=2)
    add_rich_paragraph(
        doc,
        "Hybrid long- and short-read assembly resolved the *Parashorea chinensis* VN1 three-compartment resource into a 322.7 Mb nuclear genome (scaffold N50 = 45.9 Mb, contig N50 = 1.0 Mb, 97.5% BUSCO *embryophyta_odb12* completeness, 28,517 EVidenceModeler genes; GenBank JBXGQC000000000), a 151,970 bp circular plastome (84 CDS, 8 rRNAs, 41 tRNAs; GenBank PZ311195; Table 1), and a bipartite circular mitogenome totaling 413,247 bp (GC 44.87%; Fig. 1; Fig. 2A–B; GenBank PZ311196–PZ311197). Mitogenome Chromosome 1 spans 242,413 bp (GC 44.55%) and Chromosome 2 spans 170,834 bp (GC 45.32%) (Fig. 3; Table 2). Standardizing feature classification across VN1, wild Yunnan CH1 (413,217 bp), and *ex-situ* Hainan CH2 (411,508 bp) revealed 100% conservation of native coding and RNA gene content across all three accessions: once the three plastid-derived MTPT genes (*ndhB* and plastid-type *rrn16S* within MTPT_block_003 on Chr2, plus the homologous 74 bp *trnW-CCA* copy within MTPT_block_002 spaced identically 21,671 bp from the 75 bp native *trnW-CCA* copy across VN1, CH1, and CH2) and four separate short truncated pseudogene relics (Chr2 *sdh3* fragments of 92 bp and 36 bp, Chr1 *sdh4* fragment of 57 bp, and Chr2 *rps12* fragment of 261 bp—each representing truncated frames lacking intact ORFs) are separated, all three accessions share exactly 36 unique intact native mitochondrial PCGs (36 intact CDS copies in VN1, including full-length intact Chr1 *sdh3* [393 bp, 130 aa] and *sdh4* [489 bp, 162 aa]), three native rRNAs (*rrn5*, *rrn18*, *rrn26*), and 22 native tRNAs (Fig. 3; Table 2; Online Resource 1, Table S1)."
    )
    add_rich_paragraph(
        doc,
        "Simultaneous competitive mapping against VN1's three genomic compartments established accurate baseline sequencing depths (Table 1). In VN1, Illumina PE150 reads (7.2 Gb) yielded 18.8× nuclear, 2,073.5× plastid, and 604.5×/680.7× (Chr1/Chr2) mitochondrial coverage (mtDNA/nuclear ratio ~34×). Corresponding ONT V14 reads (9.71 Gb raw; N50 = 8.26 kb; error-space median Q17.7, mean Q18.1) achieved 26.6× nuclear, 645.4× plastid, and 156.4×/173.6× competitive mitochondrial coverage (mtDNA/nuclear ~6–8×), matching the normal organellar enrichment observed in wild Yunnan CH1 ONT data (57.9 Gb; ~180× nuclear vs. 1,546–1,803× Flye mitochondrial graph depth; mtDNA/nuclear ~10–12×)."
    )

    add_heading_custom(doc, "Organellar Depletion Explains CH2's Open Assembly Graph", level=2)
    add_rich_paragraph(
        doc,
        "Whereas high-coverage ONT libraries from both wild accessions closed cleanly into dual circular chromosomes (Fig. 2B–C), the public *ex-situ* Hainan accession CH2 assembled into an open \"1-circle (170,324 bp, 21.0×) + 1-linear (241,236 bp, 24.0×)\" graph (Fig. 2D). Auditing all 124.89 Gb of raw CH2 PacBio CLR reads from PRJNA1056647 (SRR27435961 and SRR27435972; ~350–390× nuclear depth) revealed that genuine mitochondrial DNA comprised just 0.0117% of bases (14.67 Mb), leaving a baseline median depth of only 23× across both chromosomes (mtDNA/nuclear ~0.06×; Table 1). By contrast, Illumina PE150 reads from the exact same CH2 tree (SRR27435950; 79.65 Gb) reached 3,088.7× (Chr1) and 4,979.3× (Chr2) mitochondrial depth (mtDNA/nuclear ~12–20×). Thus, CH2's low long-read mitochondrial coverage reflects ~200–330-fold technical organellar depletion during PacBio CLR library preparation rather than biological copy-number loss."
    )
    add_rich_paragraph(
        doc,
        "Controlled *in-silico* downsampling of competitive VN1 ONT V14 reads (150× down to 15×; three replicates per depth) confirmed that insufficient long-read depth causally prevents Chromosome 1 circularization (Fig. 2E; Table S7). At 150×, all 3/3 replicates closed both circular chromosomes (~412.8 kb total; Replicate 1 shown in Fig. 2B). Dual-circle closure fell to 1/3 replicates at 100× and dropped to 0/3 at 50×—where all three replicates reproduced CH2's exact \"1-circle (170 kb) + 1-linear (241–242 kb)\" topology. At 25× (matching CH2's genuine CLR depth) and 15×, 0/3 replicates closed both chromosomes as Chr1 fractured into shorter linear contigs (170–196 kb). Even with higher-accuracy ONT V14 reads from a confirmed dual-circle tree, long-read depths ≤50× systematically fail to circularize Chr1."
    )

    add_heading_custom(doc, "Intraspecific Collinearity and Single-Molecule Substoichiometric Shifting", level=2)
    add_rich_paragraph(
        doc,
        "Oriented pairwise synteny anchored to the standardized collinear coordinate path shared by wild Yunnan CH1 and deposited VN1 GenBank PZ311196–PZ311197 revealed tight structural conservation within *P. chinensis* contrasted with extensive rearrangement across Dipterocarpoideae (Fig. 4A–B). Along this deposited coordinate frame, PZ311196–PZ311197 and CH1 aligned collinearly across 413.2 kb (0 inversions; 99.91% identity), whereas strand-oriented CH2 aligned across 411.2 kb (99.86% identity) and differed by only a single ~90.0 kb inversion on Chr1 (63.4–153.4 kb) with completely collinear Chr2. By comparison, aligning VN1 against four Dipterocarpoideae relatives exposed widespread genome scrambling, ranging from 24 inverted blocks in *Shorea roxburghii* to 49 in *Hopea odorata*, 36 in *Dipterocarpus alatus*, and 46 in *Vatica rassak* (Fig. 4B)."
    )
    add_rich_paragraph(
        doc,
        "Self-BLAST analysis identified 11 non-redundant repeat pairs ≥100 bp in VN1 (Table S2a). Crucially, the largest repeat pair—REP_001 (505 bp, 99.01% identity, inverted orientation)—directly brackets the ~90.0 kb inversion breakpoints on Chr1 (Fig. 4A). Single-molecule junction phasing across all three accessions resolved the true *in vivo* stoichiometry and proved that both conformations co-exist *in vivo* and undergo reciprocal substoichiometric shifting (Fig. 4C; Table S2b). Biologically, wild Vietnam VN1 and *ex-situ* Hainan CH2 share the exact same predominant *in vivo* conformation (REC), whereas wild Yunnan CH1 carries the opposite predominant orientation (REF): in CH1, 3,089 spanning ONT reads supported the collinear REF conformation while 70 reads (2.22%; 30 REC1 + 40 REC2) verified the ~90.0 kb inverted REC isomer at low stoichiometry. In VN1 (unbiased raw ONT V14 reads), this balance flipped cleanly: 228/230 spanning reads (99.13%; 205/207 = 99.03% at ≤2% divergence) supported the REC isomer while two reads (0.87%) confirmed co-existing minor REF molecules. Because total raw uncompetitive REP_001 spanning depth across both junction copies (230 reads / 26.6× nuclear depth = 8.6×) matches VN1's competitive mitochondrial-to-nuclear ratio (~6–8×) and *de novo* pure ONT assembly directly reconstructed VN1 Chr1 in the REC orientation, VN1 genuinely carries REC as its predominant *in vivo* conformation matching CH2 (whereas GenBank PZ311196 was frozen in VN1's minor 0.87% REF path prior to phasing to preserve collinear reference coordinates with CH1; the REC-oriented VN1 Chr1 FASTA is archived on Figshare and GitHub). In CH2, collapsing 68 PacBio CLR subreads into 18 independent ZMW polymerase molecules yielded 18/18 (100.0%) unanimous REC support within the sampling limit of 18 molecules."
    )
    add_rich_paragraph(
        doc,
        "Four shorter repeats also showed reproducible low-frequency recombination in both wild ONT datasets: intra-chromosomal REP_009 (115 bp: 1.23% VN1, 0.27% CH1), REP_003 (198 bp: 0.99%, 0.55%), REP_005 (164 bp: 0.53%, 0.80%), and inter-chromosomal REP_004 (181 bp: 0.38%, 0.13%), with ultra-low-frequency activity (0.06–0.27%) also detectable at REP_008, REP_011, and REP_010 in ultra-deep CH1 (Fig. 4D; Table S2b; Online Resource 2, Fig. S1C). No minor isomers appeared in CH2 (0/6 to 0/89 ZMWs), consistent with insufficient depth at 23× to detect <1% variants. Across VN1, competitive Illumina depth was uniform along Chr2 (mean 634.3×, CV = 24.3%; Fig. S1B), and masking ≥80%-identity NUMT/MTPT segments eliminated 86.6% of spurious raw heteroplasmy calls (853 reduced to 114)."
    )

    add_heading_custom(doc, "Nuclear–Plastid Concordance Versus Localized Mitochondrial Discordance", level=2)
    add_rich_paragraph(
        doc,
        "Curated phylogenomic analysis of 69 intact plastid CDSs (57,006 nt; 1,889 parsimony-informative sites) across 15 complete Dipterocarpoideae plastomes achieved 100% topological concordance with the nuclear single-copy ortholog species tree (Fig. 5A). Both nuclear and plastid trees strongly recovered *Vatica* (UFBoot = 100, gCF = 91.0%, sCF = 94.2%), *Dipterocarpus* (UFBoot = 100, gCF = 81.2%, sCF = 94.8%), and tribe Shoreae (UFBoot = 100, gCF = 72.5%, sCF = 84.9%), placing all three *P. chinensis* accessions as a monophyletic clade sister to *Shorea leprosula* (UFBoot = 100, gCF = 62.7%, sCF = 78.9%)."
    )
    add_rich_paragraph(
        doc,
        "By contrast, the 33 orthologous intact native mitochondrial PCGs (30,336 nt) contained only 147 parsimony-informative sites (0.48%), reflecting exceptionally slow mitochondrial sequence evolution. Across all four sensitivity matrices—unpartitioned nucleotides (M1), codon-partitioned nucleotides (M2), 459 VN1 RNA-editing sites masked (M3), and amino acids (M4)—*P. chinensis* consistently nested inside the *Shorea*–*Hopea*–*Parashorea* complex (SH-aLRT/UFBoot = 98.6/100 in M2; Fig. 5B; Online Resource 3, Fig. S2A). Nonetheless, Approximately Unbiased (AU) tests on mitochondrial PCGs strongly rejected both the nuclear topology (16-taxon *p*{sub:AU} = 2.6 × 10^-117^; 15-taxon *p*{sub:AU} = 2.4 × 10^-71^) and the plastid CDS topology (*p*{sub:AU} = 2.0 × 10^-77^). Concordance-factor mapping across the full 16-taxon mitochondrial and nuclear trees (Fig. S2) pinpointed two underlying causes: weak per-gene phylogenetic signal across the rapid Dipterocarpoideae radiation (gCF = 3–30%; uninformative/polytomy loci gDFP = 44–100%), compounded by sharp, asymmetric site conflict concentrated on *Hopea mollissima* (grouping with *Dipterocarpus*; sCF = 5.77%, sDF2 = 84.81%; Fig. 5B; Fig. S2B) and—on the full 16-taxon mitochondrial dataset whose draft plastome was excluded from Fig. 5B—*Dipterocarpus zeylanicus* (sCF = 0.28%, sDF1 = 86.71%; Fig. S2)."
    )

    add_heading_custom(doc, "Physically Validated Three-Compartment IGT Atlas and Artifact Detection", level=2)
    add_rich_paragraph(
        doc,
        "Deduplicated BLAST mapping across VN1's three genomic compartments identified five non-redundant MTPT blocks totaling 11,105 bp (2.69% of the mitogenome, led by the 9,559 bp MTPT_block_003 on Chr2; Table S3), 161 NUPT blocks across nuclear Chr1–Chr7 (62,614 bp; Table S4), and 155 raw NUMT blocks (163,313 bp; Table S5; Fig. 6A–C)."
    )
    add_rich_paragraph(
        doc,
        "Our two-dimensional ONT physical verification gate (combining interior/flanking read depth with left/right boundary-bridging reads on the unfiltered baseline assembly JBXGQC010000000; Fig. 6D) cleanly separated bona fide nuclear insertions from assembly artifacts: 157/161 NUPTs (97.5%; 59.7 kb; median nuclear flank depth 28.3×, median 21 bridging reads) and 150/155 NUMTs (96.8%; 53.0 kb; median nuclear flank depth 26.7×, median 20 bridging reads) formed a tight chromosomal cluster. Crucially, all nine rejected blocks failed with 0 minimum bridging ONT reads and elevated organellar interior depths—led by the giant Chr3 block NUMT_block_051 (105,343 bp; 100.0% identity to mtDNA Chr1 in REC orientation; 226.1× organellar interior depth vs. 14.7× flank, 0 left and 0 right bridging reads). BLASTN querying NUMT_block_051 against the public CH1 nuclear genome yielded zero hits ≥5 kb, proving this mis-scaffolded mitochondrial contig was not inherited from CH1 during RagTag scaffolding but originated during VN1 ONT assembly; retaining JBXGQC010000000 as the unfiltered baseline benchmark makes this artifact detection fully reproducible, while NUMT_block_051 is N-masked in all downstream competitive analyses here (coordinates in Table S5) and flagged for removal in a future WGS update. This single artifact accounted for 64.5% of raw NUMT length, caused the ~105.3 kb MAPQ ≥ 30 Illumina multi-mapping dip on Chr1 (Fig. S1A), and carried 25 spurious nuclear gene models representing mitochondrial ORFs (leaving 28,492 verified nuclear protein-coding genes in the artifact-cleaned VN1 nuclear annotation; reusable mask coordinates for all nine rejected blocks are deposited in VN1_JBXGQC010000000_rejected_IGT_mask.bed on Figshare and GitHub). Strictly across the ONT-validated atlas (157 verified NUPTs and 150 verified NUMTs, excluding all nine rejected artifacts; Fig. 6A–C), most transfers reside in intergenic DNA (125 NUPTs, 117 NUMTs), with smaller subsets overlapping host introns (23, 18), host exons (9, 13), or retaining putative organellar ORFs within recent transfers (0 NUPTs, 2 NUMTs; Fig. 6B)."
    )

    add_heading_custom(doc, "C-to-U RNA Editing and Pervasive Purifying Selection", level=2)
    add_rich_paragraph(
        doc,
        "DeepRedMt predicted 469 C-to-U RNA-editing sites across all 36 unique intact native mitochondrial PCGs in VN1 (35 edited PCGs plus unedited *rps14* with 0 predicted sites; 287 sites across 23 Chr1 PCGs [including 5 sites in intact Chr1 *sdh4* and 1 site in intact Chr1 *sdh3*] and 182 sites across 13 Chr2 PCGs; excluding MTPT *ndhB* and truncated pseudogene relics; Fig. 7A; Table S6c). Of these, 459 sites mapped onto the 33-gene Dipterocarpoideae phylogenomic alignment and were masked in matrix M3. Editing peaked in cytochrome *c* biogenesis and NADH dehydrogenase subunits—led by *ccmB* (35 sites), *nad4* (35), *ccmC* (29), *mttB* (29), *nad5* (29), *nad2* (28), and *nad7* (28)—whereas *rps1*, *rps7*, and *sdh3* carried only one site each."
    )
    add_rich_paragraph(
        doc,
        "Evolutionary rate analysis across all 33 orthologous intact native PCGs (10,112 codons) grouped by functional respiratory complex demonstrated dominant purifying selection across Dipterocarpoideae (Fig. 7B; Table S6a): 26/33 genes showed global MG94 *dN/dS* < 1.0, with core oxidative phosphorylation subunits under tightest constraint (*atp9* = 0.10, *cox1* = 0.11, *rpl16* = 0.12, *cox3* = 0.25, *nad2* = 0.26, *atp1* = 0.29). Seven loci showed nominal *dN/dS* > 1.0 (2–6 synonymous variable codons across the six loci with *dN/dS* ≥ 1.40 [MG94 tree lengths 0.0119–0.0586]; 12 synonymous variable codons in near-neutral *rps1* [*dN/dS* = 1.01, tree length 0.2003])—concentrated in heavily RNA-edited cytochrome *c* biogenesis (*ccmFN* = 3.73, *ccmB* = 2.19) and ribosomal (*rps4* = 2.67) subunits (19–35 sites/gene). Directly testing the impact of RNA editing by re-estimating MG94 *dN/dS* after masking all predicted VN1 C-to-U RNA-editing codons lowered *dN/dS* across all seven >1 genes (notably *nad7*: 1.40 to 0.85; *ccmB*: 2.19 to 1.01; *ccmFN*: 3.73 to 3.16; *rps4*: 2.67 to 2.27; *atp6*: 1.52 to 1.31; Table S6a). Although HyPhy MEME flagged 17 raw *p* < 0.05 candidate codons (two directly overlapping VN1 RNA-editing sites, including top hit *rps4* codon 161), zero sites survived Benjamini–Hochberg FDR correction (all *q* = 1.0; Table S6b), confirming no statistical evidence for episodic positive selection."
    )

    add_heading_custom(doc, "Empirical RNA-seq Masking Gate, In Vivo RNA Editing, Trans-Splicing, and Chimeric Nuclear–IGT Co-Transcription", level=2)
    add_rich_paragraph(
        doc,
        "Competitive three-compartment mapping of *P. chinensis* CH1 pooled-tissue poly(A)+ Illumina PE150 RNA-seq (21.62M pairs; CNGBdb CNR0420056) revealed that unmasked mitochondrial transcriptome mapping is severely confounded by organellar–nuclear cross-mapping (Fig. 8A; Table S9a). Partitioning all 20,911 primary unmasked mitochondrial alignments into strictly mutually exclusive (read, mate) fates showed that 65.0% (13,591 reads) immediately jumped to the plastome (CP_VN1, driven by chloroplast *ndhB*/*rrn16S* reads pouring into MTPT_block_003), 6.0% (1,255 reads) jumped to nuclear chromosomes (NUMTs), 6.5% (1,359 reads) became ambiguous multi-mappers (MAPQ < 20), and 0.3% (62 reads) became unmapped in competitive mode (total non-clean artifacts = 77.8%, 16,267 reads), leaving exactly 22.2% (4,644 clean uniquely mitochondrial MAPQ = 60 reads; sum = 20,911 / 100.0%)—mirroring the −86.6% drop in VN1 WGS heteroplasmy calls (853 to 114) after NUMT/MTPT masking (Fig. 8A)."
    )
    add_rich_paragraph(
        doc,
        "Despite expected poly(A)+ depletion of mature plant mitochondrial mRNAs, competitively masked alignments achieved 5–78× coverage across expressed genes (peaking across the co-transcribed *rps12*–*nad3* operon at 52.1× and 24.8× mean depth) and empirically validated 48/50 covered DeepRedMt-predicted sites (96.0% precision; median editing efficiency = 100.0%, mean = 98.6%; 47/48 at 1st or 2nd nonsynonymous codon positions), including 100% validation across *nad3* (12/12), *rps12* (6/6), *nad9* (5/5), *atp1* (4/4), *atp4* (3/3), *atp6* (3/3), *nad4* (3/3), *rps4* (3/3), *cox2* (2/2), *atp9* (2/2), *cox1* (1/1), and *nad1* (1/1) (Fig. 8B; Table S9b); the only two unvalidated covered predictions occurred in low-depth *ccmFN* (Chr1 pos 91,267 [0/5 edited] and pos 91,366 [1/6 edited = 16.7%], below binomial significance at 5–6× depth). Scanning all coding cytosines also uncovered seven novel empirical C-to-U sites absent from DeepRedMt predictions, including three partial/sub-stoichiometric 1st-codon-position sites in *nad3* (12.0%, 43.8%, and 62.5% efficiency), two in *atp8* (60.0% and 100.0%), one in *cox2* (91.7%), and one in *nad4* (50.0%). Direct cross-accession genomic verification against the wild Yunnan CH1 mitogenome assembly (±20 bp flanking context) confirmed that 57/57 (100%) evaluated positions—including all 7/7 novel empirical C-to-U sites and both unvalidated *ccmFN* sites—carry an identical genomic C on the coding strand in both VN1 and CH1 mtDNA (Table S9b), ruling out cross-accession genomic SNPs. Direct mature exon–exon junction mapping further confirmed 13 distinct mitochondrial splice junctions across seven multi-exon genes (≥12 bp overhang on both exons; Fig. 8C; Table S9c), classified strictly by genomic intron contiguity into two genuinely trans-spliced junctions—*nad2* exon 2–3 (4 reads, joining exons separated by 63 kb on Chr2) and *nad1* exon 4–5 (2 reads, joining inverted exons separated by ~6.0 kb)—and 11 cis-spliced junctions (*nad1* ex2–3 [17 reads], *cox1* ex1–2 [6], *nad5* ex4–5 [3], *nad2* ex1–2 [2] and ex3–4 [2], *ccmFC* ex1–2 [1], *nad4* ex1–2/2–3/3–4 [1 each], and *nad7* ex3–4/4–5 [1 each])."
    )
    add_rich_paragraph(
        doc,
        "Finally, screening all 150 ONT-verified NUMTs and 157 ONT-verified NUPTs for nuclear–IGT boundary-spanning RNA-seq reads and StringTie transcripts confirmed active chimeric co-transcription at 14 verified NUMTs (9.3%) and 8 verified NUPTs (5.1%)—representing 18 non-redundant nuclear genomic loci after collapsing four shared MTPT-homologous blocks (Fig. 8D; Table S9d). Cross-accession BLASTN verification confirmed that all 22/22 (100%) chimeric verified IGT blocks (including ±200 bp nuclear flanks) are structurally conserved in the CH1 nuclear genome (≥95% identity across ≥85% span), ruling out cross-accession alignment edge artifacts. Nearly two-thirds (11/18; 61.1%) reside directly inside annotated host nuclear genes (exons or introns), led by intronic NUMT_block_111 on Chr5 (267 boundary-spanning reads, 7 paired bridges, 3 StringTie chimeric transcripts), exonic NUPT_block_023/NUMT_block_022 on Chr1 (26 and 10 spanning reads), and exonic NUMT_block_134 on Chr6 (12 spanning reads, 2 StringTie transcripts), whereas the unvalidated 105.3 kb Chr3 artifact produced zero true nuclear–organellar chimeric transcripts. Thus, host-gene co-transcription directly explains why nuclear NUMTs leak into poly(A)+ RNA-seq libraries and necessitate competitive three-compartment masking."
    )

    # 4. DISCUSSION
    add_heading_custom(doc, "Discussion", level=1)

    add_heading_custom(doc, "Why Organellar Depletion Mimics Linear Chromosomes in Tree WGS Datasets", level=2)
    add_rich_paragraph(
        doc,
        "A key methodological lesson of this work is that massive whole-genome sequencing yield does not guarantee complete organellar assembly. Although CH2 (PRJNA1056647; Wang et al. 2024) provides 124.89 Gb of PacBio CLR data (~350–390× nuclear depth), nuclei-enriched DNA extraction and >20 kb size selection (N50 = 23.95 kb) depleted genuine mitochondrial DNA to 0.0117% of bases (23× median)—a ~200–330-fold drop relative to CH2's own Illumina library (3,089–4,979×). Our downsampling experiment (Fig. 2E) proves the mechanical consequence: below ~100× long-read depth—and reproducibly at ≤50×—Flye fails to circularize the larger 242 kb Chr1 while still closing the 170 kb Chr2, recreating CH2's exact \"1-circle + 1-linear\" graph from a confirmed dual-circle genome. Notably, because higher-accuracy ONT V14 reads (error-space median Q17.7, mean Q18.1) already fail to close Chr1 at ≤50×, this benchmark is conservative: higher-error PacBio CLR subreads at 23× in CH2 have an even lower probability of resolving Chr1 circularity. While plant mitochondria do generate linear and branched replication intermediates *in vivo* (Kozik et al. 2019), inferring a fixed linear chromosome from an open ~23× assembly graph is unwarranted. Future plant mitogenome studies mining public WGS libraries should report competitive mapped organellar depths and verify apparent linear topologies with ≥100–150× long-read coverage or orthogonal physical mapping."
    )

    add_heading_custom(doc, "Repeat-Mediated Substoichiometric Shifting Shapes Intraspecific Plasticity", level=2)
    add_rich_paragraph(
        doc,
        "Separating alignment artifacts from genuine structure reveals a clean mechanistic contrast across evolutionary timescales. While Dipterocarpoideae genera have accumulated dozens of mitochondrial rearrangements over millions of years (24–49 inverted blocks; Fig. 4B; Su et al. 2025), intraspecific organization across *P. chinensis* VN1, CH1, and CH2 differs by only one ~90.0 kb inversion bracketed by the 505 bp inverted repeat REP_001. Rather than representing a novel mutation originating on Hainan Island—where *P. chinensis* has no native wild populations and was introduced *ex situ* in 1978—single-molecule phasing captures textbook substoichiometric shifting (SSS) (Woloszynska 2010; Gualberto and Newton 2017): the REC isomer already persists at 2.22% in wild Yunnan CH1, dominates wild Vietnam VN1 at 99.13%, and represents 100.0% of all 18 unique ZMWs in CH2 (Fig. 4C). Mechanistically, plant mitochondrial homologous recombination across intermediate repeats (~100–1,000 bp) is actively modulated by nuclear-encoded surveillance and repair proteins such as *MSH1*, *RECA3*, and *OSB1*, allowing low-copy subgenomic isomers to amplify rapidly into the predominant stoichiometry without requiring *de novo* breakage (Maréchal and Brisson 2010; Gualberto and Newton 2017). Independent detection of low-frequency recombination (0.13–1.23%) at four shorter repeats in both wild accessions (Fig. 4D) further confirms ongoing repeat-size-dependent recombination. Because our sampling comprises three trees (two wild native and one *ex-situ*), these results document *in vivo* SSS mechanism rather than population-level frequencies; dense long-read population sampling across wild Vietnam, Yunnan, and Guangxi stands (Xu et al. 2024) will be required to resolve geographic isomer clines."
    )

    add_heading_custom(doc, "Explaining Cytonuclear Concordance, Mitochondrial Discordance, and Purifying Constraint", level=2)
    add_rich_paragraph(
        doc,
        "Curating 69 complete GenBank plastid CDS loci removed whole-plastome alignment noise and established 100% topological concordance between nuclear and plastid trees across Dipterocarpoideae, placing *P. chinensis* cleanly sister to *Shorea leprosula* (Fig. 5A; Tian et al. 2022; Wang et al. 2024). By contrast, mitochondrial PCGs rejected both nuclear and plastid topologies (*p*{sub:AU} < 10^-70^) even after masking 459 RNA-editing sites (M3) and analyzing amino acids (M4). Concordance factors clarify why this conflict should not be attributed reflexively to ancient introgression: mitochondrial PCGs carry only 147 parsimony-informative sites across Dipterocarpoideae (gCF = 3–30%), leaving short internal branches vulnerable to incomplete lineage sorting, long-branch attraction, and mitochondrial recombination rate heterogeneity during rapid radiation, while strong asymmetric site conflict is localized to individual comparative taxa (*Hopea mollissima* and *Dipterocarpus zeylanicus*; sDF = 84.8–86.7%; Minh et al. 2020), where localized cytoplasmic capture, ILS, or draft-assembly orthology noise remain competing hypotheses."
    )
    add_rich_paragraph(
        doc,
        "Simultaneously, our rate analyses reinforce classical strong purifying constraint in plant mitochondrial coding genes (Wolfe et al. 1987; Gualberto and Newton 2017): 26/33 orthologous PCGs exhibit *dN/dS* < 1.0, and zero codons survive BH-FDR correction in HyPhy MEME (Fig. 7B). The seven loci with nominal *dN/dS* > 1.0 (*ccmFN*, *rps4*, *ccmB*, *atp6*, *matR*, *nad7*, *rps1*) combine sparse synonymous divergence (2–6 synonymous variable codons across the six loci with *dN/dS* ≥ 1.40; 12 in near-neutral *rps1*) with heavy C-to-U RNA editing, and masking predicted RNA-editing codons lowered *dN/dS* across all seven genes (Table S6a)—directly proving how unmasked RNA editing and sparse synonymous sites inflate apparent substitution ratios."
    )

    add_heading_custom(doc, "Physical Long-Read Validation and Competitive RNA-seq Safeguard IGT and Transcriptomic Interpretation", level=2)
    add_rich_paragraph(
        doc,
        "Combining matched three-compartment assemblies with a 2D ONT physical verification gate (Fig. 6D) and competitive RNA-seq masking (Fig. 8) provides a rigorous filter against both genomic and transcriptomic IGT artifacts. Over 96.8% of deduplicated NUMTs (53.0 kb) and 97.5% of NUPTs (59.7 kb) sit cleanly at haploid nuclear ONT depth (~27×) with a median of 20–21 bridging ONT reads per boundary, confirming ongoing organellar-to-nuclear DNA integration in *P. chinensis* (Timmis et al. 2004; Hazkani-Covo et al. 2010). Simultaneously, the 2D gate isolated NUMT_block_051 (105.3 kb on Chr3; 226.1× mitochondrial interior depth; 0 bridging reads; absent from CH1 Chr3)—a mis-scaffolded organellar contig that would otherwise have tripled apparent NUMT length and injected 25 mitochondrial ORFs into nuclear gene-disruption tables. Crucially, our competitive RNA-seq audit extends this safeguard directly to functional transcriptomics: because 18 non-redundant verified nuclear–IGT loci (11/18 inside host exons or introns; 22/22 blocks conserved in CH1) are actively co-transcribed as chimeric poly(A)+ nuclear transcripts and abundant chloroplast transcripts map promiscuously onto MTPTs, unmasked mitochondrial RNA-seq suffers 77.8% non-mitochondrial contamination (65.0% plastid + 6.0% nuclear + 6.8% ambiguous/unmapped; Fig. 8A). Once competitively masked, even a single public poly(A)+ library empirically validates 96.0% (48/50) of covered DeepRedMt C-to-U editing sites (median 100.0% efficiency, 97.9% nonsynonymous 1st/2nd codon positions), uncovers seven genomically confirmed novel editing sites, and resolves 13 splice junctions (2 trans-spliced and 11 cis-spliced; Fig. 8B–C). Because the public transcriptome originates from pooled wild CH1 tissues rather than VN1 leaves, these alignments validate conserved species-wide *P. chinensis* post-transcriptional mechanisms rather than VN1-specific transcript abundance; moreover, because polyadenylation in plant mitochondria frequently marks transcripts for degradation rather than stabilization, poly(A)+ enrichment may partially sample incompletely edited degradation intermediates, consistent with the sub-stoichiometric editing efficiencies (12.0–62.5%) observed at several novel *nad3* and *atp8* sites. Future ribo-depleted multi-tissue RNA-seq across Dipterocarpoideae organs will expand coverage to low-abundance cytochrome *c* subunits and enable full mito-nuclear co-expression profiling."
    )

    # 5. CONCLUSIONS
    add_heading_custom(doc, "Conclusions", level=1)
    add_rich_paragraph(
        doc,
        "This study delivers a reconciled three-compartment hybrid genome resource for wild Vietnamese *Parashorea chinensis* (VN1: 322.7 Mb nuclear genome, 151,970 bp plastome, and 413,247 bp bipartite circular mitogenome with 100% conserved native gene content across accessions) and establishes a generalizable validation benchmark for plant mitochondrial genomics. Combining raw read auditing with controlled ONT downsampling demonstrates that CH2's open \"1-circle + 1-linear\" graph reflects technical organellar depletion (≤50×) rather than fixed chromosomal linearization, whereas single-molecule phasing uncovers genuine *in vivo* repeat-mediated substoichiometric shifting of a 90 kb inversion across REP_001 (2.22% in wild Yunnan CH1 vs. 99.13% in wild Vietnam VN1 and 100.0% in CH2). Integrating 2D ONT physical junction validation with competitive three-compartment RNA-seq masking removes both genomic scaffolding artifacts (a 105.3 kb Chr3 contig) and heavy transcriptomic cross-mapping (77.8% non-mitochondrial/ambiguous reads), enabling high-precision validation of C-to-U RNA editing (96.0%), cis-/trans-splicing (13 junctions), and chimeric nuclear–IGT co-transcription (18 loci). Alongside 100% nuclear–plastid concordance and RNA-edit-controlled confirmation of pervasive purifying selection across Dipterocarpoideae, this reproducible three-compartment workflow provides a rigorous template for future organelle and forest-tree genomics."
    )

    # STATEMENTS & DECLARATIONS (100% verbatim synchronized with Title Page!)
    add_heading_custom(doc, "Statements and Declarations", level=1)
    add_rich_paragraph(doc, f"**Acknowledgments:** {ACK_TEXT}", space_after=4)
    add_rich_paragraph(doc, "**Funding:** The authors declare that no funds, grants, or other external financial support were received during the preparation of this manuscript.", space_after=4)
    add_rich_paragraph(doc, f"**Competing Interests:** {COMPETING_TEXT}", space_after=4)
    add_rich_paragraph(doc, f"**Ethical Standards:** {ETHICAL_TEXT}", space_after=4)
    add_rich_paragraph(doc, f"**Author Contributions:** {CREDIT_TEXT}", space_after=4)
    add_rich_paragraph(doc, f"**Declaration of Generative AI Assistance:** {AI_TEXT}", space_after=4)

    data_stmt = (
        "Raw VN1 sequencing reads are deposited in the NCBI Sequence Read Archive under BioProject PRJNA1448797 "
        "(SRR37932704 for Oxford Nanopore V14; SRR37932705 for Illumina PE150); the baseline nuclear WGS assembly "
        "used for 2D ONT artifact benchmarking is available under DDBJ/ENA/GenBank JBXGQC000000000 (version "
        "JBXGQC010000000); finalized VN1 plastid and mitochondrial assemblies are deposited under NCBI GenBank "
        "PZ311195 and PZ311196–PZ311197, respectively. Public CH1 and CH2 reads were obtained from CNGBdb "
        "(CNP0002104, including pooled-tissue RNA-seq run CNR0420056) and NCBI SRA (PRJNA1056647: SRR27435950, "
        "SRR27435961, SRR27435972). Comparative mitogenomes (including the predominant *in vivo* REC-oriented VN1 "
        "Chr1 FASTA), Bandage assembly graphs, GFF3 annotations, and supplementary Excel workbooks are archived "
        "on Figshare (https://doi.org/10.6084/m9.figshare.31938579), and the complete Pixi-locked analysis pipeline "
        "is openly available at https://github.com/huyha1314/P_chinensis_mitogenome."
    )
    if cfg["code"] == "TGG":
        # TGG 11295 mandates a standalone section titled "Data Archiving Statement" immediately preceding References!
        add_heading_custom(doc, "Data Archiving Statement", level=1)
        add_rich_paragraph(doc, data_stmt, space_after=8)
    else:
        add_rich_paragraph(doc, f"**Data and Code Availability:** {data_stmt}", space_after=8)

    # REFERENCES
    add_heading_custom(doc, "References", level=1)
    for r in REFS:
        p = add_rich_paragraph(doc, r, font_size=9.5, space_after=3)
        p.paragraph_format.left_indent = Inches(0.35)
        p.paragraph_format.first_line_indent = Inches(-0.35)
        p.paragraph_format.line_spacing = 1.2

    # FIGURE CAPTIONS (Uppercase A-E unified with figure artwork and in-text callouts; Springer bold 'Fig. N', no trailing period)
    add_heading_custom(doc, "Figure Captions", level=1)
    figs = [
        "**Fig. 1** **Geographic provenance of the three analyzed *Parashorea chinensis* accessions (*n* = 1 individual per site).** Wild native mainland trees (blue circles, *n* = 2: newly sequenced VN1 from Than Sa – Phuong Hoang Nature Reserve, Thai Nguyen, Vietnam, and public CH1 from Yunnan, China, archived in China National GeneBank DataBase [CNGBdb]) are distinguished from the *ex situ* Hainan accession (orange triangle, *n* = 1: public CH2, National Center for Biotechnology Information [NCBI] BioProject PRJNA1056647, introduced to Hainan Island in 1978). Scale bar = 200 km. Map lines delineate study areas and do not necessarily depict accepted national boundaries",
        "**Fig. 2** **Technical organellar depletion reproduces CH2's open \"1-circle + 1-linear\" mitogenome graph at ≤50× long-read depth.** **A** Fragmented VN1 Illumina short-read assembly graph (GetOrganelle; 13 contigs with major contig lengths labeled and four short repeat junctions of 125–491 bp). **B** Pure VN1 Oxford Nanopore Technologies (ONT) V14 Flye assembly graph (150× downsampling Replicate 1; 412,828 bp: 242,485 bp at 170.0× and 170,343 bp at 157.0× realized Flye depth; full-dataset raw Flye graph = 411,502 bp in Table 2). **C** Public wild Yunnan CH1 ONT graph resolving into two closed circular chromosomes (241,446 bp at 1,803.0×; 170,041 bp at 1,546.0×). **D** Public *ex situ* CH2 Pacific Biosciences Continuous Long Read (PacBio CLR) graph showing an open linear Chr1 (241,236 bp at 24.0×) and closed circular Chr2 (170,324 bp at 21.0×) caused by severe technical organellar depletion (23× median genuine mitochondrial DNA [mtDNA] across 124.89 Gb CLR). **E** Controlled *in silico* ONT V14 downsampling benchmark (150× to 15×; *n* = 3 independent replicates per depth, *n* = 15 assemblies total; Flye --nano-hq --meta): solid blue line with circles shows percentage of replicates closing both circles (3/3 at 150×, 1/3 at 100×, 0/3 at ≤50×, reproducing CH2's exact \"1-circle + 1-linear\" topology in 3/3 replicates at 50×); dashed green line with squares and error bars shows longest contig length mean ± standard deviation (SD; right axis), overlaid with open green circles for all individual replicates (*n* = 3/depth); vertical orange dotted line marks CH2's genuine PacBio CLR depth (21–24×)",
        "**Fig. 3** **Circular genome maps of the conserved 413,247 bp bipartite mitogenome of *Parashorea chinensis* VN1.** **A** Chromosome 1 (GenBank PZ311196; 242,413 bp, guanine–cytosine [GC] content 44.55%) and **B** Chromosome 2 (GenBank PZ311197; 170,834 bp, GC 45.32%). Outer (+) and inner (−) gene tracks are colored by functional complex and display the standardized conserved repertoire shared across VN1, CH1, and CH2: 36 intact native protein-coding genes (PCGs; including intact Chr1 *sdh3* [393 bp] and *sdh4* [489 bp]), 3 native ribosomal RNAs (rRNAs), 22 native transfer RNAs (tRNAs), and 4 truncated pseudogene relics (*ψsdh3* [92 bp and 36 bp, Chr2], *ψsdh4* [57 bp, Chr1], and *ψrps12* [261 bp, Chr2]; *ψ* denotes pseudogene relic). The middle teal track marks all five non-redundant plastid-derived mitochondrial plastid DNA (MTPT) blocks (11,105 bp total), highlighting the 9,559 bp MTPT_block_003 enclosing *ndhB* and *rrn16S* on Chr2 and MTPT_block_002 enclosing the homologous 74 bp *trnW-CCA* on Chr1. The inner grey ring plots 500 bp sliding-window GC content (dashed inner circle = 50% GC), and the orange chord on Chr1 links the 505 bp inverted repeat REP_001 mediating the 90.0 kb substoichiometric shifting (SSS) inversion (Table 2; Online Resource 1, Tables S1 and S3)",
        "**Fig. 4** **Intraspecific collinearity, interspecific Dipterocarpoideae scrambling, and single-molecule repeat-mediated substoichiometric shifting.** **A** Pairwise 1-to-1 nucmer synteny anchored to the standardized collinear reference (REF) coordinate path shared by wild CH1 and deposited VN1 GenBank PZ311196–PZ311197 (center; note that *in vivo*, 99.1% of VN1 molecules match CH2's recombined [REC] inverted conformation), showing collinear (blue) vs. inverted (orange) blocks: 0 inversions vs. CH1 (top; 97.8% REF *in vivo*) and a single 90.0 kb inversion vs. strand-oriented CH2 (bottom; 100% REC *in vivo*) bracketed by inverted repeat REP_001 (505 bp, 99.01% identity; orange triangles). **B** Pairwise aligned collinear (blue) and inverted (orange) mitochondrial DNA comparing VN1 against conspecifics (CH1, CH2) and four Dipterocarpoideae genera (*Shorea*, *Hopea*, *Dipterocarpus*, *Vatica*). **C** Single-molecule phasing at REP_001 quantifying reciprocal *in vivo* substoichiometric shifting between REF (light blue) and REC (orange): 2.2% REC in wild CH1 (70/3,159 Oxford Nanopore [ONT] reads), 99.1% REC in wild VN1 (228/230 unbiased raw ONT V14 reads), and 100.0% REC in *ex situ* CH2 (18/18 unique Pacific Biosciences Continuous Long Read [CLR] Zero-Mode Waveguide [ZMW] molecules across 68 subreads). **D** Low-frequency active recombination across seven shorter repeats in wild VN1 (blue, ~165× ONT) and CH1 (green, >1,500× ONT), showing four replicated repeats (REP_009, REP_003, REP_005, REP_004) and three ultra-low-frequency repeats below VN1's detection limit (0% [0/*n*] reads in VN1; Online Resource 2, Fig. S1C); Y-axis labels specify repeat length, chromosomal context (intra = intra-chromosomal, inter = inter-chromosomal), and orientation (inv. = inverted, dir. = direct)",
        "**Fig. 5** **100% nuclear–plastid phylogenomic concordance versus localized mitochondrial discordance across Dipterocarpoideae (*n* = 15 taxa).** **A** Tanglegram comparing the 15-taxon nuclear single-copy ortholog species tree inferred by OrthoFinder (left; species-tree topology without branch bootstrap values) against the curated GenBank plastid coding sequence (CDS) maximum-likelihood tree (right; 69 genes, 57,006 nt; node numbers = ultrafast bootstrap [UFBoot, %]), demonstrating 100% topological concordance (*P. chinensis* sister to *Shorea leprosula*, UFBoot = 100). **B** Tanglegram comparing the codon-partitioned mitochondrial nucleotide tree M2 (left; 33 orthologous intact native protein-coding genes [PCGs], 147 parsimony-informative [inf.] sites; node numbers = UFBoot %) against the plastid CDS tree (right; Approximately Unbiased [AU] topology test *p* < 10^-70^). Trees are displayed as cladograms for internal-node legibility. Dashed connecting lines denote *P. chinensis* accessions (orange, *n* = 3), nuclear–plastid concordant taxa (blue, *n* = 12), mito–plastid comparative taxa (green, *n* = 11), and the strongly discordant *Hopea mollissima* placement (pink, *n* = 1); the full 16-taxon mitochondrial and nuclear topologies including *Dipterocarpus zeylanicus* with gene/site concordance factors (gCF/sCF) are provided in Online Resource 3, Fig. S2",
        "**Fig. 6** **Physically validated three-compartment intracellular gene transfer (IGT) atlas and 2D long-read artifact gate in VN1.** **A** Side-by-side sequence-identity (age proxy) histogram of strictly Oxford Nanopore Technologies (ONT)-validated nuclear plastid DNAs (NUPTs; teal, *n* = 157) and nuclear mitochondrial DNAs (NUMTs; orange, *n* = 150) across nuclear Chr1–Chr7; vertical dashed line marks recent transfers (≥95% identity). **B** Hierarchical nuclear insertion context across the strictly ONT-validated atlas (125 NUPTs / 117 NUMTs intergenic, 23 / 18 host intron, 9 / 13 host exon, and 0 / 2 putative organellar open reading frames [ORFs] residing ≥80% inside recent IGTs). **C** Chromosomal distribution across Chr1–Chr7 of validated NUPTs (*n* = 157; 59.7 kb) and NUMTs (*n* = 150; 53.0 kb). **D** Two-dimensional ONT physical verification gate across all *n* = 316 raw deduplicated IGT blocks on unfiltered baseline nuclear assembly JBXGQC010000000, plotting interior ONT read depth (ln[*x* + 1] scale) against minimum left/right nuclear–IGT boundary-bridging ONT reads (ln[*x* + 1] scale): horizontal dashed crimson line (3 bridging reads) and shaded red rejection zone separate 157/161 verified NUPTs (97.5%) and 150/155 verified NUMTs (96.8%; clustered around the dotted blue nuclear depth anchor ~27×) from *n* = 9 rejected artifacts (grey ×, 0 bridging reads), led by the 105.3 kb Chr3 scaffolding artifact NUMT_block_051 (red star; 226.1× mitochondrial interior depth, 0 junctions; absent from CH1)",
        "**Fig. 7** **Predicted C-to-U RNA editing across all 36 intact native mitochondrial PCGs and purifying constraint masked by RNA editing across Dipterocarpoideae.** **A** DeepRedMt-predicted C-to-U RNA-editing sites across all 36 unique intact native mitochondrial protein-coding genes (PCGs) in VN1 (469 sites total across 35 edited PCGs plus unedited *rps14* [0 sites]): Chr1 (blue; *n* = 23 PCGs, 287 sites including *sdh4* [5] and *sdh3* [1]) separated by a vertical dashed line from Chr2 (gold; *n* = 13 PCGs, 182 sites; plastid-derived MTPT *ndhB* and truncated pseudogene relics excluded; Online Resource 1, Table S6c). **B** Gene-wide Muse–Gaut 94 (MG94) nonsynonymous-to-synonymous substitution ratios (*dN/dS*) across 33 orthologous intact Dipterocarpoideae PCGs grouped by respiratory complex (oxidative phosphorylation complexes CIV [*n* = 3], CIII [*n* = 1], CI [*n* = 9], CV [*n* = 5], cytochrome *c* biogenesis [Cyt c, *n* = 4], and ribosomal/other [Ribo/Other, *n* = 11]; vertical dotted dividers). Horizontal dashed red line denotes neutral evolution (*dN/dS* = 1.0; 26/33 PCGs < 1.0 under purifying constraint); white-filled red diamonds connected by vertical dotted drop lines plot direct RNA-edit-masked *dN/dS* values showing reduction across all seven >1 genes (notably *nad7*: 1.40 to 0.85; *ccmB*: 2.19 to 1.01; Online Resource 1, Table S6a). HyPhy Mixed Effects Model of Evolution (MEME) detected 0/10,112 codons significant after Benjamini–Hochberg false discovery rate (BH-FDR) correction (all *q* = 1.0; Table S6b)",
        "**Fig. 8** **Competitive three-compartment RNA-seq masking eliminates 77.8% cross-mapped noise and empirically validates *in vivo* RNA editing, splicing, and chimeric nuclear–IGT co-transcription (CH1 pooled-tissue poly(A)+ CNR0420056; 21.62M pairs).** **A** Mutually exclusive competitive masking gate (0–100% scale) showing that 77.8% (16,267/20,911) of primary unmasked mitochondrial RNA alignments jump to plastid mitochondrial plastid DNA (MTPTs; teal, 65.0%, 13,591 reads), jump to nuclear mitochondrial DNA (NUMTs; orange, 6.0%, 1,255), or become ambiguous/unmapped (yellow, 6.8%, 1,421), leaving 22.2% clean uniquely mitochondrial reads (mapping quality [MAPQ] = 60; blue, 4,644 reads; total = 100.0%), compared alongside the −86.6% reduction in VN1 whole-genome sequencing (WGS) heteroplasmy calls (pink, 739/853 masked; blue, 114 retained) after intracellular gene transfer (IGT) masking. **B** Empirical *in vivo* C-to-U RNA-editing validation across 14 expressed native PCGs confirming 48/50 covered DeepRedMt predictions (blue, 96.0% precision; median editing efficiency [eff.] = 100.0%; 47/48 at 1st/2nd codon positions) plus *n* = 7 novel empirical C-to-U sites (gold; all 57/57 sites confirmed identical genomic C in both VN1 and CH1 mtDNA; bar labels show total sites and mean eff. %). **C** Empirical cis- and trans-splicing validation across 13 supported mature exon–exon junctions (≥12 bp overhang on both exons) colored strictly by genomic intron mechanism: *n* = 2 genuinely trans-spliced junctions (*nad2* ex2–ex3 [4 reads] and *nad1* ex4–ex5 [2 reads], orange) and *n* = 11 cis-spliced junctions (blue). **D** Top 12 of 18 non-redundant chimeric nuclear–IGT loci (14/150 verified NUMTs [9.3%, orange] and 8/157 verified nuclear plastid DNAs [NUPTs; 5.1%, teal]; 11/18 inside host nuclear exons/introns; 22/22 blocks conserved in CH1), plotting log10-scaled boundary-spanning RNA reads and StringTie-assembled chimeric transcript counts (tx)",
    ]
    for f in figs:
        add_rich_paragraph(doc, f, font_size=10, space_after=5)

    # SUPPLEMENTARY INFORMATION / ONLINE RESOURCES
    add_heading_custom(doc, "Supplementary Information (Online Resources)", level=1)
    supp = [
        "**Online Resource 1 (ESM_1.xlsx / Supplementary_Tables_S1_to_S9.xlsx)** Comprehensive supplementary Excel workbook (15 sheets): **Table S1** Standardized mitochondrial feature classification (22 native tRNAs + 3 MTPT genes across all 3 accessions); **Table S2a–b** VN1 repeat inventory and three-accession single-molecule *in vivo* recombination stoichiometry (ZMW-deduplicated for CH2); **Table S3** Five non-redundant VN1 MTPTs; **Table S4** 161 deduplicated VN1 NUPTs (157 ONT-validated); **Table S5** 155 deduplicated VN1 NUMTs (150 ONT-validated; flagging unvalidated NUMT_block_051); **Table S6a–c** Gene-wide MG94 *dN/dS* with RNA-edit-masked sensitivity diagnostics, HyPhy MEME BH-FDR candidates, and VN1 DeepRedMt RNA-editing counts across all 36 intact PCGs; **Table S7** VN1 ONT *in-silico* downsampling benchmark; **Table S8** Verified software versions; **Table S9a–d** Exact mutually exclusive competitive three-compartment RNA-seq masking gate (20,911 = 100.0%), empirical C-to-U editing validation with CH1 genomic DNA verification (57/57 identical) and exact DeepRedMt boundary probabilities, cis-/trans-splicing junctions (2 trans, 11 cis), and chimeric nuclear–IGT transcripts (22/22 blocks conserved in CH1)",
        "**Online Resource 2 (ESM_2.pdf / Fig_S1_Coverage_and_Repeat_Reads.pdf)** **Competitive Illumina coverage uniformity across VN1 mitogenome chromosomes and per-repeat ONT spanning read counts.** **A** Chromosome 1 (242.4 kb; blue) competitive Illumina read depth (mapping quality [MAPQ] ≥ 30; 1 kb windows), highlighting the grey-shaded ~105.3 kb multi-mapping dip caused by the unvalidated Chr3 scaffolding artifact NUMT_block_051 (0 ONT bridging junctions). **B** Chromosome 2 (170.8 kb; gold, matching Fig. 7A) competitive Illumina depth (MAPQ ≥ 30; uniform mean 634.3×, coefficient of variation [CV] = 24.3%). **C** Unambiguous spanning VN1 Oxford Nanopore Technologies (ONT) read counts (≥200 bp unique flanking overhang) partitioned into reference conformation (REF1 + REF2, light blue) versus recombined conformation (REC1 + REC2, orange) across all 11 repeats ≥100 bp (Y-axis labels specify repeat length and orientation: inv. = inverted, dir. = direct)",
        "**Online Resource 3 (ESM_3.pdf / Fig_S2_Mito_16Taxa_gCF_sCF.pdf)** **Full 16-taxon Dipterocarpoideae mitochondrial M2 phylogeny and nuclear species tree annotated with concordance factors (including *Dipterocarpus zeylanicus*).** **A** 16-taxon codon-partitioned mitochondrial nucleotide tree (M2; 33 orthologous intact native protein-coding genes [PCGs], 147 parsimony-informative [inf.] sites); blue node boxes report ultrafast bootstrap / gene concordance factor / site concordance factor (UFBoot / gCF / sCF, %). **B** 16-taxon nuclear single-copy ortholog species topology with mitochondrial gCF / sCF (%) mapped onto internal branches in red boxes (Approximately Unbiased [AU] topology test *p* = 2.6 × 10^-117^). Tip colors denote *Parashorea chinensis* accessions (orange: VN1, CH1, CH2) and strongly discordant taxa (magenta: *Hopea mollissima* and *Dipterocarpus zeylanicus*)",
    ]
    for s in supp:
        add_rich_paragraph(doc, s, font_size=10, space_after=4)

    # EDITABLE NATIVE WORD TABLES (Table 1 & Table 2 embedded per Springer SNAPP guidelines!)
    add_heading_custom(doc, "Tables", level=1)
    add_styled_word_table(
        doc,
        "**Table 1** Geographic provenance, sequencing platforms, companion nuclear/plastid QC metrics, and verified mapped sequencing depths of analyzed *Parashorea chinensis* accessions",
        TABLE1_HEADERS, TABLE1_ROWS, TABLE1_NOTE
    )
    add_styled_word_table(
        doc,
        "**Table 2** Reconciled assembly metrics, topology, predominant *in vivo* conformation vs. deposited coordinate path, and standardized gene classification across *Parashorea chinensis* mitogenomes",
        TABLE2_HEADERS, TABLE2_ROWS, TABLE2_NOTE
    )

    out_p = os.path.join(cfg["out_dir"], f"Main_manuscript_{cfg['code']}.docx")
    doc.save(out_p)
    w_count = sum(len(p.text.split()) for p in doc.paragraphs)
    print(f"[{cfg['code']}] Saved {out_p} | Abstract = {abs_wc} words | Keywords = {len(cfg['keywords'])} | Tables = {len(doc.tables)} | Total = {w_count} words")
    return out_p, abs_wc, w_count


def qc_docx(path, role="main"):
    doc = Document(path)
    full = "\n".join(p.text for p in doc.paragraphs)
    for bad in ["**", "{sub:", "`", "accessed March 2026", "463 of 469", "22–23 native tRNAs", "[Insert", "[insert"]:
        assert bad not in full, f"QC FAIL in {path}: found stale/markup token {bad!r}"
    stray_star = re.findall(r"(?<!\S)\*(?!\S)|\*\*", full)
    assert not stray_star, f"QC FAIL in {path}: stray asterisk {stray_star}"
    if role == "title":
        assert "Target Journal:" not in full, f"QC FAIL: Target Journal line leaked into {path}"
        assert "Acknowledgments" in full and "Writing – Review and Editing: All authors" in full
        assert "no conflict of interest" in full
    elif role == "main":
        assert len(doc.tables) == 2, f"QC FAIL: expected 2 editable Word tables in {path}, got {len(doc.tables)}"
        assert "Fig. S1C" in full and "Fig. S1A" in full and "Fig. S1B" in full
        assert "Online Resource 1" in full and "Online Resource 2" in full and "Online Resource 3" in full
        assert "Acknowledgments:" in full and "Writing – Review and Editing: All authors" in full
        assert "no conflict of interest" in full
        assert "(a–d)" not in full and "a Fragmented" not in full
        # Verify strict sequential first-appearance order for main Figs 1-8 and Supp Figs S1-S2
        body_text = "\n".join(p.text for p in doc.paragraphs if p.text.strip() != "Figure Captions")
        body_text = body_text.split("Figure Captions")[0]
        main_seen, supp_seen = [], []
        for m in re.finditer(r"Fig\.\s*(S?\d+)", body_text):
            tok = m.group(1)
            if tok.startswith("S"):
                if tok not in supp_seen: supp_seen.append(tok)
            else:
                if tok not in main_seen: main_seen.append(tok)
        assert main_seen == [str(k) for k in range(1, 9)], f"QC FAIL: Out-of-order main Figs in {path}: {main_seen}"
        assert supp_seen == ["S1", "S2"], f"QC FAIL: Out-of-order supp Figs in {path}: {supp_seen}"
    elif role == "cover":
        wc = sum(len(p.text.split()) for p in doc.paragraphs)
        assert wc <= 510, f"QC FAIL: Cover letter too long ({wc} words)"
        assert "SRR37932704" in full
    print(f"  [QC PASS] {os.path.basename(path)} ({role}) -> 100% verified")


def main():
    for code, cfg in JOURNAL_CONFIGS.items():
        tp = build_title_page(cfg)
        cl = build_cover_letter(cfg)
        ms, abs_wc, tot_wc = build_main_manuscript(cfg)
        t1, t2 = build_standalone_word_tables(cfg["out_dir"])
        qc_docx(tp, "title")
        qc_docx(cl, "cover")
        qc_docx(ms, "main")
        qc_docx(t1, "table")
        qc_docx(t2, "table")

    # Keep legacy TGG paths synchronized too
    for fn in ["Main_manuscript_TGG.docx", "Title_page_TGG.docx", "Cover_letter_TGG.docx",
               "Table_1_Provenance_and_Sequencing.docx", "Table_2_Mitogenome_Comparison.docx"]:
        shutil.copy2(os.path.join(TGG_DIR, fn), os.path.join(LEGACY_MS_DIR, fn))

    # Sync both submission packages cleanly into HANDOVER_PACKAGE_TGG_Parashorea_chinensis
    hp = f"{BASE}/HANDOVER_PACKAGE_TGG_Parashorea_chinensis"
    dst_fig = f"{hp}/01_Manuscript_Ready_to_Polish_and_Submit/Version_A_Functional_and_Integrative_Genomics_PRIMARY"
    dst_tgg = f"{hp}/01_Manuscript_Ready_to_Polish_and_Submit/Version_B_Tree_Genetics_and_Genomes_BACKUP"
    os.makedirs(dst_fig, exist_ok=True)
    os.makedirs(dst_tgg, exist_ok=True)
    for fn in os.listdir(FIG_DIR):
        shutil.copy2(os.path.join(FIG_DIR, fn), os.path.join(dst_fig, fn))
    for fn in os.listdir(TGG_DIR):
        shutil.copy2(os.path.join(TGG_DIR, fn), os.path.join(dst_tgg, fn))
        shutil.copy2(os.path.join(TGG_DIR, fn), os.path.join(hp, "01_Manuscript_Ready_to_Polish_and_Submit", fn))

    # Also copy standalone Word Table 1 & Table 2 into 03_Publication_Tables/ alongside the Excel workbooks
    shutil.copy2(os.path.join(FIG_DIR, "Table_1_Provenance_and_Sequencing.docx"), f"{hp}/03_Publication_Tables/Table_1_Provenance_and_Sequencing.docx")
    shutil.copy2(os.path.join(FIG_DIR, "Table_2_Mitogenome_Comparison.docx"), f"{hp}/03_Publication_Tables/Table_2_Mitogenome_Comparison.docx")

    # Also sync updated Fig_7, all 3 updated Excel tables, and REC FASTA into Handover + Figshare bundle!
    for ext, sub in [("pdf", "TIFF_and_PDF_for_Journal_Upload"), ("png", "PNG_for_Review_and_Slides"), ("tiff", "TIFF_and_PDF_for_Journal_Upload")]:
        shutil.copy2(
            f"{PUB}/figures/Fig_7_RNA_Editing_and_Selection.{ext}",
            f"{hp}/02_Publication_Figures/{sub}/Fig_7_RNA_Editing_and_Selection.{ext}"
        )
    for xl in ["Table_1_Provenance_and_Sequencing.xlsx", "Table_2_Mitogenome_Comparison.xlsx", "Supplementary_Tables_S1_to_S9.xlsx"]:
        shutil.copy2(f"{PUB}/tables/{xl}", f"{hp}/03_Publication_Tables/{xl}")
    shutil.copy2(f"{PUB}/tables/Supplementary_Tables_S1_to_S9.xlsx", f"{PUB}/Figshare_v2_upload_bundle/Supplementary_Tables_S1_to_S9.xlsx")
    shutil.copy2(f"{PUB}/tables/Supplementary_Tables_S1_to_S9.xlsx", f"{hp}/06_Figshare_v2_Upload_Bundle/Supplementary_Tables_S1_to_S9.xlsx")
    shutil.copy2(
        f"{PUB}/Figshare_v2_upload_bundle/mt_VN1_Chr1_REC_predominant_in_vivo.fasta",
        f"{hp}/06_Figshare_v2_Upload_Bundle/mt_VN1_Chr1_REC_predominant_in_vivo.fasta"
    )
    print("\nALL DUAL-JOURNAL PACKAGES (FIG + TGG), TABLES, FIG_7, AND REC FASTA SYNCED CLEANLY!")


if __name__ == "__main__":
    main()
