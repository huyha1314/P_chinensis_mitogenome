# *Parashorea chinensis* (Dipterocarpaceae) Mitogenome & Three-Compartment Comparative Genomics

Reproducible **Pixi-locked** bioinformatics pipeline, publication figure scripts, curated NCBI feature tables, and final datasets for:

> **Bipartite mitogenome architecture, repeat-mediated substoichiometric shifting, and organellar-nuclear gene transfer dynamics in the endangered tropical canopy tree *Parashorea chinensis* (Dipterocarpaceae)**  
> *Prepared for Tree Genetics & Genomes (Springer)*

---

## Key Biological & Methodological Highlights

1. **Conserved Bipartite Mitogenome & Experimental Proof of Organellar Depletion (`Fig. 1–3`)**:
   - Wild native Vietnamese *P. chinensis* (**VN1**, Than Sa – Phuong Hoang Nature Reserve, Thai Nguyen) resolves into a **322.7 Mb** nuclear genome (`97.5%` BUSCO `embryophyta_odb12`, `28,517` genes), a **151,970 bp** circular plastome (`PZ311195`), and a **413,247 bp** bipartite circular mitogenome (`Chr1`: `242,413 bp`, `PZ311196`; `Chr2`: `170,834 bp`, `PZ311197`; GC `44.87%`) sharing **36 unique intact native PCGs** and **3 native rRNAs** across `VN1`, wild Yunnan `CH1`, and *ex-situ* Hainan `CH2` (introduced 1978).
   - Auditing all `124.89 Gb` of public `CH2` PacBio CLR reads (`PRJNA1056647`) documents severe organellar depletion (`0.0117%` genuine mtDNA; `23×` median vs. `3,089–4,979×` in `CH2` Illumina). Controlled *in-silico* ONT downsampling of closed `VN1` (`150× → 15×`) reproduces `CH2`'s exact `"1-circle + 1-linear"` graph in `3/3` replicates at `50×` (`0/3` dual-circle closure at `≤50×`).
2. **Single-Molecule Substoichiometric Shifting (`Fig. 4`)**:
   - Oriented pairwise synteny resolves intraspecific structural variation to a single `~90.0 kb` inversion on Chr1 flanked by inverted repeat **REP_001** (`505 bp`, `99.01%` identity).
   - Direct single-molecule phasing confirms *in vivo* co-existence and reciprocal stoichiometric shifting across accessions: wild `VN1` (`99.13%` REC; `228/230` raw ONT reads) and *ex-situ* `CH2` (`100.0%` REC; `18/18` unique ZMWs) share the same predominant *in vivo* conformation, opposite to wild Yunnan `CH1` (`97.78%` REF / `2.22%` REC; `70/3,159` ONT reads), alongside four conserved minor active repeats replicated in both wild trees.
3. **Three-Compartment Phylogenomics & RNA-Edit-Masked Selection (`Fig. 5`, `Fig. 7`, `Fig. S2`)**:
   - Curated 69-CDS plastid phylogeny (`57,006 nt`, 15 taxa) is **100% concordant** with the nuclear species tree (*P. chinensis* sister to *Shorea leprosula*, UFBoot = `100`).
   - Mitochondrial matrices `M1–M4` (`33` orthologous intact PCGs, `147` parsimony-informative sites, `459` RNA-editing sites masked in `M3`) reject nuclear/plastid topologies (`AU p < 10⁻⁷⁰`) due to weak per-gene signal (`gCF = 3–30%`) and localized site conflict (*H. mollissima*, *D. zeylanicus*). Pervasive purifying selection dominates (`26/33` PCGs `dN/dS < 1.0`; masking predicted C-to-U RNA-editing codons lowers `dN/dS` across all 7 `>1` genes; `0` HyPhy MEME BH-FDR sites across `10,112` codons).
4. **2D ONT Physical IGT Validation & Competitive Three-Compartment RNA-seq (`Fig. 6`, `Fig. 8`, `Fig. S1`)**:
   - A 2D ONT physical verification gate validates **`157/161` NUPTs (`97.5%`, `59.7 kb`)** and **`150/155` NUMTs (`96.8%`, `53.0 kb`)** alongside `5` non-redundant MTPTs (`11,105 bp`), exposing a `105.3 kb` mis-scaffolded Chr3 artifact (`NUMT_block_051`; `226.1×` interior depth, `0` bridging ONT reads; absent from `CH1`).
   - Competitive three-compartment RNA-seq profiling (`CH1 CNR0420056`, `21.62M` pairs) proves **`77.8%`** of `20,911` unmasked mtDNA RNA alignments are non-mitochondrial (`65.0%` plastid MTPT + `6.0%` nuclear NUMT + `6.5%` ambiguous + `0.3%` unmapped vs. `22.2%` clean `MAPQ = 60`), empirically validates **`48/50` (`96.0%`)** covered DeepRedMt C-to-U sites (median `100.0%` efficiency) plus `7` novel sites and **`13` splice junctions** (`2` trans-spliced, `11` cis-spliced), and confirms **`18` non-redundant chimeric nuclear–IGT loci** (`11/18` inside host genes; `22/22` blocks conserved in `CH1`).

---

## Data Availability & Primary Repositories

| Resource | Repository / Accession |
|---|---|
| **VN1 Raw Reads (ONT V14 + Illumina PE150)** | NCBI BioProject [`PRJNA1448797`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1448797) / BioSample `SAMN57102671` (`SRR37932704`, `SRR37932705`) |
| **VN1 Nuclear WGS Assembly (`322.7 Mb`)** | DDBJ/ENA/GenBank `JBXGQC000000000` (version `JBXGQC010000000`) |
| **VN1 Plastome (`151,970 bp`)** | NCBI GenBank `PZ311195` |
| **VN1 Bipartite Mitogenome (`413,247 bp`)** | NCBI GenBank `PZ311196` (Chr1) & `PZ311197` (Chr2) |
| **Comparative Assemblies, Graphs & Annotations (v2)** | Figshare DOI [`10.6084/m9.figshare.31938579`](https://doi.org/10.6084/m9.figshare.31938579) (Version 2) |
| **Public Comparative Datasets** | CH1: CNGBdb `CNP0002104` (incl. RNA-seq `CNR0420056`); CH2: NCBI `PRJNA1056647` (`SRR27435950`, `SRR27435961`, `SRR27435972`) |

---

## Repository Structure

```text
P_chinensis_mitogenome/
├── pixi.toml & pixi.lock        # Locked reproducible bioinformatics & plotting environment
├── config/
│   └── paths.env.template       # Configurable workspace path template (copy to paths.env)
├── scripts/                     # End-to-end analysis pipeline (Steps 00 to 05)
│   ├── 00_preflight_check.sh
│   ├── 01_reconcile_and_tables.sh
│   ├── 02a_repeats_isomers_synteny.sh
│   ├── 02b_illumina_heteroplasmy.sh
│   ├── 02c_ont_downsampling_benchmark.sh
│   ├── 03_igt_clean_and_ont_validation.sh
│   ├── 04_phylogenomics_and_selection.sh
│   ├── 05_plant_stage3_rnaseq.sh
│   └── py/                      # Modular Python analytical scripts
├── publication_scripts/         # Figure (Fig 1–8, S1–S2) & Excel table generators
├── figures/                     # Final 600 DPI PNGs + pure-vector Fig 3 PDF
├── tables/                      # Final formatted Table 1, Table 2 & Tables S1–S9 (.xlsx)
└── ncbi_feature_tables/         # Validated 5-column GenBank .tbl files (PZ311196–PZ311197)
```

---

## Quick Start (Reproducing the Pipeline with Pixi)

```bash
# 1. Install pixi (https://pixi.sh) and clone this repository
git clone https://github.com/huyha1314/P_chinensis_mitogenome.git
cd P_chinensis_mitogenome

# 2. Install the exact locked environment (Python 3.12, R 4.5, minimap2, bwa-mem2, HISAT2,
#    StringTie, Flye, MUMmer4, MAFFT, trimAl, IQ-TREE 3, HyPhy, SAMtools, BCFtools, BEDTools)
pixi install

# 3. Configure local paths for downloaded NCBI/CNGBdb/Figshare inputs
cp config/paths.env.template config/paths.env
# Edit config/paths.env to point BASE_DIR to your local data directory

# 4. Run pipeline stages sequentially
pixi run bash scripts/00_preflight_check.sh
pixi run bash scripts/01_reconcile_and_tables.sh
pixi run bash scripts/02a_repeats_isomers_synteny.sh
pixi run bash scripts/02b_illumina_heteroplasmy.sh
pixi run bash scripts/02c_ont_downsampling_benchmark.sh
pixi run bash scripts/03_igt_clean_and_ont_validation.sh
pixi run bash scripts/04_phylogenomics_and_selection.sh
pixi run bash scripts/05_plant_stage3_rnaseq.sh
```

*(Earlier preliminary scripts from the initial 2026 draft remain preserved in the repository git history at commit `c0ec747`.)*
