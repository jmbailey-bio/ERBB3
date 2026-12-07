# Dual-Compartment Translational Pharmacology of Pseudokinase ERBB3

[![Verified Reproducible](https://github.com/jmbailey-bio/ERBB3/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ERBB3/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Target:** ERBB3 / HER3 (`ENSG00000065361`, UniProt `P21860`, RefSeq `NM_001982.4`)  
**Preprint:** [ERBB3_Translational_Pharmacology_Preprint.pdf](ERBB3_Translational_Pharmacology_Preprint.pdf) ([Markdown source](ERBB3_Translational_Pharmacology_Preprint.md))

---

## Overview

This offline-reproducible repository integrates five primary-data translational pharmacology audits of human pseudokinase ERBB3 (HER3):

1. **Functional Genomics & Chemical Viability (`depmap_erbb3_analysis.py`):**
   * Single-nucleotide GRCh38 `NM_001982.4` exon/domain mapping of all 13/13 Broad DepMap Avana, KY, and Humagne *ERBB3* sgRNA spacers (100% cutting upstream of the transmembrane helix and pseudokinase domain).
   * Strict `PatientID` deduplication across Broad DepMap 24Q4 (1,178 models collapsed to 1,129 unique donors; collapsing duplicate donor sibling lines including AU565/SK-BR-3 `PT-8CE6ah` and *ERBB3* p.V104M OC314/OC316 `PT-3doOpy`) and Open Targets 26.12 (1,464 tissue-screen rows / 1,361 unique models).
   * Quantifies antigen-density versus signaling-dependency decoupling (HER2+ breast 40.0% and head-and-neck 35.5% genetically essential vs. colorectal cancer median expression 6.11 log2[TPM+1] yet 0.0% essential across 61 donors), PRISM 24Q2 viability (`REP.PRIMARY` vs. `REP.1M`), and cytosolic vs. cell-surface E3 ligase profiles.
2. **Multi-Cohort Human Bulk RNA-Seq & CellGemma Calibration (`geo_erbb3_rnaseq_audit.py`):**
   * Uniformly reanalyzes 7 primary human NCBI GEO bulk RNA-seq studies (`GSE304195`, `GSE155341`, `GSE323366`, `GSE207514`, `GSE189461`, `GSE307574`, `GSE161743`) documenting consistent compensatory *ERBB3* rebound (+0.52 to +1.40 log2FC) under lapatinib, osimertinib, erlotinib, and alpelisib.
   * Audits 5 verbatim local MLX CellGemma runs (`cellgemma_erbb3_predictions.json`), quantifying ribosomal/OXPHOS up-inflation (58% on *ERBB3* KO, 52% on lapatinib), prompt-echoing, sign conflicts, and direct anti-concordance of matched lapatinib prediction vs. empirical SK-BR-3 lapatinib (`21.6%`, Fisher OR = 0.067, BH-FDR *q* = 1.88 × 10⁻¹²).
3. **27-Quarter FDA FAERS Pharmacovigilance & DailyMed SPL Audit (`faers_erbb3_analysis.py`):**
   * Streams all 27 FDA FAERS ASCII QDE quarters (2020Q1–2026Q3; 60,429 deleted cases purged → `N = 9,779,939` surviving cases; `ROLE_COD == 'DN'` excluded) with strict per-`(primaryid, PS drug_seq)` competing-diagnosis exclusion enforcing zero overlap across `Breast_Restricted` (`N = 164,875`), `NSCLC_Restricted` (`N = 93,527`), and `Pancreatic_Restricted` (`N = 11,050`).
   * Reports sparse early post-marketing surveillance for FDA-approved zenocutuzumab (7 global PS cases) and investigational HER3 ADCs alongside high-powered modality contrasts (e.g., trastuzumab deruxtecan vs. osimertinib NSCLC ILD OR = 6.72, *q* = 2.70 × 10⁻³⁷), four-state calendar-validated THER DDI overlap forensics with statin/levothyroxine negative controls, and 9 verbatim 2025–2026 NIH DailyMed FDA SPL XML labels.
4. **19-Structure Dual-Compartment 3D Atlas & SASA Ablation (`pdb_erbb3_structure_sasa.py`):**
   * Programmatically aligns 19 experimental human ERBB3 mmCIF structures (15 X-ray, 4 cryo-EM) to full-length UniProt `P21860` (+19 signal peptide offset audit).
   * Computes exact 160-point Fibonacci Shrake–Rupley SASA on deposited Biological Assembly 1 vs. external crystallographic lattice mates (0 mates for cryo-EM `7MN5`/`7MN6`/`7MN8`/`8YRY`), mapping extracellular Domain I–IV clinical Fab epitopes (including zenocutuzumab arm MF3178 `5O4O`) and intracellular pseudokinase `6OP9` bosutinib/Cys721 exit geometry plus exposed surface lysines.
5. **Offline RDKit Degrader Blueprint Validation (`validate_erbb3_protacs_rdkit.py`):**
   * Locks 9 clinical/published benchmarks (including bosutinib `6OP9`, `TX1-85-1`, and `TX2-121-1`) against PubChem InChIKeys and validates 6 strictly untested computational ERBB3 pseudokinase PROTAC blueprints (`ERBB3-DEG-1..6`) across 16 automated RDKit unit and negative-control tests.

## Reproducibility

```bash
PYTHONDONTWRITEBYTECODE=1 python3 depmap_erbb3_analysis.py
PYTHONDONTWRITEBYTECODE=1 python3 geo_erbb3_rnaseq_audit.py
PYTHONDONTWRITEBYTECODE=1 python3 faers_erbb3_analysis.py
PYTHONDONTWRITEBYTECODE=1 python3 pdb_erbb3_structure_sasa.py
PYTHONDONTWRITEBYTECODE=1 python3 validate_erbb3_protacs_rdkit.py
PYTHONDONTWRITEBYTECODE=1 python3 make_erbb3_figures.py
PYTHONDONTWRITEBYTECODE=1 python3 build_pdf.py
```

All tracked figure scripts read exclusively from tracked CSV tables in the repository root.
