# Dual-Compartment Translational Pharmacology of Pseudokinase ERBB3

Passed internal AI review (2026-12-07).

[![Verified Reproducible](https://github.com/jmbailey-bio/ERBB3/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/ERBB3/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24948924.svg)](https://doi.org/10.5281/zenodo.24948924)

**Author:** Jacob M. Bailey ([ORCID: 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Target:** ERBB3 / HER3 (`ENSG00000065361`, UniProt `P21860`, RefSeq `NM_001982.4`)  
**Preprint DOI:** [10.5281/zenodo.24948924](https://doi.org/10.5281/zenodo.24948924)  
**Preprint:** [ERBB3_Translational_Pharmacology_Preprint.pdf](ERBB3_Translational_Pharmacology_Preprint.pdf) ([Markdown source](ERBB3_Translational_Pharmacology_Preprint.md))

---

## Overview

This offline-reproducible repository integrates five primary-data translational pharmacology audits of human pseudokinase ERBB3 (HER3):

1. **Functional Genomics & Chemical Viability (`depmap_erbb3_analysis.py`):**
   * Single-nucleotide GRCh38 `NM_001982.4` exon and precursor-codon mapping of all 13/13 Broad DepMap Avana, KY, and Humagne *ERBB3* sgRNA spacers (`12/13` upstream of the transmembrane helix aa 642–664; `13/13` upstream of the pseudokinase domain aa 707–979, with Humagne Exon 17 at juxtamembrane codon 670).
   * Strict `PatientID` deduplication across Broad DepMap 24Q4 (1,178 models collapsed to 1,129 unique donors, including AU565/SK-BR-3 `PT-8CE6ah` and OC314/OC316 `PT-3doOpy`) and SHA-256 checksum-verified Open Targets 26.12 (1,464 tissue-screen rows / 1,361 unique models; release-aware GraphQL fallback).
   * Quantifies expression–dependency decoupling: HER2+ breast (40.0%) and head-and-neck (35.5%) show peak genetic essentiality, skin/melanoma ranks #1 among whole DepMap lineages in *ERBB3* RNA expression (median 6.53 log₂[TPM+1], 9.09% essential), and colorectal/bowel ranks #2 among whole lineages (6.11 log₂[TPM+1]) with 0.0% genetic essentiality (0/61 donors), alongside PRISM 24Q2 viability (`REP.PRIMARY` vs. `REP.1M`) and E3 ligase expression profiles.
2. **Multi-Cohort Human Bulk RNA-Seq & CellGemma Calibration (`geo_erbb3_rnaseq_audit.py`):**
   * Uniformly reanalyzes 7 primary human NCBI GEO bulk RNA-seq studies (`GSE304195`, `GSE155341`, `GSE323366`, `GSE207514`, `GSE189461`, `GSE307574`, `GSE161743`) documenting positive aggregate *ERBB3* RNA shifts (+0.52 to +1.40 log₂FC; 3/6 contrasts passing global FDR, noting a time-zero EGFR baseline and one negative DTP line) under lapatinib, osimertinib, erlotinib, and alpelisib, while transparently reporting genome-wide versus 42-gene panel BH-FDR and non-significant Day 7 *CDKN1A*/*GDF15* trends in pooled HER3-DXd PDXs.
   * Audits 5 verbatim local MLX CellGemma runs (`cellgemma_erbb3_predictions.json`), quantifying ribosomal/OXPHOS/translation-factor prefix rates, prompt-echo down-bias, sign conflicts, anti-concordance of matched lapatinib vs. SK-BR-3 (`21.6%`, Fisher OR = 0.067, BH-FDR *q* = 1.88 × 10⁻¹²), and tumor-composition-compatible marker concordance vs. clinical biopsies (`GSE161743`, 77.1%).
3. **27-Quarter FDA FAERS Pharmacovigilance & DailyMed SPL Audit (`faers_erbb3_analysis.py`):**
   * Streams all 27 FDA FAERS ASCII QDE archives (2020Q1–2026Q3; 60,429 deleted cases purged → `N = 9,779,939` canonical surviving cases; `ROLE_COD == 'DN'` excluded) with automated zero-contamination per-`(primaryid, PS drug_seq)` cancer-code allowlist filtering (excluding 1,225 non-malignant breast lesions, 128 breast in-situ and 15 lung stage-0 entries, and all procedural/biomarker co-terms; disclosing that 7 of 163,441 cases [0.004%] qualified solely via Paget disease of nipple, which per NCI staging can accompany either DCIS or invasive carcinoma) and zero pairwise overlap across breast-cancer-restricted (`N = 163,441`), lung/NSCLC (`N = 93,370`; histology-coded NSCLC sensitivity `N = 64,899`), and pancreatic carcinoma (`N = 11,048`) cohorts nested within `Solid_Tumor_BG` (`N = 711,295`).
   * Reports sparse early zenocutuzumab surveillance (7 global PS cases, including 2 infusion-related reactions matching BIZENGRI §5.1 and 1 hospitalized case with co-reported sepsis and fatal outcome), disjoint modality contrasts (T-DXd vs. osimertinib lung ILD OR = 6.74, *q* = 2.28 × 10⁻³⁷; histology-coded NSCLC OR = 4.23), monotherapy sensitivities, sound multi-course strict-definite versus open-interval THER temporal overlap audits with statin/levothyroxine negative controls, and 9 verbatim 2025–2026 DailyMed FDA SPL XML labels.
4. **19-Structure Dual-Compartment 3D Atlas & SASA Ablation (`pdb_erbb3_structure_sasa.py`):**
   * Programmatically aligns 19 experimental human ERBB3 mmCIF structures (15 X-ray, 4 cryo-EM) to full-length UniProt `P21860` (+19 signal peptide offset audit).
   * Computes exact 160-point Fibonacci Shrake–Rupley SASA on Biological Assembly 1 vs. external lattice mates (0 mates for cryo-EM `7MN5`/`7MN6`/`7MN8`/`8YRY`), isolating protein-only EGFR C-lobe burial (`1,409–1,459 Å²` on `4RIW–4RIY`), Fab-bound chain `C1` TK-huA3 burial (`881.6 Å²` on `9I1Q`), matched `HER2(S310F)` trastuzumab complex (`7MN8`), zenocutuzumab arm MF3178 (`5O4O`), and `6OP9` bosutinib radial/bond-axis exit clearances plus resolved-NZ surface lysines.
5. **Offline RDKit Degrader Blueprint Validation (`validate_erbb3_protacs_rdkit.py`):**
   * Locks 9 clinical/published benchmarks (including bosutinib `6OP9`, `TX1-85-1`, and `TX2-121-1`) against PubChem InChIKeys and validates 6 strictly untested computational ERBB3 pseudokinase PROTAC blueprints (`ERBB3-DEG-1..6`, standardized 5/6/7-atom linkers, manual basic-amine pKa disclosure) across 16 automated RDKit unit tests.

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

All tracked figure scripts read exclusively from tracked CSV tables in the repository root. For exact cold replay from scratch, provision versioned inputs under `.cache/`:
* **Pinned Open Targets `26.12` snapshot (tracked in repo root):** `opentargets_erbb3_26_12_snapshot.json` (SHA-256 `f38ddd90f7477c0817b947960daa4fc01a561ec10c9c86f7becea87f821801a9`; `depmap_erbb3_analysis.py` reads `.cache/opentargets_erbb3_full.json` or falls back to this tracked file automatically and refuses unpinned cache/live GraphQL drift unless `ALLOW_UNPINNED_OT_CACHE=1`).
* **Broad DepMap `24Q4` (`.cache/depmap/`, release DOI [https://doi.org/10.25452/figshare.plus.27993248.v1](https://doi.org/10.25452/figshare.plus.27993248.v1)):**
  * `CRISPRGeneEffect.csv` (SHA-256 `3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b`)
  * `CRISPRScreenMap.csv` ([https://ndownloader.figshare.com/files/51065159](https://ndownloader.figshare.com/files/51065159), SHA-256 `668347965c7d5283da79ef7b6d315951d0cf6c5313551305971e8eec9503b3be`)
  * `Model.csv` (SHA-256 `b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa`)
  * `OmicsSomaticMutations.csv` (SHA-256 `92e86ab6a8457ef99908daf2a2c82d9529320e23cd6c6b7adc128adc1e0f41c8`)
  * `OmicsExpressionProteinCodingGenesTPMLogp1.csv` (SHA-256 `2a71dc94110efcc0221eae821bb93a9f03b54bea16f005818911a09d33383d56`)
  * `OmicsAbsoluteCNGene.csv` (SHA-256 `5f530c797bf12bce68cccc3e763b29491c368bbbced8971733bed807a13b8c13`)
  * `OmicsFusionFiltered.csv` (SHA-256 `4c697522de4485e0f581655fe8e900db739e12d457c5debc3083ae0db3e630f6`)
  * Auto-downloaded guide maps when absent: `AvanaGuideMap.csv` (`https://ndownloader.figshare.com/files/51063575`, SHA-256 `fad40ace063d0d61815bcb7719a2bc017cec6b29103a8fed3653742e834a3755`), `KYGuideMap.csv` (`https://ndownloader.figshare.com/files/51065258`, SHA-256 `ae34b14f04dbaa90dc961f57dba4a8619ebf842f8365b8cd72854a1441539337`), `HumagneGuideMap.csv` (`https://ndownloader.figshare.com/files/51065234`, SHA-256 `db94475e2d8b3e5e3587e067020176cbda3340f696fe45d3deacb6b248cc3f7a`), and `CRISPRInferredGuideEfficacy.csv` (`https://ndownloader.figshare.com/files/51064919`, SHA-256 `dd753c0219d2fd3176ff64d9f0daacedbfaa58babcfac6b40251f426644f8ab3`).
* **Broad PRISM `24Q2` (`.cache/depmap/`, auto-downloaded when absent):**
  * `Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv` (`https://ndownloader.figshare.com/files/46630978`, SHA-256 `13a85da9e45656c455d3911a4491f3636d7d0975a9d2333dc3d0a3e2cd3b0526`)
  * `Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv` (`https://ndownloader.figshare.com/files/46630981`, SHA-256 `7e78f5901c1a97d2baab0789ab89832e716388da4eacaa9f094e7d2f2f5a3463`)
  * `Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv` (`https://ndownloader.figshare.com/files/46630984`, SHA-256 `3b6554cfc6c765af53088a676edc7bce00ee7d84fe808b93bbfa892de607bc3d`)
* **FDA FAERS ASCII QDE (`2020Q1`–`2026Q3`, `.cache/faers_zips/`, from `https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html`):** `faers_ascii_2020q1.zip` through `faers_ascii_2026q3.zip`.
* **NCBI GEO, NIH DailyMed SPL XMLs (9 labels), and RCSB PDB mmCIFs (19 structures):** Auto-fetched into `.cache/` when absent.
