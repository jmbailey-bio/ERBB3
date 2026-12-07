#!/usr/bin/env python3
"""Pillar 3: 27-Quarter Primary FDA FAERS ASCII QDE (2020Q1-2026Q3) & Verbatim 2025-2026
DailyMed SPL Pharmacovigilance Audit for ERBB3/HER3 & HER-Family Oncology Therapeutics.

Methodology & Hardened Pharmacovigilance Safeguards:
  1. Streams all 27 quarterly FDA FAERS ASCII Quarterly Data Extract (QDE) ZIPs (2020Q1-2026Q3):
     - Exact FDA case-level deduplication purging every '*DELET*.txt' case across all 27 quarters
       (60,429 deleted cases purged from 9,840,368 -> canonical N = 9,779,939 unique surviving
       cases; retaining latest caseversion -> fda_dt -> primaryid).
     - Strict exclusion of ROLE_COD == 'DN' (Drug Not Administered).
     - Explicit INDI.indi_drug_seq == DRUG.drug_seq (Primary Suspect) linkage verification.
  2. Strict per-(primaryid, PS drug_seq) malignant-indication & allowlist purity:
     - Collects ALL INDI_PT terms linked to each qualifying PS drug sequence and rejects any
       sequence carrying competing malignancies, non-malignant/unspecified breast lesions
       (e.g., BREAST NEOPLASM, INTRADUCTAL PROLIFERATIVE BREAST LESION), procedural/therapy
       co-terms (CHEMOTHERAPY, ADJUVANT THERAPY, NEOADJUVANT THERAPY), biomarker-only co-terms
       (EGFR GENE MUTATION, HER2 POSITIVE), or unknown-indication co-terms — allowing ONLY
       explicit metastatic-site / malignant-progression descriptors alongside the qualifying term.
     - Verifies ZERO cross-cohort overlap across Breast_Restricted, Lung_NSCLC_Restricted, and
       Pancreatic_Restricted strata (all three subsets of overarching Solid_Tumor_BG), plus
       explicit NSCLC_Histology_Coded_Sens (requiring MedDRA NSCLC histology coding, excluding
       NOS malignant lung neoplasm) and single-agent Monotherapy sensitivity strata.
  3. Honest sparse post-marketing surveillance of FDA-approved HER2xHER3 bispecific
     zenocutuzumab (BIZENGRI, Dec 2024 accelerated approval for NRG1+ NSCLC & PDAC) and
     investigational/expanded-access HER3 agents (patritumab deruxtecan / HER3-DXd / U3-1402 /
     MK-1022, izalontamab brengitecan / BL-B01D1, seribantumab / MM-121), benchmarked head-to-head
     against 8 high-volume approved HER2/EGFR comparators spanning all 3 therapeutic modalities:
       - DXd TOP1i ADC payload twin: trastuzumab deruxtecan (ENHERTU)
       - HER2-HER3 dimerization & ECD mAbs: pertuzumab (PERJETA), trastuzumab (HERCEPTIN;
         strictly excluding T-DXd, T-DM1, and fixed-dose PHESGO)
       - HER2/pan-HER/EGFR TKIs: tucatinib (TUKYSA), lapatinib (TYKERB), neratinib (NERLYNX),
         afatinib (GILOTRIF), osimertinib (TAGRISSO).
  4. Twelve purified MedDRA AE & progression clusters (ILD/Pneumonitis, Cardiotoxicity/LVEF/HF,
     Infusion-Related Reactions, Hepatotoxicity/DILI, Cytopenias/Neutropenia, Thrombocytopenia,
     Diarrhea/GI, Skin/Mucosal/Paronychia, QTc Prolongation/Torsades, Peripheral Neuropathy,
     Nausea/Vomiting, and Disease Progression/Treatment Failure) with Haldane-corrected ROR,
     exact two-sided Fisher p, 95% CIs, WHO-UMC IC025, and Benjamini-Hochberg FDR q.
  5. Calendar-validated 4-state THER temporal overlap forensics on mechanistic co-reporting DDIs
     (CYP3A4 inhibitors, CYP2C8 inhibitors, Acid-Suppressants/PPIs, QTc drugs) alongside
     transparent Statin and Levothyroxine negative controls.
  6. Verbatim 2025-2026 NIH DailyMed FDA SPL XML download & verification (<versionNumber>,
     <setId>, <effectiveTime>, Boxed Warnings, and Section 5 subsections) for all 9 FDA labels.

100% portable: uses Path(__file__).resolve().parent and .cache/faers_zips/ + .cache/labels/.
"""

from __future__ import annotations

import calendar
import datetime as dt
import json
import math
import re
import ssl
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
QDE_DIR = CACHE_DIR / "faers_zips"
LABEL_DIR = CACHE_DIR / "labels"
QDE_DIR.mkdir(parents=True, exist_ok=True)
LABEL_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q > 3)
]
FDA_QDE_URL_TMPL = "https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"


def fetch_api_json(url: str, cache_path: Path | None = None) -> dict[str, Any] | None:
    """Resilient JSON fetch handling OpenFDA NOT_FOUND->None while raising RuntimeError on real API errors."""
    if cache_path is not None and cache_path.exists():
        return json.loads(cache_path.read_text(encoding="utf-8"))
    req = urllib.request.Request(url, headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
    try:
        with urllib.request.urlopen(req, context=SSL_CTX, timeout=45) as resp:
            obj = json.loads(resp.read().decode("utf-8"))
        if cache_path is not None:
            cache_path.write_text(json.dumps(obj, indent=2), encoding="utf-8")
        time.sleep(0.25)
        return obj
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and "NOT_FOUND" in body and "ENDPOINT_NOT_FOUND" not in body:
            return None
        raise RuntimeError(f"API HTTP {exc.code} for {url}: {body[:200]}") from exc


def ensure_qde_zip(q: str) -> Path:
    zp = QDE_DIR / f"faers_ascii_{q}.zip"
    if zp.exists() and zp.stat().st_size > 100_000:
        return zp
    url = FDA_QDE_URL_TMPL.format(q=q)
    req = urllib.request.Request(url, headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        zp.write_bytes(resp.read())
    time.sleep(0.3)
    return zp


# ---------------------------------------------------------------------------
# Normalized ERBB3/HER3 & HER-Family Drug Matchers (ROLE_COD == 'DN' excluded)
# ---------------------------------------------------------------------------
DRUG_PATTERNS: dict[str, re.Pattern[str]] = {
    "zenocutuzumab": re.compile(r"\b(ZENOCUTUZUMAB(?:[- ]ZBCO)?|BIZENGRI|MCLA[- ]?128)\b"),
    "patritumab_dxd": re.compile(r"\b(PATRITUMAB DERUXTECAN|HER3[- ]?DXD|U3[- ]?1402|MK[- ]?1022)\b"),
    "izalontamab_bren": re.compile(r"\b(IZALONTAMAB(?: BRENGITECAN)?|BL[- ]?B01D1|BMS[- ]?986507)\b"),
    "seribantumab": re.compile(r"\b(SERIBANTUMAB|MM[- ]?121)\b"),
    "trastuzumab_dxd": re.compile(r"\b((?:FAM[- ])?TRASTUZUMAB DERUXTECAN(?:[- ]NXKI)?|ENHERTU|DS[- ]?8201|T[- ]?DXD)\b"),
    "pertuzumab": re.compile(r"\b(PERTUZUMAB|PERJETA)\b"),
    "trastuzumab": re.compile(r"\b(TRASTUZUMAB|HERCEPTIN|OGIVRI|KANJINTI|HERZUMA|TRAZIMERA|ONTRUZANT)\b"),
    "tucatinib": re.compile(r"\b(TUCATINIB|TUKYSA)\b"),
    "lapatinib": re.compile(r"\b(LAPATINIB|TYKERB|TYVERB)\b"),
    "neratinib": re.compile(r"\b(NERATINIB|NERLYNX)\b"),
    "afatinib": re.compile(r"\b(AFATINIB|GILOTRIF|GIOTRIF)\b"),
    "osimertinib": re.compile(r"\b(OSIMERTINIB|TAGRISSO|AZD[- ]?9291)\b"),
}
DRUG_LIST = list(DRUG_PATTERNS.keys())
DRUG_BIT = {d: (1 << i) for i, d in enumerate(DRUG_LIST)}

# Exclude combination/ADC products from bare trastuzumab and fixed-dose pertuzumab+trastuzumab (PHESGO)
TRAST_EXCLUDE_RE = re.compile(r"\b(DERUXTECAN|EMTANSINE|KADCYLA|ENHERTU|PERTUZUMAB|PHESGO|DUOCARMAZINE)\b")
PERT_EXCLUDE_RE = re.compile(r"\b(PHESGO)\b")

COMED_PATTERNS: dict[str, re.Pattern[str]] = {
    "CYP3A4_Inhib": re.compile(
        r"\b(KETOCONAZOLE|ITRACONAZOLE|POSACONAZOLE|VORICONAZOLE|FLUCONAZOLE|"
        r"CLARITHROMYCIN|ERYTHROMYCIN|RITONAVIR|COBICISTAT|PAXLOVID|NIRMATRELVIR|"
        r"DILTIAZEM|VERAPAMIL|NEFAZODONE|TELITHROMYCIN)\b"
    ),
    "CYP2C8_Inhib": re.compile(r"\b(GEMFIBROZIL|CLOPIDOGREL|PLAVIX|TRIMETHOPRIM|DEFERASIROX)\b"),
    "Acid_Suppressant_PPI": re.compile(
        r"\b(OMEPRAZOLE|PRILOSEC|PANTOPRAZOLE|PROTONIX|ESOMEPRAZOLE|NEXIUM|"
        r"LANSOPRAZOLE|PREVACID|RABEPRAZOLE|ACIPHEX|DEXLANSOPRAZOLE|DEXILANT|"
        r"FAMOTIDINE|PEPCID|RANITIDINE|ZANTAC|CIMETIDINE)\b"
    ),
    "QTc_Drug": re.compile(
        r"\b(ONDANSETRON|ZOFRAN|AMIODARONE|CORDARONE|SOTALOL|DOFETILIDE|HALOPERIDOL|"
        r"QUETIAPINE|SEROQUEL|CITALOPRAM|ESCITALOPRAM|LEXAPRO|CLARITHROMYCIN|"
        r"AZITHROMYCIN|LEVOFLOXACIN|MOXIFLOXACIN|CIPROFLOXACIN|FLUCONAZOLE|"
        r"VORICONAZOLE|POSACONAZOLE|DOMPERIDONE|METHADONE)\b"
    ),
    "Statin_NegCtrl": re.compile(
        r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|"
        r"PRAVASTATIN|PRAVACHOL|PITAVASTATIN|LOVASTATIN|FLUVASTATIN)\b"
    ),
    "Levothyroxine_NegCtrl": re.compile(
        r"\b(LEVOTHYROXINE|SYNTHROID|EUTHYROX|LEVOXYL|TIROSINT|L-THYROXINE)\b"
    ),
}
COMED_LIST = list(COMED_PATTERNS.keys())
COMED_BIT = {c: (1 << i) for i, c in enumerate(COMED_LIST)}

# ---------------------------------------------------------------------------
# Unit-Tested Word-Bounded Malignant Indication Stratifiers (Zero Contamination)
# ---------------------------------------------------------------------------
# Strictly malignant breast indications (excludes unspecified BREAST NEOPLASM,
# INTRADUCTAL PROLIFERATIVE BREAST LESION, and INTRADUCTAL PAPILLARY BREAST NEOPLASM)
BREAST_INCLUDE_RE = re.compile(
    r"\b(BREAST CANCER|BREAST CARCINOMA|INVASIVE DUCTAL BREAST|"
    r"INVASIVE LOBULAR BREAST|DUCTAL ADENOCARCINOMA OF BREAST|INFLAMMATORY CARCINOMA OF BREAST|"
    r"TRIPLE NEGATIVE BREAST|HER2 POSITIVE BREAST|HER2-POSITIVE BREAST|"
    r"OESTROGEN RECEPTOR POSITIVE BREAST|ESTROGEN RECEPTOR POSITIVE BREAST|"
    r"METASTATIC BREAST CANCER|BREAST CANCER METASTATIC|BREAST CANCER STAGE|"
    r"BREAST CANCER RECURRENT|BREAST CANCER FEMALE|BREAST CANCER MALE|"
    r"INVASIVE BREAST CARCINOMA|PAGET'S DISEASE OF NIPPLE)\b"
)
BREAST_EXCLUDE_RE = re.compile(
    r"\b(BENIGN|FIBROADENOMA|MASTITIS|SCREENING|PROPHYLAXIS|BREAST PAIN|CANCER PAIN|"
    r"PROLIFERATIVE BREAST LESION|PAPILLARY BREAST NEOPLASM|IN SITU|STAGE 0|"
    r"LUNG|PANCREA|GASTRIC|STOMACH|COLORECTAL|COLON|RECTAL|PROSTATE|OVARIAN|"
    r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|MELANOMA|RENAL|BLADDER|HEPATOCELLULAR)\b"
)

# Primary malignant lung/NSCLC (excludes SCLC, mesothelioma, pulmonary metastases; includes NOS malignant lung carcinoma)
NSCLC_INCLUDE_RE = re.compile(
    r"\b(NON-SMALL CELL LUNG CANCER|NON SMALL CELL LUNG CANCER|NSCLC|"
    r"LUNG ADENOCARCINOMA|SQUAMOUS CELL CARCINOMA OF LUNG|LARGE CELL LUNG CARCINOMA|LARGE CELL LUNG CANCER|"
    r"ADENOSQUAMOUS CELL LUNG|BRONCHIOALVEOLAR CARCINOMA|LUNG NEOPLASM MALIGNANT|"
    r"LUNG CANCER|BRONCHOGENIC CARCINOMA)\b"
)
# Strict histology-coded NSCLC sensitivity (excludes NOS LUNG NEOPLASM MALIGNANT & LUNG CANCER METASTATIC)
NSCLC_HIST_INCLUDE_RE = re.compile(
    r"\b(NON-SMALL CELL LUNG CANCER|NON SMALL CELL LUNG CANCER|NSCLC|"
    r"LUNG ADENOCARCINOMA|SQUAMOUS CELL CARCINOMA OF LUNG|LARGE CELL LUNG CARCINOMA|LARGE CELL LUNG CANCER|"
    r"ADENOSQUAMOUS CELL LUNG|BRONCHIOALVEOLAR CARCINOMA)\b"
)
NSCLC_EXCLUDE_RE = re.compile(
    r"(?<!NON-)(?<!NON )\bSMALL CELL LUNG\b|\b(SCLC|MESOTHELIOMA|BENIGN|SCREENING|PROPHYLAXIS|"
    r"IN SITU|STAGE 0|METASTASES TO LUNG|METASTASIS TO LUNG|PULMONARY METASTAS|CANCER PAIN|"
    r"BREAST|PANCREA|GASTRIC|STOMACH|COLORECTAL|COLON|PROSTATE|OVARIAN|"
    r"LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|MELANOMA|RENAL|BLADDER)\b"
)

PDAC_INCLUDE_RE = re.compile(
    r"\b(PANCREATIC CARCINOMA|PANCREATIC CANCER|PANCREATIC ADENOCARCINOMA|"
    r"DUCTAL ADENOCARCINOMA OF PANCREAS|PANCREATIC NEOPLASM MALIGNANT|"
    r"METASTATIC PANCREATIC|PANCREATIC CARCINOMA METASTATIC|PANCREATIC CARCINOMA STAGE|"
    r"PANCREATIC CARCINOMA RECURRENT)\b"
)
PDAC_EXCLUDE_RE = re.compile(
    r"\b(NEUROENDOCRINE|ISLET CELL|BENIGN|PANCREATITIS|CYST|SCREENING|PROPHYLAXIS|"
    r"METASTASES TO PANCREAS|BREAST|LUNG|GASTRIC|COLORECTAL|LEUKAEMIA|LEUKEMIA|LYMPHOMA)\b"
)

SOLID_INCLUDE_RE = re.compile(
    r"\b(CARCINOMA|ADENOCARCINOMA|CANCER|SARCOMA|MELANOMA|GLIOBLASTOMA|GLIOMA|"
    r"MESOTHELIOMA|NEUROBLASTOMA|CHOLANGIOCARCINOMA|HEPATOCELLULAR|NEPHROBLASTOMA|"
    r"SOLID TUMOUR|SOLID TUMOR|NEOPLASM MALIGNANT|MALIGNANT NEOPLASM|METASTATIC NEOPLASM)\b"
)
SOLID_EXCLUDE_RE = re.compile(
    r"\b(LEUKAEMIA|LEUKEMIA|LYMPHOMA|MYELOMA|MYELODYSPLASTIC|MYELOFIBROSIS|"
    r"POLYCYTHAEMIA|THROMBOCYTHAEMIA|WALDENSTROM|BENIGN|SCREENING|PROPHYLAXIS|"
    r"CANCER PAIN|CANCER SURGERY|TUMOUR PAIN|TUMOR PAIN|TUMOUR LYSIS|TUMOR LYSIS)\b"
)

# Strict metastatic-site / generic-malignancy co-term allowlist on qualifying PS sequences.
# Explicitly REJECTS procedural/therapy terms (CHEMOTHERAPY, ADJUVANT/NEOADJUVANT THERAPY),
# biomarker-only co-terms (EGFR GENE MUTATION, HER2 POSITIVE), and UNKNOWN INDICATION!
METASTATIC_SITE_ALLOWLIST = {
    "NEOPLASM MALIGNANT",
    "SOLID TUMOUR",
    "SOLID TUMOR",
    "METASTATIC NEOPLASM",
    "MALIGNANT NEOPLASM PROGRESSION",
    "METASTASES TO CENTRAL NERVOUS SYSTEM",
    "METASTASES TO BONE",
    "METASTASES TO LIVER",
    "METASTASES TO LUNG",
    "METASTASES TO LYMPH NODES",
    "METASTASES TO BRAIN",
    "METASTASES TO PLEURA",
}

FORBIDDEN_COTERM_GUARD = {
    "BREAST NEOPLASM",
    "INTRADUCTAL PROLIFERATIVE BREAST LESION",
    "INTRADUCTAL PAPILLARY BREAST NEOPLASM",
    "CHEMOTHERAPY",
    "ADJUVANT THERAPY",
    "NEOADJUVANT THERAPY",
    "ANTINEOPLASTIC THERAPY",
    "MAINTENANCE THERAPY",
    "EGFR GENE MUTATION",
    "HER2 POSITIVE",
    "PRODUCT USED FOR UNKNOWN INDICATION",
}


def classify_indi_term(ipt: str) -> tuple[bool, bool, bool, bool, bool]:
    """Return (is_solid, is_breast, is_lung_nsclc, is_nsclc_hist, is_pdac)."""
    is_br = bool(BREAST_INCLUDE_RE.search(ipt) and not BREAST_EXCLUDE_RE.search(ipt))
    is_ns = bool(NSCLC_INCLUDE_RE.search(ipt) and not NSCLC_EXCLUDE_RE.search(ipt))
    is_nh = bool(NSCLC_HIST_INCLUDE_RE.search(ipt) and not NSCLC_EXCLUDE_RE.search(ipt))
    is_pd = bool(PDAC_INCLUDE_RE.search(ipt) and not PDAC_EXCLUDE_RE.search(ipt))
    is_so = bool(is_br or is_ns or is_pd or (SOLID_INCLUDE_RE.search(ipt) and not SOLID_EXCLUDE_RE.search(ipt)))
    return (is_so, is_br, is_ns, is_nh, is_pd)


def run_indication_unit_tests() -> None:
    """Guard against non-malignant breast, NOS-vs-histology lung, procedural/biomarker co-terms, SCLC, pNET, and hematologic leaks."""
    for t in ["BREAST CANCER", "HER2 POSITIVE BREAST CANCER", "BREAST CANCER METASTATIC", "INVASIVE DUCTAL BREAST CARCINOMA"]:
        s, b, n, nh, p = classify_indi_term(t)
        assert s and b and not n and not nh and not p, f"Breast failed on {t}"
    for t in ["NON-SMALL CELL LUNG CANCER", "LUNG ADENOCARCINOMA", "SQUAMOUS CELL CARCINOMA OF LUNG", "LARGE CELL LUNG CANCER"]:
        s, b, n, nh, p = classify_indi_term(t)
        assert s and not b and n and nh and not p, f"Histology NSCLC failed on {t}"
    for t in ["LUNG NEOPLASM MALIGNANT", "LUNG CANCER METASTATIC"]:
        s, b, n, nh, p = classify_indi_term(t)
        assert s and not b and n and (not nh) and not p, f"NOS Lung separation failed on {t}"
    for t in ["PANCREATIC CARCINOMA", "PANCREATIC ADENOCARCINOMA", "PANCREATIC CARCINOMA METASTATIC"]:
        s, b, n, nh, p = classify_indi_term(t)
        assert s and not b and not n and not nh and p, f"PDAC failed on {t}"
    for t in [
        "BREAST NEOPLASM", "INTRADUCTAL PROLIFERATIVE BREAST LESION", "INTRADUCTAL PAPILLARY BREAST NEOPLASM",
        "SMALL CELL LUNG CANCER", "METASTASES TO LUNG", "PANCREATIC NEUROENDOCRINE TUMOUR",
        "PANCREATITIS", "BREAST FIBROADENOMA", "CANCER PAIN", "CHRONIC MYELOID LEUKAEMIA",
        "ACUTE MYELOID LEUKAEMIA", "PRODUCT USED FOR UNKNOWN INDICATION",
        "CHEMOTHERAPY", "ADJUVANT THERAPY", "NEOADJUVANT THERAPY", "EGFR GENE MUTATION",
    ]:
        s, b, n, nh, p = classify_indi_term(t)
        assert not b and not n and not nh and not p, f"Negative control leaked on {t}: {(s, b, n, nh, p)}"
        assert t not in METASTATIC_SITE_ALLOWLIST or t == "METASTASES TO LUNG", f"Forbidden co-term in allowlist: {t}"
    for t in ["CHRONIC MYELOID LEUKAEMIA", "ACUTE MYELOID LEUKAEMIA", "CANCER PAIN", "BENIGN PROSTATIC HYPERPLASIA"]:
        s, _, _, _, _ = classify_indi_term(t)
        assert not s, f"Solid BG leaked on {t}"


# ---------------------------------------------------------------------------
# 12 Purified MedDRA Adverse Event Clusters
# ---------------------------------------------------------------------------
AE_CLUSTERS: dict[str, set[str]] = {
    "ILD_Pneumonitis": {
        "INTERSTITIAL LUNG DISEASE", "PNEUMONITIS", "PULMONARY FIBROSIS",
        "ORGANISING PNEUMONIA", "IDIOPATHIC INTERSTITIAL PNEUMONIA", "ALVEOLITIS",
        "ACUTE INTERSTITIAL PNEUMONITIS", "RADIATION PNEUMONITIS", "PULMONARY TOXICITY",
        "LUNG INFILTRATION", "LUNG OPACITY", "HYPERSENSITIVITY PNEUMONITIS",
        "ACUTE RESPIRATORY DISTRESS SYNDROME", "DIFFUSE ALVEOLAR DAMAGE",
    },
    "Cardiotoxicity_LVEF_HF": {
        "EJECTION FRACTION DECREASED", "LEFT VENTRICULAR DYSFUNCTION", "CARDIOMYOPATHY",
        "CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE",
        "CARDIAC FAILURE CHRONIC", "LEFT VENTRICULAR FAILURE", "VENTRICULAR DYSFUNCTION",
        "CARDIOTOXICITY", "SYSTOLIC DYSFUNCTION", "CONGESTIVE CARDIOMYOPATHY",
        "DILATED CARDIOMYOPATHY", "MYOCARDITIS", "CARDIOGENIC SHOCK",
    },
    "Infusion_Related_Reaction": {
        "INFUSION RELATED REACTION", "INFUSION RELATED HYPERSENSITIVITY REACTION",
        "ANAPHYLACTIC REACTION", "ANAPHYLACTIC SHOCK", "ANAPHYLACTOID REACTION",
        "HYPERSENSITIVITY", "CYTOKINE RELEASE SYNDROME", "CHILLS",
    },
    "Hepatotoxicity_DILI": {
        "HEPATOTOXICITY", "DRUG-INDUCED LIVER INJURY", "HEPATIC FAILURE", "ACUTE HEPATIC FAILURE",
        "LIVER INJURY", "HEPATITIS", "HEPATITIS ACUTE", "HEPATITIS TOXIC", "HEPATITIS CHOLESTATIC",
        "HEPATOCELLULAR INJURY", "CHOLESTATIC LIVER INJURY", "MIXED LIVER INJURY",
        "ALANINE AMINOTRANSFERASE INCREASED", "ASPARTATE AMINOTRANSFERASE INCREASED",
        "TRANSAMINASES INCREASED", "HYPERBILIRUBINAEMIA", "BLOOD BILIRUBIN INCREASED",
        "LIVER FUNCTION TEST INCREASED", "LIVER FUNCTION TEST ABNORMAL", "JAUNDICE",
        "HEPATIC ENZYME INCREASED", "HEPATIC FUNCTION ABNORMAL", "HEPATIC NECROSIS",
    },
    "Cytopenia_Neutropenia": {
        "NEUTROPENIA", "FEBRILE NEUTROPENIA", "NEUTROPHIL COUNT DECREASED",
        "AGRANULOCYTOSIS", "GRANULOCYTOPENIA", "LEUKOPENIA", "WHITE BLOOD CELL COUNT DECREASED",
        "PANCYTOPENIA", "MYELOSUPPRESSION", "BONE MARROW FAILURE", "APLASTIC ANAEMIA",
        "ANAEMIA", "HAEMOGLOBIN DECREASED",
    },
    "Thrombocytopenia": {
        "THROMBOCYTOPENIA", "PLATELET COUNT DECREASED", "IMMUNE THROMBOCYTOPENIA",
    },
    "Diarrhea_GI": {
        "DIARRHOEA", "DIARRHOEA HAEMORRHAGIC", "COLITIS", "ENTEROCOLITIS",
        "ENTERITIS", "GASTROINTESTINAL PERFORATION", "INTESTINAL PERFORATION",
        "DEHYDRATION",
    },
    "Skin_Mucosal_Paronychia": {
        "RASH", "RASH MACULO-PAPULAR", "DERMATITIS ACNEIFORM", "ACNE", "PARONYCHIA",
        "PALMAR-PLANTAR ERYTHRODYSAESTHESIA SYNDROME", "STOMATITIS", "MUCOSAL INFLAMMATION",
        "DRY SKIN", "SKIN FISSURES", "PRURITUS", "STEVENS-JOHNSON SYNDROME",
        "TOXIC EPIDERMAL NECROLYSIS", "ERYTHEMA MULTIFORME", "DERMATITIS EXFOLIATIVE",
    },
    "QTc_Prolongation_Torsades": {
        "ELECTROCARDIOGRAM QT PROLONGED", "LONG QT SYNDROME", "TORSADE DE POINTES",
        "VENTRICULAR TACHYCARDIA", "VENTRICULAR FIBRILLATION", "VENTRICULAR ARRHYTHMIA",
    },
    "Peripheral_Neuropathy": {
        "NEUROPATHY PERIPHERAL", "PERIPHERAL SENSORY NEUROPATHY", "PERIPHERAL MOTOR NEUROPATHY",
        "POLYNEUROPATHY", "PARAESTHESIA", "HYPOAESTHESIA",
    },
    "Nausea_Vomiting": {
        "NAUSEA", "VOMITING", "DECREASED APPETITE",
    },
    "Disease_Progression_Failure": {
        "MALIGNANT NEOPLASM PROGRESSION", "DISEASE PROGRESSION", "NEOPLASM PROGRESSION",
        "THERAPY NON-RESPONDER", "DRUG INEFFECTIVE", "TREATMENT FAILURE",
        "DRUG RESISTANCE", "THERAPEUTIC RESPONSE DECREASED", "THERAPEUTIC PRODUCT EFFECT DECREASED",
    },
}
AE_LIST = list(AE_CLUSTERS.keys())
AE_BIT = {a: (1 << i) for i, a in enumerate(AE_LIST)}
PT_TO_AE_BITS: dict[str, int] = {}
for ae_name, pts in AE_CLUSTERS.items():
    b = AE_BIT[ae_name]
    for pt in pts:
        PT_TO_AE_BITS[pt] = PT_TO_AE_BITS.get(pt, 0) | b


def find_zip_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pat = re.compile(rf"(^|/)ASCII/{prefix}\d{{2}}Q\d\.txt$|(^|/){prefix}\d{{2}}Q\d\.txt$", re.I)
    for m in zf.namelist():
        if pat.search(m):
            return m
    return None


def parse_faers_date(raw: str) -> tuple[dt.date, dt.date] | None:
    """Parse FAERS YYYY / YYYYMM / YYYYMMDD into calendar-validated (earliest, latest) date interval."""
    s = raw.strip()
    if not s or not s.isdigit():
        return None
    if len(s) == 8:
        y, mo, d = int(s[:4]), int(s[4:6]), int(s[6:8])
        if 1990 <= y <= 2027 and 1 <= mo <= 12:
            maxd = calendar.monthrange(y, mo)[1]
            if 1 <= d <= maxd:
                dt_obj = dt.date(y, mo, d)
                return (dt_obj, dt_obj)
    elif len(s) == 6:
        y, mo = int(s[:4]), int(s[4:6])
        if 1990 <= y <= 2027 and 1 <= mo <= 12:
            maxd = calendar.monthrange(y, mo)[1]
            return (dt.date(y, mo, 1), dt.date(y, mo, maxd))
    elif len(s) == 4:
        y = int(s)
        if 1990 <= y <= 2027:
            return (dt.date(y, 1, 1), dt.date(y, 12, 31))
    return None


def classify_ther_definite(
    tki_intervals: list[tuple[dt.date | None, dt.date | None, dt.date | None, dt.date | None]],
    comed_intervals: list[tuple[dt.date | None, dt.date | None, dt.date | None, dt.date | None]],
) -> str:
    """Strict conservative calendar-bound THER classification.

    Each course tuple is (s_earliest, s_latest, e_earliest, e_latest).
    An ordering (OVERLAPPING, PRIOR, or POST) is assigned ONLY if it holds for EVERY
    valid calendar realization compatible with partial YYYY / YYYYMM dates and missing endpoints.
    Mixed prior + post without overlap returns MIXED_PRIOR_POST (never defaulted to PRIOR).
    """
    if not tki_intervals or not comed_intervals:
        return "UNKNOWN_OR_INDETERMINATE"
    saw_prior = False
    saw_post = False
    saw_indeterminate = False
    for ts_lo, ts_hi, te_lo, te_hi in tki_intervals:
        if ts_lo is None and te_lo is None:
            saw_indeterminate = True
            continue
        # Definite guaranteed active span [t_def_start, t_def_end] (if course active on >=1 day)
        t_s_max = ts_hi if ts_hi is not None else te_hi
        t_e_min = te_lo if te_lo is not None else ts_lo
        for cs_lo, cs_hi, ce_lo, ce_hi in comed_intervals:
            if cs_lo is None and ce_lo is None:
                saw_indeterminate = True
                continue
            c_s_max = cs_hi if cs_hi is not None else ce_hi
            c_e_min = ce_lo if ce_lo is not None else cs_lo
            # Guaranteed overlap across ALL compatible realizations:
            # exists day x >= max(latest possible starts) and x <= min(earliest possible ends)
            if t_s_max is not None and c_s_max is not None and t_e_min is not None and c_e_min is not None:
                if max(t_s_max, c_s_max) <= min(t_e_min, c_e_min):
                    return "DEFINITE_OVERLAP"
            # Guaranteed strictly POST (comed started strictly after TKI definitely ended)
            if te_hi is not None and cs_lo is not None and cs_lo > te_hi:
                saw_post = True
            # Guaranteed strictly PRIOR (TKI started strictly after comed definitely ended)
            elif ce_hi is not None and ts_lo is not None and ts_lo > ce_hi:
                saw_prior = True
            else:
                # This course pair cannot exclude overlap across all compatible realizations
                saw_indeterminate = True
    if saw_indeterminate:
        return "UNKNOWN_OR_INDETERMINATE"
    if saw_prior and saw_post:
        return "MIXED_PRIOR_POST"
    if saw_prior:
        return "DEFINITE_PRIOR"
    if saw_post:
        return "DEFINITE_POST"
    return "UNKNOWN_OR_INDETERMINATE"


def classify_ther_open_interval(
    tki_intervals: list[tuple[dt.date | None, dt.date | None, dt.date | None, dt.date | None]],
    comed_intervals: list[tuple[dt.date | None, dt.date | None, dt.date | None, dt.date | None]],
) -> str:
    """Permissive open-interval sensitivity THER classification (missing end treated as ongoing)."""
    if not tki_intervals or not comed_intervals:
        return "UNPARSABLE_OR_MISSING_DATES"
    has_evaluable = False
    saw_prior = False
    saw_post = False
    for ts_lo, _, _, te_hi in tki_intervals:
        for cs_lo, _, _, ce_hi in comed_intervals:
            if ts_lo is None and te_hi is None:
                continue
            if cs_lo is None and ce_hi is None:
                continue
            t_lo = ts_lo if ts_lo is not None else te_hi
            t_hi = te_hi if te_hi is not None else dt.date(2027, 12, 31)
            c_lo = cs_lo if cs_lo is not None else ce_hi
            c_hi = ce_hi if ce_hi is not None else dt.date(2027, 12, 31)
            if t_lo is None or c_lo is None:
                continue
            has_evaluable = True
            if te_hi is not None and c_lo > te_hi:
                saw_post = True
            elif ce_hi is not None and t_lo > ce_hi:
                saw_prior = True
            elif t_lo <= c_hi and c_lo <= t_hi:
                return "OVERLAPPING"
    if not has_evaluable:
        return "UNPARSABLE_OR_MISSING_DATES"
    if saw_prior and saw_post:
        return "MIXED_PRIOR_POST"
    if saw_prior:
        return "NON_OVERLAPPING_PRIOR"
    if saw_post:
        return "NON_OVERLAPPING_POST"
    return "UNPARSABLE_OR_MISSING_DATES"


def run_ther_unit_tests() -> None:
    """Verify strict partial-date & missing-endpoint THER boundary logic."""
    # Partial-month TKI (202310..202312) vs complete comed (20231213..20231226) -> indeterminate under definite rule
    s_t, e_t = parse_faers_date("202310"), parse_faers_date("202312")
    s_c, e_c = parse_faers_date("20231213"), parse_faers_date("20231226")
    iv_t = [(s_t[0], s_t[1], e_t[0], e_t[1])]
    iv_c = [(s_c[0], s_c[1], e_c[0], e_c[1])]
    assert classify_ther_definite(iv_t, iv_c) == "UNKNOWN_OR_INDETERMINATE"
    assert classify_ther_open_interval(iv_t, iv_c) == "OVERLAPPING"
    # End-date-only courses (None..20190904 vs None..20190905) -> indeterminate under definite rule
    e1, e2 = parse_faers_date("20190904"), parse_faers_date("20190905")
    assert classify_ther_definite([(None, None, e1[0], e1[1])], [(None, None, e2[0], e2[1])]) == "UNKNOWN_OR_INDETERMINATE"
    # Open-ended statin (20180101..None) vs bounded TKI (20230501..20230510) -> indeterminate under definite rule
    st_s = parse_faers_date("20180101")
    tk_s, tk_e = parse_faers_date("20230501"), parse_faers_date("20230510")
    assert classify_ther_definite([(tk_s[0], tk_s[1], tk_e[0], tk_e[1])], [(st_s[0], st_s[1], None, None)]) == "UNKNOWN_OR_INDETERMINATE"
    # Exact complete-date overlap -> DEFINITE_OVERLAP
    t1s, t1e = parse_faers_date("20231001"), parse_faers_date("20231231")
    assert classify_ther_definite([(t1s[0], t1s[1], t1e[0], t1e[1])], iv_c) == "DEFINITE_OVERLAP"
    # Mixed prior + post courses (all pairs strictly non-overlapping) -> MIXED_PRIOR_POST
    p1s, p1e = parse_faers_date("20230101"), parse_faers_date("20230201")
    p2s, p2e = parse_faers_date("20230801"), parse_faers_date("20230901")
    assert classify_ther_definite([(tk_s[0], tk_s[1], tk_e[0], tk_e[1])], [(p1s[0], p1s[1], p1e[0], p1e[1]), (p2s[0], p2s[1], p2e[0], p2e[1])]) == "MIXED_PRIOR_POST"
    # Multi-course soundness counterexample: one open course could overlap while a second is strictly post -> INDETERMINATE
    f_s, f_e = parse_faers_date("20230110"), parse_faers_date("20230115")
    c_open = parse_faers_date("20230101")
    c_post_s, c_post_e = parse_faers_date("20230120"), parse_faers_date("20230125")
    assert classify_ther_definite(
        [(f_s[0], f_s[1], f_e[0], f_e[1])],
        [(c_open[0], c_open[1], None, None), (c_post_s[0], c_post_s[1], c_post_e[0], c_post_e[1])],
    ) == "UNKNOWN_OR_INDETERMINATE"
    # Reverse multi-course counterexample: one end-only course could overlap while a second is strictly prior -> INDETERMINATE
    c_end_only = parse_faers_date("20230125")
    c_prior_s, c_prior_e = parse_faers_date("20230101"), parse_faers_date("20230105")
    assert classify_ther_definite(
        [(f_s[0], f_s[1], f_e[0], f_e[1])],
        [(None, None, c_end_only[0], c_end_only[1]), (c_prior_s[0], c_prior_s[1], c_prior_e[0], c_prior_e[1])],
    ) == "UNKNOWN_OR_INDETERMINATE"


def calc_2x2_stats(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Compute Haldane-corrected OR/ROR, 95% CI, exact two-sided Fisher p, and WHO-UMC IC025."""
    n_tot = a + b + c + d
    # Haldane-Anscombe 0.5 continuity correction when any cell is 0
    if a == 0 or b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        corr = True
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
        corr = False
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se)
    ci_hi = math.exp(math.log(ror) + 1.96 * se)
    _, pval = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
    # WHO-UMC Information Component (IC & IC025 approximation, Bate et al. / Noren et al.)
    exp_a = ((a + b) * (a + c)) / max(1, n_tot)
    ic = math.log2((a + 0.5) / (exp_a + 0.5))
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
    return {
        "a": int(a),
        "b": int(b),
        "c": int(c),
        "d": int(d),
        "ror": round(ror, 4),
        "ci95_lo": round(ci_lo, 4),
        "ci95_hi": round(ci_hi, 4),
        "fisher_p": float(pval),
        "ic": round(ic, 4),
        "ic025": round(ic025, 4),
        "haldane_corrected": corr,
    }


def audit_dailymed_labels() -> pd.DataFrame:
    """Download/verify 9 verbatim 2025-2026 NIH DailyMed FDA SPL XML labels."""
    labels_spec = [
        ("BIZENGRI", "zenocutuzumab-zbco", "HER2xHER3 Bispecific mAb", "203daea4-fc87-40a4-a92f-ba2351b16de1", "BIZENGRI_zenocutuzumab.xml"),
        ("ENHERTU", "fam-trastuzumab deruxtecan-nxki", "HER2-DXd ADC (TOP1i)", "7e67e73e-ddf4-4e4d-8b50-09d7514910b6", "ENHERTU_trastuzumab_dxd.xml"),
        ("PERJETA", "pertuzumab", "HER2 Dimerization-Blocking mAb", "17f85d17-ab71-4f5b-9fe3-0b8c822f69ff", "PERJETA_pertuzumab.xml"),
        ("HERCEPTIN", "trastuzumab", "HER2 Domain IV mAb", "492dbdb2-077e-4064-bff3-372d6af0a7a2", "HERCEPTIN_trastuzumab.xml"),
        ("TUKYSA", "tucatinib", "HER2-Selective Reversible TKI", "f27eb1b9-b7fc-424e-988f-84dd7bb195a3", "TUKYSA_tucatinib.xml"),
        ("TYKERB", "lapatinib", "Dual EGFR/HER2 Reversible TKI", "eee37f88-ec6a-4c30-b8aa-e2c71f93088c", "TYKERB_lapatinib.xml"),
        ("NERLYNX", "neratinib", "Irreversible Pan-HER TKI", "d1e41dcf-e82a-47c2-a0ad-6c6eef621834", "NERLYNX_neratinib.xml"),
        ("GILOTRIF", "afatinib", "Irreversible Pan-HER TKI", "fd638e5e-8032-e7ca-0179-95e96ab5d387", "GILOTRIF_afatinib.xml"),
        ("TAGRISSO", "osimertinib", "Irreversible 3rd-Gen EGFR TKI", "5e81b4a7-b971-45e1-9c31-29cea8c87ce7", "TAGRISSO_osimertinib.xml"),
    ]
    ns = {"hl7": "urn:hl7-org:v3"}
    rows: list[dict[str, Any]] = []
    for brand, generic, modality, expected_setid, fname in labels_spec:
        xp = LABEL_DIR / fname
        if not xp.exists() or xp.stat().st_size < 1000:
            url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{expected_setid}.xml"
            req = urllib.request.Request(url, headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
            with urllib.request.urlopen(req, context=SSL_CTX, timeout=45) as resp:
                xp.write_bytes(resp.read())
            time.sleep(0.2)
        root = ET.fromstring(xp.read_bytes())
        setid = root.find("hl7:setId", ns).attrib.get("root", "")
        assert setid.lower() == expected_setid.lower(), f"SetID mismatch for {brand}: {setid} != {expected_setid}"
        ver = root.find("hl7:versionNumber", ns).attrib.get("value", "")
        eff = root.find("hl7:effectiveTime", ns).attrib.get("value", "")
        bw_text = ""
        sec5_titles: list[str] = []
        for sec in root.iter("{urn:hl7-org:v3}section"):
            code = sec.find("hl7:code", ns)
            cval = code.attrib.get("code", "") if code is not None else ""
            if cval == "34066-1":
                bw_text = " ".join("".join(sec.itertext()).split())
            elif cval == "43685-7":
                for sub in sec.findall(".//hl7:section/hl7:title", ns):
                    t = " ".join("".join(sub.itertext()).split())
                    if t:
                        sec5_titles.append(t)
        s5_join = " | ".join(sec5_titles)
        bw_u = bw_text.upper()
        s5_u = s5_join.upper()
        rows.append({
            "brand_name": brand,
            "generic_name": generic,
            "modality": modality,
            "dailymed_setid": setid,
            "spl_version": int(ver) if ver.isdigit() else ver,
            "effective_date": f"{eff[:4]}-{eff[4:6]}-{eff[6:8]}" if len(eff) >= 8 else eff,
            "has_boxed_warning": bool(bw_text),
            "boxed_ild": "INTERSTITIAL LUNG" in bw_u or "PULMONARY TOXICITY" in bw_u,
            "boxed_cardiotox_lvef": "CARDIOMYOPATHY" in bw_u or "LEFT VENTRICULAR" in bw_u,
            "boxed_hepatotoxicity": "HEPATOTOXICITY" in bw_u,
            "boxed_embryo_fetal": "EMBRYO-FETAL" in bw_u,
            "sec5_ild_pneumonitis": "INTERSTITIAL LUNG" in s5_u or "PULMONARY TOXICITY" in s5_u,
            "sec5_cardiotox_lvef": "LEFT VENTRICULAR" in s5_u or "CARDIOMYOPATHY" in s5_u or "EJECTION FRACTION" in s5_u,
            "sec5_infusion_reaction": "INFUSION" in s5_u,
            "sec5_hepatotoxicity": "HEPATO" in s5_u or "HEPATIC" in s5_u,
            "sec5_neutropenia_cytopenia": "NEUTROPENIA" in s5_u or "APLASTIC" in s5_u,
            "sec5_diarrhea": "DIARRHEA" in s5_u,
            "sec5_qtc": "QT" in s5_u,
            "sec5_severe_skin": "SKIN" in s5_u or "CUTANEOUS" in s5_u or "STEVENS-JOHNSON" in s5_u,
            "boxed_warning_excerpt": bw_text[:180] if bw_text else "None",
            "section5_subsections": s5_join,
        })
    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "faers_erbb3_label_audit.csv", index=False)
    return df


def main() -> None:
    run_indication_unit_tests()
    run_ther_unit_tests()
    label_df = audit_dailymed_labels()
    print(f"Verified {len(label_df)} verbatim 2025-2026 DailyMed FDA SPL XML labels.")

    zip_paths = [(q, ensure_qde_zip(q)) for q in QUARTERS]

    # -----------------------------------------------------------------------
    # PASS 1: Exact FDA case deduplication (DELET purge + latest caseversion)
    # -----------------------------------------------------------------------
    deleted_cases: set[str] = set()
    best_case: dict[str, tuple[int, int, int, int, int, int]] = {}  # caseid -> (casever, fda_dt_int, pid, yr, sex_code, age_yr_int)

    for q, zp in zip_paths:
        with zipfile.ZipFile(zp, "r") as zf:
            for mem in zf.namelist():
                if "DELET" in mem.upper() and mem.lower().endswith(".txt"):
                    with zf.open(mem) as f:
                        for raw_line in f:
                            cid = raw_line.decode("utf-8", errors="replace").strip()
                            if cid and cid.isdigit():
                                deleted_cases.add(cid)
            demo_mem = find_zip_member(zf, "DEMO")
            if not demo_mem:
                continue
            with zf.open(demo_mem) as f:
                hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                i_pid = hdr.index("primaryid")
                i_cid = hdr.index("caseid")
                i_ver = hdr.index("caseversion")
                i_fdt = hdr.index("fda_dt")
                i_sex = hdr.index("sex") if "sex" in hdr else -1
                i_age = hdr.index("age") if "age" in hdr else -1
                i_agec = hdr.index("age_cod") if "age_cod" in hdr else -1
                for raw_line in f:
                    parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_cid, i_ver, i_fdt):
                        continue
                    cid = parts[i_cid].strip()
                    pid_s = parts[i_pid].strip()
                    if not cid or not pid_s.isdigit():
                        continue
                    ver = int(parts[i_ver]) if parts[i_ver].isdigit() else 0
                    fdt_s = parts[i_fdt].strip()
                    fdt = int(fdt_s) if fdt_s.isdigit() else 0
                    pid = int(pid_s)
                    yr = int(fdt_s[:4]) if len(fdt_s) >= 4 and fdt_s[:4].isdigit() else int(q[:4])
                    sex_s = parts[i_sex].strip().upper() if i_sex >= 0 and len(parts) > i_sex else ""
                    sex_c = 1 if sex_s == "F" else (2 if sex_s == "M" else 0)
                    age_y = -1
                    if i_age >= 0 and i_agec >= 0 and len(parts) > max(i_age, i_agec):
                        a_s = parts[i_age].strip()
                        ac = parts[i_agec].strip().upper()
                        if a_s:
                            try:
                                av = float(a_s)
                                if ac == "YR" and 0 <= av <= 115:
                                    age_y = int(round(av))
                                elif ac == "DEC" and 0 <= av <= 11:
                                    age_y = int(round(av * 10))
                                elif ac == "MON" and 0 <= av <= 1380:
                                    age_y = int(round(av / 12.0))
                            except ValueError:
                                pass
                    prev = best_case.get(cid)
                    if prev is None or (ver, fdt, pid) > (prev[0], prev[1], prev[2]):
                        best_case[cid] = (ver, fdt, pid, yr, sex_c, age_y)

    raw_unique_cases = len(best_case)
    purged_count = 0
    for cid in list(best_case.keys()):
        if cid in deleted_cases:
            del best_case[cid]
            purged_count += 1

    n_cases = len(best_case)
    print(f"FAERS 27Q Pass 1: raw_unique={raw_unique_cases:,}, purged_deleted={purged_count:,}, canonical_surviving={n_cases:,}")

    pid_to_idx: dict[int, int] = {}
    case_year = np.zeros(n_cases, dtype=np.int16)
    case_sex = np.zeros(n_cases, dtype=np.uint8)
    case_age = np.full(n_cases, -1, dtype=np.int16)
    for idx, rec in enumerate(best_case.values()):
        pid_to_idx[rec[2]] = idx
        case_year[idx] = rec[3]
        case_sex[idx] = rec[4]
        case_age[idx] = rec[5]
    del best_case
    del deleted_cases

    # Allocate compact per-case bitmasks
    ps_drug_mask = np.zeros(n_cases, dtype=np.uint16)
    any_drug_mask = np.zeros(n_cases, dtype=np.uint16)
    comed_mask = np.zeros(n_cases, dtype=np.uint16)
    active_drug_count = np.zeros(n_cases, dtype=np.uint16)
    ae_mask = np.zeros(n_cases, dtype=np.uint32)
    outc_mask = np.zeros(n_cases, dtype=np.uint8)  # bit0=DE, bit1=HO, bit2=LT

    # Per-case indication flags (strict per-(primaryid, PS drug_seq) malignant allowlist purity!)
    has_ps_solid = np.zeros(n_cases, dtype=np.bool_)
    has_ps_breast = np.zeros(n_cases, dtype=np.bool_)
    has_ps_nsclc = np.zeros(n_cases, dtype=np.bool_)
    has_ps_nsclc_hist = np.zeros(n_cases, dtype=np.bool_)
    has_ps_pdac = np.zeros(n_cases, dtype=np.bool_)
    has_ps_pdac_ductal = np.zeros(n_cases, dtype=np.bool_)
    has_ps_breast_competing_rej = np.zeros(n_cases, dtype=np.bool_)
    has_ps_nsclc_competing_rej = np.zeros(n_cases, dtype=np.bool_)
    has_ps_nsclc_hist_competing_rej = np.zeros(n_cases, dtype=np.bool_)
    has_ps_pdac_competing_rej = np.zeros(n_cases, dtype=np.bool_)

    # Per-drug PS-linked strict indication bitmasks (INDI.indi_drug_seq == drug's own PS drug_seq)
    drug_ps_solid_mask = np.zeros(n_cases, dtype=np.uint16)
    drug_ps_breast_mask = np.zeros(n_cases, dtype=np.uint16)
    drug_ps_nsclc_mask = np.zeros(n_cases, dtype=np.uint16)
    drug_ps_nsclc_hist_mask = np.zeros(n_cases, dtype=np.uint16)
    drug_ps_pdac_mask = np.zeros(n_cases, dtype=np.uint16)

    # Track retained qualifying-sequence terms for automated zero-contamination audit
    retained_br_terms: Counter[str] = Counter()
    retained_ns_terms: Counter[str] = Counter()
    retained_nh_terms: Counter[str] = Counter()
    retained_pd_terms: Counter[str] = Counter()

    # Track drug sequences for THER temporal overlap audit & sparse ERBB3 case inspection
    focal_ps_seqs: dict[tuple[int, str], set[str]] = defaultdict(set)
    comed_seqs_by_case: dict[int, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    sparse_erbb3_cases: dict[int, dict[str, Any]] = {}
    SPARSE_ERBB3_BITS = DRUG_BIT["zenocutuzumab"] | DRUG_BIT["patritumab_dxd"] | DRUG_BIT["izalontamab_bren"] | DRUG_BIT["seribantumab"]

    drug_cache: dict[str, tuple[int, int]] = {}
    indi_cache: dict[str, tuple[bool, bool, bool, bool, bool]] = {}

    def classify_drug(dtxt: str) -> tuple[int, int]:
        hit = drug_cache.get(dtxt)
        if hit is not None:
            return hit
        t_bits = 0
        for dname, pat in DRUG_PATTERNS.items():
            if pat.search(dtxt):
                if dname == "trastuzumab" and TRAST_EXCLUDE_RE.search(dtxt):
                    continue
                if dname == "pertuzumab" and PERT_EXCLUDE_RE.search(dtxt):
                    continue
                t_bits |= DRUG_BIT[dname]
        c_bits = 0
        for cname, pat in COMED_PATTERNS.items():
            if pat.search(dtxt):
                c_bits |= COMED_BIT[cname]
        res = (t_bits, c_bits)
        drug_cache[dtxt] = res
        return res

    def classify_indi(ipt: str) -> tuple[bool, bool, bool, bool, bool]:
        hit = indi_cache.get(ipt)
        if hit is not None:
            return hit
        res = classify_indi_term(ipt)
        indi_cache[ipt] = res
        return res

    # -----------------------------------------------------------------------
    # PASS 2: Stream DRUG, INDI (strict per-(pid, PS drug_seq) purity), REAC, OUTC, THER
    # -----------------------------------------------------------------------
    ther_intervals: dict[tuple[int, str], list[tuple[dt.date | None, dt.date | None, dt.date | None, dt.date | None]]] = defaultdict(list)

    for q, zp in zip_paths:
        with zipfile.ZipFile(zp, "r") as zf:
            q_ps_seqs: dict[int, set[str]] = defaultdict(set)
            q_drug_ps_seq_bits: dict[tuple[int, str], int] = defaultdict(int)
            q_case_comed_seqs: dict[int, list[tuple[int, str]]] = defaultdict(list)
            q_needed_ther_keys: set[tuple[int, str]] = set()

            drug_mem = find_zip_member(zf, "DRUG")
            if drug_mem:
                with zf.open(drug_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("drug_seq")
                    i_role = hdr.index("role_cod")
                    i_dn = hdr.index("drugname")
                    i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else i_dn
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq, i_role, i_dn):
                            continue
                        role = parts[i_role].strip().upper()
                        if role == "DN":
                            continue
                        pid_s = parts[i_pid]
                        cidx = pid_to_idx.get(int(pid_s)) if pid_s.isdigit() else None
                        if cidx is None:
                            continue
                        if active_drug_count[cidx] < 65000:
                            active_drug_count[cidx] += 1
                        seq = parts[i_seq].strip()
                        if role == "PS":
                            q_ps_seqs[cidx].add(seq)
                        dtxt = (parts[i_dn] + " " + (parts[i_ai] if len(parts) > i_ai else "")).upper()
                        t_bits, c_bits = classify_drug(dtxt)
                        if t_bits:
                            any_drug_mask[cidx] |= t_bits
                            if t_bits & SPARSE_ERBB3_BITS:
                                rec = sparse_erbb3_cases.setdefault(cidx, {"quarter": q, "year": int(case_year[cidx]), "drugs": [], "indis": [], "pts": [], "outcs": []})
                                rec["drugs"].append(f"{role}:{parts[i_dn].strip()}")
                            if role == "PS":
                                ps_drug_mask[cidx] |= t_bits
                                q_drug_ps_seq_bits[(cidx, seq)] |= t_bits
                                q_needed_ther_keys.add((cidx, seq))
                                for dname in DRUG_LIST:
                                    if t_bits & DRUG_BIT[dname]:
                                        focal_ps_seqs[(cidx, dname)].add(seq)
                        if c_bits:
                            comed_mask[cidx] |= c_bits
                            q_case_comed_seqs[cidx].append((c_bits, seq))

            for cidx, items in q_case_comed_seqs.items():
                if ps_drug_mask[cidx]:
                    for c_bits, seq in items:
                        q_needed_ther_keys.add((cidx, seq))
                        for cname in COMED_LIST:
                            if c_bits & COMED_BIT[cname]:
                                comed_seqs_by_case[cidx][cname].add(seq)
            del q_case_comed_seqs

            # Stream INDI: collect ALL INDI_PT terms per (cidx, PS drug_seq) to enforce strict allowlist purity!
            indi_mem = find_zip_member(zf, "INDI")
            if indi_mem:
                q_seq_solid: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_br: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_ns: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_nh: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_pd: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_pd_duc: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_non_br: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_non_ns: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_non_nh: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_non_pd: dict[tuple[int, str], bool] = defaultdict(bool)
                q_seq_terms: dict[tuple[int, str], set[str]] = defaultdict(set)
                with zf.open(indi_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_iseq = hdr.index("indi_drug_seq")
                    i_pt = hdr.index("indi_pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_iseq, i_pt):
                            continue
                        pid_s = parts[i_pid]
                        cidx = pid_to_idx.get(int(pid_s)) if pid_s.isdigit() else None
                        if cidx is None:
                            continue
                        ipt = parts[i_pt].strip().upper()
                        if not ipt:
                            continue
                        iseq = parts[i_iseq].strip()
                        if cidx in sparse_erbb3_cases:
                            sparse_erbb3_cases[cidx]["indis"].append(ipt)
                        if iseq not in q_ps_seqs.get(cidx, ()):
                            continue
                        is_so, is_br, is_ns, is_nh, is_pd = classify_indi(ipt)
                        key_cs = (cidx, iseq)
                        if is_br or is_ns or is_pd or ipt in FORBIDDEN_COTERM_GUARD:
                            q_seq_terms[key_cs].add(ipt)
                        if is_so:
                            q_seq_solid[key_cs] = True
                        if is_br:
                            q_seq_br[key_cs] = True
                        elif ipt not in METASTATIC_SITE_ALLOWLIST:
                            q_seq_non_br[key_cs] = True
                        if is_ns:
                            q_seq_ns[key_cs] = True
                        elif ipt not in METASTATIC_SITE_ALLOWLIST:
                            q_seq_non_ns[key_cs] = True
                        if is_nh:
                            q_seq_nh[key_cs] = True
                        elif not is_ns and ipt not in METASTATIC_SITE_ALLOWLIST:
                            q_seq_non_nh[key_cs] = True
                        if is_pd:
                            q_seq_pd[key_cs] = True
                            if "DUCTAL ADENOCARCINOMA OF PANCREAS" in ipt:
                                q_seq_pd_duc[key_cs] = True
                        elif ipt not in METASTATIC_SITE_ALLOWLIST:
                            q_seq_non_pd[key_cs] = True

                # Resolve strict per-(cidx, PS drug_seq) allowlist exclusion
                for key_cs in set(q_seq_solid.keys()) | set(q_seq_br.keys()) | set(q_seq_ns.keys()) | set(q_seq_pd.keys()):
                    cidx, iseq = key_cs
                    tb = q_drug_ps_seq_bits.get(key_cs, 0)
                    terms_cs = q_seq_terms.get(key_cs, ())
                    if q_seq_solid.get(key_cs):
                        has_ps_solid[cidx] = True
                        if tb:
                            drug_ps_solid_mask[cidx] |= tb
                    if q_seq_br.get(key_cs):
                        if q_seq_non_br.get(key_cs):
                            has_ps_breast_competing_rej[cidx] = True
                        else:
                            has_ps_breast[cidx] = True
                            if tb:
                                drug_ps_breast_mask[cidx] |= tb
                            for t in terms_cs:
                                retained_br_terms[t] += 1
                    if q_seq_ns.get(key_cs):
                        if q_seq_non_ns.get(key_cs):
                            has_ps_nsclc_competing_rej[cidx] = True
                        else:
                            has_ps_nsclc[cidx] = True
                            if tb:
                                drug_ps_nsclc_mask[cidx] |= tb
                            for t in terms_cs:
                                retained_ns_terms[t] += 1
                    if q_seq_nh.get(key_cs):
                        if q_seq_non_nh.get(key_cs) or q_seq_non_ns.get(key_cs):
                            has_ps_nsclc_hist_competing_rej[cidx] = True
                        else:
                            has_ps_nsclc_hist[cidx] = True
                            if tb:
                                drug_ps_nsclc_hist_mask[cidx] |= tb
                            for t in terms_cs:
                                retained_nh_terms[t] += 1
                    if q_seq_pd.get(key_cs):
                        if q_seq_non_pd.get(key_cs):
                            has_ps_pdac_competing_rej[cidx] = True
                        else:
                            has_ps_pdac[cidx] = True
                            if q_seq_pd_duc.get(key_cs):
                                has_ps_pdac_ductal[cidx] = True
                            if tb:
                                drug_ps_pdac_mask[cidx] |= tb
                            for t in terms_cs:
                                retained_pd_terms[t] += 1
            del q_ps_seqs
            del q_drug_ps_seq_bits

            # Stream REAC
            reac_mem = find_zip_member(zf, "REAC")
            if reac_mem:
                with zf.open(reac_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_pt = hdr.index("pt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_pt:
                            continue
                        pid_s = parts[i_pid]
                        cidx = pid_to_idx.get(int(pid_s)) if pid_s.isdigit() else None
                        if cidx is None:
                            continue
                        pt_u = parts[i_pt].strip().upper()
                        if cidx in sparse_erbb3_cases:
                            sparse_erbb3_cases[cidx]["pts"].append(pt_u)
                        b = PT_TO_AE_BITS.get(pt_u, 0)
                        if b:
                            ae_mask[cidx] |= b

            # Stream OUTC
            outc_mem = find_zip_member(zf, "OUTC")
            if outc_mem:
                with zf.open(outc_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_oc = hdr.index("outc_cod")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= i_oc:
                            continue
                        pid_s = parts[i_pid]
                        cidx = pid_to_idx.get(int(pid_s)) if pid_s.isdigit() else None
                        if cidx is None:
                            continue
                        oc = parts[i_oc].strip().upper()
                        if cidx in sparse_erbb3_cases:
                            sparse_erbb3_cases[cidx]["outcs"].append(oc)
                        if oc == "DE":
                            outc_mask[cidx] |= 1
                        elif oc == "HO":
                            outc_mask[cidx] |= 2
                        elif oc == "LT":
                            outc_mask[cidx] |= 4

            # Stream THER (only for focal PS drugs + comed pairs)
            ther_mem = find_zip_member(zf, "THER")
            if ther_mem and q_needed_ther_keys:
                with zf.open(ther_mem) as f:
                    hdr = f.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("dsg_drug_seq")
                    i_sdt = hdr.index("start_dt")
                    i_edt = hdr.index("end_dt")
                    for raw_line in f:
                        parts = raw_line.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq, i_sdt, i_edt):
                            continue
                        pid_s = parts[i_pid]
                        cidx = pid_to_idx.get(int(pid_s)) if pid_s.isdigit() else None
                        if cidx is None:
                            continue
                        key = (cidx, parts[i_seq].strip())
                        if key not in q_needed_ther_keys:
                            continue
                        sp = parse_faers_date(parts[i_sdt])
                        ep = parse_faers_date(parts[i_edt])
                        s_lo, s_hi = (sp[0], sp[1]) if sp else (None, None)
                        e_lo, e_hi = (ep[0], ep[1]) if ep else (None, None)
                        if s_lo is not None and e_hi is not None and e_hi < s_lo:
                            continue  # Reject inverted calendar dates
                        ther_intervals[key].append((s_lo, s_hi, e_lo, e_hi))

    # Automated zero-contamination purity guard across all qualifying PS sequences
    for cname_g, cdict in [("Breast", retained_br_terms), ("Lung_NSCLC", retained_ns_terms), ("NSCLC_Hist", retained_nh_terms), ("Pancreatic", retained_pd_terms)]:
        bad_hits = {t: cnt for t, cnt in cdict.items() if t in FORBIDDEN_COTERM_GUARD}
        assert not bad_hits, f"Indication purity violation in {cname_g}: {bad_hits}"

    # Enforce strict ZERO cross-cohort overlap at the case level between Breast, Lung/NSCLC, and Pancreatic!
    multi_tumor = (has_ps_breast.astype(np.int8) + has_ps_nsclc.astype(np.int8) + has_ps_pdac.astype(np.int8)) > 1
    n_multi_tumor_purged = int(multi_tumor.sum())
    has_ps_breast_pure = has_ps_breast & (~multi_tumor)
    has_ps_nsclc_pure = has_ps_nsclc & (~multi_tumor)
    has_ps_nsclc_hist_pure = has_ps_nsclc_hist & (~multi_tumor)
    has_ps_pdac_pure = has_ps_pdac & (~multi_tumor)
    has_ps_pdac_ductal_pure = has_ps_pdac_ductal & has_ps_pdac_pure
    assert int((has_ps_breast_pure & has_ps_nsclc_pure).sum()) == 0
    assert int((has_ps_breast_pure & has_ps_pdac_pure).sum()) == 0
    assert int((has_ps_nsclc_pure & has_ps_pdac_pure).sum()) == 0

    print(
        f"Clean malignant cohorts (0 contamination; ZERO cross-cohort overlap; {n_multi_tumor_purged:,} multi-tumor purged): "
        f"Solid_BG={int(has_ps_solid.sum()):,}, Breast_Pure={int(has_ps_breast_pure.sum()):,}, "
        f"Lung_NSCLC_Pure={int(has_ps_nsclc_pure.sum()):,} (Histology_Coded_NSCLC={int(has_ps_nsclc_hist_pure.sum()):,}), "
        f"Pancreatic_Pure={int(has_ps_pdac_pure.sum()):,} (Ductal_Coded={int(has_ps_pdac_ductal_pure.sum()):,})"
    )

    # -----------------------------------------------------------------------
    # 1. Cohort demographics & sparse ERBB3 surveillance summary
    # -----------------------------------------------------------------------
    demo_rows: list[dict[str, Any]] = []
    for d in DRUG_LIST:
        bit = DRUG_BIT[d]
        ps_m = (ps_drug_mask & bit) != 0
        any_m = (any_drug_mask & bit) != 0
        br_m = ps_m & has_ps_breast_pure & ((drug_ps_breast_mask & bit) != 0)
        ns_m = ps_m & has_ps_nsclc_pure & ((drug_ps_nsclc_mask & bit) != 0)
        nh_m = ps_m & has_ps_nsclc_hist_pure & ((drug_ps_nsclc_hist_mask & bit) != 0)
        pd_m = ps_m & has_ps_pdac_pure & ((drug_ps_pdac_mask & bit) != 0)
        so_m = ps_m & has_ps_solid & ((drug_ps_solid_mask & bit) != 0)
        mono_m = ps_m & (active_drug_count == 1)
        ages = case_age[ps_m & (case_age >= 0)]
        sex_known = case_sex[ps_m & (case_sex > 0)]
        demo_rows.append({
            "drug": d,
            "n_ps_global": int(ps_m.sum()),
            "n_any_nondn_global": int(any_m.sum()),
            "n_ps_solid_bg": int(so_m.sum()),
            "n_ps_breast_pure": int(br_m.sum()),
            "n_ps_lung_nsclc_pure": int(ns_m.sum()),
            "n_ps_nsclc_hist_coded": int(nh_m.sum()),
            "n_ps_pdac_pure": int(pd_m.sum()),
            "n_ps_monotherapy": int(mono_m.sum()),
            "pct_female_known": round(100.0 * float(np.mean(sex_known == 1)), 1) if len(sex_known) else None,
            "median_age_yr": round(float(np.median(ages)), 1) if len(ages) else None,
            "pct_fatal_de": round(100.0 * float(np.mean((outc_mask[ps_m] & 1) != 0)), 2) if ps_m.sum() else None,
            "pct_hosp_ho": round(100.0 * float(np.mean((outc_mask[ps_m] & 2) != 0)), 2) if ps_m.sum() else None,
        })
    demo_df = pd.DataFrame(demo_rows)
    demo_df.to_csv(BASE_DIR / "faers_erbb3_cohort_demographics.csv", index=False)

    # Save sparse ERBB3 case summary for transparent reporting
    sparse_summary = []
    for cidx, rec in sorted(sparse_erbb3_cases.items()):
        sparse_summary.append({
            "year": rec["year"],
            "drugs": "; ".join(sorted(set(rec["drugs"]))),
            "indications": "; ".join(sorted(set(rec["indis"]))),
            "reactions": "; ".join(sorted(set(rec["pts"]))[:10]),
            "outcomes": "; ".join(sorted(set(rec["outcs"]))),
        })
    (CACHE_DIR / "faers_erbb3_sparse_cases.json").write_text(json.dumps(sparse_summary, indent=2) + "\n", encoding="utf-8")

    # -----------------------------------------------------------------------
    # 2. Within-Stratum Disproportionality Matrix (incl. Histology-Coded NSCLC & Monotherapy sensitivities)
    # -----------------------------------------------------------------------
    strata_defs = [
        ("Global_FAERS", np.ones(n_cases, dtype=np.bool_), None, ["zenocutuzumab", "trastuzumab_dxd", "pertuzumab", "trastuzumab", "tucatinib", "lapatinib", "neratinib", "afatinib", "osimertinib"]),
        ("Solid_Tumor_BG", has_ps_solid, drug_ps_solid_mask, ["zenocutuzumab", "trastuzumab_dxd", "pertuzumab", "trastuzumab", "tucatinib", "lapatinib", "neratinib", "afatinib", "osimertinib"]),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, ["trastuzumab_dxd", "pertuzumab", "trastuzumab", "tucatinib", "lapatinib", "neratinib"]),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, ["zenocutuzumab", "trastuzumab_dxd", "afatinib", "osimertinib"]),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, ["zenocutuzumab", "trastuzumab_dxd", "afatinib", "osimertinib"]),
        ("Breast_Monotherapy_Sens", has_ps_breast_pure & (active_drug_count == 1), drug_ps_breast_mask, ["trastuzumab_dxd", "trastuzumab", "tucatinib", "lapatinib", "neratinib"]),
        ("Lung_NSCLC_Monotherapy_Sens", has_ps_nsclc_pure & (active_drug_count == 1), drug_ps_nsclc_mask, ["zenocutuzumab", "trastuzumab_dxd", "afatinib", "osimertinib"]),
    ]

    disprop_rows: list[dict[str, Any]] = []
    for sname, smask, dlink_mask, drugs_in_s in strata_defs:
        n_s = int(smask.sum())
        for d in drugs_in_s:
            bit = DRUG_BIT[d]
            if dlink_mask is not None:
                d_m = smask & ((ps_drug_mask & bit) != 0) & ((dlink_mask & bit) != 0)
            else:
                d_m = smask & ((ps_drug_mask & bit) != 0)
            n_d = int(d_m.sum())
            if n_d == 0:
                continue
            bg_m = smask & (~d_m)
            for ae in AE_LIST:
                ab = AE_BIT[ae]
                ae_m = (ae_mask & ab) != 0
                a = int((d_m & ae_m).sum())
                b = n_d - a
                c = int((bg_m & ae_m).sum())
                dd = int(bg_m.sum()) - c
                st = calc_2x2_stats(a, b, c, dd)
                disprop_rows.append({
                    "stratum": sname,
                    "stratum_n": n_s,
                    "drug": d,
                    "drug_n": n_d,
                    "ae_cluster": ae,
                    "ae_rate_pct": round(100.0 * a / n_d, 2),
                    **st,
                })

    disprop_df = pd.DataFrame(disprop_rows)
    disprop_df["bh_fdr_q"] = np.nan
    for sname, idx in disprop_df.groupby("stratum").groups.items():
        _, qv, _, _ = multipletests(disprop_df.loc[idx, "fisher_p"].values, method="fdr_bh")
        disprop_df.loc[idx, "bh_fdr_q"] = qv
    disprop_df.to_csv(BASE_DIR / "faers_erbb3_disproportionality.csv", index=False)

    # -----------------------------------------------------------------------
    # 3. Strictly Disjoint (0-Overlap) Head-to-Head Active-Comparator Contrasts
    # -----------------------------------------------------------------------
    h2h_pairs = [
        # Breast Cancer modality contrasts (strictly disjoint: cases with drug A and NOT any-role drug B vs vice versa)
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "trastuzumab"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "pertuzumab"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "tucatinib"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "pertuzumab", "trastuzumab"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "tucatinib", "lapatinib"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "neratinib", "tucatinib"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "lapatinib", "trastuzumab"),
        # Lung/NSCLC primary modality contrasts
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "trastuzumab_dxd", "osimertinib"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "trastuzumab_dxd", "afatinib"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "afatinib"),
        # Strict Histology-Coded NSCLC sensitivity contrasts (excluding NOS lung cancer)
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "trastuzumab_dxd", "osimertinib"),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "trastuzumab_dxd", "afatinib"),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "osimertinib", "afatinib"),
        # Solid Tumor BG zenocutuzumab vs trastuzumab_dxd & pertuzumab (exploratory sparse)
        ("Solid_Tumor_BG", has_ps_solid, drug_ps_solid_mask, "zenocutuzumab", "trastuzumab_dxd"),
        ("Solid_Tumor_BG", has_ps_solid, drug_ps_solid_mask, "trastuzumab_dxd", "osimertinib"),
    ]
    h2h_rows: list[dict[str, Any]] = []
    for sname, smask, dlink_mask, d1, d2 in h2h_pairs:
        b1, b2 = DRUG_BIT[d1], DRUG_BIT[d2]
        m1 = smask & ((ps_drug_mask & b1) != 0) & ((dlink_mask & b1) != 0) & ((any_drug_mask & b2) == 0)
        m2 = smask & ((ps_drug_mask & b2) != 0) & ((dlink_mask & b2) != 0) & ((any_drug_mask & b1) == 0)
        assert int((m1 & m2).sum()) == 0, "Head-to-head overlap violation!"
        n1, n2 = int(m1.sum()), int(m2.sum())
        if n1 == 0 or n2 == 0:
            continue
        for ae in AE_LIST:
            ab = AE_BIT[ae]
            ae_m = (ae_mask & ab) != 0
            a = int((m1 & ae_m).sum())
            c = int((m2 & ae_m).sum())
            st = calc_2x2_stats(a, n1 - a, c, n2 - c)
            h2h_rows.append({
                "stratum": sname,
                "drug_a": d1,
                "drug_b": d2,
                "n_a_disjoint": n1,
                "n_b_disjoint": n2,
                "ae_cluster": ae,
                "rate_a_pct": round(100.0 * a / n1, 2),
                "rate_b_pct": round(100.0 * c / n2, 2),
                **st,
            })
    h2h_df = pd.DataFrame(h2h_rows)
    h2h_df["bh_fdr_q"] = np.nan
    for (sn, da, db), idx in h2h_df.groupby(["stratum", "drug_a", "drug_b"]).groups.items():
        _, qv, _, _ = multipletests(h2h_df.loc[idx, "fisher_p"].values, method="fdr_bh")
        h2h_df.loc[idx, "bh_fdr_q"] = qv
    h2h_df.to_csv(BASE_DIR / "faers_erbb3_head_to_head.csv", index=False)

    # -----------------------------------------------------------------------
    # 4. Mechanistic Co-Reporting Audit + Strict Definite & Open-Interval THER Overlap + Negative Controls
    # -----------------------------------------------------------------------
    ddi_specs = [
        # (stratum, smask, dlink, drug, comed, ae, hypothesis_type, family)
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "QTc_Drug", "QTc_Prolongation_Torsades", "Mechanistic_PK_PD_DDI", "Primary"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "CYP3A4_Inhib", "ILD_Pneumonitis", "Mechanistic_PK_DDI", "Primary"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "CYP3A4_Inhib", "Cardiotoxicity_LVEF_HF", "Mechanistic_PK_DDI", "Primary"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "Statin_NegCtrl", "QTc_Prolongation_Torsades", "Negative_Control", "Primary"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "Levothyroxine_NegCtrl", "QTc_Prolongation_Torsades", "Negative_Control", "Primary"),
        ("Lung_NSCLC_Restricted", has_ps_nsclc_pure, drug_ps_nsclc_mask, "osimertinib", "Statin_NegCtrl", "ILD_Pneumonitis", "Negative_Control", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "tucatinib", "CYP3A4_Inhib", "Hepatotoxicity_DILI", "Mechanistic_PK_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "tucatinib", "CYP2C8_Inhib", "Hepatotoxicity_DILI", "Mechanistic_PK_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "tucatinib", "Statin_NegCtrl", "Hepatotoxicity_DILI", "Negative_Control", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "tucatinib", "Levothyroxine_NegCtrl", "Hepatotoxicity_DILI", "Negative_Control", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "lapatinib", "CYP3A4_Inhib", "Hepatotoxicity_DILI", "Mechanistic_PK_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "lapatinib", "Acid_Suppressant_PPI", "Disease_Progression_Failure", "Mechanistic_pH_Absorption_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "neratinib", "Acid_Suppressant_PPI", "Disease_Progression_Failure", "Mechanistic_pH_Absorption_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "neratinib", "Levothyroxine_NegCtrl", "Disease_Progression_Failure", "Negative_Control", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "CYP3A4_Inhib", "ILD_Pneumonitis", "Mechanistic_PK_DDI", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "Statin_NegCtrl", "ILD_Pneumonitis", "Negative_Control", "Primary"),
        ("Breast_Restricted", has_ps_breast_pure, drug_ps_breast_mask, "trastuzumab_dxd", "Levothyroxine_NegCtrl", "ILD_Pneumonitis", "Negative_Control", "Primary"),
        # Strict Histology-Coded NSCLC sensitivity check for key osimertinib co-reporting pairs
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "osimertinib", "QTc_Drug", "QTc_Prolongation_Torsades", "Mechanistic_PK_PD_DDI", "Histology_Sens"),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "osimertinib", "CYP3A4_Inhib", "ILD_Pneumonitis", "Mechanistic_PK_DDI", "Histology_Sens"),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "osimertinib", "Statin_NegCtrl", "QTc_Prolongation_Torsades", "Negative_Control", "Histology_Sens"),
        ("NSCLC_Histology_Coded_Sens", has_ps_nsclc_hist_pure, drug_ps_nsclc_hist_mask, "osimertinib", "Levothyroxine_NegCtrl", "QTc_Prolongation_Torsades", "Negative_Control", "Histology_Sens"),
    ]

    ddi_rows: list[dict[str, Any]] = []
    for sname, smask, dlink, drug, comed, ae, htype, fam in ddi_specs:
        dbit = DRUG_BIT[drug]
        cbit = COMED_BIT[comed]
        abit = AE_BIT[ae]
        base_m = smask & ((ps_drug_mask & dbit) != 0) & ((dlink & dbit) != 0)
        co_m = base_m & ((comed_mask & cbit) != 0)
        no_m = base_m & ((comed_mask & cbit) == 0)
        ae_m = (ae_mask & abit) != 0
        hit_idx = np.where(co_m & ae_m)[0]
        a = int(len(hit_idx))
        b = int(co_m.sum()) - a
        c = int((no_m & ae_m).sum())
        dd = int(no_m.sum()) - c
        st = calc_2x2_stats(a, b, c, dd)

        # Dual THER overlap audit across all `a` co-exposed AE cases:
        # (1) Strict conservative definite bounds + (2) Open-interval sensitivity
        def_counts = Counter()
        open_counts = Counter()
        for cidx in hit_idx:
            t_ivs = []
            for seq in focal_ps_seqs.get((int(cidx), drug), ()):
                t_ivs.extend(ther_intervals.get((int(cidx), seq), ()))
            c_ivs = []
            for seq in comed_seqs_by_case.get(int(cidx), {}).get(comed, ()):
                c_ivs.extend(ther_intervals.get((int(cidx), seq), ()))
            def_counts[classify_ther_definite(t_ivs, c_ivs)] += 1
            open_counts[classify_ther_open_interval(t_ivs, c_ivs)] += 1
        n_def_eval = (
            def_counts["DEFINITE_OVERLAP"] + def_counts["DEFINITE_PRIOR"]
            + def_counts["DEFINITE_POST"] + def_counts["MIXED_PRIOR_POST"]
        )
        n_open_eval = (
            open_counts["OVERLAPPING"] + open_counts["NON_OVERLAPPING_PRIOR"]
            + open_counts["NON_OVERLAPPING_POST"] + open_counts["MIXED_PRIOR_POST"]
        )
        ddi_rows.append({
            "stratum": sname,
            "hypothesis_family": fam,
            "drug": drug,
            "comed": comed,
            "ae_cluster": ae,
            "hypothesis_type": htype,
            "n_drug_in_stratum": int(base_m.sum()),
            "n_coexposed": int(co_m.sum()),
            "rate_coexposed_pct": round(100.0 * a / max(1, int(co_m.sum())), 2),
            "rate_unexposed_pct": round(100.0 * c / max(1, int(no_m.sum())), 2),
            **st,
            "ther_def_evaluable": int(n_def_eval),
            "ther_def_overlapping": int(def_counts["DEFINITE_OVERLAP"]),
            "ther_def_prior": int(def_counts["DEFINITE_PRIOR"]),
            "ther_def_post": int(def_counts["DEFINITE_POST"]),
            "ther_def_mixed": int(def_counts["MIXED_PRIOR_POST"]),
            "ther_def_unknown": int(def_counts["UNKNOWN_OR_INDETERMINATE"]),
            "ther_open_evaluable": int(n_open_eval),
            "ther_open_overlapping": int(open_counts["OVERLAPPING"]),
            "ther_open_prior": int(open_counts["NON_OVERLAPPING_PRIOR"]),
            "ther_open_post": int(open_counts["NON_OVERLAPPING_POST"]),
            "ther_open_mixed": int(open_counts["MIXED_PRIOR_POST"]),
            "ther_open_missing": int(open_counts["UNPARSABLE_OR_MISSING_DATES"]),
        })
    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["bh_fdr_q"] = np.nan
    for fam, idx in ddi_df.groupby("hypothesis_family").groups.items():
        _, q_ddi, _, _ = multipletests(ddi_df.loc[idx, "fisher_p"].values, method="fdr_bh")
        ddi_df.loc[idx, "bh_fdr_q"] = q_ddi
    ddi_df.to_csv(BASE_DIR / "faers_erbb3_ddi_summary.csv", index=False)

    # -----------------------------------------------------------------------
    # 5. Annual Temporal Reporting Trends (2020-2026Q3)
    # -----------------------------------------------------------------------
    trend_rows: list[dict[str, Any]] = []
    for yr in range(2020, 2027):
        ym = case_year == yr
        row: dict[str, Any] = {"year": yr, "quarters_covered": "Q1-Q3" if yr == 2026 else "Q1-Q4"}
        for d in ["zenocutuzumab", "trastuzumab_dxd", "pertuzumab", "trastuzumab", "tucatinib", "lapatinib", "neratinib", "afatinib", "osimertinib"]:
            bit = DRUG_BIT[d]
            row[f"{d}_ps_solid"] = int((ym & has_ps_solid & ((ps_drug_mask & bit) != 0) & ((drug_ps_solid_mask & bit) != 0)).sum())
        trend_rows.append(row)
    pd.DataFrame(trend_rows).to_csv(BASE_DIR / "faers_erbb3_temporal_trends.csv", index=False)

    # Save audit metadata
    meta = {
        "quarters": QUARTERS,
        "raw_unique_cases": raw_unique_cases,
        "purged_deleted_cases": purged_count,
        "canonical_surviving_cases": n_cases,
        "solid_tumor_bg_n": int(has_ps_solid.sum()),
        "breast_pure_n": int(has_ps_breast_pure.sum()),
        "lung_nsclc_pure_n": int(has_ps_nsclc_pure.sum()),
        "nsclc_histology_coded_n": int(has_ps_nsclc_hist_pure.sum()),
        "pdac_pure_n": int(has_ps_pdac_pure.sum()),
        "pdac_ductal_coded_n": int(has_ps_pdac_ductal_pure.sum()),
        "breast_competing_seq_rejected": int(has_ps_breast_competing_rej.sum()),
        "lung_nsclc_competing_seq_rejected": int(has_ps_nsclc_competing_rej.sum()),
        "nsclc_hist_competing_seq_rejected": int(has_ps_nsclc_hist_competing_rej.sum()),
        "pdac_competing_seq_rejected": int(has_ps_pdac_competing_rej.sum()),
        "multi_tumor_cases_purged": n_multi_tumor_purged,
        "zero_cross_cohort_overlap_verified": True,
        "zero_forbidden_coterm_contamination_verified": True,
    }
    (CACHE_DIR / "faers_erbb3_audit_meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    print("\n=== Cohort Demographics (Canonical Deduplicated Cases) ===")
    print(demo_df.to_string(index=False))
    print("\n=== Key Breast_Restricted Within-Cohort Disproportionality ===")
    bsub = disprop_df[(disprop_df["stratum"] == "Breast_Restricted") & (disprop_df["ae_cluster"].isin(["ILD_Pneumonitis", "Cardiotoxicity_LVEF_HF", "Hepatotoxicity_DILI", "Diarrhea_GI", "Cytopenia_Neutropenia", "Infusion_Related_Reaction"]))]
    print(bsub[["drug", "ae_cluster", "a", "ae_rate_pct", "ror", "ci95_lo", "ci95_hi", "bh_fdr_q"]].to_string(index=False))
    print("\n=== Key Lung_NSCLC_Restricted & Histology-Coded NSCLC Disproportionality ===")
    nsub = disprop_df[(disprop_df["stratum"].isin(["Lung_NSCLC_Restricted", "NSCLC_Histology_Coded_Sens"])) & (disprop_df["ae_cluster"].isin(["ILD_Pneumonitis", "Cardiotoxicity_LVEF_HF", "Diarrhea_GI", "QTc_Prolongation_Torsades", "Skin_Mucosal_Paronychia"]))]
    print(nsub[["stratum", "drug", "ae_cluster", "a", "ae_rate_pct", "ror", "ci95_lo", "ci95_hi", "bh_fdr_q"]].to_string(index=False))
    print("\n=== Co-Reporting Audit + Definite vs Open-Interval THER Overlap ===")
    print(ddi_df[["stratum", "drug", "comed", "ae_cluster", "a", "ror", "ci95_lo", "ci95_hi", "bh_fdr_q", "ther_def_overlapping", "ther_def_post", "ther_def_unknown", "ther_open_overlapping", "ther_open_evaluable"]].to_string(index=False))


if __name__ == "__main__":
    main()
