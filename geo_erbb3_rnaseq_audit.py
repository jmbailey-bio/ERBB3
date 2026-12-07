#!/usr/bin/env python3
"""Pillar 2: Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas & Verbatim CellGemma Calibration for ERBB3 (HER3).

Uniformly reanalyzes 7 independent primary human bulk RNA-seq studies (11 primary contrasts plus
within-batch paired vs Welch sensitivity audits) spanning HER2/EGFR TKIs, PI3Kalpha inhibition,
genetic ERBB3 silencing, patritumab deruxtecan (HER3-DXd) ADC treatment in PDXs, and clinical
paired HER2+ breast biopsies:
  1. GSE304195 (PMID: 41490884, 2026; deposited linear DESeq2 normalized counts): HER2+ SK-BR-3
     breast cancer treated with lapatinib vs DMSO (n=3 vs 3; single log2(x+1), never double-logged).
  2. GSE155341 (PMID: 34911733, Cancer Discov 2022; depositor gene counts containing fractional
     values -> 100% deposited-feature CPM): 4 independent HER2+ breast models (BT-474, EFM-192A,
     HCC1419, SK-BR-3) lapatinib drug-tolerant persisters (DTP) vs parental (P); biological-model-
     collapsed paired (n=4, df=3) primary + 8v8 Welch sensitivity.
  3. GSE323366 (PMID: 41932441, 2026; depositor read-depth-normalized integer featureCounts ->
     100% deposited-feature CPM): EGFR-mutant NSCLC (PC-9, H1650) treated 36h with osimertinib
     vs time-zero (0h) DMSO AND erlotinib vs 0h DMSO (replicate-matched paired n=4 primary; note
     36h treatment vs 0h baseline cannot separate time-in-culture from drug effects).
  4. GSE207514 (PMID: 37044095, 2023; NCBI raw integer Entrez counts -> 100% deposited-feature CPM
     BEFORE Entrez->HGNC mapping): ER+/PIK3CA-mutant T47D breast cancer treated with PI3Kalpha
     inhibitor alpelisib (BYL719) vs vehicle in WT control (n=3 vs 3) and NF1-KO bypass (n=3 vs 3).
  5. GSE189461 (PMID: 35249128, 2022; NCBI raw integer Entrez counts -> 100% deposited-feature CPM
     BEFORE Entrez->HGNC mapping): MET-amplified KATO-II gastric cancer with two independent
     shERBB3 hairpins (x322, x323) vs pLKO paired across 3 biological harvest dates (paired + Welch).
  6. GSE307574 (PMID: 41272064, 2025; raw counts across 61,587 features -> 100% deposited-feature CPM
     BEFORE gene filtering): 10 independent human breast cancer PDX models paired across Untreated
     (CNTL), 24h HER3-DXd (patritumab deruxtecan 3 mg/kg), and 7d HER3-DXd (paired n=10 each).
  7. GSE161743 (PMID: 33980863, 2021; TBCRC 036 / LCCC1214 pre-upper-quartile Salmon fractional
     transcript abundance estimates -> 100% deposited-feature CPM): 13 paired HER2+ breast cancer
     patient biopsies post- vs pre-anti-HER2 therapy (pooled without response stratification).

Separates genome-wide BH-FDR (fdr_q_global) from curated 42-gene pathway BH-FDR (fdr_q_panel).
Empirically calibrates ALL 5 verbatim archived CellGemma runs in cellgemma_erbb3_predictions.json
(zenocutuzumab, patritumab_deruxtecan, seribantumab, erbb3_crispr_ko, lapatinib) with full
token-hygiene auditing and two-sided Fisher + BH-FDR sign concordance.

100% portable: uses Path(__file__).resolve().parent and .cache/geo/.
"""

from __future__ import annotations

import gzip
import json
import math
import re
import ssl
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
CG_PATH = BASE_DIR / "cellgemma_erbb3_predictions.json"

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

GEO_FILES = {
    "Homo_sapiens.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
    "GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE304nnn/GSE304195/suppl/GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz",
    "GSE155341_BREAST_DTP_RAW_COUNTS.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155341/suppl/GSE155341_BREAST_DTP_RAW_COUNTS.txt.gz",
    "GSE323366_gene_id_featureCounts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE323nnn/GSE323366/suppl/GSE323366_gene_id_featureCounts.csv.gz",
    "GSE207514_raw_counts_GRCh38.p13_NCBI.tsv.gz": "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE207514&format=file&file=GSE207514_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "GSE189461_raw_counts_GRCh38.p13_NCBI.tsv.gz": "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE189461&format=file&file=GSE189461_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "GSE307574_Raw_counts_Odena_et_al_PDX_cohort.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE307nnn/GSE307574/suppl/GSE307574_Raw_counts_Odena_et_al_PDX_cohort.xlsx",
    "GSE161743_201118-LCCC1214-genes.xlsx": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161743/suppl/GSE161743_201118-LCCC1214-genes.xlsx",
}

CURATED_PANEL = [
    "ERBB3", "ERBB2", "EGFR", "ERBB4", "NRG1", "NRG2",
    "PIK3CA", "PIK3R1", "AKT1", "AKT2", "MTOR", "FOXO3", "FOXO1",
    "DUSP6", "SPRY2", "SPRY4", "ETV4", "ETV5", "FOS", "EGR1",
    "MYC", "CCND1", "MKI67", "CDKN1A", "CDKN1B", "BBC3", "MDM2", "GDF15",
    "BCL2L1", "MCL1", "ESR1", "FOXA1", "GATA3", "TFF1", "XBP1",
    "EPCAM", "CDH1", "KRT18", "MET", "AXL", "CRBN", "VHL",
]

RIBO_OXPHOS_RE = re.compile(
    r"^(RPS|RPL|MRPS|MRPL|EEF1|EEF2|EIF1|TMSB|FAU|UBA52|MT-|COX[4-8]|COX17|ATP5|NDUF|UQCR)"
)
VALID_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9\-]*$")


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_geo_file(fname: str) -> Path:
    dest = CACHE_DIR / fname
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(GEO_FILES[fname], headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        dest.write_bytes(resp.read())
    return dest


def load_entrez_to_hgnc() -> dict[str, str]:
    """Load NCBI Homo_sapiens.gene_info.gz prioritizing protein-coding symbols."""
    gi_path = ensure_geo_file("Homo_sapiens.gene_info.gz")
    entrez_map: dict[str, str] = {}
    with gzip.open(gi_path, "rt", encoding="utf-8", errors="replace") as fh:
        next(fh, None)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10 or parts[0] != "9606":
                continue
            gid = parts[1].strip()
            sym = parts[2].strip()
            if gid and sym and sym != "-":
                entrez_map[gid] = sym
    return entrez_map


def raw_counts_to_log2_cpm(
    raw_df: pd.DataFrame,
    id_map: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Compute log2(CPM + 1) using sum of all deposited feature values per sample BEFORE gene-ID filtering/collapse."""
    num = raw_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib_sizes = num.sum(axis=0).replace(0.0, np.nan)
    cpm = num.div(lib_sizes, axis=1) * 1e6
    if id_map is not None:
        mapped_idx = pd.Index([id_map.get(str(x).strip(), "") for x in cpm.index])
        keep = mapped_idx != ""
        cpm = cpm.loc[keep].copy()
        cpm.index = mapped_idx[keep]
    else:
        cpm.index = cpm.index.astype(str).str.strip()
        cpm = cpm.loc[cpm.index != ""].copy()
    # Collapse any duplicate HGNC symbols by summing CPM prior to log2 transform
    cpm = cpm.groupby(level=0).sum()
    return np.log2(cpm + 1.0)


def linear_norm_to_log2(norm_df: pd.DataFrame) -> pd.DataFrame:
    """Single log2(x + 1) transform for deposited linear-scale DESeq2 normalized counts (never double-log)."""
    num = norm_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    assert float(num.values.max()) > 1000.0, "Expected linear-scale counts, not pre-logged values!"
    num.index = num.index.astype(str).str.strip()
    num = num.groupby(level=0).sum()
    return np.log2(num + 1.0)


def run_de(
    log2_df: pd.DataFrame,
    treat_cols: list[str],
    ctrl_cols: list[str],
    paired: bool = False,
) -> pd.DataFrame:
    """Compute genome-wide log2FC, t-test p-value (paired or Welch), and global BH-FDR q."""
    sub_t = log2_df[treat_cols].values.astype(float)
    sub_c = log2_df[ctrl_cols].values.astype(float)
    mean_t = np.mean(sub_t, axis=1)
    mean_c = np.mean(sub_c, axis=1)
    lfc = mean_t - mean_c
    # Filter minimally expressed features (max group mean >= 1.0 log2(CPM+1))
    expressed = np.maximum(mean_t, mean_c) >= 1.0
    pvals = np.full(len(log2_df), np.nan, dtype=float)
    if paired:
        assert len(treat_cols) == len(ctrl_cols), "Paired test requires equal lengths"
        diffs = sub_t - sub_c
        sd = np.std(diffs, axis=1, ddof=1)
        valid = expressed & (sd > 1e-12)
        if np.any(valid):
            _, pv = stats.ttest_rel(sub_t[valid], sub_c[valid], axis=1)
            pvals[valid] = pv
    else:
        sd_t = np.std(sub_t, axis=1, ddof=1)
        sd_c = np.std(sub_c, axis=1, ddof=1)
        valid = expressed & ((sd_t + sd_c) > 1e-12)
        if np.any(valid):
            _, pv = stats.ttest_ind(sub_t[valid], sub_c[valid], axis=1, equal_var=False)
            pvals[valid] = pv

    qvals = np.full(len(log2_df), np.nan, dtype=float)
    ok = np.isfinite(pvals)
    if np.any(ok):
        _, q, _, _ = multipletests(pvals[ok], method="fdr_bh")
        qvals[ok] = q

    out = pd.DataFrame({
        "gene": log2_df.index,
        "mean_treat_log2": mean_t,
        "mean_ctrl_log2": mean_c,
        "log2fc": lfc,
        "p_value": pvals,
        "fdr_q_global": qvals,
        "expressed": expressed,
    }).set_index("gene")
    return out


def parse_cellgemma_tokens(raw_output: str, source_genes: set[str]) -> dict[str, Any]:
    tokens = [t.strip() for t in raw_output.split() if t.strip()]
    parsed: list[tuple[int, str]] = []
    malformed = 0
    for tok in tokens:
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            malformed += 1
            continue
        sgn = 1 if tok[0] == "+" else -1
        gene = tok[1:].upper()
        if not VALID_GENE_RE.match(gene):
            malformed += 1
            continue
        parsed.append((sgn, gene))

    gene_signs: dict[str, list[int]] = {}
    for sgn, g in parsed:
        gene_signs.setdefault(g, []).append(sgn)

    conflicts = sorted(g for g, sgns in gene_signs.items() if len(set(sgns)) > 1)
    duplicates = sum(len(sgns) - 1 for sgns in gene_signs.values() if len(sgns) > 1)
    # First-occurrence non-conflicted unique map
    clean_map: dict[str, int] = {}
    for sgn, g in parsed:
        if g not in clean_map and g not in conflicts:
            clean_map[g] = sgn

    top50_up = [g for sgn, g in parsed if sgn == 1][:50]
    top50_ribo = sum(1 for g in top50_up if RIBO_OXPHOS_RE.match(g))
    all_up = [g for g, s in clean_map.items() if s == 1]
    all_dn = [g for g, s in clean_map.items() if s == -1]
    all_ribo_up = sum(1 for g in all_up if RIBO_OXPHOS_RE.match(g))
    prompt_echo_all = sum(1 for g in clean_map if g in source_genes)
    prompt_echo_dn = sum(1 for g in all_dn if g in source_genes)

    # Filtered map stripping prompt-echoed genes AND ribo/OXPHOS artifacts
    stripped_map = {
        g: s for g, s in clean_map.items()
        if g not in source_genes and not RIBO_OXPHOS_RE.match(g)
    }

    return {
        "total_tokens": len(tokens),
        "valid_tokens": len(parsed),
        "malformed_tokens": malformed,
        "unique_genes": len(gene_signs),
        "duplicate_tokens": duplicates,
        "sign_conflict_count": len(conflicts),
        "sign_conflicts": ";".join(conflicts),
        "n_up_unique": len(all_up),
        "n_down_unique": len(all_dn),
        "erbb3_pred_sign": clean_map.get("ERBB3", 0),
        "top50_up_ribo_oxphos_count": top50_ribo,
        "top50_up_ribo_oxphos_pct": round(100.0 * top50_ribo / max(1, len(top50_up)), 1),
        "all_up_ribo_oxphos_pct": round(100.0 * all_ribo_up / max(1, len(all_up)), 1),
        "prompt_echo_count": prompt_echo_all,
        "prompt_echo_pct_of_source": round(100.0 * prompt_echo_all / max(1, len(source_genes)), 1),
        "prompt_echo_down_count": prompt_echo_dn,
        "clean_map": clean_map,
        "stripped_map": stripped_map,
    }


def main() -> None:
    entrez_map = load_entrez_to_hgnc()
    for fn in GEO_FILES:
        ensure_geo_file(fn)

    contrasts: list[dict[str, Any]] = []
    de_tables: dict[str, pd.DataFrame] = {}

    # 1. GSE304195 (PMID 41490884, 2026): SK-BR-3 Lapatinib vs DMSO (DESeq2 linear norm counts)
    df304 = pd.read_csv(CACHE_DIR / "GSE304195_SKBR3_DESeq2_normalized_counts.txt.gz", sep="\t", index_col=0)
    l2_304 = linear_norm_to_log2(df304)
    de_304 = run_de(l2_304, ["DL1", "DL2", "DL3"], ["D1", "D2", "D3"], paired=False)
    de_tables["GSE304195_SKBR3_Lapatinib"] = de_304
    contrasts.append({
        "contrast_id": "GSE304195_SKBR3_Lapatinib",
        "gse_id": "GSE304195",
        "pmid": "41490884",
        "year": 2026,
        "model_system": "SK-BR-3 (HER2+ Breast)",
        "perturbation": "Lapatinib vs DMSO",
        "drug_class": "HER2/EGFR TKI",
        "input_scale": "Deposited linear DESeq2 normalized counts (single log2)",
        "test_type": "Welch t-test (n=3 vs 3)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": True,
    })

    # 2. GSE155341 (PMID 34911733, 2022): 4 HER2+ breast lines Lapatinib DTP vs Parental (depositor counts)
    df155 = pd.read_csv(CACHE_DIR / "GSE155341_BREAST_DTP_RAW_COUNTS.txt.gz", sep="\t", index_col=0)
    l2_155 = raw_counts_to_log2_cpm(df155)
    # Collapse technical/biological replicate pairs within each of the 4 independent cell lines
    lines155 = ["BT474", "EFM192A", "HCC1419", "SKBR3"]
    l2_155_mod = pd.DataFrame(index=l2_155.index)
    for ln in lines155:
        l2_155_mod[f"{ln}_DTP"] = l2_155[[f"{ln}_DTP1", f"{ln}_DTP2"]].mean(axis=1)
        l2_155_mod[f"{ln}_P"] = l2_155[[f"{ln}_P1", f"{ln}_P2"]].mean(axis=1)
    de_155_paired = run_de(l2_155_mod, [f"{ln}_DTP" for ln in lines155], [f"{ln}_P" for ln in lines155], paired=True)
    de_tables["GSE155341_HER2Breast_LapDTP_Paired4"] = de_155_paired
    contrasts.append({
        "contrast_id": "GSE155341_HER2Breast_LapDTP_Paired4",
        "gse_id": "GSE155341",
        "pmid": "34911733",
        "year": 2022,
        "model_system": "4 HER2+ Breast Lines (BT474/EFM192A/HCC1419/SKBR3)",
        "perturbation": "Lapatinib DTP vs Parental (model-collapsed paired)",
        "drug_class": "HER2/EGFR TKI (Persister)",
        "input_scale": "Depositor gene counts (contains fractional values) -> full-feature CPM",
        "test_type": "Paired t-test (n=4 models, df=3)",
        "n_treat": 4,
        "n_ctrl": 4,
        "is_primary": True,
    })
    de_155_welch = run_de(
        l2_155,
        [f"{ln}_DTP{r}" for ln in lines155 for r in (1, 2)],
        [f"{ln}_P{r}" for ln in lines155 for r in (1, 2)],
        paired=False,
    )
    de_tables["GSE155341_HER2Breast_LapDTP_Welch8v8_Sens"] = de_155_welch
    contrasts.append({
        "contrast_id": "GSE155341_HER2Breast_LapDTP_Welch8v8_Sens",
        "gse_id": "GSE155341",
        "pmid": "34911733",
        "year": 2022,
        "model_system": "4 HER2+ Breast Lines (8 DTP vs 8 Parental)",
        "perturbation": "Lapatinib DTP vs Parental (replicate Welch sensitivity)",
        "drug_class": "HER2/EGFR TKI (Persister)",
        "input_scale": "Depositor gene counts (contains fractional values) -> full-feature CPM",
        "test_type": "Welch t-test sensitivity (n=8 vs 8)",
        "n_treat": 8,
        "n_ctrl": 8,
        "is_primary": False,
    })

    # 3. GSE323366 (PMID 41932441, 2026): EGFR-mutant NSCLC (PC-9 & H1650) Osimertinib & Erlotinib 36h vs 0h DMSO
    df323 = pd.read_csv(CACHE_DIR / "GSE323366_gene_id_featureCounts.csv.gz").set_index("gene").drop(columns=["length"])
    l2_323 = raw_counts_to_log2_cpm(df323)
    de_323_osi = run_de(l2_323, ["S5", "S15", "S6", "S16"], ["S1", "S11", "S2", "S12"], paired=True)
    de_tables["GSE323366_NSCLC_Osimertinib_36h"] = de_323_osi
    contrasts.append({
        "contrast_id": "GSE323366_NSCLC_Osimertinib_36h",
        "gse_id": "GSE323366",
        "pmid": "41932441",
        "year": 2026,
        "model_system": "PC-9 + H1650 (EGFR-mutant NSCLC)",
        "perturbation": "Osimertinib 36h vs time-zero (0h) DMSO",
        "drug_class": "EGFR TKI (3rd-gen)",
        "input_scale": "Depositor read-depth-normalized featureCounts -> full-feature CPM",
        "test_type": "Paired model-batch t-test (n=4 pairs)",
        "n_treat": 4,
        "n_ctrl": 4,
        "is_primary": True,
    })
    de_323_erl = run_de(l2_323, ["S3", "S13", "S4", "S14"], ["S1", "S11", "S2", "S12"], paired=True)
    de_tables["GSE323366_NSCLC_Erlotinib_36h"] = de_323_erl
    contrasts.append({
        "contrast_id": "GSE323366_NSCLC_Erlotinib_36h",
        "gse_id": "GSE323366",
        "pmid": "41932441",
        "year": 2026,
        "model_system": "PC-9 + H1650 (EGFR-mutant NSCLC)",
        "perturbation": "Erlotinib 36h vs time-zero (0h) DMSO",
        "drug_class": "EGFR TKI (1st-gen)",
        "input_scale": "Depositor read-depth-normalized featureCounts -> full-feature CPM",
        "test_type": "Paired model-batch t-test (n=4 pairs)",
        "n_treat": 4,
        "n_ctrl": 4,
        "is_primary": True,
    })

    # 4. GSE207514 (PMID 37044095, 2023): T47D ER+/PIK3CA-mut Alpelisib (BYL719) vs Vehicle (WT & NF1-KO)
    df207 = pd.read_csv(CACHE_DIR / "GSE207514_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
    l2_207 = raw_counts_to_log2_cpm(df207, id_map=entrez_map)
    de_207_wt = run_de(l2_207, ["GSM6293892", "GSM6293893", "GSM6293894"], ["GSM6293889", "GSM6293890", "GSM6293891"], paired=False)
    de_tables["GSE207514_T47D_WT_Alpelisib"] = de_207_wt
    contrasts.append({
        "contrast_id": "GSE207514_T47D_WT_Alpelisib",
        "gse_id": "GSE207514",
        "pmid": "37044095",
        "year": 2023,
        "model_system": "T47D WT (ER+/PIK3CA-H1047R Breast)",
        "perturbation": "Alpelisib (BYL719) vs Vehicle",
        "drug_class": "PI3Kalpha Inhibitor",
        "input_scale": "NCBI raw counts -> 100% full-library CPM pre-HGNC",
        "test_type": "Welch t-test (n=3 vs 3)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": True,
    })
    de_207_nf1 = run_de(l2_207, ["GSM6293898", "GSM6293899", "GSM6293900"], ["GSM6293895", "GSM6293896", "GSM6293897"], paired=False)
    de_tables["GSE207514_T47D_NF1KO_Alpelisib"] = de_207_nf1
    contrasts.append({
        "contrast_id": "GSE207514_T47D_NF1KO_Alpelisib",
        "gse_id": "GSE207514",
        "pmid": "37044095",
        "year": 2023,
        "model_system": "T47D NF1-KO (PI3Ki-Resistant Breast)",
        "perturbation": "Alpelisib (BYL719) vs Vehicle (NF1-KO)",
        "drug_class": "PI3Kalpha Inhibitor (Bypass Control)",
        "input_scale": "NCBI raw counts -> 100% full-library CPM pre-HGNC",
        "test_type": "Welch t-test (n=3 vs 3)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": True,
    })

    # 5. GSE189461 (PMID 35249128, 2022): KATO-II shERBB3 (x322 & x323) vs pLKO paired across 3 harvest dates
    df189 = pd.read_csv(CACHE_DIR / "GSE189461_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
    l2_189 = raw_counts_to_log2_cpm(df189, id_map=entrez_map)
    de_189_322 = run_de(l2_189, ["GSM5702284", "GSM5702285", "GSM5702286"], ["GSM5702281", "GSM5702282", "GSM5702283"], paired=True)
    de_tables["GSE189461_KATOII_shERBB3_x322"] = de_189_322
    contrasts.append({
        "contrast_id": "GSE189461_KATOII_shERBB3_x322",
        "gse_id": "GSE189461",
        "pmid": "35249128",
        "year": 2022,
        "model_system": "KATO-II (MET-amp Gastric)",
        "perturbation": "shERBB3 (x322) vs pLKO (date-paired)",
        "drug_class": "Genetic ERBB3 Depletion",
        "input_scale": "NCBI raw counts -> 100% full-library CPM pre-HGNC",
        "test_type": "Paired harvest-date t-test (n=3 pairs)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": True,
    })
    de_189_322_w = run_de(l2_189, ["GSM5702284", "GSM5702285", "GSM5702286"], ["GSM5702281", "GSM5702282", "GSM5702283"], paired=False)
    de_tables["GSE189461_KATOII_shERBB3_x322_Welch_Sens"] = de_189_322_w
    contrasts.append({
        "contrast_id": "GSE189461_KATOII_shERBB3_x322_Welch_Sens",
        "gse_id": "GSE189461",
        "pmid": "35249128",
        "year": 2022,
        "model_system": "KATO-II (MET-amp Gastric)",
        "perturbation": "shERBB3 (x322) vs pLKO (Welch sensitivity)",
        "drug_class": "Genetic ERBB3 Depletion",
        "input_scale": "NCBI raw counts -> 100% full-library CPM pre-HGNC",
        "test_type": "Welch t-test sensitivity (n=3 vs 3)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": False,
    })
    de_189_323 = run_de(l2_189, ["GSM5702287", "GSM5702288", "GSM5702289"], ["GSM5702281", "GSM5702282", "GSM5702283"], paired=True)
    de_tables["GSE189461_KATOII_shERBB3_x323"] = de_189_323
    contrasts.append({
        "contrast_id": "GSE189461_KATOII_shERBB3_x323",
        "gse_id": "GSE189461",
        "pmid": "35249128",
        "year": 2022,
        "model_system": "KATO-II (MET-amp Gastric)",
        "perturbation": "shERBB3 (x323) vs pLKO (date-paired)",
        "drug_class": "Genetic ERBB3 Depletion",
        "input_scale": "NCBI raw counts -> 100% full-library CPM pre-HGNC",
        "test_type": "Paired harvest-date t-test (n=3 pairs)",
        "n_treat": 3,
        "n_ctrl": 3,
        "is_primary": True,
    })

    # 6. GSE307574 (PMID 41272064, Nov 2025): 10 Paired Breast Cancer PDXs treated with Patritumab Deruxtecan (HER3-DXd)
    df307 = pd.read_excel(CACHE_DIR / "GSE307574_Raw_counts_Odena_et_al_PDX_cohort.xlsx", header=1)
    samp_cols307 = list(df307.columns[3:])
    raw307 = df307.set_index("Gene Name")[samp_cols307]
    l2_307 = raw_counts_to_log2_cpm(raw307)
    # Exact verified 10-PDX timepoint mapping from GSE307574 GSM metadata
    pdx_24h_cols = {
        "PDX044": "PDX044_1269_21_U3_3_22R",
        "PDX060": "PDX060_1347_22_U3_3_21R",
        "PDX098": "PDX098_1260_21_U3_3_22L",
        "PDX127": "PDX127_1156_21_U3_3_31L",
        "PDX179": "PDX179_1401_23_U3_3_21L",
        "PDX288": "PDX288_1361_22_U3_3_21L",
        "PDX313": "PDX313_1149_21_U3_3_31L",
        "PDX341": "PDX341_1476_24_U3_3_11L",
        "PDX457": "PDX457_1223_21_U3_3_32L",
        "PDX474.7": "PDX474.7_1251_21_U3_3_22L",
    }
    pdx_7d_cols = {
        "PDX044": "PDX044_1060_20_U3_3_32R",
        "PDX060": "PDX060_1059_22_U3_3_21L",
        "PDX098": "PDX098_1061_20_U3_3_31L",
        "PDX127": "PDX127_1085_20_U3_3_21L",
        "PDX179": "PDX179_1323_22_U3_3_21L",
        "PDX288": "PDX288_1069_20_U3_3_22L",
        "PDX313": "PDX313_1068_20_U3_3_21L",
        "PDX341": "PDX341_1481_24_U3_3_11L",
        "PDX457": "PDX457_1092_20_U3_3_22R",
        "PDX474.7": "PDX474.7_1252_21_U3_3_22R",
    }
    pdx_names = sorted(pdx_24h_cols.keys())
    l2_307_pdx = pd.DataFrame(index=l2_307.index)
    for p in pdx_names:
        c_cols = [c for c in samp_cols307 if str(c).startswith(p + "_") and ("_CNTL" in str(c) or "_CNT_" in str(c))]
        assert len(c_cols) >= 1, f"Missing CNTL for {p}"
        l2_307_pdx[f"{p}_CNTL"] = l2_307[c_cols].mean(axis=1)
        l2_307_pdx[f"{p}_24h"] = l2_307[pdx_24h_cols[p]]
        l2_307_pdx[f"{p}_7d"] = l2_307[pdx_7d_cols[p]]

    de_307_24h = run_de(l2_307_pdx, [f"{p}_24h" for p in pdx_names], [f"{p}_CNTL" for p in pdx_names], paired=True)
    de_tables["GSE307574_BreastPDX_HER3DXd_24h"] = de_307_24h
    contrasts.append({
        "contrast_id": "GSE307574_BreastPDX_HER3DXd_24h",
        "gse_id": "GSE307574",
        "pmid": "41272064",
        "year": 2025,
        "model_system": "10 Paired Human Breast Cancer PDXs",
        "perturbation": "Patritumab Deruxtecan (HER3-DXd 3 mg/kg) 24h vs Untreated",
        "drug_class": "HER3-Directed ADC (TOP1i)",
        "input_scale": "Raw counts -> 100% full-library CPM",
        "test_type": "Paired PDX-model t-test (n=10 models)",
        "n_treat": 10,
        "n_ctrl": 10,
        "is_primary": True,
    })

    de_307_7d = run_de(l2_307_pdx, [f"{p}_7d" for p in pdx_names], [f"{p}_CNTL" for p in pdx_names], paired=True)
    de_tables["GSE307574_BreastPDX_HER3DXd_7d"] = de_307_7d
    contrasts.append({
        "contrast_id": "GSE307574_BreastPDX_HER3DXd_7d",
        "gse_id": "GSE307574",
        "pmid": "41272064",
        "year": 2025,
        "model_system": "10 Paired Human Breast Cancer PDXs",
        "perturbation": "Patritumab Deruxtecan (HER3-DXd 3 mg/kg) 7d vs Untreated",
        "drug_class": "HER3-Directed ADC (TOP1i)",
        "input_scale": "Raw counts -> 100% full-library CPM",
        "test_type": "Paired PDX-model t-test (n=10 models)",
        "n_treat": 10,
        "n_ctrl": 10,
        "is_primary": True,
    })

    # 7. GSE161743 (PMID 33980863, 2021): Clinical TBCRC 036 / LCCC1214 13 paired HER2+ breast biopsies
    df161 = pd.read_excel(CACHE_DIR / "GSE161743_201118-LCCC1214-genes.xlsx", sheet_name="Genes").set_index("Gene")
    l2_161 = raw_counts_to_log2_cpm(df161)
    pts161 = sorted(set(c.split("-")[0] for c in df161.columns if f"{c.split('-')[0]}-O" in df161.columns and f"{c.split('-')[0]}-R" in df161.columns))
    de_161 = run_de(l2_161, [f"{p}-O" for p in pts161], [f"{p}-R" for p in pts161], paired=True)
    de_tables["GSE161743_ClinicalHER2_PostVsPre"] = de_161
    contrasts.append({
        "contrast_id": "GSE161743_ClinicalHER2_PostVsPre",
        "gse_id": "GSE161743",
        "pmid": "33980863",
        "year": 2021,
        "model_system": "TBCRC 036 / LCCC1214 Paired Patient Biopsies (HER2+ Breast)",
        "perturbation": "Post-HER2 Blockade (O) vs Pre-Treatment (R) (pooled pairs)",
        "drug_class": "Clinical Anti-HER2 Therapy (mAb/TKI)",
        "input_scale": "Salmon pre-UQ fractional transcript abundance estimates -> full-feature CPM",
        "test_type": "Paired patient t-test (n=13 patients)",
        "n_treat": 13,
        "n_ctrl": 13,
        "is_primary": True,
    })

    # Export cohort metadata + curated 42-gene RNA-seq summary
    meta_rows: list[dict[str, Any]] = []
    panel_rows: list[dict[str, Any]] = []
    for c in contrasts:
        cid = c["contrast_id"]
        de = de_tables[cid]
        n_expr = int(de["expressed"].sum())
        n_fdr05 = int((de["fdr_q_global"] < 0.05).sum())
        n_fdr05_fc1 = int(((de["fdr_q_global"] < 0.05) & (de["log2fc"].abs() >= 1.0)).sum())
        e3_row = de.loc["ERBB3"] if "ERBB3" in de.index else None
        d6_row = de.loc["DUSP6"] if "DUSP6" in de.index else None
        p21_row = de.loc["CDKN1A"] if "CDKN1A" in de.index else None
        epc_row = de.loc["EPCAM"] if "EPCAM" in de.index else None
        # Panel BH-FDR separately across the 42 curated genes
        sub_p = []
        sub_idx = []
        for g in CURATED_PANEL:
            if g in de.index:
                r = de.loc[g]
                sub_p.append(float(r["p_value"]) if pd.notna(r["p_value"]) else np.nan)
                sub_idx.append(g)
        q_panel_map: dict[str, float] = {}
        valid_mask = [i for i, v in enumerate(sub_p) if np.isfinite(v)]
        if valid_mask:
            _, qp, _, _ = multipletests([sub_p[i] for i in valid_mask], method="fdr_bh")
            for k, i in enumerate(valid_mask):
                q_panel_map[sub_idx[i]] = float(qp[k])

        meta_rows.append({
            **c,
            "n_expressed_genes": n_expr,
            "n_degs_fdr05_global": n_fdr05,
            "n_degs_fdr05_absfc1": n_fdr05_fc1,
            "erbb3_log2fc": clean_zero(e3_row["log2fc"], 4) if e3_row is not None else None,
            "erbb3_p_value": float(e3_row["p_value"]) if e3_row is not None and pd.notna(e3_row["p_value"]) else None,
            "erbb3_fdr_q_panel": q_panel_map.get("ERBB3"),
            "erbb3_fdr_q_global": float(e3_row["fdr_q_global"]) if e3_row is not None and pd.notna(e3_row["fdr_q_global"]) else None,
            "dusp6_log2fc": clean_zero(d6_row["log2fc"], 4) if d6_row is not None else None,
            "cdkn1a_log2fc": clean_zero(p21_row["log2fc"], 4) if p21_row is not None else None,
            "cdkn1a_p_value": float(p21_row["p_value"]) if p21_row is not None and pd.notna(p21_row["p_value"]) else None,
            "cdkn1a_fdr_q_panel": q_panel_map.get("CDKN1A"),
            "cdkn1a_fdr_q_global": float(p21_row["fdr_q_global"]) if p21_row is not None and pd.notna(p21_row["fdr_q_global"]) else None,
            "epcam_log2fc": clean_zero(epc_row["log2fc"], 4) if epc_row is not None else None,
        })

        for g in CURATED_PANEL:
            if g not in de.index:
                continue
            r = de.loc[g]
            panel_rows.append({
                "contrast_id": cid,
                "gse_id": c["gse_id"],
                "drug_class": c["drug_class"],
                "is_primary": c["is_primary"],
                "gene": g,
                "mean_treat_log2": clean_zero(r["mean_treat_log2"], 4),
                "mean_ctrl_log2": clean_zero(r["mean_ctrl_log2"], 4),
                "log2fc": clean_zero(r["log2fc"], 4),
                "p_value": float(r["p_value"]) if pd.notna(r["p_value"]) else None,
                "fdr_q_panel": q_panel_map.get(g),
                "fdr_q_global": float(r["fdr_q_global"]) if pd.notna(r["fdr_q_global"]) else None,
            })

    meta_df = pd.DataFrame(meta_rows)
    meta_df.to_csv(BASE_DIR / "geo_erbb3_cohort_metadata.csv", index=False)
    panel_df = pd.DataFrame(panel_rows)
    panel_df.to_csv(BASE_DIR / "geo_erbb3_rnaseq_summary.csv", index=False)

    # 8. Verbatim CellGemma token hygiene & empirical concordance audit
    cg = json.loads(CG_PATH.read_text(encoding="utf-8"))
    source_genes = {g.strip().upper() for g in cg["source_genes"].split() if g.strip()}
    hygiene_rows: list[dict[str, Any]] = []
    parsed_runs: dict[str, dict[str, Any]] = {}
    for run in cg["runs"]:
        rid = run["run_id"]
        pr = parse_cellgemma_tokens(run["raw_output"], source_genes)
        parsed_runs[rid] = pr
        hygiene_rows.append({
            "run_id": rid,
            "perturbation": run["perturbation"],
            "total_tokens": pr["total_tokens"],
            "valid_tokens": pr["valid_tokens"],
            "malformed_tokens": pr["malformed_tokens"],
            "unique_genes": pr["unique_genes"],
            "duplicate_tokens": pr["duplicate_tokens"],
            "sign_conflict_count": pr["sign_conflict_count"],
            "sign_conflicts": pr["sign_conflicts"],
            "n_up_unique": pr["n_up_unique"],
            "n_down_unique": pr["n_down_unique"],
            "erbb3_predicted_sign": "+1" if pr["erbb3_pred_sign"] == 1 else ("-1" if pr["erbb3_pred_sign"] == -1 else "0"),
            "top50_up_ribo_oxphos_count": pr["top50_up_ribo_oxphos_count"],
            "top50_up_ribo_oxphos_pct": pr["top50_up_ribo_oxphos_pct"],
            "all_up_ribo_oxphos_pct": pr["all_up_ribo_oxphos_pct"],
            "prompt_echo_count": pr["prompt_echo_count"],
            "prompt_echo_pct_of_source": pr["prompt_echo_pct_of_source"],
            "prompt_echo_down_count": pr["prompt_echo_down_count"],
            "stripped_unique_genes": len(pr["stripped_map"]),
        })
    hyg_df = pd.DataFrame(hygiene_rows)
    hyg_df.to_csv(BASE_DIR / "cellgemma_erbb3_token_hygiene.csv", index=False)

    # Full two-sided Fisher concordance audit across all 5 runs x primary GEO contrasts x 2 modes (raw, stripped) x 2 cutoffs (0.5, 1.0)
    conc_rows: list[dict[str, Any]] = []
    primary_cids = [c["contrast_id"] for c in contrasts if c["is_primary"]]
    for rid, pr in parsed_runs.items():
        for cid in primary_cids:
            de = de_tables[cid]
            e3_emp = float(de.loc["ERBB3", "log2fc"]) if "ERBB3" in de.index else np.nan
            e3_match = (
                "FALSIFIED_OPPOSITE_SIGN"
                if (np.isfinite(e3_emp) and pr["erbb3_pred_sign"] != 0 and np.sign(e3_emp) != pr["erbb3_pred_sign"])
                else ("CONCORDANT_SIGN" if (np.isfinite(e3_emp) and pr["erbb3_pred_sign"] != 0 and np.sign(e3_emp) == pr["erbb3_pred_sign"]) else "NA")
            )
            for mode, pmap in [("raw_nonconflict", pr["clean_map"]), ("ribo_prompt_stripped", pr["stripped_map"])]:
                for fc_cut in (0.5, 1.0):
                    # Overlap with expressed genes meeting |log2FC| >= fc_cut
                    a = b = c_n = d = 0
                    for g, pred_s in pmap.items():
                        if g not in de.index:
                            continue
                        row = de.loc[g]
                        if not row["expressed"] or not np.isfinite(row["log2fc"]):
                            continue
                        lfc = float(row["log2fc"])
                        if abs(lfc) < fc_cut:
                            continue
                        emp_s = 1 if lfc > 0 else -1
                        if pred_s == 1 and emp_s == 1:
                            a += 1
                        elif pred_s == 1 and emp_s == -1:
                            b += 1
                        elif pred_s == -1 and emp_s == 1:
                            c_n += 1
                        else:
                            d += 1
                    n_ov = a + b + c_n + d
                    conc_pct = round(100.0 * (a + d) / n_ov, 2) if n_ov > 0 else None
                    if n_ov >= 4 and (a + b) > 0 and (c_n + d) > 0 and (a + c_n) > 0 and (b + d) > 0:
                        or_val, p_val = stats.fisher_exact([[a, b], [c_n, d]], alternative="two-sided")
                    else:
                        or_val, p_val = np.nan, np.nan
                    conc_rows.append({
                        "run_id": rid,
                        "contrast_id": cid,
                        "filter_mode": mode,
                        "abs_log2fc_cutoff": fc_cut,
                        "n_overlap": n_ov,
                        "tp_up_up": a,
                        "fp_up_dn": b,
                        "fn_dn_up": c_n,
                        "tn_dn_dn": d,
                        "sign_concordance_pct": conc_pct,
                        "fisher_or": clean_zero(or_val, 4) if np.isfinite(or_val) else None,
                        "fisher_p": float(p_val) if np.isfinite(p_val) else None,
                        "erbb3_emp_log2fc": clean_zero(e3_emp, 4),
                        "erbb3_sign_verdict": e3_match,
                    })

    conc_df = pd.DataFrame(conc_rows)
    conc_df["bh_fdr_q"] = np.nan
    valid_c = conc_df["fisher_p"].notna()
    if valid_c.sum() > 0:
        _, q_c, _, _ = multipletests(conc_df.loc[valid_c, "fisher_p"].values, method="fdr_bh")
        conc_df.loc[valid_c, "bh_fdr_q"] = q_c
    conc_df.to_csv(BASE_DIR / "cellgemma_erbb3_concordance_audit.csv", index=False)

    print("=== Pillar 2 Seven-Cohort GEO Metadata ===")
    print(meta_df[["contrast_id", "pmid", "n_treat", "n_degs_fdr05_global", "erbb3_log2fc", "erbb3_p_value", "dusp6_log2fc", "cdkn1a_log2fc", "epcam_log2fc"]].to_string(index=False))
    print("\n=== CellGemma Verbatim Token Hygiene ===")
    print(hyg_df[["run_id", "total_tokens", "unique_genes", "duplicate_tokens", "sign_conflict_count", "sign_conflicts", "erbb3_predicted_sign", "top50_up_ribo_oxphos_pct", "prompt_echo_pct_of_source"]].to_string(index=False))
    print("\n=== CellGemma Stripped Concordance (|log2FC|>=0.5, matched & significant rows) ===")
    sub_c = conc_df[(conc_df["filter_mode"] == "ribo_prompt_stripped") & (conc_df["abs_log2fc_cutoff"] == 0.5)]
    print(sub_c[["run_id", "contrast_id", "n_overlap", "sign_concordance_pct", "fisher_or", "fisher_p", "bh_fdr_q", "erbb3_sign_verdict"]].to_string(index=False))


if __name__ == "__main__":
    main()
