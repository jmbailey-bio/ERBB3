#!/usr/bin/env python3
"""Pillar 1: Broad DepMap 24Q4, Open Targets 26.12 & PRISM 24Q2 Functional Genomics Audit for ERBB3 (HER3).

Quantifies five core translational genomics axes for ERBB3 (ENSG00000065361, UniProt P21860, NM_001982.4):
  1. Single-nucleotide GRCh38 sgRNA exon & domain mapping across Avana (n=4), KY (n=5), and
     Humagne (n=2 dual-guide pairs / 4 spacers) relative to NM_001982.4 (28 exons, 1,342 aa
     precursor; 19-aa signal peptide), ECD Domains I-IV, TM/juxtamembrane, pseudokinase domain
     (Exons 18-24, Cys721), C-terminal YXXM PI3K-docking tail (Exons 25-28), and recurrent
     oncogenic ERBB3 hotspot exons (V104M, A232V, G284R, D297Y, R475W, E928G).
  2. Strict PatientID-deduplicated pan-cancer, lineage, breast-subtype (HER2+, ER+/HER2-,
     TNBC/Basal), and mechanistic-driver (HER2-amplified/high, ERBB3 hotspot mutant, EGFR-amplified,
     NRG1-high, and NRG1-fusion) Chronos dependency audit separating Broad DepMap 24Q4
     (1,178 models; 1,129 unique PatientIDs; collapsing duplicate sibling donors including
     PT-8CE6ah AU565/SK-BR-3, PT-3doOpy OC314/OC316 p.V104M, PT-iW8GZP 21MT1/21MT2, and
     PT-cqv92I A549/A549CRAFKD) from post-24Q4 Open Targets 26.12 additions (1,464 models,
     129 < -0.5).
  3. Pan-cancer and HER2+/ERBB3-dependent co-dependency architecture (ERBB2, EGFR, PIK3CA,
     FOXA1, ESR1, GATA3, GRHL2, SPDEF, GRB7, GAB1, SHC1, STARD3, MITF/SOX10) plus both
     cytosolic PROTAC E3 ligases (CRBN, VHL, DCAF16) and transmembrane cell-surface lysosome-
     targeting / AbTAC / KineTAC E3 ligases (RNF43, ZNRF3, RNF128).
  4. Broad PRISM 24Q2 chemical viability benchmark strictly separating REP.PRIMARY and REP.1M
     screens across pan-HER/HER2/EGFR TKIs (lapatinib, neratinib, afatinib, tucatinib,
     poziotinib, dacomitinib, pyrotinib, osimertinib, bosutinib, vandetanib) and downstream
     PI3K/AKT/mTOR inhibitors (alpelisib, taselisib, MK-2206, everolimus) in HER2+ vs
     non-HER2 ERBB3-dependent vs non-dependent unique-donor models.

100% portable: uses Path(__file__).resolve().parent and .cache/depmap/.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import ssl
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OT_CACHE = BASE_DIR / ".cache" / "opentargets_erbb3_full.json"
OT_TRACKED_SNAPSHOT = BASE_DIR / "opentargets_erbb3_26_12_snapshot.json"
EXPECTED_OT_26_12_SHA256 = "f38ddd90f7477c0817b947960daa4fc01a561ec10c9c86f7becea87f821801a9"
EXPECTED_OT_26_12_SCREENS = 1464
EXPECTED_OT_26_12_MODELS = 1361

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

FIGSHARE_URLS = {
    "CRISPRInferredGuideEfficacy.csv": "https://ndownloader.figshare.com/files/51064919",
    "Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv": "https://ndownloader.figshare.com/files/46630981",
    "Repurposing_Public_24Q2_Cell_Line_Meta_Data.csv": "https://ndownloader.figshare.com/files/46630978",
    "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv": "https://ndownloader.figshare.com/files/46630984",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
}

UCSC_ERBB3_URL = (
    "https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;"
    "chrom=chr12;start=56070000;end=56110000"
)

ERBB3_HOTSPOTS = {
    "p.M91I", "p.V104M", "p.V104L", "p.A232V", "p.P262H",
    "p.G284R", "p.D297Y", "p.E332K", "p.R475W", "p.Q809R", "p.E928G",
}

CURATED_GENES = [
    "ERBB3", "ERBB2", "EGFR", "ERBB4", "NRG1", "NRG2",
    "PIK3CA", "PIK3R1", "AKT1", "AKT2", "MTOR", "PTEN",
    "GAB1", "GRB2", "GRB7", "SHC1", "PTPN11", "STARD3",
    "FOXA1", "ESR1", "GATA3", "GRHL2", "SPDEF", "TP63",
    "MYC", "CCND1", "BCL2L1", "MCL1", "MITF", "SOX10", "MET",
    "CRBN", "VHL", "DCAF16", "RNF43", "ZNRF3", "RNF128",
]

PRISM_ERBB3_PANEL = [
    ("Lapatinib", "BRD:BRD-K19687926-379-07-4", "REP.PRIMARY", "Reversible Dual EGFR/HER2 TKI (FDA)"),
    ("Neratinib", "BRD:BRD-K85606544-001-09-1", "REP.PRIMARY", "Irreversible Pan-HER TKI (FDA)"),
    ("Afatinib", "BRD:BRD-K66175015-001-09-0", "REP.PRIMARY", "Irreversible Pan-HER TKI (FDA)"),
    ("Tucatinib", "BRD:BRD-K26026438-001-01-0", "REP.PRIMARY", "Reversible HER2-Selective TKI (FDA)"),
    ("Poziotinib", "BRD:BRD-K50010139-001-02-3", "REP.PRIMARY", "Irreversible Pan-HER TKI (Phase 3)"),
    ("Dacomitinib", "BRD:BRD-K57169635-001-04-5", "REP.PRIMARY", "Irreversible Pan-HER TKI (FDA)"),
    ("Osimertinib", "BRD:BRD-K42805893-001-04-9", "REP.PRIMARY", "Irreversible Mutant-EGFR/HER2 TKI (FDA)"),
    ("Bosutinib", "BRD:BRD-K99964838-001-11-9", "REP.PRIMARY", "ATP-Site HER3 Pseudokinase Binder / SRC-ABL TKI"),
    ("Vandetanib", "BRD:BRD-K77625799-001-07-7", "REP.PRIMARY", "Multi-Kinase VEGFR/EGFR/RET TKI (FDA)"),
    ("Pyrotinib", "BRD:BRD-K00003463-001-01-9", "REP.1M", "Irreversible Pan-HER TKI (NMPA Approved)"),
    ("Alpelisib", "BRD:BRD-K54997624-001-06-0", "REP.PRIMARY", "PI3Kalpha-Selective Inhibitor (FDA)"),
    ("Taselisib", "BRD:BRD-K44844162-001-01-6", "REP.PRIMARY", "Beta-Sparing PI3K Inhibitor (Phase 3)"),
    ("MK-2206", "BRD:BRD-K68065987-300-09-1", "REP.PRIMARY", "Allosteric Pan-AKT Inhibitor (Phase 2)"),
    ("Everolimus", "BRD:BRD-K13514097-001-05-3", "REP.PRIMARY", "Allosteric mTORC1 Inhibitor (FDA)"),
]


def clean_zero(val: float | int | None, ndigits: int = 4) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def ensure_file(filename: str, url: str) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=180) as resp:
        dest.write_bytes(resp.read())
    return dest


def ensure_opentargets_snapshot() -> tuple[Path, str, bool]:
    """Verify pinned Open Targets 26.12 ERBB3 snapshot checksum (cache or tracked snapshot), or require ALLOW_UNPINNED_OT_CACHE=1 for live GraphQL fallback."""
    for candidate in (OT_CACHE, OT_TRACKED_SNAPSHOT):
        if candidate.exists() and candidate.stat().st_size > 1000:
            digest = hashlib.sha256(candidate.read_bytes()).hexdigest()
            if digest == EXPECTED_OT_26_12_SHA256:
                return candidate, "26.12 (pinned snapshot)", True
            if os.environ.get("ALLOW_UNPINNED_OT_CACHE") != "1":
                raise ValueError(
                    f"Open Targets snapshot SHA-256 mismatch at {candidate.name} ({digest} != {EXPECTED_OT_26_12_SHA256}). "
                    "Restore the pinned 26.12 snapshot or set ALLOW_UNPINNED_OT_CACHE=1 explicitly."
                )
            raw_cached = json.loads(candidate.read_text(encoding="utf-8"))
            ver = str(raw_cached.get("data_version") or "cached-unpinned")
            return candidate, ver, False

    if os.environ.get("ALLOW_UNPINNED_OT_CACHE") != "1":
        raise FileNotFoundError(
            "Missing pinned Open Targets 26.12 snapshot (opentargets_erbb3_26_12_snapshot.json / .cache/opentargets_erbb3_full.json). "
            "Restore the tracked 26.12 snapshot for exact reproduction or set ALLOW_UNPINNED_OT_CACHE=1 to query live Open Targets GraphQL."
        )

    query = """
    query Erbb3DepMap($id: String!) {
      meta { dataVersion { year month } }
      target(ensemblId: $id) {
        id
        approvedSymbol
        depMapEssentiality {
          tissueName
          screens { depmapId cellLineName geneEffect expression diseaseFromSource }
        }
      }
    }
    """
    payload = json.dumps({"query": query, "variables": {"id": "ENSG00000065361"}}).encode("utf-8")
    req = urllib.request.Request(
        "https://api.platform.opentargets.org/api/v4/graphql",
        data=payload,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "ERBB3-Translational-Pharmacology/1.0",
        },
    )
    try:
        with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
            raw = json.loads(resp.read().decode("utf-8"))
    except Exception as exc:
        raise FileNotFoundError(
            f"Missing Open Targets snapshot at {OT_CACHE} and live GraphQL fetch failed ({exc})."
        ) from exc
    dv = raw.get("data", {}).get("meta", {}).get("dataVersion") or {}
    ver_str = f"{dv.get('year', '?')}.{int(dv['month']):02d}" if dv.get("month") else "live-unknown"
    blocks = raw.get("data", {}).get("target", {}).get("depMapEssentiality") or []
    if isinstance(blocks, dict):
        blocks = blocks.get("rows") or []
    if not blocks:
        raise RuntimeError("Open Targets GraphQL returned empty depMapEssentiality payload.")
    wrapped = {
        "data_version": ver_str,
        "data": {"target": {"id": "ENSG00000065361", "approvedSymbol": "ERBB3", "depMapEssentiality": {"rows": blocks}}},
    }
    OT_CACHE.parent.mkdir(parents=True, exist_ok=True)
    OT_CACHE.write_text(json.dumps(wrapped, indent=2) + "\n", encoding="utf-8")
    return OT_CACHE, f"{ver_str} (live fallback; differs from pinned 26.12)", False


def load_erbb3_exons(ucsc_path: Path) -> tuple[str, list[dict[str, Any]]]:
    raw = json.loads(ucsc_path.read_text(encoding="utf-8"))
    if "ncbiRefSeqCurated" in raw:
        recs = [x for x in raw["ncbiRefSeqCurated"] if str(x.get("name", "")).startswith("NM_001982")]
        if not recs:
            raise RuntimeError("NM_001982 not found in UCSC RefSeq track")
        rec = recs[0]
    else:
        rec = raw
    starts = [int(v) + 1 for v in rec["exonStarts"].split(",") if v]
    ends = [int(v) for v in rec["exonEnds"].split(",") if v]
    cds_s = int(rec["cdsStart"]) + 1
    cds_e = int(rec["cdsEnd"])
    cds_cum = 0
    exons: list[dict[str, Any]] = []
    for idx, (s, e) in enumerate(zip(starts, ends), 1):
        cs = max(s, cds_s)
        ce = min(e, cds_e)
        if ce >= cs:
            cds_before = cds_cum
            aa_start = cds_cum // 3 + 1
            cds_cum += (ce - cs + 1)
            aa_end = min(1342, (cds_cum - 1) // 3 + 1)
        else:
            cds_before = None
            aa_start, aa_end = None, None
        exons.append({
            "exon": idx,
            "start": s,
            "end": e,
            "cds_s": cs if ce >= cs else None,
            "cds_e": ce if ce >= cs else None,
            "cds_before": cds_before,
            "aa_start": aa_start,
            "aa_end": aa_end,
            "domain": erbb3_domain_for_exon(idx),
        })
    return str(rec["name"]), exons


def erbb3_domain_for_exon(ex: int) -> str:
    if ex == 1:
        return "Signal Peptide (aa 1-19) / N-term ECD Domain I"
    if ex in (2, 3, 4):
        return "ECD Domain I (L1 NRG1-Binding; V104M in Ex3)"
    if ex in (5, 6, 7, 8):
        return "ECD Domain II (CR1 Dimerization Arm; A232V Ex6, G284R Ex7, D297Y Ex8)"
    if ex in (9, 10, 11, 12):
        return "ECD Domain III (L2 NRG1-Binding / Zenocutuzumab Epitope; R475W Ex12)"
    if ex in (13, 14, 15, 16):
        return "ECD Domain IV (CR2 Tether / Juxtamembrane Stalk)"
    if ex == 17:
        return "Transmembrane Helix (aa 642-664) / Juxtamembrane A"
    if 18 <= ex <= 24:
        return "Intracellular Pseudokinase Domain (C740/mC721 Ex19, H759/mH740 Ex20, N834/mN815 Ex21, E928G Ex23)"
    return "C-Terminal Cytoplasmic Tail (6x YXXM PI3K-p85 Docking Motifs)"


def parse_alignment(aln: str) -> tuple[str, int, str] | None:
    if not aln or (isinstance(aln, float) and math.isnan(aln)):
        return None
    m = re.match(r"^(chr\w+)_(\d+)_([+-])$", str(aln).strip())
    if not m:
        return None
    return m.group(1), int(m.group(2)), m.group(3)


def map_pos_to_exon(pos: int, exons: list[dict[str, Any]]) -> dict[str, Any]:
    for ex in exons:
        if ex["start"] <= pos <= ex["end"]:
            return ex
    return {"exon": 0, "aa_start": None, "aa_end": None, "domain": "Intronic/Flanking"}


def main() -> None:
    for fn, url in FIGSHARE_URLS.items():
        ensure_file(fn, url)
    ucsc_path = ensure_file("ucsc_refseq_erbb3.json", UCSC_ERBB3_URL)
    tx_name, exons = load_erbb3_exons(ucsc_path)

    # 1. GRCh38 sgRNA exon & domain mapping across Avana, KY, Humagne
    eff_df = pd.read_csv(CACHE_DIR / "CRISPRInferredGuideEfficacy.csv")
    eff_col = [c for c in eff_df.columns if "efficacy" in c.lower()][0]
    eff_map = dict(zip(eff_df.iloc[:, 0].astype(str), eff_df[eff_col].astype(float)))

    sgrna_rows: list[dict[str, Any]] = []
    for lib_name, fn in [("Avana", "AvanaGuideMap.csv"), ("KY", "KYGuideMap.csv"), ("Humagne", "HumagneGuideMap.csv")]:
        gm = pd.read_csv(CACHE_DIR / fn)
        sub = gm[gm["Gene"].astype(str).str.startswith("ERBB3 ") | (gm["Gene"].astype(str) == "ERBB3")]
        for _, r in sub.iterrows():
            pairs = [(r["sgRNA"], r["GenomeAlignment"], 1)]
            if "sgRNA2" in r.index and pd.notna(r["sgRNA2"]):
                pairs.append((r["sgRNA2"], r["GenomeAlignment2"], 2))
            for seq, aln, slot in pairs:
                parsed = parse_alignment(aln)
                assert parsed is not None, f"Unmapped ERBB3 sgRNA {seq}"
                chrom, pos, strand = parsed
                ex = map_pos_to_exon(pos, exons)
                ex_num = int(ex["exon"])
                cut_codon = None
                if ex.get("cds_s") is not None and ex["cds_s"] <= pos <= ex["cds_e"]:
                    cut_codon = int((ex["cds_before"] + (pos - ex["cds_s"])) // 3 + 1)
                dom_label = ex["domain"]
                if ex_num == 17 and cut_codon is not None and cut_codon > 664:
                    dom_label = f"Juxtamembrane A (Exon 17, codon {cut_codon}; downstream of TM aa 642-664, upstream of PKD)"
                sgrna_rows.append({
                    "gene": "ERBB3",
                    "library": lib_name,
                    "spacer_slot": slot,
                    "sgrna": str(seq),
                    "genome_alignment": str(aln),
                    "chrom": chrom,
                    "cut_pos_grch38": pos,
                    "strand": strand,
                    "transcript": tx_name,
                    "exon": f"Exon {ex_num}" if ex_num > 0 else "Intronic",
                    "exon_num": ex_num,
                    "cut_codon_precursor": cut_codon,
                    "aa_span": f"{ex['aa_start']}-{ex['aa_end']}" if ex["aa_start"] else "NA",
                    "domain": dom_label,
                    "upstream_of_tm_helix": bool(cut_codon is not None and cut_codon < 642),
                    "upstream_of_pseudokinase": bool(cut_codon is not None and cut_codon < 707),
                    "ablates_ecd_nrg1_binding": bool(0 < ex_num <= 10),
                    "ablates_pseudokinase_and_yxxm_tail": bool(cut_codon is not None and cut_codon < 707),
                    "used_by_chronos": bool(r.get("UsedByChronos", True)),
                    "inferred_guide_efficacy": clean_zero(eff_map.get(str(seq)), 4),
                })

    sgrna_df = pd.DataFrame(sgrna_rows).sort_values(["library", "cut_pos_grch38"])
    sgrna_df.to_csv(BASE_DIR / "depmap_erbb3_sgrna_audit.csv", index=False)

    # 2. Load Broad DepMap 24Q4 matrices
    for req_fn in (
        "Model.csv", "CRISPRScreenMap.csv", "OmicsFusionFiltered.csv",
        "CRISPRGeneEffect.csv", "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        "OmicsAbsoluteCNGene.csv", "OmicsSomaticMutations.csv",
    ):
        if not (CACHE_DIR / req_fn).exists():
            raise FileNotFoundError(f"Missing required DepMap 24Q4 input: {CACHE_DIR / req_fn}")

    model_df = pd.read_csv(CACHE_DIR / "Model.csv")
    screen_df = pd.read_csv(CACHE_DIR / "CRISPRScreenMap.csv")
    fus_df = pd.read_csv(CACHE_DIR / "OmicsFusionFiltered.csv", low_memory=False)

    lib_by_model: dict[str, str] = {}
    if "ModelID" in screen_df.columns and "ScreenID" in screen_df.columns:
        for mid, grp in screen_df.groupby("ModelID"):
            libs = []
            for s in sorted(set(grp["ScreenID"].astype(str))):
                sl = s.lower()
                if "avana" in sl:
                    libs.append("Avana")
                elif "ky" in sl or "score" in sl or "sanger" in sl:
                    libs.append("KY")
                elif "humagne" in sl:
                    libs.append("Humagne")
                else:
                    libs.append(s)
            lib_by_model[str(mid)] = "+".join(sorted(set(libs)))

    # Parse NRG1 & ERBB3/ERBB2 fusions
    nrg1_fus = fus_df[fus_df["FusionName"].astype(str).str.contains(r"(?:^|--)NRG1(?:--|$)", case=False, na=False)]
    nrg1_fus_by_model: dict[str, str] = {}
    for mid, grp in nrg1_fus.groupby("ModelID"):
        nrg1_fus_by_model[str(mid)] = ";".join(sorted(set(grp["FusionName"].astype(str))))

    # Load CRISPRGeneEffect (curated + full pan-cancer correlation scan)
    eff_full = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", index_col=0)
    erbb3_col = [c for c in eff_full.columns if c.split(" ")[0] == "ERBB3"][0]
    col_map: dict[str, str] = {}
    for g in CURATED_GENES:
        m = [c for c in eff_full.columns if c.split(" ")[0] == g]
        if m:
            col_map[g] = m[0]
    eff_sub = eff_full[list(col_map.values())].copy()
    eff_sub.columns = list(col_map.keys())
    eff_sub = eff_sub.reset_index().rename(columns={eff_sub.index.name or "index": "ModelID"})

    # Load Expression (log2 TPM+1)
    exp_hdr = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns.tolist()
    exp_id = exp_hdr[0]
    exp_col_map: dict[str, str] = {}
    for g in CURATED_GENES:
        m = [c for c in exp_hdr[1:] if c.split(" ")[0] == g]
        if m:
            exp_col_map[g] = m[0]
    exp_sub = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[exp_id] + list(exp_col_map.values()))
    exp_sub = exp_sub.rename(columns={exp_id: "ModelID", **{v: f"expr_{k}" for k, v in exp_col_map.items()}})

    # Load Copy Number
    cn_hdr = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", nrows=0).columns.tolist()
    cn_id = cn_hdr[0]
    cn_targets = {"ERBB3", "ERBB2", "EGFR", "MET", "PIK3CA"}
    cn_cols = [c for c in cn_hdr[1:] if c.split(" ")[0] in cn_targets]
    cn_sub = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", usecols=[cn_id] + cn_cols)
    cn_sub = cn_sub.rename(columns={cn_id: "ModelID", **{c: f"cn_{c.split(' ')[0]}" for c in cn_cols}})

    # Load Somatic Mutations (ERBB3 hotspots + canonical ERBB/PI3K/RAS drivers)
    mut_hdr = pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", nrows=0).columns.tolist()
    use_mut = [c for c in ("ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "Hotspot") if c in mut_hdr]
    mut_df = pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", usecols=use_mut, low_memory=False)
    e3_muts = mut_df[mut_df["HugoSymbol"] == "ERBB3"].copy()
    e3_hot_by_model: dict[str, str] = {}
    for mid, grp in e3_muts.groupby("ModelID"):
        pcs = sorted(set(str(x) for x in grp["ProteinChange"].dropna() if str(x) in ERBB3_HOTSPOTS))
        if pcs:
            e3_hot_by_model[str(mid)] = ";".join(pcs)
    driver_genes = {"ERBB3", "ERBB2", "EGFR", "PIK3CA", "PTEN", "KRAS", "NRAS", "BRAF", "TP53"}
    drv_muts = mut_df[mut_df["HugoSymbol"].isin(driver_genes)].copy()
    mut_by_model: dict[str, str] = {}
    for mid, grp in drv_muts.groupby("ModelID"):
        items = []
        for _, r in grp.iterrows():
            pc = str(r.get("ProteinChange", "") or "").strip()
            g = str(r["HugoSymbol"])
            if pc and pc.lower() != "nan":
                items.append(f"{g} {pc}")
        mut_by_model[str(mid)] = "; ".join(sorted(set(items))[:6])

    # Load Open Targets 26.12 snapshot (SHA-256 & count verified)
    ot_path, ot_release_label, ot_sha_match = ensure_opentargets_snapshot()
    ot_bytes = ot_path.read_bytes()
    ot_sha256 = hashlib.sha256(ot_bytes).hexdigest()
    ot_data = json.loads(ot_bytes.decode("utf-8"))
    ot_ess_obj = ot_data["data"]["target"]["depMapEssentiality"]
    ot_rows = ot_ess_obj["rows"] if isinstance(ot_ess_obj, dict) else ot_ess_obj
    ot_models: dict[str, dict[str, Any]] = {}
    ot_total_screens = 0
    ot_ess_screens = 0
    for block in ot_rows:
        tname = block.get("tissueName")
        for sc in block.get("screens") or []:
            mid = sc.get("depmapId")
            val = sc.get("geneEffect")
            if mid and val is not None:
                ot_total_screens += 1
                if float(val) < -0.5:
                    ot_ess_screens += 1
                ot_models[str(mid)] = {
                    "ot_cell_line": sc.get("cellLineName"),
                    "ot_tissue": tname,
                    "ot_disease": sc.get("diseaseFromSource"),
                    "ot_chronos": float(val),
                    "ot_expr": sc.get("expression"),
                }
    assert len(ot_models) > 0, "Open Targets snapshot yielded 0 ERBB3 DepMap models!"
    if ot_sha_match:
        assert ot_total_screens == EXPECTED_OT_26_12_SCREENS and len(ot_models) == EXPECTED_OT_26_12_MODELS, (
            f"Pinned OT 26.12 count mismatch: screens={ot_total_screens}, models={len(ot_models)}"
        )

    # Load PRISM 24Q2
    prism_mat = pd.read_csv(CACHE_DIR / "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
    lap_id = "BRD:BRD-K19687926-379-07-4"
    ner_id = "BRD:BRD-K85606544-001-09-1"
    tuc_id = "BRD:BRD-K26026438-001-01-0"

    # Assemble DepMap 24Q4 master table
    master = eff_sub.merge(
        model_df[["ModelID", "CellLineName", "StrippedCellLineName", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype"]],
        on="ModelID",
        how="left",
    ).merge(exp_sub, on="ModelID", how="left").merge(cn_sub, on="ModelID", how="left")

    master["PatientID_resolved"] = master["PatientID"].fillna(master["ModelID"])
    master["erbb3_hotspot"] = master["ModelID"].map(lambda m: e3_hot_by_model.get(m, "None"))
    master["nrg1_fusion"] = master["ModelID"].map(lambda m: nrg1_fus_by_model.get(m, "None"))
    master["screen_library"] = master["ModelID"].map(lambda m: lib_by_model.get(m, "Unknown"))
    master["ot_26_12_chronos"] = master["ModelID"].map(lambda m: ot_models.get(m, {}).get("ot_chronos"))
    master["prism_lapatinib_log2fc"] = master["ModelID"].map(lambda m: float(prism_mat.loc[lap_id, m]) if m in prism_mat.columns and pd.notna(prism_mat.loc[lap_id, m]) else np.nan)
    master["prism_neratinib_log2fc"] = master["ModelID"].map(lambda m: float(prism_mat.loc[ner_id, m]) if m in prism_mat.columns and pd.notna(prism_mat.loc[ner_id, m]) else np.nan)
    master["prism_tucatinib_log2fc"] = master["ModelID"].map(lambda m: float(prism_mat.loc[tuc_id, m]) if m in prism_mat.columns and pd.notna(prism_mat.loc[tuc_id, m]) else np.nan)
    master["key_mutations"] = master["ModelID"].map(lambda m: mut_by_model.get(m, ""))

    # Mechanistic driver group classification (mutually exclusive priority hierarchy)
    def classify_driver(row: pd.Series) -> str:
        e2_cn = row.get("cn_ERBB2")
        e2_ex = row.get("expr_ERBB2")
        eg_cn = row.get("cn_EGFR")
        nrg_ex = row.get("expr_NRG1")
        if (pd.notna(e2_cn) and e2_cn >= 6.0) or (pd.notna(e2_ex) and e2_ex >= 8.0):
            return "HER2_Amplified_or_High"
        if row.get("erbb3_hotspot", "None") != "None":
            return "ERBB3_Hotspot_Mutant"
        if row.get("nrg1_fusion", "None") != "None":
            return "NRG1_Fusion"
        if pd.notna(eg_cn) and eg_cn >= 6.0:
            return "EGFR_Amplified"
        if pd.notna(nrg_ex) and nrg_ex >= 3.0:
            return "NRG1_High_NonHER2"
        return "Other_WT"

    master["driver_class"] = master.apply(classify_driver, axis=1)

    # Strict deterministic PatientID deduplication (sorted by ModelID ascending, keep first)
    master_sorted = master.sort_values("ModelID").copy()
    dedup = master_sorted.drop_duplicates(subset=["PatientID_resolved"], keep="first").copy()
    kept_ids = set(dedup["ModelID"])
    master["is_duplicate_donor_dropped"] = ~master["ModelID"].isin(kept_ids)

    # Document exact sibling duplicate donor pairs among ERBB3 < -0.5
    dup_all_pids = set(master_sorted[master_sorted.duplicated(subset=["PatientID_resolved"], keep=False)]["PatientID_resolved"])
    dup_ess_rows = master_sorted[(master_sorted["PatientID_resolved"].isin(dup_all_pids)) & (master_sorted["ERBB3"] < -0.5)]

    # 3. Export focal models summary (top 40 DepMap 24Q4 ERBB3-dependent + all ERBB3 hotspots + all NRG1 fusions + post-24Q4 OT top hits)
    focal_ids = set(master.sort_values("ERBB3").head(40)["ModelID"])
    focal_ids |= set(master[master["erbb3_hotspot"] != "None"]["ModelID"])
    focal_ids |= set(master[master["nrg1_fusion"] != "None"]["ModelID"])
    focal_ids |= set(dup_ess_rows["ModelID"])
    # Include top post-24Q4 Open Targets 26.12 additions not in 24Q4
    ot_only_ess = sorted(
        [(mid, d["ot_chronos"]) for mid, d in ot_models.items() if mid not in set(master["ModelID"]) and d["ot_chronos"] < -0.8],
        key=lambda x: x[1],
    )[:15]
    focal_ids |= {mid for mid, _ in ot_only_ess}

    m_lookup = model_df.set_index("ModelID").to_dict("index")
    eff_lookup = master.set_index("ModelID").to_dict("index")
    exp_lookup = exp_sub.set_index("ModelID").to_dict("index")
    cn_lookup = cn_sub.set_index("ModelID").to_dict("index")

    model_rows: list[dict[str, Any]] = []
    for mid in sorted(focal_ids):
        er = eff_lookup.get(mid)
        mr = m_lookup.get(mid, {})
        exr = exp_lookup.get(mid, {})
        cnr = cn_lookup.get(mid, {})
        otr = ot_models.get(mid, {})
        pid = mr.get("PatientID") if pd.notna(mr.get("PatientID")) else None
        e3_c = float(er["ERBB3"]) if er and pd.notna(er.get("ERBB3")) else None
        e2_c = float(er["ERBB2"]) if er and pd.notna(er.get("ERBB2")) else None
        eg_c = float(er["EGFR"]) if er and pd.notna(er.get("EGFR")) else None
        ot_c = otr.get("ot_chronos")
        model_rows.append({
            "model_id": mid,
            "cell_line": mr.get("CellLineName") or otr.get("ot_cell_line") or mid,
            "patient_id": pid or mid,
            "is_duplicate_donor_dropped": bool(er["is_duplicate_donor_dropped"]) if er else False,
            "lineage": mr.get("OncotreeLineage") or otr.get("ot_tissue") or "Unknown",
            "primary_disease": mr.get("OncotreePrimaryDisease") or otr.get("ot_disease") or "Unknown",
            "driver_class": er["driver_class"] if er else "Post-24Q4_OT26.12",
            "erbb3_hotspot": e3_hot_by_model.get(mid, "None"),
            "nrg1_fusion": nrg1_fus_by_model.get(mid, "None"),
            "screen_library": lib_by_model.get(mid, "Post-24Q4/Unscreened"),
            "depmap_24q4_erbb3_chronos": clean_zero(e3_c, 4),
            "depmap_24q4_erbb2_chronos": clean_zero(e2_c, 4),
            "depmap_24q4_egfr_chronos": clean_zero(eg_c, 4),
            "opentargets_26_12_erbb3_chronos": clean_zero(ot_c, 4),
            "erbb3_expr_log2_tpm1": clean_zero(exr.get("expr_ERBB3") if pd.notna(exr.get("expr_ERBB3")) else otr.get("ot_expr"), 4),
            "erbb2_expr_log2_tpm1": clean_zero(exr.get("expr_ERBB2"), 4),
            "nrg1_expr_log2_tpm1": clean_zero(exr.get("expr_NRG1"), 4),
            "erbb2_abs_cn": clean_zero(cnr.get("cn_ERBB2"), 3),
            "egfr_abs_cn": clean_zero(cnr.get("cn_EGFR"), 3),
            "prism_lapatinib_log2fc": clean_zero(er.get("prism_lapatinib_log2fc") if er else None, 4),
            "prism_neratinib_log2fc": clean_zero(er.get("prism_neratinib_log2fc") if er else None, 4),
            "prism_tucatinib_log2fc": clean_zero(er.get("prism_tucatinib_log2fc") if er else None, 4),
            "key_somatic_mutations": mut_by_model.get(mid, ""),
        })

    models_out = pd.DataFrame(model_rows).sort_values(
        by=["depmap_24q4_erbb3_chronos", "opentargets_26_12_erbb3_chronos"],
        na_position="last",
    )
    models_out.to_csv(BASE_DIR / "depmap_erbb3_models_summary.csv", index=False)

    # 4. Lineage, Breast-subtype, and Mechanistic-Driver summary (strictly PatientID-deduplicated)
    lin_rows: list[dict[str, Any]] = []
    for lin, sub in dedup.groupby("OncotreeLineage"):
        vals = sub["ERBB3"].dropna().values
        if len(vals) < 5:
            continue
        bg = dedup[dedup["OncotreeLineage"] != lin]["ERBB3"].dropna().values
        _, pval = stats.mannwhitneyu(vals, bg, alternative="two-sided")
        lin_rows.append({
            "stratum_type": "Lineage",
            "group_name": str(lin),
            "n_unique_patients": int(len(vals)),
            "n_essential_lt_neg05": int(np.sum(vals < -0.5)),
            "pct_essential": clean_zero(100.0 * np.mean(vals < -0.5), 2),
            "median_erbb3_chronos": clean_zero(np.median(vals), 4),
            "iqr_erbb3_chronos": clean_zero(np.percentile(vals, 75) - np.percentile(vals, 25), 4),
            "min_erbb3_chronos": clean_zero(np.min(vals), 4),
            "median_erbb2_chronos": clean_zero(np.nanmedian(sub["ERBB2"].values), 4),
            "median_erbb3_expr": clean_zero(np.nanmedian(sub["expr_ERBB3"].values), 4),
            "effect_direction": "enriched_dep" if float(np.median(vals)) < float(np.median(bg)) else "depleted_dep",
            "mwu_p_vs_comparator": pval,
        })

    # Breast molecular subtypes (unique donors)
    br = dedup[dedup["OncotreeLineage"] == "Breast"].copy()
    br["breast_subtype"] = np.where(
        (br["cn_ERBB2"].fillna(0) >= 4.5) | (br["expr_ERBB2"].fillna(0) >= 7.5),
        "Breast: HER2+",
        np.where(br["expr_ESR1"].fillna(0) >= 2.5, "Breast: ER+/HER2-", "Breast: TNBC/Basal"),
    )
    for st in ("Breast: HER2+", "Breast: ER+/HER2-", "Breast: TNBC/Basal"):
        sub = br[br["breast_subtype"] == st]
        vals = sub["ERBB3"].dropna().values
        bg = br[br["breast_subtype"] != st]["ERBB3"].dropna().values
        _, pval = stats.mannwhitneyu(vals, bg, alternative="two-sided")
        lin_rows.append({
            "stratum_type": "Breast_Subtype",
            "group_name": st,
            "n_unique_patients": int(len(vals)),
            "n_essential_lt_neg05": int(np.sum(vals < -0.5)),
            "pct_essential": clean_zero(100.0 * np.mean(vals < -0.5), 2),
            "median_erbb3_chronos": clean_zero(np.median(vals), 4),
            "iqr_erbb3_chronos": clean_zero(np.percentile(vals, 75) - np.percentile(vals, 25), 4),
            "min_erbb3_chronos": clean_zero(np.min(vals), 4),
            "median_erbb2_chronos": clean_zero(np.nanmedian(sub["ERBB2"].values), 4),
            "median_erbb3_expr": clean_zero(np.nanmedian(sub["expr_ERBB3"].values), 4),
            "effect_direction": "enriched_dep" if float(np.median(vals)) < float(np.median(bg)) else "depleted_dep",
            "mwu_p_vs_comparator": pval,
        })

    # Mechanistic driver strata vs Other_WT (unique donors)
    wt_vals = dedup[dedup["driver_class"] == "Other_WT"]["ERBB3"].dropna().values
    for dc in ("HER2_Amplified_or_High", "ERBB3_Hotspot_Mutant", "NRG1_Fusion", "EGFR_Amplified", "NRG1_High_NonHER2", "Other_WT"):
        sub = dedup[dedup["driver_class"] == dc]
        vals = sub["ERBB3"].dropna().values
        pval = 1.0 if dc == "Other_WT" or len(vals) < 2 else float(stats.mannwhitneyu(vals, wt_vals, alternative="two-sided").pvalue)
        lin_rows.append({
            "stratum_type": "Driver_Class",
            "group_name": dc,
            "n_unique_patients": int(len(vals)),
            "n_essential_lt_neg05": int(np.sum(vals < -0.5)),
            "pct_essential": clean_zero(100.0 * np.mean(vals < -0.5), 2),
            "median_erbb3_chronos": clean_zero(np.median(vals), 4),
            "iqr_erbb3_chronos": clean_zero(np.percentile(vals, 75) - np.percentile(vals, 25), 4),
            "min_erbb3_chronos": clean_zero(np.min(vals), 4),
            "median_erbb2_chronos": clean_zero(np.nanmedian(sub["ERBB2"].values), 4),
            "median_erbb3_expr": clean_zero(np.nanmedian(sub["expr_ERBB3"].values), 4),
            "effect_direction": "reference" if dc == "Other_WT" else ("enriched_dep" if float(np.median(vals)) < float(np.median(wt_vals)) else "depleted_dep"),
            "mwu_p_vs_comparator": pval,
        })

    lin_df = pd.DataFrame(lin_rows)
    lin_df["bh_fdr_q"] = np.nan
    for stype, idx in lin_df.groupby("stratum_type").groups.items():
        pvals = lin_df.loc[idx, "mwu_p_vs_comparator"].values
        _, qvals, _, _ = multipletests(pvals, method="fdr_bh")
        lin_df.loc[idx, "bh_fdr_q"] = qvals
    lin_df.to_csv(BASE_DIR / "depmap_erbb3_lineage_summary.csv", index=False)

    # 5. Co-dependencies & E3 ligase expression/essentiality (unique donors)
    role_map = {
        "ERBB3": "Pseudokinase Target (HER3)",
        "ERBB2": "Primary Heterodimer Kinase Partner (HER2)",
        "EGFR": "Alternative Heterodimer Partner (HER1)",
        "ERBB4": "Paralog Receptor (HER4)",
        "NRG1": "Canonical Autocrine/Paracrine Ligand",
        "NRG2": "Secondary Neuregulin Ligand",
        "PIK3CA": "Direct p110alpha Effector (6x YXXM)",
        "PIK3R1": "Direct p85alpha Regulatory Subunit",
        "AKT1": "Downstream Survival Kinase",
        "AKT2": "Downstream Survival Kinase",
        "MTOR": "Downstream mTORC1/2 Axis",
        "PTEN": "PI3K Tumor Suppressor",
        "GAB1": "SHP2/PI3K Scaffolding Adapter",
        "GRB2": "RAS-MAPK Adapter",
        "GRB7": "17q12 ERBB2-Amplicon SH2 Adapter",
        "SHC1": "RTK Phosphotyrosine Adapter",
        "PTPN11": "SHP2 Phosphatase",
        "STARD3": "17q12 ERBB2-Amplicon Co-amplified Gene",
        "FOXA1": "Luminal Pioneer TF / ERBB3 Regulator",
        "ESR1": "Estrogen Receptor Alpha",
        "GATA3": "Luminal Breast Lineage TF",
        "GRHL2": "Epithelial Identity TF (Pan-Cancer Co-Dep)",
        "SPDEF": "Epithelial / Luminal ETS TF",
        "TP63": "Squamous Lineage TF (HNSCC/ESCC)",
        "MYC": "Downstream Transcriptional Effector",
        "CCND1": "Cell-Cycle G1/S Cyclin",
        "BCL2L1": "Anti-Apoptotic BCL-XL",
        "MCL1": "Anti-Apoptotic MCL-1",
        "MITF": "Clear Cell Sarcoma / Melanoma ERBB3 Driver",
        "SOX10": "Neural Crest / CCS ERBB3 Co-Regulator",
        "MET": "Bypass RTK (HER3 Cross-Phosphorylation)",
        "CRBN": "Cytosolic PROTAC E3 Ligase (Cereblon)",
        "VHL": "Cytosolic PROTAC E3 Ligase (Von Hippel-Lindau)",
        "DCAF16": "Nuclear/Cytosolic Covalent E3 Ligase",
        "RNF43": "Cell-Surface Transmembrane E3 (AbTAC/LYTAC)",
        "ZNRF3": "Cell-Surface Transmembrane E3 (AbTAC/LYTAC)",
        "RNF128": "Endosomal/Surface Transmembrane E3 (GRAIL)",
    }

    e3_dep_sub = dedup[dedup["ERBB3"] < -0.5]
    her2_dep_sub = dedup[(dedup["ERBB3"] < -0.5) & (dedup["driver_class"] == "HER2_Amplified_or_High")]
    non_dep_sub = dedup[dedup["ERBB3"] >= -0.5]

    codep_rows: list[dict[str, Any]] = []
    for g in CURATED_GENES:
        if g not in dedup.columns:
            continue
        if g == "ERBB3":
            s_e3 = dedup["ERBB3"].dropna()
            n_pair = int(len(s_e3))
            r_p, p_p, r_s, p_s = 1.0, 0.0, 1.0, 0.0
        else:
            pair = dedup[["ERBB3", g]].dropna()
            n_pair = int(len(pair))
            r_p, p_p = stats.pearsonr(pair["ERBB3"].values, pair[g].values)
            r_s, p_s = stats.spearmanr(pair["ERBB3"].values, pair[g].values)
        exp_col = f"expr_{g}"
        dep_chr = e3_dep_sub[g].dropna()
        her2_chr = her2_dep_sub[g].dropna()
        non_chr = non_dep_sub[g].dropna()
        _, p_mwu = stats.mannwhitneyu(dep_chr, non_chr, alternative="two-sided") if len(dep_chr) >= 3 else (np.nan, np.nan)
        dep_ex = e3_dep_sub[exp_col].dropna() if exp_col in dedup.columns else pd.Series(dtype=float)
        her2_ex = her2_dep_sub[exp_col].dropna() if exp_col in dedup.columns else pd.Series(dtype=float)
        all_ex = dedup[exp_col].dropna() if exp_col in dedup.columns else pd.Series(dtype=float)
        codep_rows.append({
            "gene": g,
            "pathway_role": role_map.get(g, "Curated Pathway/Ligase"),
            "n_unique_patients": n_pair,
            "pearson_r_pancancer": clean_zero(r_p, 4),
            "pearson_p_pancancer": float(p_p),
            "spearman_rho_pancancer": clean_zero(r_s, 4),
            "median_chronos_erbb3_dep": clean_zero(dep_chr.median(), 4),
            "median_chronos_her2_erbb3_dep": clean_zero(her2_chr.median(), 4) if len(her2_chr) else None,
            "median_chronos_non_dep": clean_zero(non_chr.median(), 4),
            "mwu_p_dep_vs_nondep": float(p_mwu) if pd.notna(p_mwu) else np.nan,
            "median_expr_erbb3_dep": clean_zero(dep_ex.median(), 4) if len(dep_ex) else None,
            "median_expr_her2_erbb3_dep": clean_zero(her2_ex.median(), 4) if len(her2_ex) else None,
            "median_expr_pancancer": clean_zero(all_ex.median(), 4) if len(all_ex) else None,
            "pct_expressed_tpm1_in_dep": clean_zero(100.0 * (dep_ex >= 1.0).mean(), 1) if len(dep_ex) else None,
        })
    codep_df = pd.DataFrame(codep_rows)
    _, q_p, _, _ = multipletests(codep_df["pearson_p_pancancer"].values, method="fdr_bh")
    codep_df["pearson_bh_fdr_q"] = q_p
    valid_m = codep_df["mwu_p_dep_vs_nondep"].notna()
    codep_df["mwu_bh_fdr_q"] = np.nan
    _, q_m, _, _ = multipletests(codep_df.loc[valid_m, "mwu_p_dep_vs_nondep"].values, method="fdr_bh")
    codep_df.loc[valid_m, "mwu_bh_fdr_q"] = q_m
    codep_df = codep_df.sort_values("pearson_r_pancancer", ascending=False)
    codep_df.to_csv(BASE_DIR / "depmap_erbb3_codependencies.csv", index=False)

    # Genome-wide rank of ERBB2, GRHL2, SPDEF, GRB7, PIK3CA, FOXA1 among all 18,443 genes
    eff_dedup = eff_full.loc[dedup["ModelID"]]
    gw_corrs = eff_dedup.corrwith(eff_dedup[erbb3_col]).dropna().sort_values(ascending=False)
    top15_gw = [(str(k).split(" ")[0], round(float(v), 4)) for k, v in gw_corrs.iloc[1:16].items()]

    # 6. Broad PRISM 24Q2 chemical viability benchmark (strictly separating REP.PRIMARY vs REP.1M)
    dedup_idx = dedup.set_index("ModelID")
    prism_rows: list[dict[str, Any]] = []
    for drug_name, brd_id, screen_name, moa_class in PRISM_ERBB3_PANEL:
        if brd_id not in prism_mat.index:
            continue
        vals = prism_mat.loc[brd_id].reindex(dedup_idx.index).dropna()
        sub_m = dedup_idx.loc[vals.index]
        dep_mask = sub_m["ERBB3"] < -0.5
        her2_dep_mask = dep_mask & (sub_m["driver_class"] == "HER2_Amplified_or_High")
        nonher2_dep_mask = dep_mask & (sub_m["driver_class"] != "HER2_Amplified_or_High")
        non_mask = ~dep_mask

        v_dep = vals[dep_mask]
        v_h2 = vals[her2_dep_mask]
        v_nh2 = vals[nonher2_dep_mask]
        v_non = vals[non_mask]

        r_e3, p_e3 = stats.pearsonr(vals, sub_m["ERBB3"])
        r_e2, _ = stats.pearsonr(vals, sub_m["ERBB2"])
        _, p_mwu = stats.mannwhitneyu(v_dep, v_non, alternative="two-sided")
        _, p_h2_vs_nh2 = stats.mannwhitneyu(v_h2, v_nh2, alternative="two-sided") if len(v_h2) >= 3 and len(v_nh2) >= 3 else (np.nan, np.nan)

        prism_rows.append({
            "drug_name": drug_name,
            "broad_id": brd_id,
            "prism_screen": screen_name,
            "moa_class": moa_class,
            "n_total_unique_donors": int(len(vals)),
            "n_erbb3_dep": int(len(v_dep)),
            "median_viability_log2fc_erbb3_dep": clean_zero(v_dep.median(), 4),
            "pct_viability_lt_neg1_erbb3_dep": clean_zero(100.0 * (v_dep < -1.0).mean(), 2),
            "n_her2_erbb3_dep": int(len(v_h2)),
            "median_viability_log2fc_her2_erbb3_dep": clean_zero(v_h2.median(), 4) if len(v_h2) else None,
            "pct_viability_lt_neg1_her2_erbb3_dep": clean_zero(100.0 * (v_h2 < -1.0).mean(), 2) if len(v_h2) else None,
            "n_nonher2_erbb3_dep": int(len(v_nh2)),
            "median_viability_log2fc_nonher2_erbb3_dep": clean_zero(v_nh2.median(), 4) if len(v_nh2) else None,
            "pct_viability_lt_neg1_nonher2_erbb3_dep": clean_zero(100.0 * (v_nh2 < -1.0).mean(), 2) if len(v_nh2) else None,
            "n_non_dep": int(len(v_non)),
            "median_viability_log2fc_non_dep": clean_zero(v_non.median(), 4),
            "pct_viability_lt_neg1_non_dep": clean_zero(100.0 * (v_non < -1.0).mean(), 2),
            "pearson_r_with_erbb3_chronos": clean_zero(r_e3, 4),
            "pearson_r_with_erbb2_chronos": clean_zero(r_e2, 4),
            "mwu_p_dep_vs_nondep": float(p_mwu),
            "mwu_p_her2dep_vs_nonher2dep": float(p_h2_vs_nh2) if pd.notna(p_h2_vs_nh2) else np.nan,
        })

    prism_df = pd.DataFrame(prism_rows)
    _, q_pr, _, _ = multipletests(prism_df["mwu_p_dep_vs_nondep"].values, method="fdr_bh")
    prism_df["bh_fdr_q_dep_vs_nondep"] = q_pr
    prism_df.to_csv(BASE_DIR / "depmap_erbb3_prism_drug_audit.csv", index=False)

    # Save audit metadata JSON in .cache
    meta = {
        "opentargets_release": ot_release_label,
        "opentargets_checksum_verified": ot_sha_match,
        "opentargets_sha256": ot_sha256,
        "opentargets_tissues": len(ot_rows),
        "opentargets_total_tissue_screens": ot_total_screens,
        "opentargets_essential_tissue_screens_lt_neg05": ot_ess_screens,
        "opentargets_unique_models": len(ot_models),
        "opentargets_unique_essential_lt_neg05": sum(1 for d in ot_models.values() if d["ot_chronos"] < -0.5),
        "depmap_24q4_total_models": int(len(master)),
        "depmap_24q4_unique_donors": int(len(dedup)),
        "depmap_24q4_duplicate_patient_ids": int(len(dup_all_pids)),
        "depmap_24q4_essential_all": int((master["ERBB3"] < -0.5).sum()),
        "depmap_24q4_essential_unique_donors": int((dedup["ERBB3"] < -0.5).sum()),
        "sgrna_total_spacers": int(len(sgrna_df)),
        "sgrna_upstream_tm_helix": int(sgrna_df["upstream_of_tm_helix"].sum()),
        "sgrna_upstream_pseudokinase": int(sgrna_df["upstream_of_pseudokinase"].sum()),
        "genomewide_top15_codependencies": top15_gw,
    }
    (CACHE_DIR / "depmap_erbb3_meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    print("=== Pillar 1 ERBB3 DepMap/PRISM Summary ===")
    print(json.dumps(meta, indent=2))
    print("\n--- PRISM 24Q2 HER2+ vs non-HER2 ERBB3-dependent viability ---")
    print(prism_df[[
        "drug_name", "prism_screen", "n_her2_erbb3_dep", "median_viability_log2fc_her2_erbb3_dep",
        "pct_viability_lt_neg1_her2_erbb3_dep", "n_nonher2_erbb3_dep",
        "median_viability_log2fc_nonher2_erbb3_dep", "pct_viability_lt_neg1_nonher2_erbb3_dep",
        "pct_viability_lt_neg1_non_dep", "bh_fdr_q_dep_vs_nondep",
    ]].to_string(index=False))
    print("\n--- E3 Ligases in ERBB3-Dependent Donors ---")
    print(codep_df[codep_df["gene"].isin(["CRBN", "VHL", "DCAF16", "RNF43", "ZNRF3", "RNF128"])][[
        "gene", "pathway_role", "median_chronos_erbb3_dep", "median_expr_erbb3_dep", "median_expr_her2_erbb3_dep", "pct_expressed_tpm1_in_dep"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
