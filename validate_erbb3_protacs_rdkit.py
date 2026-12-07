#!/usr/bin/env python3
"""Pillar 5: Offline RDKit ERBB3 Pseudokinase PROTAC Blueprints, AbbVie MPS / hERG Audit,
and 16 Automated Cheminformatics & Exact-Warhead-Connectivity Unit Tests.

Benchmarks:
  1. 8 clinical / tool HER-family & ERBB3 inhibitors (bosutinib [PDB 6OP9 DB8], lapatinib,
     neratinib, afatinib, tucatinib, poziotinib, osimertinib, and Gray-lab covalent Cys721
     HER3 pseudokinase binder TX1-85-1 [CID 78243752, Xie et al., Nat Chem Biol 2014,
     PMID: 25326665]) with external PubChem/RCSB InChIKey lock.
  2. 1 published experimental ERBB3 small-molecule degrader benchmark:
     - TX2-121-1 (covalent Cys721 adamantane hydrophobic-tag HER3 degrader, Xie et al.,
       Nat Chem Biol 2014, PMID: 25326665; PubChem CID 78243759).
  3. 6 strictly untested, stereochemically explicit computational ERBB3 pseudokinase PROTAC
     blueprints (ERBB3-DEG-1..6, framed strictly as untested computational hypotheses):
     - Series A (ERBB3-DEG-1..3): Reversible ATP-pocket bosutinib warhead anchored to the
       crystallized 6OP9 DB8 solvent-front piperazine NBI exit (10.94 A clearance at +6.0 A)
       paired with C4-(S)-lenalidomide (CRBN), C4-(S)-4-oxy-lenalidomide (CRBN), and authentic
       unmethylated N-benzyl CH2 (S,2S,4R)-VH032 (VHL, CID 77232228). Preserves catalytic
       turnover while explicitly flagging SRC/ABL/EGFR off-target kinome selectivity liabilities.
     - Series B (ERBB3-DEG-4..6): Covalent beta3-strand Cys721 (precursor Cys740) pyrazolo[3,4-d]
       pyrimidine acrylamide warhead (achiral 4-piperidinyl TX2-121-1 core, modeled by structural
       analogy to 6OP9 since no TX1-85-1 crystal is deposited in RCSB PDB) paired with
       C4-(S)-lenalidomide, C4-(S)-4-oxy-lenalidomide, and (S,2S,4R)-VH032. Achieves unique
       Cys721 HER3 selectivity at the mechanistic trade-off of stoichiometric (non-catalytic)
       covalent target engagement.

Includes 16 automated unit & negative-control tests (0 PAINS, 0 unassigned stereocenters,
0 2D bond crossings, exact warhead connectivity lock, regioisomer/epimer/racemic/valence/PAINS/
short-linker negative controls).

100% offline & deterministic.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdCIPLabeler, rdCoordGen, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Clinical, Tool & Published Degrader Benchmarks (PubChem / RCSB InChIKey Locked)
# ---------------------------------------------------------------------------
BENCHMARKS: list[dict[str, Any]] = [
    {
        "compound_id": "Bosutinib",
        "status_source": "BOSULIF (FDA 2012; PDB 6OP9 DB8 HER3 PKD; CID 5328940)",
        "category": "Crystallized_HER3_PKD_Binder",
        "warhead_mode": "Reversible_ATP",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "UBPYILGKFZZVDX-UHFFFAOYSA-N",
        "smiles": "CN1CCN(CC1)CCCOC2=C(C=C3C(=C2)N=CC(=C3NC4=CC(=C(C=C4Cl)Cl)OC)C#N)OC",
        "max_basic_pka_est": 8.0,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Lapatinib",
        "status_source": "TYKERB (FDA 2007; Dual EGFR/HER2 TKI; CID 208908)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Reversible_ATP",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "BCFGMOOMADDAQU-UHFFFAOYSA-N",
        "smiles": "CS(=O)(=O)CCNCC1=CC=C(O1)C2=CC3=C(C=C2)N=CN=C3NC4=CC(=C(C=C4)OCC5=CC(=CC=C5)F)Cl",
        "max_basic_pka_est": 7.2,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Neratinib",
        "status_source": "NERLYNX (FDA 2017; Irreversible Pan-HER TKI; CID 9915743)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Covalent_PanHER",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "JWNPDZNEKVCWMY-VQHVLOKHSA-N",
        "smiles": "CCOC1=C(C=C2C(=C1)N=CC(=C2NC3=CC(=C(C=C3)OCC4=CC=CC=N4)Cl)C#N)NC(=O)/C=C/CN(C)C",
        "max_basic_pka_est": 7.7,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Afatinib",
        "status_source": "GILOTRIF (FDA 2013; Irreversible Pan-HER TKI; CID 10184653)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Covalent_PanHER",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "ULXXDDBFHOBEHA-CWDCEQMOSA-N",
        "smiles": "CN(C)C/C=C/C(=O)NC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC(=C(C=C3)F)Cl)O[C@H]4CCOC4",
        "max_basic_pka_est": 8.2,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Tucatinib",
        "status_source": "TUKYSA (FDA 2020; HER2-Selective TKI; CID 51039094)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Reversible_HER2",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "SDEAXTCZPQIFQM-UHFFFAOYSA-N",
        "smiles": "CC1=C(C=CC(=C1)NC2=NC=NC3=C2C=C(C=C3)NC4=NC(CO4)(C)C)OC5=CC6=NC=NN6C=C5",
        "max_basic_pka_est": 5.3,
        "basn_ph74": 0,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Poziotinib",
        "status_source": "Phase 3 Pan-HER TKI (CID 25127713)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Covalent_PanHER",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "LPFWVDIFUFFKJU-UHFFFAOYSA-N",
        "smiles": "COC1=C(C=C2C(=C1)N=CN=C2NC3=C(C(=C(C=C3)Cl)Cl)F)OC4CCN(CC4)C(=O)C=C",
        "max_basic_pka_est": 4.9,
        "basn_ph74": 0,
        "covalent_cys721": False,
    },
    {
        "compound_id": "Osimertinib",
        "status_source": "TAGRISSO (FDA 2015; 3rd-Gen EGFR TKI; CID 71496458)",
        "category": "Clinical_HER_TKI",
        "warhead_mode": "Covalent_EGFR",
        "e3_ligase": "None (TKI)",
        "expected_inchikey": "DUYJMQONPNNFPI-UHFFFAOYSA-N",
        "smiles": "CN1C=C(C2=CC=CC=C21)C3=NC(=NC=C3)NC4=C(C=C(C(=C4)NC(=O)C=C)N(C)CCN(C)C)OC",
        "max_basic_pka_est": 9.0,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "TX1-85-1",
        "status_source": "Xie et al. Nat Chem Biol 2014 (PMID:25326665; CID 78243752)",
        "category": "Published_Covalent_HER3_Binder",
        "warhead_mode": "Covalent_Cys721",
        "e3_ligase": "None (Covalent Probe)",
        "expected_inchikey": "FYICDSWKKFSYOM-UHFFFAOYSA-N",
        "smiles": "CC(=O)N1CCN(CC1)C2CCC(CC2)N3C4=NC=NC(=C4C(=N3)C5=CC(=C(C=C5)OC6=CC=CC=C6)NC(=O)C=C)N",
        "max_basic_pka_est": 7.6,
        "basn_ph74": 1,
        "covalent_cys721": True,
    },
    {
        "compound_id": "TX2-121-1 (Published Ref)",
        "status_source": "Xie et al. Nat Chem Biol 2014 (PMID:25326665; CID 78243759)",
        "category": "Published_HER3_HyT_Degrader",
        "warhead_mode": "Covalent_Cys721",
        "e3_ligase": "Adamantane HyT (HSP70/CHIP)",
        "expected_inchikey": "GKJWHLDKQULMHJ-PZMWFESPSA-N",
        "smiles": "C[C@H](CCC12CC3CC(C1)CC(C3)C2)C(=O)NCCN4CCC(CC4)N5C6=NC=NC(=C6C(=N5)C7=CC(=C(C=C7)OC8=CC=CC=C8)NC(=O)C=C)N",
        "max_basic_pka_est": 8.4,
        "basn_ph74": 1,
        "covalent_cys721": True,
    },
]

# ---------------------------------------------------------------------------
# 2. Exact Crystallized / Published Warhead Cores & Authentic E3 Recruiters
# ---------------------------------------------------------------------------
# [*] marks the exact solvent-front linker attachment atom
WARHEAD_FRAGS = {
    # PDB 6OP9 DB8 Bosutinib: NBI (N4-piperazine exit replacing methyl CAO; +6 A clearance = 10.94 A)
    "bosutinib": "[*]N1CCN(CCCOC2=C(C=C3C(=C2)N=CC(=C3NC4=CC(=C(C=C4Cl)Cl)OC)C#N)OC)CC1",
    # TX2-121-1 (CID 78243759) achiral 4-piperidinyl Cys721-covalent core: N-piperidine exit
    "tx2_cys721": "[*]N1CCC(CC1)N2C3=NC=NC(=C3C(=N2)C4=CC(=C(C=C4)OC5=CC=CC=C5)NC(=O)C=C)N",
}

PARENT_WARHEAD_SMILES = {
    "bosutinib": BENCHMARKS[0]["smiles"],
    "tx2_cys721": BENCHMARKS[8]["smiles"],
}

E3_FRAGS = {
    "CRBN_C4_S_lena_NH": "O=C1CC[C@H](N2Cc3c(cccc3C2=O)N[*])C(=O)N1",
    "CRBN_C4_S_lena_O":  "O=C1CC[C@H](N2Cc3c(cccc3C2=O)O[*])C(=O)N1",
    # Terminate uniformly at the E3 recruiter amine N so linker_atoms counts exact span from warhead N to E3 N/O
    "VHL_VH032":         "[*]N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc2ccc(cc2)c3scnc3C)C(C)(C)C",
}

VH032_PUBCHEM_CID = "PubChem:77232228"
VH032_PUBCHEM_INCHIKEY = "GFVIEZBZIUKYOG-SVFBPWRDSA-N"
VH032_BENZYL_CH2_SMARTS = "[CX3](=[OX1])[NX3H1][CH1](C(C)(C)C)[CX3](=[OX1])[NX3]1[CH2][CH1]([OX2H1])[CH2][CH1]1[CX3](=[OX1])[NX3H1][CH2]c2ccc(cc2)c3scnc3C"
C4_LENALIDOMIDE_SMARTS = "[!#1]-c1cccc2c1CN([C@H]3CCC(=O)NC3=O)C2=O"

# ---------------------------------------------------------------------------
# 3. Six Strictly Untested Computational ERBB3 Pseudokinase PROTAC Blueprints
# ---------------------------------------------------------------------------
PROTAC_DESIGNS: list[dict[str, Any]] = [
    {
        "compound_id": "ERBB3-DEG-1",
        "warhead_key": "bosutinib",
        "e3_key": "CRBN_C4_S_lena_NH",
        "warhead_mode": "Reversible_ATP",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "crystal_anchor": "PDB 6OP9 DB8 NBI piperazine exit (10.94 A clearance at +6 A)",
        "linker_desc": "6-atom hexanoyl-amide (untested reversible ATP-site hypothesis; BasN=1)",
        "smiles": "COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(CCCCCC(=O)Nc5cccc6c5CN([C@H]7CCC(=O)NC7=O)C6=O)CC4)c(OC)cc23)c(Cl)cc1Cl",
        "max_basic_pka_est": 7.6,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "ERBB3-DEG-2",
        "warhead_key": "bosutinib",
        "e3_key": "VHL_VH032",
        "warhead_mode": "Reversible_ATP",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "crystal_anchor": "PDB 6OP9 DB8 NBI piperazine exit (10.94 A clearance at +6 A)",
        "linker_desc": "7-atom heptanoyl-amide (6 CH2 + C=O; untested reversible VHL hypothesis; bRo5 solubility/permeability liability)",
        "smiles": "COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(CCCCCCC(=O)N[C@H](C(=O)N5C[C@H](O)C[C@H]5C(=O)NCc5ccc(-c6scnc6C)cc5)C(C)(C)C)CC4)c(OC)cc23)c(Cl)cc1Cl",
        "max_basic_pka_est": 7.6,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "ERBB3-DEG-3",
        "warhead_key": "bosutinib",
        "e3_key": "CRBN_C4_S_lena_O",
        "warhead_mode": "Reversible_ATP",
        "e3_ligase": "CRBN (C4-(S)-4-Oxy-Lenalidomide)",
        "crystal_anchor": "PDB 6OP9 DB8 NBI piperazine exit (10.94 A clearance at +6 A)",
        "linker_desc": "5-atom pentyloxy-ether (compact, fewer HBD/Rot, lower MPS)",
        "smiles": "COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(CCCCCOc5cccc6c5CN([C@H]7CCC(=O)NC7=O)C6=O)CC4)c(OC)cc23)c(Cl)cc1Cl",
        "max_basic_pka_est": 7.8,
        "basn_ph74": 1,
        "covalent_cys721": False,
    },
    {
        "compound_id": "ERBB3-DEG-4",
        "warhead_key": "tx2_cys721",
        "e3_key": "CRBN_C4_S_lena_NH",
        "warhead_mode": "Covalent_Cys721",
        "e3_ligase": "CRBN (C4-(S)-Lenalidomide)",
        "crystal_anchor": "TX2-121-1 N4-piperidine exit (modeled by 6OP9 analogy; no TX1-85-1 crystal)",
        "linker_desc": "6-atom hexanoyl-amide (untested covalent acrylamide hypothesis; BasN=1)",
        "smiles": "C=CC(=O)Nc1cc(-c2nn(C3CCN(CCCCCC(=O)Nc4cccc5c4CN([C@H]6CCC(=O)NC6=O)C5=O)CC3)c3ncnc(N)c23)ccc1Oc1ccccc1",
        "max_basic_pka_est": 7.8,
        "basn_ph74": 1,
        "covalent_cys721": True,
    },
    {
        "compound_id": "ERBB3-DEG-5",
        "warhead_key": "tx2_cys721",
        "e3_key": "VHL_VH032",
        "warhead_mode": "Covalent_Cys721",
        "e3_ligase": "VHL ((S,2S,4R)-VH032)",
        "crystal_anchor": "TX2-121-1 N4-piperidine exit (modeled by 6OP9 analogy; no TX1-85-1 crystal)",
        "linker_desc": "7-atom heptanoyl-amide (6 CH2 + C=O; untested covalent VHL hypothesis; extreme TPSA/cLogP liability)",
        "smiles": "C=CC(=O)Nc1cc(-c2nn(C3CCN(CCCCCCC(=O)N[C@H](C(=O)N4C[C@H](O)C[C@H]4C(=O)NCc4ccc(-c5scnc5C)cc4)C(C)(C)C)CC3)c3ncnc(N)c23)ccc1Oc1ccccc1",
        "max_basic_pka_est": 7.8,
        "basn_ph74": 1,
        "covalent_cys721": True,
    },
    {
        "compound_id": "ERBB3-DEG-6",
        "warhead_key": "tx2_cys721",
        "e3_key": "CRBN_C4_S_lena_O",
        "warhead_mode": "Covalent_Cys721",
        "e3_ligase": "CRBN (C4-(S)-4-Oxy-Lenalidomide)",
        "crystal_anchor": "TX2-121-1 N4-piperidine exit (modeled by 6OP9 analogy; no TX1-85-1 crystal)",
        "linker_desc": "5-atom pentyloxy-ether (untested compact covalent acrylamide CRBN hypothesis; lowest MPS)",
        "smiles": "C=CC(=O)Nc1cc(-c2nn(C3CCN(CCCCCOc4cccc5c4CN([C@H]6CCC(=O)NC6=O)C5=O)CC3)c3ncnc(N)c23)ccc1Oc1ccccc1",
        "max_basic_pka_est": 8.0,
        "basn_ph74": 1,
        "covalent_cys721": True,
    },
]


# ---------------------------------------------------------------------------
# 4. Physicochemical, AbbVie MPS, PAINS/Brenk & Stereo/Connectivity Helpers
# ---------------------------------------------------------------------------
def build_alert_catalogs():
    p_pains = FilterCatalog.FilterCatalogParams()
    p_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(p_pains)

    p_brenk = FilterCatalog.FilterCatalogParams()
    p_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(p_brenk)

    extra_smarts = [
        ("acyl_halide", "[CX3](=[OX1])[F,Cl,Br,I]"),
        ("hemiaminal_NCO", "[NX3;H2,H1,H0;!$(NC=O)]-[CX4;H2,H1]-[OX2;H1]"),
        ("allene", "[CX2]=[CX2]=[CX2]"),
    ]
    extra_mols = [(nm, Chem.MolFromSmarts(sm)) for nm, sm in extra_smarts]
    return pains_cat, brenk_cat, extra_mols


PAINS_CAT, BRENK_CAT, EXTRA_ALERTS = build_alert_catalogs()


def check_pains_and_reactive(mol: Chem.Mol) -> list[str]:
    hits = [entry.GetDescription() for entry in PAINS_CAT.GetMatches(mol)]
    for nm, pat in EXTRA_ALERTS:
        if mol.HasSubstructMatch(pat):
            hits.append(nm)
    return hits


def check_brenk(mol: Chem.Mol) -> list[str]:
    return sorted({entry.GetDescription() for entry in BRENK_CAT.GetMatches(mol)})


def abbvie_mps(clogd74: float, nar: int, nrot: int) -> float:
    """AbbVie Multi-Parameter Score (DeGoey et al., J. Med. Chem. 2018, PMID: 28926247)."""
    return round(abs(clogd74 - 3.0) + float(nar) + float(nrot), 2)


def est_clogd74(clogp: float, max_basic_pka: float, basn: int) -> float:
    if basn == 0 or max_basic_pka < 6.0:
        return round(clogp, 2)
    return round(clogp - math.log10(1.0 + 10.0 ** (max_basic_pka - 7.4)), 2)


def check_cip_and_unassigned(mol: Chem.Mol) -> tuple[list[tuple[int, str]], list[int]]:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    chiral = Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)
    assigned = [(idx, lbl) for idx, lbl in chiral if lbl in ("R", "S")]
    unassigned = [idx for idx, lbl in chiral if lbl == "?"]
    return assigned, unassigned


def check_c4_s_lenalidomide(mol: Chem.Mol) -> bool:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    pat_c4 = Chem.MolFromSmarts(C4_LENALIDOMIDE_SMARTS)
    matches = m.GetSubstructMatches(pat_c4, useChirality=True, uniquify=False)
    for match in matches:
        glut_atom = m.GetAtomWithIdx(match[9])
        if glut_atom.HasProp("_CIPCode") and glut_atom.GetProp("_CIPCode") == "S":
            return True
    return False


def check_vh032_stereo(mol: Chem.Mol) -> bool:
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(m)
    pat = Chem.MolFromSmarts(VH032_BENZYL_CH2_SMARTS)
    matches = m.GetSubstructMatches(pat, uniquify=False)
    for match in matches:
        cips = [
            m.GetAtomWithIdx(match[qi]).GetProp("_CIPCode") if m.GetAtomWithIdx(match[qi]).HasProp("_CIPCode") else "?"
            for qi in (3, 12, 15)
        ]
        if cips == ["S", "R", "S"]:
            return True
    return False


def strip_dummy_and_anchor(frag_smi: str) -> tuple[Chem.Mol, int]:
    fm = Chem.MolFromSmiles(frag_smi)
    assert fm is not None, f"Invalid fragment SMILES: {frag_smi}"
    dummy_idx = [a.GetIdx() for a in fm.GetAtoms() if a.GetAtomicNum() == 0][0]
    nbr_idx = fm.GetAtomWithIdx(dummy_idx).GetNeighbors()[0].GetIdx()
    rw = Chem.RWMol(fm)
    rw.RemoveAtom(dummy_idx)
    new_anchor = nbr_idx - (1 if dummy_idx < nbr_idx else 0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return out, new_anchor


def verify_exact_warhead_connectivity(protac_mol: Chem.Mol, warhead_key: str) -> bool:
    parent_mol = Chem.MolFromSmiles(PARENT_WARHEAD_SMILES[warhead_key])
    w_core, w_anc = strip_dummy_and_anchor(WARHEAD_FRAGS[warhead_key])
    if not parent_mol.HasSubstructMatch(w_core, useChirality=True):
        return False
    matches = protac_mol.GetSubstructMatches(w_core, useChirality=True, uniquify=False)
    if not matches:
        return False
    core_anc_deg = w_core.GetAtomWithIdx(w_anc).GetDegree()
    for m in matches:
        if protac_mol.GetAtomWithIdx(m[w_anc]).GetDegree() == core_anc_deg + 1:
            return True
    return False


def compute_shortest_linker_atoms(mol: Chem.Mol, warhead_frag_smi: str, e3_frag_smi: str) -> int:
    w_core, w_anc = strip_dummy_and_anchor(warhead_frag_smi)
    e_core, e_anc = strip_dummy_and_anchor(e3_frag_smi)
    wm = mol.GetSubstructMatch(w_core, useChirality=True)
    em = mol.GetSubstructMatch(e_core, useChirality=True)
    if not wm or not em:
        return -1
    path = Chem.rdmolops.GetShortestPath(mol, wm[w_anc], em[e_anc])
    return max(0, len(path) - 2)


def count_2d_bond_crossings(mol: Chem.Mol) -> int:
    m = Chem.Mol(mol)
    rdCoordGen.AddCoords(m)
    conf = m.GetConformer()
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]

    def ccw(ax, ay, bx, by, cx, cy):
        return (cy - ay) * (bx - ax) > (by - ay) * (cx - ax)

    def seg_cross(p1, p2, p3, p4):
        return (ccw(*p1, *p3, *p4) != ccw(*p2, *p3, *p4)) and (ccw(*p1, *p2, *p3) != ccw(*p1, *p2, *p4))

    crossings = 0
    for i in range(len(bonds)):
        a1, a2 = bonds[i]
        p1 = (conf.GetAtomPosition(a1).x, conf.GetAtomPosition(a1).y)
        p2 = (conf.GetAtomPosition(a2).x, conf.GetAtomPosition(a2).y)
        for j in range(i + 1, len(bonds)):
            b1, b2 = bonds[j]
            if len({a1, a2, b1, b2}) < 4:
                continue
            p3 = (conf.GetAtomPosition(b1).x, conf.GetAtomPosition(b1).y)
            p4 = (conf.GetAtomPosition(b2).x, conf.GetAtomPosition(b2).y)
            if seg_cross(p1, p2, p3, p4):
                crossings += 1
    return crossings


def compute_row(spec: dict[str, Any], is_protac: bool = False) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(spec["smiles"])
    assert mol is not None, f"Failed to parse SMILES for {spec['compound_id']}"
    Chem.SanitizeMol(mol)
    canon_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ik = MolToInchiKey(mol)
    if "expected_inchikey" in spec:
        assert ik == spec["expected_inchikey"], f"InChIKey mismatch for {spec['compound_id']}: {ik} != {spec['expected_inchikey']}"

    mw = round(Descriptors.MolWt(mol), 2)
    clogp = round(Descriptors.MolLogP(mol), 2)
    clogd = est_clogd74(clogp, spec["max_basic_pka_est"], spec["basn_ph74"])
    tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    nrot = int(Lipinski.NumRotatableBonds(mol))
    nar = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
    qed_v = round(QED.qed(mol), 3)
    mps = abbvie_mps(clogd, nar, nrot)

    pains = check_pains_and_reactive(mol)
    brenk = check_brenk(mol)
    assigned_chiral, unassigned_chiral = check_cip_and_unassigned(mol)

    # Heuristic hERG risk tier combining basic amine + lipophilicity
    if spec["basn_ph74"] >= 1 and clogp >= 5.0:
        herg_tier = "Elevated (BasN>=1, cLogP>=5.0)"
    elif spec["basn_ph74"] >= 1 and clogp >= 3.5:
        herg_tier = "Moderate (BasN>=1, cLogP 3.5-5.0)"
    else:
        herg_tier = "Lower (Neutral or cLogP<3.5)"

    linker_atoms = None
    crossings = 0
    warhead_ok = None
    e3_ok = None
    if is_protac:
        linker_atoms = compute_shortest_linker_atoms(mol, WARHEAD_FRAGS[spec["warhead_key"]], E3_FRAGS[spec["e3_key"]])
        crossings = count_2d_bond_crossings(mol)
        warhead_ok = verify_exact_warhead_connectivity(mol, spec["warhead_key"])
        e3_ok = check_vh032_stereo(mol) if spec["e3_key"] == "VHL_VH032" else check_c4_s_lenalidomide(mol)

    return {
        "compound_id": spec["compound_id"],
        "status_source": spec.get("status_source", "Untested Computational PROTAC Blueprint"),
        "category": spec.get("category", "Untested_ERBB3_PROTAC_Blueprint"),
        "warhead_mode": spec["warhead_mode"],
        "e3_ligase": spec["e3_ligase"],
        "crystal_anchor": spec.get("crystal_anchor", "Reference"),
        "linker_desc": spec.get("linker_desc", "NA"),
        "linker_atoms": linker_atoms,
        "covalent_cys721": spec["covalent_cys721"],
        "mw": mw,
        "clogp": clogp,
        "max_basic_pka_est": spec["max_basic_pka_est"],
        "pka_source": "Literature/heuristic basic-amine estimate (manual, not RDKit-computed)",
        "clogd74_est": clogd,
        "tpsa": tpsa,
        "hbd": hbd,
        "hba": hba,
        "nrot": nrot,
        "nar_rings": nar,
        "fsp3": fsp3,
        "qed": qed_v,
        "abbvie_mps": mps,
        "basn_ph74": spec["basn_ph74"],
        "herg_risk_tier": herg_tier,
        "pains_count": len(pains),
        "pains_alerts": ";".join(pains) if pains else "None",
        "brenk_count": len(brenk),
        "brenk_alerts": ";".join(brenk) if brenk else "None",
        "assigned_stereocenters": len(assigned_chiral),
        "unassigned_stereocenters": len(unassigned_chiral),
        "warhead_connectivity_ok": warhead_ok,
        "e3_stereo_ok": e3_ok,
        "bond_crossings_2d": crossings,
        "inchikey": ik,
        "canonical_smiles": canon_smi,
    }


def run_unit_tests(df: pd.DataFrame) -> dict[str, Any]:
    """Execute 16 automated RDKit unit & negative-control tests."""
    results: dict[str, bool] = {}
    protacs = df[df["category"] == "Untested_ERBB3_PROTAC_Blueprint"]
    bench = df[df["category"] != "Untested_ERBB3_PROTAC_Blueprint"]

    # T1: All 9 external benchmark InChIKeys match PubChem/RCSB verbatim
    results["T01_benchmark_inchikey_lock_9of9"] = len(bench) == 9
    # T2: All 6 computational PROTACs parse, sanitize, and have unique InChIKeys
    results["T02_six_unique_protac_inchikeys"] = len(protacs) == 6 and protacs["inchikey"].nunique() == 6
    # T3: Zero PAINS alerts across all 6 PROTACs
    results["T03_zero_pains_all_protacs"] = bool((protacs["pains_count"] == 0).all())
    # T4: Zero unassigned stereocenters across all 6 PROTACs
    results["T04_zero_unassigned_stereo_all_protacs"] = bool((protacs["unassigned_stereocenters"] == 0).all())
    # T5: Exact crystallized/published warhead connectivity lock on 6/6 PROTACs
    results["T05_exact_warhead_connectivity_6of6"] = bool(protacs["warhead_connectivity_ok"].all())
    # T6: Exact E3 stereochemistry (C4-(S)-lenalidomide & (S,2S,4R)-VH032) on 6/6 PROTACs
    results["T06_exact_e3_stereo_6of6"] = bool(protacs["e3_stereo_ok"].all())
    # T7: Authentic unmethylated VH032 CID 77232228 InChIKey lock
    vh032_free = Chem.MolFromSmiles("CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
    results["T07_vh032_cid77232228_inchikey_lock"] = MolToInchiKey(vh032_free) == VH032_PUBCHEM_INCHIKEY
    # T8: Zero 2D bond crossings on all 6 PROTACs
    results["T08_zero_2d_bond_crossings_6of6"] = bool((protacs["bond_crossings_2d"] == 0).all())
    # T9: Linker length >= 5 atoms on all 6 PROTACs (spanning >= 6 A steric clearance)
    results["T09_linker_length_ge5_6of6"] = bool((protacs["linker_atoms"] >= 5).all())
    # T10: Reversible Series A (DEG-1..3) has 0 Michael-acceptor Brenk flags while Covalent Series B (DEG-4..6) retains michael_acceptor
    rev_p = protacs[~protacs["covalent_cys721"]]
    cov_p = protacs[protacs["covalent_cys721"]]
    results["T10_covalent_vs_reversible_warhead_audit"] = (
        all("michael_acceptor" not in str(s).lower() for s in rev_p["brenk_alerts"])
        and all("michael_acceptor" in str(s).lower() for s in cov_p["brenk_alerts"])
    )
    # T11 (NegCtrl): Reject C5-regioisomer of lenalidomide
    c5_regio = Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3cc(NCCCCCC)ccc3C2=O)C(=O)N1")
    results["T11_negctrl_reject_c5_lenalidomide_regioisomer"] = not check_c4_s_lenalidomide(c5_regio)
    # T12 (NegCtrl): Reject C4-(R)-epimer of lenalidomide
    c4_epimer = Chem.MolFromSmiles("O=C1CC[C@@H](N2Cc3c(cccc3C2=O)NCCCCCC)C(=O)N1")
    results["T12_negctrl_reject_c4_R_lenalidomide_epimer"] = not check_c4_s_lenalidomide(c4_epimer)
    # T13 (NegCtrl): Reject racemic (unassigned) lenalidomide
    c4_rac = Chem.MolFromSmiles("O=C1CCC(N2Cc3c(cccc3C2=O)NCCCCCC)C(=O)N1")
    _, unass_rac = check_cip_and_unassigned(c4_rac)
    results["T13_negctrl_reject_racemic_lenalidomide"] = (len(unass_rac) > 0) and (not check_c4_s_lenalidomide(c4_rac))
    # T14 (NegCtrl): Reject methylated-benzyl VH032 and epimerized hydroxyproline VH032
    vh_me = Chem.MolFromSmiles("CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)N[C@@H](C)c1ccc(-c2scnc2C)cc1)C(C)(C)C")
    vh_epi = Chem.MolFromSmiles("CC(=O)N[C@H](C(=O)N1C[C@@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
    results["T14_negctrl_reject_methylated_and_epimer_vh032"] = (not check_vh032_stereo(vh_me)) and (not check_vh032_stereo(vh_epi))
    # T15 (NegCtrl): Detect PAINS rhodanine decoy and invalid pentavalent carbon SMILES
    pains_decoy = Chem.MolFromSmiles("O=C1NC(=S)S/C1=C/c1ccc(O)c(O)c1")
    bad_val = Chem.MolFromSmiles("C(C)(C)(C)(C)C")
    results["T15_negctrl_pains_and_valence_guard"] = (len(check_pains_and_reactive(pains_decoy)) > 0) and (bad_val is None)
    # T16 (NegCtrl): Detect overly short 2-atom linker failure (< 5 atoms)
    short_m = Chem.MolFromSmiles("COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCN(CC(=O)Nc5cccc6c5CN([C@H]7CCC(=O)NC7=O)C6=O)CC4)c(OC)cc23)c(Cl)cc1Cl")
    short_len = compute_shortest_linker_atoms(short_m, WARHEAD_FRAGS["bosutinib"], E3_FRAGS["CRBN_C4_S_lena_NH"])
    results["T16_negctrl_detect_short_linker_lt5"] = 0 <= short_len < 5

    failed = [k for k, v in results.items() if not v]
    assert not failed, f"RDKit unit tests failed: {failed}"
    return {"passed": len(results), "total": len(results), "all_passed": True, "tests": results}


def main() -> None:
    rows = [compute_row(b, is_protac=False) for b in BENCHMARKS]
    rows.extend(compute_row(p, is_protac=True) for p in PROTAC_DESIGNS)
    df = pd.DataFrame(rows)
    df.to_csv(BASE_DIR / "erbb3_protac_candidates.csv", index=False)

    ut = run_unit_tests(df)
    (CACHE_DIR / "protac_unit_tests.json").write_text(json.dumps(ut, indent=2) + "\n", encoding="utf-8")

    print(f"=== Pillar 5 RDKit Validation: {ut['passed']}/{ut['total']} Unit Tests PASSED ===")
    print(df[[
        "compound_id", "warhead_mode", "e3_ligase", "linker_atoms",
        "mw", "clogp", "clogd74_est", "tpsa", "hbd", "nrot", "nar_rings", "abbvie_mps",
        "pains_count", "brenk_alerts", "bond_crossings_2d",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
