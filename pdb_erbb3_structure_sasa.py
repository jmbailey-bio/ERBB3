#!/usr/bin/env python3
"""Pillar 4: Nineteen-Structure Dual-Compartment (Extracellular Heterodimer/Antibody +
Intracellular Pseudokinase) 3D Atlas of Human ERBB3 (UniProt P21860) & Biological-Assembly
Versus External-Lattice 160-Point Fibonacci Shrake-Rupley SASA Audit.

Computes directly from 19 experimental human RCSB PDB mmCIF structures (15 X-ray crystallography
and 4 single-particle cryo-EM complexes spanning 2002-2025):
  A. Intracellular Pseudokinase Domain (6 X-ray structures: 6OP9 bosutinib/DB8, 3KEX & 3LMG
     AMP-PNP, and 4RIW/4RIX[Q790R=precursor Q809R]/4RIY[E909G=precursor E928G] EGFR-HER3
     asymmetric heterodimers):
     1. Programmatic sequence alignment to canonical full-length UniProt P21860 (1,342 aa;
        19-aa signal peptide, mature Ser20 = residue 1), explicitly reporting BOTH mature
        crystallographic numbering (Cys721, Lys723, His740, Gln790, Asn815, Asp833, Glu909)
        and full-length precursor HGVS numbering (+19: Cys740, Lys742, His759, Gln809, Asn834,
        Asp852, Glu928).
     2. Quantitative catalytic-triad divergence (His740 replacing alphaC-helix Glu; Asn815
        replacing catalytic HRD Asp) and Cys721 SG covalent accessibility (3.67 A to 6OP9 DB8).
     3. Explicit 160-point Fibonacci Shrake-Rupley SASA (1.40 A probe, occ > 0.0) on deposited
        Biological Assembly 1 (gemmi.make_assembly retaining all assembly polymer chains and
        non-water constituents) vs strictly external crystallographic lattice mates (excluding
        any atom already present in BioAssembly 1 within 0.05 A).
     4. +6.0 A steric-clearance exit-vector verification from the exact solvent-front linker
        attachment atom (6OP9 DB8 piperazine NBI and Cys721 SG channel) and resolved-NZ
        (occ > 0.0) surface-lysine mapping (BioAssembly-1 SC SASA >= 40 A^2) within 10-25 A
        and <= 30 A, contrasting monomer 6OP9 against EGFR-bound asymmetric dimers 4RIW/4RIX/4RIY.
  B. Extracellular Ectodomain (ECD) Heterodimers & Clinical Antibodies (13 structures: tethered
     1M6B & 6KBI; cryo-EM HER2-HER3-NRG1b heterodimers 7MN5, 7MN6[HER2 S310F], 7MN8[+Trastuzumab];
     and 8 anti-HER3 Fab epitopes: 5O4O [MF3178 = zenocutuzumab HER3 arm], 3P11 [duligotuzumab],
     4LEO [lumretuzumab], 4P59 [elgemtumab], 5CUS [CDX-3379], 7D85 [barecetamab], 8YRY [2025
     cryo-EM Hu3F8], and 9I1Q [2025 X-ray TK-huA3]):
     1. Exact BioAssembly-1 per-domain (Domains I-IV) buried epitope SASA (Delta-SASA =
        monomer ERBB3 - BioAssembly-1 complex) and external lattice packing Delta-SASA
        (explicitly 0 lattice mates for cryo-EM single-particle structures).
     2. Epitope overlap with oncogenic ECD hotspots (V104, A232, G284, D297, R475) and direct
        NRG1b / HER2 interface competition geometry.

100% portable: uses Path(__file__).resolve().parent and .cache/pdb/.
"""

from __future__ import annotations

import gzip
import math
import ssl
import time
import urllib.request
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

try:
    import certifi
    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except Exception:
    SSL_CTX = ssl.create_default_context()

VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "B": 1.92,
    "MG": 1.73, "ZN": 1.39, "CA": 1.97, "NA": 2.27, "K": 2.75,
}
PROBE_RADIUS = 1.40

# 19 experimental human ERBB3 (P21860) structures:
# (pdb_id, compartment, complex_label, partner_class, lig_ccd, release_year, construct_notes)
PKD_STRUCTURES = [
    ("6OP9", "Intracellular_PKD", "HER3 PKD + Bosutinib (DB8)", "Small-molecule ATP-site TKI (monomer)", "DB8", 2019, "HER3 PKD monomer; K694/K717/K824 NZ disordered"),
    ("3KEX", "Intracellular_PKD", "HER3 PKD + AMP-PNP (Jura)", "ERBB3 Homodimer + Mg-AMP-PNP", "ANP", 2009, "HER3 PKD homodimer (A1-B1)"),
    ("3LMG", "Intracellular_PKD", "HER3 PKD + AMP-PNP (Shi)", "Small-molecule Mg-AMP-PNP (monomer)", "ANP", 2010, "HER3 PKD monomer"),
    ("4RIW", "Intracellular_PKD", "EGFR-HER3 WT Kinase Heterodimer", "Asymmetric Activator Heterodimer", "ANP", 2014, "HER3 WT activator; EGFR receiver V924R/F973A/L977A"),
    ("4RIX", "Intracellular_PKD", "EGFR-HER3 Q790R (Q809R) Heterodimer", "Oncogenic Mutant Heterodimer", "ANP", 2014, "HER3 Q790R (prec Q809R); EGFR V924R/F973A/L977A"),
    ("4RIY", "Intracellular_PKD", "EGFR-HER3 E909G (E928G) Heterodimer", "Oncogenic Mutant Heterodimer", "ANP", 2014, "HER3 E909G (prec E928G); EGFR V924R/F973A/L977A"),
]

ECD_STRUCTURES = [
    ("1M6B", "Extracellular_ECD", "HER3 ECD Apo Tethered", "Unliganded Monomer (Dom II-IV Tether)", None, 2002, "HER3 mature I61V (prec I80V)"),
    ("6KBI", "Extracellular_ECD", "HER3 ECD N418Q Homodimer (A2)", "Glycan-Mutant Homodimer (A2)", None, 2020, "HER3 mature N418Q (prec N437Q) A2 homodimer"),
    ("7MN5", "Extracellular_ECD", "HER2-HER3-NRG1b Heterodimer (WT)", "Cryo-EM Active Heterodimer", None, 2021, "HER2 WT at 310 (585 HER3 aa); ICD Q809R/E928G/G778D unresolved"),
    ("7MN6", "Extracellular_ECD", "HER2(S310F)-HER3-NRG1b Heterodimer", "Cryo-EM Oncogenic HER2 Heterodimer", None, 2021, "HER2 S310F (599 HER3 aa); matched no-Fab reference for 7MN8"),
    ("7MN8", "Extracellular_ECD", "HER2(S310F)-HER3-NRG1b + Trastuzumab Fab", "Cryo-EM Oncogenic HER2 Heterodimer + mAb", None, 2021, "HER2 S310F (599 HER3 aa) + Trastuzumab Fab on HER2 Dom IV"),
    ("5O4O", "Extracellular_ECD", "HER3 ECD + Fab MF3178 (Zenocutuzumab Arm)", "Clinical Bispecific HER3 Arm (FDA)", None, 2018, "MF3178 anti-HER3 Fab arm of zenocutuzumab"),
    ("3P11", "Extracellular_ECD", "HER3 ECD I-III + Duligotuzumab (DL11) Fab", "Dual EGFR/HER3 Clinical Fab (Ph2)", None, 2011, "Dual-action Fab DL11"),
    ("4LEO", "Extracellular_ECD", "HER3 ECD + Lumretuzumab (RG7116) Fab", "Anti-HER3 Clinical Fab (Ph1/2)", None, 2013, "RG7116 Domain I Fab"),
    ("4P59", "Extracellular_ECD", "HER3 ECD + Elgemtumab (LJM716) Fab", "Tether-Locking Clinical Fab (Ph1/2)", None, 2014, "LJM716 Domain II+IV tether-locking Fab"),
    ("5CUS", "Extracellular_ECD", "HER3 ECD + CDX-3379 (KTN3379) Fab", "Allosteric-Locking Clinical Fab (Ph2)", None, 2015, "KTN3379 Domain II+III allosteric Fab burying R475"),
    ("7D85", "Extracellular_ECD", "HER3 Dom III + Barecetamab (ISU104) Fab", "Anti-HER3 Clinical Fab (Ph1)", None, 2021, "ISU104 Domain III Fab"),
    ("8YRY", "Extracellular_ECD", "HER3 Dom I + Hu3F8 / DB-1310 Fab (2025 Cryo-EM)", "Cryo-EM Anti-HER3 Fab", None, 2025, "DB-1310/Hu3F8 Fab bound to Domain I-II"),
    ("9I1Q", "Extracellular_ECD", "HER3 ECD + TK-huA3 Fab (2:1 A2B1C1, 2025 X-ray)", "Anti-HER3 Fab (2:1 Assembly, 2025)", None, 2025, "BioAssembly 1 = 2:1 (A1+C1 HER3 + E2/J2 Fab); focal Fab-bound C1"),
]

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","MSE","PTR","TPO","SEP",
}

# Precursor P21860 ECD domain boundaries (full-length precursor numbering; mature = precursor - 19)
ECD_DOMAINS_PRECURSOR = {
    "Domain_I": (20, 183),
    "Domain_II": (184, 329),
    "Domain_III": (330, 495),
    "Domain_IV": (496, 641),
}
ECD_HOTSPOTS_PRECURSOR = {
    "V104": 104,
    "A232": 232,
    "G284": 284,
    "D297": 297,
    "R475": 475,
}


def clean_zero(val: float | int | None, ndigits: int = 3) -> float | None:
    if val is None or (isinstance(val, float) and (math.isnan(val) or math.isinf(val))):
        return None
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def fibonacci_sphere(n_pts: int = 160) -> np.ndarray:
    idx = np.arange(n_pts, dtype=float)
    phi = np.arccos(1.0 - 2.0 * (idx + 0.5) / n_pts)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


SPHERE_160 = fibonacci_sphere(160)


def compute_sasa_subset(
    target_coords: np.ndarray,
    target_radii: np.ndarray,
    env_coords: np.ndarray,
    env_radii: np.ndarray,
    self_indices_in_env: list[int] | None = None,
) -> np.ndarray:
    """Exact 160-point Fibonacci Shrake-Rupley SASA (A^2, 1.40 A probe)."""
    n_t = len(target_coords)
    out = np.zeros(n_t, dtype=float)
    if n_t == 0:
        return out
    env_r_ext = env_radii + PROBE_RADIUS
    env_r_ext2 = env_r_ext * env_r_ext
    for i in range(n_t):
        c_i = target_coords[i]
        r_i = target_radii[i] + PROBE_RADIUS
        diffs = env_coords - c_i
        dist2 = np.einsum("ij,ij->i", diffs, diffs)
        cutoff2 = (r_i + env_r_ext) ** 2
        nbr_mask = dist2 < cutoff2
        if self_indices_in_env is not None:
            nbr_mask[self_indices_in_env[i]] = False
        else:
            nbr_mask &= dist2 > 1e-6
        nbr_c = env_coords[nbr_mask]
        nbr_r2 = env_r_ext2[nbr_mask]
        pts = c_i + r_i * SPHERE_160
        if len(nbr_c) == 0:
            frac = 1.0
        else:
            d2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=2)
            buried = np.any(d2 < nbr_r2[None, :], axis=1)
            frac = float(np.mean(~buried))
        out[i] = 4.0 * math.pi * (r_i ** 2) * frac
    return out


def ensure_mmcif(pdb_id: str) -> Path:
    gz = CACHE_DIR / f"{pdb_id}.cif.gz"
    if gz.exists() and gz.stat().st_size > 1000:
        return gz
    url = f"https://files.rcsb.org/download/{pdb_id}.cif.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "ERBB3-Translational-Pharmacology/1.0"})
    with urllib.request.urlopen(req, context=SSL_CTX, timeout=60) as resp:
        gz.write_bytes(resp.read())
    time.sleep(0.15)
    return gz


def build_bioassembly(st: gemmi.Structure, asm_index: int = 0) -> tuple[gemmi.Model, str]:
    if st.assemblies and asm_index < len(st.assemblies):
        asm = st.assemblies[asm_index]
        m = gemmi.make_assembly(asm, st[0], gemmi.HowToNameCopiedChain.AddNumber)
        return m, str(asm.name)
    return st[0].clone(), "ASU_Fallback"


def identify_erbb3_chains_and_focal(model: gemmi.Model, compartment: str) -> tuple[gemmi.Chain, int, str, set[str]]:
    """Identify ALL human ERBB3 polymer chains in BioAssembly 1 and select the focal chain.

    When non-ERBB3 protein partner chains (Fab, HER2, NRG1b, EGFR) are present in BioAssembly 1,
    select the ERBB3 chain making closest CA contact with the non-ERBB3 protein partner (crucial
    for 2:1 assemblies like 9I1Q where chain C1 binds TK-huA3 Fab while chain A1 sits >28 A away).
    Otherwise select the longest ERBB3 chain (tie-break A/C/A1).
    Returns (focal_chain, precursor_minus_pdb_offset, convention_label, all_erbb3_chain_names).
    """
    if compartment == "Intracellular_PKD":
        anchors = [("VCIKVI", 739), ("HRNLAA", 832), ("DFGVAD", 852), ("DHMLAI", 758)]
    else:
        anchors = [
            ("SEVGNS", 20), ("PGTLNG", 30), ("CPGTLN", 29), ("CEVVMG", 56),
            ("NADLSF", 71), ("DLSFLQW", 73), ("LVYNKL", 263), ("LTFQLE", 268),
            ("PKACEG", 328), ("GSRFQTV", 337),
        ]
    e3_hits: list[tuple[gemmi.Chain, int, str, int]] = []
    for ch in model:
        poly = ch.get_polymer()
        if len(poly) < 40:
            continue
        seq = gemmi.one_letter_code([r.name for r in poly])
        for motif, prec_pos in anchors:
            idx = seq.find(motif)
            if idx >= 0:
                pdb_num = poly[idx].seqid.num
                off = prec_pos - pdb_num
                conv = "Precursor_P21860 (offset=0)" if off == 0 else (
                    "Mature_Cleaved (precursor=pdb+19)" if off == 19 else f"Custom (precursor=pdb{off:+d})"
                )
                e3_hits.append((ch, off, conv, len(poly)))
                break
    assert e3_hits, f"Could not identify ERBB3 chain in {compartment}"
    e3_names = {h[0].name for h in e3_hits}

    # Check if non-ERBB3 protein partner chains exist
    non_e3_ca_list = []
    for ch in model:
        if ch.name in e3_names:
            continue
        poly = ch.get_polymer()
        if len(poly) < 20:
            continue
        for r in poly:
            a = r.find_atom("CA", "*")
            if a is not None and a.occ > 0.0:
                non_e3_ca_list.append([a.pos.x, a.pos.y, a.pos.z])

    if len(e3_hits) > 1 and non_e3_ca_list:
        partner_ca = np.asarray(non_e3_ca_list, dtype=float)
        best_hit = None
        best_d = 1e9
        for ch, off, conv, plen in e3_hits:
            ca = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch.get_polymer() for a in r if a.name == "CA" and a.occ > 0.0])
            if len(ca) == 0:
                continue
            d = float(np.min(np.linalg.norm(ca[:, None, :] - partner_ca[None, :, :], axis=2)))
            if d < best_d - 0.5 or (abs(d - best_d) <= 0.5 and best_hit is not None and plen > best_hit[3]):
                best_d = d
                best_hit = (ch, off, conv, plen)
        assert best_hit is not None
        return best_hit[0], best_hit[1], best_hit[2], e3_names

    # Default: longest ERBB3 chain, tie-break A/C/A1
    best_hit = max(e3_hits, key=lambda h: h[3] + (10 if h[0].name in ("A", "C", "A1") else 0))
    return best_hit[0], best_hit[1], best_hit[2], e3_names


def build_external_lattice_env(
    st: gemmi.Structure,
    target_coords: np.ndarray,
    base_coords: np.ndarray,
    base_radii: np.ndarray,
    is_cryoem: bool,
    cutoff_ang: float = 14.0,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Generate strictly EXTERNAL crystallographic symmetry mates + non-assembly ASU copies
    within cutoff_ang (occ > 0.0). Returns 0 external mates for single-particle cryo-EM maps.
    """
    if is_cryoem or not st.cell.is_crystal():
        return base_coords, base_radii, 0

    model = st[0]
    asu_coords: list[list[float]] = []
    asu_radii: list[float] = []
    for ch in model:
        for res in ch:
            if res.is_water() or res.name.strip().upper() in {"HOH", "WAT", "DOD"}:
                continue
            seen: set[str] = set()
            for a in res:
                el = a.element.name.upper()
                if el == "H" or a.occ <= 0.0 or a.name in seen:
                    continue
                seen.add(a.name)
                asu_coords.append([a.pos.x, a.pos.y, a.pos.z])
                asu_radii.append(VDW_RADII.get(el, 1.70))
    asu_c = np.asarray(asu_coords, dtype=float)
    asu_r = np.asarray(asu_radii, dtype=float)
    if len(asu_c) == 0 or len(target_coords) == 0:
        return base_coords, base_radii, 0

    tmin = target_coords.min(axis=0) - cutoff_ang
    tmax = target_coords.max(axis=0) + cutoff_ang

    cell = st.cell
    sg = st.find_spacegroup()
    ops = list(sg.operations()) if sg is not None else [gemmi.Op()]

    # Compute fractional shift bounds dynamically via gemmi cell
    corners = np.array([[x, y, z] for x in (tmin[0], tmax[0]) for y in (tmin[1], tmax[1]) for z in (tmin[2], tmax[2])])
    frac_corners = np.array([[cell.fractionalize(gemmi.Position(*pt)).x,
                              cell.fractionalize(gemmi.Position(*pt)).y,
                              cell.fractionalize(gemmi.Position(*pt)).z] for pt in corners])
    f_lo = np.floor(frac_corners.min(axis=0)).astype(int) - 1
    f_hi = np.ceil(frac_corners.max(axis=0)).astype(int) + 1

    # Transform ASU atoms to fractional coordinates once
    asu_frac = np.array([[cell.fractionalize(gemmi.Position(*pt)).x,
                          cell.fractionalize(gemmi.Position(*pt)).y,
                          cell.fractionalize(gemmi.Position(*pt)).z] for pt in asu_c])
    orth = np.array(cell.orth.mat.tolist(), dtype=float)

    ext_c_list: list[np.ndarray] = []
    ext_r_list: list[np.ndarray] = []
    n_mates = 0

    for op in ops:
        rot = np.array(op.rot, dtype=float) / float(op.DEN)
        tran = np.array(op.tran, dtype=float) / float(op.DEN)
        op_frac = asu_frac @ rot.T + tran
        of_min = np.floor(op_frac.min(axis=0)).astype(int)
        of_max = np.ceil(op_frac.max(axis=0)).astype(int)
        for sx in range(f_lo[0] - of_max[0], f_hi[0] - of_min[0] + 1):
            for sy in range(f_lo[1] - of_max[1], f_hi[1] - of_min[1] + 1):
                for sz in range(f_lo[2] - of_max[2], f_hi[2] - of_min[2] + 1):
                    shifted_f = op_frac + np.array([sx, sy, sz], dtype=float)
                    cart = shifted_f @ orth.T
                    in_box = np.all((cart >= tmin) & (cart <= tmax), axis=1)
                    if not np.any(in_box):
                        continue
                    cand_c = cart[in_box]
                    cand_r = asu_r[in_box]
                    # Exclude any atom already in base_coords (BioAssembly 1) within 0.05 A
                    # Chunked distance check against base_coords
                    keep = np.ones(len(cand_c), dtype=bool)
                    for i0 in range(0, len(cand_c), 256):
                        chunk = cand_c[i0:i0 + 256]
                        # Coarse bbox filter on base_coords
                        cmin = chunk.min(axis=0) - 0.1
                        cmax = chunk.max(axis=0) + 0.1
                        bmask = np.all((base_coords >= cmin) & (base_coords <= cmax), axis=1)
                        if not np.any(bmask):
                            continue
                        bsub = base_coords[bmask]
                        d2 = np.sum((chunk[:, None, :] - bsub[None, :, :]) ** 2, axis=2)
                        dup = np.any(d2 < (0.05 ** 2), axis=1)
                        keep[i0:i0 + 256] = ~dup
                    if np.any(keep):
                        ext_c_list.append(cand_c[keep])
                        ext_r_list.append(cand_r[keep])
                        n_mates += 1

    if not ext_c_list:
        return base_coords, base_radii, 0
    full_c = np.vstack([base_coords] + ext_c_list)
    full_r = np.concatenate([base_radii] + ext_r_list)
    return full_c, full_r, n_mates


def extract_model_atoms(
    asm_model: gemmi.Model,
    focal_chain: gemmi.Chain,
    focal_lig: gemmi.Residue | None,
    precursor_offset: int,
) -> tuple[np.ndarray, np.ndarray, list[dict[str, Any]]]:
    """Extract all occ > 0.0 heavy atoms from deposited BioAssembly 1 (non-water)."""
    coords: list[list[float]] = []
    radii: list[float] = []
    meta: list[dict[str, Any]] = []

    def add_res(res: gemmi.Residue, kind: str, ch_name: str, is_focal: bool) -> None:
        seen: set[str] = set()
        for a in res:
            el = a.element.name.upper()
            if el == "H" or a.occ <= 0.0 or a.name in seen:
                continue
            seen.add(a.name)
            coords.append([a.pos.x, a.pos.y, a.pos.z])
            radii.append(VDW_RADII.get(el, 1.70))
            meta.append({
                "kind": kind,
                "chain": ch_name,
                "pdb_resnum": res.seqid.num,
                "precursor_resnum": (res.seqid.num + precursor_offset) if is_focal else res.seqid.num,
                "mature_resnum": (res.seqid.num + precursor_offset - 19) if is_focal else res.seqid.num,
                "resname": res.name.strip(),
                "atom": a.name.strip(),
                "elem": el,
                "bfac": a.b_iso,
            })

    focal_poly_keys = {
        (focal_chain.name, r.seqid.num, str(r.seqid.icode), r.name.strip())
        for r in focal_chain.get_polymer()
    }
    for r in focal_chain.get_polymer():
        add_res(r, "erbb3_poly", focal_chain.name, True)

    lig_key = None
    if focal_lig is not None:
        add_res(focal_lig, "focal_ligand", focal_chain.name, False)
        lig_key = (focal_lig.name.strip(), focal_lig.seqid.num, str(focal_lig.seqid.icode))

    for ch in asm_model:
        for r in ch:
            if r.is_water() or r.name.strip().upper() in {"HOH", "WAT", "DOD"}:
                continue
            rkey = (ch.name, r.seqid.num, str(r.seqid.icode), r.name.strip())
            if rkey in focal_poly_keys:
                continue
            if lig_key is not None and (r.name.strip(), r.seqid.num, str(r.seqid.icode)) == lig_key:
                # verify coords match focal_lig
                rpts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H" and a.occ > 0.0])
                lpts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in focal_lig if a.element.name != "H" and a.occ > 0.0])
                if len(rpts) == len(lpts) and len(rpts) > 0 and np.allclose(rpts, lpts, atol=1e-2):
                    continue
            add_res(r, "assembly_partner", ch.name, False)

    c_arr = np.asarray(coords, dtype=float)
    r_arr = np.asarray(radii, dtype=float)
    # Self-audit assertion: focal polymer and assembly_partner must never share exact duplicate coordinates!
    e3_i = [i for i, m in enumerate(meta) if m["kind"] == "erbb3_poly"]
    pt_i = [i for i, m in enumerate(meta) if m["kind"] == "assembly_partner"]
    if e3_i and pt_i:
        sample_e3 = c_arr[e3_i[::max(1, len(e3_i) // 50)]]
        min_sep = float(np.min(np.linalg.norm(sample_e3[:, None, :] - c_arr[pt_i][None, :, :], axis=2)))
        assert min_sep > 0.25, f"Duplicate atom coordinate detected between focal polymer and partner (min_sep={min_sep:.3f} A)!"
    return c_arr, r_arr, meta


def find_atom_xyz(chain: gemmi.Chain, pdb_resnum: int, atom_name: str) -> np.ndarray | None:
    for r in chain.get_polymer():
        if r.seqid.num == pdb_resnum:
            a = r.find_atom(atom_name, "*")
            if a is not None and a.occ > 0.0:
                return np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
    return None


def analyze_pkd_structures() -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    summary_rows: list[dict[str, Any]] = []
    exit_rows: list[dict[str, Any]] = []
    lysine_rows: list[dict[str, Any]] = []

    for pdb_id, comp, label, pclass, lig_ccd, yr, cnotes in PKD_STRUCTURES:
        cif_path = ensure_mmcif(pdb_id)
        st = gemmi.read_structure(str(cif_path))
        meth = st.info["_exptl.method"] if "_exptl.method" in st.info else "X-RAY DIFFRACTION"
        is_cryo = "ELECTRON" in meth.upper()
        asm_model, asm_name = build_bioassembly(st, 0)
        focal_ch, off, conv_lbl, _ = identify_erbb3_chains_and_focal(asm_model, comp)

        # Find focal ligand nearest focal_ch
        poly_ca = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in focal_ch.get_polymer() for a in r if a.name == "CA" and a.occ > 0.0])
        focal_lig = None
        best_d = 1e9
        for ch in asm_model:
            for r in ch:
                if r.name.strip().upper() == lig_ccd:
                    lpts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H" and a.occ > 0.0])
                    if len(lpts) == 0:
                        continue
                    d = float(np.min(np.linalg.norm(poly_ca[:, None, :] - lpts[None, :, :], axis=2)))
                    if d < best_d:
                        best_d = d
                        focal_lig = r
        assert focal_lig is not None and best_d < 8.0, f"Ligand {lig_ccd} not bound to ERBB3 in {pdb_id}"

        base_c, base_r, meta = extract_model_atoms(asm_model, focal_ch, focal_lig, off)
        lig_idx = [i for i, m in enumerate(meta) if m["kind"] == "focal_ligand"]
        e3_idx = [i for i, m in enumerate(meta) if m["kind"] == "erbb3_poly"]
        partner_idx = [i for i, m in enumerate(meta) if m["kind"] == "assembly_partner"]

        # Catalytic triad & Cys721 (mature 721 = precursor 740) geometry
        c721_pdb = 740 - off
        k723_pdb = 742 - off
        h740_pdb = 759 - off
        n815_pdb = 834 - off
        d833_pdb = 852 - off
        e909_pdb = 928 - off

        c721_sg = find_atom_xyz(focal_ch, c721_pdb, "SG")
        k723_nz = find_atom_xyz(focal_ch, k723_pdb, "NZ")
        h740_ne2 = find_atom_xyz(focal_ch, h740_pdb, "NE2")
        n815_nd2 = find_atom_xyz(focal_ch, n815_pdb, "ND2")
        d833_od1 = find_atom_xyz(focal_ch, d833_pdb, "OD1")

        lig_coords = base_c[lig_idx]
        c721_min_d = float(np.min(np.linalg.norm(lig_coords - c721_sg, axis=1))) if c721_sg is not None else None
        k723_h740_d = float(np.linalg.norm(k723_nz - h740_ne2)) if (k723_nz is not None and h740_ne2 is not None) else None
        n815_d833_d = float(np.linalg.norm(n815_nd2 - d833_od1)) if (n815_nd2 is not None and d833_od1 is not None) else None

        # Ligand BioAssembly-1 SASA vs External Lattice SASA
        lig_sasa_asm = compute_sasa_subset(base_c[lig_idx], base_r[lig_idx], base_c, base_r, self_indices_in_env=lig_idx)
        lat_c, lat_r, n_mates = build_external_lattice_env(st, base_c[lig_idx], base_c, base_r, is_cryo)
        lig_sasa_lat = compute_sasa_subset(base_c[lig_idx], base_r[lig_idx], lat_c, lat_r, self_indices_in_env=lig_idx)

        # Rank solvent-exposed exit atoms on ligand (highest BioAssembly-1 SASA)
        lig_atoms_sorted = sorted(
            [(float(lig_sasa_asm[k]), float(lig_sasa_lat[k]), lig_idx[k]) for k in range(len(lig_idx))],
            key=lambda x: -x[0],
        )
        top_exit_sasa_asm, top_exit_sasa_lat, top_exit_gi = lig_atoms_sorted[0]
        top_exit_atom = meta[top_exit_gi]["atom"]
        top_exit_xyz = base_c[top_exit_gi]

        # +6.0 A steric clearance along outward exit vector from ACTUAL linker-attachment atom
        # For 6OP9 DB8: evaluate BOTH top SASA atom (CAO/NBI piperazine) and exact piperazine NBI attachment atom!
        pocket_center = base_c[lig_idx].mean(axis=0)
        # Also test exact piperazine NBI on 6OP9 DB8
        eval_atoms = [top_exit_gi]
        if pdb_id == "6OP9":
            nbi_hits = [gi for gi in lig_idx if meta[gi]["atom"] == "NBI"]
            if nbi_hits and nbi_hits[0] not in eval_atoms:
                eval_atoms.append(nbi_hits[0])

        # Compute surface lysines (resolved NZ with occ > 0.0, BioAssembly-1 SC SASA >= 40 A^2)
        lys_resnums = sorted({m["pdb_resnum"] for i, m in enumerate(meta) if m["kind"] == "erbb3_poly" and m["resname"] == "LYS"})
        # Build full lattice around entire ERBB3 chain for lysine lattice-burial audit
        full_lat_c, full_lat_r, n_mates_full = build_external_lattice_env(st, base_c[e3_idx], base_c, base_r, is_cryo)

        n_lys_10_25 = 0
        n_lys_le30 = 0
        n_lys_c721_10_25 = 0
        n_lys_c721_le30 = 0
        # Anchor for primary exit distance: NBI for 6OP9 (actual PROTAC exit atom!), else top_exit_xyz
        anchor_gi = [gi for gi in eval_atoms if meta[gi]["atom"] == "NBI"][0] if (pdb_id == "6OP9" and any(meta[gi]["atom"] == "NBI" for gi in eval_atoms)) else top_exit_gi
        anchor_xyz = base_c[anchor_gi]
        anchor_name = meta[anchor_gi]["atom"]

        for lrn in lys_resnums:
            sc_idx = [i for i, m in enumerate(meta) if m["kind"] == "erbb3_poly" and m["pdb_resnum"] == lrn and m["atom"] not in ("N", "CA", "C", "O")]
            nz_hits = [i for i in sc_idx if meta[i]["atom"] == "NZ"]
            if not nz_hits:
                continue  # Strictly require resolved NZ (occ > 0.0)
            nz_xyz = base_c[nz_hits[0]]
            sc_sasa_asm = float(compute_sasa_subset(base_c[sc_idx], base_r[sc_idx], base_c, base_r, self_indices_in_env=sc_idx).sum())
            sc_sasa_lat = float(compute_sasa_subset(base_c[sc_idx], base_r[sc_idx], full_lat_c, full_lat_r, self_indices_in_env=sc_idx).sum())
            d_exit = float(np.linalg.norm(nz_xyz - anchor_xyz))
            d_c721 = float(np.linalg.norm(nz_xyz - c721_sg)) if c721_sg is not None else np.nan
            is_exposed = sc_sasa_asm >= 40.0
            if is_exposed and 10.0 <= d_exit <= 25.0:
                n_lys_10_25 += 1
            if is_exposed and d_exit <= 30.0:
                n_lys_le30 += 1
            if is_exposed and np.isfinite(d_c721) and 10.0 <= d_c721 <= 25.0:
                n_lys_c721_10_25 += 1
            if is_exposed and np.isfinite(d_c721) and d_c721 <= 30.0:
                n_lys_c721_le30 += 1
            if d_exit <= 32.0 or (np.isfinite(d_c721) and d_c721 <= 32.0):
                lysine_rows.append({
                    "pdb_id": pdb_id,
                    "complex_label": label,
                    "chain": focal_ch.name,
                    "pdb_resnum": lrn,
                    "mature_resnum": lrn + off - 19,
                    "precursor_resnum": lrn + off,
                    "nz_resolved": True,
                    "bioasm1_sc_sasa_a2": clean_zero(sc_sasa_asm, 2),
                    "lattice_sc_sasa_a2": clean_zero(sc_sasa_lat, 2),
                    "lattice_delta_sasa_a2": clean_zero(sc_sasa_lat - sc_sasa_asm, 2),
                    "exposed_ge40": is_exposed,
                    "exit_anchor_atom": anchor_name,
                    "dist_nz_to_exit_a": clean_zero(d_exit, 2),
                    "dist_nz_to_cys721_sg_a": clean_zero(d_c721, 2),
                    "in_10_25a_exit_zone": bool(is_exposed and 10.0 <= d_exit <= 25.0),
                    "in_le30a_exit_zone": bool(is_exposed and d_exit <= 30.0),
                })

        # Evaluate +6 A steric clearance from actual exit atom along outward radial vector
        # AND (for 6OP9 DB8 NBI) along the observed covalent NBI->CAO bond axis!
        prot_coords = base_c[e3_idx + partner_idx]
        cao_xyz = None
        if pdb_id == "6OP9":
            cao_hits = [gi for gi in lig_idx if meta[gi]["atom"] == "CAO"]
            if cao_hits:
                cao_xyz = base_c[cao_hits[0]]
        for gi in eval_atoms:
            ex_xyz = base_c[gi]
            v = ex_xyz - pocket_center
            v = v / max(1e-9, float(np.linalg.norm(v)))
            probe_6a = ex_xyz + 6.0 * v
            min_prot_d_6a = float(np.min(np.linalg.norm(prot_coords - probe_6a, axis=1)))
            bond_axis_d_6a = None
            bond_vs_radial_deg = None
            if pdb_id == "6OP9" and meta[gi]["atom"] == "NBI" and cao_xyz is not None:
                vb = cao_xyz - ex_xyz
                vb = vb / max(1e-9, float(np.linalg.norm(vb)))
                probe_bond_6a = ex_xyz + 6.0 * vb
                bond_axis_d_6a = float(np.min(np.linalg.norm(prot_coords - probe_bond_6a, axis=1)))
                bond_vs_radial_deg = float(math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v, vb)))))))
            k_pos = lig_idx.index(gi)
            exit_rows.append({
                "pdb_id": pdb_id,
                "complex_label": label,
                "ligand_ccd": lig_ccd,
                "exit_atom": meta[gi]["atom"],
                "element": meta[gi]["elem"],
                "bioasm1_atom_sasa_a2": clean_zero(float(lig_sasa_asm[k_pos]), 2),
                "lattice_atom_sasa_a2": clean_zero(float(lig_sasa_lat[k_pos]), 2),
                "lattice_delta_sasa_a2": clean_zero(float(lig_sasa_lat[k_pos] - lig_sasa_asm[k_pos]), 2),
                "min_protein_dist_at_plus6a": clean_zero(min_prot_d_6a, 2),
                "min_protein_dist_at_plus6a_bond_axis": clean_zero(bond_axis_d_6a, 2),
                "bond_vs_radial_angle_deg": clean_zero(bond_vs_radial_deg, 2),
                "plus6a_steric_clear_ge3a": bool(min_prot_d_6a >= 3.0),
                "dist_to_cys721_sg_a": clean_zero(float(np.linalg.norm(ex_xyz - c721_sg)), 2) if c721_sg is not None else None,
            })

        # Strictly separate PROTEIN-PARTNER burial (e.g., EGFR C-lobe in 4RIW-4RIY or ERBB3 homodimer in 3KEX)
        # from small-molecule ATP-pocket ligand/Mg2+ burial!
        partner_poly_idx = [i for i in partner_idx if meta[i]["resname"] in STANDARD_AA]
        e3_monomer_sasa = float(compute_sasa_subset(base_c[e3_idx], base_r[e3_idx], base_c[e3_idx], base_r[e3_idx], self_indices_in_env=list(range(len(e3_idx)))).sum())
        if partner_poly_idx:
            prot_env_idx = e3_idx + partner_poly_idx
            e3_prot_partner_sasa = float(compute_sasa_subset(
                base_c[e3_idx], base_r[e3_idx], base_c[prot_env_idx], base_r[prot_env_idx],
                self_indices_in_env=list(range(len(e3_idx))),
            ).sum())
        else:
            e3_prot_partner_sasa = e3_monomer_sasa
        e3_asm_sasa = float(compute_sasa_subset(base_c[e3_idx], base_r[e3_idx], base_c, base_r, self_indices_in_env=e3_idx).sum())
        protein_partner_buried = max(0.0, e3_monomer_sasa - e3_prot_partner_sasa)
        ligand_het_buried = max(0.0, e3_prot_partner_sasa - e3_asm_sasa)
        total_asm_buried = max(0.0, e3_monomer_sasa - e3_asm_sasa)

        # Check E909/E928 distance to EGFR partner chain if heterodimer
        e909_partner_d = None
        if partner_idx:
            e909_pts = np.array([base_c[i] for i in e3_idx if meta[i]["pdb_resnum"] == e909_pdb])
            egfr_pts = np.array([base_c[i] for i in partner_idx if meta[i]["resname"] not in ("ANP", "ADP", "MG", "PO4", "SO4")])
            if len(e909_pts) > 0 and len(egfr_pts) > 0:
                e909_partner_d = float(np.min(np.linalg.norm(e909_pts[:, None, :] - egfr_pts[None, :, :], axis=2)))

        summary_rows.append({
            "pdb_id": pdb_id,
            "compartment": comp,
            "complex_label": label,
            "partner_class": pclass,
            "method": "Cryo-EM" if is_cryo else "X-Ray",
            "resolution_a": clean_zero(st.resolution, 2),
            "release_year": yr,
            "bioassembly": asm_name,
            "focal_erbb3_chain": focal_ch.name,
            "resolved_erbb3_residues": len(focal_ch.get_polymer()),
            "numbering_convention": conv_lbl,
            "ligand_ccd": lig_ccd,
            "cys721_to_lig_min_a": clean_zero(c721_min_d, 2),
            "lys723_to_his740_a": clean_zero(k723_h740_d, 2),
            "asn815_to_asp833_a": clean_zero(n815_d833_d, 2),
            "e909_to_partner_min_a": clean_zero(e909_partner_d, 2),
            "lig_total_bioasm1_sasa_a2": clean_zero(float(lig_sasa_asm.sum()), 2),
            "lig_total_lattice_sasa_a2": clean_zero(float(lig_sasa_lat.sum()), 2),
            "lig_lattice_delta_sasa_a2": clean_zero(float(lig_sasa_lat.sum() - lig_sasa_asm.sum()), 2),
            "top_exit_atom": anchor_name,
            "top_exit_bioasm1_sasa_a2": clean_zero(float(lig_sasa_asm[lig_idx.index(anchor_gi)]), 2),
            "n_surface_lys_10_25a": n_lys_10_25,
            "n_surface_lys_le30a": n_lys_le30,
            "n_surface_lys_c721_10_25a": n_lys_c721_10_25,
            "n_surface_lys_c721_le30a": n_lys_c721_le30,
            "erbb3_protein_partner_buried_sasa_a2": clean_zero(protein_partner_buried, 1),
            "erbb3_ligand_het_buried_sasa_a2": clean_zero(ligand_het_buried, 1),
            "erbb3_total_asm_buried_sasa_a2": clean_zero(total_asm_buried, 1),
            "external_lattice_mates": n_mates_full,
            "construct_notes": cnotes,
        })

    return summary_rows, exit_rows, lysine_rows


def analyze_ecd_structures() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    ecd_summary_rows: list[dict[str, Any]] = []
    epitope_rows: list[dict[str, Any]] = []

    for pdb_id, comp, label, pclass, _, yr, cnotes in ECD_STRUCTURES:
        cif_path = ensure_mmcif(pdb_id)
        st = gemmi.read_structure(str(cif_path))
        meth = st.info["_exptl.method"] if "_exptl.method" in st.info else "X-RAY DIFFRACTION"
        is_cryo = "ELECTRON" in meth.upper()
        asm_model, asm_name = build_bioassembly(st, 0)
        focal_ch, off, conv_lbl, all_e3_names = identify_erbb3_chains_and_focal(asm_model, comp)

        base_c, base_r, meta = extract_model_atoms(asm_model, focal_ch, None, off)
        # Distinguish focal non-ERBB3 protein partners (Fab / HER2 / NRG1b) vs second ERBB3 homodimer protomer vs covalent N-glycans
        e3_idx = [i for i, m in enumerate(meta) if m["kind"] == "erbb3_poly"]
        non_e3_partner_poly_idx = [
            i for i, m in enumerate(meta)
            if m["kind"] == "assembly_partner" and m["resname"] in STANDARD_AA and m["chain"] not in all_e3_names
        ]
        other_e3_poly_idx = [
            i for i, m in enumerate(meta)
            if m["kind"] == "assembly_partner" and m["resname"] in STANDARD_AA and m["chain"] in all_e3_names
        ]
        # For Fab/heterodimer complexes (including 2:1 9I1Q), measure primary partner burial against non-ERBB3 chains;
        # for pure ERBB3 homodimers (6KBI A2), measure homodimer burial against the partner ERBB3 chain.
        partner_poly_idx = non_e3_partner_poly_idx if non_e3_partner_poly_idx else other_e3_poly_idx

        # Exact 160-point SASA: ERBB3 monomer vs primary protein partner vs all protein partners vs full BioAssembly-1 vs lattice
        sasa_mono = compute_sasa_subset(base_c[e3_idx], base_r[e3_idx], base_c[e3_idx], base_r[e3_idx], self_indices_in_env=list(range(len(e3_idx))))
        if partner_poly_idx:
            prot_env_idx = e3_idx + partner_poly_idx
            sasa_prot_partner = compute_sasa_subset(
                base_c[e3_idx], base_r[e3_idx], base_c[prot_env_idx], base_r[prot_env_idx],
                self_indices_in_env=list(range(len(e3_idx))),
            )
        else:
            sasa_prot_partner = sasa_mono.copy()

        # Also record secondary ERBB3-ERBB3 homodimer burial separately (e.g., 9I1Q C1-A1 or 6KBI B2-A1)
        if other_e3_poly_idx:
            hom_env_idx = e3_idx + other_e3_poly_idx
            sasa_hom = compute_sasa_subset(
                base_c[e3_idx], base_r[e3_idx], base_c[hom_env_idx], base_r[hom_env_idx],
                self_indices_in_env=list(range(len(e3_idx))),
            )
            homodimer_buried = float(np.maximum(0.0, sasa_mono - sasa_hom).sum())
        else:
            homodimer_buried = 0.0

        all_prot_idx = e3_idx + non_e3_partner_poly_idx + other_e3_poly_idx
        if len(all_prot_idx) > len(e3_idx):
            sasa_all_prot = compute_sasa_subset(
                base_c[e3_idx], base_r[e3_idx], base_c[all_prot_idx], base_r[all_prot_idx],
                self_indices_in_env=list(range(len(e3_idx))),
            )
        else:
            sasa_all_prot = sasa_mono.copy()

        sasa_asm = compute_sasa_subset(base_c[e3_idx], base_r[e3_idx], base_c, base_r, self_indices_in_env=e3_idx)
        lat_c, lat_r, n_mates = build_external_lattice_env(st, base_c[e3_idx], base_c, base_r, is_cryo)
        sasa_lat = compute_sasa_subset(base_c[e3_idx], base_r[e3_idx], lat_c, lat_r, self_indices_in_env=e3_idx)

        delta_partner = np.maximum(0.0, sasa_mono - sasa_prot_partner)
        delta_glycan_het = np.maximum(0.0, sasa_all_prot - sasa_asm)
        delta_lattice = sasa_lat - sasa_asm

        # Domain-resolved PROTEIN-PARTNER buried interface SASA (precursor P21860 boundaries)
        dom_buried: dict[str, float] = {}
        res_buried: dict[int, float] = {}
        for k, gi in enumerate(e3_idx):
            prn = meta[gi]["precursor_resnum"]
            res_buried[prn] = res_buried.get(prn, 0.0) + float(delta_partner[k])
        for dname, (lo, hi) in ECD_DOMAINS_PRECURSOR.items():
            d_sum = sum(v for r, v in res_buried.items() if lo <= r <= hi)
            dom_buried[dname] = round(d_sum, 1)

        primary_dom = max(dom_buried.items(), key=lambda kv: kv[1])[0] if max(dom_buried.values()) > 50.0 else "None_Unliganded"
        secondary_doms = [d for d, v in dom_buried.items() if v >= 100.0]
        epitope_domain_str = "+".join(secondary_doms) if secondary_doms else primary_dom

        # Check oncogenic ECD hotspot burial / proximity (< 6 A to PROTEIN partner)
        partner_coords = base_c[partner_poly_idx] if partner_poly_idx else np.empty((0, 3))
        hotspot_hits = []
        for hname, h_prec in ECD_HOTSPOTS_PRECURSOR.items():
            h_idx = [i for i in e3_idx if meta[i]["precursor_resnum"] == h_prec]
            if not h_idx:
                continue
            bur = res_buried.get(h_prec, 0.0)
            min_pd = float(np.min(np.linalg.norm(base_c[h_idx][:, None, :] - partner_coords[None, :, :], axis=2))) if len(partner_coords) else np.nan
            if bur >= 5.0 or (np.isfinite(min_pd) and min_pd <= 6.0):
                hotspot_hits.append(f"{hname}(dSASA={bur:.0f}A2,d={min_pd:.1f}A)")

        ecd_summary_rows.append({
            "pdb_id": pdb_id,
            "compartment": comp,
            "complex_label": label,
            "partner_class": pclass,
            "method": "Cryo-EM" if is_cryo else "X-Ray",
            "resolution_a": clean_zero(st.resolution, 2),
            "release_year": yr,
            "bioassembly": asm_name,
            "focal_erbb3_chain": focal_ch.name,
            "resolved_erbb3_residues": len(focal_ch.get_polymer()),
            "numbering_convention": conv_lbl,
            "protein_partner_buried_sasa_a2": clean_zero(float(delta_partner.sum()), 1),
            "erbb3_homodimer_buried_sasa_a2": clean_zero(homodimer_buried, 1),
            "glycan_het_buried_sasa_a2": clean_zero(float(delta_glycan_het.sum()), 1),
            "dom1_buried_sasa_a2": dom_buried["Domain_I"],
            "dom2_buried_sasa_a2": dom_buried["Domain_II"],
            "dom3_buried_sasa_a2": dom_buried["Domain_III"],
            "dom4_buried_sasa_a2": dom_buried["Domain_IV"],
            "epitope_domains": epitope_domain_str,
            "n_epitope_residues_ge5a2": sum(1 for v in res_buried.values() if v >= 5.0),
            "hotspot_contacts": "; ".join(hotspot_hits) if hotspot_hits else "None",
            "erbb3_lattice_delta_sasa_a2": clean_zero(float(delta_lattice.sum()), 1),
            "external_lattice_mates": n_mates,
            "construct_notes": cnotes,
        })

        # Export top buried epitope residues per structure
        top_ep = sorted([(v, r) for r, v in res_buried.items() if v >= 15.0], reverse=True)[:12]
        for bur_v, prn in top_ep:
            dom_lbl = next((d for d, (lo, hi) in ECD_DOMAINS_PRECURSOR.items() if lo <= prn <= hi), "Other")
            epitope_rows.append({
                "pdb_id": pdb_id,
                "complex_label": label,
                "precursor_resnum": prn,
                "mature_resnum": prn - 19,
                "ecd_domain": dom_lbl,
                "buried_sasa_a2": clean_zero(bur_v, 2),
            })

    return ecd_summary_rows, epitope_rows


def main() -> None:
    pkd_sum, pkd_exit, pkd_lys = analyze_pkd_structures()
    ecd_sum, ecd_epi = analyze_ecd_structures()

    df_pkd = pd.DataFrame(pkd_sum)
    df_ecd = pd.DataFrame(ecd_sum)
    df_exit = pd.DataFrame(pkd_exit)
    df_lys = pd.DataFrame(pkd_lys)
    df_epi = pd.DataFrame(ecd_epi)

    df_pkd.to_csv(BASE_DIR / "erbb3_pdb_pkd_sasa_summary.csv", index=False)
    df_ecd.to_csv(BASE_DIR / "erbb3_pdb_ecd_epitope_sasa.csv", index=False)
    df_exit.to_csv(BASE_DIR / "erbb3_pdb_exit_vectors.csv", index=False)
    df_lys.to_csv(BASE_DIR / "erbb3_pdb_lysines.csv", index=False)
    df_epi.to_csv(BASE_DIR / "erbb3_pdb_ecd_top_epitopes.csv", index=False)

    print("=== Pillar 4A: Intracellular ERBB3 Pseudokinase 3D Atlas (6 Structures) ===")
    print(df_pkd[[
        "pdb_id", "resolution_a", "numbering_convention", "ligand_ccd", "cys721_to_lig_min_a",
        "top_exit_atom", "top_exit_bioasm1_sasa_a2", "lig_lattice_delta_sasa_a2",
        "n_surface_lys_10_25a", "n_surface_lys_le30a", "erbb3_protein_partner_buried_sasa_a2", "erbb3_ligand_het_buried_sasa_a2", "external_lattice_mates",
    ]].to_string(index=False))

    print("\n=== Pillar 4A Exit Vectors (+6 A Steric Clearance) ===")
    print(df_exit.to_string(index=False))

    print("\n=== Pillar 4B: Extracellular ERBB3 ECD Heterodimer & Clinical Antibody Epitopes (13 Structures) ===")
    print(df_ecd[[
        "pdb_id", "method", "resolution_a", "numbering_convention", "protein_partner_buried_sasa_a2",
        "glycan_het_buried_sasa_a2", "dom1_buried_sasa_a2", "dom2_buried_sasa_a2", "dom3_buried_sasa_a2", "dom4_buried_sasa_a2",
        "epitope_domains", "hotspot_contacts", "erbb3_lattice_delta_sasa_a2", "external_lattice_mates",
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
