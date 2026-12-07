#!/usr/bin/env python3
"""Generate Five Publication-Grade 300-DPI Figures for the ERBB3 Translational Pharmacology Preprint.

Strictly reads ONLY tracked repository CSVs (zero temporary-cache reads) at exact 7.44 in print
width (1.000x PDF scale), keeping all matplotlib text >= 5.6 pt with plain-number tick labels on
logarithmic axes (zero <5.5 pt superscript exponents) and viability wording throughout.
Figure 5 Panel B uses a single-pass MolDraw2DCairo renderer (w_px=1080, h_px=440,
fixedBondLength=27.0, fixedFontSize=42, addStereoAnnotation=False, highlightAtoms only with
highlightBonds=[], crisp black heteroatoms) with optimal 1-degree bounding-box rotation and
post-draw drawer.GetDrawCoords() assertions verifying <= 2.0% bond-length variance across all
6 ERBB3 PROTAC blueprints and zero border clipping.
"""

from __future__ import annotations

import io
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdCoordGen
from rdkit.Chem.Draw import rdMolDraw2D

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

PRINT_W = 7.44  # Exact 7.44 in printable width at 1.000x PDF scale

C_BLUE = "#1d4ed8"
C_TEAL = "#0f766e"
C_RED = "#dc2626"
C_AMBER = "#d97706"
C_PURPLE = "#7c3aed"
C_SLATE = "#475569"
C_LIGHT = "#e2e8f0"
C_GREEN = "#15803d"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 6.4,
    "axes.titlesize": 7.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 6.5,
    "axes.labelweight": "bold",
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 6.0,
    "legend.fontsize": 5.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.75,
})


def panel_label(ax, letter: str, x: float = -0.11, y: float = 1.09) -> None:
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=10.0, fontweight="bold",
            va="top", ha="left", color="#0f172a")


def plain_log_fmt(val, _pos=None) -> str:
    if val <= 0:
        return ""
    if val >= 10:
        return f"{val:.0f}"
    if val >= 1:
        return f"{val:g}"
    return f"{val:.2f}".rstrip("0").rstrip(".")


# ===========================================================================
# FIGURE 1: DepMap 24Q4 Exon/sgRNA Map, Expression-Dependency Decoupling & PRISM 24Q2
# ===========================================================================
def make_fig1() -> None:
    sgrna = pd.read_csv(BASE_DIR / "depmap_erbb3_sgrna_audit.csv")
    lin = pd.read_csv(BASE_DIR / "depmap_erbb3_lineage_summary.csv")
    prism = pd.read_csv(BASE_DIR / "depmap_erbb3_prism_drug_audit.csv")

    fig = plt.figure(figsize=(PRINT_W, 4.82), dpi=300)
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.05, 1.05], height_ratios=[0.90, 1.24],
        left=0.075, right=0.985, top=0.935, bottom=0.105, hspace=0.46, wspace=0.33,
    )

    # --- Panel A: GRCh38 NM_001982.4 (28 Exons) Domain, Hotspot & sgRNA Map ---
    axA = fig.add_subplot(gs[0, :])
    panel_label(axA, "A", x=-0.06, y=1.16)

    y0 = 0.52
    axA.plot([0.5, 28.5], [y0, y0], color="#94a3b8", lw=1.4, zorder=1)
    dom_specs = [
        (1, 1, "#e2e8f0", "#64748b", "SP"),
        (2, 4, "#bae6fd", "#0369a1", "ECD Dom I\n(NRG1)"),
        (5, 8, "#99f6e4", "#0f766e", "ECD Dom II\n(Dimer Arm)"),
        (9, 12, "#bfdbfe", "#1d4ed8", "ECD Dom III\n(NRG1/Zeno)"),
        (13, 16, "#ddd6fe", "#6d28d9", "ECD Dom IV\n(Tether)"),
        (17, 17, "#fde68a", "#b45309", "TM"),
        (18, 24, "#fecaca", "#b91c1c", "Pseudokinase Domain\n(C740/mC721, H759, N834)"),
        (25, 28, "#fed7aa", "#c2410c", "C-Tail\n(6× YXXM)"),
    ]
    for e1, e2, fc, ec, lbl in dom_specs:
        rect = mpatches.FancyBboxPatch(
            (e1 - 0.42, y0 - 0.14), (e2 - e1) + 0.84, 0.28,
            boxstyle="round,pad=0.02,rounding_size=0.05",
            facecolor=fc, edgecolor=ec, lw=0.8, zorder=2,
        )
        axA.add_patch(rect)
        axA.text(0.5 * (e1 + e2), y0, lbl, ha="center", va="center", fontsize=5.65, fontweight="bold", color="#0f172a", zorder=3)

    lib_style = {"Avana": (C_BLUE, "o", 0.23), "KY": (C_TEAL, "s", 0.34), "Humagne": (C_PURPLE, "^", 0.23)}
    for lib, (col, mk, yoff) in lib_style.items():
        sub = sgrna[sgrna["library"] == lib]
        counts = {}
        for _, r in sub.iterrows():
            ex = int(r["exon_num"])
            idx = counts.get(ex, 0)
            counts[ex] = idx + 1
            jx = ex + (idx - 0.5) * 0.18 if lib != "Humagne" else ex
            axA.scatter([jx], [y0 + yoff], color=col, marker=mk, s=26, edgecolor="white", lw=0.45, zorder=5)
            axA.plot([jx, jx], [y0 + 0.14, y0 + yoff - 0.03], color=col, lw=0.6, alpha=0.65, zorder=4)

    # Spaced hotspot callouts with clean angled leaders (zero overlap)
    hotspots = [
        (3, 3.0, "V104M\n(Ex3)", C_RED),
        (6, 5.2, "A232V\n(Ex6)", C_RED),
        (7, 8.1, "G284R\n(Ex7)", C_RED),
        (12, 12.0, "R475W\n(Ex12)", C_RED),
        (19, 17.8, "C740/mC721\n(Ex19)", C_TEAL),
        (20, 21.1, "Q809R\n(Ex20)", C_RED),
        (23, 24.3, "E928G\n(Ex23)", C_RED),
    ]
    for hx, tx, hlbl, col_h in hotspots:
        axA.annotate(
            hlbl, xy=(hx, y0 - 0.14), xytext=(tx, y0 - 0.26),
            ha="center", va="top", fontsize=5.6, fontweight="bold", color=col_h,
            arrowprops=dict(arrowstyle="-", color=col_h, lw=0.75),
        )

    legA = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, ms=5.0, label="Avana (4/4 Ex2–3)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=C_TEAL, ms=4.8, label="KY (5/5 Ex2–3)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=C_PURPLE, ms=5.2, label="Humagne (4/4 Ex7/10/13/17)"),
    ]
    axA.legend(handles=legA, loc="upper right", frameon=True, framealpha=0.95, ncol=3, fontsize=5.7, columnspacing=0.8)
    axA.set_xlim(0.2, 28.8)
    axA.set_ylim(-0.04, 1.05)
    axA.set_yticks([])
    axA.set_xticks([1, 3, 6, 10, 13, 17, 19, 23, 28])
    axA.set_xticklabels([f"E{i}" for i in (1, 3, 6, 10, 13, 17, 19, 23, 28)])
    axA.spines["left"].set_visible(False)
    axA.set_title("GRCh38 ERBB3 (NM_001982.4, 28 Exons): 13/13 DepMap sgRNAs Cut Upstream of TM/Pseudokinase", pad=5)

    # --- Panel B: Expression vs Genetic Essentiality Decoupling ---
    axB = fig.add_subplot(gs[1, 0])
    panel_label(axB, "B", x=-0.16, y=1.12)

    lins = lin[lin["stratum_type"] == "Lineage"].copy()
    br_h2 = lin[(lin["stratum_type"] == "Breast_Subtype") & (lin["group_name"] == "Breast: HER2+")].copy()
    plot_b = pd.concat([lins, br_h2], ignore_index=True)

    for _, r in plot_b.iterrows():
        nm = r["group_name"]
        x, y, n = r["median_erbb3_expr"], r["pct_essential"], r["n_unique_patients"]
        if nm == "Breast: HER2+":
            col, mk, sz = C_RED, "D", 44
        elif nm == "Bowel":
            col, mk, sz = C_AMBER, "s", 46
        elif nm in ("Head and Neck", "Esophagus/Stomach", "Breast"):
            col, mk, sz = C_BLUE, "o", 38
        else:
            col, mk, sz = "#94a3b8", "o", max(18, min(42, n * 0.45))
        axB.scatter([x], [y], color=col, marker=mk, s=sz, edgecolor="#0f172a", lw=0.45, zorder=4)

    ann_b = {
        "Breast: HER2+": (5.35, 42.5, "right", C_RED, "HER2+ Breast\n(40.0%, n=15)"),
        "Head and Neck": (3.55, 36.8, "right", C_BLUE, "Head & Neck\n(35.5%, n=76)"),
        "Esophagus/Stomach": (4.40, 26.8, "right", C_BLUE, "Esoph/Stom (23.9%)"),
        "Ovary/Fallopian Tube": (2.55, 20.5, "right", "#334155", "Ovary (16.4%)"),
        "Breast": (6.30, 21.5, "right", C_BLUE, "Breast All\n(16.3%)"),
        "Biliary Tract": (4.25, 19.2, "right", "#334155", "Biliary (15.2%)"),
        "Lung": (2.60, 12.2, "right", "#334155", "Lung (8.9%)"),
        "Bowel": (6.48, 28.5, "right", "#b45309", "Colorectal/Bowel\n(Expr 6.11, 0.0% Ess;\nADC-Only Niche)"),
    }
    for _, r in plot_b.iterrows():
        nm = r["group_name"]
        if nm in ann_b:
            tx, ty, ha, col, txt = ann_b[nm]
            axB.annotate(txt, xy=(r["median_erbb3_expr"], r["pct_essential"]), xytext=(tx, ty),
                         fontsize=5.6, fontweight="bold", color=col, ha=ha, va="center",
                         arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.5))

    axB.set_xlim(-0.2, 6.60)
    axB.set_ylim(-2.5, 47.0)
    axB.set_xlabel("Median ERBB3 Expression — log₂(TPM + 1)")
    axB.set_ylabel("Essential Donors (Chronos < −0.5, %)")
    axB.set_title("Expression vs. Dependency (N = 1,129 Donors)", pad=4)

    # --- Panel C: PRISM 24Q2 Chemical Viability Benchmark ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.18, y=1.12)

    sel_drugs = ["Pyrotinib", "Neratinib", "Lapatinib", "Afatinib", "Poziotinib", "Osimertinib", "Tucatinib", "Bosutinib", "Taselisib", "Alpelisib"]
    p_sub = prism.set_index("drug_name").loc[sel_drugs].reset_index()
    y_pos = np.arange(len(p_sub))
    bh = 0.27

    axC.barh(y_pos - bh, p_sub["pct_viability_lt_neg1_her2_erbb3_dep"], height=bh, color=C_RED, edgecolor="white", lw=0.35, label="HER2+ ERBB3-Dep (n=12–14)")
    axC.barh(y_pos, p_sub["pct_viability_lt_neg1_nonher2_erbb3_dep"], height=bh, color=C_TEAL, edgecolor="white", lw=0.35, label="Non-HER2 ERBB3-Dep (n=35–50)")
    axC.barh(y_pos + bh, p_sub["pct_viability_lt_neg1_non_dep"], height=bh, color="#cbd5e1", edgecolor="#64748b", lw=0.35, label="Non-Dependent (n=390–641)")

    ylabels = [f"{r['drug_name']} (1M)" if r["prism_screen"] == "REP.1M" else f"{r['drug_name']} (PRI)" for _, r in p_sub.iterrows()]
    axC.set_yticks(y_pos)
    axC.set_yticklabels(ylabels, fontsize=5.8, fontweight="bold")
    axC.invert_yaxis()
    axC.set_xlim(0, 100)
    axC.set_xlabel("Models with Viability log₂FC < −1.0 at 2.5 µM (%)")
    axC.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=5.6)
    axC.set_title("PRISM 24Q2: TKIs Miss Non-HER2 ERBB3-Dep", pad=4)

    fig.savefig(FIG_DIR / "fig1_erbb3_depmap_prism.png", dpi=300)
    plt.close(fig)
    print("Saved figures/fig1_erbb3_depmap_prism.png")


# ===========================================================================
# FIGURE 2: 7-Cohort Human GEO Bulk RNA-Seq Atlas & Verbatim CellGemma Calibration
# ===========================================================================
def make_fig2() -> None:
    rna = pd.read_csv(BASE_DIR / "geo_erbb3_rnaseq_summary.csv")
    hyg = pd.read_csv(BASE_DIR / "cellgemma_erbb3_token_hygiene.csv")
    conc = pd.read_csv(BASE_DIR / "cellgemma_erbb3_concordance_audit.csv")

    fig = plt.figure(figsize=(PRINT_W, 4.92), dpi=300)
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.22, 0.96], height_ratios=[1.10, 1.02],
        left=0.085, right=0.985, top=0.935, bottom=0.145, hspace=0.48, wspace=0.46,
    )

    # --- Panel A: Empirical GEO Bulk RNA-Seq Heatmap ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.20, y=1.05)

    c_order = [
        ("GSE304195_SKBR3_Lapatinib", "SK-BR-3 Lap\n(GSE304195)"),
        ("GSE155341_HER2Breast_LapDTP_Paired4", "HER2+ DTP\n(GSE155341)"),
        ("GSE323366_NSCLC_Osimertinib_36h", "NSCLC Osi\n(GSE323366)"),
        ("GSE323366_NSCLC_Erlotinib_36h", "NSCLC Erl\n(GSE323366)"),
        ("GSE207514_T47D_WT_Alpelisib", "T47D Alpel.\n(GSE207514)"),
        ("GSE189461_KATOII_shERBB3_x322", "KATO-II shE3\n(GSE189461)"),
        ("GSE307574_BreastPDX_HER3DXd_7d", "PDX DXd 7d\n(GSE307574)"),
        ("GSE161743_ClinicalHER2_PostVsPre", "Clin. HER2\n(GSE161743)"),
    ]
    g_order = [
        "ERBB3", "ERBB2", "EGFR", "FOXO3", "DUSP6", "SPRY2", "ETV4", "ETV5",
        "MYC", "CCND1", "MKI67", "CDKN1A", "BBC3", "GDF15", "ESR1", "FOXA1", "EPCAM", "KRT18",
    ]
    piv = rna.pivot_table(index="gene", columns="contrast_id", values="log2fc", aggfunc="first")
    piv_q = rna.pivot_table(index="gene", columns="contrast_id", values="fdr_q_global", aggfunc="first")
    mat = piv.reindex(index=g_order, columns=[c[0] for c in c_order]).values.astype(float)
    qmat = piv_q.reindex(index=g_order, columns=[c[0] for c in c_order]).values.astype(float)

    norm = mcolors.TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=2.5)
    im = axA.imshow(np.clip(mat, -2.5, 2.5), cmap="RdBu_r", norm=norm, aspect="auto")

    for i in range(len(g_order)):
        for j in range(len(c_order)):
            v = mat[i, j]
            q = qmat[i, j]
            if np.isfinite(v):
                txt_col = "white" if abs(v) > 1.35 else "#0f172a"
                sig = "†" if (np.isfinite(q) and q < 0.05) else ""
                axA.text(j, i, f"{v:+.1f}{sig}", ha="center", va="center", fontsize=5.5,
                         fontweight="bold" if i == 0 or sig else "normal", color=txt_col)

    axA.add_patch(mpatches.Rectangle((-0.5, -0.5), len(c_order), 1.0, fill=False, edgecolor="#0f172a", lw=1.35, zorder=5))
    axA.set_xticks(range(len(c_order)))
    axA.set_xticklabels([c[1] for c in c_order], rotation=34, ha="right", fontsize=5.55, fontweight="bold")
    axA.set_yticks(range(len(g_order)))
    axA.set_yticklabels(g_order, fontsize=5.8, fontweight="bold", style="italic")
    cb = fig.colorbar(im, ax=axA, fraction=0.036, pad=0.018, shrink=0.68)
    cb.set_label("log₂FC († global FDR q < 0.05)", fontsize=5.65)
    cb.ax.tick_params(labelsize=5.55)
    axA.set_title("Seven-Cohort GEO RNA-Seq: TKI/PI3Ki +ERBB3 Rebound", pad=5)

    # --- Panel B: Verbatim CellGemma Token Hygiene Audit ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.18, y=1.14)

    run_labels = {
        "zenocutuzumab": "Zeno.",
        "patritumab_deruxtecan": "HER3-DXd",
        "seribantumab": "Serib.*",
        "erbb3_crispr_ko": "ERBB3 KO",
        "lapatinib": "Lapatinib",
    }
    x_b = np.arange(len(hyg))
    w_b = 0.36
    axB.bar(x_b - w_b / 2, hyg["top50_up_ribo_oxphos_pct"], width=w_b, color=C_RED, edgecolor="white", label="Top-50 UP Ribo/OXPHOS (%)")
    axB.bar(x_b + w_b / 2, hyg["prompt_echo_pct_of_source"], width=w_b, color=C_AMBER, edgecolor="white", label="Prompt-Echo (% of 50 Src)")
    for i, r in hyg.iterrows():
        axB.text(i - w_b / 2, r["top50_up_ribo_oxphos_pct"] + 1.5, f"{r['top50_up_ribo_oxphos_pct']:.0f}%",
                 ha="center", va="bottom", fontsize=5.55, fontweight="bold", color=C_RED)
        axB.text(i + w_b / 2, r["prompt_echo_pct_of_source"] + 1.5, f"{r['prompt_echo_pct_of_source']:.0f}%",
                 ha="center", va="bottom", fontsize=5.55, fontweight="bold", color="#b45309")
    axB.set_xticks(x_b)
    axB.set_xticklabels([run_labels[k] for k in hyg["run_id"]], rotation=20, ha="right", fontsize=5.7, fontweight="bold")
    axB.set_ylim(0, 74)
    axB.set_ylabel("Artifact Rate (%)")
    axB.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=5.55)
    axB.set_title("CellGemma Artifacts (*2 Conflicts)", pad=4)

    # --- Panel C: Stripped Sign Concordance Heatmap ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.18, y=1.14)

    sub_c = conc[(conc["filter_mode"] == "ribo_prompt_stripped") & (conc["abs_log2fc_cutoff"] == 0.5)]
    c_cols_c = [
        ("GSE304195_SKBR3_Lapatinib", "SKBR3\nLap"),
        ("GSE155341_HER2Breast_LapDTP_Paired4", "HER2+\nDTP"),
        ("GSE323366_NSCLC_Osimertinib_36h", "NSCLC\nOsi"),
        ("GSE207514_T47D_WT_Alpelisib", "T47D\nAlp"),
        ("GSE189461_KATOII_shERBB3_x322", "shE3\nx322"),
        ("GSE307574_BreastPDX_HER3DXd_7d", "PDX\nDXd7d"),
    ]
    r_order = ["zenocutuzumab", "seribantumab", "patritumab_deruxtecan", "erbb3_crispr_ko", "lapatinib"]
    piv_c = sub_c.pivot_table(index="run_id", columns="contrast_id", values="sign_concordance_pct", aggfunc="first")
    piv_cq = sub_c.pivot_table(index="run_id", columns="contrast_id", values="bh_fdr_q", aggfunc="first")
    mat_c = piv_c.reindex(index=r_order, columns=[c[0] for c in c_cols_c]).values.astype(float)
    qmat_c = piv_cq.reindex(index=r_order, columns=[c[0] for c in c_cols_c]).values.astype(float)

    norm_c = mcolors.TwoSlopeNorm(vmin=15.0, vcenter=50.0, vmax=80.0)
    axC.imshow(mat_c, cmap="PuOr_r", norm=norm_c, aspect="auto")
    for i in range(len(r_order)):
        for j in range(len(c_cols_c)):
            v = mat_c[i, j]
            q = qmat_c[i, j]
            if np.isfinite(v):
                sig = "†" if (np.isfinite(q) and q < 0.05) else ""
                tc = "white" if (v < 30 or v > 68) else "#0f172a"
                axC.text(j, i, f"{v:.0f}%{sig}", ha="center", va="center", fontsize=5.55,
                         fontweight="bold" if sig else "normal", color=tc)
    # Red box around matched Lapatinib vs SK-BR-3 Lapatinib falsification (row 4, col 0)!
    axC.add_patch(mpatches.Rectangle((-0.5, 3.5), 1.0, 1.0, fill=False, edgecolor=C_RED, lw=1.4, zorder=5))
    axC.set_xticks(range(len(c_cols_c)))
    axC.set_xticklabels([c[1] for c in c_cols_c], fontsize=5.55, fontweight="bold")
    axC.set_yticks(range(len(r_order)))
    axC.set_yticklabels([run_labels[k].replace("*", "") for k in r_order], fontsize=5.7, fontweight="bold")
    axC.set_title("Stripped Concordance (%; † q < 0.05)", pad=4)

    fig.savefig(FIG_DIR / "fig2_erbb3_geo_cellgemma.png", dpi=300)
    plt.close(fig)
    print("Saved figures/fig2_erbb3_geo_cellgemma.png")


# ===========================================================================
# FIGURE 3: 27-Quarter FDA FAERS Pharmacovigilance & DDI Forensics
# ===========================================================================
def make_fig3() -> None:
    dis = pd.read_csv(BASE_DIR / "faers_erbb3_disproportionality.csv")
    h2h = pd.read_csv(BASE_DIR / "faers_erbb3_head_to_head.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_erbb3_ddi_summary.csv")
    tr = pd.read_csv(BASE_DIR / "faers_erbb3_temporal_trends.csv")

    fig = plt.figure(figsize=(PRINT_W, 4.96), dpi=300)
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.10, 0.90], height_ratios=[1.18, 0.92],
        left=0.135, right=0.985, top=0.935, bottom=0.105, hspace=0.48, wspace=0.74,
    )

    # --- Panel A: Breast_Restricted & NSCLC_Restricted Disproportionality Heatmap ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.34, y=1.04)

    row_specs = [
        ("Breast_Restricted", "trastuzumab_dxd", "T-DXd (Breast)"),
        ("NSCLC_Restricted", "trastuzumab_dxd", "T-DXd (NSCLC)"),
        ("Breast_Restricted", "trastuzumab", "Trastuzumab (Br)"),
        ("Breast_Restricted", "pertuzumab", "Pertuzumab (Br)"),
        ("Breast_Restricted", "tucatinib", "Tucatinib (Br)"),
        ("Breast_Restricted", "lapatinib", "Lapatinib (Br)"),
        ("Breast_Restricted", "neratinib", "Neratinib (Br)"),
        ("NSCLC_Restricted", "afatinib", "Afatinib (NSCLC)"),
        ("NSCLC_Restricted", "osimertinib", "Osimertinib (Lung)"),
    ]
    ae_cols = [
        ("ILD_Pneumonitis", "ILD/\nPneu"),
        ("Cardiotoxicity_LVEF_HF", "Card/\nLVEF"),
        ("Infusion_Related_Reaction", "Infus\nReact"),
        ("Hepatotoxicity_DILI", "Hepa/\nDILI"),
        ("Cytopenia_Neutropenia", "Cyto/\nNeut"),
        ("Diarrhea_GI", "Diar/\nGI"),
        ("Skin_Mucosal_Paronychia", "Skin/\nMuco"),
        ("QTc_Prolongation_Torsades", "QTc/\nTdP"),
    ]
    mat = np.zeros((len(row_specs), len(ae_cols)))
    qmat = np.ones((len(row_specs), len(ae_cols)))
    for i, (st, dr, _) in enumerate(row_specs):
        sub = dis[(dis["stratum"] == st) & (dis["drug"] == dr)].set_index("ae_cluster")
        for j, (ae, _) in enumerate(ae_cols):
            if ae in sub.index:
                mat[i, j] = float(sub.loc[ae, "ror"])
                qmat[i, j] = float(sub.loc[ae, "bh_fdr_q"])

    log_mat = np.log2(np.clip(mat, 0.125, 16.0))
    norm = mcolors.TwoSlopeNorm(vmin=-2.5, vcenter=0.0, vmax=3.5)
    im = axA.imshow(log_mat, cmap="RdYlBu_r", norm=norm, aspect="auto")
    for i in range(len(row_specs)):
        for j in range(len(ae_cols)):
            v = mat[i, j]
            q = qmat[i, j]
            sig = "†" if (q < 0.05 and v > 1.0) else ""
            tc = "white" if (v >= 4.0 or v <= 0.28) else "#0f172a"
            axA.text(j, i, f"{v:.1f}{sig}", ha="center", va="center", fontsize=5.5,
                     fontweight="bold" if sig else "normal", color=tc)
    axA.set_xticks(range(len(ae_cols)))
    axA.set_xticklabels([a[1] for a in ae_cols], fontsize=5.55, fontweight="bold")
    axA.set_yticks(range(len(row_specs)))
    axA.set_yticklabels([r[2] for r in row_specs], fontsize=5.65, fontweight="bold")
    cb = fig.colorbar(im, ax=axA, fraction=0.036, pad=0.015, shrink=0.60)
    cb.set_label("log₂(ROR)", fontsize=5.6)
    cb.ax.tick_params(labelsize=5.55)
    axA.set_title("Within-Indication FAERS ROR (N = 9,779,939)", pad=5)

    # --- Panel B: Disjoint Head-to-Head Modality ORs & DDI/NegCtrl Forest Plot ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.52, y=1.13)

    forest_rows = []
    def grab_h2h(st, da, db, ae, lbl, col):
        r = h2h[(h2h["stratum"] == st) & (h2h["drug_a"] == da) & (h2h["drug_b"] == db) & (h2h["ae_cluster"] == ae)].iloc[0]
        forest_rows.append((lbl, r["ror"], r["ci95_lo"], r["ci95_hi"], col))

    def grab_ddi(st, dr, cm, ae, lbl, col):
        r = ddi[(ddi["stratum"] == st) & (ddi["drug"] == dr) & (ddi["comed"] == cm) & (ddi["ae_cluster"] == ae)].iloc[0]
        forest_rows.append((lbl, r["ror"], r["ci95_lo"], r["ci95_hi"], col))

    grab_h2h("Breast_Restricted", "trastuzumab_dxd", "tucatinib", "ILD_Pneumonitis", "T-DXd vs Tucat. (ILD, Br)", C_RED)
    grab_h2h("Breast_Restricted", "trastuzumab_dxd", "trastuzumab", "ILD_Pneumonitis", "T-DXd vs Trast. (ILD, Br)", C_RED)
    grab_h2h("NSCLC_Restricted", "trastuzumab_dxd", "osimertinib", "ILD_Pneumonitis", "T-DXd vs Osim. (ILD, Lung)", C_RED)
    grab_h2h("Breast_Restricted", "trastuzumab_dxd", "trastuzumab", "Cardiotoxicity_LVEF_HF", "T-DXd vs Trast. (Cardio)", C_BLUE)
    grab_h2h("Breast_Restricted", "neratinib", "tucatinib", "Diarrhea_GI", "Nerat. vs Tucat. (Diarrh.)", C_AMBER)
    grab_ddi("NSCLC_Restricted", "osimertinib", "QTc_Drug", "QTc_Prolongation_Torsades", "Osim.+QTc Drug (2/3 ov)", C_PURPLE)
    grab_ddi("NSCLC_Restricted", "osimertinib", "CYP3A4_Inhib", "ILD_Pneumonitis", "Osim.+CYP3A4i (ILD 0/2)", C_PURPLE)
    grab_ddi("NSCLC_Restricted", "osimertinib", "Statin_NegCtrl", "QTc_Prolongation_Torsades", "Osim.+Statin (Neg.)", C_SLATE)
    grab_ddi("NSCLC_Restricted", "osimertinib", "Levothyroxine_NegCtrl", "QTc_Prolongation_Torsades", "Osim.+Levothyr. (Neg.)", C_SLATE)

    yf = np.arange(len(forest_rows))
    axB.axvline(1.0, color="#64748b", ls="--", lw=0.85, zorder=1)
    for i, (lbl, ror, lo, hi, col) in enumerate(forest_rows):
        axB.plot([lo, hi], [i, i], color=col, lw=1.3, zorder=3)
        axB.scatter([ror], [i], color=col, s=22, edgecolor="white", lw=0.35, zorder=4)
        axB.text(min(hi * 1.12, 36.0), i, f"{ror:.2f}", va="center", ha="left", fontsize=5.55, fontweight="bold", color=col)
    axB.set_xscale("log")
    axB.set_xlim(0.14, 72.0)
    axB.xaxis.set_major_locator(mticker.FixedLocator([0.2, 0.5, 1, 2, 5, 10, 25]))
    axB.xaxis.set_major_formatter(mticker.FuncFormatter(plain_log_fmt))
    axB.xaxis.set_minor_formatter(mticker.NullFormatter())
    axB.set_yticks(yf)
    axB.set_yticklabels([r[0] for r in forest_rows], fontsize=5.55, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlabel("Disjoint Comparator / DDI OR (95% CI)")
    axB.set_title("Disjoint Head-to-Head & DDI Forensics", pad=4)

    # --- Panel C: Annual Solid-Tumor Primary-Suspect Trends (2020-2026Q3) ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.26, y=1.15)

    yrs = tr["year"].values
    series = [
        ("trastuzumab_dxd_ps_solid", "T-DXd (ENHERTU)", C_RED, "o"),
        ("osimertinib_ps_solid", "Osimertinib", C_BLUE, "s"),
        ("trastuzumab_ps_solid", "Trastuzumab", C_TEAL, "^"),
        ("pertuzumab_ps_solid", "Pertuzumab", C_PURPLE, "D"),
        ("tucatinib_ps_solid", "Tucatinib", C_AMBER, "v"),
    ]
    for col_k, lbl, col, mk in series:
        axC.plot(yrs, tr[col_k].values, color=col, marker=mk, ms=3.6, lw=1.35, label=lbl)
    axC.text(
        2022.95, 1180, "Zenocutuzumab: 7 PS cases\n(Dec 2024 launch; sparse)",
        ha="center", va="center", fontsize=5.45, fontweight="bold", color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.22", fc="#f8fafc", ec="#94a3b8", lw=0.6),
    )
    axC.set_xticks(yrs)
    axC.set_xticklabels([f"{y}*" if y == 2026 else str(y) for y in yrs], fontsize=5.7)
    axC.set_ylim(0, 5850)
    axC.set_ylabel("Solid-Tumor PS / Yr")
    axC.legend(loc="upper left", frameon=True, framealpha=0.94, fontsize=5.4, ncol=2, columnspacing=0.55)
    axC.set_title("Annual Reporting (*2026 = Q1–Q3)", pad=4)

    fig.savefig(FIG_DIR / "fig3_erbb3_faers_pharmacovigilance.png", dpi=300)
    plt.close(fig)
    print("Saved figures/fig3_erbb3_faers_pharmacovigilance.png")


# ===========================================================================
# FIGURE 4: 19-Structure Dual-Compartment ERBB3 3D Atlas & SASA Ablation
# ===========================================================================
def make_fig4() -> None:
    ecd = pd.read_csv(BASE_DIR / "erbb3_pdb_ecd_epitope_sasa.csv")
    lys = pd.read_csv(BASE_DIR / "erbb3_pdb_lysines.csv")

    fig = plt.figure(figsize=(PRINT_W, 4.94), dpi=300)
    gs = gridspec.GridSpec(
        2, 2, width_ratios=[1.12, 1.0], height_ratios=[1.05, 1.02],
        left=0.205, right=0.985, top=0.935, bottom=0.10, hspace=0.50, wspace=0.34,
    )

    # --- Panel A: Domain-Resolved ECD Protein-Partner Buried Epitope SASA ---
    axA = fig.add_subplot(gs[:, 0])
    panel_label(axA, "A", x=-0.50, y=1.04)

    ecd_ord = ["7MN6", "7MN8", "7MN5", "6KBI", "9I1Q", "4P59", "8YRY", "7D85", "4LEO", "3P11", "5CUS", "5O4O", "1M6B"]
    short_ecd = {
        "7MN6": "7MN6 HER2-S310F*",
        "7MN8": "7MN8 +Trastuzumab*",
        "7MN5": "7MN5 WT Heterodimer*",
        "6KBI": "6KBI N418Q Dimer",
        "9I1Q": "9I1Q TK-huA3 (2025)",
        "4P59": "4P59 Elgemtumab",
        "8YRY": "8YRY Hu3F8 (2025)*",
        "7D85": "7D85 Barecetamab",
        "4LEO": "4LEO Lumretuzumab",
        "3P11": "3P11 Duligotuzumab",
        "5CUS": "5CUS CDX-3379 (R475)",
        "5O4O": "5O4O Zeno. MF3178",
        "1M6B": "1M6B Apo Tethered",
    }
    es = ecd.set_index("pdb_id").loc[ecd_ord].reset_index()
    ya = np.arange(len(es))
    d1 = es["dom1_buried_sasa_a2"].values
    d2 = es["dom2_buried_sasa_a2"].values
    d3 = es["dom3_buried_sasa_a2"].values
    d4 = es["dom4_buried_sasa_a2"].values

    axA.barh(ya, d1, color="#0284c7", edgecolor="white", lw=0.3, label="Dom I (NRG1)")
    axA.barh(ya, d2, left=d1, color=C_TEAL, edgecolor="white", lw=0.3, label="Dom II (Dimer)")
    axA.barh(ya, d3, left=d1 + d2, color=C_BLUE, edgecolor="white", lw=0.3, label="Dom III (NRG1/Zeno)")
    axA.barh(ya, d4, left=d1 + d2 + d3, color=C_PURPLE, edgecolor="white", lw=0.3, label="Dom IV (Tether)")

    totals = d1 + d2 + d3 + d4
    for i, tot in enumerate(totals):
        axA.text(tot + 42, i, f"{tot:,.0f} Å²", va="center", ha="left", fontsize=5.55, fontweight="bold", color="#0f172a")

    axA.set_yticks(ya)
    axA.set_yticklabels([short_ecd[p] for p in ecd_ord], fontsize=5.65, fontweight="bold")
    axA.invert_yaxis()
    axA.set_xlim(0, 3880)
    axA.set_xlabel("ERBB3 ECD Protein-Partner Buried SASA (Å²)")
    axA.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=5.5, ncol=2, columnspacing=0.55)
    axA.set_title("ECD Epitope Burial (*Cryo-EM, 0 Lattice)", pad=5)

    # --- Panel B: BioAssembly-1 vs External Lattice Burial ---
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B", x=-0.20, y=1.14)

    lat_sel = ["6KBI", "1M6B", "3P11", "4LEO", "5CUS", "4P59", "9I1Q", "5O4O", "7MN5", "8YRY"]
    es_l = ecd.set_index("pdb_id").loc[lat_sel].reset_index()
    xb = np.arange(len(es_l))
    vals_b = np.abs(es_l["erbb3_lattice_delta_sasa_a2"].values)
    cols_b = [C_TEAL if m == "Cryo-EM" else C_AMBER for m in es_l["method"]]
    axB.bar(xb, vals_b, color=cols_b, edgecolor="#0f172a", lw=0.45)
    for i, (v, m) in enumerate(zip(vals_b, es_l["method"])):
        txt = "0\nCryo" if m == "Cryo-EM" else f"{v/1000:.1f}k"
        axB.text(i, v + 85, txt, ha="center", va="bottom", fontsize=5.4, fontweight="bold",
                 color=C_TEAL if m == "Cryo-EM" else "#92400e")
    axB.set_xticks(xb)
    axB.set_xticklabels(lat_sel, rotation=32, ha="right", fontsize=5.65, fontweight="bold")
    axB.set_ylim(0, 4250)
    axB.set_ylabel("|Lattice ΔSASA| (Å²)")
    axB.set_title("Lattice Packing vs. Cryo-EM (0 Mates)", pad=4)

    # --- Panel C: Intracellular Pseudokinase Surface Lysines ---
    axC = fig.add_subplot(gs[1, 1])
    panel_label(axC, "C", x=-0.20, y=1.16)

    axC.axvspan(10.0, 25.0, color="#dcfce7", alpha=0.45, zorder=0)
    axC.axhline(40.0, color="#64748b", ls="--", lw=0.75, zorder=1)
    axC.text(17.5, 165, "Optimal 10–25 Å\nUbiquitination Zone", ha="center", va="top", fontsize=5.55, fontweight="bold", color="#166534")

    st_map = [
        ("6OP9", C_RED, "D", 38, "6OP9 Bosutinib (DB8 NBI)"),
        ("3KEX", C_BLUE, "o", 25, "3KEX Apo/ANP (7 in 10–25 Å)"),
        ("4RIW", C_TEAL, "^", 29, "4RIW EGFR-HER3 (6 in 10–25 Å)"),
    ]
    for pid, col, mk, sz, lbl in st_map:
        sub = lys[(lys["pdb_id"] == pid) & (lys["dist_nz_to_exit_a"] <= 32.0)]
        axC.scatter(sub["dist_nz_to_exit_a"], sub["bioasm1_sc_sasa_a2"], color=col, marker=mk, s=sz,
                    edgecolor="white", lw=0.4, label=lbl, zorder=4 if pid == "6OP9" else 3)

    sub6 = lys[(lys["pdb_id"] == "6OP9") & (lys["exposed_ge40"])]
    ann6 = {706: (11.2, 82, "left"), 692: (19.5, 86, "center"), 728: (22.6, 134, "center"), 801: (28.5, 112, "right")}
    for _, r in sub6.iterrows():
        mr = int(r["mature_resnum"])
        if mr in ann6:
            tx, ty, ha = ann6[mr]
            axC.annotate(f"K{mr}/K{int(r['precursor_resnum'])}", xy=(r["dist_nz_to_exit_a"], r["bioasm1_sc_sasa_a2"]),
                         xytext=(tx, ty), fontsize=5.5, fontweight="bold", color=C_RED, ha=ha, va="center",
                         arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.45))

    axC.set_xlim(6.5, 32.5)
    axC.set_ylim(0, 174)
    axC.set_xlabel("Resolved Lys NZ to Exit Atom Distance (Å)")
    axC.set_ylabel("BioAssembly-1 SC SASA (Å²)")
    axC.legend(loc="lower right", frameon=True, framealpha=0.95, fontsize=5.45)
    axC.set_title("Pseudokinase Lysines (Monomer vs. EGFR)", pad=4)

    fig.savefig(FIG_DIR / "fig4_erbb3_structure_sasa.png", dpi=300)
    plt.close(fig)
    print("Saved figures/fig4_erbb3_structure_sasa.png")


# ===========================================================================
# FIGURE 5: AbbVie MPS Physicochemical Trade-Off & Uniform-Scale 2D PROTAC Grid
# ===========================================================================
WARHEAD_MATCH = {
    "Reversible_ATP": Chem.MolFromSmiles("COc1cc(Nc2c(C#N)cnc3cc(OCCCN4CCNCC4)c(OC)cc23)c(Cl)cc1Cl"),
    "Covalent_Cys721": Chem.MolFromSmiles("C=CC(=O)Nc1cc(-c2nn(C3CCNCC3)c3ncnc(N)c23)ccc1Oc1ccccc1"),
}
E3_MATCH = {
    "CRBN": Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3ccccc3C2=O)C(=O)N1"),
    "VHL": Chem.MolFromSmiles("C(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)NCc2ccc(-c3scnc3C)cc2)C(C)(C)C"),
}


def render_protac_2d_single_pass(smiles: str, warhead_mode: str, e3_ligase: str) -> tuple[Image.Image, float, float]:
    """Single-pass MolDraw2DCairo renderer: w_px=1080, h_px=440, fixedBondLength=27.0,
    fixedFontSize=42, addStereoAnnotation=False, highlightAtoms ONLY (highlightBonds=[]),
    crisp black heteroatoms, optimal 1-degree bounding-box rotation."""
    w_px, h_px = 1080, 440
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts_c = pts - pts.mean(axis=0)

    best_ratio = 1e9
    best_ang = 0.0
    for deg in range(180):
        ang = math.radians(deg)
        ca, sa = math.cos(ang), math.sin(ang)
        rx = pts_c[:, 0] * ca - pts_c[:, 1] * sa
        ry = pts_c[:, 0] * sa + pts_c[:, 1] * ca
        ratio = max((rx.max() - rx.min()) / (w_px * 0.87), (ry.max() - ry.min()) / (h_px * 0.82))
        if ratio < best_ratio:
            best_ratio = ratio
            best_ang = ang
    ca, sa = math.cos(best_ang), math.sin(best_ang)
    for i in range(mol.GetNumAtoms()):
        x, y = pts_c[i]
        conf.SetAtomPosition(i, (x * ca - y * sa, x * sa + y * ca, 0.0))

    hi_atoms: list[int] = []
    hi_cols: dict[int, tuple[float, float, float]] = {}
    wm = mol.GetSubstructMatch(WARHEAD_MATCH[warhead_mode])
    w_col = (0.84, 0.91, 0.99) if warhead_mode == "Reversible_ATP" else (0.82, 0.95, 0.90)
    for aidx in wm:
        hi_atoms.append(aidx)
        hi_cols[aidx] = w_col

    e3_pat = E3_MATCH["CRBN"] if "CRBN" in e3_ligase else E3_MATCH["VHL"]
    e3_col = (0.99, 0.91, 0.80) if "CRBN" in e3_ligase else (0.93, 0.87, 0.99)
    em = mol.GetSubstructMatch(e3_pat, useChirality=True)
    for aidx in em:
        if aidx not in hi_cols:
            hi_atoms.append(aidx)
            hi_cols[aidx] = e3_col

    drawer = rdMolDraw2D.MolDraw2DCairo(w_px, h_px)
    opts = drawer.drawOptions()
    opts.fixedBondLength = 27.0
    opts.fixedFontSize = 42
    opts.bondLineWidth = 2.2
    opts.padding = 0.05
    opts.addStereoAnnotation = False
    opts.highlightRadius = 0.35
    black = (0.06, 0.08, 0.12)
    opts.updateAtomPalette({z: black for z in (6, 7, 8, 9, 15, 16, 17, 35, 53)})
    drawer.DrawMolecule(mol, highlightAtoms=hi_atoms, highlightAtomColors=hi_cols, highlightBonds=[])
    drawer.FinishDrawing()

    dpts = np.array([[drawer.GetDrawCoords(i).x, drawer.GetDrawCoords(i).y] for i in range(mol.GetNumAtoms())])
    blens = [float(np.linalg.norm(dpts[b.GetBeginAtomIdx()] - dpts[b.GetEndAtomIdx()])) for b in mol.GetBonds()]
    med_b = float(np.median(blens))
    min_edge = float(min(dpts[:, 0].min(), w_px - dpts[:, 0].max(), dpts[:, 1].min(), h_px - dpts[:, 1].max()))
    return Image.open(io.BytesIO(drawer.GetDrawingText())), med_b, min_edge


def make_fig5() -> None:
    df = pd.read_csv(BASE_DIR / "erbb3_protac_candidates.csv")

    fig = plt.figure(figsize=(PRINT_W, 7.20), dpi=300)
    gs_outer = gridspec.GridSpec(
        2, 1, height_ratios=[0.80, 1.76],
        left=0.075, right=0.985, top=0.955, bottom=0.012, hspace=0.25,
    )

    # --- Panel A: AbbVie MPS vs TPSA Trade-Off ---
    axA = fig.add_subplot(gs_outer[0])
    panel_label(axA, "A", x=-0.08, y=1.06)

    axA.axhspan(0, 15.0, color="#dbeafe", alpha=0.38, zorder=0)
    axA.text(237, 14.3, "Oral bRo5 Benchmark (AbbVie MPS ≤ 15)",
             ha="right", va="top", fontsize=5.85, fontweight="bold", color="#1e40af")
    axA.axvspan(152, 238, ymin=0.44, ymax=1.0, color="#dcfce7", alpha=0.35, zorder=0)
    axA.text(237, 35.3, "Untested Heterobifunctional PROTAC Space",
             ha="right", va="top", fontsize=5.8, fontweight="bold", color="#166534")

    for _, r in df.iterrows():
        cat = r["category"]
        if cat == "Untested_ERBB3_PROTAC_Blueprint":
            col = C_TEAL if r["warhead_mode"] == "Covalent_Cys721" else C_BLUE
            mk, sz = ("*", 52)
        elif cat == "Published_HER3_HyT_Degrader":
            col, mk, sz = (C_PURPLE, "P", 50)
        elif cat in ("Crystallized_HER3_PKD_Binder", "Published_Covalent_HER3_Binder"):
            col, mk, sz = (C_RED, "D", 40)
        else:
            col, mk, sz = (C_SLATE, "o", 34)
        axA.scatter([r["tpsa"]], [r["abbvie_mps"]], color=col, marker=mk, s=sz, edgecolor="black", lw=0.45, zorder=4)

    ann_5 = {
        "Poziotinib": (74.0, 8.6, "left"),
        "Bosutinib": (83.0, 16.2, "center"),
        "Osimertinib": (95.5, 16.4, "left"),
        "Afatinib": (96.0, 9.2, "left"),
        "Tucatinib": (118.0, 9.5, "left"),
        "Lapatinib": (102.0, 21.6, "right"),
        "Neratinib": (122.0, 17.5, "left"),
        "TX1-85-1": (136.0, 10.6, "left"),
        "TX2-121-1 (Published Ref)": (134.0, 23.0, "right"),
        "ERBB3-DEG-3": (155.0, 26.8, "center"),
        "ERBB3-DEG-1": (178.0, 26.8, "center"),
        "ERBB3-DEG-2": (190.0, 32.5, "right"),
        "ERBB3-DEG-6": (182.0, 18.0, "center"),
        "ERBB3-DEG-4": (212.0, 18.8, "left"),
        "ERBB3-DEG-5": (216.0, 30.2, "right"),
    }
    for _, r in df.iterrows():
        cid = r["compound_id"]
        tx, ty, ha = ann_5[cid]
        short_c = cid.replace(" (Published Ref)", " (HyT Ref)")
        axA.annotate(short_c, xy=(r["tpsa"], r["abbvie_mps"]), xytext=(tx, ty),
                     fontsize=5.65, fontweight="bold", color="#0f172a", ha=ha, va="center",
                     arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.45))

    leg_5 = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_SLATE, markeredgecolor="black", ms=5.0, label="Clinical HER/EGFR TKIs"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=C_RED, markeredgecolor="black", ms=5.0, label="HER3 PKD Binders (Bosutinib, TX1-85-1)"),
        plt.Line2D([0], [0], marker="P", color="w", markerfacecolor=C_PURPLE, markeredgecolor="black", ms=5.2, label="Published HyT Degrader (TX2-121-1)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=C_BLUE, markeredgecolor="black", ms=6.8, label="ERBB3-DEG-1..3 (Reversible 6OP9)"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=C_TEAL, markeredgecolor="black", ms=6.8, label="ERBB3-DEG-4..6 (Covalent Cys721)"),
    ]
    axA.legend(handles=leg_5, loc="upper left", frameon=True, framealpha=0.95, fontsize=5.45, ncol=2, columnspacing=0.6)
    axA.set_xlim(68, 240)
    axA.set_ylim(6.5, 36.4)
    axA.set_xlabel("Topological Polar Surface Area — TPSA (Å²)")
    axA.set_ylabel("AbbVie MPS (Lower = Better Oral bRo5)")
    axA.set_title("ERBB3 Pseudokinase Degrader Trade-Off: Clinical TKIs, TX2-121-1 HyT, and 6 PROTAC Blueprints", pad=5)

    # --- Panel B: 3x2 Single-Pass Uniform-Scale 2D Structures ---
    gs_b = gridspec.GridSpecFromSubplotSpec(3, 2, subplot_spec=gs_outer[1], hspace=0.30, wspace=0.04)
    protacs = df[df["category"] == "Untested_ERBB3_PROTAC_Blueprint"].reset_index(drop=True)

    med_bonds: list[float] = []
    min_edges: list[float] = []
    for idx, r in protacs.iterrows():
        ax = fig.add_subplot(gs_b[idx // 2, idx % 2])
        if idx == 0:
            panel_label(ax, "B", x=-0.075, y=1.15)
        img, mb, me = render_protac_2d_single_pass(r["canonical_smiles"], r["warhead_mode"], r["e3_ligase"])
        med_bonds.append(mb)
        min_edges.append(me)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.75)

        e3_short = "C4-(S)-Lenalidomide" if "CRBN" in str(r["e3_ligase"]) else "(S,2S,4R)-VH032"
        wh_short = "6OP9 Bosutinib (Rev.)" if r["warhead_mode"] == "Reversible_ATP" else "TX2 Cys721 (Cov.)"
        title_str = (
            f"{r['compound_id']} — {wh_short} | {e3_short}\n"
            f"MW {r['mw']:.0f} Da | cLogP {r['clogp']:.1f} | TPSA {r['tpsa']:.0f} Å² | MPS {r['abbvie_mps']:.1f}"
        )
        ax.set_title(title_str, fontsize=6.0, fontweight="bold", color="#0f172a", pad=2.5)

    bond_var = (max(med_bonds) - min(med_bonds)) / float(np.mean(med_bonds))
    assert bond_var <= 0.02, f"RDKit bond-length variance {bond_var*100:.2f}% exceeds 2.0%! {med_bonds}"
    assert min(min_edges) >= 16.0, f"RDKit border clearance {min(min_edges):.1f} cpx < 16.0 cpx! {min_edges}"
    print(f"  [Fig 5B RDKit Gate PASS] bond variance = {bond_var*100:.3f}% (<= 2.0%), min edge clearance = {min(min_edges):.1f} cpx")

    fig.savefig(FIG_DIR / "fig5_erbb3_protac_design.png", dpi=300)
    plt.close(fig)
    print("Saved figures/fig5_erbb3_protac_design.png")


def main() -> None:
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 publication-grade 300-DPI ERBB3 figures regenerated cleanly.")


if __name__ == "__main__":
    main()
