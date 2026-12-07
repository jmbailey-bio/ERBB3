#!/usr/bin/env python3
"""Compile ERBB3_Translational_Pharmacology_Preprint.md into a publication-grade 300-DPI PDF.

Rewrites all relative repository links to public GitHub HTTPS URLs, embeds all five 300-DPI
figures as inline base64 PNGs at native 100% print scale (7.44 in) with properly HTML-escaped
& italicized captions, enforces non-wrapping exponents/CIs/statistical operators/PMIDs/InChIKeys
cleanly without nested spans, uses offline headless Chrome teardown flags, and asserts via
PyMuPDF that ZERO local filesystem URIs remain and all text spans are >= 5.5 pt.
"""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "ERBB3_Translational_Pharmacology_Preprint.md"
PDF_PATH = BASE_DIR / "ERBB3_Translational_Pharmacology_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

GITHUB_BLOB_BASE = "https://github.com/jmbailey-bio/ERBB3/blob/main/"
PAPER_TITLE = (
    "Dual-Compartment Translational Pharmacology of Pseudokinase ERBB3: "
    "Genomics, Compensatory Transcriptomics, Pharmacovigilance, and Structure-Guided Degrader Design"
)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

# All '<' and '>' in literal caption text are HTML-escaped (&lt; / &gt;)
FIGURE_CAPTIONS = {
    "figures/fig1_erbb3_depmap_prism.png": (
        "Figure 1. Broad DepMap 24Q4 GRCh38 Exon/sgRNA Map, Expression–Dependency Decoupling, and PRISM 24Q2 Chemical "
        "Viability Benchmark. (A) GRCh38 exon architecture of <em>ERBB3</em> (NM_001982.4, 28 exons): all 13/13 Avana (4/4 Exons 2–3), "
        "KY (5/5 Exons 2–3), and Humagne (4/4 Exons 7/10/13/17) spacers cut upstream of the transmembrane helix, pseudokinase domain "
        "(C740/mature C721, H759, N834), and six C-terminal YXXM PI3K-docking motifs. (B) Median <em>ERBB3</em> expression versus "
        "genetic essentiality across 1,129 unique patient donors (after collapsing 41 duplicated PatientIDs incl. AU565/SK-BR-3 PT-8CE6ah "
        "and OC314/OC316 PT-3doOpy), contrasting HER2+ breast (40.0%) and head-and-neck (35.5%, <em>q</em> = 3.15 × 10⁻¹¹) against "
        "colorectal/bowel cancer (peak median expression 6.11 log₂[TPM+1] yet 0.0% essentiality, 0/61 donors). (C) PRISM 24Q2 viability "
        "reductions (% log₂FC &lt; −1.0 at 2.5 µM across REP.1M [1M] and REP.PRIMARY [PRI]), demonstrating sharp activity loss of HER2/pan-HER "
        "TKIs and ATP-site binder bosutinib in non-HER2 <em>ERBB3</em>-dependent models."
    ),
    "figures/fig2_erbb3_geo_cellgemma.png": (
        "Figure 2. Seven-Cohort Human NCBI GEO Bulk RNA-Seq Atlas and Verbatim CellGemma Empirical Calibration. (A) Uniformly reanalyzed "
        "empirical log₂ fold-change heatmap (TwoSlopeNorm vcenter = 0.0; † genome-wide BH-FDR <em>q</em> &lt; 0.05) confirming unanimous "
        "compensatory <em>ERBB3</em> transcriptional rebound under lapatinib (GSE304195 +0.83; GSE155341 +0.73), osimertinib (+1.40) and "
        "erlotinib (+1.37, GSE323366), and alpelisib (+0.69, GSE207514), contrasted with shERBB3 silencing (GSE189461 −2.95), HER3-DXd "
        "<em>CDKN1A</em> induction in 10 paired PDXs (GSE307574 +0.63), and clinical biopsy epithelial cellularity loss (GSE161743 <em>EPCAM</em> −1.76). "
        "(B) Verbatim CellGemma artifact audit across all five 512-token runs showing 58% and 52% top-50 upregulated ribosomal/OXPHOS "
        "inflation in <em>ERBB3</em> KO and lapatinib and two internal sign conflicts (<em>BCL2L1</em>, <em>THBS1</em>) in seribantumab. "
        "(C) Ribo/prompt-stripped sign concordance (|log₂FC| ≥ 0.5; † BH-FDR <em>q</em> &lt; 0.05), highlighting direct biological "
        "falsification of matched lapatinib versus GSE304195 (21.6%, OR = 0.067, <em>q</em> = 1.88 × 10⁻¹², red box)."
    ),
    "figures/fig3_erbb3_faers_pharmacovigilance.png": (
        "Figure 3. Twenty-Seven-Quarter Primary FDA FAERS Pharmacovigilance (2020Q1–2026Q3, N = 9,779,939 Surviving Cases After Purging "
        "60,429 Deleted Reports) Across HER-Family Oncology Modalities. (A) Strict competing-diagnosis-excluded Breast_Restricted "
        "(N = 164,875) and NSCLC_Restricted (N = 93,527) within-stratum ROR matrix († BH-FDR <em>q</em> &lt; 0.05 and ROR &gt; 1.0) "
        "contrasting trastuzumab deruxtecan ILD/pneumonitis (ROR = 6.66 Breast; 4.24 NSCLC), trastuzumab cardiotoxicity (4.84), "
        "tucatinib hepatotoxicity (1.90) and diarrhea (5.44), neratinib diarrhea (13.85), afatinib diarrhea (6.07) and skin/mucosal (4.42), "
        "and osimertinib QTc prolongation (3.14). (B) Strictly disjoint (0-overlap) head-to-head modality ORs and NSCLC DDI forensics "
        "(95% CI, plain-number log axis), including T-DXd vs. osimertinib NSCLC ILD (OR = 6.72, <em>q</em> = 2.70 × 10⁻³⁷), osimertinib + "
        "QTc drug (OR = 6.86, 2/3 THER overlapping), statin comorbidity flag (OR = 3.15), levothyroxine null control (OR = 1.43), and "
        "protopathic CYP3A4i-ILD (OR = 5.57, 0/2 THER overlapping). (C) Annual solid-tumor primary-suspect reporting (*2026 = Q1–Q3 only; "
        "zenocutuzumab remains sparse at 7 global PS cases post-Dec 2024 launch)."
    ),
    "figures/fig4_erbb3_structure_sasa.png": (
        "Figure 4. Nineteen-Structure Dual-Compartment Human ERBB3 3D Structural Atlas (15 X-Ray, 4 Cryo-EM) and Biological-Assembly "
        "Versus Lattice SASA Ablation. (A) Exact 160-point Fibonacci Shrake–Rupley protein-partner buried SASA (Å²) across Domains I–IV "
        "(separating covalent N-linked glycans), contrasting cryo-EM HER2–HER3–NRG1β (7MN5 2,357 Å² vs. oncogenic HER2-S310F 7MN6 "
        "3,063 Å², +732 Å² Domain II gain; trastuzumab-bound 7MN8 3,033 Å²) against clinical anti-HER3 Fabs including zenocutuzumab arm "
        "MF3178 (5O4O, pure Domain III 429 Å²), duligotuzumab (3P11), barecetamab (7D85), lumretuzumab (4LEO), elgemtumab (4P59 Dom II+IV), "
        "and CDX-3379 (5CUS burying R475). (B) External crystallographic lattice packing burial (−797 to −3,526 Å² on X-ray crystals) "
        "versus exact 0.0 Å² (0 mates) across single-particle cryo-EM structures. (C) Intracellular pseudokinase resolved-NZ surface lysines "
        "(BioAssembly-1 SC SASA ≥ 40 Å²) within 10–25 Å and ≤ 30 Å of the exit vector across 6OP9 bosutinib (K706 at 8.94 Å, K692/K728 "
        "in 10–25 Å), 3KEX (7 in 10–25 Å), and EGFR-bound asymmetric heterodimer 4RIW (6 in 10–25 Å)."
    ),
    "figures/fig5_erbb3_protac_design.png": (
        "Figure 5. ERBB3 Pseudokinase Physicochemical Trade-Off and Six RDKit-Validated Computational PROTAC Blueprints. (A) AbbVie "
        "Multi-Parameter Score (MPS) versus TPSA (Å²) across eight clinical/tool inhibitors (MPS 11.38–18.93), published covalent Cys721 "
        "adamantane hydrophobic-tag degrader TX2-121-1 (cLogP 7.38, TPSA 140.3 Å², MPS 20.34), reversible 6OP9 bosutinib PROTACs "
        "(ERBB3-DEG-1..3, MPS 24.02–32.34), and covalent Cys721 PROTACs (ERBB3-DEG-4..6, MPS 20.94–29.27, reducing cLogP by 1.74–1.79 "
        "units versus TX2-121-1 while exceeding oral bRo5 MPS ≤ 15). (B) Single-pass uniform-scale (fixedBondLength = 27.0 px, 0.035% "
        "bond-length variance, fixedFontSize = 42 px, inline CIP labels disabled, min border clearance 81.6 cpx) rdCoordGen 2D structures "
        "with crisp black heteroatoms over pastel atom-only warhead (blue reversible 6OP9 bosutinib / teal covalent Cys721 TX2 core) and "
        "E3 recruiter (amber C4-(<em>S</em>)-lenalidomide / violet (<em>S</em>,2<em>S</em>,4<em>R</em>)-VH032) highlights (16/16 RDKit unit "
        "tests passed; 0 PAINS, 0 unassigned stereocenters, 0 bond crossings)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    alt_clean = re.sub(r"<[^>]+>", "", cap)[:60]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="width:7.44in;height:auto;display:block;margin:0 auto;" alt="{alt_clean}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>fig1_erbb3_depmap_prism\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig1_erbb3_depmap_prism.png")),
        (r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>fig2_erbb3_geo_cellgemma\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig2_erbb3_geo_cellgemma.png")),
        (r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>fig3_erbb3_faers_pharmacovigilance\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig3_erbb3_faers_pharmacovigilance.png")),
        (r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>fig4_erbb3_structure_sasa\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig4_erbb3_structure_sasa.png")),
        (r"<p><em>\(See <strong>Figure 5</strong>, <a[^>]*>fig5_erbb3_protac_design\.png</a>\.\)</em></p>",
         make_figure_html("figures/fig5_erbb3_protac_design.png")),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def rewrite_relative_links_to_github(html: str) -> str:
    def _repl(m: re.Match[str]) -> str:
        href = m.group(1).strip()
        if href.startswith(("http://", "https://", "mailto:", "#")):
            return f'href="{href}"'
        cleaned = href.lstrip("./")
        return f'href="{GITHUB_BLOB_BASE}{cleaned}"'
    return re.sub(r'href="([^"]+)"', _repl, html)


def apply_text_node_transforms(html: str) -> str:
    """Apply typographic non-breaking transforms strictly to HTML text nodes without nested spans."""
    parts = re.split(r"(<[^>]+>)", html)
    in_anchor = False
    for idx in range(len(parts)):
        tok = parts[idx]
        if tok.startswith("<"):
            tl = tok.lower()
            if tl.startswith("<a "):
                in_anchor = True
            elif tl.startswith("</a>"):
                in_anchor = False
            continue
        if in_anchor and ("http://" in tok or "https://" in tok or "orcid" in tok.lower()):
            continue

        # Lock scientific-notation exponents
        tok = re.sub(
            r"(\d+(?:\.\d+)?)\s*×\s*10([⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹]+)",
            r'<span class="ci-nowrap">\1&nbsp;×&nbsp;10\2</span>',
            tok,
        )
        # Lock short identifiers that should never wrap mid-hyphen
        tok = re.sub(
            r"\b(PT-8CE6ah|PT-3doOpy|PT-iW8GZP|PT-cqv92I|SK-BR-3|BT-474|MDA-MB-361|OCUB-M|NCC-CCS1B-C1|PC-9|KATO-II|HER3-DXd|T-DXd|BL-B01D1|MCLA-128|TX1-85-1|TX2-121-1|ERBB3-DEG-[0-9.\-–]+|CDX-3379|NF1-KO)\b",
            lambda m: '<span class="ci-nowrap">' + m.group(1).replace("-", "&#8209;") + "</span>",
            tok,
        )
        tok = re.sub(r"\b(PMID:|PMID|Table|Figure|Section|Sections)\s+(\d+)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b(ROR|OR|IC025|MPS|MW|cLogP|TPSA|BasN)\s*([=≤≥]|&lt;|&gt;)\s*(-?\d)", r"\1&nbsp;\2&nbsp;\3", tok)
        tok = re.sub(r"\b(ROR|OR)\s+(\d)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"\b([pqrNn])\s*([=≤≥]|&lt;|&gt;)\s*(-?\d)", r"\1&nbsp;\2&nbsp;\3", tok)
        tok = re.sub(r"([≤≥]|&lt;|&gt;)\s*(-?\d+(?:\.\d+)?)", r"\1&nbsp;\2", tok)
        tok = re.sub(r"(\d)\s+(Å²|Å|Da|nM|µM|h\b|d\b)", r"\1&nbsp;\2", tok)

        tok = re.sub(
            r"(\d+(?:\.\d+)?\s+\[\d+(?:\.\d+)?–\d+(?:\.\d+)?\]|\[\d+(?:\.\d+)?–\d+(?:\.\d+)?\]|\d+(?:\.\d+)?–\d+(?:\.\d+)?)",
            lambda m: '<span class="ci-nowrap">' + m.group(1).replace(" ", "&nbsp;") + "</span>",
            tok,
        )
        parts[idx] = tok
    out = "".join(parts)

    out = re.sub(
        r"(<em>[pqrnN]</em>(?:<sub>[^<]+</sub>)?)(?:\s|&nbsp;)*([=≤≥]|&lt;|&gt;)(?:\s|&nbsp;)*(<span class=\"ci-nowrap\">[^<]+</span>|-?\d[\d.,]*)",
        r'<span class="ci-nowrap">\1&nbsp;\2&nbsp;\3</span>',
        out,
    )
    while True:
        cleaned = re.sub(
            r'<span class="ci-nowrap">((?:(?!<span class="ci-nowrap">).)*?)<span class="ci-nowrap">([^<]+)</span>([^<]*)</span>',
            r'<span class="ci-nowrap">\1\2\3</span>',
            out,
        )
        if cleaned == out:
            break
        out = cleaned
    return out


def postprocess_html(html: str) -> str:
    html = rewrite_relative_links_to_github(html)
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(\*?Source:)", r'<p class="table-footnote"><em>\1', html)
    html = re.sub(r"(<h2>5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="left-p">', html, count=1)
    html = re.sub(r'(<p class="left-p">.*?</p>\s*)<ul>', r'\1<ul class="data-list">', html, count=1, flags=re.DOTALL)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="refs-list">', html, count=1)

    idx = [0]
    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)
    html = re.sub(
        r'(<p class="table-title">.*?</p>\s*<table class="tbl tbl-\d+">.*?</table>\s*<p class="table-footnote">.*?</p>)',
        r'<div class="table-block">\1</div>',
        html,
        flags=re.DOTALL,
    )
    html = re.sub(r"<strong>(Table|Figure)\s+(\d+[^<]*)</strong>", r"<strong>\1&nbsp;\2</strong>", html)
    html = apply_text_node_transforms(html)

    def wrap_short_code(m):
        inner = m.group(1)
        plain = re.sub(r"<[^>]+>", "", inner).replace("\u00a0", "").replace("&nbsp;", "")
        if len(plain) <= 32 and " " not in plain:
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"
    html = re.sub(r"<code>(.*?)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.39in 0.46in 0.43in 0.46in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 7.90pt;
  line-height: 1.30;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 11.8pt;
  line-height: 1.23;
  color: #0f172a;
  margin: 0 0 5.5pt 0;
  padding-bottom: 4.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 9.8pt;
  color: #0f172a;
  margin: 8.5pt 0 3.5pt 0;
  padding-bottom: 1.8pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.7pt;
  color: #1e3a8a;
  margin: 6.5pt 0 2.6pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.4pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.36; font-size: 7.95pt; }
p.left-p { text-align: left; hyphens: none; }
p.table-title { margin: 5.2pt 0 2.2pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; }
p.table-footnote { font-size: 6.60pt; line-height: 1.22; color: #334155; text-align: left; hyphens: none; margin: -3.2pt 0 5.2pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 5.2pt 0; }
ul, ol { margin: 1.8pt 0 4.2pt 0; padding-left: 13.5pt; }
li { margin-bottom: 1.9pt; text-align: justify; hyphens: none; }
ul.data-list li { text-align: left; hyphens: none; font-size: 7.35pt; line-height: 1.25; margin-bottom: 1.5pt; }
ol.refs-list { font-size: 6.70pt; line-height: 1.25; margin-top: 2.2pt; }
ol.refs-list li { margin-bottom: 1.4pt; text-align: left; hyphens: none; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.75pt;
  background: #f1f5f9;
  padding: 0.25pt 1.3pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
  -webkit-hyphens: none;
}
code.nowrap { white-space: nowrap; overflow-wrap: normal; hyphens: none; }
span.ci-nowrap { white-space: nowrap; }
sub { font-size: 5.8pt; line-height: 0; vertical-align: -0.18em; }
a { color: #1d4ed8; text-decoration: none; hyphens: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.4pt 0 5.4pt 0;
  font-size: 5.85pt;
  line-height: 1.19;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.1pt 1.9pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.8pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl td {
  padding: 1.85pt 1.9pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
div.table-block { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl td em { white-space: nowrap; }

/* Table 1: DepMap + PRISM 8 cols */
table.tbl-1 th:nth-child(1) { width: 15.0%; }
table.tbl-1 th:nth-child(2) { width: 13.0%; }
table.tbl-1 th:nth-child(3) { width: 6.5%; text-align: center; }
table.tbl-1 th:nth-child(4) { width: 13.5%; text-align: center; }
table.tbl-1 th:nth-child(5) { width: 11.5%; text-align: center; }
table.tbl-1 th:nth-child(6) { width: 11.0%; text-align: center; }
table.tbl-1 th:nth-child(7) { width: 9.0%; text-align: center; }
table.tbl-1 th:nth-child(8) { width: 20.5%; }
table.tbl-1 td:nth-child(n+3):nth-child(-n+7) { text-align: center; }

/* Table 2: GEO + CellGemma 5 cols */
table.tbl-2 th:nth-child(1) { width: 15.5%; }
table.tbl-2 th:nth-child(2) { width: 23.0%; }
table.tbl-2 th:nth-child(3) { width: 9.0%; text-align: center; }
table.tbl-2 th:nth-child(4) { width: 13.0%; text-align: center; }
table.tbl-2 th:nth-child(5) { width: 39.5%; }
table.tbl-2 td:nth-child(3), table.tbl-2 td:nth-child(4) { text-align: center; }

/* Table 3: FAERS 7 cols */
table.tbl-3 { font-size: 5.75pt; }
table.tbl-3 th:nth-child(1) { width: 10.5%; }
table.tbl-3 th:nth-child(2) { width: 16.5%; }
table.tbl-3 th:nth-child(3) { width: 12.5%; }
table.tbl-3 th:nth-child(4) { width: 11.5%; text-align: center; }
table.tbl-3 th:nth-child(5) { width: 15.0%; text-align: center; }
table.tbl-3 th:nth-child(6) { width: 9.5%; text-align: center; }
table.tbl-3 th:nth-child(7) { width: 24.5%; }
table.tbl-3 td:nth-child(4), table.tbl-3 td:nth-child(5), table.tbl-3 td:nth-child(6) { text-align: center; }

/* Table 4: 19-PDB Atlas 8 cols */
table.tbl-4 { font-size: 5.65pt; }
table.tbl-4 th, table.tbl-4 td { padding: 1.55pt 1.4pt; }
table.tbl-4 th:nth-child(1) { width: 5.5%; }
table.tbl-4 th:nth-child(2) { width: 18.5%; }
table.tbl-4 th:nth-child(3) { width: 11.0%; text-align: center; }
table.tbl-4 th:nth-child(4) { width: 10.0%; text-align: center; }
table.tbl-4 th:nth-child(5) { width: 9.0%; text-align: center; }
table.tbl-4 th:nth-child(6) { width: 22.0%; }
table.tbl-4 th:nth-child(7) { width: 10.5%; text-align: center; }
table.tbl-4 th:nth-child(8) { width: 13.5%; text-align: center; }
table.tbl-4 td:nth-child(3), table.tbl-4 td:nth-child(4), table.tbl-4 td:nth-child(5), table.tbl-4 td:nth-child(7), table.tbl-4 td:nth-child(8) { text-align: center; }

/* Table 5: RDKit TKIs & PROTACs 10 cols */
table.tbl-5 { font-size: 5.65pt; line-height: 1.13; margin: 1.8pt 0 3.0pt 0; }
table.tbl-5 th, table.tbl-5 td { padding: 1.15pt 1.25pt; }
table.tbl-5 th:nth-child(1) { width: 10.5%; }
table.tbl-5 th:nth-child(2) { width: 15.0%; }
table.tbl-5 th:nth-child(3) { width: 4.0%; text-align: center; }
table.tbl-5 th:nth-child(4) { width: 6.2%; text-align: center; }
table.tbl-5 th:nth-child(5) { width: 5.0%; text-align: center; }
table.tbl-5 th:nth-child(6) { width: 6.2%; text-align: center; }
table.tbl-5 th:nth-child(7) { width: 5.5%; text-align: center; }
table.tbl-5 th:nth-child(8) { width: 10.5%; text-align: center; }
table.tbl-5 th:nth-child(9) { width: 15.1%; }
table.tbl-5 th:nth-child(10) { width: 22.0%; }
table.tbl-5 td:nth-child(n+3):nth-child(-n+8) { text-align: center; }
table.tbl-5 td:nth-child(10) {
  white-space: nowrap;
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 5.58pt;
  letter-spacing: -0.10pt;
}

figure.pub-fig {
  margin: 2.6pt 0 4.2pt 0;
  padding: 2.8pt 4.0pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { width: 7.44in; max-width: 100%; height: auto; display: block; margin: 0 auto 3.0pt auto; }
figure.pub-fig figcaption { font-size: 6.60pt; line-height: 1.23; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main() -> None:
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = inject_figures(body)
    body = postprocess_html(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f'<meta name="author" content="Jacob M. Bailey" />'
        f"<title>ERBB3 Translational Pharmacology Preprint</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--disable-background-networking", "--disable-component-update",
        "--disable-default-apps", "--disable-sync", "--no-first-run",
        "--disable-extensions", "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)

    import pymupdf
    doc = pymupdf.open(PDF_PATH)
    bad_prefixes = ("file://", chr(47) + "Us" + "ers" + chr(47), chr(47) + "ho" + "me" + chr(47), "/.cache/")
    bad_links: list[str] = []
    total_links = 0
    min_font_size = 999.0
    for pno in range(len(doc)):
        page = doc[pno]
        for lnk in page.get_links():
            uri = lnk.get("uri", "")
            if uri:
                total_links += 1
                if any(bp in uri for bp in bad_prefixes):
                    bad_links.append(f"p.{pno+1}: {uri}")
        for blk in page.get_text("dict").get("blocks", []):
            for ln in blk.get("lines", []):
                for sp in ln.get("spans", []):
                    if sp.get("text", "").strip():
                        min_font_size = min(min_font_size, float(sp["size"]))
    if bad_links:
        doc.close()
        raise RuntimeError(f"PDF link hygiene FAILED ({len(bad_links)} local URIs): {bad_links[:5]}")
    if min_font_size < 5.5:
        doc.close()
        raise RuntimeError(f"PDF font floor FAILED: min text span = {min_font_size:.2f} pt < 5.5 pt")

    doc.set_metadata(
        {
            "title": PAPER_TITLE,
            "author": "Jacob M. Bailey (ORCID: 0009-0000-6433-5772)",
            "subject": "Dual-Compartment Translational Pharmacology of Pseudokinase ERBB3 (ENSG00000065361)",
            "keywords": "ERBB3, HER3, pseudokinase, zenocutuzumab, patritumab deruxtecan, izalontamab brengitecan, DepMap, PRISM, GEO RNA-seq, FDA FAERS, cryo-EM, Shrake-Rupley SASA, Cys721, PROTAC",
        }
    )
    n_pages = len(doc)
    tmp_out = PDF_PATH.with_suffix(".tmp.pdf")
    doc.save(tmp_out, deflate=True, garbage=3)
    doc.close()
    tmp_out.replace(PDF_PATH)
    print(
        f"[PDF Build] Compiled {PDF_PATH.name} ({n_pages} pages, {PDF_PATH.stat().st_size:,} bytes, "
        f"{total_links} HTTPS links verified, 0 local URIs, min PDF text span = {min_font_size:.2f} pt)."
    )


if __name__ == "__main__":
    main()
