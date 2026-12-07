"""Compile Incretin_Allosteric_Triple_Agonism_MASH_Preprint.md into a typeset 300-DPI preprint PDF via Chrome headless."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "Incretin_Allosteric_Triple_Agonism_MASH_Preprint.md"
PDF_PATH = BASE_DIR / "Incretin_Allosteric_Triple_Agonism_MASH_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_MASH_Liver_Transcriptomics.png": (
        "Figure 1. Cross-Sectional Four-Cohort Human MASLD/MASH Liver Biopsy Transcriptomics (N = 646) and Hepatic Receptor Asymmetry. "
        "(A) Annotated differential expression heatmap (log₂FC; BH FDR *q < 0.05, **q < 0.01, ***q < 0.001; ND = gene absent "
        "from deposited matrix) across four clinical centers (Denmark GSE126848 [16 vs 14], MGH/Harvard GSE162694 "
        "[47 vs 31], VCU/HemoShear GSE130970 [25 vs 7 steatosis=0/F0], Duke Univ. GSE213621 [202 vs 69]) plus pooled 4-cohort MASH vs Control "
        "and 3-cohort Advanced Fibrosis (F3–F4 vs F0–F1) DerSimonian–Laird meta-analyses. "
        "(B) Log-scale baseline median liver abundance (bars omitted for ND; 0.01 display floor for measured 0.00) showing abundant GCGR "
        "(10.90–51.48 CPM/TPM), THRB (25.84–59.34 CPM/TPM; 92.77 CPM-eq in Duke), and KLB (15.07–46.98; 88.33 in Duke) versus virtually absent "
        "bulk GLP1R (0.000–0.085, 0% ≥ 1) and minimal GIPR (0.000–4.77). "
        "(C) DerSimonian–Laird (thick) and conservative Hartung–Knapp–Sidik–Jonkman (thin) 95% CIs for MASH vs Control "
        "(COL1A1 and COL3A1 survive HKSJ q < 0.05; FASN [+0.83, I² = 0%, HKSJ q = 0.051], PPARA [−0.52], SPP1, TREM2, TIMP1, and LOXL2 reach nominal HKSJ p < 0.05)."
    ),
    "figures/Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png": (
        "Figure 2. Official FDA FAERS (2025Q3–2026Q3, N = 1,899,130 Unique Cases) Head-to-Head Incretin & Resmetirom DDI Forensics. "
        "(A) Primary-Suspect reporting odds ratios (95% CI, unclipped log scale) comparing Semaglutide PS (n = 44,455) "
        "versus Tirzepatide PS (n = 88,722) across Global PS, mutually exclusive strict explicit DRUG_SEQ-linked Obesity (11.2k vs 34.8k) and T2D "
        "(10.3k vs 4.7k), US OCCR_COUNTRY (36.6k vs 73.0k), Known Non-US REPORTER_COUNTRY (7.0k vs 10.0k), and HCP-Only MD/PH/HP (8.1k vs 5.4k). "
        "Pure MedDRA PT Optic ischaemic neuropathy (NAION proxy) attenuates from Non-HCP/Missing OR = 15.11 to HCP-Only OR = 4.21 (adjOR = 4.15), "
        "Impaired gastric emptying collapses to null in Non-US reports (OR = 1.05, p = 0.842), explicit T2D reverses pancreatitis (OR = 0.42), and "
        "Tirzepatide shows higher injection-site reporting across every stratum (Global proportion ratio 3.35×; reciprocal Obesity OR = 1.58). "
        "(B) Within-resmetirom (REZDIFFRA, N = 1,757 Any-Role) crude Fisher OR (open circles) versus tightly converged binomial IRLS adjOR excluding "
        "hospitalization (filled squares): label-capped statins (n = 329) yield crude OR = 2.72 (p = 0.0028) and borderline adjOR = 2.27 (95% CI 1.00–5.20, "
        "p = 0.051) on composite Myopathy/Myalgia/Rhabdo, benchmarked against Tirzepatide PS statin main-effect confounding (crude OR = 2.53, adjOR = 1.00, p = 0.996). "
        "Concomitant GLP-1RA (n = 238, including orforglipron) yields null point estimates with wide CIs (hepatobiliary adjOR = 1.09 [0.77–1.53]; gallbladder 5/238, adjOR = 0.75 [0.27–2.09]). "
        "All three negative controls are null on myopathy (adjOR 0.81–0.90), while levothyroxine shows a thyroid-axis GI reporting signal (adjOR = 1.85, p = 0.002)."
    ),
    "figures/Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png": (
        "Figure 3. Unified Static 160-Point Shrake–Rupley SASA, Multi-Chain Gαs Ablation, Human Variant Proximity, and RDKit Space. "
        "(A) Strictly bounded 0–100% static ligand burial partitioned into receptor chain R burial (blue), whole Gαs chain A coordinate "
        "ablation ΔSASA (crimson), and GLP-1(9–36) peptide chain P ablation (amber): SIM1 (A1E0Y) uniquely engages the intracellular Gαs interface "
        "across engineered 9XN2 GLP-1R(L244I/L360F) (76.8 Å², 10.2%), wild-type 9XN3 GIPR (64.7 Å², 9.0%), and wild-type 9XN4 GCGR (76.1 Å², 10.5%), "
        "versus 0.0 Å² Gαs burial for covalent Cys347 PAMs (9NTU/9NT9/7E14), peptide-glue cpd19 (9NSI, 194.2 Å² peptide burial), and orthosteric orforglipron/danuglipron. "
        "(B) Minimum 3D heavy-atom distance of resolved human coding variants (GPCRdb Class B1 numbering) to SIM1 (red circles), orforglipron (blue diamonds), "
        "and BETP (teal triangles), placing GIPR E354Q (6.53b, 8.8 Å) and GLP1R A316T (5.46b, 9.6 Å) within 10 Å of SIM1 while GLP1R T149M (1.44b) "
        "sits 7.7 Å from orforglipron versus 18.7 Å from intracellular SIM1. "
        "(C) RDKit Crippen cLogP vs TPSA space colored by in-silico Wager CNS MPO proxy (SIM1-OPT-1..6: PAINS = 0, Brenk = 0, BasN = 0, Ro5 = 1 [MW > 500 Da]; "
        "Series B SIM1-OPT-4..6 cross CNS MPO proxy ≥ 4.0 at TPSA = 99.15 Å²)."
    ),
    "figures/Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png": (
        "Figure 4. RCSB CCD Parent & Clinical Oral Scaffolds and Six Full Connected Atom-Mapped Verified In-Silico SIM1 Analogs. "
        "2D structures rendered at 300 DPI via rdCoordGen.AddCoords with deterministic horizontal polarity (succinimide/γ-lactam left, para-phenyl exit right) "
        "exclusively from tracked incretin_analog_candidates.csv (ROUND_HALF_UP matching Table 4 verbatim). Row 1: PCO371-derived GCGR/GIPR parent SIM1 "
        "(A1E0Y; blue = inner-leaflet-facing 82.8 Å² -OCF3 exit, orange = Brenk-flagged O32 succinimide) alongside clinical oral GLP-1R orthosteric comparators "
        "orforglipron (V6G) and danuglipron (UK4). Row 2: Series A (SIM1-OPT-1..3, O38 ether bioisosteres [blue] + O32 γ-lactam [green]). Row 3: Series B "
        "(SIM1-OPT-4..6, compact C03 -F/-CH3/-H truncations [blue] + O32 γ-lactam [green]; MW 508.64–526.63 Da, TPSA 99.15 Å², QED 0.626–0.649, "
        "Wager CNS MPO proxy 4.01–4.17). All physicochemical values are in-silico RDKit hypotheses, not measured pharmacology."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    reps = [
        (
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_MASH_Liver_Transcriptomics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_MASH_Liver_Transcriptomics.png", 3.05),
        ),
        (
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_FAERS_Incretin_and_Resmetirom_Forensics\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png", 2.70),
        ),
        (
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png", 2.65),
        ),
        (
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_SIM1_Clinical_and_Optimized_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png", 4.30),
        ),
    ]
    for pat, rep in reps:
        html, n = re.subn(pat, rep, html)
        assert n == 1, f"Expected 1 match for {pat}, got {n}"
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"(5\. Data &amp; Code Availability</h2>\s*)<p>", r'\1<p class="avail-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>\*", r'<p class="table-footnote"><em>*', html)

    idx = [0]
    def repl_tbl(_: re.Match[str]) -> str:
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'
    html = re.sub(r"<table>", repl_tbl, html)

    # Keep Tables 1, 2, 3, and 4 (title + table + footnote) cleanly intact to prevent orphaned footnotes or 1-row splits
    for tnum in (1, 2, 3, 4):
        pat = rf'(<p class="table-title"><strong>Table {tnum}\..*?<table class="tbl tbl-{tnum}">.*?</table>\s*<p class="table-footnote">.*?</p>)'
        html, n_wrap = re.subn(pat, r'<div class="keep-table-block">\1</div>', html, flags=re.S)
        assert n_wrap == 1, f"Failed to wrap Table {tnum} block (matches={n_wrap})"

    # Cap code.nowrap at <= 18 chars to avoid justified word-spacing rivers
    def wrap_short_code(m: re.Match[str]) -> str:
        inner = m.group(1)
        if len(inner) <= 18:
            return f'<code class="nowrap">{inner}</code>'
        return f"<code>{inner}</code>"
    html = re.sub(r"<code>([^<]+)</code>", wrap_short_code, html)

    parts = re.split(r"(<[^>]+>)", html)
    in_code = False
    for i, tok in enumerate(parts):
        if tok.startswith("<code"):
            in_code = True
            continue
        if tok.startswith("</code"):
            in_code = False
            continue
        if tok.startswith("<") or in_code:
            continue
        tok = re.sub(
            r"\(([+\u2212\-]?\d+\.\d+[\u2013\-][+\u2212\-]?\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            tok,
        )
        tok = re.sub(
            r"\(([+\u2212\-]?\d+\.\d+\s+to\s+[+\u2212\-]?\d+\.\d+)\)",
            r'<span class="ci-nowrap">(\1)</span>',
            tok,
        )
        tok = re.sub(
            r"\b((?:adjOR|OR)\s*=?\s*\d+\.\d+)",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        tok = re.sub(
            r"(\d+\.\d+e[\u2212\-]\d+)",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        tok = tok.replace("(Pure PT)", '<span class="ci-nowrap">(Pure PT)</span>')
        tok = re.sub(
            r"(\b\d+(?:\.\d+)?[\u2013\-]\d+(?:\.\d+)?\s*(?:Å²?|days?|mg|%|Da))",
            r'<span class="ci-nowrap">\1</span>',
            tok,
        )
        parts[i] = tok
    out = "".join(parts)
    out = re.sub(
        r"(<code[^>]*>\d+\.\d+\*{1,3}</code>\s*/\s*<code[^>]*>\d+\.\d+\*{1,3}</code>)",
        r'<span class="ci-nowrap">\1</span>',
        out,
    )
    return out


CSS = """
@page {
  size: letter;
  margin: 0.46in 0.48in 0.52in 0.48in;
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
  font-size: 8.45pt;
  line-height: 1.36;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 12.0pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 6pt 0;
  padding-bottom: 5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.1pt;
  color: #0f172a;
  margin: 8.5pt 0 3.6pt 0;
  padding-bottom: 2pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 8.9pt;
  color: #1e3a8a;
  margin: 6.8pt 0 2.6pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.6pt 0; text-align: justify; hyphens: auto; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.36; font-size: 7.95pt; }
p.avail-block { text-align: left; hyphens: none; line-height: 1.38; }
p.table-title { margin: 5.5pt 0 2.0pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 7.8pt; }
p.table-footnote { font-size: 6.8pt; line-height: 1.25; color: #334155; text-align: left; hyphens: none; margin: -2.8pt 0 5.5pt 0; break-before: avoid; page-break-before: avoid; }
div.keep-table-block { break-inside: avoid; page-break-inside: avoid; margin: 2pt 0 4pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 5.5pt 0; }
ul, ol { margin: 2pt 0 5pt 0; padding-left: 15pt; }
li { margin-bottom: 1.9pt; text-align: left; hyphens: none; font-size: 7.9pt; line-height: 1.30; padding-right: 4pt; overflow-wrap: break-word; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.8pt;
  background: #f1f5f9;
  padding: 0.25pt 1.4pt;
  border-radius: 2pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  hyphens: none;
}
span.ci-nowrap { white-space: nowrap; }
a { color: #1d4ed8; text-decoration: none; }

table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 2.5pt 0 5.5pt 0;
  font-size: 6.1pt;
  line-height: 1.18;
  table-layout: fixed;
}
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.2pt 2.3pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.9pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code { white-space: normal; }
table.tbl td {
  padding: 1.85pt 2.3pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }

/* Table 1: 9 columns (GEO) */
table.tbl-1 { font-size: 5.2pt; line-height: 1.14; }
table.tbl-1 th { font-size: 5.0pt; }
table.tbl-1 code { font-size: 5.0pt; padding: 0.15pt 0.8pt; }
table.tbl-1 th, table.tbl-1 td { padding: 1.55pt 1.7pt; }
table.tbl-1 th:nth-child(1) { width: 12.6%; }
table.tbl-1 th:nth-child(2),
table.tbl-1 th:nth-child(3),
table.tbl-1 th:nth-child(4),
table.tbl-1 th:nth-child(5) { width: 7.4%; text-align: right; }
table.tbl-1 th:nth-child(6) { width: 18.0%; text-align: right; }
table.tbl-1 th:nth-child(7) { width: 18.2%; text-align: right; }
table.tbl-1 th:nth-child(8) { width: 4.6%; text-align: right; }
table.tbl-1 th:nth-child(9) { width: 17.0%; text-align: right; }
table.tbl-1 td:nth-child(n+2) { text-align: right; white-space: nowrap; }

/* Table 2: 7 columns (FAERS Head-to-Head) */
table.tbl-2 { font-size: 5.7pt; line-height: 1.16; }
table.tbl-2 th:nth-child(1) { width: 18.0%; }
table.tbl-2 th:nth-child(2) { width: 16.0%; text-align: right; }
table.tbl-2 th:nth-child(3) { width: 13.5%; text-align: right; }
table.tbl-2 th:nth-child(4) { width: 13.5%; text-align: right; }
table.tbl-2 th:nth-child(5) { width: 13.0%; text-align: right; }
table.tbl-2 th:nth-child(6) { width: 12.0%; text-align: right; }
table.tbl-2 th:nth-child(7) { width: 14.0%; text-align: right; }
table.tbl-2 td:nth-child(n+2) { text-align: right; }

/* Table 3: 10 columns (PDB SASA & G-alpha-s Ablation) */
table.tbl-3 { font-size: 5.65pt; line-height: 1.15; }
table.tbl-3 th, table.tbl-3 td { padding: 1.75pt 2.1pt; }
table.tbl-3 th:nth-child(1) { width: 9.0%; }
table.tbl-3 th:nth-child(2) { width: 17.5%; }
table.tbl-3 th:nth-child(3) { width: 16.0%; }
table.tbl-3 th:nth-child(4),
table.tbl-3 th:nth-child(5),
table.tbl-3 th:nth-child(6),
table.tbl-3 th:nth-child(7) { width: 7.4%; text-align: right; }
table.tbl-3 th:nth-child(8) { width: 11.8%; text-align: right; }
table.tbl-3 th:nth-child(9) { width: 7.5%; text-align: right; }
table.tbl-3 th:nth-child(10) { width: 8.6%; text-align: right; }
table.tbl-3 td:nth-child(n+4) { text-align: right; white-space: nowrap; }

/* Table 4: 11 columns (RDKit Analogs + SMILES) */
table.tbl-4 { font-size: 5.45pt; line-height: 1.14; }
table.tbl-4 th, table.tbl-4 td { padding: 1.75pt 1.9pt; }
table.tbl-4 code { font-size: 4.8pt; padding: 0.2pt 0.5pt; white-space: normal; overflow-wrap: anywhere; }
table.tbl-4 td:nth-child(3) code { word-break: break-all; }
table.tbl-4 th:nth-child(1) { width: 9.8%; }
table.tbl-4 th:nth-child(2) { width: 14.2%; }
table.tbl-4 th:nth-child(3) { width: 32.0%; }
table.tbl-4 th:nth-child(4) { width: 5.6%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 5.0%; text-align: right; }
table.tbl-4 th:nth-child(6) { width: 6.2%; text-align: right; }
table.tbl-4 th:nth-child(7) { width: 4.0%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 5.4%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 5.4%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 4.6%; text-align: right; }
table.tbl-4 th:nth-child(11) { width: 7.8%; text-align: right; }
table.tbl-4 td:nth-child(n+4) { text-align: right; white-space: nowrap; }

figure.pub-fig {
  margin: 4.5pt 0 6pt 0;
  padding: 3.5pt 4.5pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.0pt auto; }
figure.pub-fig figcaption { font-size: 6.8pt; line-height: 1.26; color: #334155; text-align: left; hyphens: none; }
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
        f"<title>Intracellular Gαs-Interface Allosteric Incretin Agonism for MASH</title><style>{CSS}</style></head>"
        f"<body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH.name} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()
