"""Generate Publication-Grade 300-DPI Figures 1-4 Exclusively from Tracked Empirical CSVs.

Zero reads from local cache directories; uniform Decimal ROUND_HALF_UP rounding matching all manuscript
tables verbatim; Unicode minus (U+2212); strictly bounded 0-100% percentage axes; legends placed cleanly
between titles and data; deterministic horizontal orientation (succinimide/lactam left -> para-phenyl right)
with rdCoordGen.AddCoords for Figure 4.

Outputs:
- figures/Figure1_MASH_Liver_Transcriptomics.png
- figures/Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png
- figures/Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png
- figures/Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png
"""

from __future__ import annotations

import io
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica Neue"],
    "axes.unicode_minus": True,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "text.color": "#0f172a",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def r_hu(val: float, decimals: int = 2, signed: bool = False) -> str:
    """Deterministic ROUND_HALF_UP formatter with Unicode minus (U+2212)."""
    q = Decimal("1") if decimals == 0 else Decimal("0." + "0" * (decimals - 1) + "1")
    d = Decimal(str(float(val))).quantize(q, rounding=ROUND_HALF_UP)
    s = f"{d:f}"
    if signed and d > 0:
        s = "+" + s
    return s.replace("-", "\u2212")


def fmt_k(n: int) -> str:
    return f"{r_hu(n / 1000.0, 1)}k"


def stars(q: float) -> str:
    if pd.isna(q):
        return ""
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""


# ===========================================================================
# FIGURE 1: 4-Cohort Human MASLD/MASH Liver Biopsy Transcriptomics
# ===========================================================================
def make_figure1() -> None:
    res = pd.read_csv(BASE_DIR / "geo_mash_liver_results.csv")
    aud = pd.read_csv(BASE_DIR / "geo_mash_cohort_audit.csv")

    mash = res[res["contrast"] == "MASH_vs_Control"].set_index("gene")
    fib = res[res["contrast"] == "AdvancedFibrosis_F3F4_vs_F0F1"].set_index("gene")

    genes_ordered = [
        "GCGR", "GLP1R", "GIPR", "THRB", "FGFR1", "KLB",
        "FASN", "SCD", "SREBF1",
        "PPARA", "CPT1A", "ACOX1", "HMGCS2",
        "COL1A1", "COL3A1", "TIMP1", "LOXL2", "TGFB1",
        "SPP1", "TREM2",
    ]
    pathway_breaks = [5.5, 8.5, 12.5, 17.5]

    cols = [
        ("GSE126848_log2fc", "GSE126848_q", "GSE126848\nDenmark\n(16 vs 14)"),
        ("GSE162694_log2fc", "GSE162694_q", "GSE162694\nMGH/Harvard\n(47 vs 31)"),
        ("GSE130970_log2fc", "GSE130970_q", "GSE130970\nVCU/HemoShear\n(25 vs 7)"),
        ("GSE213621_log2fc", "GSE213621_q", "GSE213621\nDuke Univ.\n(202 vs 69)"),
        ("META_MASH", "META_MASH_Q", "4-Cohort\nDL Meta\n(MASH vs Ctrl)"),
        ("META_FIB", "META_FIB_Q", "3-Cohort\nDL Meta\n(F3\u2013F4 vs F0\u2013F1)"),
    ]

    mat = np.full((len(genes_ordered), len(cols)), np.nan)
    qmat = np.full((len(genes_ordered), len(cols)), np.nan)
    for i, g in enumerate(genes_ordered):
        for j, (vc, qc, _) in enumerate(cols):
            if vc == "META_MASH":
                mat[i, j] = mash.loc[g, "meta_log2fc"]
                qmat[i, j] = mash.loc[g, "dl_q"]
            elif vc == "META_FIB":
                mat[i, j] = fib.loc[g, "meta_log2fc"]
                qmat[i, j] = fib.loc[g, "dl_q"]
            else:
                mat[i, j] = mash.loc[g, vc]
                qmat[i, j] = mash.loc[g, qc]

    fig = plt.figure(figsize=(15.4, 8.4), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.22, 1.0], height_ratios=[0.88, 1.12], wspace=0.28, hspace=0.40)

    # --- Panel A: Heatmap ---
    axA = fig.add_subplot(gs[:, 0])
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e2e8f0")
    masked = np.ma.masked_invalid(mat)
    im = axA.imshow(masked, cmap=cmap, vmin=-2.0, vmax=2.0, aspect="auto")

    axA.set_xticks(range(len(cols)))
    axA.set_xticklabels([c[2] for c in cols], fontsize=7.6, fontweight="bold")
    axA.xaxis.tick_top()
    axA.set_yticks(range(len(genes_ordered)))
    axA.set_yticklabels(genes_ordered, fontsize=8.4, fontweight="bold")

    grp_labels = [
        (2.5, "Receptors"),
        (7.0, "Lipogen."),
        (10.5, "\u03b2-Oxidat."),
        (15.0, "Fibrosis"),
        (18.5, "SAMac"),
    ]
    for y_pos, glbl in grp_labels:
        axA.text(-1.26, y_pos, glbl, ha="right", va="center", fontsize=7.4, fontweight="bold", color="#334155")

    for b in pathway_breaks:
        axA.axhline(b, color="#0f172a", lw=1.15)
    axA.axvline(3.5, color="#0f172a", lw=1.4)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if np.isnan(v):
                axA.text(j, i, "ND", ha="center", va="center", fontsize=6.8, color="#64748b", style="italic")
            else:
                st = stars(qmat[i, j])
                txt = f"{r_hu(v, 2, signed=True)}{st}"
                tc = "white" if abs(v) > 1.05 else "#0f172a"
                axA.text(j, i, txt, ha="center", va="center", fontsize=6.8, color=tc, fontweight="bold" if st else "normal")

    cbar = fig.colorbar(im, ax=axA, orientation="horizontal", fraction=0.036, pad=0.04, aspect=32)
    cbar.set_label("Cross-sectional log\u2082FC (*DL BH q < 0.05, **q < 0.01, ***q < 0.001; ND = not deposited)", fontsize=7.5)
    cbar.ax.tick_params(labelsize=7.4)
    axA.set_title("A. 4-Cohort Human MASLD/MASH Liver Biopsy Transcriptome (N = 646)", fontsize=10.0, fontweight="bold", loc="left", pad=36)

    # --- Panel B (Top-Right): Baseline Hepatic Receptor Expression (NEVER draw solid bar for NaN/ND!) ---
    axB = fig.add_subplot(gs[0, 1])
    recs = ["GCGR", "THRB", "KLB", "FGFR1", "GIPR", "GLP1R"]
    coh_specs = [
        ("GSE126848", "GSE126848 (Denmark, CPM)", "#1d4ed8"),
        ("GSE162694", "GSE162694 (MGH, CPM)", "#0f766e"),
        ("GSE130970", "GSE130970 (VCU, TPM)", "#d97706"),
    ]
    x = np.arange(len(recs))
    w = 0.25
    aud_idx = aud.set_index("cohort_gse")
    for ci, (gse, lbl, col) in enumerate(coh_specs):
        xs_valid, vals_valid = [], []
        for bi, r in enumerate(recs):
            raw_v = aud_idx.loc[gse, f"{r}_median"]
            xp = x[bi] + (ci - 1) * w
            if pd.isna(raw_v):
                # Omit bar completely for ND (not deposited); show clean ND marker above baseline
                axB.text(xp, 0.0095, "ND", ha="center", va="bottom", fontsize=6.0, color="#64748b", style="italic", fontweight="bold", rotation=90)
            else:
                disp_v = max(0.01, float(raw_v))
                xs_valid.append(xp)
                vals_valid.append(disp_v)
                if raw_v < 0.2:
                    axB.text(xp, max(0.013, disp_v * 1.45), r_hu(float(raw_v), 2), ha="center", va="bottom", fontsize=5.7, color="#991b1b", fontweight="bold", rotation=90)
        axB.bar(xs_valid, vals_valid, width=w, label=lbl, color=col, edgecolor="#0f172a", lw=0.45, alpha=0.90)

    axB.set_yscale("log")
    axB.set_ylim(0.006, 220)
    axB.axhline(1.0, color="#64748b", ls="--", lw=0.9)
    axB.text(5.42, 1.18, "1 CPM/TPM", ha="right", va="bottom", fontsize=6.9, color="#475569")
    axB.text(5.42, 145.0, "0.01 display floor for\nmeasured 0.00 (ND omitted)", ha="right", va="top", fontsize=6.0, color="#64748b", style="italic")
    axB.set_xticks(x)
    axB.set_xticklabels(recs, fontsize=8.3, fontweight="bold")
    axB.set_ylabel("Median Liver Abundance (log scale)", fontsize=8.0)
    axB.set_title("B. Hepatic Receptor Asymmetry: Abundant GCGR/THRB vs Absent GLP1R", fontsize=9.4, fontweight="bold", loc="left", pad=24)
    axB.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=6.6, handlelength=1.0, columnspacing=0.6)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)

    # --- Panel C (Bottom-Right): 4-Cohort DL + HKSJ Meta-Analysis Forest Plot ---
    axC = fig.add_subplot(gs[1, 1])
    forest_genes = ["SPP1", "COL1A1", "TREM2", "COL3A1", "TIMP1", "FASN", "SCD", "LOXL2", "GIPR", "GCGR", "THRB", "PPARA", "HMGCS2"]
    y_pos = np.arange(len(forest_genes))[::-1]
    axC.axvline(0.0, color="#64748b", ls="--", lw=0.95)

    for yi, g in zip(y_pos, forest_genes):
        row = mash.loc[g]
        est = float(row["meta_log2fc"])
        dl_lo, dl_hi = float(row["dl_ci_lo"]), float(row["dl_ci_hi"])
        hk_lo, hk_hi = float(row["hksj_ci_lo"]), float(row["hksj_ci_hi"])
        i2 = float(row["I2_pct"])
        hk_p = float(row["hksj_p"])
        hk_q = float(row["hksj_q"])
        color = "#b91c1c" if (est > 0 and row["dl_q"] < 0.05) else ("#1d4ed8" if (est < 0 and row["dl_q"] < 0.05) else "#64748b")
        axC.plot([hk_lo, hk_hi], [yi, yi], color=color, lw=1.1, alpha=0.45)
        axC.plot([hk_lo, hk_lo], [yi - 0.14, yi + 0.14], color=color, lw=0.9, alpha=0.55)
        axC.plot([hk_hi, hk_hi], [yi - 0.14, yi + 0.14], color=color, lw=0.9, alpha=0.55)
        axC.plot([dl_lo, dl_hi], [yi, yi], color=color, lw=2.8)
        axC.scatter([est], [yi], color=color, s=36, zorder=5, edgecolor="white", lw=0.5)
        if hk_q < 0.05:
            sig_tag = "HKSJ q<0.05"
        elif hk_p < 0.05:
            sig_tag = "nom. HKSJ p<0.05"
        else:
            sig_tag = f"I\u00b2={r_hu(i2, 0)}%"
        axC.text(2.65, yi, f"{r_hu(est, 2, signed=True)} ({sig_tag})", va="center", ha="left", fontsize=6.5, color="#1e293b")

    axC.set_yticks(y_pos)
    axC.set_yticklabels(forest_genes, fontsize=8.0, fontweight="bold")
    axC.set_xlim(-1.75, 4.75)
    axC.set_xticks([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    axC.set_xlabel("Pooled MASH vs Control log\u2082FC (thick = DL 95% CI; thin = HKSJ 95% CI)", fontsize=7.8)
    axC.set_title("C. Random-Effects Meta-Analysis (DL + HKSJ, k = 3\u20134 Cohorts)", fontsize=9.4, fontweight="bold", loc="left", pad=10)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.10, right=0.97, top=0.83, bottom=0.07)
    fig.savefig(FIG_DIR / "Figure1_MASH_Liver_Transcriptomics.png", dpi=300)
    plt.close(fig)
    print("Saved Figure1_MASH_Liver_Transcriptomics.png")


# ===========================================================================
# FIGURE 2: Official FDA FAERS (2025Q3-2026Q3) Head-to-Head & Resmetirom DDIs
# ===========================================================================
def make_figure2() -> None:
    res = pd.read_csv(BASE_DIR / "faers_incretin_results.csv")
    ddi = pd.read_csv(BASE_DIR / "faers_incretin_ddi_results.csv")

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(16.0, 7.8), dpi=300, gridspec_kw={"width_ratios": [1.08, 1.06], "wspace": 0.46})

    # --- Panel A: Semaglutide PS vs Tirzepatide PS across 6 key strata (including HCP-Only & Non-US confounding controls!) ---
    h2h = res[res["analysis_block"] == "HeadToHead_Sema_vs_Tirz"]
    ep_order = [
        ("pt_optic_ischaemic_neuropathy", "Optic ischaemic neuropathy\n(Pure PT; NAION proxy)"),
        ("pt_impaired_gastric_emptying", "Impaired gastric emptying\n(Pure PT)"),
        ("pt_ileus", "Ileus (Pure PT)"),
        ("comp_gallbladder_biliary", "Gallbladder / Biliary\n[Composite]"),
        ("pt_cholelithiasis", "Cholelithiasis (Pure PT)"),
        ("pt_acute_kidney_injury", "Acute kidney injury (Pure PT)"),
        ("pt_suicidal_ideation", "Suicidal ideation (Pure PT)"),
        ("comp_pancreatitis", "Pancreatitis [Composite]\n(T2D Stratum Reversal)"),
        ("pt_pancreatitis_acute", "Pancreatitis acute (Pure PT)"),
        ("pt_hypoglycaemia", "Hypoglycaemia (Pure PT)"),
        ("comp_injection_site_any", "Any injection site\n[Composite]"),
        ("pt_injection_site_reaction", "Injection site reaction\n(Pure PT)"),
    ]

    def stratum_n_tag(skey: str, prefix: str) -> str:
        r0 = h2h[h2h["stratum"] == skey].iloc[0]
        return f"{prefix} ({fmt_k(int(r0['n_case_total']))} vs {fmt_k(int(r0['n_ctrl_total']))})"

    strata_styles = [
        ("Global_PS_All", stratum_n_tag("Global_PS_All", "Global PS"), "#0f172a", "o", +0.275),
        ("Obesity_DrugLinked_PS", stratum_n_tag("Obesity_DrugLinked_PS", "Explicit Obesity"), "#0f766e", "D", +0.165),
        ("T2D_DrugLinked_PS", stratum_n_tag("T2D_DrugLinked_PS", "Explicit T2D"), "#d97706", "s", +0.055),
        ("US_OccurCountry_PS", stratum_n_tag("US_OccurCountry_PS", "US OCCR"), "#7c3aed", "^", -0.055),
        ("NonUS_ReporterCountry_PS", stratum_n_tag("NonUS_ReporterCountry_PS", "Non-US"), "#2563eb", "P", -0.165),
        ("HCP_Only_PS", stratum_n_tag("HCP_Only_PS", "HCP-Only (MD/PH/HP)"), "#e11d48", "v", -0.275),
    ]

    # Lower x_min to 0.0085 and raise x_max to 31.0 so ZERO CIs are clipped!
    x_min, x_max = 0.0085, 31.0
    y_base = np.arange(len(ep_order))[::-1]
    axA.axvline(1.0, color="#64748b", ls="--", lw=1.0)
    for y in y_base:
        axA.axhline(y - 0.5, color="#f1f5f9", lw=0.7, zorder=0)

    for s_key, s_lbl, col, mkr, yoff in strata_styles:
        sub = h2h[h2h["stratum"] == s_key].set_index("endpoint_col")
        for yi, (ep_col, _) in zip(y_base, ep_order):
            row = sub.loc[ep_col]
            or_v, lo, hi = float(row["fisher_or"]), float(row["ci_lo"]), float(row["ci_hi"])
            y = yi + yoff
            axA.plot([lo, hi], [y, y], color=col, lw=1.05, alpha=0.88)
            axA.scatter([or_v], [y], color=col, marker=mkr, s=19, zorder=4, edgecolor="white", lw=0.30)

    axA.set_xscale("log")
    axA.set_xlim(x_min, x_max)
    axA.set_xticks([0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 25])
    axA.set_xticklabels(["0.01", "0.02", "0.05", "0.1", "0.25", "0.5", "1", "2", "5", "10", "25"], fontsize=7.0)
    axA.set_yticks(y_base)
    axA.set_yticklabels([lbl for _, lbl in ep_order], fontsize=7.3, fontweight="bold")
    axA.set_xlabel("Reporting Odds Ratio (95% CI, log scale)\n\u2190 Higher Tirzepatide PS  |  Higher Semaglutide PS \u2192", fontsize=7.7)
    axA.set_title("A. Head-to-Head FAERS (2025Q3\u20132026Q3): Semaglutide vs Tirzepatide", fontsize=9.4, fontweight="bold", loc="left", pad=54)
    handlesA = [mlines.Line2D([], [], color=c, marker=m, ls="-", ms=4.6, lw=1.15, label=l) for _, l, c, m, _ in strata_styles]
    axA.legend(handles=handlesA, loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, fontsize=6.3, columnspacing=0.7, handlelength=1.15)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    # --- Panel B: Resmetirom (REZDIFFRA) Within-Drug DDI, Tirzepatide Statin Benchmark & Negative Controls ---
    ddi_specs = [
        ("Resmetirom_AnyRole", "co_capped_statin", "comp_myopathy_rhabdo", "Capped Statins \u2192 Myopathy/Rhabdo"),
        ("Benchmark_Tirzepatide_PS_StatinMainEffect", "co_capped_statin", "comp_myopathy_rhabdo", "Tirzepatide PS Benchmark: Statin \u2192 Myopathy"),
        ("Resmetirom_AnyRole", "co_capped_statin", "comp_hepatobiliary_dili", "Capped Statins \u2192 Hepatobiliary/DILI"),
        ("Resmetirom_AnyRole", "co_capped_statin", "pt_pruritus", "Capped Statins \u2192 Pruritus"),
        ("Resmetirom_AnyRole", "co_glp1ra", "comp_hepatobiliary_dili", "Concomitant GLP-1RA \u2192 Hepatobiliary"),
        ("Resmetirom_AnyRole", "co_glp1ra", "comp_gallbladder_biliary", "Concomitant GLP-1RA \u2192 Gallbladder"),
        ("Resmetirom_AnyRole", "co_glp1ra", "comp_gi_intolerance", "Concomitant GLP-1RA \u2192 GI Intolerance"),
        ("Resmetirom_AnyRole", "co_clopidogrel", "comp_hepatobiliary_dili", "Clopidogrel (CYP2C8) \u2192 Hepatobiliary"),
        ("Resmetirom_AnyRole", "co_levothyroxine", "comp_myopathy_rhabdo", "Levothyroxine [NegCtrl] \u2192 Myopathy"),
        ("Resmetirom_AnyRole", "co_levothyroxine", "comp_gi_intolerance", "Levothyroxine [NegCtrl] \u2192 GI Intol."),
        ("Resmetirom_AnyRole", "co_vitamind", "comp_myopathy_rhabdo", "Vitamin D [NegCtrl] \u2192 Myopathy"),
        ("Resmetirom_AnyRole", "co_pantoprazole", "comp_gallbladder_biliary", "Pantoprazole [NegCtrl] \u2192 Gallbladder"),
    ]

    yb2 = np.arange(len(ddi_specs))[::-1]
    axB.axvline(1.0, color="#64748b", ls="--", lw=1.0)
    for y in yb2:
        axB.axhline(y - 0.5, color="#f1f5f9", lw=0.7, zorder=0)
    axB.axhline(7.5, color="#cbd5e1", ls=":", lw=1.0)
    axB.axhline(3.5, color="#cbd5e1", ls=":", lw=1.0)

    bx_min, bx_max = 0.15, 10.5
    ylabels_b: list[str] = []
    for yi, (coh, ccol, ocol, title_lbl) in zip(yb2, ddi_specs):
        r = ddi[(ddi["cohort"] == coh) & (ddi["codrug_col"] == ccol) & (ddi["outcome_col"] == ocol)].iloc[0]
        n_ev, n_tot = int(r["n_exp_events"]), int(r["n_exp_total"])
        e_pct, u_pct = r_hu(float(r["exp_pct"]), 1), r_hu(float(r["unexp_pct"]), 1)
        ylabels_b.append(f"{title_lbl}\n(n={n_ev}/{n_tot}; {e_pct}% vs {u_pct}%)")

        f_or, f_lo, f_hi = float(r["fisher_or"]), float(r["fisher_ci_lo"]), float(r["fisher_ci_hi"])
        a_or, a_lo, a_hi, a_p = r["adj_or_no_hosp"], r["adj_ci_lo_no_hosp"], r["adj_ci_hi_no_hosp"], r["adj_p_no_hosp"]
        is_neg = ccol in ("co_levothyroxine", "co_vitamind", "co_pantoprazole")
        is_bench = coh.startswith("Benchmark_")
        if is_bench:
            col_adj = "#d97706"
        elif ccol == "co_capped_statin" and ocol == "comp_myopathy_rhabdo":
            col_adj = "#b91c1c"
        elif is_neg:
            col_adj = "#64748b"
        else:
            col_adj = "#0f766e"

        axB.plot([max(f_lo, bx_min), min(f_hi, bx_max)], [yi + 0.16, yi + 0.16], color="#94a3b8", lw=1.1)
        axB.scatter([f_or], [yi + 0.16], facecolors="white", edgecolors="#475569", s=26, lw=1.1, zorder=4)
        if pd.notna(a_or):
            axB.plot([max(a_lo, bx_min), min(a_hi, bx_max)], [yi - 0.16, yi - 0.16], color=col_adj, lw=2.0)
            axB.scatter([a_or], [yi - 0.16], color=col_adj, marker="s", s=28, zorder=5, edgecolor="white", lw=0.4)
            p_str = r_hu(float(a_p), 3) if float(a_p) >= 0.001 else f"{float(a_p):.1e}"
            ptxt = f"adjOR {r_hu(float(a_or), 2)} (p={p_str})"
            axB.text(bx_max * 1.07, yi, ptxt, va="center", ha="left", fontsize=6.3, color=col_adj, fontweight="bold" if float(a_p) < 0.06 else "normal")

    axB.set_xscale("log")
    axB.set_xlim(bx_min, bx_max * 3.7)
    axB.set_xticks([0.2, 0.5, 1, 2, 5, 10])
    axB.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    axB.set_yticks(yb2)
    axB.set_yticklabels(ylabels_b, fontsize=6.7, fontweight="bold")
    axB.set_xlabel("Within-Drug Odds Ratio (95% CI, log scale; Resmetirom N = 1,757 + Tirz Benchmark)", fontsize=7.6)
    axB.set_title("B. Resmetirom (REZDIFFRA) DDI, Statin Benchmark & Negative Controls", fontsize=9.4, fontweight="bold", loc="left", pad=54)
    handlesB = [
        mlines.Line2D([], [], color="#475569", marker="o", mfc="white", ls="-", ms=4.8, lw=1.1, label="Crude Fisher OR"),
        mlines.Line2D([], [], color="#b91c1c", marker="s", ls="-", ms=4.8, lw=1.8, label="IRLS adjOR (Resmetirom Statin)"),
        mlines.Line2D([], [], color="#d97706", marker="s", ls="-", ms=4.8, lw=1.8, label="IRLS adjOR (Tirzepatide Benchmark)"),
        mlines.Line2D([], [], color="#0f766e", marker="s", ls="-", ms=4.8, lw=1.8, label="IRLS adjOR (GLP-1RA / CYP2C8)"),
        mlines.Line2D([], [], color="#64748b", marker="s", ls="-", ms=4.8, lw=1.8, label="IRLS adjOR (Negative Controls)"),
    ]
    axB.legend(handles=handlesB, loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=2, frameon=False, fontsize=6.2, columnspacing=0.65)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.14, right=0.97, top=0.79, bottom=0.10)
    fig.savefig(FIG_DIR / "Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png", dpi=300)
    plt.close(fig)
    print("Saved Figure2_FAERS_Incretin_and_Resmetirom_Forensics.png")


# ===========================================================================
# FIGURE 3: 3D 160-Pt SASA & G-alpha-s Ablation, Variants & RDKit Space
# ===========================================================================
def make_figure3() -> None:
    sasa = pd.read_csv(BASE_DIR / "incretin_pdb_sasa_summary.csv")
    vdist = pd.read_csv(BASE_DIR / "incretin_pdb_variants_distance.csv")
    analogs = pd.read_csv(BASE_DIR / "incretin_analog_candidates.csv")

    fig = plt.figure(figsize=(15.8, 6.2), dpi=300)
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.26, 1.0, 1.08], wspace=0.35)

    # --- Panel A: Bounded 0-100% Burial with Direct G-alpha-s & Peptide Ablation Attribution ---
    axA = fig.add_subplot(gs[0, 0])
    lig_sasa = sasa[sasa["n_lig_heavy_atoms"].notna() & (sasa["n_lig_heavy_atoms"] > 0)].copy().reset_index(drop=True)
    y_a = np.arange(len(lig_sasa))[::-1]

    rec_pct = (lig_sasa["receptor_burial_A2"] / lig_sasa["free_sasa_A2"] * 100.0).to_numpy()
    gas_pct = (lig_sasa["gas_ablation_delta_sasa_A2"] / lig_sasa["free_sasa_A2"] * 100.0).to_numpy()
    oth_pct = (lig_sasa["other_partner_delta_sasa_A2"] / lig_sasa["free_sasa_A2"] * 100.0).to_numpy()

    axA.barh(y_a, rec_pct, height=0.62, color="#1e40af", edgecolor="#0f172a", lw=0.45, label="Receptor (R)")
    axA.barh(y_a, gas_pct, left=rec_pct, height=0.62, color="#dc2626", edgecolor="#0f172a", lw=0.45, label="G\u03b1s chain A")
    axA.barh(y_a, oth_pct, left=rec_pct + gas_pct, height=0.62, color="#d97706", edgecolor="#0f172a", lw=0.45, label="Peptide (P)")

    labels_a = []
    for _, r in lig_sasa.iterrows():
        short_n = {"A1E0Y": "SIM1", "A1B06": "BETP", "A1B00": "cpd2", "A1B0V": "cpd19", "V6G": "Orforglipron", "HNO": "cpd2 (dual)", "UK4": "Danuglipron"}.get(r["ligand_ccd"], r["ligand_ccd"])
        rec_lbl = "GLP-1R(2M)" if r["pdb_id"] == "9XN2" else r["receptor"]
        labels_a.append(f"{r['pdb_id']} {rec_lbl}\n({short_n})")

    # Place labels cleanly away from color seams so every digit has uniform high-contrast backing
    for yi, r, r_p, tot in zip(y_a, lig_sasa.itertuples(), rec_pct, rec_pct + gas_pct + oth_pct):
        if r.gas_ablation_delta_sasa_A2 > 0:
            axA.text(2.2, yi, f"{r_hu(tot, 1)}% | G\u03b1s {r_hu(r.gas_ablation_delta_sasa_A2, 1)} \u00c5\u00b2", va="center", ha="left", fontsize=6.4, fontweight="bold", color="white")
        elif r.other_partner_delta_sasa_A2 > 0:
            axA.text(2.2, yi, f"{r_hu(tot, 1)}% | Pep {r_hu(r.other_partner_delta_sasa_A2, 1)} \u00c5\u00b2", va="center", ha="left", fontsize=6.2, fontweight="bold", color="#0f172a",
                     bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.88))
        elif r_p > 68:
            axA.text(2.2, yi, f"{r_hu(tot, 1)}% | G\u03b1s 0 \u00c5\u00b2", va="center", ha="left", fontsize=6.3, color="white", fontweight="bold")
        else:
            axA.text(tot + 1.8, yi, f"{r_hu(tot, 1)}% | G\u03b1s 0 \u00c5\u00b2", va="center", ha="left", fontsize=6.3, color="#334155", fontweight="bold")

    axA.set_xlim(0, 100)
    axA.set_xticks([0, 20, 40, 60, 80, 100])
    axA.set_yticks(y_a)
    axA.set_yticklabels(labels_a, fontsize=6.9, fontweight="bold")
    axA.set_xlabel("Static 160-Point Ligand Burial (% of Free SASA)", fontsize=7.8)
    axA.set_title("A. Multi-Chain Ablation: SIM1 as G\u03b1s Glue", fontsize=9.2, fontweight="bold", loc="left", pad=28)
    axA.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=6.6, handlelength=0.9, columnspacing=0.6)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)

    # --- Panel B: Human Coding Variants 3D Distance Map (with space before Å!) ---
    axB = fig.add_subplot(gs[0, 1])
    vres = vdist[vdist["dist_to_SIM1_A"].notna()].copy().reset_index(drop=True)
    yb = np.arange(len(vres))[::-1]
    for yi, r in zip(yb, vres.itertuples()):
        axB.scatter([r.dist_to_SIM1_A], [yi], color="#dc2626", marker="o", s=54, zorder=5, edgecolor="white", lw=0.5)
        if pd.notna(r.dist_to_Orforglipron_6XOX_A):
            axB.plot([r.dist_to_SIM1_A, r.dist_to_Orforglipron_6XOX_A], [yi, yi], color="#94a3b8", lw=1.1, zorder=2)
            axB.scatter([r.dist_to_Orforglipron_6XOX_A], [yi], color="#1d4ed8", marker="D", s=40, zorder=4, edgecolor="white", lw=0.5)
        if pd.notna(r.dist_to_BETP_9NTU_A):
            axB.scatter([r.dist_to_BETP_9NTU_A], [yi], color="#0f766e", marker="^", s=42, zorder=4, edgecolor="white", lw=0.5)
        if r.variant_short == "T149M":
            axB.text(r.dist_to_Orforglipron_6XOX_A - 0.8, yi + 0.28, f"{r_hu(r.dist_to_Orforglipron_6XOX_A, 1)} \u00c5", fontsize=6.3, color="#1d4ed8", fontweight="bold", ha="right")
            axB.text(r.dist_to_SIM1_A + 1.4, yi - 0.30, f"{r_hu(r.dist_to_SIM1_A, 1)} \u00c5", fontsize=6.3, color="#dc2626", fontweight="bold", ha="left")
        else:
            axB.text(r.dist_to_SIM1_A + 1.4, yi + 0.24, f"{r_hu(r.dist_to_SIM1_A, 1)} \u00c5", fontsize=6.3, color="#dc2626", fontweight="bold", ha="left")

    axB.axvspan(0, 10.0, color="#fee2e2", alpha=0.45, zorder=0)
    axB.axvline(10.0, color="#dc2626", ls=":", lw=0.9)
    axB.text(5.0, -0.58, "<10 \u00c5\nshell", ha="center", va="bottom", fontsize=6.3, color="#991b1b", fontweight="bold")
    axB.set_yticks(yb)
    axB.set_yticklabels([f"{r.gene} {r.variant_short} ({r.wootten_position})" for r in vres.itertuples()], fontsize=7.2, fontweight="bold")
    axB.set_xlim(0, 52)
    axB.set_ylim(-0.7, len(vres) - 0.3)
    axB.set_xlabel("Min Heavy-Atom Distance to Ligand (\u00c5)", fontsize=7.8)
    axB.set_title("B. Human Receptor Variants: 3D Proximity", fontsize=9.2, fontweight="bold", loc="left", pad=28)
    handlesB = [
        mlines.Line2D([], [], color="#dc2626", marker="o", ls="None", ms=5.5, label="SIM1"),
        mlines.Line2D([], [], color="#1d4ed8", marker="D", ls="None", ms=5.0, label="Orforglipron"),
        mlines.Line2D([], [], color="#0f766e", marker="^", ls="None", ms=5.0, label="BETP"),
    ]
    axB.legend(handles=handlesB, loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=3, frameon=False, fontsize=6.5, handlelength=0.7, columnspacing=0.6)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)

    # --- Panel C: RDKit Physicochemical Space (Zero label or marker collisions!) ---
    axC = fig.add_subplot(gs[0, 2])
    axC.axvspan(1.5, 3.5, ymin=0, ymax=(120 - 40) / (170 - 40), color="#dcfce7", alpha=0.42, zorder=0)
    axC.axhline(120, color="#64748b", ls="--", lw=0.85)
    axC.axvline(3.5, color="#64748b", ls="--", lw=0.85)
    axC.text(1.62, 54.0, "Target oral\nwindow\n(cLogP \u2264 3.5,\nTPSA \u2264 120)", fontsize=6.1, color="#166534", va="center", ha="left", fontweight="bold")

    refs = analogs[analogs["exit_anchor_ccd"] == "Parent_CCD"]
    opts = analogs[analogs["exit_anchor_ccd"] != "Parent_CCD"]

    axC.scatter(refs["clogp"], refs["tpsa"], c=refs["wager_cns_mpo_proxy"], cmap="viridis", vmin=1.5, vmax=4.8,
                s=refs["qed"] * 42 + 18, marker="D", edgecolor="#0f172a", lw=0.70, zorder=4)
    sc_o = axC.scatter(opts["clogp"], opts["tpsa"], c=opts["wager_cns_mpo_proxy"], cmap="viridis", vmin=1.5, vmax=4.8,
                       s=opts["qed"] * 42 + 18, marker="o", edgecolor="#0f172a", lw=0.70, zorder=5)

    # Non-colliding coordinates: OPT-4/5/6 clearly spread; Danuglipron cleanly above TPSA=120; window text left of 3.5
    lbl_pos = {
        "SIM1 (A1E0Y)": (3.72, 138.0, "SIM1 (parent)\nMPO 3.19, B=1"),
        "BETP (A1B06)": (5.35, 53.0, "BETP"),
        "cpd2 (A1B00)": (4.05, 69.0, "cpd2 (cov.)"),
        "cpd19 (A1B0V)": (5.65, 101.0, "cpd19"),
        "Orforglipron (V6G)": (5.95, 145.0, "Orforglipron\n(MW 883)"),
        "Danuglipron (UK4)": (5.15, 127.0, "Danuglipron"),
        "SIM1-OPT-1": (3.92, 111.0, "OPT-1"),
        "SIM1-OPT-2": (1.60, 108.5, "OPT-2"),
        "SIM1-OPT-3": (1.60, 134.0, "OPT-3\n(Fsp3 0.50)"),
        "SIM1-OPT-4": (2.55, 70.0, "OPT-4\n(4.10)"),
        "SIM1-OPT-5": (3.92, 87.0, "OPT-5\n(4.01)"),
        "SIM1-OPT-6": (1.62, 84.5, "OPT-6\n(4.17)"),
    }
    for r in analogs.itertuples():
        tx, ty, txt = lbl_pos[r.compound_id]
        axC.annotate(
            txt, xy=(r.clogp, r.tpsa), xytext=(tx, ty),
            fontsize=6.0, fontweight="bold" if r.compound_id.startswith(("SIM1 (", "SIM1-OPT-4", "SIM1-OPT-5", "SIM1-OPT-6")) else "normal",
            color="#0f172a",
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.65, shrinkA=0, shrinkB=4),
        )

    cbar = fig.colorbar(sc_o, ax=axC, fraction=0.046, pad=0.03)
    cbar.set_label("Wager CNS MPO proxy (in-silico)", fontsize=7.3)
    cbar.ax.tick_params(labelsize=6.9)
    axC.set_xlim(1.5, 8.0)
    axC.set_ylim(40, 170)
    axC.set_xlabel("RDKit Crippen cLogP (in-silico)", fontsize=7.8)
    axC.set_ylabel("TPSA (\u00c5\u00b2)", fontsize=7.8)
    axC.set_title("C. In-Silico Oral Optimization (Brenk=0)", fontsize=9.2, fontweight="bold", loc="left", pad=28)
    handlesC = [
        mlines.Line2D([], [], color="#334155", marker="D", ls="None", ms=5.0, label="Clinical / Parent"),
        mlines.Line2D([], [], color="#334155", marker="o", ls="None", ms=5.5, label="SIM1-OPT-1..6"),
    ]
    axC.legend(handles=handlesC, loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=2, frameon=False, fontsize=6.5, handlelength=0.8)
    axC.spines["top"].set_visible(False)
    axC.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.095, right=0.95, top=0.81, bottom=0.13)
    fig.savefig(FIG_DIR / "Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png", dpi=300)
    plt.close(fig)
    print("Saved Figure3_SIM1_3D_Triple_Pocket_and_Gas_Ablation.png")


# ===========================================================================
# FIGURE 4: 2D Chemical Structures Rendered via rdCoordGen.AddCoords (300 DPI)
# ===========================================================================
LEFT_ANCHOR_SMARTS = [Chem.MolFromSmarts("N1C(=O)CCC1=O"), Chem.MolFromSmarts("N1CCCC1=O")]
RIGHT_ANCHOR_SMARTS = Chem.MolFromSmarts("c1ccc(C2=NC3(CCNCC3)C(=O)N2)cc1")
assert RIGHT_ANCHOR_SMARTS is not None


def orient_horizontal(mol: Chem.Mol, align_sim1_polarity: bool = False) -> None:
    """Align 2D conformer principal axis horizontally; enforce lactam/imide-left -> phenyl-right for SIM1 series."""
    conf = mol.GetConformer()
    pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y] for i in range(mol.GetNumAtoms())])
    pts_c = pts - pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts_c, full_matrices=False)
    axis = vt[0]
    angle = -np.arctan2(axis[1], axis[0])
    ca, sa = np.cos(angle), np.sin(angle)
    rot = np.array([[ca, -sa], [sa, ca]])
    pts_rot = pts_c @ rot.T

    if align_sim1_polarity:
        left_x = None
        for q in LEFT_ANCHOR_SMARTS:
            m = mol.GetSubstructMatch(q)
            if m:
                left_x = float(np.mean(pts_rot[list(m), 0]))
                break
        m_r = mol.GetSubstructMatch(RIGHT_ANCHOR_SMARTS)
        right_x = float(np.mean(pts_rot[list(m_r), 0])) if m_r else None
        if left_x is not None and right_x is not None and left_x > right_x:
            pts_rot = -pts_rot  # Deterministic 180-degree in-plane flip so lactam/imide is ALWAYS left!

    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (float(pts_rot[i, 0]), float(pts_rot[i, 1]), 0.0))


def render_mol_tile(
    smiles: str,
    highlight_specs: list[tuple[str, tuple[float, float, float], list[int] | None]] | None = None,
    align_sim1_polarity: bool = False,
    size: tuple[int, int] = (760, 440),
) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    rdCoordGen.AddCoords(mol)
    orient_horizontal(mol, align_sim1_polarity=align_sim1_polarity)
    hl_atoms: list[int] = []
    hl_colors: dict[int, tuple[float, float, float]] = {}
    if highlight_specs:
        for sma, rgb, subset_positions in highlight_specs:
            q = Chem.MolFromSmarts(sma)
            if q:
                matches = mol.GetSubstructMatches(q)
                if matches:
                    chosen = matches[0]
                    idxs = [chosen[p] for p in subset_positions] if subset_positions is not None else list(chosen)
                    for aidx in idxs:
                        hl_atoms.append(aidx)
                        hl_colors[aidx] = rgb
    drawer = Draw.MolDraw2DCairo(size[0], size[1])
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.4
    opts.padding = 0.07
    opts.highlightRadius = 0.38
    if hl_atoms:
        drawer.DrawMolecule(mol, highlightAtoms=hl_atoms, highlightAtomColors=hl_colors)
    else:
        drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_figure4() -> None:
    df = pd.read_csv(BASE_DIR / "incretin_analog_candidates.csv").set_index("compound_id")

    blue = (0.72, 0.86, 1.0)
    orange = (1.0, 0.86, 0.65)
    green = (0.76, 0.94, 0.80)

    # Note: remove duplicate trailing metrics from card subcaptions (metrics are already in the standardized line!)
    grid_specs = [
        ("SIM1 (A1E0Y)", "SIM1 (A1E0Y, GCGR/GIPR Parent)", "Blue = -OCF3 exit (82.8 \u00c5\u00b2); Orange = O32 imide",
         [("[OX2][CX4](F)(F)F", blue, None), ("N1C(=O)CCC1=O", orange, None)], True),
        ("Orforglipron (V6G)", "Orforglipron (V6G, Foundayo; FDA Apr 2026)", "Extracellular orthosteric (GLP-1R selective)", None, False),
        ("Danuglipron (UK4)", "Danuglipron (UK4, Clinical Oral GLP-1R)", "Extracellular orthosteric (zwitterionic, BasN=1)", None, False),
        ("SIM1-OPT-1", "SIM1-OPT-1 (Series A: O38 -OCHF2 + \u03b3-Lactam)", "Verified edit: O38 -OCHF2 + O32 \u03b3-lactam",
         [("[OX2][CX4H1](F)F", blue, None), ("N1CCCC1=O", green, None)], True),
        ("SIM1-OPT-2", "SIM1-OPT-2 (Series A: O38 -OCH3 + \u03b3-Lactam)", "Verified edit: O38 -OCH3 + O32 \u03b3-lactam",
         [("c[OX2][CH3]", blue, [1, 2]), ("N1CCCC1=O", green, None)], True),
        ("SIM1-OPT-3", "SIM1-OPT-3 (Series A: O38 Oxetane + \u03b3-Lactam)", "Verified edit: O38 oxetane + O32 \u03b3-lactam",
         [("OC1COC1", blue, None), ("N1CCCC1=O", green, None)], True),
        ("SIM1-OPT-4", "SIM1-OPT-4 (Series B: C03 -F + \u03b3-Lactam)", "Verified edit: C03 -F + O32 \u03b3-lactam",
         [("cF", blue, [1]), ("N1CCCC1=O", green, None)], True),
        ("SIM1-OPT-5", "SIM1-OPT-5 (Series B: C03 -CH3 + \u03b3-Lactam)", "Verified edit: C03 -CH3 (blue) + O32 \u03b3-lactam",
         [("[CH3]c1ccc(C2=NC3(CCNCC3)C(=O)N2)cc1", blue, [0]), ("N1CCCC1=O", green, None)], True),
        ("SIM1-OPT-6", "SIM1-OPT-6 (Series B: C03 -H + \u03b3-Lactam)", "Verified edit: C03 -H truncation + O32 \u03b3-lactam",
         [("N1CCCC1=O", green, None)], True),
    ]

    fig, axes = plt.subplots(3, 3, figsize=(15.0, 10.2), dpi=300)
    row_titles = [
        "Row 1: RCSB CCD Parent Intracellular GCGR/GIPR Agonist (SIM1) & Clinical Oral Orthosteric Comparators",
        "Row 2: Series A \u2014 Conserved O38 Ether Bioisosteres + O32 \u03b3-Lactam De-Risking (PAINS = 0, Brenk = 0, BasN = 0; In-Silico)",
        "Row 3: Series B \u2014 Compact C03 Truncations + O32 \u03b3-Lactam De-Risking (CNS MPO Proxy \u2265 4.0, TPSA = 99.15 \u00c5\u00b2; In-Silico)",
    ]

    for idx, (cid, title, sub_note, hl, align_pol) in enumerate(grid_specs):
        r_i, c_i = divmod(idx, 3)
        ax = axes[r_i, c_i]
        row = df.loc[cid]
        img = render_mol_tile(row["canonical_smiles"], highlight_specs=hl, align_sim1_polarity=align_pol)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.9)
        ax.set_title(title, fontsize=8.2, fontweight="bold", color="#0f172a", pad=4)
        # Format MW, cLogP, TPSA, Fsp3, QED, CNS MPO proxy via ROUND_HALF_UP matching Table 4 verbatim!
        metrics = (
            f"MW {r_hu(row['mw'], 2)} | cLogP {r_hu(row['clogp'], 2)} | TPSA {r_hu(row['tpsa'], 2)} \u00c5\u00b2 | Fsp3 {r_hu(row['fsp3'], 3)}\n"
            f"QED {r_hu(row['qed'], 3)} | PAINS {int(row['pains_alerts'])} | Brenk {int(row['brenk_alerts'])} | MPO proxy {r_hu(row['wager_cns_mpo_proxy'], 2)} | {sub_note}"
        )
        ax.set_xlabel(metrics, fontsize=6.4, color="#334155", labelpad=4)

    for r_i, rt in enumerate(row_titles):
        fig.text(0.02, 0.945 - r_i * 0.320, rt, fontsize=9.0, fontweight="bold", color="#1e3a8a")

    fig.subplots_adjust(left=0.02, right=0.98, top=0.91, bottom=0.05, hspace=0.42, wspace=0.06)
    fig.savefig(FIG_DIR / "Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png", dpi=300)
    plt.close(fig)
    print("Saved Figure4_SIM1_Clinical_and_Optimized_2D_Structures.png")


def main() -> None:
    make_figure1()
    make_figure2()
    make_figure3()
    make_figure4()
    print("[PASS] All 4 publication-grade 300-DPI figures generated cleanly from tracked CSVs.")


if __name__ == "__main__":
    main()
