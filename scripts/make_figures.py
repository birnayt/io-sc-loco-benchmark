#!/usr/bin/env python3
"""Generate 5 publication-grade multi-panel figures (300 DPI PNG + vector PDF).

Reads strictly from data/ inside this repository (zero cloud compute, zero
modification of upstream archives). Follows an Okabe-Ito colorblind-safe
palette, clean axes, editable vector fonts, and zero forbidden dashes.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import TwoSlopeNorm
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_RES = REPO_ROOT / "data" / "results"
DATA_EXT = REPO_ROOT / "data" / "extra_checks"
FIG_DIR = REPO_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Okabe-Ito / muted Nature-style colorblind-safe palette
BLUE = "#0072B2"
DARK_BLUE = "#004C77"
SKY = "#56B4E9"
VERM = "#D55E00"
ORANGE = "#E69F00"
GREEN = "#009E73"
PURPLE = "#CC79A7"
SLATE = "#4A5568"
LIGHT_GRAY = "#E2E8F0"
MID_GRAY = "#94A3B8"
BG_SOFT = "#F8FAFC"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.5,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})


def save_fig(fig: plt.Figure, stem: str) -> None:
    png_path = FIG_DIR / f"{stem}.png"
    pdf_path = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=300, facecolor="white")
    fig.savefig(pdf_path, facecolor="white")
    plt.close(fig)
    print(f"[SAVED] {png_path.name} ({png_path.stat().st_size // 1024} KB), {pdf_path.name} ({pdf_path.stat().st_size // 1024} KB)")


def short_sig_label(s: str) -> str:
    mapping = {
        "A::CXCL13": "CXCL13 (1 gene)",
        "A::Simple3_IFNG_CXCL13_CD274": "Simple3 (IFNG/CXCL13/CD274)",
        "A::CD8A": "CD8A (1 gene)",
        "A::GZMB": "GZMB (1 gene)",
        "A::CD274": "CD274 / PD-L1 (1 gene)",
        "A::MS4A1": "MS4A1 / CD20 (1 gene)",
        "A::IFNG": "IFNG (1 gene)",
        "A::SPP1": "SPP1 (inv.)",
        "A::FracImm_B_plus_Plasma": "B + Plasma frac. (imm.)",
        "A::FracImm_B_cell": "B cell frac. (imm.)",
        "A::FracImm_Plasma": "Plasma frac. (imm.)",
        "A::FracImm_T_NK": "T/NK frac. (imm.)",
        "A::FracImm_Myeloid_inv": "Myeloid frac. (inv.)",
        "A::FracImm_Treg_inv": "Treg frac. (inv.)",
        "B::IRAT_CXCL13_T": "IRAT CXCL13+ T (20g)",
        "B::TLS_12gene_Bcell": "TLS 12-chem. + B (18g)",
        "B::TLS_12chemokine_only": "TLS 12-chemokine (12g)",
        "B::Ayers_2017_GEP18": "Ayers 2017 GEP18 (18g)",
        "B::Chu_2023_TSTR": "Chu 2023 TSTR (inv., 16g)",
        "B::SPP1_TREM2_TAM": "SPP1/TREM2 TAM (inv., 16g)",
        "B::SadeFeldman_2018_TCF7_vs_Ex": "Sade-Feldman TCF7 vs Ex",
        "B::Proliferation_MKI67": "Proliferation MKI67 (12g)",
        "C::LOCO_TopK25_DE_all_raw": "LOCO TopK25 DE (raw)",
        "C::LOCO_TopK50_DE_all_raw": "LOCO TopK50 DE (raw)",
        "C::LOCO_L2_all_raw": "LOCO L2 HVG (raw)",
        "C::LOCO_L2_all_z": "LOCO L2 HVG (z)",
        "C::LOCO_CLR_all_raw": "LOCO CLR comp. (raw)",
        "C::LOCO_CLR_raw": "LOCO CLR comp. (raw)",
        "C::Anchor_CXCL13_plus_L2resid_all_raw": "CXCL13 + L2 resid. (raw)",
        "C::Anchor_CXCL13_plus_L2resid_all_z": "CXCL13 + L2 resid. (z)",
        "C::Anchor_CXCL13_plus_CLR_all_raw": "CXCL13 + CLR (raw)",
        "C::Anchor_CXCL13_plus_TopK25noCX_all_raw": "CXCL13 + TopK25 noCX (raw)",
        "C::Anchor_CXCL13_plus_Simple2_all_raw": "CXCL13 + IFNG/CD274 (raw)",
        "C::Anchor_CXCL13_plus_L2blend50_all_raw": "CXCL13 + L2 blend (raw)",
    }
    return mapping.get(s, s.replace("A::", "").replace("B::", "").replace("C::", ""))


def sig_p_stars(p: float) -> str:
    if not np.isfinite(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


# ===== Figure 1: Cohort Landscape & Data-Integrity Traps =====

def make_fig1() -> None:
    qc = pd.read_csv(DATA_RES / "cohort_qc_summary.csv").set_index("cohort_id")

    rows = [
        # (cohort_id, label, note, group)
        ("GSE246613", "GSE246613 (TNBC-3)", "Unsorted | pCR (RCB 0) | 152.8k cells", "t1"),
        ("GSE314906_IO", "GSE314906_IO (ESCC)", "Unsorted | group* | 299.0k cells", "t1"),
        ("GSE286827", "GSE286827 (HNSCC-2)", "Ficoll whole | reg.>=50% | 226.5k cells", "t1"),
        ("GSE236581", "GSE236581 (CRC/GI)", "Unsorted | CR/TRG0 | 106.0k cells", "t1"),
        ("GSE232240", "GSE232240 (HNSCC-1)", "CD45+ | MPR/pPR | 15.4k cells", "t1"),
        ("GSE266919_IO", "GSE266919_IO (TNBC-2)", "CD45+ | RECIST PR | 90.1k cells", "t1"),
        ("GSE123813_BCC", "GSE123813_BCC (BCC)", "Mixed sort | RECIST | 21.3k cells", "t1"),
        ("GSE205506", "GSE205506 (CRC dMMR)", "Unsorted | pCR | 83.1k cells (no DL)", "t1"),
        ("GSE169246_IO", "GSE169246_IO (TNBC-1)", "CD45+ | RECIST | 60.4k cells", "t1"),
        ("GSE235863", "GSE235863 (HCC HBV+)", "CD45+ | RECIST | 36.4k cells", "t1"),
        ("GSE266919_Chemo", "GSE266919_Chemo (TNBC)", "CD45+ | nab-PTX ctrl | 52.8k cells", "ctrl"),
        ("GSE314906_seq", "GSE314906_seq (ESCC)", "Unsorted | seq. ctrl | 66.5k cells", "ctrl"),
        ("GSE169246_Chemo", "GSE169246_Chemo (TNBC)", "CD45+ | PTX ctrl | 28.8k cells", "ctrl"),
        ("GSE120575_Post", "GSE120575_Post (Mel.)", "SS2 CD45+ | Post-tx | 9.4k cells", "t2"),
        ("Bassez2021", "Bassez2021 (Breast)", "Unsorted | Clonal E/NE | 74.9k cells", "t2"),
        ("GSE120575_Pre", "GSE120575_Pre (Mel.)", "SS2 CD45+ | Pre-tx | 5.9k cells", "t2"),
        ("GSE200996_Post", "GSE200996_Post (HNSCC)", "CD45+ | Post-tx | 54.4k cells", "t2"),
        ("GSE207422_Post", "GSE207422_Post (NSCLC)", "CD45+ | Post-tx | 78.7k cells", "t2"),
        ("GSE200996_Pre", "GSE200996_Pre (HNSCC)", "CD45+ | Pre-tx | 20.2k cells", "t2"),
        ("GSE207422_Pre", "GSE207422_Pre (NSCLC)", "CD45+ | 0 R / 3 NR (excl.) | 13.7k", "t2"),
    ]

    fig = plt.figure(figsize=(15.8, 7.6))
    gs = GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.10, left=0.155, right=0.985, top=0.875, bottom=0.095)

    ax = fig.add_subplot(gs[0, 0])
    y_positions = []
    cur_y = 0.0
    prev_grp = None
    sep_ys = []
    grp_centers: Dict[str, List[float]] = {"t1": [], "ctrl": [], "t2": []}
    for cid, lbl, note, grp in reversed(rows):
        if prev_grp is not None and grp != prev_grp:
            sep_ys.append(cur_y + 0.15)
            cur_y += 0.9
        y_positions.append((cur_y, cid, lbl, note, grp))
        grp_centers[grp].append(cur_y)
        cur_y += 1.0
        prev_grp = grp

    for y, cid, lbl, note, grp in y_positions:
        r = int(qc.loc[cid, "n_R"])
        nr = int(qc.loc[cid, "n_NR"])
        tot = r + nr
        alpha = 0.92 if grp == "t1" else (0.76 if grp == "ctrl" else 0.72)
        hatch = "///" if cid == "GSE205506" else None
        ax.barh(y, r, height=0.68, color=BLUE, edgecolor="white", linewidth=0.5, alpha=alpha, hatch=hatch)
        ax.barh(y, nr, left=r, height=0.68, color=VERM, edgecolor="white", linewidth=0.5, alpha=alpha, hatch=hatch)
        ax.text(tot + 0.65, y, f"{r}/{nr}  {note}", va="center", ha="left", fontsize=6.9, color="#1E293B")

    for sy in sep_ys:
        ax.axhline(sy, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.85)

    # Group labels on far right inside axis
    t1_mid = np.mean(grp_centers["t1"])
    ct_mid = np.mean(grp_centers["ctrl"])
    t2_mid = np.mean(grp_centers["t2"])
    ax.text(59.5, t1_mid, "TIER 1 CORE\n10 cohorts\n187 IO donors\n1.09M cells", ha="right", va="center", fontsize=6.9, fontweight="bold", color=DARK_BLUE,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#EFF6FF", edgecolor="#93C5FD", linewidth=0.7))
    ax.text(59.5, ct_mid, "MATCHED\nCONTROLS\n25 donors\n0.15M cells", ha="right", va="center", fontsize=6.6, fontweight="bold", color="#334155",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F1F5F9", edgecolor="#CBD5E1", linewidth=0.7))
    ax.text(59.5, t2_mid, "TIER 2\nSENSITIVITY\n4 cohorts\n0.26M cells", ha="right", va="center", fontsize=6.6, fontweight="bold", color="#831843",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FDF2F8", edgecolor="#F9A8D4", linewidth=0.7))

    ax.set_yticks([yp[0] for yp in y_positions])
    ax.set_yticklabels([yp[2] for yp in y_positions], fontsize=7.6)
    ax.set_xlim(0, 60.5)
    ax.set_ylim(-0.7, cur_y - 0.15)
    ax.set_xlabel("Number of Donors (Responders / Non-Responders)")
    ax.set_title("A. Open-Access Harmonized Cohort Landscape (1.50M Total Cells)", loc="left", pad=10)
    ax.grid(axis="x", color=LIGHT_GRAY, linewidth=0.6, zorder=0)
    ax.set_axisbelow(True)

    handles = [
        mpatches.Patch(color=BLUE, label="Responder (R / E)"),
        mpatches.Patch(color=VERM, label="Non-Responder (NR / NE)"),
        mpatches.Patch(facecolor="#CBD5E1", edgecolor="white", hatch="///", label="Imbalanced (9/1, excl. from DL)"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=7.0, bbox_to_anchor=(0.99, 0.01))

    # Panel B: 6 Primary-Metadata & Deposited-Matrix Traps
    axb = fig.add_subplot(gs[0, 1])
    axb.set_xlim(0, 10)
    axb.set_ylim(0, 6.55)
    axb.axis("off")
    axb.set_title("B. Six Primary-Metadata and Deposited-Matrix Traps Caught Pre-Analysis", loc="left", pad=10)

    traps = [
        ("1. GSE266919 (TNBC-2)", "OVERLAP + LABEL", VERM,
         "Trap: .rds.gz mixes overlapping GSE169246 (P002 to P025) with new Nab-PTX\ndonors (P031 to P062). Response column flags shrink < 0 (13/3 IO) vs RECIST PR (7/9).",
         "Fix: Disjoint P031 to P062 only (0 overlap); patched RECIST PR; P040 Breast/LN split."),
        ("2. GSE314906 (ESCC)", "MATRIX + ENDPOINT", ORANGE,
         "Trap: whole.h5ad .X is log-normalized (0.63 to 4.60), not raw counts. Clinical\ngroup (26 R / 6 NR) strongly disagrees with pathologic Mandard 1 to 2 (20 / 11).",
         "Fix: Sliced raw integer UMIs from .raw.X; evaluated group and Mandard 1 to 2 separately."),
        ("3. GSE246613 (TNBC-3)", "MISLABELED TABLE", PURPLE,
         "Trap: Deposited TCRtable labels RCB 0 to 1 as pCR and marks 5 donors unknown;\nPatient03 has 2 separate Baseline biopsy barcodes (h03A1_P, h03A2_P).",
         "Fix: Resolved all 34 Baseline donors via Table S1 (RCB 0: 18/16); pooled Patient03."),
        ("4. GSE286827 (HNSCC-2)", "FLIP + CHEMISTRY", BLUE,
         "Trap: Table S1 Partial.pathologic.response flips Pre vs Post for 7 patients;\n3-prime (n=13) vs 5-prime (n=15) 10x chemistries are pooled inside one matrix.",
         "Fix: Verbatim Tumor.regression >= 50% (7/21); exclP32 check; 5' vs 3' platform audit."),
        ("5. GSE236581 (CRC/GI)", "SITE + BORDER", GREEN,
         "Trap: P11 and P24 are duodenal carcinoma (not CRC); P08 contains 6,580 TN\ntumor-normal border cells inside stage I; 5/22 donors received +CapeOx.",
         "Fix: Strictly excluded TN border cells; added CRC20 (n=20), TRG0, and CRPR sensitivities."),
        ("6. GSE169246 (TNBC-1)", "ARM CONFOUND + LOW N", SLATE,
         "Trap: Responder P010 (Lung) has only 8 pre-tx tumor cells. All 9/9 IO+chemo\nbiopsies are metastatic sites while 5/6 chemo-only biopsies are primary breast.",
         "Fix: Flagged exclP010 (0.575 to 0.733); site-residualized & site-adjusted interaction."),
    ]

    top_y = 6.22
    box_h = 0.89
    gap = 0.14
    for i, (title, badge, col, body, fix) in enumerate(traps):
        y0 = top_y - (i + 1) * box_h - i * gap
        rect = mpatches.FancyBboxPatch((0.08, y0), 9.84, box_h,
                                       boxstyle="round,pad=0.03,rounding_size=0.12",
                                       facecolor=BG_SOFT, edgecolor=col, linewidth=1.15)
        axb.add_patch(rect)
        strip = mpatches.Rectangle((0.08, y0 + 0.01), 0.16, box_h - 0.02,
                                   facecolor=col, edgecolor=col, linewidth=0.2, zorder=3)
        axb.add_patch(strip)
        axb.text(0.42, y0 + box_h - 0.17, title, fontsize=8.0, fontweight="bold", color="#0F172A", va="center")
        axb.text(9.75, y0 + box_h - 0.17, badge, fontsize=6.1, fontweight="bold", color="white",
                 ha="right", va="center",
                 bbox=dict(boxstyle="round,pad=0.22", facecolor=col, edgecolor="none"))
        axb.text(0.42, y0 + 0.39, body, fontsize=6.7, color="#334155", va="center", linespacing=1.32)
        axb.text(0.42, y0 + 0.08, fix, fontsize=6.6, fontweight="bold", color=DARK_BLUE, va="center")

    fig.suptitle(
        "Study 4A-v2 Design: 10 Open Pre-Treatment 10x IO Cohorts, Controls, Sensitivity Panel, and Pre-Analysis Data Audits",
        fontsize=11.6, fontweight="bold", x=0.5, y=0.96, color="#0F172A"
    )
    fig.text(
        0.5, 0.922,
        "*GSE314906_IO primary endpoint is clinical/RECIST group (26 R / 6 NR); pathologic Mandard 1 to 2 (20 R / 11 NR) is evaluated separately. Total harmonized = 1,496,295 cells across 30 donor bundles.",
        ha="center", fontsize=7.6, color=SLATE
    )
    save_fig(fig, "fig1_cohort_landscape")


# ===== Figure 2: Headline LOCO Leaderboard =====

def make_fig2() -> None:
    meta = pd.read_csv(DATA_RES / "meta_pooled_tier1.csv")
    m_all = meta[meta["pool"] == "Tier1_Full_AllCells_raw"].set_index("signature")
    m_tnk = meta[meta["pool"] == "Tier1_TNKOnly_raw"].set_index("signature")
    per_all = pd.read_csv(DATA_RES / "per_cohort_tier1_all_raw.csv")

    ext_path = DATA_EXT / "meta_pooled_familyc_and_anchor.csv"
    has_ext = ext_path.exists()
    if has_ext:
        ext = pd.read_csv(ext_path)
        e_all = ext[ext["pool"] == "Tier1_Full_AllCells_raw_FamilyC_Anchor"].set_index("signature")
        e_tnk = ext[ext["pool"] == "Tier1_Full_TNKOnly_raw_FamilyC_Anchor"].set_index("signature")
    else:
        e_all = pd.DataFrame()
        e_tnk = pd.DataFrame()

    # Curated ordered leaderboard (18 representative models across Families A, B, C, and Anchor)
    entries = [
        ("A::CXCL13", "A"),
        ("A::Simple3_IFNG_CXCL13_CD274", "A"),
        ("B::IRAT_CXCL13_T", "B"),
        ("B::TLS_12gene_Bcell", "B"),
        ("C::LOCO_CLR_raw", "C"),
        ("C::LOCO_TopK25_DE_all_raw", "C"),
        ("C::LOCO_TopK50_DE_all_raw", "C"),
        ("B::Ayers_2017_GEP18", "B"),
        ("A::CD8A", "A"),
        ("A::GZMB", "A"),
        ("A::CD274", "A"),
        ("A::MS4A1", "A"),
        ("A::IFNG", "A"),
        ("C::LOCO_L2_all_raw", "C"),
        ("B::Chu_2023_TSTR", "B"),
        ("B::SPP1_TREM2_TAM", "B"),
        ("B::SadeFeldman_2018_TCF7_vs_Ex", "B"),
    ]
    # Insert anchor rows directly below Simple3 if available
    if has_ext:
        anchor_rows = [
            ("C::Anchor_CXCL13_plus_L2resid_all_raw", "ANC"),
            ("C::Anchor_CXCL13_plus_CLR_all_raw", "ANC"),
            ("C::Anchor_CXCL13_plus_TopK25noCX_all_raw", "ANC"),
            ("C::Anchor_CXCL13_plus_Simple2_all_raw", "ANC"),
        ]
        entries = entries[:2] + anchor_rows + entries[2:]

    def get_row(sig: str, comp: str) -> pd.Series | None:
        if comp == "all":
            if sig in m_all.index:
                return m_all.loc[sig]
            if sig in e_all.index:
                return e_all.loc[sig]
        else:
            tnk_sig = sig.replace("_all_raw", "_tnk_raw").replace("_CLR_raw", "_CLR_tnk_raw")
            if tnk_sig in m_tnk.index:
                return m_tnk.loc[tnk_sig]
            if tnk_sig in e_tnk.index:
                return e_tnk.loc[tnk_sig]
        return None

    fam_col = {"A": BLUE, "B": VERM, "C": GREEN, "ANC": PURPLE}

    # Build cohort order for Panel C heatmap (sorted by CXCL13 AllCells AUROC, imbalanced last)
    coh_order = [
        ("GSE123813_BCC", "BCC\n(11)"),
        ("GSE235863", "HCC\n(7)"),
        ("GSE246613", "TNBC-3\n(34)"),
        ("GSE236581", "CRC/GI\n(22)"),
        ("GSE266919_IO", "TNBC-2\n(16)"),
        ("GSE314906_IO", "ESCC\n(32)"),
        ("GSE286827", "HNSCC-2\n(28)"),
        ("GSE232240", "HNSCC-1\n(18)"),
        ("GSE169246_IO", "TNBC-1\n(9)"),
        ("GSE205506", "dMMR*\n(10)"),
    ]

    fig = plt.figure(figsize=(17.2, 8.8))
    gs = GridSpec(1, 3, width_ratios=[1.25, 0.90, 1.38], wspace=0.07, left=0.175, right=0.985, top=0.865, bottom=0.115)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1], sharey=ax1)
    ax3 = fig.add_subplot(gs[0, 2], sharey=ax1)

    n_rows = len(entries)
    ys = np.arange(n_rows)[::-1]

    ax1.axvline(0.50, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.9, zorder=0)
    ax1.axvline(float(m_all.loc["A::CXCL13", "pooled_auroc_dl"]), color=BLUE, linestyle=(0, (1.5, 1.5)), linewidth=0.8, alpha=0.55, zorder=0)
    ax2.axvline(0.00, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.9, zorder=0)

    heat_mat = np.full((n_rows, len(coh_order)), np.nan)
    per_lookup = {}
    for _, r in per_all.iterrows():
        per_lookup[(r["signature"], r["cohort"])] = float(r["auroc"])
    # Load extra anchor per-cohort values if present
    ext_per_path = DATA_EXT / "per_cohort_familyc_complete_all.csv"
    if ext_per_path.exists():
        ep_df = pd.read_csv(ext_per_path)
        for _, r in ep_df.iterrows():
            per_lookup[(r["signature"], r["cohort"])] = float(r["auroc"])

    for idx, (sig, fam) in enumerate(entries):
        y = ys[idx]
        col = fam_col[fam]
        ra = get_row(sig, "all")
        rt = get_row(sig, "tnk")
        if ra is not None:
            pa, lo, hi, i2 = float(ra["pooled_auroc_dl"]), float(ra["ci_lo"]), float(ra["ci_hi"]), float(ra["I2"])
            ax1.errorbar(pa, y + 0.14, xerr=[[pa - lo], [hi - pa]], fmt="o", color=col,
                         markersize=5.2, elinewidth=1.4, capsize=2.0, zorder=3)
            ax1.text(0.895, y + 0.14, f"{pa:.3f}", va="center", ha="right", fontsize=6.2, color="#0F172A", fontweight="bold" if idx == 0 else "normal")
            ax1.text(0.955, y + 0.14, f"{i2:.0f}%", va="center", ha="right", fontsize=5.8, color=SLATE)
            if sig != "A::CXCL13" and np.isfinite(ra.get("dAUC_dl_vs_CXCL13", np.nan)):
                d = float(ra["dAUC_dl_vs_CXCL13"])
                dl = float(ra["dCIlo_vs_CXCL13"])
                dh = float(ra["dCIhi_vs_CXCL13"])
                dp = float(ra["dP_vs_CXCL13"])
                ax2.errorbar(d, y + 0.14, xerr=[[d - dl], [dh - d]], fmt="o", color=col,
                             markersize=4.8, elinewidth=1.3, capsize=1.9, zorder=3)
                st = sig_p_stars(dp)
                if st:
                    ax2.text(dl - 0.012, y + 0.14, st, va="center", ha="right", fontsize=6.8, color=col, fontweight="bold")
        if rt is not None:
            pt, lot, hit = float(rt["pooled_auroc_dl"]), float(rt["ci_lo"]), float(rt["ci_hi"])
            ax1.errorbar(pt, y - 0.16, xerr=[[pt - lot], [hit - pt]], fmt="D", color=col,
                         markerfacecolor="white", markeredgewidth=1.05, markersize=4.3, elinewidth=1.0, alpha=0.88, capsize=1.6, zorder=2)
            if sig != "A::CXCL13" and np.isfinite(rt.get("dAUC_dl_vs_CXCL13", np.nan)):
                d = float(rt["dAUC_dl_vs_CXCL13"])
                dl = float(rt["dCIlo_vs_CXCL13"])
                dh = float(rt["dCIhi_vs_CXCL13"])
                dp = float(rt["dP_vs_CXCL13"])
                ax2.errorbar(d, y - 0.16, xerr=[[d - dl], [dh - d]], fmt="D", color=col,
                             markerfacecolor="white", markeredgewidth=1.0, markersize=4.0, elinewidth=0.95, alpha=0.88, capsize=1.5, zorder=2)
                st = sig_p_stars(dp)
                if st:
                    ax2.text(dh + 0.012, y - 0.16, st, va="center", ha="left", fontsize=6.5, color=col, fontweight="bold")
        if idx % 2 == 1:
            ax1.axhspan(y - 0.5, y + 0.5, color="#F8FAFC", zorder=-1)
            ax2.axhspan(y - 0.5, y + 0.5, color="#F8FAFC", zorder=-1)
        for j, (cid, _) in enumerate(coh_order):
            heat_mat[idx, j] = per_lookup.get((sig, cid), np.nan)

    # Panel A formatting
    ax1.set_yticks(ys)
    ax1.set_yticklabels([short_sig_label(s) for s, _ in entries], fontsize=7.2)
    ax1.set_xlim(0.24, 0.965)
    ax1.set_ylim(-0.65, n_rows - 0.35)
    ax1.text(0.895, n_rows - 0.22, "AUC", ha="right", va="bottom", fontsize=6.1, fontweight="bold", color="#0F172A")
    ax1.text(0.955, n_rows - 0.22, "I²", ha="right", va="bottom", fontsize=6.1, fontweight="bold", color=SLATE)
    ax1.set_xlabel("DerSimonian-Laird Pooled AUROC (95% CI, k=9)")
    ax1.set_title("A. Pooled Out-of-Cohort AUROC", loc="left", pad=12)
    ax1.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5, zorder=0)

    # Panel B formatting
    plt.setp(ax2.get_yticklabels(), visible=False)
    ax2.tick_params(axis="y", length=0)
    ax2.set_xlim(-0.56, 0.16)
    ax2.set_xlabel("Paired Bootstrap Delta AUROC vs CXCL13")
    ax2.set_title("B. Delta vs CXCL13 (95% CI)", loc="left", pad=12)
    ax2.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5, zorder=0)

    # Panel C heatmap
    norm = TwoSlopeNorm(vmin=0.15, vcenter=0.50, vmax=0.95)
    im = ax3.imshow(heat_mat, aspect="auto", cmap="RdBu", norm=norm, extent=[-0.5, len(coh_order) - 0.5, -0.5, n_rows - 0.5], interpolation="nearest")
    plt.setp(ax3.get_yticklabels(), visible=False)
    ax3.tick_params(axis="y", length=0)
    ax3.set_xticks(range(len(coh_order)))
    ax3.set_xticklabels([lbl for _, lbl in coh_order], fontsize=6.6)
    ax3.axvline(8.5, color="#0F172A", linewidth=1.2, linestyle=(0, (3, 2)))
    for i in range(n_rows):
        y = ys[i]
        for j in range(len(coh_order)):
            v = heat_mat[i, j]
            if np.isfinite(v):
                txt_col = "white" if (v < 0.30 or v > 0.78) else "#0F172A"
                ax3.text(j, y, f"{v:.2f}", ha="center", va="center", fontsize=5.8, color=txt_col, fontweight="bold" if i == 0 else "normal")
    ax3.set_title("C. Per-Cohort AllCells Raw AUROC (10 Tier 1 Cohorts)", loc="left", pad=12)
    cax = fig.add_axes([0.745, 0.042, 0.19, 0.016])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label("AUROC (centered at 0.50 chance)", fontsize=7.0, labelpad=2)
    cbar.ax.tick_params(labelsize=6.5)

    # Shared legend along bottom left/middle
    leg_handles = [
        plt.Line2D([0], [0], marker="o", color=BLUE, lw=1.2, label="Family A (1 to 3g baseline)"),
        plt.Line2D([0], [0], marker="o", color=VERM, lw=1.2, label="Family B (published sig.)"),
        plt.Line2D([0], [0], marker="o", color=GREEN, lw=1.2, label="Family C (LOCO ML)"),
        plt.Line2D([0], [0], marker="o", color=PURPLE, lw=1.2, label="CXCL13 + anchor ablation"),
        plt.Line2D([0], [0], marker="o", color="#334155", lw=0, markersize=5, label="Filled: AllCells"),
        plt.Line2D([0], [0], marker="D", color="#334155", markerfacecolor="white", lw=0, markersize=4.5, label="Open: T/NK-Only"),
    ]
    fig.legend(handles=leg_handles, loc="lower left", bbox_to_anchor=(0.045, 0.018), ncol=3, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.9)

    fig.suptitle(
        "Single-Gene CXCL13 Shows Moderate Discrimination Without Significant Gain From Tested Signatures or Linear LOCO Models",
        fontsize=10.8, fontweight="bold", x=0.5, y=0.958, color="#0F172A"
    )
    fig.text(
        0.5, 0.922,
        "Zero-leakage donor-level evaluation across k=9 Tier 1 cohorts (177 donors). Marginal DL (A) weights by Hanley-McNeil SE; paired delta (B) weights by paired-bootstrap SE (* p<0.05, ** p<0.01, *** p<0.001; left=All, right=T/NK). *dMMR=9/1.",
        ha="center", fontsize=7.3, color=SLATE
    )
    save_fig(fig, "fig2_loco_leaderboard")


# ===== Figure 3: Confounders, Endpoints, Biopsy Site & Chemistry =====

def make_fig3() -> None:
    meta = pd.read_csv(DATA_RES / "meta_pooled_tier1.csv")
    m_mand = pd.read_csv(DATA_EXT / "meta_pooled_mandard12.csv")
    t2 = pd.read_csv(DATA_RES / "per_cohort_tier2_sensitivity.csv")
    site = pd.read_csv(DATA_RES / "biopsy_site_confounding.csv")
    plat = pd.read_csv(DATA_RES / "gse286827_platform_5p_vs_3p.csv")
    p040 = pd.read_csv(DATA_RES / "gse266919_p040_paired_breast_vs_ln.csv").set_index("site")

    sigs = [
        "A::CXCL13",
        "A::Simple3_IFNG_CXCL13_CD274",
        "B::IRAT_CXCL13_T",
        "B::Ayers_2017_GEP18",
        "B::TLS_12gene_Bcell",
        "A::CD274",
        "A::IFNG",
        "B::SPP1_TREM2_TAM",
        "B::SadeFeldman_2018_TCF7_vs_Ex",
    ]
    row_labels = [short_sig_label(s) for s in sigs]

    def meta_val(df: pd.DataFrame, pool: str, s: str) -> float:
        sub = df[(df["pool"] == pool) & (df["signature"] == s)]
        return float(sub["pooled_auroc_dl"].iloc[0]) if len(sub) else np.nan

    def t2_val(coh: str, s: str) -> float:
        sub = t2[(t2["cohort"] == coh) & (t2["signature"] == s)]
        return float(sub["auroc"].iloc[0]) if len(sub) else np.nan

    cols = [
        ("RECIST\n(k=4)", lambda s: meta_val(meta, "Tier1_RECIST", s)),
        ("Path. Mand.12\n(k=5)", lambda s: meta_val(m_mand, "Tier1_Pathologic_Mandard12_AllCells_raw", s)),
        ("Sorted CD45/3\n(k=5)", lambda s: meta_val(meta, "Tier1_Sorted_CD45_or_CD3", s)),
        ("Unsorted TME\n(k=4)", lambda s: meta_val(meta, "Tier1_Unsorted_WholeTME", s)),
        ("Bassez Clonal\n(n=26)", lambda s: t2_val("Bassez2021", s)),
        ("SS2 Mel. Pre\n(n=19)", lambda s: t2_val("GSE120575_Pre", s)),
        ("NSCLC Post\n(n=12)", lambda s: t2_val("GSE207422_Post", s)),
        ("HNSCC Post\n(n=19)", lambda s: t2_val("GSE200996_Post", s)),
    ]
    mat = np.array([[fn(s) for _, fn in cols] for s in sigs], dtype=float)

    fig = plt.figure(figsize=(16.0, 7.6))
    gs = GridSpec(2, 2, width_ratios=[1.32, 1.0], height_ratios=[1.0, 1.0], wspace=0.22, hspace=0.52,
                  left=0.145, right=0.975, top=0.835, bottom=0.165)
    axa = fig.add_subplot(gs[:, 0])
    axb1 = fig.add_subplot(gs[0, 1])
    axb2 = fig.add_subplot(gs[1, 1])

    norm = TwoSlopeNorm(vmin=0.10, vcenter=0.50, vmax=0.95)
    im = axa.imshow(mat, aspect="auto", cmap="RdBu", norm=norm, interpolation="nearest")
    axa.set_xticks(range(len(cols)))
    axa.set_xticklabels([c[0] for c in cols], fontsize=7.0, rotation=20, ha="right")
    axa.set_yticks(range(len(sigs)))
    axa.set_yticklabels(row_labels, fontsize=7.8)
    axa.axvline(3.5, color="#0F172A", linewidth=1.4, linestyle=(0, (3, 2)))
    axa.axvline(1.5, color="#334155", linewidth=0.8, linestyle=":")
    for i in range(len(sigs)):
        for j in range(len(cols)):
            v = mat[i, j]
            if np.isfinite(v):
                tc = "white" if (v < 0.28 or v > 0.78) else "#0F172A"
                axa.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.3, color=tc, fontweight="bold" if (v >= 0.80 or v <= 0.22) else "normal")
    axa.text(1.5, -0.62, "Tier 1 Core Strata (DL pooled)", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=DARK_BLUE)
    axa.text(5.5, -0.62, "Tier 2 Sensitivity (separate)", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#831843")
    axa.set_title("A. AUROC Across Endpoint, Sorting, Surrogate, Platform, and Timing", loc="left", pad=26)

    cax = fig.add_axes([0.23, 0.052, 0.25, 0.017])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("AUROC (0.50 = chance)", fontsize=7.2, labelpad=3)
    cb.ax.tick_params(labelsize=6.8)

    # Panel B1: GSE169246_IO Biopsy-Site Residualization Dumbbell
    s169 = site[site["cohort"] == "GSE169246_IO"].set_index("signature")
    site_sigs = [
        "A::IFNG",
        "B::IRAT_CXCL13_T",
        "A::CD274",
        "B::Ayers_2017_GEP18",
        "B::TLS_12gene_Bcell",
        "A::CXCL13",
        "A::FracImm_B_cell",
    ]
    sy = np.arange(len(site_sigs))[::-1]
    axb1.axvline(0.50, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.85)
    for k, s in enumerate(site_sigs):
        y = sy[k]
        raw = float(s169.loc[s, "auc_raw"])
        res = float(s169.loc[s, "auc_site_resid"])
        delta = res - raw
        lc = GREEN if delta >= 0 else VERM
        axb1.annotate("", xy=(res, y), xytext=(raw, y),
                      arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", color=lc, lw=1.6))
        axb1.scatter([raw], [y], color="white", edgecolor=SLATE, s=34, zorder=4, linewidth=1.2)
        axb1.scatter([res], [y], color=lc, edgecolor="white", s=40, zorder=5, linewidth=0.5)
        sign_str = f"+{delta:.2f}" if delta >= 0 else f"{delta:.2f}"
        tx = max(raw, res) + 0.025
        axb1.text(tx, y, f"{raw:.2f} -> {res:.2f} ({sign_str})", va="center", ha="left", fontsize=6.5, color="#0F172A")
    axb1.set_yticks(sy)
    axb1.set_yticklabels([short_sig_label(s) for s in site_sigs], fontsize=7.1)
    axb1.set_xlim(0.10, 1.24)
    axb1.set_xlabel("AUROC in GSE169246_IO (n=9; 3 within-LN pairs only; singletons = 0)")
    axb1.set_title("B. Biopsy-Site Non-Identifiability Swings (GSE169246_IO)", loc="left", pad=8)
    axb1.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)
    # Compact paired P040 callout in open lower-left region
    ratio_pl = float(p040.loc["lymph_node", "frac_Plasma"]) / float(p040.loc["breast", "frac_Plasma"])
    cx_b, cx_l = float(p040.loc["breast", "CXCL13"]), float(p040.loc["lymph_node", "CXCL13"])
    tls_b, tls_l = float(p040.loc["breast", "TLS_12gene_Bcell"]), float(p040.loc["lymph_node", "TLS_12gene_Bcell"])
    axb1.text(0.015, 0.045,
              f"P040 paired Breast vs LN\nPlasma: {ratio_pl:.1f}x higher in LN\nCXCL13: {cx_b:.2f} vs {cx_l:.2f}\nTLS: {tls_b:.2f} vs {tls_l:.2f}",
              transform=axb1.transAxes, ha="left", va="bottom", fontsize=6.1, color="#0F172A",
              bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFFBEB", edgecolor="#F59E0B", linewidth=0.8))

    # Panel B2: GSE286827 5-prime vs 3-prime Chemistry Gap
    plat_sigs = [
        "B::TLS_12gene_Bcell",
        "A::CXCL13",
        "A::CD8A",
        "A::IFNG",
        "B::Ayers_2017_GEP18",
        "B::IRAT_CXCL13_T",
        "A::FracImm_B_cell",
    ]
    ps_df = plat.set_index("signature").loc[plat_sigs]
    py = np.arange(len(plat_sigs))[::-1]
    bh = 0.34
    axb2.axvline(0.50, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.85)
    axb2.barh(py + bh / 2, ps_df["auc_5p"], height=bh, color=BLUE, label="5-prime (n=15: 4 R / 11 NR)")
    axb2.barh(py - bh / 2, ps_df["auc_3p"], height=bh, color=ORANGE, label="3-prime (n=13: 3 R / 10 NR)")
    for k, s in enumerate(plat_sigs):
        y = py[k]
        v5 = float(ps_df.loc[s, "auc_5p"])
        v3 = float(ps_df.loc[s, "auc_3p"])
        axb2.text(v5 + 0.012, y + bh / 2, f"{v5:.2f}", va="center", ha="left", fontsize=6.2, color=DARK_BLUE)
        axb2.text(v3 + 0.012, y - bh / 2, f"{v3:.2f}", va="center", ha="left", fontsize=6.2, color="#92400E")
    axb2.set_yticks(py)
    axb2.set_yticklabels([short_sig_label(s) for s in plat_sigs], fontsize=7.1)
    axb2.set_xlim(0.0, 1.00)
    axb2.set_xlabel("AUROC in GSE286827 (CXCL13 diff +0.35, p=0.14; nominal, imprecise)")
    axb2.set_title("C. 10x Chemistry Split in GSE286827 (5-prime vs 3-prime)", loc="left", pad=16)
    axb2.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)
    axb2.legend(loc="lower right", bbox_to_anchor=(1.0, -0.35), ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.6)

    fig.suptitle(
        "Design and Technical Confounders Associate with Large AUROC Shifts Across Cohorts",
        fontsize=11.6, fontweight="bold", x=0.5, y=0.958, color="#0F172A"
    )
    fig.text(
        0.5, 0.922,
        "Endpoint and sorting correlate in open cohorts (3/4 unsorted are pathologic; 4/5 sorted are RECIST). Panel B reflects non-identifiability (3 within-LN pairs); Panel C is underpowered (CXCL13 p=0.14, TLS p=0.055).",
        ha="center", fontsize=7.3, color=SLATE
    )
    save_fig(fig, "fig3_confounders_endpoints")


# ===== Figure 4: Predictive vs Prognostic (TNBC Matched Controls) =====

def make_fig4() -> None:
    inter = pd.read_csv(DATA_RES / "tnbc_predictive_vs_prognostic.csv")
    cont = pd.read_csv(DATA_RES / "continuous_spearman_audits.csv")

    fig = plt.figure(figsize=(16.0, 6.5))
    gs = GridSpec(1, 3, width_ratios=[1.12, 1.12, 1.00], wspace=0.34, left=0.055, right=0.98, top=0.835, bottom=0.19)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])

    # Panel A: IO vs Chemo-only AUROC scatter
    ax1.fill_between([0.15, 0.52], 0.52, 0.92, color="#EFF6FF", alpha=0.65, zorder=0)
    ax1.plot([0.15, 0.92], [0.15, 0.92], color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=1.0, label="Parity (prognostic)")
    ax1.axhline(0.50, color="#CBD5E1", linewidth=0.7, linestyle=":")
    ax1.axvline(0.50, color="#CBD5E1", linewidth=0.7, linestyle=":")

    fam_col = {"A": BLUE, "B": VERM}
    key_labels = {
        "A::FracImm_B_plus_Plasma": ("B+Plasma", (6, 4)),
        "A::FracImm_B_cell": ("B cell", (-18, 8)),
        "A::SPP1": ("SPP1", (6, -2)),
        "A::CXCL13": ("CXCL13", (-26, 6)),
        "A::FracImm_Plasma": ("Plasma", (-28, -9)),
        "A::MS4A1": ("MS4A1", (6, 2)),
        "B::Chu_2023_TSTR": ("TSTR", (6, 2)),
        "B::TLS_12gene_Bcell": ("TLS 12g", (-26, 6)),
        "A::CD274": ("CD274", (-26, -10)),
        "B::IRAT_CXCL13_T": ("IRAT", (-24, 5)),
        "B::Ayers_2017_GEP18": ("GEP18", (6, -9)),
        "A::IFNG": ("IFNG", (6, 1)),
        "A::CD8A": ("CD8A", (6, -10)),
        "A::FracImm_T_NK": ("T/NK", (6, -2)),
    }
    for _, r in inter.iterrows():
        sig = r["signature"]
        x, y = float(r["auc_TNBC_Chemo_n18"]), float(r["auc_TNBC_IO_n25"])
        fam = sig.split("::")[0]
        is_key = sig in key_labels
        sz = 62 if sig in ("A::FracImm_B_plus_Plasma", "A::CXCL13", "B::Ayers_2017_GEP18") else (42 if is_key else 20)
        al = 0.95 if is_key else 0.30
        edge = "#0F172A" if sig == "A::FracImm_B_plus_Plasma" else "white"
        ax1.scatter(x, y, s=sz, color=fam_col.get(fam, SLATE), alpha=al, edgecolor=edge, linewidth=0.9 if sig == "A::FracImm_B_plus_Plasma" else 0.5, zorder=4 if is_key else 2)
        if is_key:
            lbl, (dx, dy) = key_labels[sig]
            ax1.annotate(lbl, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=6.4,
                         fontweight="bold" if sig in ("A::FracImm_B_plus_Plasma", "A::CXCL13") else "normal",
                         color="#0F172A")
    ax1.text(0.18, 0.895, "IO-favored\nquadrant", fontsize=6.7, color=DARK_BLUE, fontweight="bold", va="top")
    ax1.set_xlim(0.16, 0.72)
    ax1.set_ylim(0.24, 0.91)
    ax1.set_xlabel("Chemo-Only Control AUROC (n=18)")
    ax1.set_ylabel("Chemo + IO AUROC (n=25)")
    ax1.set_title("A. TNBC IO vs Chemo-Only AUROC", loc="left", pad=10)
    leg_a = [
        plt.Line2D([0], [0], marker="o", color=BLUE, lw=0, markersize=5.5, label="Family A"),
        plt.Line2D([0], [0], marker="o", color=VERM, lw=0, markersize=5.5, label="Family B"),
        plt.Line2D([0], [0], color=MID_GRAY, linestyle=(0, (3, 2)), lw=1.0, label="Parity"),
    ]
    ax1.legend(handles=leg_a, loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.6)

    # Panel B: Interaction beta (raw ± 1.96 SE) + site-adjusted beta
    focus_int = [
        "A::FracImm_B_plus_Plasma",
        "A::MS4A1",
        "A::FracImm_Plasma",
        "A::FracImm_B_cell",
        "B::Chu_2023_TSTR",
        "A::SPP1",
        "A::CXCL13",
        "A::CD274",
        "B::TLS_12gene_Bcell",
        "B::IRAT_CXCL13_T",
        "A::CD8A",
        "B::Ayers_2017_GEP18",
        "A::IFNG",
    ]
    idf = inter.set_index("signature").loc[focus_int]
    iy = np.arange(len(focus_int))[::-1]
    ax2.axvline(0.0, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.9)
    for k, s in enumerate(focus_int):
        y = iy[k]
        b = float(idf.loc[s, "beta_interaction"])
        se = float(idf.loc[s, "se_interaction"])
        bs = float(idf.loc[s, "beta_interaction_site_adj"])
        ps = float(idf.loc[s, "lrt_p_interaction_site_adj"])
        col = BLUE if ps < 0.05 else (SLATE if ps < 0.20 else MID_GRAY)
        ax2.errorbar(b, y + 0.12, xerr=1.96 * se, fmt="o", color=col, markersize=4.8, elinewidth=1.3, capsize=2.0, zorder=3)
        ax2.scatter([bs], [y - 0.14], marker="^", color="white", edgecolor=VERM if ps < 0.05 else col, s=30, linewidth=1.1, zorder=4)
        p_txt = f"p={ps:.3f}*" if ps < 0.05 else f"p={ps:.2f}"
        ax2.text(6.35, y, p_txt, va="center", ha="right", fontsize=6.2, color=VERM if ps < 0.05 else SLATE, fontweight="bold" if ps < 0.05 else "normal")
    ax2.set_yticks(iy)
    ax2.set_yticklabels([short_sig_label(s) for s in focus_int], fontsize=6.8)
    ax2.set_xlim(-2.4, 6.55)
    ax2.set_xlabel("Interaction Coefficient beta (signature x IO arm)")
    ax2.set_title("B. Arm Interaction (Cohort & Site-Adj.)", loc="left", pad=10)
    ax2.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)
    leg_b = [
        plt.Line2D([0], [0], marker="o", color=SLATE, lw=1.2, markersize=4.8, label="Raw beta (95% CI)"),
        plt.Line2D([0], [0], marker="^", color=VERM, markerfacecolor="white", lw=0, markersize=5.0, label="Site-adj. beta"),
    ]
    ax2.legend(handles=leg_b, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.5)

    # Panel C: GSE266919_IO continuous tumor shrinkage Spearman rho
    c_bio = cont[(cont["cohort"] == "GSE266919_IO") & (cont["metric"] == "neg_biopsy_rel_change_posR")].set_index("signature")
    c_tgt = cont[(cont["cohort"] == "GSE266919_IO") & (cont["metric"] == "neg_target_rel_change_posR")].set_index("signature")
    csigs = [
        "A::FracImm_B_plus_Plasma",
        "A::SPP1",
        "A::FracImm_B_cell",
        "A::FracImm_Plasma",
        "A::MS4A1",
        "A::CXCL13",
        "B::TLS_12gene_Bcell",
        "A::CD274",
        "A::IFNG",
        "B::IRAT_CXCL13_T",
        "B::Ayers_2017_GEP18",
        "A::FracImm_T_NK",
    ]
    cy = np.arange(len(csigs))[::-1]
    bh = 0.34
    ax3.axvline(0.0, color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.9)
    for k, s in enumerate(csigs):
        y = cy[k]
        rb = float(c_bio.loc[s, "spearman_rho"])
        pb = float(c_bio.loc[s, "p"])
        rt = float(c_tgt.loc[s, "spearman_rho"])
        pt = float(c_tgt.loc[s, "p"])
        ax3.barh(y + bh / 2, rb, height=bh, color=GREEN, alpha=0.88)
        ax3.barh(y - bh / 2, rt, height=bh, color=ORANGE, alpha=0.88)
        if pb < 0.05:
            ax3.text(rb + (0.025 if rb >= 0 else -0.025), y + bh / 2, sig_p_stars(pb), va="center",
                     ha="left" if rb >= 0 else "right", fontsize=7.0, fontweight="bold", color="#065F46")
        if pt < 0.05:
            ax3.text(rt + (0.025 if rt >= 0 else -0.025), y - bh / 2, sig_p_stars(pt), va="center",
                     ha="left" if rt >= 0 else "right", fontsize=7.0, fontweight="bold", color="#92400E")
    ax3.set_yticks(cy)
    ax3.set_yticklabels([short_sig_label(s) for s in csigs], fontsize=6.8)
    ax3.set_xlim(-0.55, 0.90)
    ax3.set_xlabel("Spearman rho (+ = greater tumor shrinkage)")
    ax3.set_title("C. Continuous Shrinkage (GSE266919_IO, n=15)", loc="left", pad=10)
    ax3.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)
    leg_c = [
        mpatches.Patch(color=GREEN, label="Biopsy lesion"),
        mpatches.Patch(color=ORANGE, label="Target lesions"),
    ]
    ax3.legend(handles=leg_c, loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.5)

    fig.suptitle(
        "Non-Randomized TNBC Chemotherapy Comparator Audit (25 Chemo+IO vs 18 Chemo-Only, GSE169246 + GSE266919)",
        fontsize=11.2, fontweight="bold", x=0.5, y=0.955, color="#0F172A"
    )
    fig.text(
        0.5, 0.912,
        "Nominal LRT p-values (not Bonferroni-adjusted; 10k arm-perm p=0.021 for B+Plasma, p=0.135 for CXCL13). IO specificity of CXCL13 is unproven; B+Plasma did not generalize pan-cohort (DL AUROC 0.503).",
        ha="center", fontsize=7.3, color=SLATE
    )
    save_fig(fig, "fig4_predictive_vs_prognostic")


# ===== Figure 5: Pseudoreplication & Compartment-Resolved Meta-DE =====

def make_fig5() -> None:
    ps = pd.read_csv(DATA_RES / "pseudoreplication_audit.csv")
    ps = ps[ps["skipped"] == False].sort_values("n_donors", ascending=True).reset_index(drop=True)
    cal_dir = DATA_EXT / "calibrated_revisions"
    md = pd.read_csv(cal_dir / "metade_calibrated_all_genes.csv")
    spot = pd.read_csv(cal_dir / "metade_calibrated_spotlight.csv").set_index("gene")
    with open(cal_dir / "metade_calibrated_summary.json") as f:
        msum = json.load(f)

    fig = plt.figure(figsize=(16.5, 6.9))
    gs = GridSpec(1, 3, width_ratios=[1.12, 1.22, 0.56], wspace=0.25, left=0.105, right=0.98, top=0.84, bottom=0.20)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax3 = fig.add_subplot(gs[0, 2])

    # Panel A: Pseudoreplication inflation across 9 cohorts
    ys = np.arange(len(ps))
    ax1.axvline(5.0, color="#0F172A", linestyle=(0, (3, 2)), linewidth=0.9, label="5% reference line")
    for i, r in ps.iterrows():
        null_c = float(r["null_mean_cell_fdr05_frac"]) * 100.0
        p95_c = float(r["null_p95_cell_fdr05_frac"]) * 100.0
        real_c = float(r["real_cell_fdr05_frac"]) * 100.0
        null_dw = float(r["null_mean_donor_welch_fdr05_frac"]) * 100.0
        null_dm = float(r["null_mean_donor_mw_fdr05_frac"]) * 100.0
        ax1.barh(i, null_c, height=0.52, color=VERM, alpha=0.35, edgecolor=VERM, linewidth=0.6)
        ax1.plot([null_c, p95_c], [i, i], color=VERM, linewidth=1.6, zorder=3)
        ax1.scatter([null_c], [i], color=VERM, s=28, zorder=4, label="Cell Welch null mean (+p95)" if i == 0 else "")
        ax1.scatter([real_c], [i], marker="D", facecolor="white", edgecolor="#7C2D12", s=34, linewidth=1.2, zorder=5, label="Cell Welch real labels" if i == 0 else "")
        ax1.scatter([null_dw], [i + 0.14], color=BLUE, s=22, zorder=6, label="Donor Welch null mean" if i == 0 else "")
        ax1.scatter([null_dm], [i - 0.14], marker="^", color=GREEN, s=22, zorder=6, label="Donor MW null mean" if i == 0 else "")
        ax1.text(max(p95_c, real_c) + 1.5, i, f"{null_c:.1f}%", va="center", ha="left", fontsize=6.4, color="#7C2D12")
    ax1.set_yticks(ys)
    ax1.set_yticklabels([f"{r['cohort'].replace('_IO', '')} (n={int(r['n_donors'])})" for _, r in ps.iterrows()], fontsize=7.3)
    ax1.set_xlim(-2.0, 106.0)
    ax1.set_xlabel("Mean % of 2,000 Genes Called (BH q < 0.05)")
    ax1.set_title("A. Pseudoreplication Null Inflation (25 Perms / Cohort)", loc="left", pad=10)
    ax1.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.165), ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.3)

    # Panel B: Calibrated Welch-df -> z AllCells vs T/NK-Only scatter across 12,921 genes
    x = md["all_z"].to_numpy()
    y = md["tnk_z"].to_numpy()
    ok = np.isfinite(x) & np.isfinite(y)
    r_at = float(np.corrcoef(x[ok], y[ok])[0, 1])
    ok_im = np.isfinite(md["all_z"].to_numpy()) & np.isfinite(md["imm_z"].to_numpy())
    r_ai = float(np.corrcoef(md["all_z"].to_numpy()[ok_im], md["imm_z"].to_numpy()[ok_im])[0, 1])

    ax2.axhline(0, color="#CBD5E1", linewidth=0.7)
    ax2.axvline(0, color="#CBD5E1", linewidth=0.7)
    ax2.plot([-5.5, 5.5], [-5.5, 5.5], color=MID_GRAY, linestyle=(0, (3, 2)), linewidth=0.85, zorder=1)
    ax2.scatter(x, y, s=5, color="#94A3B8", alpha=0.22, edgecolors="none", rasterized=True, zorder=1)

    r_genes = ["CXCL13", "TNFRSF18", "DBH-AS1", "SARDH", "SIRPG", "ZBTB32", "TOX2", "ZBED2", "PDCD1", "GNG4"]
    nr_genes = ["TRIQK", "REPS2", "KLF5", "CUEDC1", "SIAE", "OCRL"]
    label_offsets = {
        "CXCL13": (4.85, 5.35),
        "SARDH": (2.95, 4.85),
        "ZBTB32": (1.40, 4.35),
        "DBH-AS1": (5.20, 4.05),
        "SIRPG": (1.55, 3.70),
        "TOX2": (5.15, 4.65),
        "PDCD1": (1.35, 3.15),
        "ZBED2": (5.05, 3.30),
        "TNFRSF18": (2.20, 2.35),
        "GNG4": (4.95, 2.50),
        "TRIQK": (-5.30, -0.95),
        "REPS2": (-2.40, -2.95),
        "KLF5": (-2.25, -3.70),
        "CUEDC1": (-2.40, -1.65),
        "SIAE": (-5.15, 0.35),
        "OCRL": (-5.20, -2.95),
    }
    for g in r_genes:
        gx, gy = float(spot.loc[g, "all_z"]), float(spot.loc[g, "tnk_z"])
        ax2.scatter([gx], [gy], s=48 if g == "CXCL13" else 28, color=BLUE, edgecolor="white", linewidth=0.6, zorder=4)
        tx, ty = label_offsets[g]
        ax2.annotate(g, (gx, gy), xytext=(tx, ty), textcoords="data", fontsize=5.8,
                     ha="center" if tx > 4.5 else "left", va="center",
                     fontweight="bold" if g in ("CXCL13", "TNFRSF18", "PDCD1") else "normal", color=DARK_BLUE,
                     arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.5, shrinkA=1, shrinkB=3))
    for g in nr_genes:
        gx, gy = float(spot.loc[g, "all_z"]), float(spot.loc[g, "tnk_z"])
        ax2.scatter([gx], [gy], marker="D", s=40 if g == "KLF5" else 28, color=VERM, edgecolor="white", linewidth=0.6, zorder=4)
        tx, ty = label_offsets[g]
        ax2.annotate(g, (gx, gy), xytext=(tx, ty), textcoords="data", fontsize=5.8,
                     ha="left" if tx > -3.5 else "center", va="center",
                     fontweight="bold" if g in ("KLF5", "TRIQK", "REPS2") else "normal", color="#9A3412",
                     arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.5, shrinkA=1, shrinkB=3))

    ax2.text(0.03, 0.96,
             f"Calibrated Welch-df -> z (12,921 genes)\nr (All vs T/NK) = {r_at:.3f} | r (All vs Imm) = {r_ai:.3f}\nFDR<0.05: {msum['all_fdr05_unfilt']} All ({msum['all_fdr05_filt']} filt) | {msum['imm_fdr05_unfilt']} Imm | {msum['tnk_fdr05_unfilt']} T/NK\nSole Imm & T/NK hit: CXCL13",
             transform=ax2.transAxes, ha="left", va="top", fontsize=5.9, color="#0F172A",
             bbox=dict(boxstyle="round,pad=0.3", facecolor=BG_SOFT, edgecolor="#CBD5E1", linewidth=0.7))
    ax2.set_xlim(-5.85, 5.85)
    ax2.set_ylim(-4.5, 5.85)
    ax2.set_xlabel("AllCells Calibrated Meta-DE z (+ = R higher)")
    ax2.set_ylabel("T/NK-Only Calibrated Meta-DE z (+ = R higher)")
    ax2.set_title("B. Calibrated Meta-DE: AllCells vs T/NK-Only", loc="left", pad=10)
    leg_b = [
        plt.Line2D([0], [0], marker="o", color=BLUE, lw=0, markersize=5.2, label="Top R-up spotlight"),
        plt.Line2D([0], [0], marker="D", color=VERM, lw=0, markersize=4.8, label="Top NR-up spotlight"),
    ]
    ax2.legend(handles=leg_b, loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.2)

    # Panel C: Log2 linear CP10k ratio (Non_immune / Immune) in 4 Unsorted cohorts
    gap_genes = ["KLF5", "SIAE", "CUEDC1", "OCRL", "TRIQK", "REPS2", "GNG4", "CXCL13", "ZBED2", "TOX2", "DBH-AS1", "SARDH", "TNFRSF18", "ZBTB32", "PDCD1", "SIRPG"]
    gy_pos = np.arange(len(gap_genes))[::-1]
    l2_ratios = [float(np.log2(max(spot.loc[g, "unsorted4_ni_over_imm_cp10k"], 1e-4))) for g in gap_genes]
    cols_c = [VERM if v > 0 else BLUE for v in l2_ratios]
    ax3.axvline(0.0, color="#0F172A", linewidth=0.8)
    ax3.barh(gy_pos, l2_ratios, height=0.62, color=cols_c, alpha=0.85)
    for k, (g, v) in enumerate(zip(gap_genes, l2_ratios)):
        y = gy_pos[k]
        raw_r = float(spot.loc[g, "unsorted4_ni_over_imm_cp10k"])
        lbl = f"{raw_r:.1f}x" if raw_r >= 1.0 else f"{raw_r:.2f}x"
        ax3.text(v + (0.14 if v >= 0 else -0.14), y, lbl, va="center",
                 ha="left" if v >= 0 else "right", fontsize=5.6, color="#0F172A")
    ax3.set_yticks(gy_pos)
    ax3.set_yticklabels(gap_genes, fontsize=6.5)
    ax3.set_xlim(-6.8, 4.6)
    ax3.set_xlabel("log2(Non-Imm / Imm CP10k)\n(4 Unsorted Cohorts)")
    ax3.set_title("C. Linear CP10k Ratio", loc="left", pad=10)
    ax3.grid(axis="x", color=LIGHT_GRAY, linewidth=0.5)

    fig.suptitle(
        "Cell-Level Pseudoreplication Persists at n=34 Donors; Calibrated Meta-DE Leaves CXCL13 Sole T/NK Hit",
        fontsize=11.2, fontweight="bold", x=0.5, y=0.955, color="#0F172A"
    )
    fig.text(
        0.5, 0.912,
        "Donor-level mean null call fraction is <= 0.18% vs 36.2% to 79.2% for cell Welch. Exact Welch-df -> z Meta-DE yields CXCL13 as the sole FDR<0.05 hit in ImmuneOnly (0.020) and T/NK-Only (0.023); KLF5 is 7.7x higher in Non-immune CP10k.",
        ha="center", fontsize=7.2, color=SLATE
    )
    save_fig(fig, "fig5_pseudoreplication_metade")


def main() -> None:
    print("Generating 5 publication-grade figures (300 DPI PNG + vector PDF)...")
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 figures generated successfully.")


if __name__ == "__main__":
    main()
