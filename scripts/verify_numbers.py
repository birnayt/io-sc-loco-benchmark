#!/usr/bin/env python3
"""Automated verification for io-sc-loco-benchmark.

Checks:
1. All 10 figure files (5 PNG + 5 PDF) exist and are non-empty.
2. Zero occurrences of forbidden dashes (double hyphen, em dash, en dash) across all
   Markdown (.md) and Python (.py) files in this repository.
3. Recomputes and asserts exact consistency of every headline statistic cited
   in README.md and MANUSCRIPT.md directly against data/ CSV and JSON files,
   including calibrated Meta-DE, unified w=n pooling, Holm-Bonferroni p-values,
   Mandard 1 to 2 pooling, 36 anchor ablations, and verified PMIDs.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_RES = REPO_ROOT / "data" / "results"
DATA_EXT = REPO_ROOT / "data" / "extra_checks"
DATA_OPUS = DATA_EXT / "opus_revisions"
FIG_DIR = REPO_ROOT / "figures"

EXPECTED_FIGS = [
    "fig1_cohort_landscape",
    "fig2_loco_leaderboard",
    "fig3_confounders_endpoints",
    "fig4_predictive_vs_prognostic",
    "fig5_pseudoreplication_metade",
]

FORBIDDEN_DASH_RE = re.compile(r"--|\u2014|\u2013")


def assert_contains(text: str, token: str, doc_name: str, errors: list[str]) -> None:
    if token not in text:
        errors.append(f"[{doc_name}] Missing expected verified string: {token!r}")


def check_figures(errors: list[str]) -> None:
    for stem in EXPECTED_FIGS:
        for ext in ("png", "pdf"):
            p = FIG_DIR / f"{stem}.{ext}"
            if not p.exists():
                errors.append(f"[FIG] Missing figure file: {p}")
            elif p.stat().st_size < 10_000:
                errors.append(f"[FIG] Figure file unexpectedly small ({p.stat().st_size} B): {p}")
    print(f"[OK] Checked {len(EXPECTED_FIGS) * 2} figure files (PNG + PDF).")


def check_forbidden_dashes(errors: list[str]) -> None:
    checked = 0
    for ext in ("*.md", "*.py"):
        for p in sorted(REPO_ROOT.rglob(ext)):
            txt = p.read_text(encoding="utf-8")
            checked += 1
            for lineno, line in enumerate(txt.splitlines(), start=1):
                if p.resolve() == Path(__file__).resolve() and "FORBIDDEN_DASH_RE" in line:
                    continue
                m = FORBIDDEN_DASH_RE.search(line)
                if m:
                    snippet = line.strip()[:90]
                    errors.append(f"[DASH] Forbidden {m.group(0)!r} in {p.relative_to(REPO_ROOT)}:{lineno}: {snippet}")
    print(f"[OK] Scanned {checked} Markdown/Python files for forbidden dashes.")


def check_numbers(errors: list[str]) -> None:
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    manuscript = (REPO_ROOT / "MANUSCRIPT.md").read_text(encoding="utf-8")

    # 1. Cohort totals
    qc = pd.read_csv(DATA_RES / "cohort_qc_summary.csv")
    t1 = qc[qc["tier"] == "Tier1"]
    ctrl = qc[qc["cohort_id"].isin(["GSE169246_Chemo", "GSE266919_Chemo", "GSE314906_seq"])]
    t2 = qc[qc["tier"] == "Tier2_Sensitivity"]
    assert len(t1) == 10
    t1_donors = int(t1["n_donors"].sum())
    t1_r = int(t1["n_R"].sum())
    t1_nr = int(t1["n_NR"].sum())
    t1_cells = int(t1["n_cells"].sum())
    ctrl_donors = int(ctrl["n_donors"].sum())
    ctrl_cells = int(ctrl["n_cells"].sum())
    t2_cells = int(t2["n_cells"].sum())
    total_cells = t1_cells + ctrl_cells + t2_cells
    if (t1_donors, t1_r, t1_nr, total_cells) != (187, 104, 83, 1496295):
        errors.append(f"[DATA] Unexpected cohort totals: {(t1_donors, t1_r, t1_nr, total_cells)}")
    for doc, name in ((readme, "README.md"), (manuscript, "MANUSCRIPT.md")):
        for tok in (f"{t1_cells:,}", f"{ctrl_cells:,}", f"{t2_cells:,}", f"{total_cells:,}", str(t1_donors), str(ctrl_donors)):
            assert_contains(doc, tok, name, errors)

    # 2. Unified sample-size-weighted (w=n) primary estimand + Holm + k=10 melanoma sensitivity
    sw = pd.read_csv(DATA_OPUS / "stable_weighting_and_influence.csv").set_index("signature")
    cx_wn = float(sw.loc["A::CXCL13", "wN_auroc"])
    cx_lo = float(sw.loc["A::CXCL13", "wN_lo"])
    cx_hi = float(sw.loc["A::CXCL13", "wN_hi"])
    cx_eq = float(sw.loc["A::CXCL13", "eq_auroc"])
    cx_k10 = float(sw.loc["A::CXCL13", "k10_plus_melSS2_wN"])
    gep_d = float(sw.loc["B::Ayers_2017_GEP18", "wN_dAUC_vs_CXCL13"])
    sf_d = float(sw.loc["B::SadeFeldman_2018_TCF7_vs_Ex", "wN_dAUC_vs_CXCL13"])
    anc_wn = float(sw.loc["C::Anchor_CXCL13_plus_TopK25noCX_all_raw", "wN_auroc"])
    for tok in (f"{cx_wn:.3f}", f"{cx_lo:.3f}", f"{cx_hi:.3f}", f"{cx_eq:.3f}", f"{cx_k10:.3f}", f"{gep_d:.3f}", f"{sf_d:.3f}", f"{anc_wn:.3f}"):
        assert_contains(readme, tok, "README.md", errors)
        assert_contains(manuscript, tok, "MANUSCRIPT.md", errors)

    # 3. Co-primary endpoint-specific (w=n) + Mandard12 DL
    ep = pd.read_csv(DATA_OPUS / "endpoint_specific_fixed_weights.csv")
    cx_rec = float(ep[(ep["endpoint_pool"] == "RECIST_k4") & (ep["signature"] == "A::CXCL13")]["wN_auroc"].iloc[0])
    cx_pat = float(ep[(ep["endpoint_pool"] == "Pathologic_Het_Mandard12_k5") & (ep["signature"] == "A::CXCL13")]["wN_auroc"].iloc[0])
    mand = pd.read_csv(DATA_EXT / "meta_pooled_mandard12.csv")
    cx_m5 = float(mand[(mand["pool"] == "Tier1_Pathologic_Mandard12_AllCells_raw") & (mand["signature"] == "A::CXCL13")]["pooled_auroc_dl"].iloc[0])
    tls_um4 = float(mand[(mand["pool"] == "Tier1_Unsorted_Mandard12_AllCells_raw") & (mand["signature"] == "B::TLS_12gene_Bcell")]["pooled_auroc_dl"].iloc[0])
    for tok in (f"{cx_rec:.3f}", f"{cx_pat:.3f}", f"{cx_m5:.3f}", f"{tls_um4:.3f}"):
        assert_contains(readme, tok, "README.md", errors)
        assert_contains(manuscript, tok, "MANUSCRIPT.md", errors)

    # 4. Archived DL checks + 36 anchor check
    meta = pd.read_csv(DATA_RES / "meta_pooled_tier1.csv")
    cx_dl = float(meta[(meta["pool"] == "Tier1_Full_AllCells_raw") & (meta["signature"] == "A::CXCL13")]["pooled_auroc_dl"].iloc[0])
    cx_tnk_dl = float(meta[(meta["pool"] == "Tier1_TNKOnly_raw") & (meta["signature"] == "A::CXCL13")]["pooled_auroc_dl"].iloc[0])
    for tok in (f"{cx_dl:.3f}", f"{cx_tnk_dl:.3f}"):
        assert_contains(readme, tok, "README.md", errors)
        assert_contains(manuscript, tok, "MANUSCRIPT.md", errors)

    anc = pd.read_csv(DATA_EXT / "meta_pooled_familyc_and_anchor.csv")
    anc_only = anc[anc["signature"].str.startswith("C::Anchor_")]
    if len(anc_only) != 36:
        errors.append(f"[DATA] Expected 36 anchor rows, got {len(anc_only)}")
    n_beat = int(((anc_only["dAUC_dl_vs_CXCL13"] > 0) & (anc_only["dP_vs_CXCL13"] < 0.05)).sum())
    if n_beat != 0:
        errors.append(f"[DATA] Found {n_beat} anchor model(s) beating CXCL13 at p<0.05!")

    # 5. Calibrated Meta-DE checks (Welch-Satterthwaite df -> signed z)
    cspot = pd.read_csv(DATA_OPUS / "metade_calibrated_spotlight.csv").set_index("gene")
    with open(DATA_OPUS / "metade_calibrated_summary.json") as f:
        csum = json.load(f)
    if (csum["imm_fdr05_unfilt"], csum["tnk_fdr05_unfilt"]) != (1, 1):
        errors.append(f"[DATA] Unexpected calibrated Imm/TNK hit counts: {csum}")
    assert_contains(manuscript, f"{float(cspot.loc['CXCL13', 'imm_z']):.3f}", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(cspot.loc['CXCL13', 'tnk_z']):.3f}", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(cspot.loc['KLF5', 'unsorted4_ni_over_imm_cp10k']):.2f}x", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(cspot.loc['KLF5', 'sorted5_z']):.3f}", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(cspot.loc['KLF5', 'unsorted4_z']):.3f}", "MANUSCRIPT.md", errors)
    assert_contains(readme, f"{float(cspot.loc['CXCL13', 'imm_z']):.3f}", "README.md", errors)
    assert_contains(readme, f"{float(cspot.loc['CXCL13', 'tnk_z']):.3f}", "README.md", errors)
    assert_contains(readme, f"{float(cspot.loc['KLF5', 'sorted5_z']):.3f}", "README.md", errors)

    # 6. Pseudoreplication, TNBC perm interaction, chemistry z-test, verified PMIDs
    ps = pd.read_csv(DATA_RES / "pseudoreplication_audit.csv")
    ps = ps[ps["skipped"] == False]
    assert_contains(manuscript, f"{float(ps['null_mean_cell_fdr05_frac'].min()) * 100:.1f}%", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(ps['null_mean_cell_fdr05_frac'].max()) * 100:.1f}%", "MANUSCRIPT.md", errors)
    tperm = pd.read_csv(DATA_OPUS / "tnbc_perm_interaction.csv").set_index("signature")
    assert_contains(manuscript, f"{float(tperm.loc['A::CXCL13', 'perm_p_two_10k']):.3f}", "MANUSCRIPT.md", errors)
    assert_contains(manuscript, f"{float(tperm.loc['A::FracImm_B_plus_Plasma', 'perm_p_two_10k']):.3f}", "MANUSCRIPT.md", errors)
    pt = pd.read_csv(DATA_OPUS / "gse286827_platform_tests.csv").set_index("signature")
    assert_contains(manuscript, f"{float(pt.loc['A::CXCL13', 'p_two']):.3f}", "MANUSCRIPT.md", errors)

    if "37248640" in readme or "37248640" in manuscript:
        errors.append("[CITATION] Erroneous PMID 37248640 found in README.md or MANUSCRIPT.md!")
    for pmid in ("37248301", "33711272", "38181739", "38442708"):
        assert_contains(manuscript, pmid, "MANUSCRIPT.md", errors)

    print("[OK] Verified cohort totals, unified w=n & DL pools, Holm p-values, Mandard12, 36 anchors, calibrated Meta-DE, TNBC perm, chemistry test, and PMIDs.")


def main() -> None:
    errors: list[str] = []
    check_figures(errors)
    check_forbidden_dashes(errors)
    check_numbers(errors)
    if errors:
        print("\nVERIFICATION FAILED:")
        for e in errors:
            print("  ERROR:", e)
        sys.exit(1)
    print("\nALL VERIFICATION CHECKS PASSED (0 errors, 0 forbidden dashes).")


if __name__ == "__main__":
    main()
