#!/usr/bin/env python3
"""Phase A extra local checks for the io-sc-loco-benchmark package.

Runs 100% locally on the saved compact donor bundles in
../study-4a-v2-loco/processed/ (read-only) with zero cloud compute.

Checks implemented:
1. Pan-cancer donor-level Meta-DE (k=9 DL-eligible cohorts) inside AllCells,
   ImmuneOnly, and T/NK-Only compartments, plus Non-immune vs Immune expression
   enrichment in unsorted whole-TME cohorts and Sorted vs Unsorted stratification
   to separate epithelial/tumor-purity artifacts from immune-intrinsic signals.
2. Pure pathologic Tier1_Pathologic_Mandard12 pooling (k=5) replacing
   GSE314906_IO (clinical/RECIST group) with GSE314906_Mandard12 (20 vs 11),
   plus Full_Mandard12 (k=9) and Unsorted_Mandard12 (k=4) sensitivities in both
   AllCells and T/NK-Only.
3. Family C completeness (pure-inductive raw LOCO models inside ImmuneOnly and
   T/NK-Only) plus strict zero-leakage CXCL13 anchor ablations testing whether
   stacking L2 HVG features, L2 CLR composition, TopK donor-DE genes, or
   IFNG/CD274 on top of CXCL13 improves or degrades out-of-cohort AUROC.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
import warnings
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, special, stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

REPO_ROOT = Path(__file__).resolve().parents[1]
PROC = Path(os.environ.get("LOCO_PROCESSED_DIR", str(REPO_ROOT.parent / "study-4a-v2-loco" / "processed")))
SIG_PATH = REPO_ROOT / "data" / "signatures.json"
OUT = REPO_ROOT / "data" / "extra_checks"
OUT.mkdir(parents=True, exist_ok=True)

with open(SIG_PATH) as f:
    SIGS = json.load(f)

TIER1_IDS = [
    "GSE169246_IO",
    "GSE266919_IO",
    "GSE123813_BCC",
    "GSE232240",
    "GSE314906_IO",
    "GSE235863",
    "GSE205506",
    "GSE236581",
    "GSE286827",
    "GSE246613",
]

DL9_IDS = [cid for cid in TIER1_IDS if cid != "GSE205506"]
SORTED5_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE232240", "GSE235863"]
UNSORTED4_IDS = ["GSE314906_IO", "GSE236581", "GSE286827", "GSE246613"]
RECIST4_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE235863"]
PATH5_MANDARD_IDS = ["GSE232240", "GSE236581", "GSE286827", "GSE246613", "GSE314906_Mandard12"]
UNSORTED4_MANDARD_IDS = ["GSE236581", "GSE286827", "GSE246613", "GSE314906_Mandard12"]
FULL9_MANDARD_IDS = [cid for cid in DL9_IDS if cid != "GSE314906_IO"] + ["GSE314906_Mandard12"]

SPOTLIGHT_NR = ["TRIQK", "REPS2", "KLF5", "CUEDC1", "SIAE", "OCRL"]
SPOTLIGHT_R = ["CXCL13", "DBH-AS1", "GNG4", "TOX2", "SARDH", "ZBED2", "PDCD1", "TNFRSF18", "SIRPG", "ZBTB32"]
SPOTLIGHT_REF = ["IFNG", "CD274", "CD8A", "GZMB", "MS4A1", "MZB1", "SPP1", "TCF7", "LAG3", "HAVCR2"]
SPOTLIGHT_GENES = SPOTLIGHT_NR + SPOTLIGHT_R + SPOTLIGHT_REF


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Exact Benjamini-Hochberg adjusted p-values (zero statsmodels dependency)."""
    p = np.asarray(pvals, dtype=np.float64)
    n = len(p)
    out = np.full(n, np.nan, dtype=np.float64)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m, dtype=np.float64)
    res[order] = adj
    out[ok] = res
    return out


def fast_auroc(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, dtype=int)
    s = np.asarray(s, dtype=np.float64)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    ranks = stats.rankdata(s, method="average")
    u = float(ranks[y == 1].sum()) - n1 * (n1 + 1) / 2.0
    return u / (n1 * n0)


def hanley_mcneil_var(auc: float, n1: int, n0: int) -> float:
    if not np.isfinite(auc) or n1 < 1 or n0 < 1:
        return np.nan
    a = min(max(auc, 0.5 / (n1 * n0 + 1)), 1.0 - 0.5 / (n1 * n0 + 1))
    q1 = a / (2.0 - a)
    q2 = (2.0 * a * a) / (1.0 + a)
    var = (a * (1.0 - a) + (n1 - 1) * (q1 - a * a) + (n0 - 1) * (q2 - a * a)) / (n1 * n0)
    return float(max(var, 1e-6))


def auroc_perm_p(y: np.ndarray, s: np.ndarray, n_perm: int = 10000, seed: int = 42) -> Tuple[float, float]:
    y = np.asarray(y, dtype=int)
    s = np.asarray(s, dtype=np.float64)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    n = len(y)
    n1 = int(y.sum())
    n0 = n - n1
    if n1 == 0 or n0 == 0:
        return np.nan, np.nan
    ranks = stats.rankdata(s, method="average")
    obs_sum = float(ranks[y == 1].sum())
    null_mean = n1 * (n + 1) / 2.0
    obs_dev = abs(obs_sum - null_mean)
    n_comb = math.comb(n, n1)
    if n_comb <= 5000:
        idx_mat = np.fromiter(
            itertools.chain.from_iterable(itertools.combinations(range(n), n1)),
            dtype=np.int32,
        ).reshape(n_comb, n1)
        sums = ranks[idx_mat].sum(axis=1)
        ge_one = int(np.sum(sums >= obs_sum - 1e-12))
        ge_two = int(np.sum(np.abs(sums - null_mean) >= obs_dev - 1e-12))
        return ge_one / n_comb, ge_two / n_comb
    rng = np.random.default_rng(seed)
    keys = rng.random((n_perm, n))
    idx_pos = np.argpartition(keys, n1, axis=1)[:, :n1]
    sums = ranks[idx_pos].sum(axis=1)
    ge_one = int(np.sum(sums >= obs_sum - 1e-12))
    ge_two = int(np.sum(np.abs(sums - null_mean) >= obs_dev - 1e-12))
    return (ge_one + 1) / (n_perm + 1), (ge_two + 1) / (n_perm + 1)


def paired_bootstrap_delta(
    y: np.ndarray,
    s_model: np.ndarray,
    s_ref: np.ndarray,
    n_boot: int = 2000,
    seed: int = 101,
) -> Dict[str, float]:
    y = np.asarray(y, dtype=int)
    s1 = np.asarray(s_model, dtype=np.float64)
    s0 = np.asarray(s_ref, dtype=np.float64)
    pos = np.where((y == 1) & np.isfinite(s1) & np.isfinite(s0))[0]
    neg = np.where((y == 0) & np.isfinite(s1) & np.isfinite(s0))[0]
    if len(pos) < 2 or len(neg) < 2:
        return {"delta": float(fast_auroc(y, s1) - fast_auroc(y, s0)), "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan}
    rng = np.random.default_rng(seed)
    ip = rng.integers(0, len(pos), size=(n_boot, len(pos)))
    in_ = rng.integers(0, len(neg), size=(n_boot, len(neg)))
    p1, n1_v = s1[pos], s1[neg]
    p0, n0_v = s0[pos], s0[neg]
    W1 = (p1[:, None] > n1_v[None, :]).astype(np.float64) + 0.5 * (p1[:, None] == n1_v[None, :])
    W0 = (p0[:, None] > n0_v[None, :]).astype(np.float64) + 0.5 * (p0[:, None] == n0_v[None, :])
    cp = np.apply_along_axis(np.bincount, 1, ip, minlength=len(pos)).astype(np.float64)
    cn = np.apply_along_axis(np.bincount, 1, in_, minlength=len(neg)).astype(np.float64)
    denom = float(len(pos) * len(neg))
    a1_b = np.einsum("bi,ij,bj->b", cp, W1, cn) / denom
    a0_b = np.einsum("bi,ij,bj->b", cp, W0, cn) / denom
    deltas = a1_b - a0_b
    return {
        "delta": float(W1.mean() - W0.mean()),
        "se": float(np.std(deltas, ddof=1)),
        "ci_lo": float(np.percentile(deltas, 2.5)),
        "ci_hi": float(np.percentile(deltas, 97.5)),
    }


def dersimonian_laird(effects: np.ndarray, vars_: np.ndarray) -> Dict[str, float]:
    eff = np.asarray(effects, dtype=np.float64)
    v = np.asarray(vars_, dtype=np.float64)
    ok = np.isfinite(eff) & np.isfinite(v) & (v > 0)
    eff, v = eff[ok], v[ok]
    k = len(eff)
    if k == 0:
        return {"k": 0, "pooled": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "tau2": np.nan, "I2": np.nan, "Q": np.nan, "Q_p": np.nan}
    if k == 1:
        se = float(np.sqrt(v[0]))
        return {"k": 1, "pooled": float(eff[0]), "se": se, "ci_lo": float(eff[0] - 1.96 * se), "ci_hi": float(eff[0] + 1.96 * se), "tau2": 0.0, "I2": 0.0, "Q": 0.0, "Q_p": np.nan}
    w = 1.0 / v
    mu_fe = float(np.sum(w * eff) / np.sum(w))
    Q = float(np.sum(w * (eff - mu_fe) ** 2))
    df = k - 1
    Q_p = float(stats.chi2.sf(Q, df))
    c = float(np.sum(w) - np.sum(w * w) / np.sum(w))
    tau2 = float(max(0.0, (Q - df) / max(c, 1e-12)))
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * eff) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    I2 = float(max(0.0, (Q - df) / max(Q, 1e-12)) * 100.0) if Q > 0 else 0.0
    return {"k": int(k), "pooled": mu_re, "se": se_re, "ci_lo": mu_re - 1.96 * se_re, "ci_hi": mu_re + 1.96 * se_re, "tau2": tau2, "I2": I2, "Q": Q, "Q_p": Q_p}


def norm_pb_log_cp10k(pb: np.ndarray, is_tpm: bool = False) -> np.ndarray:
    arr = np.asarray(pb, dtype=np.float64)
    if is_tpm:
        if np.nanmax(arr) > 30:
            return np.log1p(np.maximum(arr, 0.0))
        return arr
    row_sums = arr.sum(axis=1, keepdims=True)
    cp10k = arr / np.maximum(row_sums, 1e-12) * 1e4
    return np.log1p(np.maximum(cp10k, 0.0))


def zscore_cols(mat: np.ndarray) -> np.ndarray:
    mu = np.nanmean(mat, axis=0, keepdims=True)
    sd = np.nanstd(mat, axis=0, ddof=0, keepdims=True)
    out = np.zeros_like(mat, dtype=np.float64)
    mask = sd > 1e-8
    np.divide(mat - mu, np.where(mask, sd, 1.0), out=out, where=mask)
    return out


def load_cohort(cid: str) -> dict:
    npz = np.load(PROC / f"{cid}_pseudobulk.npz", allow_pickle=True)
    meta = pd.read_csv(PROC / f"{cid}_donors.csv")
    with open(PROC / f"{cid}_qc.json") as f:
        qc = json.load(f)
    is_tpm = bool(npz["is_tpm"][0])
    donors = list(npz["donors"])
    genes = list(npz["genes"])
    meta = meta.set_index("patient").loc[donors].reset_index()
    pb_all = npz["pb_all"].astype(np.float64)
    pb_imm = npz["pb_imm"].astype(np.float64)
    pb_tnk = npz["pb_tnk"].astype(np.float64)
    pb_nonimm = np.maximum(pb_all - pb_imm, 0.0)
    return {
        "id": cid,
        "donors": donors,
        "genes": genes,
        "g2i": {g: i for i, g in enumerate(genes)},
        "pb_all": pb_all,
        "pb_imm": pb_imm,
        "pb_tnk": pb_tnk,
        "pb_nonimm": pb_nonimm,
        "log_all": norm_pb_log_cp10k(pb_all, is_tpm=is_tpm),
        "log_imm": norm_pb_log_cp10k(pb_imm, is_tpm=is_tpm),
        "log_tnk": norm_pb_log_cp10k(pb_tnk, is_tpm=is_tpm),
        "log_nonimm": norm_pb_log_cp10k(pb_nonimm, is_tpm=is_tpm),
        "meta": meta,
        "qc": qc,
        "is_tpm": is_tpm,
    }


def score_fixed_signatures(cohort: dict, compartment: str = "all", use_z: bool = False) -> Dict[str, np.ndarray]:
    mat = cohort[f"log_{compartment}"]
    if use_z:
        mat = zscore_cols(mat)
    g2i = cohort["g2i"]
    meta = cohort["meta"]
    scores = {}

    def gene_mean(glist: List[str]) -> np.ndarray:
        idxs = [g2i[g] for g in glist if g in g2i]
        if not idxs:
            return np.full(mat.shape[0], np.nan)
        return mat[:, idxs].mean(axis=1)

    for name, spec in SIGS["family_a_single_genes"].items():
        scores[f"A::{name}"] = spec["direction"] * gene_mean(spec["genes"])

    for col, label in [
        ("frac_imm_T_NK", "A::FracImm_T_NK"),
        ("frac_imm_CD8_T", "A::FracImm_CD8_T"),
        ("frac_imm_CD4_T", "A::FracImm_CD4_T"),
        ("frac_imm_Treg", "A::FracImm_Treg_inv"),
        ("frac_imm_B_cell", "A::FracImm_B_cell"),
        ("frac_imm_Plasma", "A::FracImm_Plasma"),
        ("frac_imm_Myeloid", "A::FracImm_Myeloid_inv"),
        ("frac_all_T_NK", "A::FracAll_T_NK"),
        ("frac_all_B_cell", "A::FracAll_B_cell"),
        ("frac_all_Plasma", "A::FracAll_Plasma"),
        ("frac_all_Myeloid", "A::FracAll_Myeloid_inv"),
    ]:
        if col in meta.columns:
            vals = meta[col].to_numpy(dtype=np.float64)
            if label.endswith("_inv"):
                vals = -vals
            scores[label] = vals
    if "frac_imm_B_cell" in meta.columns and "frac_imm_Plasma" in meta.columns:
        scores["A::FracImm_B_plus_Plasma"] = (meta["frac_imm_B_cell"] + meta["frac_imm_Plasma"]).to_numpy(dtype=np.float64)
    if "frac_imm_T_NK" in meta.columns and "frac_imm_Myeloid" in meta.columns:
        t = meta["frac_imm_T_NK"].to_numpy(dtype=np.float64)
        m = meta["frac_imm_Myeloid"].to_numpy(dtype=np.float64)
        scores["A::Ratio_T_to_Myeloid"] = np.log((t + 0.01) / (m + 0.01))

    for name, spec in SIGS["family_b_published_signatures"].items():
        if "genes_pos" in spec:
            s = gene_mean(spec["genes_pos"]) - gene_mean(spec["genes_neg"])
        else:
            s = gene_mean(spec["genes"])
        scores[f"B::{name}"] = spec["direction"] * s
    return scores


def clr_matrix(meta: pd.DataFrame) -> np.ndarray:
    cols = ["count_CD8_T", "count_CD4_T", "count_Treg", "count_NK", "count_B_cell", "count_Plasma", "count_Myeloid"]
    avail = [c for c in cols if c in meta.columns]
    arr = meta[avail].to_numpy(dtype=np.float64) + 0.5
    log_arr = np.log(arr)
    return log_arr - log_arr.mean(axis=1, keepdims=True)


# ===== Check 1: Compartment-Stratified Pan-Cancer Donor Meta-DE =====

def compute_meta_de(cohorts: List[dict], shared: List[str], compartment: str) -> Dict[str, np.ndarray]:
    t_mat = []
    wts = []
    det_fracs = []
    mean_exprs = []
    for c in cohorts:
        idxs = [c["g2i"][g] for g in shared]
        raw_log = c[f"log_{compartment}"][:, idxs]
        det_fracs.append((raw_log > 0.05).mean(axis=0))
        mean_exprs.append(raw_log.mean(axis=0))
        m = zscore_cols(raw_log)
        y = c["meta"]["y_bin"].to_numpy(dtype=int)
        pos, neg = y == 1, y == 0
        x1, x0 = m[pos], m[neg]
        diff = x1.mean(axis=0) - x0.mean(axis=0)
        se = np.sqrt(x1.var(axis=0, ddof=1) / pos.sum() + x0.var(axis=0, ddof=1) / neg.sum() + 1e-6)
        t_mat.append(np.clip(diff / se, -10.0, 10.0))
        wts.append(math.sqrt(pos.sum() + neg.sum()))
    Z = np.vstack(t_mat)
    w = np.array(wts, dtype=np.float64)
    meta_z = (Z * w[:, None]).sum(axis=0) / math.sqrt(float((w ** 2).sum()))
    meta_p = 2.0 * stats.norm.sf(np.abs(meta_z))
    meta_fdr = bh_fdr(meta_p)
    n_pos = (Z > 0).sum(axis=0)
    return {
        "Z": Z,
        "meta_z": meta_z,
        "meta_p": meta_p,
        "meta_fdr": meta_fdr,
        "n_pos": n_pos,
        "mean_det_frac": np.vstack(det_fracs).mean(axis=0),
        "mean_log_expr": np.vstack(mean_exprs).mean(axis=0),
        "n_cohorts_det25": ((np.vstack(det_fracs) >= 0.25).sum(axis=0)),
    }


def run_check1_metade_compartments(cohort_map: Dict[str, dict]) -> None:
    print("\n=== Check 1: Pan-Cancer Donor Meta-DE in AllCells vs ImmuneOnly vs T/NK-Only ===")
    cohs9 = [cohort_map[cid] for cid in DL9_IDS]
    cohs_sorted = [cohort_map[cid] for cid in SORTED5_IDS]
    cohs_unsorted = [cohort_map[cid] for cid in UNSORTED4_IDS]
    shared = sorted(set.intersection(*[set(c["genes"]) for c in cohs9]))
    print(f"  Shared genes across k=9 DL cohorts: {len(shared)}")

    res_all = compute_meta_de(cohs9, shared, "all")
    res_imm = compute_meta_de(cohs9, shared, "imm")
    res_tnk = compute_meta_de(cohs9, shared, "tnk")

    # Sorted (CD45+/CD3+) vs Unsorted (whole TME) Meta-DE in AllCells and ImmuneOnly
    res_sorted_all = compute_meta_de(cohs_sorted, shared, "all")
    res_unsorted_all = compute_meta_de(cohs_unsorted, shared, "all")
    res_unsorted_nonimm_expr = []
    res_unsorted_imm_expr = []
    res_unsorted_tnk_expr = []
    res_unsorted_nonimm_z = compute_meta_de(cohs_unsorted, shared, "nonimm")
    for c in cohs_unsorted:
        idxs = [c["g2i"][g] for g in shared]
        res_unsorted_nonimm_expr.append(c["log_nonimm"][:, idxs].mean(axis=0))
        res_unsorted_imm_expr.append(c["log_imm"][:, idxs].mean(axis=0))
        res_unsorted_tnk_expr.append(c["log_tnk"][:, idxs].mean(axis=0))
    uns_nonimm_mean = np.vstack(res_unsorted_nonimm_expr).mean(axis=0)
    uns_imm_mean = np.vstack(res_unsorted_imm_expr).mean(axis=0)
    uns_tnk_mean = np.vstack(res_unsorted_tnk_expr).mean(axis=0)

    # Immune vs Non-immune enrichment ratio (difference on log1p(CP10k) scale; positive = immune-enriched, negative = non-immune/epithelial-enriched)
    uns_nonimm_minus_imm = uns_nonimm_mean - uns_imm_mean

    # Also test Non-immune cell fraction correlation with response in unsorted cohorts
    nonimm_frac_rows = []
    for c in cohs_unsorted:
        m = c["meta"]
        y = m["y_bin"].to_numpy(dtype=int)
        f_ni = m["frac_all_Non_immune"].to_numpy(dtype=np.float64)
        auc_ni = fast_auroc(y, -f_ni)  # inverted: higher Non_immune -> NR
        rho, p_mw = stats.spearmanr(f_ni, y)
        nonimm_frac_rows.append({
            "cohort": c["id"],
            "n_donors": len(y),
            "mean_frac_nonimm_R": float(f_ni[y == 1].mean()),
            "mean_frac_nonimm_NR": float(f_ni[y == 0].mean()),
            "auroc_inv_nonimm_for_R": float(auc_ni),
            "spearman_nonimm_vs_R": float(rho),
            "p": float(p_mw),
        })
    pd.DataFrame(nonimm_frac_rows).to_csv(OUT / "unsorted_nonimmune_fraction_vs_response.csv", index=False)

    full_df = pd.DataFrame({
        "gene": shared,
        "all_meta_z": res_all["meta_z"],
        "all_meta_p": res_all["meta_p"],
        "all_meta_fdr": res_all["meta_fdr"],
        "all_n_R_hi": res_all["n_pos"],
        "all_mean_log": res_all["mean_log_expr"],
        "all_det_frac": res_all["mean_det_frac"],
        "imm_meta_z": res_imm["meta_z"],
        "imm_meta_p": res_imm["meta_p"],
        "imm_meta_fdr": res_imm["meta_fdr"],
        "imm_n_R_hi": res_imm["n_pos"],
        "imm_mean_log": res_imm["mean_log_expr"],
        "imm_det_frac": res_imm["mean_det_frac"],
        "imm_n_coh_det25": res_imm["n_cohorts_det25"],
        "tnk_meta_z": res_tnk["meta_z"],
        "tnk_meta_p": res_tnk["meta_p"],
        "tnk_meta_fdr": res_tnk["meta_fdr"],
        "tnk_n_R_hi": res_tnk["n_pos"],
        "tnk_mean_log": res_tnk["mean_log_expr"],
        "tnk_det_frac": res_tnk["mean_det_frac"],
        "tnk_n_coh_det25": res_tnk["n_cohorts_det25"],
        "sorted5_all_z": res_sorted_all["meta_z"],
        "unsorted4_all_z": res_unsorted_all["meta_z"],
        "unsorted4_nonimm_z": res_unsorted_nonimm_z["meta_z"],
        "unsorted4_nonimm_mean_log": uns_nonimm_mean,
        "unsorted4_imm_mean_log": uns_imm_mean,
        "unsorted4_tnk_mean_log": uns_tnk_mean,
        "unsorted4_nonimm_minus_imm_log": uns_nonimm_minus_imm,
    })

    # Verify exact match with original pancancer_donor_meta_de_top200.csv
    orig_path = REPO_ROOT / "data" / "results" / "pancancer_donor_meta_de_top200.csv"
    if orig_path.exists():
        orig = pd.read_csv(orig_path).set_index("gene")
        cx_orig = float(orig.loc["CXCL13", "meta_z"])
        cx_new = float(full_df.set_index("gene").loc["CXCL13", "all_meta_z"])
        tr_orig = float(orig.loc["TRIQK", "meta_z"])
        tr_new = float(full_df.set_index("gene").loc["TRIQK", "all_meta_z"])
        assert abs(cx_orig - cx_new) < 1e-6, f"CXCL13 meta_z mismatch: {cx_orig} vs {cx_new}"
        assert abs(tr_orig - tr_new) < 1e-6, f"TRIQK meta_z mismatch: {tr_orig} vs {tr_new}"
        print(f"  Verified exact reproduction vs archived Meta-DE: CXCL13 z={cx_new:.4f}, TRIQK z={tr_new:.4f}")

    # Save compact CSV (rounded floats for repo cleanliness)
    save_cols = [c for c in full_df.columns]
    compact = full_df[save_cols].sort_values("all_meta_p").copy()
    for col in compact.columns:
        if compact[col].dtype == np.float64 and not col.endswith("_p") and not col.endswith("_fdr"):
            compact[col] = compact[col].round(5)
    compact.to_csv(OUT / "metade_compartments_all_genes.csv", index=False)

    # Spotlight genes + top 10 ImmuneOnly / T/NK-Only hits
    spot_df = full_df[full_df["gene"].isin(SPOTLIGHT_GENES)].copy()
    spot_df["group"] = spot_df["gene"].apply(
        lambda g: "Top_NR_AllCells" if g in SPOTLIGHT_NR else ("Top_R_AllCells" if g in SPOTLIGHT_R else "Canonical_Ref")
    )
    spot_df["order_key"] = spot_df["gene"].apply(lambda g: SPOTLIGHT_GENES.index(g))
    spot_df = spot_df.sort_values("order_key").drop(columns=["order_key"])
    spot_df.to_csv(OUT / "metade_spotlight_genes.csv", index=False)

    # Correlations and hit counts
    ok_imm = np.isfinite(full_df["all_meta_z"]) & np.isfinite(full_df["imm_meta_z"])
    ok_tnk = np.isfinite(full_df["all_meta_z"]) & np.isfinite(full_df["tnk_meta_z"])
    r_all_imm = float(stats.pearsonr(full_df.loc[ok_imm, "all_meta_z"], full_df.loc[ok_imm, "imm_meta_z"]).statistic)
    r_all_tnk = float(stats.pearsonr(full_df.loc[ok_tnk, "all_meta_z"], full_df.loc[ok_tnk, "tnk_meta_z"]).statistic)
    summary = {
        "k_cohorts": len(cohs9),
        "n_shared_genes": len(shared),
        "fdr05_all": int((full_df["all_meta_fdr"] < 0.05).sum()),
        "fdr10_all": int((full_df["all_meta_fdr"] < 0.10).sum()),
        "fdr05_imm": int((full_df["imm_meta_fdr"] < 0.05).sum()),
        "fdr10_imm": int((full_df["imm_meta_fdr"] < 0.10).sum()),
        "fdr05_tnk": int((full_df["tnk_meta_fdr"] < 0.05).sum()),
        "fdr10_tnk": int((full_df["tnk_meta_fdr"] < 0.10).sum()),
        "pearson_z_all_vs_imm": round(r_all_imm, 4),
        "pearson_z_all_vs_tnk": round(r_all_tnk, 4),
        "top10_imm_R": full_df.sort_values("imm_meta_z", ascending=False)["gene"].head(10).tolist(),
        "top10_imm_NR": full_df.sort_values("imm_meta_z", ascending=True)["gene"].head(10).tolist(),
        "top10_tnk_R": full_df.sort_values("tnk_meta_z", ascending=False)["gene"].head(10).tolist(),
        "top10_tnk_NR": full_df.sort_values("tnk_meta_z", ascending=True)["gene"].head(10).tolist(),
    }
    with open(OUT / "metade_compartment_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("  Summary:", json.dumps(summary, indent=2))
    print("\n  Spotlight NR/R Genes (AllCells vs ImmuneOnly vs T/NK-Only, plus NonImm-Imm expression gap in Unsorted4):")
    disp_cols = [
        "gene", "group", "all_meta_z", "imm_meta_z", "imm_meta_fdr", "imm_n_R_hi",
        "tnk_meta_z", "tnk_meta_fdr", "tnk_n_R_hi", "sorted5_all_z", "unsorted4_all_z",
        "unsorted4_nonimm_mean_log", "unsorted4_imm_mean_log", "unsorted4_nonimm_minus_imm_log",
    ]
    print(spot_df[disp_cols].to_string(index=False))

    print("\n  Unsorted Non-immune fraction vs Response:")
    print(pd.DataFrame(nonimm_frac_rows).to_string(index=False))


# ===== Shared Eval & Pooling =====

def eval_cohort_table(
    cohorts: List[dict],
    extra_preds: Dict[str, Dict[str, np.ndarray]] | None = None,
    compartment: str = "all",
    use_z: bool = False,
    y_col: str = "y_bin",
    tag: str = "primary",
) -> pd.DataFrame:
    rows = []
    for c in cohorts:
        cid = c["id"]
        y = c["meta"][y_col].to_numpy(dtype=int)
        n1 = int(y.sum())
        n0 = len(y) - n1
        scores = score_fixed_signatures(c, compartment=compartment, use_z=use_z)
        if extra_preds:
            for mn, mp in extra_preds.items():
                if cid in mp:
                    scores[mn] = mp[cid]
        refs = {
            "CXCL13": scores.get("A::CXCL13"),
            "IFNG": scores.get("A::IFNG"),
            "CD274": scores.get("A::CD274"),
            "GEP18": scores.get("B::Ayers_2017_GEP18"),
        }
        for sname, svals in scores.items():
            if svals is None or np.all(~np.isfinite(svals)):
                continue
            auc = fast_auroc(y, svals)
            try:
                auprc = float(average_precision_score(y, np.nan_to_num(svals, nan=0.0))) if (n1 > 0 and n0 > 0) else np.nan
            except Exception:
                auprc = np.nan
            p_one, p_two = auroc_perm_p(y, svals, n_perm=10000, seed=42)
            hm_var = hanley_mcneil_var(auc, n1, n0)
            row = {
                "tag": tag,
                "compartment": compartment,
                "use_z": use_z,
                "cohort": cid,
                "cancer": c["qc"].get("cancer", ""),
                "endpoint": c["qc"].get("endpoint_type", ""),
                "sorting": c["qc"].get("sorting_protocol", ""),
                "n_donors": len(y),
                "n_R": n1,
                "n_NR": n0,
                "signature": sname,
                "family": sname.split("::")[0],
                "auroc": auc,
                "auprc": auprc,
                "hm_var": hm_var,
                "hm_se": float(np.sqrt(hm_var)) if np.isfinite(hm_var) else np.nan,
                "p_perm_one": p_one,
                "p_perm_two": p_two,
            }
            for rk, rv in refs.items():
                if rv is not None and np.any(np.isfinite(rv)):
                    bd = paired_bootstrap_delta(y, svals, rv, n_boot=2000, seed=101)
                    row[f"dAUC_vs_{rk}"] = bd["delta"]
                    row[f"dSE_vs_{rk}"] = bd["se"]
                    row[f"dCIlo_vs_{rk}"] = bd["ci_lo"]
                    row[f"dCIhi_vs_{rk}"] = bd["ci_hi"]
            rows.append(row)
    return pd.DataFrame(rows)


def meta_pool_table(df: pd.DataFrame, subset_name: str, cohort_filter: List[str] | None = None) -> pd.DataFrame:
    sub = df.copy()
    if cohort_filter is not None:
        sub = sub[sub["cohort"].isin(cohort_filter)]
    dl_sub = sub[(sub["n_R"] >= 2) & (sub["n_NR"] >= 2)]
    rows = []
    for sig, grp_all in sub.groupby("signature"):
        grp_dl = dl_sub[dl_sub["signature"] == sig]
        dl = dersimonian_laird(grp_dl["auroc"].to_numpy(), grp_dl["hm_var"].to_numpy())
        row = {
            "pool": subset_name,
            "signature": sig,
            "family": grp_all["family"].iloc[0],
            "k_all": len(grp_all),
            "mean_auc_unw": float(grp_all["auroc"].mean()),
            "median_auc_unw": float(grp_all["auroc"].median()),
            "k_dl": dl["k"],
            "pooled_auroc_dl": dl["pooled"],
            "se_dl": dl["se"],
            "ci_lo": dl["ci_lo"],
            "ci_hi": dl["ci_hi"],
            "tau2": dl["tau2"],
            "I2": dl["I2"],
            "Q_p": dl["Q_p"],
            "mean_auprc": float(grp_all["auprc"].mean()),
        }
        for rk in ["CXCL13", "IFNG", "CD274", "GEP18"]:
            dc, sc = f"dAUC_vs_{rk}", f"dSE_vs_{rk}"
            if dc in grp_dl.columns and sc in grp_dl.columns:
                dl_d = dersimonian_laird(grp_dl[dc].to_numpy(), (grp_dl[sc].to_numpy()) ** 2)
                row[f"dAUC_dl_vs_{rk}"] = dl_d["pooled"]
                row[f"dCIlo_vs_{rk}"] = dl_d["ci_lo"]
                row[f"dCIhi_vs_{rk}"] = dl_d["ci_hi"]
                row[f"dSE_vs_{rk}"] = dl_d["se"]
                if np.isfinite(dl_d["pooled"]) and np.isfinite(dl_d["se"]) and dl_d["se"] > 0:
                    z = dl_d["pooled"] / dl_d["se"]
                    row[f"dP_vs_{rk}"] = float(2.0 * stats.norm.sf(abs(z)))
                else:
                    row[f"dP_vs_{rk}"] = np.nan
        rows.append(row)
    res = pd.DataFrame(rows)
    if len(res):
        res = res.sort_values("pooled_auroc_dl", ascending=False).reset_index(drop=True)
    return res


# ===== Check 2: Pure Pathologic Mandard 1-2 Pooling =====

def run_check2_mandard12_pooling(cohort_map: Dict[str, dict]) -> None:
    print("\n=== Check 2: Pure Pathologic Tier1_Pathologic_Mandard12 Pooling (k=5) ===")
    m_cohs = [cohort_map[cid] for cid in FULL9_MANDARD_IDS]
    df_m_all = eval_cohort_table(m_cohs, compartment="all", use_z=False, tag="mandard12_all_raw")
    df_m_tnk = eval_cohort_table(m_cohs, compartment="tnk", use_z=False, tag="mandard12_tnk_raw")
    df_m_tnk.to_csv(OUT / "per_cohort_mandard12_tnk_raw.csv", index=False)
    df_m_all.to_csv(OUT / "per_cohort_mandard12_all_raw.csv", index=False)

    pools = [
        meta_pool_table(df_m_all, "Tier1_Pathologic_Mandard12_AllCells_raw", PATH5_MANDARD_IDS),
        meta_pool_table(df_m_tnk, "Tier1_Pathologic_Mandard12_TNKOnly_raw", PATH5_MANDARD_IDS),
        meta_pool_table(df_m_all, "Tier1_Unsorted_Mandard12_AllCells_raw", UNSORTED4_MANDARD_IDS),
        meta_pool_table(df_m_all, "Tier1_Full_Mandard12_AllCells_raw", FULL9_MANDARD_IDS),
        meta_pool_table(df_m_tnk, "Tier1_Full_Mandard12_TNKOnly_raw", FULL9_MANDARD_IDS),
    ]
    res = pd.concat(pools, ignore_index=True)
    res.to_csv(OUT / "meta_pooled_mandard12.csv", index=False)

    print("  Tier1_Pathologic_Mandard12_AllCells_raw (k=5, 133 donors):")
    p_view = res[res["pool"] == "Tier1_Pathologic_Mandard12_AllCells_raw"][
        ["signature", "k_dl", "pooled_auroc_dl", "ci_lo", "ci_hi", "I2", "dAUC_dl_vs_CXCL13", "dP_vs_CXCL13"]
    ].head(15)
    print(p_view.to_string(index=False))

    print("\n  Tier1_Full_Mandard12_AllCells_raw (k=9, 176 donors):")
    f_view = res[res["pool"] == "Tier1_Full_Mandard12_AllCells_raw"][
        ["signature", "k_dl", "pooled_auroc_dl", "ci_lo", "ci_hi", "I2", "dAUC_dl_vs_CXCL13", "dP_vs_CXCL13"]
    ].head(10)
    print(f_view.to_string(index=False))

    print("\n  Tier1_Unsorted_Mandard12_AllCells_raw (k=4, 115 donors):")
    u_view = res[res["pool"] == "Tier1_Unsorted_Mandard12_AllCells_raw"][
        ["signature", "k_dl", "pooled_auroc_dl", "ci_lo", "ci_hi", "I2", "dAUC_dl_vs_CXCL13", "dP_vs_CXCL13"]
    ].head(10)
    print(u_view.to_string(index=False))


# ===== Check 3: Family C Raw Completeness + CXCL13 Anchor Ablation =====

def fit_unpenalized_anchor_l2(
    X_anchor: np.ndarray,
    X_rest: np.ndarray,
    y: np.ndarray,
    sample_weight: np.ndarray,
    C_rest: float,
    theta_init: np.ndarray | None = None,
) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Exact convex logistic regression with unpenalized intercept + anchor(s)
    and L2-penalized residual features X_rest (penalty strength 1 / C_rest).
    Class-balanced sample weights are normalized so R and NR have equal weight.
    """
    p_a = X_anchor.shape[1]
    y_f = y.astype(np.float64)
    w = sample_weight.astype(np.float64).copy()
    pos = y_f == 1.0
    neg = y_f == 0.0
    if pos.any():
        w[pos] *= 0.5 * w.sum() / max(w[pos].sum(), 1e-12)
    if neg.any():
        w[neg] *= 0.5 * w.sum() / max(w[neg].sum(), 1e-12)
    lam = 1.0 / max(C_rest, 1e-12)
    p_total = 1 + p_a + X_rest.shape[1]
    theta0 = np.zeros(p_total, dtype=np.float64) if theta_init is None else theta_init.copy()

    def obj_and_grad(theta: np.ndarray) -> Tuple[float, np.ndarray]:
        b0 = theta[0]
        ba = theta[1 : 1 + p_a]
        br = theta[1 + p_a :]
        z = b0 + X_anchor @ ba + X_rest @ br
        loss_vec = np.logaddexp(0.0, z) - y_f * z
        loss = float(np.dot(w, loss_vec) + 0.5 * lam * np.dot(br, br))
        diff = w * (special.expit(z) - y_f)
        grad = np.empty_like(theta)
        grad[0] = float(diff.sum())
        grad[1 : 1 + p_a] = X_anchor.T @ diff
        grad[1 + p_a :] = X_rest.T @ diff + lam * br
        return loss, grad

    opt = optimize.minimize(
        obj_and_grad,
        theta0,
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 120, "ftol": 1e-7, "gtol": 1e-4},
    )
    th = opt.x
    return float(th[0]), th[1 : 1 + p_a].copy(), th[1 + p_a :].copy(), th


def run_familyc_and_anchor_for_compartment(cohorts: List[dict], comp: str, use_unlabeled_z: bool) -> Dict[str, Dict[str, np.ndarray]]:
    """Run Family C (L2, CLR, TopK25, TopK50) plus CXCL13 anchor ablations strictly LOCO."""
    tag = "z" if use_unlabeled_z else "raw"
    n_c = len(cohorts)
    shared = sorted(set.intersection(*[set(c["genes"]) for c in cohorts]))
    assert "CXCL13" in shared and "IFNG" in shared and "CD274" in shared, "Anchor genes missing from shared set"
    cx_idx = shared.index("CXCL13")
    ifng_idx = shared.index("IFNG")
    pdl1_idx = shared.index("CD274")
    simple2_idxs = [ifng_idx, pdl1_idx]
    print(f"  [FamilyC+Anchor comp={comp} mode={tag}] {n_c} cohorts, {len(shared)} shared genes")

    Xs_raw = []
    ys = []
    clrs = []
    for c in cohorts:
        idxs = [c["g2i"][g] for g in shared]
        Xs_raw.append(c[f"log_{comp}"][:, idxs].astype(np.float64))
        ys.append(c["meta"]["y_bin"].to_numpy(dtype=int))
        clrs.append(clr_matrix(c["meta"]))

    model_names = [
        f"C::LOCO_L2_{comp}_{tag}",
        f"C::LOCO_CLR_{comp}_{tag}",
        f"C::LOCO_TopK25_DE_{comp}_{tag}",
        f"C::LOCO_TopK50_DE_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_L2resid_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_CLR_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_TopK25noCX_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_TopK50noCX_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_Simple2_{comp}_{tag}",
        f"C::Anchor_CXCL13_plus_L2blend50_{comp}_{tag}",
    ]
    preds: Dict[str, Dict[str, np.ndarray]] = {mn: {} for mn in model_names}
    c_grid = [0.001, 0.01, 0.1, 1.0, 10.0]
    c_anchor_grid = [0.0005, 0.005, 0.02, 0.1, 1.0]

    for k in range(n_c):
        tf0 = time.time()
        tr_idx = [i for i in range(n_c) if i != k]
        cid_test = cohorts[k]["id"]
        y_tr_list = [ys[i] for i in tr_idx]
        y_fit = np.concatenate(y_tr_list)
        w_fit = np.concatenate([np.full(len(y_tr_list[m]), 1.0 / max(len(y_tr_list[m]), 1)) for m in range(len(tr_idx))])

        if use_unlabeled_z:
            X_tr_list = [zscore_cols(Xs_raw[i]) for i in tr_idx]
            X_te = zscore_cols(Xs_raw[k])
            CLR_tr_list = [zscore_cols(clrs[i]) for i in tr_idx]
            CLR_te = zscore_cols(clrs[k])
        else:
            X_cat_raw = np.vstack([Xs_raw[i] for i in tr_idx])
            mu = X_cat_raw.mean(axis=0, keepdims=True)
            sd = X_cat_raw.std(axis=0, ddof=0, keepdims=True)
            sd_safe = np.where(sd > 1e-8, sd, 1.0)
            X_tr_list = [(Xs_raw[i] - mu) / sd_safe for i in tr_idx]
            X_te = (Xs_raw[k] - mu) / sd_safe
            CLR_cat = np.vstack([clrs[i] for i in tr_idx])
            cmu = CLR_cat.mean(axis=0, keepdims=True)
            csd_raw = CLR_cat.std(axis=0, ddof=0, keepdims=True)
            csd = np.where(csd_raw > 1e-8, csd_raw, 1.0)
            CLR_tr_list = [(clrs[i] - cmu) / csd for i in tr_idx]
            CLR_te = (clrs[k] - cmu) / csd

        # Gene detection/variance filter strictly inside training cohorts
        raw_tr_cat = np.vstack([Xs_raw[i] for i in tr_idx])
        det_tr = (raw_tr_cat > 0.1).mean(axis=0)
        var_tr = raw_tr_cat.var(axis=0)
        elig = np.where((det_tr >= 0.25) & (var_tr > 1e-4))[0]
        hvg = elig[np.argsort(var_tr[elig])[::-1][:1000]] if len(elig) > 1000 else elig
        hvg_nocx = hvg[hvg != cx_idx]
        elig_nocx = elig[elig != cx_idx]

        def inner_best_c_l2(feat_tr_list: List[np.ndarray]) -> float:
            inner_data = []
            for j in range(len(feat_tr_list)):
                yj = y_tr_list[j]
                if yj.sum() < 1 or (len(yj) - yj.sum()) < 1:
                    continue
                x_in = np.vstack([feat_tr_list[m] for m in range(len(feat_tr_list)) if m != j])
                y_in = np.concatenate([y_tr_list[m] for m in range(len(y_tr_list)) if m != j])
                w_in = np.concatenate([np.full(len(y_tr_list[m]), 1.0 / max(len(y_tr_list[m]), 1)) for m in range(len(feat_tr_list)) if m != j])
                inner_data.append((j, yj, x_in, y_in, w_in))
            best_c, best_auc = 0.01, -1.0
            for C in c_grid:
                aucs = []
                for j, yj, x_in, y_in, w_in in inner_data:
                    clf = LogisticRegression(C=C, max_iter=300, solver="lbfgs", class_weight="balanced")
                    clf.fit(x_in, y_in, sample_weight=w_in)
                    aucs.append(fast_auroc(yj, clf.decision_function(feat_tr_list[j])))
                ma = float(np.nanmean(aucs)) if aucs else 0.5
                if ma > best_auc:
                    best_auc, best_c = ma, C
            return best_c

        def inner_best_c_anchor(anc_tr_list: List[np.ndarray], rest_tr_list: List[np.ndarray]) -> float:
            inner_data = []
            for j in range(len(anc_tr_list)):
                yj = y_tr_list[j]
                if yj.sum() < 1 or (len(yj) - yj.sum()) < 1:
                    continue
                xa_in = np.vstack([anc_tr_list[m] for m in range(len(anc_tr_list)) if m != j])
                xr_in = np.vstack([rest_tr_list[m] for m in range(len(anc_tr_list)) if m != j])
                y_in = np.concatenate([y_tr_list[m] for m in range(len(y_tr_list)) if m != j])
                w_in = np.concatenate([np.full(len(y_tr_list[m]), 1.0 / max(len(y_tr_list[m]), 1)) for m in range(len(anc_tr_list)) if m != j])
                inner_data.append((j, yj, xa_in, xr_in, y_in, w_in))
            best_c, best_auc = 0.005, -1.0
            prev_thetas: List[np.ndarray | None] = [None] * len(inner_data)
            for C in c_anchor_grid:
                aucs = []
                for idx_d, (j, yj, xa_in, xr_in, y_in, w_in) in enumerate(inner_data):
                    b0, ba, br, th = fit_unpenalized_anchor_l2(xa_in, xr_in, y_in, w_in, C_rest=C, theta_init=prev_thetas[idx_d])
                    prev_thetas[idx_d] = th
                    pred_j = b0 + anc_tr_list[j] @ ba + rest_tr_list[j] @ br
                    aucs.append(fast_auroc(yj, pred_j))
                ma = float(np.nanmean(aucs)) if aucs else 0.5
                if ma > best_auc:
                    best_auc, best_c = ma, C
            return best_c

        # 1. Standard L2 HVG
        hvg_tr = [m[:, hvg] for m in X_tr_list]
        best_c_pb = inner_best_c_l2(hvg_tr)
        clf_pb = LogisticRegression(C=best_c_pb, max_iter=1000, solver="lbfgs", class_weight="balanced")
        clf_pb.fit(np.vstack(hvg_tr), y_fit, sample_weight=w_fit)
        pred_l2 = clf_pb.decision_function(X_te[:, hvg])
        preds[model_names[0]][cid_test] = pred_l2

        # 2. Standard L2 CLR
        best_c_clr = inner_best_c_l2(CLR_tr_list)
        clf_clr = LogisticRegression(C=best_c_clr, max_iter=1000, solver="lbfgs", class_weight="balanced")
        clf_clr.fit(np.vstack(CLR_tr_list), y_fit, sample_weight=w_fit)
        preds[model_names[1]][cid_test] = clf_clr.decision_function(CLR_te)

        # 3. Standard TopK25 and TopK50 DE (strictly inside training folds)
        z_list, wt_list = [], []
        for m_arr, ym in zip(X_tr_list, y_tr_list):
            pos, neg = ym == 1, ym == 0
            if pos.sum() < 2 or neg.sum() < 2:
                continue
            x1, x0 = m_arr[pos][:, elig], m_arr[neg][:, elig]
            diff = x1.mean(axis=0) - x0.mean(axis=0)
            se = np.sqrt(x1.var(axis=0, ddof=1) / pos.sum() + x0.var(axis=0, ddof=1) / neg.sum() + 1e-6)
            z_list.append(np.clip(diff / se, -10.0, 10.0))
            wt_list.append(math.sqrt(pos.sum() + neg.sum()))
        Zmat = np.vstack(z_list)
        wts = np.array(wt_list)
        meta_z = (Zmat * wts[:, None]).sum(axis=0) / np.sqrt((wts ** 2).sum())
        order = np.argsort(np.abs(meta_z))[::-1]
        for K, mn in [(25, model_names[2]), (50, model_names[3])]:
            top = order[:K]
            sel = elig[top]
            signs = np.sign(meta_z[top])
            preds[mn][cid_test] = (X_te[:, sel] * signs[None, :]).mean(axis=1)

        # 4. Anchor: unpenalized CXCL13 + L2-penalized HVG (excluding CXCL13)
        anc_tr = [m[:, [cx_idx]] for m in X_tr_list]
        anc_te = X_te[:, [cx_idx]]
        hvg_nc_tr = [m[:, hvg_nocx] for m in X_tr_list]
        hvg_nc_te = X_te[:, hvg_nocx]
        best_ca_l2 = inner_best_c_anchor(anc_tr, hvg_nc_tr)
        b0, ba, br, _ = fit_unpenalized_anchor_l2(np.vstack(anc_tr), np.vstack(hvg_nc_tr), y_fit, w_fit, C_rest=best_ca_l2)
        preds[model_names[4]][cid_test] = b0 + anc_te @ ba + hvg_nc_te @ br

        # 5. Anchor: unpenalized CXCL13 + L2-penalized CLR composition
        best_ca_clr = inner_best_c_anchor(anc_tr, CLR_tr_list)
        b0, ba, br, _ = fit_unpenalized_anchor_l2(np.vstack(anc_tr), np.vstack(CLR_tr_list), y_fit, w_fit, C_rest=best_ca_clr)
        preds[model_names[5]][cid_test] = b0 + anc_te @ ba + CLR_te @ br

        # 6. Anchor: equal blend of CXCL13 + TopK (excluding CXCL13) DE meta-Z score
        mask_nocx = elig != cx_idx
        elig_sub = elig[mask_nocx]
        mz_sub = meta_z[mask_nocx]
        ord_sub = np.argsort(np.abs(mz_sub))[::-1]
        for K, mn in [(25, model_names[6]), (50, model_names[7])]:
            top_s = ord_sub[:K]
            sel_s = elig_sub[top_s]
            sg_s = np.sign(mz_sub[top_s])
            # Fit 2-feature unpenalized logistic on [CXCL13, TopK_noCX] inside training folds
            tr_tk = [(m[:, sel_s] * sg_s[None, :]).mean(axis=1, keepdims=True) for m in X_tr_list]
            te_tk = (X_te[:, sel_s] * sg_s[None, :]).mean(axis=1, keepdims=True)
            # Fixed equal-weight blend (avoids overfitting 2nd weight on small k=9)
            preds[mn][cid_test] = 0.5 * anc_te[:, 0] + 0.5 * te_tk[:, 0]

        # 7. Anchor: unpenalized CXCL13 + L2-penalized IFNG & CD274
        s2_tr = [m[:, simple2_idxs] for m in X_tr_list]
        s2_te = X_te[:, simple2_idxs]
        best_ca_s2 = inner_best_c_anchor(anc_tr, s2_tr)
        b0, ba, br, _ = fit_unpenalized_anchor_l2(np.vstack(anc_tr), np.vstack(s2_tr), y_fit, w_fit, C_rest=best_ca_s2)
        preds[model_names[8]][cid_test] = b0 + anc_te @ ba + s2_te @ br

        # 8. Simple 50/50 blend of CXCL13 and pure L2(no CXCL13) standardized by train fold prediction SD
        best_c_nc = inner_best_c_l2(hvg_nc_tr)
        clf_nc = LogisticRegression(C=best_c_nc, max_iter=1000, solver="lbfgs", class_weight="balanced")
        clf_nc.fit(np.vstack(hvg_nc_tr), y_fit, sample_weight=w_fit)
        tr_nc_scores = clf_nc.decision_function(np.vstack(hvg_nc_tr))
        sd_nc = float(np.std(tr_nc_scores)) if np.std(tr_nc_scores) > 1e-8 else 1.0
        mu_nc = float(np.mean(tr_nc_scores))
        te_nc_z = (clf_nc.decision_function(hvg_nc_te) - mu_nc) / sd_nc
        preds[model_names[9]][cid_test] = 0.5 * anc_te[:, 0] + 0.5 * te_nc_z
        print(f"    fold {k + 1}/{n_c} ({cid_test}) done in {time.time() - tf0:.2f}s", flush=True)

    return preds


def run_check3_familyc_and_anchor(cohort_map: Dict[str, dict]) -> None:
    print("\n=== Check 3: Family C Raw Completeness + CXCL13 Anchor Ablations ===")
    t1 = [cohort_map[cid] for cid in TIER1_IDS]

    all_pools = []
    for comp, label in [("all", "AllCells"), ("imm", "ImmuneOnly"), ("tnk", "TNKOnly")]:
        preds_z = run_familyc_and_anchor_for_compartment(t1, comp=comp, use_unlabeled_z=True)
        preds_raw = run_familyc_and_anchor_for_compartment(t1, comp=comp, use_unlabeled_z=False)
        combined = {**preds_z, **preds_raw}
        df_c = eval_cohort_table(t1, extra_preds=combined, compartment=comp, use_z=False, tag=f"familyc_anchor_{comp}")
        df_c.to_csv(OUT / f"per_cohort_familyc_complete_{comp}.csv", index=False)
        pool_df = meta_pool_table(df_c, f"Tier1_Full_{label}_raw_FamilyC_Anchor", None)
        all_pools.append(pool_df)

        # Print just A::CXCL13, A::Simple3, B::GEP18, and all C:: models
        keep_mask = pool_df["signature"].str.startswith("C::") | pool_df["signature"].isin(
            ["A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274", "B::IRAT_CXCL13_T", "B::TLS_12gene_Bcell", "B::Ayers_2017_GEP18"]
        )
        print(f"\n  [{label}] DL Pooled AUROC & paired delta vs CXCL13:")
        print(
            pool_df[keep_mask][
                ["signature", "k_dl", "pooled_auroc_dl", "ci_lo", "ci_hi", "I2", "dAUC_dl_vs_CXCL13", "dCIlo_vs_CXCL13", "dCIhi_vs_CXCL13", "dP_vs_CXCL13"]
            ].to_string(index=False)
        )

    res = pd.concat(all_pools, ignore_index=True)
    res.to_csv(OUT / "meta_pooled_familyc_and_anchor.csv", index=False)

    # Sanity check against archived Study 4A-v2 meta_pooled_tier1.csv
    arch_path = REPO_ROOT / "data" / "results" / "meta_pooled_tier1.csv"
    if arch_path.exists():
        arch = pd.read_csv(arch_path)
        a_all = arch[(arch["pool"] == "Tier1_Full_AllCells_raw") & (arch["signature"] == "C::LOCO_L2_all_raw")]["pooled_auroc_dl"].iloc[0]
        n_all = res[(res["pool"] == "Tier1_Full_AllCells_raw_FamilyC_Anchor") & (res["signature"] == "C::LOCO_L2_all_raw")]["pooled_auroc_dl"].iloc[0]
        assert abs(a_all - n_all) < 1e-6, f"LOCO_L2_all_raw mismatch: {a_all} vs {n_all}"
        a_tnk = arch[(arch["pool"] == "Tier1_TNKOnly_raw") & (arch["signature"] == "C::LOCO_TopK50_DE_tnk_z")]["pooled_auroc_dl"].iloc[0]
        n_tnk = res[(res["pool"] == "Tier1_Full_TNKOnly_raw_FamilyC_Anchor") & (res["signature"] == "C::LOCO_TopK50_DE_tnk_z")]["pooled_auroc_dl"].iloc[0]
        assert abs(a_tnk - n_tnk) < 1e-6, f"LOCO_TopK50_DE_tnk_z mismatch: {a_tnk} vs {n_tnk}"
        print(f"\n  Verified exact reproduction vs archived Family C: LOCO_L2_all_raw={n_all:.4f}, LOCO_TopK50_DE_tnk_z={n_tnk:.4f}")


def main() -> None:
    t0 = time.time()
    print(f"Reading compact donor bundles (read-only) from: {PROC}")
    assert PROC.exists(), f"Processed directory not found: {PROC}"

    load_ids = TIER1_IDS + ["GSE314906_Mandard12"]
    cohort_map = {cid: load_cohort(cid) for cid in load_ids}
    print(f"Loaded {len(cohort_map)} donor bundles.")

    if os.environ.get("LOCO_ONLY_CHECK3", "0") != "1":
        run_check1_metade_compartments(cohort_map)
        run_check2_mandard12_pooling(cohort_map)
    else:
        print("Skipping Checks 1 and 2 (LOCO_ONLY_CHECK3=1; existing outputs kept).")
    run_check3_familyc_and_anchor(cohort_map)

    elapsed = time.time() - t0
    print(f"\n=== ALL PHASE A EXTRA CHECKS DONE in {elapsed:.1f}s ===")


if __name__ == "__main__":
    main()
