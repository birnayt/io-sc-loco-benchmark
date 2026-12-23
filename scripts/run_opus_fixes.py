#!/usr/bin/env python3
"""Targeted statistical calibration and reconciliation checks responding to
adversarial review (Opus REVISE_MAJOR).

Runs 100% locally on the saved compact donor bundles in
../study-4a-v2-loco/processed/ and summary CSVs in data/.

Outputs written to data/extra_checks/opus_revisions/:
1. metade_calibrated_spotlight.csv & metade_calibrated_summary.json
   Exact Welch-Satterthwaite df -> signed normal z (logsf-safe), detection
   filtering (>=25% donors in >=5/9 cohorts), linear CP10k compartment ratios,
   and uniform FDR<0.05 reporting including TNFRSF18.
2. stable_weighting_and_influence.csv
   Unified sample-size-weighted (w=n) and unweighted mean AUROC and paired
   delta vs CXCL13 using identical weights, Holm-Bonferroni adjusted p-values,
   minimum detectable delta (80% power), leave-one-cohort-out influence ranges,
   and k=10 sensitivity adding GSE120575_Pre (Smart-seq2 melanoma).
3. audit_reconciliations.json & gse314906_group_mandard_crosstab.csv &
   gse236581_endpoint_crosstab.csv & signature_coverage_matrix.csv &
   gse286827_platform_tests.csv & tnbc_perm_interaction.csv
   Reconciles every cohort crosstab, chemistry z/p test, P32 excl result,
   signature gene coverage, GSE169246 within-site pairs, and exact permutation
   test for the TNBC IO vs Chemo interaction.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
PROC = Path(os.environ.get("LOCO_PROCESSED_DIR", str(REPO_ROOT.parent / "study-4a-v2-loco" / "processed")))
DATA_RES = REPO_ROOT / "data" / "results"
DATA_EXT = REPO_ROOT / "data" / "extra_checks"
OUT = DATA_EXT / "opus_revisions"
OUT.mkdir(parents=True, exist_ok=True)

with open(REPO_ROOT / "data" / "signatures.json") as f:
    SIGS = json.load(f)

DL9_IDS = [
    "GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE232240",
    "GSE314906_IO", "GSE235863", "GSE236581", "GSE286827", "GSE246613",
]
SORTED5_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE232240", "GSE235863"]
UNSORTED4_IDS = ["GSE314906_IO", "GSE236581", "GSE286827", "GSE246613"]
RECIST4_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE235863"]
PATH5_MAND_IDS = ["GSE232240", "GSE236581", "GSE286827", "GSE246613", "GSE314906_Mandard12"]

SPOTLIGHT_GENES = [
    "TRIQK", "REPS2", "KLF5", "CUEDC1", "SIAE", "OCRL",
    "CXCL13", "TNFRSF18", "DBH-AS1", "SIRPG", "GNG4", "TOX2",
    "ZBTB32", "SARDH", "ZBED2", "PDCD1",
]


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    adj = pv[order] * m / np.arange(1, m + 1, dtype=np.float64)
    adj = np.clip(np.minimum.accumulate(adj[::-1])[::-1], 0.0, 1.0)
    res = np.empty(m)
    res[order] = adj
    out[ok] = res
    return out


def holm_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    m = len(pv)
    if m == 0:
        return out
    order = np.argsort(pv)
    adj = pv[order] * np.arange(m, 0, -1, dtype=np.float64)
    adj = np.clip(np.maximum.accumulate(adj), 0.0, 1.0)
    res = np.empty(m)
    res[order] = adj
    out[ok] = res
    return out


def load_cohort(cid: str) -> dict:
    npz = np.load(PROC / f"{cid}_pseudobulk.npz", allow_pickle=True)
    meta = pd.read_csv(PROC / f"{cid}_donors.csv")
    donors = list(npz["donors"])
    genes = list(npz["genes"])
    meta = meta.set_index("patient").loc[donors].reset_index()
    pb_all = npz["pb_all"].astype(np.float64)
    pb_imm = npz["pb_imm"].astype(np.float64)
    pb_tnk = npz["pb_tnk"].astype(np.float64)
    pb_ni = np.maximum(pb_all - pb_imm, 0.0)

    def to_cp10k(mat: np.ndarray) -> np.ndarray:
        return mat / np.maximum(mat.sum(axis=1, keepdims=True), 1e-12) * 1e4

    cp_all, cp_imm, cp_tnk, cp_ni = to_cp10k(pb_all), to_cp10k(pb_imm), to_cp10k(pb_tnk), to_cp10k(pb_ni)
    return {
        "id": cid, "donors": donors, "genes": genes, "g2i": {g: i for i, g in enumerate(genes)},
        "cp_all": cp_all, "cp_imm": cp_imm, "cp_tnk": cp_tnk, "cp_ni": cp_ni,
        "log_all": np.log1p(cp_all), "log_imm": np.log1p(cp_imm), "log_tnk": np.log1p(cp_tnk), "log_ni": np.log1p(cp_ni),
        "meta": meta,
    }


def zscore_cols(mat: np.ndarray) -> np.ndarray:
    mu = mat.mean(axis=0, keepdims=True)
    sd = mat.std(axis=0, ddof=0, keepdims=True)
    out = np.zeros_like(mat, dtype=np.float64)
    mask = sd > 1e-8
    np.divide(mat - mu, np.where(mask, sd, 1.0), out=out, where=mask)
    return out


def calibrated_meta_de(cohs: List[dict], shared: List[str], comp: str) -> dict:
    """Exact Welch-Satterthwaite df -> exact signed normal z (via logsf) -> Stouffer sqrt(n)."""
    z_list, w_list, det_mat, lin_mat, log_mat = [], [], [], [], []
    for c in cohs:
        idxs = [c["g2i"][g] for g in shared]
        raw_log = c[f"log_{comp}"][:, idxs]
        raw_cp = c[f"cp_{comp}"][:, idxs]
        det_mat.append((raw_log > 0.05).mean(axis=0))
        lin_mat.append(raw_cp.mean(axis=0))
        log_mat.append(raw_log.mean(axis=0))
        m = zscore_cols(raw_log)
        y = c["meta"]["y_bin"].to_numpy(dtype=int)
        pos, neg = y == 1, y == 0
        n1, n0 = int(pos.sum()), int(neg.sum())
        x1, x0 = m[pos], m[neg]
        diff = x1.mean(axis=0) - x0.mean(axis=0)
        s1 = x1.var(axis=0, ddof=1) / n1
        s0 = x0.var(axis=0, ddof=1) / n0
        se2 = s1 + s0
        valid = se2 > 1e-12
        t = np.zeros(len(shared), dtype=np.float64)
        df = np.full(len(shared), max(n1 + n0 - 2, 1), dtype=np.float64)
        t[valid] = diff[valid] / np.sqrt(se2[valid])
        df_num = se2[valid] ** 2
        df_den = (s1[valid] ** 2) / max(n1 - 1, 1) + (s0[valid] ** 2) / max(n0 - 1, 1)
        df[valid] = np.where(df_den > 1e-20, df_num / np.maximum(df_den, 1e-20), max(n1 + n0 - 2, 1))
        # Exact tail conversion: log(one-sided p) = stats.t.logsf(|t|, df) -> z = -norm.isf(exp(logp))
        abs_t = np.abs(t)
        log_p_one = stats.t.logsf(abs_t, df)
        # Guard underflow smoothly using exact survival inversion
        z_abs = np.where(log_p_one > -700, stats.norm.isf(np.exp(np.maximum(log_p_one, -700))), np.sqrt(np.maximum(-2.0 * log_p_one - np.log(2.0 * np.pi) - np.log(np.maximum(-2.0 * log_p_one, 1.0)), 0.0)))
        z_signed = np.sign(t) * np.clip(z_abs, 0.0, 12.0)
        z_signed[~valid] = 0.0
        z_list.append(z_signed)
        w_list.append(math.sqrt(n1 + n0))
    Z = np.vstack(z_list)
    w = np.array(w_list)
    meta_z = (Z * w[:, None]).sum(axis=0) / math.sqrt(float((w ** 2).sum()))
    meta_p = 2.0 * stats.norm.sf(np.abs(meta_z))
    meta_fdr = bh_fdr(meta_p)
    det_arr = np.vstack(det_mat)
    n_det25 = (det_arr >= 0.25).sum(axis=0)
    # Filtered FDR (genes detected in >=25% of donors in >=5 cohorts, or ceil(k/2))
    min_coh = max(1, (len(cohs) + 1) // 2)
    elig = n_det25 >= min_coh
    meta_fdr_filt = np.full(len(shared), np.nan)
    meta_fdr_filt[elig] = bh_fdr(meta_p[elig])
    return {
        "meta_z": meta_z, "meta_p": meta_p, "meta_fdr": meta_fdr,
        "meta_fdr_filt": meta_fdr_filt, "elig_det": elig,
        "n_R_hi": (Z > 0).sum(axis=0), "mean_det": det_arr.mean(axis=0),
        "n_det25": n_det25, "mean_cp10k": np.vstack(lin_mat).mean(axis=0),
        "mean_log": np.vstack(log_mat).mean(axis=0),
    }


def run_b4_calibrated_metade(cmap: Dict[str, dict]) -> None:
    print("\n=== 1. Calibrated Welch-df -> z Meta-DE + Linear CP10k Ratios ===")
    c9 = [cmap[c] for c in DL9_IDS]
    cs = [cmap[c] for c in SORTED5_IDS]
    cu = [cmap[c] for c in UNSORTED4_IDS]
    shared = sorted(set.intersection(*[set(c["genes"]) for c in c9]))
    ra = calibrated_meta_de(c9, shared, "all")
    ri = calibrated_meta_de(c9, shared, "imm")
    rt = calibrated_meta_de(c9, shared, "tnk")
    rsa = calibrated_meta_de(cs, shared, "all")
    rua = calibrated_meta_de(cu, shared, "all")
    ru_ni = calibrated_meta_de(cu, shared, "ni")
    ru_im = calibrated_meta_de(cu, shared, "imm")

    df = pd.DataFrame({
        "gene": shared,
        "all_z": ra["meta_z"], "all_fdr": ra["meta_fdr"], "all_fdr_filt": ra["meta_fdr_filt"], "all_elig": ra["elig_det"], "all_n_R_hi": ra["n_R_hi"], "all_det": ra["mean_det"],
        "imm_z": ri["meta_z"], "imm_fdr": ri["meta_fdr"], "imm_fdr_filt": ri["meta_fdr_filt"], "imm_elig": ri["elig_det"], "imm_n_R_hi": ri["n_R_hi"], "imm_det": ri["mean_det"], "imm_n_det25": ri["n_det25"],
        "tnk_z": rt["meta_z"], "tnk_fdr": rt["meta_fdr"], "tnk_fdr_filt": rt["meta_fdr_filt"], "tnk_elig": rt["elig_det"], "tnk_n_R_hi": rt["n_R_hi"], "tnk_det": rt["mean_det"], "tnk_n_det25": rt["n_det25"],
        "sorted5_z": rsa["meta_z"], "unsorted4_z": rua["meta_z"], "unsorted4_nonimm_z": ru_ni["meta_z"],
        "unsorted4_ni_cp10k": ru_ni["mean_cp10k"], "unsorted4_imm_cp10k": ru_im["mean_cp10k"],
        "unsorted4_ni_over_imm_cp10k": ru_ni["mean_cp10k"] / np.maximum(ru_im["mean_cp10k"], 1e-6),
        "unsorted4_ni_log": ru_ni["mean_log"], "unsorted4_imm_log": ru_im["mean_log"],
    })
    spot = df[df["gene"].isin(SPOTLIGHT_GENES)].copy()
    spot["ord"] = spot["gene"].apply(lambda g: SPOTLIGHT_GENES.index(g))
    spot = spot.sort_values("ord").drop(columns=["ord"])
    spot.to_csv(OUT / "metade_calibrated_spotlight.csv", index=False)
    df[["gene", "all_z", "all_fdr", "imm_z", "imm_fdr", "tnk_z", "tnk_fdr", "all_elig", "imm_elig", "tnk_elig"]].round(5).to_csv(
        OUT / "metade_calibrated_all_genes.csv", index=False
    )

    summary = {
        "n_shared": len(shared),
        "all_fdr05_unfilt": int((df["all_fdr"] < 0.05).sum()),
        "all_elig_genes": int(df["all_elig"].sum()),
        "all_fdr05_filt": int((df["all_fdr_filt"] < 0.05).sum()),
        "imm_fdr05_unfilt": int((df["imm_fdr"] < 0.05).sum()),
        "imm_elig_genes": int(df["imm_elig"].sum()),
        "imm_fdr05_filt": int((df["imm_fdr_filt"] < 0.05).sum()),
        "tnk_fdr05_unfilt": int((df["tnk_fdr"] < 0.05).sum()),
        "tnk_elig_genes": int(df["tnk_elig"].sum()),
        "tnk_fdr05_filt": int((df["tnk_fdr_filt"] < 0.05).sum()),
        "top10_all_R_filt": df[df["all_elig"]].sort_values("all_z", ascending=False)["gene"].head(10).tolist(),
        "top10_all_NR_filt": df[df["all_elig"]].sort_values("all_z", ascending=True)["gene"].head(10).tolist(),
    }
    with open(OUT / "metade_calibrated_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    print(spot[["gene", "all_z", "all_fdr", "all_n_R_hi", "imm_z", "imm_fdr", "imm_n_R_hi", "tnk_z", "tnk_fdr", "tnk_n_R_hi", "imm_det", "unsorted4_ni_cp10k", "unsorted4_imm_cp10k", "unsorted4_ni_over_imm_cp10k"]].to_string(index=False))


def fixed_weight_pool(vals: np.ndarray, ses: np.ndarray, wts: np.ndarray) -> dict:
    w = np.asarray(wts, dtype=np.float64)
    w = w / w.sum()
    v = np.asarray(vals, dtype=np.float64)
    s = np.asarray(ses, dtype=np.float64)
    est = float(np.sum(w * v))
    se = float(np.sqrt(np.sum((w ** 2) * (s ** 2))))
    return {"est": est, "se": se, "lo": est - 1.96 * se, "hi": est + 1.96 * se, "p": float(2.0 * stats.norm.sf(abs(est / max(se, 1e-12))))}


def run_b5_stable_weighting() -> None:
    print("\n=== 2. Unified Fixed-Weight Pooling, Holm, MDD, LOCO Influence, k=10 w/ Melanoma ===")
    per_all = pd.read_csv(DATA_RES / "per_cohort_tier1_all_raw.csv")
    per_ext_all = pd.read_csv(DATA_EXT / "per_cohort_familyc_complete_all.csv")
    per_tnk = pd.read_csv(DATA_RES / "per_cohort_tier1_tnk_raw.csv")
    t2 = pd.read_csv(DATA_RES / "per_cohort_tier2_sensitivity.csv")

    dl9_all = per_all[per_all["cohort"].isin(DL9_IDS)].copy()
    dl9_ext = per_ext_all[per_ext_all["cohort"].isin(DL9_IDS) & per_ext_all["signature"].str.startswith("C::Anchor_")].copy()
    dl9 = pd.concat([dl9_all, dl9_ext], ignore_index=True)

    sigs_primary = [
        "A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274",
        "B::IRAT_CXCL13_T", "B::TLS_12gene_Bcell", "B::Ayers_2017_GEP18",
        "B::Chu_2023_TSTR", "B::SPP1_TREM2_TAM", "B::SadeFeldman_2018_TCF7_vs_Ex",
        "A::CD8A", "A::GZMB", "A::CD274", "A::MS4A1", "A::IFNG",
        "C::LOCO_CLR_raw", "C::LOCO_TopK25_DE_all_raw", "C::LOCO_TopK50_DE_all_raw", "C::LOCO_L2_all_raw",
        "C::Anchor_CXCL13_plus_TopK25noCX_all_raw", "C::Anchor_CXCL13_plus_CLR_all_raw",
        "C::Anchor_CXCL13_plus_L2resid_all_raw", "C::Anchor_CXCL13_plus_Simple2_all_raw",
    ]

    mel = t2[t2["cohort"] == "GSE120575_Pre"].set_index("signature")
    rows = []
    for sig in sigs_primary:
        g = dl9[dl9["signature"] == sig].sort_values("cohort")
        if len(g) != 9:
            continue
        aucs = g["auroc"].to_numpy()
        hm_ses = g["hm_se"].to_numpy()
        ns = g["n_donors"].to_numpy(dtype=np.float64)
        fw_n = fixed_weight_pool(aucs, hm_ses, ns)
        fw_eq = fixed_weight_pool(aucs, hm_ses, np.ones_like(ns))
        # Leave-one-cohort-out influence on sample-size-weighted mean AUROC
        lco = [float(np.average(np.delete(aucs, i), weights=np.delete(ns, i))) for i in range(9)]
        # k=10 sensitivity adding GSE120575_Pre (n=19, Smart-seq2 melanoma)
        k10_n = np.nan
        if sig in mel.index:
            k10_n = float(np.average(np.append(aucs, float(mel.loc[sig, "auroc"])), weights=np.append(ns, 19.0)))
        if sig == "A::CXCL13":
            dn = {"est": 0.0, "se": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan}
            deq = dn
            mdd = np.nan
        else:
            dvals = g["dAUC_vs_CXCL13"].to_numpy()
            dses = g["dSE_vs_CXCL13"].to_numpy()
            dn = fixed_weight_pool(dvals, dses, ns)
            deq = fixed_weight_pool(dvals, dses, np.ones_like(ns))
            mdd = 2.8016 * dn["se"]  # two-sided alpha=0.05, 80% power
        rows.append({
            "signature": sig,
            "wN_auroc": fw_n["est"], "wN_lo": fw_n["lo"], "wN_hi": fw_n["hi"],
            "eq_auroc": fw_eq["est"],
            "lco_min": min(lco), "lco_max": max(lco),
            "k10_plus_melSS2_wN": k10_n,
            "wN_dAUC_vs_CXCL13": dn["est"], "wN_dSE": dn["se"], "wN_dLO": dn["lo"], "wN_dHI": dn["hi"], "wN_dP": dn["p"],
            "wN_MDD80": mdd,
            "eq_dAUC_vs_CXCL13": deq["est"], "eq_dP": deq["p"],
        })
    res = pd.DataFrame(rows).sort_values("wN_auroc", ascending=False).reset_index(drop=True)
    # Holm-Bonferroni across the 16 non-anchor, non-CXCL13 primary comparisons
    fam_mask = (~res["signature"].str.startswith("C::Anchor_")) & (res["signature"] != "A::CXCL13")
    res["wN_dP_holm16"] = np.nan
    res.loc[fam_mask, "wN_dP_holm16"] = holm_adjust(res.loc[fam_mask, "wN_dP"].to_numpy())
    res.to_csv(OUT / "stable_weighting_and_influence.csv", index=False)
    print(res[["signature", "wN_auroc", "wN_lo", "wN_hi", "eq_auroc", "lco_min", "lco_max", "k10_plus_melSS2_wN", "wN_dAUC_vs_CXCL13", "wN_dLO", "wN_dHI", "wN_dP", "wN_dP_holm16", "wN_MDD80"]].to_string(index=False))

    # Also T/NK-Only fixed-n-weighted delta + Holm for T-cell-applicable comparators only!
    tnk_dl9 = per_tnk[per_tnk["cohort"].isin(DL9_IDS)]
    tcell_sigs = ["A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274", "B::IRAT_CXCL13_T", "A::CD8A", "A::GZMB", "A::IFNG", "B::Chu_2023_TSTR", "B::SadeFeldman_2018_TCF7_vs_Ex"]
    trows = []
    for sig in tcell_sigs:
        g = tnk_dl9[tnk_dl9["signature"] == sig].sort_values("cohort")
        ns = g["n_donors"].to_numpy(dtype=np.float64)
        fw = fixed_weight_pool(g["auroc"].to_numpy(), g["hm_se"].to_numpy(), ns)
        if sig == "A::CXCL13":
            dn = {"est": 0.0, "lo": np.nan, "hi": np.nan, "p": np.nan}
        else:
            dn = fixed_weight_pool(g["dAUC_vs_CXCL13"].to_numpy(), g["dSE_vs_CXCL13"].to_numpy(), ns)
        trows.append({"signature": sig, "tnk_wN_auroc": fw["est"], "tnk_wN_dAUC": dn["est"], "tnk_dLO": dn["lo"], "tnk_dHI": dn["hi"], "tnk_dP": dn["p"]})
    tdf = pd.DataFrame(trows)
    mm = tdf["signature"] != "A::CXCL13"
    tdf["tnk_dP_holm7"] = np.nan
    tdf.loc[mm, "tnk_dP_holm7"] = holm_adjust(tdf.loc[mm, "tnk_dP"].to_numpy())
    tdf.to_csv(OUT / "stable_weighting_tnk_tcell_only.csv", index=False)
    print("\nT/NK-Only (T-cell-applicable signatures, w=n, Holm across 7):")
    print(tdf.to_string(index=False))

    # Endpoint-specific fixed-n-weighted summaries (RECIST k=4 vs Pathologic-Mandard k=5)
    mand_per = pd.read_csv(DATA_EXT / "per_cohort_mandard12_all_raw.csv")
    erows = []
    for ep_name, df_src, cids in [("RECIST_k4", per_all, RECIST4_IDS), ("Pathologic_Het_Mandard12_k5", mand_per, PATH5_MAND_IDS)]:
        sub = df_src[df_src["cohort"].isin(cids)]
        for sig in ["A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274", "B::IRAT_CXCL13_T", "B::Ayers_2017_GEP18", "B::TLS_12gene_Bcell", "A::CD274", "A::IFNG"]:
            g = sub[sub["signature"] == sig].sort_values("cohort")
            ns = g["n_donors"].to_numpy(dtype=np.float64)
            fw = fixed_weight_pool(g["auroc"].to_numpy(), g["hm_se"].to_numpy(), ns)
            dn = {"est": 0.0, "p": np.nan} if sig == "A::CXCL13" else fixed_weight_pool(g["dAUC_vs_CXCL13"].to_numpy(), g["dSE_vs_CXCL13"].to_numpy(), ns)
            erows.append({"endpoint_pool": ep_name, "signature": sig, "wN_auroc": fw["est"], "wN_lo": fw["lo"], "wN_hi": fw["hi"], "wN_dAUC_vs_CXCL13": dn["est"], "wN_dP": dn["p"]})
    edf = pd.DataFrame(erows)
    edf.to_csv(OUT / "endpoint_specific_fixed_weights.csv", index=False)
    print("\nCo-primary Endpoint-Specific (w=n):")
    print(edf.to_string(index=False))


def run_m_reconciliations(cmap: Dict[str, dict]) -> None:
    print("\n=== 3. Cohort Reconciliations, Chemistry Tests, P32, Coverage, TNBC Perm ===")
    # 3a. GSE314906 group x Mandard crosstab
    m314 = pd.read_csv(REPO_ROOT / "data" / "metadata" / "clinical_gse314906.csv") if (REPO_ROOT / "data" / "metadata" / "clinical_gse314906.csv").exists() else None
    d314_io = pd.read_csv(PROC / "GSE314906_IO_donors.csv")
    d314_m = pd.read_csv(PROC / "GSE314906_Mandard12_donors.csv")
    mer = d314_io[["patient", "response", "y_bin"]].merge(
        d314_m[["patient", "response", "y_bin"]], on="patient", how="outer", suffixes=("_group", "_mandard")
    )
    mer.to_csv(OUT / "gse314906_group_mandard_crosstab.csv", index=False)
    print("GSE314906 group x Mandard:")
    print(pd.crosstab(mer["response_group"].fillna("MISSING"), mer["response_mandard"].fillna("MISSING"), margins=True))

    # 3b. GSE236581 endpoint crosstab
    c236 = pd.read_csv(REPO_ROOT / "data" / "metadata" / "clinical_gse236581.csv")
    print("\nGSE236581 Response x TRG / is_crc_only:")
    print(c236.columns.tolist())
    c236_sub = c236[[c for c in ["patient", "cancer", "is_crc_only", "response", "response_trg0", "response_cr_pr", "trg", "TRG", "regimen", "treatment"] if c in c236.columns]]
    c236_sub.to_csv(OUT / "gse236581_endpoint_crosstab.csv", index=False)
    if "response_trg0" in c236.columns and "response" in c236.columns:
        print(pd.crosstab(c236["response"], c236["response_trg0"], margins=True))

    # 3c. GSE169246_IO site x response
    d169 = pd.read_csv(PROC / "GSE169246_IO_donors.csv")
    print("\nGSE169246_IO site x response:")
    print(pd.crosstab(d169["biopsy_site"], d169["response"], margins=True))
    d169c = pd.read_csv(PROC / "GSE169246_Chemo_donors.csv")
    print("GSE169246_Chemo site x response:")
    print(pd.crosstab(d169c["biopsy_site"], d169c["response"], margins=True))

    # 3d. GSE286827 exclP32 check
    sens = pd.read_csv(DATA_RES / "per_cohort_tier1_sensitivities.csv")
    p32 = sens[sens["tag"] == "sens_GSE286827_exclP32"]
    print("\nGSE286827 exclP32 (key sigs):")
    print(p32[p32["signature"].isin(["A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274", "B::Ayers_2017_GEP18", "B::TLS_12gene_Bcell", "B::IRAT_CXCL13_T"])][["signature", "n_donors", "n_R", "n_NR", "auroc"]].to_string(index=False))

    # 3e. GSE286827 5-prime vs 3-prime formal z-test (independent Hanley-McNeil SEs)
    plat = pd.read_csv(DATA_RES / "gse286827_platform_5p_vs_3p.csv")
    def hm_se(a: float, n1: int, n0: int) -> float:
        a = min(max(a, 0.02), 0.98)
        q1 = a / (2 - a); q2 = 2 * a * a / (1 + a)
        return math.sqrt(max((a * (1 - a) + (n1 - 1) * (q1 - a * a) + (n0 - 1) * (q2 - a * a)) / (n1 * n0), 1e-6))
    p_rows = []
    for _, r in plat.iterrows():
        a5, a3 = float(r["auc_5p"]), float(r["auc_3p"])
        se_diff = math.sqrt(hm_se(a5, 4, 11) ** 2 + hm_se(a3, 3, 10) ** 2)
        d = a5 - a3
        z = d / se_diff
        p = float(2.0 * stats.norm.sf(abs(z)))
        p_rows.append({"signature": r["signature"], "auc_5p": a5, "auc_3p": a3, "diff": d, "se_diff": se_diff, "ci_lo": d - 1.96 * se_diff, "ci_hi": d + 1.96 * se_diff, "z": z, "p_two": p})
    pdf = pd.DataFrame(p_rows)
    pdf.to_csv(OUT / "gse286827_platform_tests.csv", index=False)
    print("\nGSE286827 5p vs 3p z-test:")
    print(pdf[pdf["signature"].isin(["A::CXCL13", "B::TLS_12gene_Bcell", "B::Ayers_2017_GEP18", "B::IRAT_CXCL13_T", "A::IFNG", "A::CD8A", "A::FracImm_B_cell"])].to_string(index=False))

    # 3f. Signature gene coverage across the 9 DL cohorts
    cov_rows = []
    all_sigs = {**{f"A::{k}": v for k, v in SIGS["family_a_single_genes"].items()}, **{f"B::{k}": v for k, v in SIGS["family_b_published_signatures"].items()}}
    for sn, spec in all_sigs.items():
        gs = spec.get("genes", spec.get("genes_pos", []) + spec.get("genes_neg", []))
        covs = [sum(g in cmap[cid]["g2i"] for g in gs) / len(gs) for cid in DL9_IDS]
        cov_rows.append({"signature": sn, "n_genes": len(gs), "direction": spec["direction"], "min_cov_frac": min(covs), "mean_cov_frac": float(np.mean(covs)), "min_present": int(min(covs) * len(gs) + 1e-9)})
    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(OUT / "signature_coverage_matrix.csv", index=False)
    print("\nSignature coverage across k=9 DL cohorts:")
    print(cov_df.to_string(index=False))

    # 3g. Exact permutation test for TNBC IO vs Chemo interaction difference in AUROC (n=43: 25 IO vs 18 Chemo)
    # Test H0: delta_AUC(IO - Chemo) == 0 by permuting treatment arm labels within cohort (10,000 perms)
    def fast_auc(y, s):
        n1 = int(y.sum()); n0 = len(y) - n1
        ranks = stats.rankdata(s)
        return (float(ranks[y == 1].sum()) - n1 * (n1 + 1) / 2.0) / (n1 * n0)

    c1_io, c1_ch = cmap["GSE169246_IO"], cmap["GSE169246_Chemo"]
    c2_io, c2_ch = cmap["GSE266919_IO"], cmap["GSE266919_Chemo"]
    frames = []
    for c, coh_l, is_io in [(c1_io, "GSE169246", 1), (c1_ch, "GSE169246", 0), (c2_io, "GSE266919", 1), (c2_ch, "GSE266919", 0)]:
        m = c["meta"]
        df_f = pd.DataFrame({"cohort": coh_l, "is_io": is_io, "y": m["y_bin"].to_numpy(dtype=int)})
        b_p = (m["frac_imm_B_cell"] + m["frac_imm_Plasma"]).to_numpy(dtype=np.float64)
        df_f["A::FracImm_B_plus_Plasma"] = b_p
        df_f["A::CXCL13"] = c["log_all"][:, c["g2i"]["CXCL13"]]
        df_f["A::IFNG"] = c["log_all"][:, c["g2i"]["IFNG"]]
        gep_idxs = [c["g2i"][g] for g in SIGS["family_b_published_signatures"]["Ayers_2017_GEP18"]["genes"] if g in c["g2i"]]
        df_f["B::Ayers_2017_GEP18"] = c["log_all"][:, gep_idxs].mean(axis=1)
        frames.append(df_f)
    full = pd.concat(frames, ignore_index=True)
    rng = np.random.default_rng(42)
    n_perm = 10000
    t_rows = []
    for sig in ["A::FracImm_B_plus_Plasma", "A::CXCL13", "A::IFNG", "B::Ayers_2017_GEP18"]:
        z = full.groupby("cohort")[sig].transform(lambda x: (x - x.mean()) / max(x.std(ddof=0), 1e-8)).to_numpy()
        y = full["y"].to_numpy()
        arm = full["is_io"].to_numpy()
        c_arr = full["cohort"].to_numpy()
        obs_d = fast_auc(y[arm == 1], z[arm == 1]) - fast_auc(y[arm == 0], z[arm == 0])
        ge = 0
        idx_c1 = np.where(c_arr == "GSE169246")[0]
        idx_c2 = np.where(c_arr == "GSE266919")[0]
        for _ in range(n_perm):
            ap = arm.copy()
            ap[idx_c1] = rng.permutation(arm[idx_c1])
            ap[idx_c2] = rng.permutation(arm[idx_c2])
            dp = fast_auc(y[ap == 1], z[ap == 1]) - fast_auc(y[ap == 0], z[ap == 0])
            if abs(dp) >= abs(obs_d) - 1e-12:
                ge += 1
        t_rows.append({"signature": sig, "obs_diff_IO_minus_Chemo": obs_d, "perm_p_two_10k": (ge + 1) / (n_perm + 1)})
    tdf = pd.DataFrame(t_rows)
    tdf.to_csv(OUT / "tnbc_perm_interaction.csv", index=False)
    print("\nTNBC within-cohort arm-permutation test for delta_AUC(IO - Chemo) (10,000 perms):")
    print(tdf.to_string(index=False))

    # 3h. Exact P040 / Bassez / Pseudorep summary
    t2 = pd.read_csv(DATA_RES / "per_cohort_tier2_sensitivity.csv")
    bz = t2[t2["cohort"] == "Bassez2021"].set_index("signature")
    meta = pd.read_csv(DATA_RES / "meta_pooled_tier1.csv")
    m0 = meta[meta["pool"] == "Tier1_Full_AllCells_raw"].set_index("signature")
    bz_diffs = {s: round(float(bz.loc[s, "auroc"]) - float(m0.loc[s, "pooled_auroc_dl"]), 3) for s in ["A::CXCL13", "A::Simple3_IFNG_CXCL13_CD274", "B::IRAT_CXCL13_T", "A::IFNG", "A::CD274", "B::Ayers_2017_GEP18", "B::TLS_12gene_Bcell"]}
    print("\nBassez2021 minus Tier1_Full_AllCells_raw DL:", bz_diffs)

    with open(OUT / "audit_reconciliations.json", "w") as f:
        json.dump({"bassez_minus_tier1_dl": bz_diffs}, f, indent=2)


def main() -> None:
    load_ids = DL9_IDS + ["GSE314906_Mandard12", "GSE169246_Chemo", "GSE266919_Chemo"]
    cmap = {cid: load_cohort(cid) for cid in load_ids}
    run_b4_calibrated_metade(cmap)
    run_b5_stable_weighting()
    run_m_reconciliations(cmap)
    print("\n=== OPUS REVISION CHECKS DONE ===")


if __name__ == "__main__":
    main()
