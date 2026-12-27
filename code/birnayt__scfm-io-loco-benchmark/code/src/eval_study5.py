#!/usr/bin/env python3
"""Study 5 Statistical, ABMIL, Anchor-Stacking, and 4-Regime Leakage Evaluation Engine.

Evaluates all extracted scFMs + classical HVG-PCA baseline against single-gene CXCL13
under exact v1.0.0 donor-level LOCO statistics (w=n, 2,000-resample paired donor
bootstrap delta, Holm-Bonferroni, MDD80, DL sensitivity), plus Gated Attention-MIL
(ABMIL), anchor-stacking (scFM + CXCL13), compartment stratification (AllCells, T_NK,
Myeloid, ImmuneOnly), matched Chemo control IO-specificity, and 4-regime Leakage Ablation.
"""
from __future__ import annotations

import argparse
import json
import math
import time
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")

DL9_IDS = [
    "GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE232240",
    "GSE314906_IO", "GSE235863", "GSE236581", "GSE286827", "GSE246613",
]
DL10_IDS = DL9_IDS + ["GSE120575_Pre"]
RECIST4_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE235863"]
PATH5_MAND_IDS = ["GSE232240", "GSE236581", "GSE286827", "GSE246613", "GSE314906_Mandard12"]
SORTED5_IDS = ["GSE169246_IO", "GSE266919_IO", "GSE123813_BCC", "GSE232240", "GSE235863"]
UNSORTED4_IDS = ["GSE314906_IO", "GSE236581", "GSE286827", "GSE246613"]
CONTROL_IDS = ["GSE169246_Chemo", "GSE266919_Chemo", "GSE314906_seq"]

C_GRID = [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0]

MODEL_SPECS = {
    "cxcl13_single_gene": {"label": "CXCL13 (1 gene)", "params_m": 0.0, "pretrain_cells_m": 0.0},
    "classical_pca": {"label": "Classical HVG+PCA", "params_m": 0.0, "pretrain_cells_m": 0.0},
    "scgpt_human": {"label": "scGPT (whole-human)", "params_m": 51.3, "pretrain_cells_m": 33.0},
    "scgpt_cancer": {"label": "scGPT (pan-cancer)", "params_m": 51.3, "pretrain_cells_m": 5.7},
    "geneformer_v2_cancer": {"label": "Geneformer V2-104M-CLcancer", "params_m": 104.0, "pretrain_cells_m": 104.0},
    "geneformer_v2_316m": {"label": "Geneformer V2-316M", "params_m": 316.0, "pretrain_cells_m": 104.0},
    "transcriptformer": {"label": "TranscriptFormer (tf_sapiens)", "params_m": 368.0, "pretrain_cells_m": 57.0},
    "se600m": {"label": "Arc State SE-600M", "params_m": 600.0, "pretrain_cells_m": 167.0},
}


def fast_auc(y: np.ndarray, s: np.ndarray) -> float:
    y = np.asarray(y, dtype=int)
    s = np.asarray(s, dtype=np.float64)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    n1 = int((y == 1).sum())
    n0 = int((y == 0).sum())
    if n1 == 0 or n0 == 0:
        return float("nan")
    ranks = stats.rankdata(s)
    return float((ranks[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def hm_se(a: float, n1: int, n0: int) -> float:
    floor = 0.5 / (n1 * n0 + 1.0)
    a = min(max(a, floor), 1.0 - floor)
    q1 = a / (2.0 - a)
    q2 = 2.0 * a * a / (1.0 + a)
    var = (a * (1.0 - a) + (n1 - 1) * (q1 - a * a) + (n0 - 1) * (q2 - a * a)) / (n1 * n0)
    return math.sqrt(max(var, 1e-6))


def paired_bootstrap_delta(
    y: np.ndarray, s_cand: np.ndarray, s_ref: np.ndarray, n_boot: int = 2000, seed: int = 42
) -> Tuple[float, float]:
    """Stratified paired donor bootstrap for delta = AUC(cand) - AUC(ref), vectorized exact."""
    y = np.asarray(y, dtype=int)
    s_cand = np.asarray(s_cand, dtype=np.float64)
    s_ref = np.asarray(s_ref, dtype=np.float64)
    pos = np.nonzero(y == 1)[0]
    neg = np.nonzero(y == 0)[0]
    obs = fast_auc(y, s_cand) - fast_auc(y, s_ref)
    n1, n0 = len(pos), len(neg)
    if n1 < 1 or n0 < 1 or not np.isfinite(obs):
        return obs, float("nan")
    rng = np.random.default_rng(seed)
    # Precompute exact pairwise U-comparison matrices (n1 x n0) -> O(1) lookup per bootstrap draw!
    sc_p, sc_n = s_cand[pos], s_cand[neg]
    sr_p, sr_n = s_ref[pos], s_ref[neg]
    u_cand = (sc_p[:, None] > sc_n[None, :]).astype(np.float64) + 0.5 * (sc_p[:, None] == sc_n[None, :])
    u_ref = (sr_p[:, None] > sr_n[None, :]).astype(np.float64) + 0.5 * (sr_p[:, None] == sr_n[None, :])
    u_diff = u_cand - u_ref  # shape (n1, n0)
    # Exact stratified bootstrap: draw n1 positives and n0 negatives with replacement (same rng draw order)
    ip = rng.integers(0, n1, size=(n_boot, n1))
    in_ = rng.integers(0, n0, size=(n_boot, n0))
    # Count frequencies per resample -> exact matrix-vector product (w_pos @ u_diff @ w_neg) / (n1 * n0)
    wp = np.zeros((n_boot, n1), dtype=np.float64)
    wn = np.zeros((n_boot, n0), dtype=np.float64)
    rows = np.arange(n_boot)[:, None]
    np.add.at(wp, (rows, ip), 1.0)
    np.add.at(wn, (rows, in_), 1.0)
    diffs = np.einsum("bi,ij,bj->b", wp, u_diff, wn) / (n1 * n0)
    return float(obs), float(np.std(diffs, ddof=1))


def fixed_weight_pool(vals: np.ndarray, ses: np.ndarray, wts: np.ndarray) -> dict:
    w = np.asarray(wts, dtype=np.float64)
    w = w / w.sum()
    v = np.asarray(vals, dtype=np.float64)
    s = np.asarray(ses, dtype=np.float64)
    est = float(np.sum(w * v))
    se = float(np.sqrt(np.sum((w ** 2) * (s ** 2))))
    p = float(2.0 * stats.norm.sf(abs(est / max(se, 1e-12)))) if se > 0 else 1.0
    return {"est": est, "se": se, "lo": est - 1.96 * se, "hi": est + 1.96 * se, "p": p}


def dl_pool(vals: np.ndarray, ses: np.ndarray) -> dict:
    v = np.asarray(vals, dtype=np.float64)
    vi = np.maximum(np.asarray(ses, dtype=np.float64) ** 2, 1e-6)
    wi = 1.0 / vi
    mu_fe = float(np.sum(wi * v) / np.sum(wi))
    Q = float(np.sum(wi * (v - mu_fe) ** 2))
    df = max(len(v) - 1, 1)
    C_dl = float(np.sum(wi) - np.sum(wi ** 2) / np.sum(wi))
    tau2 = max(0.0, (Q - df) / max(C_dl, 1e-12))
    w_re = 1.0 / (vi + tau2)
    est = float(np.sum(w_re * v) / np.sum(w_re))
    se = float(math.sqrt(1.0 / np.sum(w_re)))
    I2 = max(0.0, (Q - df) / max(Q, 1e-12)) * 100.0 if Q > 0 else 0.0
    return {"est": est, "se": se, "lo": est - 1.96 * se, "hi": est + 1.96 * se, "I2": I2}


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


def cohort_balanced_weights(cohorts: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Equal total weight per cohort, class-balanced within each cohort (exact v1.0.0)."""
    w = np.zeros(len(y), dtype=np.float64)
    uniq = np.unique(cohorts)
    for c in uniq:
        m = cohorts == c
        for cls in (0, 1):
            mc = m & (y == cls)
            n = int(mc.sum())
            if n > 0:
                w[mc] = 0.5 / (len(uniq) * n)
    return w * len(y)


def sanitize_features(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=np.float64)
    return np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)


def fit_predict_zero_shot_proto(X_tr: np.ndarray, y_tr: np.ndarray, c_tr: np.ndarray, X_te: np.ndarray) -> np.ndarray:
    """Strictly inductive cosine prototype score fitted only on training cohorts."""
    X_tr, X_te = sanitize_features(X_tr), sanitize_features(X_te)
    sc = StandardScaler().fit(X_tr)
    Z_tr = sc.transform(X_tr)
    Z_te = sc.transform(X_te)
    w = cohort_balanced_weights(c_tr, y_tr)
    pos = y_tr == 1
    neg = y_tr == 0
    mu_pos = np.average(Z_tr[pos], axis=0, weights=w[pos])
    mu_neg = np.average(Z_tr[neg], axis=0, weights=w[neg])
    mu_pos /= max(np.linalg.norm(mu_pos), 1e-12)
    mu_neg /= max(np.linalg.norm(mu_neg), 1e-12)
    Z_te_n = Z_te / np.maximum(np.linalg.norm(Z_te, axis=1, keepdims=True), 1e-12)
    return (Z_te_n @ mu_pos) - (Z_te_n @ mu_neg)


def fit_predict_l2_inner_loco(
    X_tr: np.ndarray, y_tr: np.ndarray, c_tr: np.ndarray, X_te: np.ndarray
) -> Tuple[np.ndarray, float]:
    """Strictly inductive L2 logistic regression with inner-LOCO C selection (pre-scaled folds)."""
    X_tr, X_te = sanitize_features(X_tr), sanitize_features(X_te)
    uniq_tr = sorted(np.unique(c_tr).tolist())
    # Pre-scale each inner fold once (6x speedup over scaling inside C loop, 100% identical!)
    folds = []
    for hold in uniq_tr:
        im = c_tr == hold
        if len(np.unique(y_tr[im])) < 2:
            continue
        sc_i = StandardScaler().fit(X_tr[~im])
        folds.append((
            sc_i.transform(X_tr[~im]),
            y_tr[~im],
            cohort_balanced_weights(c_tr[~im], y_tr[~im]),
            sc_i.transform(X_tr[im]),
            y_tr[im],
            int(im.sum()),
        ))
    best_c, best_auc = 0.01, -1.0
    for C in C_GRID:
        inner_aucs, inner_ns = [], []
        for Ztr, ytr, wtr, Zva, yva, nv in folds:
            clf = LogisticRegression(C=C, max_iter=300, solver="lbfgs")
            clf.fit(Ztr, ytr, sample_weight=wtr)
            preds = clf.decision_function(Zva)
            inner_aucs.append(fast_auc(yva, preds))
            inner_ns.append(nv)
        if inner_aucs:
            score = float(np.average(inner_aucs, weights=inner_ns))
            if score > best_auc:
                best_auc = score
                best_c = C

    sc = StandardScaler().fit(X_tr)
    w = cohort_balanced_weights(c_tr, y_tr)
    clf = LogisticRegression(C=best_c, max_iter=500, solver="lbfgs")
    clf.fit(sc.transform(X_tr), y_tr, sample_weight=w)
    return clf.decision_function(sc.transform(X_te)), best_c


def fit_predict_anchor_convex(
    cx_tr: np.ndarray,
    scfm_tr_oof: np.ndarray,
    y_tr: np.ndarray,
    c_tr: np.ndarray,
    cx_te: np.ndarray,
    scfm_te: np.ndarray,
) -> np.ndarray:
    """Convex unpenalized-CXCL13 + L2-penalized scFM residual score (exact v1.0.0)."""
    cx_mu, cx_sd = float(np.mean(cx_tr)), max(float(np.std(cx_tr, ddof=0)), 1e-8)
    s_mu, s_sd = float(np.mean(scfm_tr_oof)), max(float(np.std(scfm_tr_oof, ddof=0)), 1e-8)
    Z_tr = np.column_stack([(cx_tr - cx_mu) / cx_sd, (scfm_tr_oof - s_mu) / s_sd])
    Z_te = np.column_stack([(cx_te - cx_mu) / cx_sd, (scfm_te - s_mu) / s_sd])
    w = cohort_balanced_weights(c_tr, y_tr)
    c_grid = [0.0005, 0.005, 0.02, 0.1, 1.0]
    uniq_tr = sorted(np.unique(c_tr).tolist())

    def fit_anchor(Z, yy, ww, C_res):
        lam = 1.0 / max(C_res, 1e-9)
        def loss_grad(theta):
            b0, b1, b2 = theta
            logits = np.clip(b0 + b1 * Z[:, 0] + b2 * Z[:, 1], -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-logits))
            nll = -np.sum(ww * (yy * np.log(np.clip(p, 1e-12, 1.0)) + (1 - yy) * np.log(np.clip(1 - p, 1e-12, 1.0))))
            reg = 0.5 * lam * (b2 ** 2)
            diff = ww * (p - yy)
            g = np.array([diff.sum(), (diff * Z[:, 0]).sum(), (diff * Z[:, 1]).sum() + lam * b2])
            return float(nll + reg), g
        res = optimize.minimize(loss_grad, np.array([0.0, 1.0, 0.0]), jac=True, method="L-BFGS-B")
        return res.x

    best_c, best_auc = 0.02, -1.0
    for Cr in c_grid:
        aucs, ns = [], []
        for hold in uniq_tr:
            im = c_tr == hold
            if len(np.unique(y_tr[im])) < 2:
                continue
            th = fit_anchor(Z_tr[~im], y_tr[~im], cohort_balanced_weights(c_tr[~im], y_tr[~im]), Cr)
            pr = th[0] + th[1] * Z_tr[im, 0] + th[2] * Z_tr[im, 1]
            aucs.append(fast_auc(y_tr[im], pr))
            ns.append(int(im.sum()))
        if aucs:
            sc_a = float(np.average(aucs, weights=ns))
            if sc_a > best_auc:
                best_auc = sc_a
                best_c = Cr

    th = fit_anchor(Z_tr, y_tr, w, best_c)
    return th[0] + th[1] * Z_te[:, 0] + th[2] * Z_te[:, 1]


def load_pseudobulk_and_cxcl13(pb_dir: Path, ref_df: pd.DataFrame, base_cohorts: List[str]) -> dict:
    """Load donor pseudobulks + compute exact CXCL13 log1p(CP10k) across compartments + derived subsets."""
    pb_data: Dict[str, dict] = {}
    for cid in base_cohorts:
        p = pb_dir / f"{cid}_pseudobulk.npz"
        if not p.exists():
            continue
        z = np.load(p, allow_pickle=True)
        donors = [str(x) for x in z["donors"]]
        genes = [str(x) for x in z["genes"]]
        g2i = {g: i for i, g in enumerate(genes)}
        y_bin = z["y_bin"].astype(int)
        entry = {"donors": donors, "genes": genes, "g2i": g2i, "y_bin": y_bin, "cxcl13": {}, "log_pb": {}}
        for comp in ("all", "imm", "tnk", "myel"):
            mat = z[f"pb_{comp}"].astype(np.float64)
            cp = mat / np.maximum(mat.sum(axis=1, keepdims=True), 1e-12) * 1e4
            logm = np.log1p(cp)
            entry["log_pb"][comp] = logm
            if "CXCL13" in g2i:
                entry["cxcl13"][comp] = logm[:, g2i["CXCL13"]]
            else:
                entry["cxcl13"][comp] = np.zeros(len(donors), dtype=np.float64)
        pb_data[cid] = entry

    # Derive exact v1.0.0 sensitivity subsets from base cohorts without re-extracting!
    derived_map = [
        ("GSE314906_Mandard12", "GSE314906_IO"),
        ("GSE266919_IO_shrink0", "GSE266919_IO"),
        ("GSE246613_RCB01", "GSE246613"),
        ("GSE123813_BCC_Immune8", "GSE123813_BCC"),
    ]
    for derived_cid, base_cid in derived_map:
        if base_cid not in pb_data:
            continue
        sub_ref = ref_df[ref_df["cohort_id"] == derived_cid].copy()
        if sub_ref.empty:
            continue
        base = pb_data[base_cid]
        d2i = {d: i for i, d in enumerate(base["donors"])}
        keep_donors, keep_idx, keep_y = [], [], []
        for _, row in sub_ref.iterrows():
            d = str(row["patient"])
            if d in d2i:
                keep_donors.append(d)
                keep_idx.append(d2i[d])
                keep_y.append(int(row["y_bin"]))
        idx_arr = np.array(keep_idx, dtype=int)
        entry = {
            "donors": keep_donors,
            "genes": base["genes"],
            "g2i": base["g2i"],
            "y_bin": np.array(keep_y, dtype=int),
            "base_cid": base_cid,
            "base_idx": idx_arr,
            "cxcl13": {c: base["cxcl13"][c][idx_arr] for c in ("all", "imm", "tnk", "myel")},
            "log_pb": {c: base["log_pb"][c][idx_arr] for c in ("all", "imm", "tnk", "myel")},
        }
        pb_data[derived_cid] = entry
    return pb_data


def load_model_donor_summaries(emb_dir: Path, model_name: str, pb_data: dict) -> Dict[str, dict]:
    """Load donor summaries for base cohorts and construct exact derived subsets."""
    mdir = emb_dir / model_name
    out: Dict[str, dict] = {}
    for cid, pbd in pb_data.items():
        if "base_cid" in pbd:
            continue
        p = mdir / f"{cid}_donor_summary.npz"
        if not p.exists():
            continue
        z = np.load(p, allow_pickle=True)
        donors = [str(x) for x in z["donors"]]
        # Align exact donor order to pb_data[cid]["donors"]
        d2i = {d: i for i, d in enumerate(donors)}
        idx = np.array([d2i[d] for d in pbd["donors"]], dtype=int)
        d_entry = {"donors": pbd["donors"], "y_bin": pbd["y_bin"]}
        for k in z.files:
            if k in ("donors", "y_bin", "response"):
                continue
            d_entry[k] = z[k][idx]
        out[cid] = d_entry

    # Derived subsets
    for cid, pbd in pb_data.items():
        if "base_cid" not in pbd:
            continue
        bc = pbd["base_cid"]
        if bc not in out:
            continue
        idx = pbd["base_idx"]
        d_entry = {"donors": pbd["donors"], "y_bin": pbd["y_bin"]}
        for k, v in out[bc].items():
            if k in ("donors", "y_bin"):
                continue
            d_entry[k] = v[idx]
        out[cid] = d_entry
    return out


def run_inductive_pb_pca_loco(pb_data: dict, pool_ids: List[str], comp: str = "all") -> Dict[str, np.ndarray]:
    """True zero-leakage classical baseline: HVG(2000) + PCA + L2 fitted strictly inside LOCO train cohorts."""
    avail = [c for c in pool_ids if c in pb_data]
    shared = sorted(set.intersection(*[set(pb_data[c]["genes"]) for c in avail]))
    X_by_c = {}
    for c in avail:
        idxs = [pb_data[c]["g2i"][g] for g in shared]
        X_by_c[c] = pb_data[c]["log_pb"][comp][:, idxs]

    preds = {}
    for test_c in avail:
        tr_cs = [c for c in avail if c != test_c]
        X_tr = np.vstack([X_by_c[c] for c in tr_cs])
        y_tr = np.concatenate([pb_data[c]["y_bin"] for c in tr_cs])
        c_tr = np.concatenate([[c] * len(pb_data[c]["y_bin"]) for c in tr_cs])
        X_te = X_by_c[test_c]

        # Select top 2000 HVGs strictly on training cohorts
        var = X_tr.var(axis=0)
        hvg = np.argsort(-var)[: min(2000, X_tr.shape[1])]
        sc = StandardScaler().fit(X_tr[:, hvg])
        Z_tr = sc.transform(X_tr[:, hvg])
        Z_te = sc.transform(X_te[:, hvg])
        n_comp = min(64, Z_tr.shape[0] - 2, Z_tr.shape[1])
        pca = PCA(n_components=n_comp, random_state=42).fit(Z_tr)
        P_tr = pca.transform(Z_tr)
        P_te = pca.transform(Z_te)
        pr, _ = fit_predict_l2_inner_loco(P_tr, y_tr, c_tr, P_te)
        preds[test_c] = pr
    return preds


def run_loco_probe_suite(
    summaries: Dict[str, dict],
    pb_data: dict,
    pool_ids: List[str],
    comp: str = "all",
    do_anchor: bool = True,
) -> Dict[str, Dict[str, np.ndarray]]:
    """Run ZeroShot_Proto, LP_Mean_L2, LP_Median_L2, LP_MeanStd_L2, and Anchor_Stacking strictly LOCO."""
    avail = [c for c in pool_ids if c in summaries]
    out: Dict[str, Dict[str, np.ndarray]] = {
        "ZeroShot_Proto": {},
        "LP_Mean_L2": {},
        "LP_Median_L2": {},
        "LP_MeanStd_L2": {},
    }
    if do_anchor:
        out["Anchor_Convex"] = {}
        out["Anchor_Blend50"] = {}

    def get_feat(cid: str, kind: str) -> np.ndarray:
        s = summaries[cid]
        if kind == "mean":
            return sanitize_features(s[f"{comp}_mean"])
        if kind == "median":
            return sanitize_features(s[f"{comp}_median"])
        if kind == "mean_std":
            return np.hstack([sanitize_features(s[f"{comp}_mean"]), sanitize_features(s[f"{comp}_std"])])
        raise ValueError(kind)

    # First run primary LOCO probes
    for test_c in avail:
        tr_cs = [c for c in avail if c != test_c]
        y_tr = np.concatenate([summaries[c]["y_bin"] for c in tr_cs])
        c_tr = np.concatenate([[c] * len(summaries[c]["y_bin"]) for c in tr_cs])

        X_tr_m = np.vstack([get_feat(c, "mean") for c in tr_cs])
        X_te_m = get_feat(test_c, "mean")
        out["ZeroShot_Proto"][test_c] = fit_predict_zero_shot_proto(X_tr_m, y_tr, c_tr, X_te_m)
        pr_m, _ = fit_predict_l2_inner_loco(X_tr_m, y_tr, c_tr, X_te_m)
        out["LP_Mean_L2"][test_c] = pr_m

        X_tr_med = np.vstack([get_feat(c, "median") for c in tr_cs])
        X_te_med = get_feat(test_c, "median")
        pr_med, _ = fit_predict_l2_inner_loco(X_tr_med, y_tr, c_tr, X_te_med)
        out["LP_Median_L2"][test_c] = pr_med

        X_tr_ms = np.vstack([get_feat(c, "mean_std") for c in tr_cs])
        X_te_ms = get_feat(test_c, "mean_std")
        pr_ms, _ = fit_predict_l2_inner_loco(X_tr_ms, y_tr, c_tr, X_te_ms)
        out["LP_MeanStd_L2"][test_c] = pr_ms

    # Strictly nested OOF anchor-stacking (zero leakage!)
    if do_anchor:
        for test_c in avail:
            tr_cs = [c for c in avail if c != test_c]
            y_tr = np.concatenate([summaries[c]["y_bin"] for c in tr_cs])
            c_tr = np.concatenate([[c] * len(summaries[c]["y_bin"]) for c in tr_cs])
            cx_tr = np.concatenate([pb_data[c]["cxcl13"][comp] for c in tr_cs])
            cx_te = pb_data[test_c]["cxcl13"][comp]

            # Build nested inner-LOCO scFM predictions strictly within training cohorts
            oof_tr = np.zeros(len(y_tr), dtype=np.float64)
            offset = 0
            for hold_c in tr_cs:
                n_h = len(summaries[hold_c]["y_bin"])
                inner_tr = [c for c in tr_cs if c != hold_c]
                Xi = np.vstack([get_feat(c, "mean") for c in inner_tr])
                yi = np.concatenate([summaries[c]["y_bin"] for c in inner_tr])
                ci = np.concatenate([[c] * len(summaries[c]["y_bin"]) for c in inner_tr])
                Xh = get_feat(hold_c, "mean")
                pr_h, _ = fit_predict_l2_inner_loco(Xi, yi, ci, Xh)
                oof_tr[offset : offset + n_h] = pr_h
                offset += n_h

            scfm_te = out["LP_Mean_L2"][test_c]
            out["Anchor_Convex"][test_c] = fit_predict_anchor_convex(cx_tr, oof_tr, y_tr, c_tr, cx_te, scfm_te)

            # Simple 50/50 z-blend using strictly training stats
            cx_z_te = (cx_te - cx_tr.mean()) / max(cx_tr.std(ddof=0), 1e-8)
            s_z_te = (scfm_te - oof_tr.mean()) / max(oof_tr.std(ddof=0), 1e-8)
            out["Anchor_Blend50"][test_c] = 0.5 * cx_z_te + 0.5 * s_z_te
    return out


def build_donor_bags(
    emb_dir: Path, pb_dir: Path, model_name: str, pb_data: dict, cohort_ids: List[str], comp: str = "all"
) -> Tuple[Dict[str, List[np.ndarray]], Dict[str, np.ndarray]]:
    """Load cell embeddings in fp16 and slice per-donor bags for ABMIL."""
    bags: Dict[str, List[np.ndarray]] = {}
    ys: Dict[str, np.ndarray] = {}
    for cid in cohort_ids:
        base_cid = pb_data[cid].get("base_cid", cid)
        fp16 = emb_dir / model_name / f"{base_cid}_cell_emb.fp16.npy"
        obs_p = pb_dir / f"{base_cid}_cell_obs.npz"
        if not fp16.exists() or not obs_p.exists():
            continue
        E = np.load(fp16, mmap_mode="r")
        obs = np.load(obs_p, allow_pickle=True)
        pats = obs["patient"].astype(str)
        lin = obs["broad_lineage"].astype(str)
        imm = obs["is_immune"].astype(bool)
        if comp == "all":
            cmask = np.ones(len(pats), dtype=bool)
        elif comp == "tnk":
            cmask = lin == "T_NK"
        elif comp == "myel":
            cmask = lin == "Myeloid"
        elif comp == "imm":
            cmask = imm
        else:
            raise ValueError(comp)

        c_bags = []
        for d in pb_data[cid]["donors"]:
            idx = np.nonzero(cmask & (pats == d))[0]
            if len(idx) == 0:
                c_bags.append(np.zeros((0, E.shape[1]), dtype=np.float16))
            elif len(idx) > 4096:
                # Deterministic uniform stride cap at 4096 cells/donor for fast GPU ABMIL
                sel = idx[np.linspace(0, len(idx) - 1, 4096, dtype=int)]
                c_bags.append(np.asarray(E[sel], dtype=np.float16))
            else:
                c_bags.append(np.asarray(E[idx], dtype=np.float16))
        bags[cid] = c_bags
        ys[cid] = pb_data[cid]["y_bin"]
    return bags, ys


def train_eval_abmil_loco(
    bags: Dict[str, List[np.ndarray]],
    ys: Dict[str, np.ndarray],
    cohort_ids: List[str],
    seeds: List[int] = [0, 1, 2],
    max_bag_train: int = 1024,
    epochs: int = 25,
) -> Dict[str, np.ndarray]:
    """Gated Attention-MIL (Ilse et al. 2018) trained strictly on LOCO train cohorts."""
    import torch
    import torch.nn as nn

    device = torch.device("cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu"))

    class GatedABMIL(nn.Module):
        def __init__(self, d_in: int, d_hid: int = 128):
            super().__init__()
            self.proj = nn.Sequential(nn.Linear(d_in, d_hid), nn.LayerNorm(d_hid), nn.GELU(), nn.Dropout(0.25))
            self.att_V = nn.Linear(d_hid, 64)
            self.att_U = nn.Linear(d_hid, 64)
            self.att_w = nn.Linear(64, 1)
            self.head = nn.Linear(d_hid, 1)

        def forward(self, x: torch.Tensor) -> torch.Tensor:
            h = self.proj(x)
            a = self.att_w(torch.tanh(self.att_V(h)) * torch.sigmoid(self.att_U(h)))
            w = torch.softmax(a, dim=0)
            z = (w * h).sum(dim=0)
            return self.head(z).squeeze(-1)

    avail = [c for c in cohort_ids if c in bags]
    preds_out: Dict[str, np.ndarray] = {}
    if not avail:
        return preds_out
    d_in = next(b.shape[1] for c in avail for b in bags[c] if b.shape[1] > 0)

    for test_c in avail:
        tr_cohorts = [c for c in avail if c != test_c]
        tr_sample = []
        for c in tr_cohorts:
            for b in bags[c]:
                if len(b) > 0:
                    step = max(1, len(b) // 64)
                    tr_sample.append(b[::step].astype(np.float32))
        cat = np.vstack(tr_sample)
        mu = cat.mean(axis=0, keepdims=True)
        sd = np.maximum(cat.std(axis=0, keepdims=True), 1e-6)

        tr_items = []
        for c in tr_cohorts:
            yc = ys[c]
            n1 = max(int((yc == 1).sum()), 1)
            n0 = max(int((yc == 0).sum()), 1)
            for bi, b in enumerate(bags[c]):
                if len(b) == 0:
                    continue
                wt = (0.5 / (len(tr_cohorts) * (n1 if yc[bi] == 1 else n0))) * 100.0
                # Pre-upload normalized float16/float32 tensors to GPU for blazing fast epochs!
                b_norm = torch.from_numpy((b.astype(np.float32) - mu) / sd).to(device)
                tr_items.append((b_norm, float(yc[bi]), wt))

        te_tensors = []
        for b_raw in bags[test_c]:
            if len(b_raw) == 0:
                te_tensors.append(None)
            else:
                te_tensors.append(torch.from_numpy((b_raw.astype(np.float32) - mu) / sd).to(device))

        seed_preds = []
        for sd_i in seeds:
            torch.manual_seed(sd_i)
            rng = np.random.default_rng(sd_i)
            net = GatedABMIL(d_in=d_in, d_hid=128).to(device)
            opt = torch.optim.AdamW(net.parameters(), lr=3e-4, weight_decay=1e-2)
            net.train()
            for ep in range(epochs):
                order = rng.permutation(len(tr_items))
                opt.zero_grad()
                for step_i, idx in enumerate(order):
                    x_full, y_val, wt = tr_items[idx]
                    if x_full.shape[0] > max_bag_train:
                        sel = torch.randperm(x_full.shape[0], device=device)[:max_bag_train]
                        x = x_full[sel]
                    else:
                        x = x_full
                    logit = net(x)
                    target = torch.tensor(y_val, dtype=torch.float32, device=device)
                    loss = nn.functional.binary_cross_entropy_with_logits(logit, target) * wt
                    (loss / 8.0).backward()
                    if (step_i + 1) % 8 == 0 or (step_i + 1) == len(order):
                        torch.nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                        opt.step()
                        opt.zero_grad()

            net.eval()
            te_scores = np.zeros(len(te_tensors), dtype=np.float64)
            with torch.no_grad():
                for bi, x in enumerate(te_tensors):
                    if x is None:
                        te_scores[bi] = 0.0
                    else:
                        te_scores[bi] = float(net(x).cpu().item())
            seed_preds.append(te_scores)
        preds_out[test_c] = np.mean(seed_preds, axis=0)
        del tr_items, te_tensors
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    return preds_out


def summarize_pool(
    per_cohort_scores: Dict[str, np.ndarray],
    pb_data: dict,
    pool_ids: List[str],
    comp: str,
    model_name: str,
    probe_name: str,
    pool_name: str,
) -> dict:
    aucs, ses, ns, dvals, dses = [], [], [], [], []
    per_coh = {}
    for cid in pool_ids:
        if cid not in per_cohort_scores:
            continue
        y = pb_data[cid]["y_bin"]
        s = np.asarray(per_cohort_scores[cid], dtype=np.float64)
        cx = pb_data[cid]["cxcl13"][comp]
        n1, n0 = int((y == 1).sum()), int((y == 0).sum())
        a = fast_auc(y, s)
        se = hm_se(a, n1, n0)
        d, dse = paired_bootstrap_delta(y, s, cx, n_boot=2000, seed=42)
        aucs.append(a); ses.append(se); ns.append(len(y))
        dvals.append(d); dses.append(dse)
        per_coh[cid] = {"n": len(y), "auroc": round(a, 4), "dAUC_vs_CXCL13": round(d, 4)}

    aucs_a, ses_a, ns_a = np.array(aucs), np.array(ses), np.array(ns, dtype=np.float64)
    fw = fixed_weight_pool(aucs_a, ses_a, ns_a)
    dl = dl_pool(aucs_a, ses_a)
    dw = fixed_weight_pool(np.array(dvals), np.array(dses), ns_a)
    mdd80 = 2.8016 * dw["se"]
    return {
        "pool": pool_name,
        "compartment": comp,
        "model": model_name,
        "probe": probe_name,
        "k": len(aucs),
        "n_donors": int(ns_a.sum()),
        "wN_auroc": round(fw["est"], 4),
        "wN_lo": round(fw["lo"], 4),
        "wN_hi": round(fw["hi"], 4),
        "unw_auroc": round(float(np.mean(aucs_a)), 4),
        "dl_auroc": round(dl["est"], 4),
        "dl_I2": round(dl["I2"], 1),
        "wN_dAUC_vs_CXCL13": round(dw["est"], 4),
        "wN_dLO": round(dw["lo"], 4),
        "wN_dHI": round(dw["hi"], 4),
        "wN_dSE": round(dw["se"], 4),
        "wN_dP": dw["p"],
        "wN_MDD80": round(mdd80, 4),
        "per_cohort": per_coh,
    }


def run_leakage_ablation(
    emb_dir: Path,
    pb_dir: Path,
    model_name: str,
    summaries: Dict[str, dict],
    pb_data: dict,
    cohort_ids: List[str],
    loco_wN: float,
    loco_per_cohort: Dict[str, float],
) -> dict:
    """4-Regime Leakage Ablation on EXACT same embeddings across DL9."""
    avail = [c for c in cohort_ids if c in summaries]

    # Regime A: Cell-level random 80/20 split (donor leakage / pseudoreplication)
    regA_cell_aucs, regA_donor_aucs, regA_ns = [], [], []
    regA_per_coh = {}
    # Regime B: Intra-cohort donor-stratified repeated 5-fold CV (Roman/Elmarakeby 2025 regime)
    regB_aucs, regB_ns = [], []
    regB_per_coh = {}

    for cid in avail:
        summ = summaries[cid]
        X_d = sanitize_features(summ["all_mean"])
        y_d = summ["y_bin"]
        n_pos, n_neg = int((y_d == 1).sum()), int((y_d == 0).sum())
        n_splits = min(5, n_pos, n_neg)
        if n_splits >= 2:
            rskf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=5, random_state=42)
            rep_aucs = []
            oof_buf = np.zeros((5, len(y_d)), dtype=np.float64)
            for fold_i, (tr, te) in enumerate(rskf.split(X_d, y_d)):
                rep = fold_i // n_splits
                sc = StandardScaler().fit(X_d[tr])
                clf = LogisticRegression(C=0.05, class_weight="balanced", max_iter=500)
                clf.fit(sc.transform(X_d[tr]), y_d[tr])
                oof_buf[rep, te] = clf.decision_function(sc.transform(X_d[te]))
            for rep in range(5):
                rep_aucs.append(fast_auc(y_d, oof_buf[rep]))
            b_auc = float(np.mean(rep_aucs))
            regB_aucs.append(b_auc)
            regB_ns.append(len(y_d))
            regB_per_coh[cid] = round(b_auc, 4)

        fp16 = emb_dir / model_name / f"{cid}_cell_emb.fp16.npy"
        obs_p = pb_dir / f"{cid}_cell_obs.npz"
        if fp16.exists() and obs_p.exists():
            E = np.load(fp16, mmap_mode="r")
            obs = np.load(obs_p, allow_pickle=True)
            cy = obs["y_bin"].astype(int)
            cp = obs["patient"].astype(str)
            rng = np.random.default_rng(42)
            if len(cy) > 15000:
                idx = rng.choice(len(cy), size=15000, replace=False)
                Ec = sanitize_features(np.asarray(E[idx], dtype=np.float32))
                yc = cy[idx]
                pc = cp[idx]
            else:
                Ec = sanitize_features(np.asarray(E, dtype=np.float32))
                yc = cy
                pc = cp
            sss = StratifiedShuffleSplit(n_splits=1, test_size=0.2, random_state=42)
            tr, te = next(sss.split(Ec, yc))
            sc = StandardScaler().fit(Ec[tr])
            clf = LogisticRegression(C=0.1, class_weight="balanced", max_iter=200)
            clf.fit(sc.transform(Ec[tr]), yc[tr])
            pr_te = clf.decision_function(sc.transform(Ec[te]))
            c_auc = fast_auc(yc[te], pr_te)
            # Also donor-aggregated score on the 20% leaked test cells!
            d_scores, d_ys = [], []
            for d in np.unique(pc[te]):
                dm = pc[te] == d
                d_scores.append(float(np.mean(pr_te[dm])))
                d_ys.append(int(yc[te][dm][0]))
            da_auc = fast_auc(np.array(d_ys), np.array(d_scores))
            regA_cell_aucs.append(c_auc)
            regA_donor_aucs.append(da_auc)
            regA_ns.append(len(y_d))
            regA_per_coh[cid] = {"cell_auroc": round(c_auc, 4), "donor_agg_leaked_auroc": round(da_auc, 4)}

    # Regime C1: Pooled mixed-cohort 5-fold donor CV (no cohort holdout, sorted+unsorted mixed!)
    X_all = np.vstack([sanitize_features(summaries[c]["all_mean"]) for c in avail])
    y_all = np.concatenate([summaries[c]["y_bin"] for c in avail])
    c_all = np.concatenate([[c] * len(summaries[c]["y_bin"]) for c in avail])
    rskf_c = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
    c1_pooled_aucs, c1_within_wN = [], []
    oof_c = np.zeros((5, len(y_all)), dtype=np.float64)
    for fold_i, (tr, te) in enumerate(rskf_c.split(X_all, y_all)):
        rep = fold_i // 5
        sc = StandardScaler().fit(X_all[tr])
        clf = LogisticRegression(C=0.05, class_weight="balanced", max_iter=500)
        clf.fit(sc.transform(X_all[tr]), y_all[tr])
        oof_c[rep, te] = clf.decision_function(sc.transform(X_all[te]))
    for rep in range(5):
        c1_pooled_aucs.append(fast_auc(y_all, oof_c[rep]))
        wc_aucs, wc_ns = [], []
        for cid in avail:
            m = c_all == cid
            wc_aucs.append(fast_auc(y_all[m], oof_c[rep, m]))
            wc_ns.append(int(m.sum()))
        c1_within_wN.append(float(np.average(wc_aucs, weights=wc_ns)))

    regA_cell_wN = round(float(np.average(regA_cell_aucs, weights=regA_ns)), 4) if regA_cell_aucs else None
    regA_donor_wN = round(float(np.average(regA_donor_aucs, weights=regA_ns)), 4) if regA_donor_aucs else None
    regB_wN = round(float(np.average(regB_aucs, weights=regB_ns)), 4) if regB_aucs else None
    regC_pooled_global = round(float(np.mean(c1_pooled_aucs)), 4)
    regC_pooled_within_wN = round(float(np.mean(c1_within_wN)), 4)

    return {
        "model": model_name,
        "regime_A_cell_random_cell_wN": regA_cell_wN,
        "regime_A_cell_random_donor_wN": regA_donor_wN,
        "regime_B_intra_donor_cv_wN": regB_wN,
        "regime_C_pooled_mixed_global_auroc": regC_pooled_global,
        "regime_C_pooled_mixed_within_wN": regC_pooled_within_wN,
        "regime_D_strict_loco_wN": round(loco_wN, 4),
        "inflation_A_cell_minus_D": round(regA_cell_wN - loco_wN, 4) if regA_cell_wN is not None else None,
        "inflation_A_donor_minus_D": round(regA_donor_wN - loco_wN, 4) if regA_donor_wN is not None else None,
        "inflation_B_minus_D": round(regB_wN - loco_wN, 4) if regB_wN is not None else None,
        "inflation_C_global_minus_D": round(regC_pooled_global - loco_wN, 4),
        "per_cohort_A": regA_per_coh,
        "per_cohort_B": regB_per_coh,
        "per_cohort_D": loco_per_cohort,
    }


def eval_matched_controls(
    summaries: Dict[str, dict], pb_data: dict, train_ids: List[str], comp: str = "all"
) -> List[dict]:
    """Train on all IO cohorts (DL9) and test on matched Chemo-only / sequential arms (IO specificity)."""
    avail_tr = [c for c in train_ids if c in summaries]
    X_tr = np.vstack([sanitize_features(summaries[c][f"{comp}_mean"]) for c in avail_tr])
    y_tr = np.concatenate([summaries[c]["y_bin"] for c in avail_tr])
    c_tr = np.concatenate([[c] * len(summaries[c]["y_bin"]) for c in avail_tr])
    rows = []
    for ctrl in CONTROL_IDS:
        if ctrl not in summaries:
            continue
        X_te = sanitize_features(summaries[ctrl][f"{comp}_mean"])
        y_te = summaries[ctrl]["y_bin"]
        pr, best_c = fit_predict_l2_inner_loco(X_tr, y_tr, c_tr, X_te)
        cx_auc = fast_auc(y_te, pb_data[ctrl]["cxcl13"][comp])
        rows.append({
            "control_cohort": ctrl,
            "compartment": comp,
            "n_donors": len(y_te),
            "model_auroc": round(fast_auc(y_te, pr), 4),
            "cxcl13_auroc": round(cx_auc, 4),
            "best_C": best_c,
        })
    return rows


def collect_efficiency_stats(emb_dir: Path, models: List[str], cohorts: List[str], gpu_hourly_usd: float = 0.671) -> List[dict]:
    rows = []
    for m in models:
        spec = MODEL_SPECS.get(m, {"label": m, "params_m": None, "pretrain_cells_m": None})
        total_cells, total_wall, peak_vram, covs, fids = 0, 0.0, 0.0, [], []
        cx_ok = True
        emb_dim = None
        for cid in cohorts:
            mp = emb_dir / m / f"{cid}_meta.json"
            if not mp.exists():
                continue
            with open(mp) as f:
                meta = json.load(f)
            total_cells += int(meta.get("n_cells", 0))
            total_wall += float(meta.get("wall_sec", 0.0))
            peak_vram = max(peak_vram, float(meta.get("peak_vram_gb", 0.0)))
            if "vocab_coverage_frac" in meta:
                covs.append(float(meta["vocab_coverage_frac"]))
            if "cxcl13_in_vocab" in meta:
                cx_ok = cx_ok and bool(meta["cxcl13_in_vocab"])
            if meta.get("fp32_vs_bf16") and "cos_mean" in meta["fp32_vs_bf16"]:
                fids.append(float(meta["fp32_vs_bf16"]["cos_mean"]))
            emb_dim = meta.get("emb_dim", emb_dim)
        gpu_hrs = total_wall / 3600.0
        rows.append({
            "model": m,
            "label": spec["label"],
            "params_M": spec["params_m"],
            "pretrain_cells_M": spec["pretrain_cells_m"],
            "emb_dim": emb_dim,
            "total_cells_extracted": total_cells,
            "mean_vocab_cov": round(float(np.mean(covs)), 4) if covs else None,
            "cxcl13_in_vocab": cx_ok,
            "wall_sec": round(total_wall, 1),
            "gpu_hours": round(gpu_hrs, 4),
            "mean_cells_per_sec": round(total_cells / max(total_wall, 1e-3), 1) if total_wall > 0 else None,
            "peak_vram_gb": round(peak_vram, 2),
            "fp32_bf16_cos_mean": round(float(np.mean(fids)), 6) if fids else None,
            "est_cost_usd_rtx4090": round(gpu_hrs * gpu_hourly_usd, 3),
        })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--emb-dir", type=Path, required=True)
    ap.add_argument("--ref-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--models", nargs="+", required=True)
    ap.add_argument("--skip-abmil", action="store_true")
    ap.add_argument("--gpu-hourly-usd", type=float, default=0.671)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    pb_dir = args.emb_dir / "classical_pb"
    ref_df = pd.read_csv(args.ref_dir / "donor_qc_all.csv")
    base_cohorts = sorted([p.name.replace("_pseudobulk.npz", "") for p in pb_dir.glob("*_pseudobulk.npz")])
    print(f"Loaded {len(base_cohorts)} base pseudobulk cohorts: {base_cohorts}", flush=True)
    pb_data = load_pseudobulk_and_cxcl13(pb_dir, ref_df, base_cohorts)

    pools = {
        "DL9": DL9_IDS,
        "RECIST4": RECIST4_IDS,
        "Path5_Mandard12": PATH5_MAND_IDS,
        "DL10_SmartSeq2": DL10_IDS,
        "Sorted5": SORTED5_IDS,
        "Unsorted4": UNSORTED4_IDS,
    }

    all_rows: List[dict] = []
    leakage_rows: List[dict] = []
    control_rows: List[dict] = []

    # 1. Exact CXCL13 reference rows across all pools & compartments
    for pname, pids in pools.items():
        for comp in ("all", "tnk", "myel", "imm"):
            scores = {c: pb_data[c]["cxcl13"][comp] for c in pids if c in pb_data}
            row = summarize_pool(scores, pb_data, pids, comp, "cxcl13_single_gene", "SingleGene_LogCP10k", pname)
            all_rows.append(row)
            if pname in ("DL9", "RECIST4", "Path5_Mandard12", "DL10_SmartSeq2") and comp in ("all", "tnk"):
                print(f"[REF CXCL13] {pname}/{comp}: wN={row['wN_auroc']} (k={row['k']}, n={row['n_donors']})", flush=True)

    # 2. Strictly inductive Classical Pseudobulk HVG+PCA+L2 control (zero cross-cohort leakage)
    for pname, pids in pools.items():
        for comp in ("all", "tnk", "myel", "imm"):
            if pname in ("Sorted5", "Unsorted4") and comp != "all":
                continue
            pb_pca_scores = run_inductive_pb_pca_loco(pb_data, pids, comp=comp)
            row = summarize_pool(pb_pca_scores, pb_data, pids, comp, "classical_pb_pca", "Inductive_HVG2000_PCA64_L2", pname)
            all_rows.append(row)
            if pname == "DL9" and comp in ("all", "tnk"):
                print(f"[CLASSICAL PB-PCA] {pname}/{comp}: wN={row['wN_auroc']} dAUC={row['wN_dAUC_vs_CXCL13']:+.4f}", flush=True)

    # 3. Evaluate every scFM (+ classical_pca cell-level control)
    for m in args.models:
        print(f"\n================ EVALUATING MODEL: {m} ================", flush=True)
        summaries = load_model_donor_summaries(args.emb_dir, m, pb_data)
        avail_dl9 = [c for c in DL9_IDS if c in summaries]
        if len(avail_dl9) < 4:
            print(f"[WARN] Skipping {m}: only {len(avail_dl9)} DL9 cohorts found", flush=True)
            continue

        # Run LOCO probes on AllCells across all pools, plus T_NK, Myeloid, ImmuneOnly on DL9/RECIST4/Path5
        dl9_lp_all_row = None
        for pname, pids in pools.items():
            comps = ("all", "tnk", "myel", "imm") if pname == "DL9" else (("all", "tnk") if pname in ("RECIST4", "Path5_Mandard12", "DL10_SmartSeq2") else ("all",))
            for comp in comps:
                do_anchor = (pname in ("DL9", "RECIST4", "Path5_Mandard12", "DL10_SmartSeq2") and comp in ("all", "tnk"))
                probe_res = run_loco_probe_suite(summaries, pb_data, pids, comp=comp, do_anchor=do_anchor)
                for pr_name, scores in probe_res.items():
                    row = summarize_pool(scores, pb_data, pids, comp, m, pr_name, pname)
                    all_rows.append(row)
                    if pname == "DL9" and comp == "all" and pr_name == "LP_Mean_L2":
                        dl9_lp_all_row = row
                    if pname in ("DL9", "RECIST4", "Path5_Mandard12") and comp in ("all", "tnk") and pr_name in ("ZeroShot_Proto", "LP_Mean_L2", "Anchor_Convex"):
                        print(f"  [{m}] {pname}/{comp}/{pr_name}: wN={row['wN_auroc']} (dAUC={row['wN_dAUC_vs_CXCL13']:+.4f}, p={row['wN_dP']:.4f}, MDD80={row['wN_MDD80']})", flush=True)

        # GPU-accelerated Gated ABMIL on DL9 (AllCells, T_NK, Myeloid) and RECIST4 / Path5 (AllCells)
        if not args.skip_abmil and m != "classical_pca":
            for pname, pids, comps in [
                ("DL9", DL9_IDS, ("all", "tnk", "myel")),
                ("RECIST4", RECIST4_IDS, ("all",)),
                ("Path5_Mandard12", PATH5_MAND_IDS, ("all",)),
            ]:
                for comp in comps:
                    t0 = time.time()
                    bags, ys = build_donor_bags(args.emb_dir, pb_dir, m, pb_data, pids, comp=comp)
                    if len(bags) >= 4:
                        ab_scores = train_eval_abmil_loco(bags, ys, pids, seeds=[0, 1, 2], max_bag_train=1024, epochs=25)
                        row = summarize_pool(ab_scores, pb_data, pids, comp, m, "ABMIL_Gated", pname)
                        all_rows.append(row)
                        print(f"  [{m}] {pname}/{comp}/ABMIL_Gated ({time.time()-t0:.1f}s): wN={row['wN_auroc']} (dAUC={row['wN_dAUC_vs_CXCL13']:+.4f}, p={row['wN_dP']:.4f})", flush=True)

        # 4-Regime Leakage Ablation on DL9
        if dl9_lp_all_row is not None:
            loco_pc = {k: v["auroc"] for k, v in dl9_lp_all_row["per_cohort"].items()}
            leak = run_leakage_ablation(args.emb_dir, pb_dir, m, summaries, pb_data, DL9_IDS, dl9_lp_all_row["wN_auroc"], loco_pc)
            leakage_rows.append(leak)
            print(f"  [LEAKAGE {m}] RegA_cell={leak['regime_A_cell_random_cell_wN']} | RegA_donor={leak['regime_A_cell_random_donor_wN']} | RegB_intraCV={leak['regime_B_intra_donor_cv_wN']} | RegC_pooled={leak['regime_C_pooled_mixed_global_auroc']} | RegD_LOCO={leak['regime_D_strict_loco_wN']}", flush=True)

        # Matched Chemo controls (IO-specificity)
        for comp in ("all", "tnk"):
            crows = eval_matched_controls(summaries, pb_data, DL9_IDS, comp=comp)
            for cr in crows:
                cr["model"] = m
                control_rows.append(cr)

    # Apply Holm-Bonferroni per (pool, compartment) across all non-reference methods
    df = pd.DataFrame([{k: v for k, v in r.items() if k != "per_cohort"} for r in all_rows])
    df["wN_dP_holm"] = np.nan
    for (pname, comp), g in df.groupby(["pool", "compartment"]):
        non_ref = g.index[g["model"] != "cxcl13_single_gene"]
        if len(non_ref) > 0:
            df.loc[non_ref, "wN_dP_holm"] = holm_adjust(df.loc[non_ref, "wN_dP"].to_numpy())

    df.to_csv(args.out_dir / "study5_loco_leaderboard.csv", index=False)
    with open(args.out_dir / "study5_loco_full.json", "w") as f:
        json.dump(all_rows, f, indent=2)
    with open(args.out_dir / "study5_leakage_ablation.json", "w") as f:
        json.dump(leakage_rows, f, indent=2)
    pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("per_cohort")} for r in leakage_rows]).to_csv(
        args.out_dir / "study5_leakage_ablation.csv", index=False
    )
    pd.DataFrame(control_rows).to_csv(args.out_dir / "study5_matched_controls.csv", index=False)

    eff_rows = collect_efficiency_stats(args.emb_dir, args.models, DL9_IDS + ["GSE205506", "GSE120575_Pre"] + CONTROL_IDS, args.gpu_hourly_usd)
    pd.DataFrame(eff_rows).to_csv(args.out_dir / "study5_efficiency.csv", index=False)
    print(f"\n[DONE] Saved all Study 5 evaluation tables to {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
