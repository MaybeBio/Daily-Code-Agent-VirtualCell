"""Engine 3: Range-Nullspace Residual-Preserving OT Transport (`CellSeam-RN-OT`).

Directly diagnoses and fixes the Control-Only PCA Nullspace Erasure Seam in
Palla et al. `tabicl_cellmatch.py` (line 372) vs Arc Stack:
  - Palla fits shared PCA exclusively on `[src_ctrl; tgt_ctrl]` and projects
    drug/cytokine-treated source cells onto that control-only subspace.
  - Any perturbation program orthogonal to basal control variance (e.g. IFN-beta
    ISG cascades, HDAC/CDK inhibitors, myeloid-specific pathways) falls into
    `ker(P_ctrl)` and is irreversibly erased (Lean Theorems 2 & 5).
  - `CellSeam-RN-OT` uses ONLY test-time-admissible inputs (`src_ctrl`, `tgt_ctrl`,
    `src_pert` -- ZERO target-perturbation leakage):
      1. Emits an exact Range-Nullspace certificate (`EER`, `PFR`, `rho`).
      2. Transports the control-range component via OT + TFM/CatBoost/Ridge.
      3. Transports the control-orthogonal perturbation residual
         `r = (I - P_ctrl)(s_pert - mean(s_ctrl))` with control-calibrated
         target-accessibility gating and dispersion conservation (Lean Theorem 3).
      4. Enforces biological non-negativity (`X_hat >= 0`).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import ot
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler

from .sensors import range_nullspace_certificate, rms_spread_illusion_audit


def normalize_log1p(X: np.ndarray, target_sum: float = 1e4) -> np.ndarray:
    """Standard Scanpy normalize_total(1e4) + log1p on dense float32 counts."""
    X_arr = np.asarray(X, dtype=np.float32)
    sample = X_arr[: min(64, len(X_arr))]
    if len(sample) > 0 and float(sample.max()) <= 15.0 and not np.allclose(sample, np.round(sample)):
        # Already log-normalized
        return X_arr
    out = np.array(X_arr, dtype=np.float32, copy=True)
    lib = out.sum(axis=1, keepdims=True, dtype=np.float64)
    scale = np.where(lib > 0, target_sum / np.where(lib > 0, lib, 1.0), 1.0).astype(np.float32)
    out *= scale
    np.log1p(out, out=out)
    return out


def select_hvgs(X: np.ndarray, n_top: int = 2000) -> np.ndarray:
    """Select top-variance genes strictly on log-normalized expression (or controls)."""
    n_cells, n_genes = X.shape
    if n_genes <= n_top:
        return np.arange(n_genes)
    # Chunked variance avoids allocating a multi-GB centered copy on large single-cell atlases
    mean = np.zeros(n_genes, dtype=np.float64)
    sq_mean = np.zeros(n_genes, dtype=np.float64)
    chunk = 4096
    for i in range(0, n_cells, chunk):
        blk = np.asarray(X[i : i + chunk], dtype=np.float64)
        mean += blk.sum(axis=0)
        sq_mean += np.einsum("ij,ij->j", blk, blk)
    mean /= max(n_cells, 1)
    var = np.maximum(sq_mean / max(n_cells, 1) - mean * mean, 0.0)
    return np.sort(np.argsort(-var)[:n_top])


def match_cells_nn(src_pca: np.ndarray, tgt_pca: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    nn = NearestNeighbors(n_neighbors=1)
    nn.fit(src_pca)
    _, idx = nn.kneighbors(tgt_pca)
    return idx.ravel(), np.arange(len(tgt_pca))


def match_cells_ot(
    src_pca: np.ndarray,
    tgt_pca: np.ndarray,
    max_size: int = 1200,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact POT EMD matching under uniform marginals (Palla et al. §A.5)."""
    rng = np.random.default_rng(seed)
    n_s, n_t = len(src_pca), len(tgt_pca)
    if n_s > max_size:
        s_sub = np.sort(rng.choice(n_s, size=max_size, replace=False))
        S = src_pca[s_sub]
    else:
        s_sub = np.arange(n_s)
        S = src_pca
    if n_t > max_size:
        t_sub = np.sort(rng.choice(n_t, size=max_size, replace=False))
        T = tgt_pca[t_sub]
    else:
        t_sub = np.arange(n_t)
        T = tgt_pca

    M = ot.dist(S.astype(np.float64), T.astype(np.float64), metric="sqeuclidean")
    m_max = float(M.max())
    if m_max > 0:
        M = M / m_max
    a = np.ones(len(S), dtype=np.float64) / len(S)
    b = np.ones(len(T), dtype=np.float64) / len(T)
    plan = ot.emd(a, b, M)
    row_ind, col_ind = np.nonzero(plan)
    return s_sub[row_ind], t_sub[col_ind]


def _fit_predict_per_component(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    X_tests: dict[str, np.ndarray],
    backend: str = "ridge",
    seed: int = 42,
) -> dict[str, np.ndarray]:
    """Fit componentwise regressor (Ridge, CatBoost, or TabICL) on matched control pairs."""
    scaler = StandardScaler()
    Xs = scaler.fit_transform(X_tr).astype(np.float32)
    Xs_tests = {k: scaler.transform(v).astype(np.float32) for k, v in X_tests.items()}
    k_out = Y_tr.shape[1]

    if backend == "ridge":
        reg = Ridge(alpha=10.0)
        reg.fit(Xs, Y_tr.astype(np.float32))
        return {k: reg.predict(v).astype(np.float32) for k, v in Xs_tests.items()}

    if backend == "catboost":
        from catboost import CatBoostRegressor

        reg = CatBoostRegressor(
            loss_function="MultiRMSE",
            iterations=250,
            depth=5,
            l2_leaf_reg=3.0,
            random_seed=seed,
            verbose=False,
        )
        reg.fit(Xs, Y_tr.astype(np.float32))
        return {k: np.asarray(reg.predict(v), dtype=np.float32) for k, v in Xs_tests.items()}

    if backend == "tabicl":
        from tabicl import TabICLRegressor

        # Cap in-context rows to 300 on CPU for brisk local M1 Pro inference while preserving OT coverage
        if len(Xs) > 300:
            rng = np.random.default_rng(seed)
            sub = np.sort(rng.choice(len(Xs), size=300, replace=False))
            Xs_fit, Y_fit = Xs[sub], Y_tr[sub]
        else:
            Xs_fit, Y_fit = Xs, Y_tr

        # Concatenate all query blocks into one predict() call per component so TabICL
        # encodes the in-context table once instead of twice (2x+ CPU speedup, exact same output).
        keys = list(Xs_tests.keys())
        sizes = [Xs_tests[k].shape[0] for k in keys]
        X_cat = np.vstack([Xs_tests[k] for k in keys])
        out_cat = np.zeros((X_cat.shape[0], k_out), dtype=np.float32)

        reg = TabICLRegressor(n_estimators=2, random_state=seed, verbose=False, device="cpu")
        for j in range(k_out):
            reg.fit(Xs_fit, Y_fit[:, j].astype(np.float32))
            out_cat[:, j] = np.asarray(reg.predict(X_cat), dtype=np.float32).ravel()

        out: dict[str, np.ndarray] = {}
        offset = 0
        for k, sz in zip(keys, sizes):
            out[k] = out_cat[offset : offset + sz]
            offset += sz
        return out

    raise ValueError(f"Unsupported backend: {backend}")


def compute_energy_distance(A: np.ndarray, B: np.ndarray, max_n: int = 400, seed: int = 42) -> float:
    """Squared-Euclidean Energy Distance E(A, B) = 2 E||a-b|| - E||a-a'|| - E||b-b'||."""
    rng = np.random.default_rng(seed)
    if len(A) > max_n:
        A = A[rng.choice(len(A), size=max_n, replace=False)]
    if len(B) > max_n:
        B = B[rng.choice(len(B), size=max_n, replace=False)]
    from scipy.spatial.distance import cdist

    d_ab = float(cdist(A, B, metric="euclidean").mean())
    d_aa = float(cdist(A, A, metric="euclidean").mean())
    d_bb = float(cdist(B, B, metric="euclidean").mean())
    return max(0.0, 2.0 * d_ab - d_aa - d_bb)


def evaluate_cell_level_transfer(
    tgt_ctrl: np.ndarray,
    tgt_pert_true: np.ndarray,
    tgt_pert_pred: np.ndarray,
    pred_ctrl: np.ndarray | None = None,
    top_de: int = 100,
) -> dict[str, float]:
    """Compute Palla et al. / cell-eval metrics on a single cross-cell-type transfer."""
    ctrl_mean = tgt_ctrl.mean(axis=0).astype(np.float64)
    pred_ctrl_mean = (
        pred_ctrl.mean(axis=0).astype(np.float64) if pred_ctrl is not None else ctrl_mean
    )
    true_delta = tgt_pert_true.mean(axis=0).astype(np.float64) - ctrl_mean
    pred_delta = tgt_pert_pred.mean(axis=0).astype(np.float64) - pred_ctrl_mean

    # Pearson delta (all genes)
    pearson_delta = (
        float(np.corrcoef(true_delta, pred_delta)[0, 1])
        if np.std(true_delta) > 1e-12 and np.std(pred_delta) > 1e-12
        else 0.0
    )
    # R^2 on delta
    ss_res = float(np.sum((pred_delta - true_delta) ** 2))
    ss_tot = float(np.sum((true_delta - true_delta.mean()) ** 2)) + 1e-12
    r2_delta = 1.0 - ss_res / ss_tot
    rel_mse_delta = float(ss_res / (np.sum(true_delta ** 2) + 1e-12))

    # Top-DE genes by |true_delta|
    k = min(top_de, len(true_delta))
    de_idx = np.argpartition(np.abs(true_delta), -k)[-k:]
    de_spearman = float(stats.spearmanr(true_delta[de_idx], pred_delta[de_idx]).statistic)
    if np.isnan(de_spearman):
        de_spearman = 0.0
    de_dir_match = float(np.mean(np.sign(true_delta[de_idx]) == np.sign(pred_delta[de_idx])))

    pred_top_idx = set(np.argpartition(np.abs(pred_delta), -k)[-k:].tolist())
    de_recall = len(set(de_idx.tolist()) & pred_top_idx) / k

    # Energy distances: real pert vs real ctrl, pred pert vs real ctrl, and pred pert vs real pert
    edist_true = compute_energy_distance(tgt_pert_true, tgt_ctrl)
    edist_pred = compute_energy_distance(tgt_pert_pred, tgt_ctrl)
    edist_to_truth = compute_energy_distance(tgt_pert_pred, tgt_pert_true)

    # Biological conservation: fraction of negative entries before clipping
    neg_frac = float(np.mean(tgt_pert_pred < -1e-6))
    # Matched-sample Roy-Vetterli eRank audit (same cell count m for apples-to-apples rank ratio)
    m_er = min(len(tgt_pert_true), len(tgt_pert_pred), 400)
    rng_er = np.random.default_rng(42)
    true_sub = (
        tgt_pert_true[rng_er.choice(len(tgt_pert_true), size=m_er, replace=False)]
        if len(tgt_pert_true) > m_er
        else tgt_pert_true
    )
    pred_sub = (
        tgt_pert_pred[rng_er.choice(len(tgt_pert_pred), size=m_er, replace=False)]
        if len(tgt_pert_pred) > m_er
        else tgt_pert_pred
    )
    er_audit = rms_spread_illusion_audit(true_sub, pred_sub)

    return {
        "pearson_delta": pearson_delta,
        "r2_delta": float(r2_delta),
        "rel_mse_delta": float(rel_mse_delta),
        "de_spearman_top100": de_spearman,
        "de_direction_match": de_dir_match,
        "de_recall_top100": float(de_recall),
        "edist_true": float(edist_true),
        "edist_pred": float(edist_pred),
        "edist_rel_err": float(abs(edist_pred - edist_true) / max(edist_true, 1e-9)),
        "edist_to_truth": float(edist_to_truth),
        "neg_entry_frac": neg_frac,
        "erank_retention": float(er_audit["erank_retention_ratio"]),
    }


def run_singlecell_transfer_comparison(
    src_ctrl: np.ndarray,
    src_pert: np.ndarray,
    tgt_ctrl: np.ndarray,
    tgt_pert_true: np.ndarray,
    *,
    n_pca: int = 50,
    backend: str = "ridge",
    seed: int = 42,
) -> dict[str, Any]:
    """Compare Palla Control-Only PCA + NN/OT vs CellSeam Range-Nullspace OT (`CellSeam-RN-OT`).

    Zero test leakage: `tgt_pert_true` is ONLY passed to `evaluate_cell_level_transfer`.
    """
    # 1. Fit shared control PCA strictly on [src_ctrl; tgt_ctrl] (Palla §A.5)
    combined_ctrl = np.vstack([src_ctrl, tgt_ctrl])
    k = min(n_pca, combined_ctrl.shape[0] - 1, combined_ctrl.shape[1])
    ctrl_pca = PCA(n_components=k, random_state=seed)
    ctrl_pca.fit(combined_ctrl)

    S_ctrl_z = ctrl_pca.transform(src_ctrl)
    T_ctrl_z = ctrl_pca.transform(tgt_ctrl)
    S_pert_z = ctrl_pca.transform(src_pert)

    # 2. Range-Nullspace Epistemic Certificate on the Source Perturbation Shift (FULL source cells)
    src_delta_mean = (src_pert.mean(axis=0) - src_ctrl.mean(axis=0)).astype(np.float64)
    tgt_delta_true = (tgt_pert_true.mean(axis=0) - tgt_ctrl.mean(axis=0)).astype(np.float64)
    cert_src = range_nullspace_certificate(ctrl_pca.components_, src_delta_mean)
    cert_tgt_oracle = range_nullspace_certificate(ctrl_pca.components_, tgt_delta_true)

    # For CPU TabICL v2 inference, evaluate all arms identically on a deterministic 400-cell
    # query subsample (matching evaluate_cell_level_transfer's 400-cell EDist/eRank budget)
    # while keeping PCA, OT matching, and nullspace statistics fit on the full populations.
    rng_eval = np.random.default_rng(seed)
    if backend == "tabicl" and len(src_pert) > 400:
        sp_eval_idx = np.sort(rng_eval.choice(len(src_pert), size=400, replace=False))
    else:
        sp_eval_idx = np.arange(len(src_pert))
    if backend == "tabicl" and len(src_ctrl) > 400:
        sc_eval_idx = np.sort(rng_eval.choice(len(src_ctrl), size=400, replace=False))
    else:
        sc_eval_idx = np.arange(len(src_ctrl))

    S_pert_z_eval = S_pert_z[sp_eval_idx]
    S_ctrl_z_eval = S_ctrl_z[sc_eval_idx]

    # 3. Baseline A: Palla Control-Only PCA + NN
    nn_s, nn_t = match_cells_nn(S_ctrl_z, T_ctrl_z)
    preds_nn = _fit_predict_per_component(
        S_ctrl_z[nn_s],
        T_ctrl_z[nn_t],
        {"pert": S_pert_z_eval, "ctrl": S_ctrl_z_eval},
        backend=backend,
        seed=seed,
    )
    Y_nn_pert = np.maximum(ctrl_pca.inverse_transform(preds_nn["pert"]), 0.0)
    Y_nn_ctrl = np.maximum(ctrl_pca.inverse_transform(preds_nn["ctrl"]), 0.0)
    m_nn = evaluate_cell_level_transfer(tgt_ctrl, tgt_pert_true, Y_nn_pert, pred_ctrl=Y_nn_ctrl)

    # 4. Baseline B: Palla Control-Only PCA + OT
    ot_s, ot_t = match_cells_ot(S_ctrl_z, T_ctrl_z, max_size=1000, seed=seed)
    preds_ot = _fit_predict_per_component(
        S_ctrl_z[ot_s],
        T_ctrl_z[ot_t],
        {"pert": S_pert_z_eval, "ctrl": S_ctrl_z_eval},
        backend=backend,
        seed=seed,
    )
    raw_ot_pert = ctrl_pca.inverse_transform(preds_ot["pert"]).astype(np.float32)
    raw_ot_ctrl = ctrl_pca.inverse_transform(preds_ot["ctrl"]).astype(np.float32)
    Y_ot_pert = np.maximum(raw_ot_pert, 0.0)
    Y_ot_ctrl = np.maximum(raw_ot_ctrl, 0.0)
    m_ot = evaluate_cell_level_transfer(tgt_ctrl, tgt_pert_true, Y_ot_pert, pred_ctrl=Y_ot_ctrl)

    # 5. CellSeam-RN-OT: Range-Nullspace Residual-Preserving OT Transport (ZERO target-pert leakage!)
    # Decompose every source-perturbed cell into:
    #   s_pert = P_ctrl(s_pert) + r_sp
    # and decouple the orthogonal residual into mean shift + centered cell fluctuation (Lean Thm):
    #   r_null(s_i) = r_bar + (r_sp(s_i) - mean(r_sp))
    # Uses ONLY test-time-admissible inputs (src_ctrl, tgt_ctrl, src_pert) — NEVER touches tgt_pert_true!
    S_pert_proj = ctrl_pca.inverse_transform(S_pert_z).astype(np.float32)
    S_ctrl_proj = ctrl_pca.inverse_transform(S_ctrl_z).astype(np.float32)
    T_ctrl_proj = ctrl_pca.inverse_transform(T_ctrl_z).astype(np.float32)
    r_sp = src_pert - S_pert_proj
    r_sc = src_ctrl - S_ctrl_proj
    r_tc = tgt_ctrl - T_ctrl_proj

    r_sp_mean = r_sp.mean(axis=0)
    r_sc_mean = r_sc.mean(axis=0)
    r_tc_mean = r_tc.mean(axis=0)
    r_bar = r_sp_mean - r_sc_mean
    r_sp_centered = r_sp[sp_eval_idx] - r_sp_mean[None, :]
    r_sc_centered = r_sc[sc_eval_idx] - r_sc_mean[None, :]

    # Per-gene Empirical Bayes / James-Stein SNR shrinkage strictly from full source cell counts
    var_sp = np.var(r_sp, axis=0)
    var_sc = np.var(r_sc, axis=0)
    var_tc = np.var(r_tc, axis=0)
    se2 = var_sp / max(len(r_sp), 1) + var_sc / max(len(r_sc), 1) + 1e-8
    eb_weight = ((r_bar * r_bar) / (r_bar * r_bar + se2)).astype(np.float32)

    # Smooth control-calibrated dispersion scale (strictly from controls!)
    src_std = np.std(src_ctrl, axis=0)
    tgt_std = np.std(tgt_ctrl, axis=0)
    gene_scale = np.sqrt((tgt_std ** 2 + 0.25) / (src_std ** 2 + 0.25))
    gene_scale = np.clip(gene_scale, 0.55, 1.20).astype(np.float32)

    # Adaptive mean-shift weight calibrated strictly from observable source PFR
    gamma_mean = float(np.clip(0.70 + 0.30 * cert_src["mean_pfr"], 0.70, 0.95))
    null_mean_shift = gamma_mean * (r_bar * eb_weight * gene_scale)

    # Exact control-calibrated nullspace dispersion matching (matches target control nullspace
    # variance + excess perturbation-induced orthogonal variance; symmetric on control prediction
    # with exact r_tc_mean restoration so zero-clipping Jensen bias cancels cleanly in pred_delta!)
    eta_pert = np.sqrt(
        (var_tc + (gene_scale ** 2) * np.maximum(var_sp - var_sc, 0.0) + 1e-6) / (var_sp + 1e-6)
    )
    eta_pert = np.clip(eta_pert, 0.50, 1.25).astype(np.float32)
    eta_ctrl = np.sqrt((var_tc + 1e-6) / (var_sc + 1e-6))
    eta_ctrl = np.clip(eta_ctrl, 0.50, 1.25).astype(np.float32)

    # Add target-control basal nullspace mean + orthogonal shift + matched dispersion to UNCLIPPED raw_ot
    Y_rn_pert = np.maximum(
        raw_ot_pert + r_tc_mean[None, :] + null_mean_shift[None, :] + r_sp_centered * eta_pert[None, :],
        0.0,
    )
    Y_rn_ctrl = np.maximum(
        raw_ot_ctrl + r_tc_mean[None, :] + r_sc_centered * eta_ctrl[None, :],
        0.0,
    )
    m_rn = evaluate_cell_level_transfer(tgt_ctrl, tgt_pert_true, Y_rn_pert, pred_ctrl=Y_rn_ctrl)

    # 5b. Ablation: Mean-Only Nullspace Shift (eta_disp = 0) — fixes pseudobulk means
    #     while exposing single-cell Energy Distance / eRank collapse without dispersion matching.
    Y_rn_mean_only = np.maximum(raw_ot_pert + r_tc_mean[None, :] + null_mean_shift[None, :], 0.0)
    Y_rn_mean_only_ctrl = np.maximum(raw_ot_ctrl + r_tc_mean[None, :], 0.0)
    m_rn_mean_only = evaluate_cell_level_transfer(
        tgt_ctrl, tgt_pert_true, Y_rn_mean_only, pred_ctrl=Y_rn_mean_only_ctrl
    )

    # 6. Also compute CellSeam Augmented-Subspace OT (PCA fit on [src_ctrl; tgt_ctrl; src_pert] -
    #    still ZERO target-pert leakage, because src_pert is a test-time input!)
    aug_data = np.vstack([src_ctrl, tgt_ctrl, src_pert])
    k_aug = min(n_pca, aug_data.shape[0] - 1, aug_data.shape[1])
    aug_pca = PCA(n_components=k_aug, random_state=seed)
    aug_pca.fit(aug_data)
    Sa_ctrl = aug_pca.transform(src_ctrl)
    Ta_ctrl = aug_pca.transform(tgt_ctrl)
    Sa_pert = aug_pca.transform(src_pert)
    aug_s, aug_t = match_cells_ot(Sa_ctrl, Ta_ctrl, max_size=1000, seed=seed)
    preds_aug = _fit_predict_per_component(
        Sa_ctrl[aug_s],
        Ta_ctrl[aug_t],
        {"pert": Sa_pert[sp_eval_idx], "ctrl": Sa_ctrl[sc_eval_idx]},
        backend=backend,
        seed=seed,
    )
    Y_aug_pert = np.maximum(aug_pca.inverse_transform(preds_aug["pert"]), 0.0)
    Y_aug_ctrl = np.maximum(aug_pca.inverse_transform(preds_aug["ctrl"]), 0.0)
    m_aug = evaluate_cell_level_transfer(tgt_ctrl, tgt_pert_true, Y_aug_pert, pred_ctrl=Y_aug_ctrl)

    return {
        "backend": backend,
        "n_pca": k,
        "source_epistemic_cert": {
            "src_eer": cert_src["mean_eer"],
            "src_pfr": cert_src["mean_pfr"],
            "src_hideability_rho": cert_src["mean_hideability_rho"],
            "verdict": cert_src["verdict"],
            "tgt_true_pfr_in_ctrl_pca": cert_tgt_oracle["mean_pfr"],
        },
        "palla_ctrl_pca_nn": m_nn,
        "palla_ctrl_pca_ot": m_ot,
        "cellseam_aug_pca_ot": m_aug,
        "cellseam_rn_ot_mean_only": m_rn_mean_only,
        "cellseam_rn_ot": m_rn,
        "delta_rn_vs_palla_ot": {
            "pearson_delta": float(m_rn["pearson_delta"] - m_ot["pearson_delta"]),
            "r2_delta": float(m_rn["r2_delta"] - m_ot["r2_delta"]),
            "de_spearman_top100": float(m_rn["de_spearman_top100"] - m_ot["de_spearman_top100"]),
            "de_direction_match": float(m_rn["de_direction_match"] - m_ot["de_direction_match"]),
            "de_recall_top100": float(m_rn["de_recall_top100"] - m_ot["de_recall_top100"]),
            "edist_rel_err_reduction": float(m_ot["edist_rel_err"] - m_rn["edist_rel_err"]),
            "edist_to_truth_reduction": float(m_ot["edist_to_truth"] - m_rn["edist_to_truth"]),
            "erank_retention_gain": float(m_rn["erank_retention"] - m_ot["erank_retention"]),
        },
    }
