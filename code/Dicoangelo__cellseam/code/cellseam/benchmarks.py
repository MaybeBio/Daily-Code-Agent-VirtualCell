"""Live 4-Scale Biological Perturbation Benchmark Suite for CellSeam.

Runs strictly zero-leakage experiments on real public biological datasets:
  - Scale 1 (Single-Cell Cross-Cell-Type): Kang 2018 PBMC IFN-beta & Haber 2017 Pathogens
  - Scale 2 (Pseudobulk Perturb-seq): Official Arc Institute PIE 4-Cell-Line CRISPRi
      (HepG2, Jurkat, K562, RPE1 -- solving Palla's NMF paradox & FPS support-set mystery)
  - Scale 3 (Low-SNR Genome-Wide Regime): Weak-effect Perturb-seq stratum + MP shrinkage
  - Scale 4 (Organism/Tissue Compositional Simplex): Smillie Human UC 51-Cell-Type Atlas
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, KFold
from sklearn.preprocessing import StandardScaler

from .nullspace_transport import (
    normalize_log1p,
    run_singlecell_transfer_comparison,
    select_hvgs,
)
from .oblique_basis import (
    DualConeNMFBasis,
    GramCalibratedDualConeBasis,
    PallaShiftedNMFBasis,
    PCABasis,
    apply_pythagorean_calibrator,
    evaluate_pseudobulk_per_sample,
    evaluate_pseudobulk_predictions,
    fit_apply_lean16_mp_shrinkage,
    fit_oof_hybrid_convex_calibrator,
    fit_oof_pythagorean_calibrator,
)
from .sensors import (
    benjamini_hochberg_fdr,
    paired_wilcoxon_report,
    rms_spread_illusion_audit,
)
from .simplex_transport import run_simplex_fold_comparison
from .spectral_curation import (
    predict_curation_regime,
    select_fps_effect,
    select_mp_dopt,
    select_random,
)


def _to_dense(X: Any) -> np.ndarray:
    if hasattr(X, "toarray"):
        return np.asarray(X.toarray(), dtype=np.float32)
    return np.asarray(X, dtype=np.float32)


def _fit_predict_multicomponent(
    X_tr: np.ndarray,
    Z_tr: np.ndarray,
    X_te: np.ndarray,
    backend: str = "ridge",
    seed: int = 42,
) -> np.ndarray:
    """Fit regressor on standardized X_tr -> Z_tr (n x k) and predict Z_te."""
    scaler = StandardScaler()
    Xs_tr = scaler.fit_transform(X_tr).astype(np.float32)
    Xs_te = scaler.transform(X_te).astype(np.float32)
    k = Z_tr.shape[1]

    if backend == "ridge":
        reg = Ridge(alpha=max(25.0, float(Xs_tr.shape[1])))
        reg.fit(Xs_tr, Z_tr.astype(np.float32))
        return reg.predict(Xs_te).astype(np.float32)

    if backend == "catboost":
        from catboost import CatBoostRegressor

        # Exact Palla et al. Appendix B.3 per-component univariate RMSE CatBoost
        out = np.zeros((X_te.shape[0], k), dtype=np.float32)
        for j in range(k):
            reg = CatBoostRegressor(
                loss_function="RMSE",
                iterations=120,
                depth=4,
                l2_leaf_reg=5.0,
                random_seed=seed,
                verbose=False,
                allow_writing_files=False,
            )
            reg.fit(Xs_tr, Z_tr[:, j].astype(np.float32))
            out[:, j] = np.asarray(reg.predict(Xs_te), dtype=np.float32).ravel()
        return out

    if backend == "tabicl":
        from tabicl import TabICLRegressor

        out = np.zeros((X_te.shape[0], k), dtype=np.float32)
        reg = TabICLRegressor(
            n_estimators=2,
            random_state=seed,
            verbose=False,
            device="cpu",
        )
        for j in range(k):
            reg.fit(Xs_tr, Z_tr[:, j].astype(np.float32))
            out[:, j] = np.asarray(reg.predict(Xs_te), dtype=np.float32).ravel()
        return out

    raise ValueError(f"Unknown backend: {backend}")


def _load_arc_pie_cross_cellline(
    pie_dir: Path,
    target_ctx: str,
    n_hvgs: int = 2000,
    x_pca_per_ref: int = 24,
) -> tuple[np.ndarray, np.ndarray, list[str], dict[str, Any]]:
    """Build exact Palla §D.4 cross-cell-line Perturb-seq problem from Arc PIE data.

    Target: `delta_p.npy` (log1p-normalized expression treatment shift `mean_pert - mean_ctrl`,
            matching Palla et al. & PRESAGE and avoiding raw log2-ratio-of-zero `-30.5` spikes)
            restricted to the fixed dataset top-`n_hvgs` evaluation gene panel.
    Features: Concatenated per-reference-cell-line profiles from the other 3 cell lines
              (raw matrices returned so PCA is fit strictly inside each CV training fold!).
    """
    meta = json.loads((pie_dir / "meta.json").read_text(encoding="utf-8"))
    delta_p = np.load(pie_dir / "delta_p.npy", mmap_mode="r")
    ctx_ids = np.load(pie_dir / "ctx_ids.npy")
    pert_ids = np.load(pie_dir / "pert_ids.npy")

    ctx_to_id = meta["context_to_id"]
    id_to_pert = {v: k for k, v in meta["pert_to_id"].items()}
    tgt_cid = ctx_to_id[target_ctx]

    # Map (ctx, pert_id) -> row index
    tgt_rows = np.flatnonzero(ctx_ids == tgt_cid)
    ref_ctxs = [c for c in sorted(ctx_to_id.keys()) if c != target_ctx]
    ref_maps: dict[str, dict[int, int]] = {}
    for rc in ref_ctxs:
        rcid = ctx_to_id[rc]
        r_rows = np.flatnonzero(ctx_ids == rcid)
        ref_maps[rc] = {int(pert_ids[r]): int(r) for r in r_rows}

    # Keep perturbations present in target AND at least 1 other cell line (matches Palla §D.4)
    kept_tgt_rows = []
    kept_pert_names = []
    for r in tgt_rows:
        pid = int(pert_ids[r])
        if any(pid in ref_maps[rc] for rc in ref_ctxs):
            kept_tgt_rows.append(int(r))
            kept_pert_names.append(id_to_pert[pid])

    Y_full = np.asarray(delta_p[kept_tgt_rows], dtype=np.float32)
    hvg_idx = select_hvgs(Y_full, n_top=n_hvgs)
    Y = Y_full[:, hvg_idx]

    # Build reference blocks (one raw matrix per other cell line, zero-filled when missing)
    ref_blocks: list[np.ndarray] = []
    for rc in ref_ctxs:
        block = np.zeros((len(kept_tgt_rows), len(hvg_idx)), dtype=np.float32)
        rmap = ref_maps[rc]
        for i, r in enumerate(kept_tgt_rows):
            pid = int(pert_ids[r])
            rr = rmap.get(pid)
            if rr is not None:
                block[i] = np.asarray(delta_p[rr, hvg_idx], dtype=np.float32)
        ref_blocks.append(block)

    info = {
        "target_ctx": target_ctx,
        "ref_ctxs": ref_ctxs,
        "n_perts": len(kept_tgt_rows),
        "n_genes": int(Y.shape[1]),
        "x_pca_per_ref": x_pca_per_ref,
        "ref_blocks": ref_blocks,
    }
    return Y, np.asarray(kept_tgt_rows), kept_pert_names, info


def _build_fold_features(
    ref_blocks: list[np.ndarray],
    tr_idx: np.ndarray,
    te_idx: np.ndarray,
    x_pca_per_ref: int = 24,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit input PCA strictly on training perturbations per reference cell line (ZERO leakage)."""
    X_tr_parts, X_te_parts = [], []
    for blk in ref_blocks:
        k = min(x_pca_per_ref, len(tr_idx) - 1, blk.shape[1])
        solver = "randomized" if k < min(len(tr_idx), blk.shape[1]) // 2 else "full"
        pca = PCA(n_components=k, svd_solver=solver, random_state=seed)
        X_tr_parts.append(pca.fit_transform(blk[tr_idx]).astype(np.float32))
        X_te_parts.append(pca.transform(blk[te_idx]).astype(np.float32))
    return np.hstack(X_tr_parts), np.hstack(X_te_parts)


def _pseudobulk_paired_suite(
    pooled: dict[str, dict[str, list[float]]],
    new_arm: str,
    base_arm: str,
) -> dict[str, Any]:
    """Pooled per-perturbation paired Wilcoxon + 95% CI + BH-FDR (positive delta = improvement)."""
    reps = {
        "relmse_top20_reduction": paired_wilcoxon_report(
            pooled[base_arm]["relmse_top20_de"],
            pooled[new_arm]["relmse_top20_de"],
        ),
        "cosine_top20_gain": paired_wilcoxon_report(
            pooled[new_arm]["cosine_top20_de"],
            pooled[base_arm]["cosine_top20_de"],
        ),
        "relmse_all_reduction": paired_wilcoxon_report(
            pooled[base_arm]["relmse_all"],
            pooled[new_arm]["relmse_all"],
        ),
        "cosine_all_gain": paired_wilcoxon_report(
            pooled[new_arm]["cosine_all"],
            pooled[base_arm]["cosine_all"],
        ),
    }
    pvals = [reps[k]["wilcoxon_p"] for k in reps]
    fdr = benjamini_hochberg_fdr(pvals, alpha=0.05)
    return {
        "n_perturbations": len(pooled[new_arm]["relmse_top20_de"]),
        "metrics": reps,
        "bh_fdr": {"metric_order": list(reps.keys()), **fdr},
    }


def _agg_metrics(ms: list[dict[str, float]]) -> dict[str, float]:
    if not ms:
        return {}
    keys = ms[0].keys()
    return {k: float(np.mean([m[k] for m in ms])) for k in keys}


def run_perturbseq_benchmark(
    pie_dir: str | Path,
    *,
    cell_lines: tuple[str, ...] = ("hepg2", "jurkat", "k562", "rpe1"),
    backends: tuple[str, ...] = ("ridge", "catboost", "tabicl"),
    n_folds: int = 5,
    n_components: int = 32,
    n_hvgs: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Scale 2 + Scale 3 live benchmark on official Arc Institute PIE 4-cell-line Perturb-seq.

    Part A: Solves Palla Appendix G.2's NMF Cosine-vs-relMSE Paradox.
    Part B: Solves Palla Appendix G.1's Support-Set Redundancy Mystery (25% curation + frac sweep).
    Part C: Scale 3 Low-SNR (CD4+-regime) Deployable Lean Thm 16 MP-EB Shrinkage Stress Test.
    """
    pie_path = Path(pie_dir)
    t_start = time.perf_counter()

    curation_diagnostics: dict[str, Any] = {}
    nmf_results: dict[str, Any] = {}
    support_results: dict[str, Any] = {}
    support_fraction_sweep: dict[str, Any] = {}
    low_snr_results: dict[str, Any] = {}

    pb_metric_keys = ("relmse_top20_de", "cosine_top20_de", "relmse_all", "cosine_all")
    nmf_arm_names = (
        "mean_baseline",
        "palla_pca",
        "palla_shifted_nmf",
        "cellseam_dualcone_nmf",
        "cellseam_dualcone_nmf_cal",
        "cellseam_hybrid_pca_dualcone",
    )
    low_snr_arm_names = (
        "mean_baseline",
        "uncalibrated_pca",
        "pca_mp_shrunk",
        "unshrunk_hybrid",
        "cellseam_mp_shrunk",
    )

    for ctx in cell_lines:
        Y_all, _, _, info = _load_arc_pie_cross_cellline(pie_path, ctx, n_hvgs=n_hvgs)
        ref_blocks = info["ref_blocks"]
        curation_diagnostics[ctx] = predict_curation_regime(Y_all)

        kf = KFold(n_splits=n_folds, shuffle=True, random_state=seed)
        splits = list(kf.split(Y_all))

        nmf_results[ctx] = {}
        support_results[ctx] = {}
        low_snr_results[ctx] = {}

        for backend in backends:
            fold_limit = min(n_folds, 2) if backend == "tabicl" else n_folds
            if backend == "tabicl":
                k_comp = min(n_components, 10)
            elif backend == "catboost":
                k_comp = min(n_components, 20)
            else:
                k_comp = n_components

            arm_fold_metrics: dict[str, list[dict[str, float]]] = {k: [] for k in nmf_arm_names}
            pooled_nmf: dict[str, dict[str, list[float]]] = {
                arm: {mk: [] for mk in pb_metric_keys} for arm in nmf_arm_names
            }
            basis_audits: dict[str, list[dict[str, float]]] = {
                "palla_pca": [],
                "palla_shifted_nmf": [],
                "cellseam_dualcone_nmf": [],
                "cellseam_dualcone_nmf_cal": [],
            }

            low_snr_full_folds: dict[str, list[dict[str, float]]] = {
                k: [] for k in low_snr_arm_names
            }
            low_snr_weak_folds: dict[str, list[dict[str, float]]] = {
                k: [] for k in low_snr_arm_names
            }
            pooled_ls_full: dict[str, dict[str, list[float]]] = {
                arm: {mk: [] for mk in pb_metric_keys} for arm in low_snr_arm_names
            }
            pooled_ls_weak: dict[str, dict[str, list[float]]] = {
                arm: {mk: [] for mk in pb_metric_keys} for arm in low_snr_arm_names
            }
            fold_full_pca_metrics: list[tuple[dict[str, float], dict[str, list[float]]]] = []

            for f_idx, (tr_idx, te_idx) in enumerate(splits[:fold_limit]):
                X_tr, X_te = _build_fold_features(
                    ref_blocks, tr_idx, te_idx, x_pca_per_ref=24, seed=seed + f_idx
                )
                Y_tr, Y_te = Y_all[tr_idx], Y_all[te_idx]
                fold_seed = seed + f_idx

                # 1. Mean baseline
                Y_mean = np.repeat(Y_tr.mean(axis=0, keepdims=True), len(te_idx), axis=0)
                arm_fold_metrics["mean_baseline"].append(
                    evaluate_pseudobulk_predictions(Y_te, Y_mean)
                )
                ps_mean = evaluate_pseudobulk_per_sample(Y_te, Y_mean)
                for mk in pb_metric_keys:
                    pooled_nmf["mean_baseline"][mk].extend(ps_mean[mk])

                # 2. Palla PCA baseline
                b_pca = PCABasis(n_components=k_comp, random_state=fold_seed)
                Z_tr_pca = b_pca.fit_transform(Y_tr)
                Z_te_pca = _fit_predict_multicomponent(
                    X_tr, Z_tr_pca, X_te, backend=backend, seed=fold_seed
                )
                Y_pred_pca = b_pca.inverse_transform(Z_te_pca)
                m_pca = evaluate_pseudobulk_predictions(Y_te, Y_pred_pca)
                m_pca["erank_retention"] = rms_spread_illusion_audit(Y_te, Y_pred_pca)[
                    "erank_retention_ratio"
                ]
                arm_fold_metrics["palla_pca"].append(m_pca)
                basis_audits["palla_pca"].append(b_pca.basis_audit())
                ps_pca = evaluate_pseudobulk_per_sample(Y_te, Y_pred_pca)
                for mk in pb_metric_keys:
                    pooled_nmf["palla_pca"][mk].extend(ps_pca[mk])
                fold_full_pca_metrics.append((evaluate_pseudobulk_predictions(Y_te, Y_pred_pca), ps_pca))

                # 3. Palla Shifted-NMF (`_shift_nonneg` replica)
                b_snmf = PallaShiftedNMFBasis(n_components=k_comp, random_state=fold_seed)
                Z_tr_snmf = b_snmf.fit_transform(Y_tr)
                Z_te_snmf = _fit_predict_multicomponent(
                    X_tr, Z_tr_snmf, X_te, backend=backend, seed=fold_seed
                )
                Y_pred_snmf = b_snmf.inverse_transform(Z_te_snmf)
                m_snmf = evaluate_pseudobulk_predictions(Y_te, Y_pred_snmf)
                m_snmf["erank_retention"] = rms_spread_illusion_audit(Y_te, Y_pred_snmf)[
                    "erank_retention_ratio"
                ]
                arm_fold_metrics["palla_shifted_nmf"].append(m_snmf)
                basis_audits["palla_shifted_nmf"].append(b_snmf.basis_audit())
                ps_snmf = evaluate_pseudobulk_per_sample(Y_te, Y_pred_snmf)
                for mk in pb_metric_keys:
                    pooled_nmf["palla_shifted_nmf"][mk].extend(ps_snmf[mk])

                # 4. CellSeam DualCone-NMF (ZERO artificial shift, unwhitened)
                b_dc = DualConeNMFBasis(n_components=k_comp, random_state=fold_seed)
                Z_tr_dc = b_dc.fit_transform(Y_tr)
                Z_te_dc = _fit_predict_multicomponent(
                    X_tr, Z_tr_dc, X_te, backend=backend, seed=fold_seed
                )
                Y_pred_dc = b_dc.inverse_transform(Z_te_dc)
                m_dc = evaluate_pseudobulk_predictions(Y_te, Y_pred_dc)
                m_dc["erank_retention"] = rms_spread_illusion_audit(Y_te, Y_pred_dc)[
                    "erank_retention_ratio"
                ]
                arm_fold_metrics["cellseam_dualcone_nmf"].append(m_dc)
                basis_audits["cellseam_dualcone_nmf"].append(b_dc.basis_audit())
                ps_dc = evaluate_pseudobulk_per_sample(Y_te, Y_pred_dc)
                for mk in pb_metric_keys:
                    pooled_nmf["cellseam_dualcone_nmf"][mk].extend(ps_dc[mk])

                # 5. CellSeam Full-Rank Gram-Isometric DualCone-NMF + Strictly OOF Pythagorean Cal
                # (Eliminates Lean Thm 10 shift, Lean Thm 9 Gram cross-terms, & calibrates scale!)
                b_gdc = GramCalibratedDualConeBasis(n_components=k_comp, random_state=fold_seed)
                Z_tr_gdc = b_gdc.fit_transform(Y_tr)
                Z_te_gdc = _fit_predict_multicomponent(
                    X_tr, Z_tr_gdc, X_te, backend=backend, seed=fold_seed
                )
                Y_pred_gdc_raw = b_gdc.inverse_transform(Z_te_gdc)
                basis_audits["cellseam_dualcone_nmf_cal"].append(b_gdc.basis_audit())

                # Strictly inside-train OOF calibrator (fast Ridge surrogate for CatBoost/TabICL,
                # exact Ridge for Ridge -- zero test leakage, B023-clean bound defaults!)
                oof_backend = "ridge"

                def _gdc_oof_fn(
                    X_a: np.ndarray,
                    Y_a: np.ndarray,
                    X_b: np.ndarray,
                    _k: int = k_comp,
                    _s: int = fold_seed,
                    _b: str = oof_backend,
                ) -> np.ndarray:
                    b_in = GramCalibratedDualConeBasis(
                        n_components=min(_k, Y_a.shape[0] - 2),
                        random_state=_s,
                        max_iter=350,
                        tol=3e-3,
                    )
                    Z_a = b_in.fit_transform(Y_a)
                    Z_b = _fit_predict_multicomponent(X_a, Z_a, X_b, backend=_b, seed=_s)
                    return b_in.inverse_transform(Z_b)

                def _pca_oof_fn(
                    X_a: np.ndarray,
                    Y_a: np.ndarray,
                    X_b: np.ndarray,
                    _k: int = k_comp,
                    _s: int = fold_seed,
                    _b: str = oof_backend,
                ) -> np.ndarray:
                    b_in = PCABasis(n_components=min(_k, Y_a.shape[0] - 2), random_state=_s)
                    Z_a = b_in.fit_transform(Y_a)
                    Z_b = _fit_predict_multicomponent(X_a, Z_a, X_b, backend=_b, seed=_s)
                    return b_in.inverse_transform(Z_b)

                cal_gdc = fit_oof_pythagorean_calibrator(
                    X_tr, Y_tr, _gdc_oof_fn, n_inner_folds=3, seed=fold_seed
                )
                cal_pca = fit_oof_pythagorean_calibrator(
                    X_tr, Y_tr, _pca_oof_fn, n_inner_folds=3, seed=fold_seed
                )

                # Pure positive cosine-invariant top-20 Pythagorean scaling (Lean Theorems 6-8)
                Y_pred_dc_cal = apply_pythagorean_calibrator(
                    Y_pred_gdc_raw, cal_gdc, use_bias=False, mode="top20"
                )
                m_dc_cal = evaluate_pseudobulk_predictions(Y_te, Y_pred_dc_cal)
                m_dc_cal["erank_retention"] = rms_spread_illusion_audit(Y_te, Y_pred_dc_cal)[
                    "erank_retention_ratio"
                ]
                m_dc_cal["alpha_oof"] = float(cal_gdc["alpha_top20"])
                arm_fold_metrics["cellseam_dualcone_nmf_cal"].append(m_dc_cal)
                ps_dc_cal = evaluate_pseudobulk_per_sample(Y_te, Y_pred_dc_cal)
                for mk in pb_metric_keys:
                    pooled_nmf["cellseam_dualcone_nmf_cal"][mk].extend(ps_dc_cal[mk])

                # 6. CellSeam Hybrid (PCA + Gram-Calibrated DualCone-NMF) with OOF Convex Weight w*
                hyb_cal = fit_oof_hybrid_convex_calibrator(Y_tr, cal_pca["Y_oof"], cal_gdc["Y_oof"])
                w_dc = float(hyb_cal["w_b"])
                alpha_hyb = float(hyb_cal["alpha_top20"])
                Y_hyb_uncal = ((1.0 - w_dc) * Y_pred_pca + w_dc * Y_pred_gdc_raw).astype(np.float32)
                Y_pred_hyb = (alpha_hyb * Y_hyb_uncal).astype(np.float32)
                m_hyb = evaluate_pseudobulk_predictions(Y_te, Y_pred_hyb)
                m_hyb["erank_retention"] = rms_spread_illusion_audit(Y_te, Y_pred_hyb)[
                    "erank_retention_ratio"
                ]
                m_hyb["oof_w_dualcone"] = w_dc
                m_hyb["alpha_oof"] = alpha_hyb
                arm_fold_metrics["cellseam_hybrid_pca_dualcone"].append(m_hyb)
                ps_hyb = evaluate_pseudobulk_per_sample(Y_te, Y_pred_hyb)
                for mk in pb_metric_keys:
                    pooled_nmf["cellseam_hybrid_pca_dualcone"][mk].extend(ps_hyb[mk])

                # --- Scale 3 Low-SNR (CD4+-regime) Deployable Lean Thm 16 MP-EB Shrinkage ---
                # Strictly test-time deployable on ALL test perturbations (ZERO weak_mask peeking!)
                Y_oof_hyb_uncal = (
                    (1.0 - w_dc) * cal_pca["Y_oof"] + w_dc * cal_gdc["Y_oof"]
                ).astype(np.float32)
                Y_pca_mp, mp_pca_meta = fit_apply_lean16_mp_shrinkage(
                    X_tr, Y_tr, cal_pca["Y_oof"], X_te, Y_pred_pca, seed=fold_seed
                )
                Y_hyb_mp, mp_hyb_meta = fit_apply_lean16_mp_shrinkage(
                    X_tr, Y_tr, Y_oof_hyb_uncal, X_te, Y_hyb_uncal, seed=fold_seed
                )

                # Evaluate ALL 5 arms cleanly on BOTH full_test AND bottom-35% weak-effect stratum
                ls_preds = {
                    "mean_baseline": Y_mean,
                    "uncalibrated_pca": Y_pred_pca,
                    "pca_mp_shrunk": Y_pca_mp,
                    "unshrunk_hybrid": Y_hyb_uncal,
                    "cellseam_mp_shrunk": Y_hyb_mp,
                }
                te_norms = np.linalg.norm(Y_te, axis=1)
                weak_mask = te_norms <= np.percentile(te_norms, 35)
                for ls_k, ls_y in ls_preds.items():
                    m_full = evaluate_pseudobulk_predictions(Y_te, ls_y)
                    if ls_k == "pca_mp_shrunk":
                        m_full["mean_kappa_test"] = mp_pca_meta["mean_kappa_test"]
                    elif ls_k == "cellseam_mp_shrunk":
                        m_full["mean_kappa_test"] = mp_hyb_meta["mean_kappa_test"]
                    low_snr_full_folds[ls_k].append(m_full)
                    ps_f = evaluate_pseudobulk_per_sample(Y_te, ls_y)
                    for mk in pb_metric_keys:
                        pooled_ls_full[ls_k][mk].extend(ps_f[mk])

                    if int(weak_mask.sum()) >= 15:
                        m_wk = evaluate_pseudobulk_predictions(Y_te[weak_mask], ls_y[weak_mask])
                        low_snr_weak_folds[ls_k].append(m_wk)
                        ps_w = evaluate_pseudobulk_per_sample(Y_te[weak_mask], ls_y[weak_mask])
                        for mk in pb_metric_keys:
                            pooled_ls_weak[ls_k][mk].extend(ps_w[mk])

            nmf_results[ctx][backend] = {
                "n_folds": fold_limit,
                "n_components": k_comp,
                "arms": {k: _agg_metrics(v) for k, v in arm_fold_metrics.items()},
                "basis_audits": {k: _agg_metrics(v) for k, v in basis_audits.items()},
                "pooled_oof_wilcoxon": {
                    "dualcone_cal_vs_palla_shifted_nmf": _pseudobulk_paired_suite(
                        pooled_nmf, "cellseam_dualcone_nmf_cal", "palla_shifted_nmf"
                    ),
                    "dualcone_cal_vs_palla_pca": _pseudobulk_paired_suite(
                        pooled_nmf, "cellseam_dualcone_nmf_cal", "palla_pca"
                    ),
                    "hybrid_vs_palla_pca": _pseudobulk_paired_suite(
                        pooled_nmf, "cellseam_hybrid_pca_dualcone", "palla_pca"
                    ),
                    "hybrid_vs_palla_shifted_nmf": _pseudobulk_paired_suite(
                        pooled_nmf, "cellseam_hybrid_pca_dualcone", "palla_shifted_nmf"
                    ),
                },
            }
            low_snr_results[ctx][backend] = {
                "full_test": {k: _agg_metrics(v) for k, v in low_snr_full_folds.items() if v},
                "weak_35_stratum": {k: _agg_metrics(v) for k, v in low_snr_weak_folds.items() if v},
                # Backward-compatible top-level weak-stratum summary keys
                **{k: _agg_metrics(v) for k, v in low_snr_weak_folds.items() if v},
                "pooled_oof_wilcoxon_full": {
                    "pca_mp_shrunk_vs_uncalibrated_pca": _pseudobulk_paired_suite(
                        pooled_ls_full, "pca_mp_shrunk", "uncalibrated_pca"
                    ),
                    "cellseam_mp_shrunk_vs_unshrunk_hybrid": _pseudobulk_paired_suite(
                        pooled_ls_full, "cellseam_mp_shrunk", "unshrunk_hybrid"
                    ),
                },
                "pooled_oof_wilcoxon_weak35": {
                    "pca_mp_shrunk_vs_uncalibrated_pca": _pseudobulk_paired_suite(
                        pooled_ls_weak, "pca_mp_shrunk", "uncalibrated_pca"
                    ),
                    "cellseam_mp_shrunk_vs_unshrunk_hybrid": _pseudobulk_paired_suite(
                        pooled_ls_weak, "cellseam_mp_shrunk", "unshrunk_hybrid"
                    ),
                },
            }

            # --- Part B: Support-Set Redundancy Curation (25% vs 100%) ---
            sup_arm_names = ("random_25", "palla_fps_25", "cellseam_mp_dopt_25", "full_100")
            sup_arms: dict[str, list[dict[str, float]]] = {k: [] for k in sup_arm_names}
            pooled_sup: dict[str, dict[str, list[float]]] = {
                arm: {mk: [] for mk in pb_metric_keys} for arm in sup_arm_names
            }
            dopt_meta_list = []
            for f_idx, (tr_idx, te_idx) in enumerate(splits[:fold_limit]):
                X_tr, X_te = _build_fold_features(
                    ref_blocks, tr_idx, te_idx, x_pca_per_ref=24, seed=seed + f_idx
                )
                Y_tr, Y_te = Y_all[tr_idx], Y_all[te_idx]
                m_sub = max(32, round(0.25 * len(tr_idx)))

                idx_rnd = select_random(len(tr_idx), m_sub, seed=seed + f_idx)
                idx_fps = select_fps_effect(Y_tr, m_sub, n_pcs=16)
                idx_dopt, dopt_meta = select_mp_dopt(Y_tr, m_sub, X_train=X_tr)
                dopt_meta_list.append(
                    {
                        "erank_retention": dopt_meta["erank_retention"],
                        "cum_delta_logdet": dopt_meta["cum_delta_logdet"],
                    }
                )

                for name_s, idx_s in [
                    ("random_25", idx_rnd),
                    ("palla_fps_25", idx_fps),
                    ("cellseam_mp_dopt_25", idx_dopt),
                ]:
                    b_s = PCABasis(
                        n_components=min(k_comp, len(idx_s) - 1), random_state=seed + f_idx
                    )
                    Z_s = b_s.fit_transform(Y_tr[idx_s])
                    Z_p = _fit_predict_multicomponent(
                        X_tr[idx_s], Z_s, X_te, backend=backend, seed=seed + f_idx
                    )
                    Y_p = b_s.inverse_transform(Z_p)
                    sup_arms[name_s].append(evaluate_pseudobulk_predictions(Y_te, Y_p))
                    ps_s = evaluate_pseudobulk_per_sample(Y_te, Y_p)
                    for mk in pb_metric_keys:
                        pooled_sup[name_s][mk].extend(ps_s[mk])

                # Reuse exact 100% full-context PCA prediction from Part A (identical fold/seed!)
                m_full_pca, ps_full_pca = fold_full_pca_metrics[f_idx]
                sup_arms["full_100"].append(m_full_pca)
                for mk in pb_metric_keys:
                    pooled_sup["full_100"][mk].extend(ps_full_pca[mk])

            support_results[ctx][backend] = {
                "n_folds": fold_limit,
                "pct_train": 0.25,
                "arms": {k: _agg_metrics(v) for k, v in sup_arms.items()},
                "mp_dopt_erank_retention": float(
                    np.mean([d["erank_retention"] for d in dopt_meta_list])
                ),
                "mp_dopt_cum_delta_logdet": float(
                    np.mean([d["cum_delta_logdet"] for d in dopt_meta_list])
                ),
                "pooled_oof_wilcoxon": {
                    "mp_dopt_25_vs_random_25": _pseudobulk_paired_suite(
                        pooled_sup, "cellseam_mp_dopt_25", "random_25"
                    ),
                    "mp_dopt_25_vs_palla_fps_25": _pseudobulk_paired_suite(
                        pooled_sup, "cellseam_mp_dopt_25", "palla_fps_25"
                    ),
                },
            }

        # Fast 5-fold context-fraction sweep (0.10, 0.25, 0.50, 1.0) on Ridge for Fig 3 scaling curve
        if "ridge" in backends:
            frac_dict: dict[str, Any] = {}
            for frac in (0.10, 0.25, 0.50, 1.0):
                f_arms: dict[str, list[dict[str, float]]] = {
                    "random": [],
                    "palla_fps": [],
                    "cellseam_mp_dopt": [],
                }
                for f_idx, (tr_idx, te_idx) in enumerate(splits):
                    X_tr, X_te = _build_fold_features(
                        ref_blocks, tr_idx, te_idx, x_pca_per_ref=24, seed=seed + f_idx
                    )
                    Y_tr, Y_te = Y_all[tr_idx], Y_all[te_idx]
                    m_sub = len(tr_idx) if frac >= 0.999 else max(32, round(frac * len(tr_idx)))
                    if frac >= 0.999:
                        idx_full = np.arange(len(tr_idx))
                        b_s = PCABasis(n_components=min(n_components, len(idx_full) - 1), random_state=seed)
                        Z_s = b_s.fit_transform(Y_tr)
                        Y_p = b_s.inverse_transform(
                            _fit_predict_multicomponent(X_tr, Z_s, X_te, backend="ridge", seed=seed + f_idx)
                        )
                        m_f = evaluate_pseudobulk_predictions(Y_te, Y_p)
                        for arm_list in f_arms.values():
                            arm_list.append(m_f)
                    else:
                        idx_r = select_random(len(tr_idx), m_sub, seed=seed + f_idx)
                        idx_f = select_fps_effect(Y_tr, m_sub, n_pcs=16)
                        idx_d, _ = select_mp_dopt(Y_tr, m_sub, X_train=X_tr)
                        for k_s, idx_s in [("random", idx_r), ("palla_fps", idx_f), ("cellseam_mp_dopt", idx_d)]:
                            b_s = PCABasis(n_components=min(n_components, len(idx_s) - 1), random_state=seed)
                            Z_s = b_s.fit_transform(Y_tr[idx_s])
                            Y_p = b_s.inverse_transform(
                                _fit_predict_multicomponent(
                                    X_tr[idx_s], Z_s, X_te, backend="ridge", seed=seed + f_idx
                                )
                            )
                            f_arms[k_s].append(evaluate_pseudobulk_predictions(Y_te, Y_p))
                frac_dict[f"{frac:.2f}"] = {k_s: _agg_metrics(v) for k_s, v in f_arms.items()}
            support_fraction_sweep[ctx] = frac_dict

    # Correlation between a priori curation_advantage_index and realized MP-DOpt gain over FPS/Random
    cai_corr: dict[str, Any] = {}
    if len(cell_lines) >= 3:
        cai_vals = [float(curation_diagnostics[c]["curation_advantage_index"]) for c in cell_lines]
        for backend in backends:
            gain_vs_fps_relmse = [
                float(
                    support_results[c][backend]["arms"]["palla_fps_25"]["relmse_top20_de"]
                    - support_results[c][backend]["arms"]["cellseam_mp_dopt_25"]["relmse_top20_de"]
                )
                for c in cell_lines
            ]
            gain_vs_rnd_cos = [
                float(
                    support_results[c][backend]["arms"]["cellseam_mp_dopt_25"]["cosine_top20_de"]
                    - support_results[c][backend]["arms"]["random_25"]["cosine_top20_de"]
                )
                for c in cell_lines
            ]
            cai_corr[backend] = {
                "cai_values": dict(zip(cell_lines, cai_vals, strict=True)),
                "mp_dopt_relmse_gain_over_fps": dict(
                    zip(cell_lines, gain_vs_fps_relmse, strict=True)
                ),
                "mp_dopt_cosine_gain_over_random": dict(
                    zip(cell_lines, gain_vs_rnd_cos, strict=True)
                ),
                "pearson_cai_vs_relmse_gain_over_fps": float(
                    np.corrcoef(cai_vals, gain_vs_fps_relmse)[0, 1]
                )
                if np.std(gain_vs_fps_relmse) > 1e-12
                else 0.0,
            }

    return {
        "dataset": "arcinstitute/PIE_replogle_nadig_essential",
        "target_array": "delta_p.npy",
        "hvg_selection": f"fixed_dataset_top{n_hvgs}_eval_panel",
        "cell_lines": list(cell_lines),
        "backends": list(backends),
        "wallclock_seconds": float(time.perf_counter() - t_start),
        "a_priori_curation_regime": curation_diagnostics,
        "cai_vs_realized_gain": cai_corr,
        "experiment_1a_nmf_paradox": nmf_results,
        "experiment_1b_support_curation": support_results,
        "experiment_1b_fraction_sweep_ridge": support_fraction_sweep,
        "experiment_1c_low_snr_cd4_regime": low_snr_results,
    }


def run_singlecell_benchmark(
    kang_path: str | Path,
    haber_path: str | Path,
    *,
    backends: tuple[str, ...] = ("ridge", "catboost", "tabicl"),
    n_hvgs: int = 2000,
    n_pca: int = 50,
    seed: int = 42,
) -> dict[str, Any]:
    """Scale 1 live benchmark on real Kang 2018 PBMC IFN-beta & Haber 2017 Pathogens."""
    t0 = time.perf_counter()

    # --- A. Kang 2018 PBMC IFN-beta (Source: CD4 T cells -> 5 target immune cell types) ---
    ak = ad.read_h5ad(kang_path)
    X_k = normalize_log1p(_to_dense(ak.X))
    hvg_k = select_hvgs(X_k, n_top=n_hvgs)
    X_k = X_k[:, hvg_k]
    ct_k = ak.obs["cell_type"].astype(str).to_numpy()
    lbl_k = ak.obs["label"].astype(str).to_numpy()

    src_ct = "CD4 T cells"
    tgt_cts = [
        "CD14+ Monocytes",
        "B cells",
        "NK cells",
        "CD8 T cells",
        "FCGR3A+ Monocytes",
    ]
    src_ctrl_k = X_k[(ct_k == src_ct) & (lbl_k == "ctrl")]
    src_pert_k = X_k[(ct_k == src_ct) & (lbl_k == "stim")]

    kang_results: dict[str, Any] = {}
    for backend in backends:
        k_dim = 16 if backend == "tabicl" else n_pca
        per_ct = {}
        for tct in tgt_cts:
            tc = X_k[(ct_k == tct) & (lbl_k == "ctrl")]
            tp = X_k[(ct_k == tct) & (lbl_k == "stim")]
            per_ct[tct] = run_singlecell_transfer_comparison(
                src_ctrl_k, src_pert_k, tc, tp, n_pca=k_dim, backend=backend, seed=seed
            )
        # Aggregate across all 5 target immune cell types
        agg = {}
        for arm in ("palla_ctrl_pca_nn", "palla_ctrl_pca_ot", "cellseam_aug_pca_ot", "cellseam_rn_ot"):
            keys = per_ct[tgt_cts[0]][arm].keys()
            agg[arm] = {k: float(np.mean([per_ct[c][arm][k] for c in tgt_cts])) for k in keys}
        agg["mean_src_pfr_erased_by_ctrl_pca"] = float(
            np.mean([per_ct[c]["source_epistemic_cert"]["src_pfr"] for c in tgt_cts])
        )
        agg["mean_tgt_true_pfr_in_ctrl_pca"] = float(
            np.mean([per_ct[c]["source_epistemic_cert"]["tgt_true_pfr_in_ctrl_pca"] for c in tgt_cts])
        )
        kang_results[backend] = {"aggregate_5_celltypes": agg, "per_cell_type": per_ct}

    # --- B. Haber 2017 Intestinal Epithelium (3 pathogens x 4 target cell types = 12 transfers) ---
    ah = ad.read_h5ad(haber_path)
    X_h = normalize_log1p(_to_dense(ah.X))
    hvg_h = select_hvgs(X_h, n_top=n_hvgs)
    X_h = X_h[:, hvg_h]
    ct_h = ah.obs["cell_label"].astype(str).to_numpy()
    cond_h = ah.obs["condition"].astype(str).to_numpy()

    h_src = "TA.Early"
    h_tgts = ["Stem", "Enterocyte.Progenitor", "Enterocyte", "TA"]
    h_conds = ["Salmonella", "Hpoly.Day3", "Hpoly.Day10"]

    haber_results: dict[str, Any] = {}
    for backend in [b for b in backends if b in ("ridge", "catboost")]:
        cases = {}
        p_ot_list, p_rn_list = [], []
        d_ot_list, d_rn_list = [], []
        s_ot_list, s_rn_list = [], []
        pfr_list = []
        for cond in h_conds:
            sc_ = X_h[(ct_h == h_src) & (cond_h == "Control")]
            sp_ = X_h[(ct_h == h_src) & (cond_h == cond)]
            for tct in h_tgts:
                tc_ = X_h[(ct_h == tct) & (cond_h == "Control")]
                tp_ = X_h[(ct_h == tct) & (cond_h == cond)]
                if min(len(sc_), len(sp_), len(tc_), len(tp_)) < 30:
                    continue
                res = run_singlecell_transfer_comparison(
                    sc_, sp_, tc_, tp_, n_pca=40, backend=backend, seed=seed
                )
                cases[f"{cond}|{tct}"] = res
                p_ot_list.append(res["palla_ctrl_pca_ot"]["pearson_delta"])
                p_rn_list.append(res["cellseam_rn_ot"]["pearson_delta"])
                d_ot_list.append(res["palla_ctrl_pca_ot"]["de_direction_match"])
                d_rn_list.append(res["cellseam_rn_ot"]["de_direction_match"])
                s_ot_list.append(res["palla_ctrl_pca_ot"]["de_spearman_top100"])
                s_rn_list.append(res["cellseam_rn_ot"]["de_spearman_top100"])
                pfr_list.append(res["source_epistemic_cert"]["src_pfr"])

        haber_results[backend] = {
            "n_transfers": len(cases),
            "mean_src_pfr": float(np.mean(pfr_list)),
            "wilcoxon_pearson_rn_vs_ot": paired_wilcoxon_report(p_rn_list, p_ot_list),
            "wilcoxon_dir_rn_vs_ot": paired_wilcoxon_report(d_rn_list, d_ot_list),
            "wilcoxon_spearman_rn_vs_ot": paired_wilcoxon_report(s_rn_list, s_ot_list),
            "cases": cases,
        }

    return {
        "wallclock_seconds": float(time.perf_counter() - t0),
        "kang_2018_pbmc_ifnb": kang_results,
        "haber_2017_pathogens": haber_results,
    }


def run_simplex_benchmark(
    smillie_path: str | Path,
    *,
    backends: tuple[str, ...] = ("ridge", "catboost", "tabicl"),
    n_folds: int = 5,
    seed: int = 42,
) -> dict[str, Any]:
    """Scale 4 live compositional simplex benchmark on Smillie Human UC (51 cell types).

    Task (strictly subject-disjoint GroupKFold):
      Predict a biopsy's 51-cell-type proportion vector on `Delta^{50}` from
      subject-level tissue covariates (Location, Health state, and leave-one-compartment-out
      paired composition features where available), proving exact simplex conservation
      vs Palla's unconstrained PCA regression.
    """
    t0 = time.perf_counter()
    a = ad.read_h5ad(smillie_path)
    counts = _to_dense(a.X)
    row_sums = np.maximum(counts.sum(axis=1, keepdims=True), 1.0)
    P = (counts / row_sums).astype(np.float64)

    # Build paired cross-compartment (Epi <-> LP) features strictly per subject
    # (for each sample, input = one-hot Health + Location + paired other-location mean
    # composition of the SAME subject when present, zero-imputed otherwise -- strictly
    # split by Subject via GroupKFold so zero subject leakage!)
    subjects = a.obs["Subject"].astype(str).to_numpy()
    locations = a.obs["Location"].astype(str).to_numpy()
    healths = a.obs["Health"].astype(str).to_numpy()

    loc_cats = sorted(set(locations.tolist()))
    hlt_cats = sorted(set(healths.tolist()))

    # Compute each subject's mean composition per location
    subj_loc_mean: dict[tuple[str, str], np.ndarray] = {}
    for s in set(subjects.tolist()):
        for loc in loc_cats:
            m = (subjects == s) & (locations == loc)
            if m.sum() > 0:
                subj_loc_mean[(s, loc)] = P[m].mean(axis=0)

    X_rows = []
    for i in range(len(P)):
        loc_oh = [1.0 if locations[i] == c else 0.0 for c in loc_cats]
        hlt_oh = [1.0 if healths[i] == c else 0.0 for c in hlt_cats]
        other_loc = "Epi" if locations[i] == "LP" else "LP"
        other_p = subj_loc_mean.get((subjects[i], other_loc))
        has_other = 1.0 if other_p is not None else 0.0
        other_vec = other_p.tolist() if other_p is not None else [0.0] * P.shape[1]
        X_rows.append(loc_oh + hlt_oh + [has_other] + other_vec)

    X = np.asarray(X_rows, dtype=np.float32)
    gkf = GroupKFold(n_splits=n_folds)

    results_by_backend: dict[str, Any] = {}
    wilcoxon_by_backend: dict[str, Any] = {}
    arm_names = (
        "mean_baseline",
        "palla_unconstrained_pca",
        "simplex_projected_pca",
        "cellseam_clr_raw",
        "cellseam_clr_cal",
        "cellseam_clr_simplex",
    )
    metric_keys = ("spearman", "pearson", "r2", "jsd", "aitchison_l2")

    for backend in backends:
        arms_folds: dict[str, list[dict[str, Any]]] = {k: [] for k in arm_names}
        pooled_per_sample: dict[str, dict[str, list[float]]] = {
            arm: {mk: [] for mk in metric_keys} for arm in arm_names
        }
        for f_idx, (tr_idx, te_idx) in enumerate(gkf.split(X, P, groups=subjects)):
            fold_res = run_simplex_fold_comparison(
                X[tr_idx],
                P[tr_idx],
                X[te_idx],
                P[te_idx],
                n_pca=12,
                backend=backend,
                seed=seed + f_idx,
                groups_tr=subjects[tr_idx],
                include_per_sample=True,
            )
            per_s = fold_res.pop("per_sample")
            for arm_k in arm_names:
                arms_folds[arm_k].append(fold_res[arm_k])
                for mk in metric_keys:
                    pooled_per_sample[arm_k][mk].extend(per_s[arm_k][mk])

        agg = {}
        for arm_k, mlist in arms_folds.items():
            keys = mlist[0].keys()
            agg[arm_k] = {
                k: (
                    bool(all(m[k] for m in mlist))
                    if isinstance(mlist[0][k], bool)
                    else float(np.mean([m[k] for m in mlist]))
                )
                for k in keys
            }
        results_by_backend[backend] = agg

        def _paired_suite(
            new_arm: str,
            base_arm: str,
            _ps: dict[str, dict[str, list[float]]] = pooled_per_sample,
        ) -> dict[str, Any]:
            reps = {
                "spearman": paired_wilcoxon_report(
                    _ps[new_arm]["spearman"],
                    _ps[base_arm]["spearman"],
                ),
                "pearson": paired_wilcoxon_report(
                    _ps[new_arm]["pearson"],
                    _ps[base_arm]["pearson"],
                ),
                "r2": paired_wilcoxon_report(
                    _ps[new_arm]["r2"],
                    _ps[base_arm]["r2"],
                ),
                "jsd_reduction": paired_wilcoxon_report(
                    _ps[base_arm]["jsd"],
                    _ps[new_arm]["jsd"],
                ),
                "aitchison_l2_reduction": paired_wilcoxon_report(
                    _ps[base_arm]["aitchison_l2"],
                    _ps[new_arm]["aitchison_l2"],
                ),
            }
            pvals = [reps[m]["wilcoxon_p"] for m in reps]
            fdr = benjamini_hochberg_fdr(pvals, alpha=0.05)
            return {
                "metrics": reps,
                "bh_fdr": {
                    "metric_order": list(reps.keys()),
                    **fdr,
                },
            }

        wilcoxon_by_backend[backend] = {
            "n_biopsies": int(P.shape[0]),
            "clr_simplex_vs_palla_pca": _paired_suite(
                "cellseam_clr_simplex", "palla_unconstrained_pca"
            ),
            "clr_simplex_vs_projected_pca": _paired_suite(
                "cellseam_clr_simplex", "simplex_projected_pca"
            ),
            "clr_cal_vs_palla_pca": _paired_suite(
                "cellseam_clr_cal", "palla_unconstrained_pca"
            ),
            "clr_cal_vs_projected_pca": _paired_suite(
                "cellseam_clr_cal", "simplex_projected_pca"
            ),
        }

    return {
        "dataset": "smillie_2019_uc_51_celltypes",
        "n_samples": int(P.shape[0]),
        "n_cell_types": int(P.shape[1]),
        "n_subjects": len(set(subjects.tolist())),
        "cv_protocol": f"{n_folds}-fold strict subject-disjoint GroupKFold",
        "wallclock_seconds": float(time.perf_counter() - t0),
        "results": results_by_backend,
        "pooled_oof_wilcoxon_n133": wilcoxon_by_backend,
    }
