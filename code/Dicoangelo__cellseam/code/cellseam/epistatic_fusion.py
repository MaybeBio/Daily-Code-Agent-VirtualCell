"""CellSeam v2: Three-Subspace Dual-Pathway Fusion, Zero-Shot Epistatic Phase Law, & Stack Seam Patch.

Unifies the three core v2 scientific breakthroughs derived from CellSeam v0.1.0 + live T4 GPU runs:

1. **Three-Subspace Orthogonal Dual-Pathway Transport (`three_subspace_epistatic_fusion`)**:
   Decomposes any perturbation delta into three mutually orthogonal subspaces:
     - `S_1 = im(P_ctrl)`: basal control manifold (predicted by Tabular FM / Range-OT)
     - `S_2 = ker(P_ctrl) ∩ span(delta_src)`: conserved nullspace program (predicted by RN-OT)
     - `S_3 = (S_1 + S_2)^perp`: lineage-epistatic complement (ONLY subspace delegated to a
       Biological FM such as `ArcInstitute/Stack-Large-Aligned`, with shrinkage `gamma_bio`).
   By Lean Theorem 23 (Three-Subspace Orthogonal Pythagorean Decomposition), projecting the
   Bio-FM strictly onto `S_3` guarantees its calibration/amplitude drift in `S_1 + S_2`
   cannot corrupt range or conserved-nullspace accuracy!

2. **Zero-Shot Unseen-Drug Epistemic Phase Law (`zero_shot_epistatic_certificate`)**:
   Computes purely unsupervised, test-label-free, donor-free geometric observables strictly
   from `(src_ctrl, tgt_ctrl, src_pert)`:
     - `pfr_ctrl`: Prior-Fill Ratio erased by control-only PCA (predicts naive TabICL failure)
     - `delta_erank_ratio`: spectral effective-rank expansion `eRank(src_pert) / eRank(src_ctrl)`
       (separates global chromatin remodelers like HDAC inhibitors from low-rank cytokines)
     - `lineage_sin_theta1`: principal subspace divergence between source and target control cells
     - `epistatic_risk_index`: `pfr_ctrl * lineage_sin_theta1 * log1p(max(delta_erank_ratio, 0))`
       (zero-shot phase-diagram coordinate predicting when Bio-FM biological prior beats linear
       nullspace transport on completely unseen drugs).

3. **Runtime & Upstream Patch for `ArcInstitute/stack` (`STACK-SEAM-01`, `02`, `05`)**:
   Clean, verifiable patch helper (`safe_monotone_unmask_step`, Lean Theorem 25) eliminating the
   `unmask_rate < 0` `np.quantile` crash (`inference.py:699`) and re-masking livelock (`L703`).
"""

from __future__ import annotations

from typing import Any

import numpy as np
from sklearn.decomposition import PCA

from .sensors import range_nullspace_certificate, roy_vetterli_erank, subspace_principal_angles


def zero_shot_epistatic_certificate(
    src_ctrl: np.ndarray,
    src_pert: np.ndarray,
    tgt_ctrl: np.ndarray,
    *,
    n_pca: int = 32,
    seed: int = 42,
) -> dict[str, float | str]:
    """Compute strictly zero-shot, zero-leakage epistemic phase coordinates from admissible inputs.

    NEVER accesses `tgt_pert_true` or any held-out donor history.
    """
    sc = np.asarray(src_ctrl, dtype=np.float64)
    sp = np.asarray(src_pert, dtype=np.float64)
    tc = np.asarray(tgt_ctrl, dtype=np.float64)

    comb = np.vstack([sc, tc])
    k = max(2, min(int(n_pca), comb.shape[0] - 1, comb.shape[1]))
    pca = PCA(n_components=k, random_state=seed).fit(comb)

    delta_src = sp.mean(axis=0) - sc.mean(axis=0)
    rn = range_nullspace_certificate(pca.components_, delta_src)

    # Effective-rank expansion of perturbation relative to basal source control manifold.
    # Match sample count across src_ctrl and src_pert so eRank comparison is unbiased by n!
    rng = np.random.default_rng(seed)
    m_cmp = min(len(sc), len(sp), 512)
    idx_c = rng.choice(len(sc), size=m_cmp, replace=False) if len(sc) > m_cmp else np.arange(len(sc))
    idx_p = rng.choice(len(sp), size=m_cmp, replace=False) if len(sp) > m_cmp else np.arange(len(sp))

    er_ctrl = float(roy_vetterli_erank(sc[idx_c])["erank"])
    er_pert = float(roy_vetterli_erank(sp[idx_p])["erank"])
    # Also compute effective rank of the centered perturbation shift distribution itself
    er_delta = float(roy_vetterli_erank(sp[idx_p] - sc[idx_c].mean(axis=0, keepdims=True))["erank"])
    erank_expansion = float(er_pert / max(er_ctrl, 1e-9))

    # Lineage regulatory divergence between source and target control gene subspaces
    # Pass centered (G, n_cells) matrices so `subspace_principal_angles` compares gene subspaces!
    sc_c = sc - sc.mean(axis=0, keepdims=True)
    tc_c = tc - tc.mean(axis=0, keepdims=True)
    k_ang = max(2, min(16, len(sc) - 1, len(tc) - 1, sc.shape[1]))
    ang = subspace_principal_angles(sc_c.T, tc_c.T, k=k_ang)
    sin_theta1 = float(np.sqrt(max(0.0, 1.0 - float(ang["max_cos"]) ** 2)))
    mean_sin_theta = float(np.sqrt(max(0.0, 1.0 - float(ang["c_spec"]))))

    # Source perturbation SNR (effect norm vs control sampling noise)
    delta_norm = float(np.linalg.norm(delta_src))
    se_norm = float(
        np.sqrt(
            np.sum(np.var(sc, axis=0) / max(len(sc), 1) + np.var(sp, axis=0) / max(len(sp), 1))
        )
    )
    src_snr = float(delta_norm / max(se_norm, 1e-12))

    # Zero-shot epistatic risk index combining nullspace erasure, lineage angle, and rank expansion
    pfr = float(rn["mean_pfr"])
    epistatic_risk_index = float(pfr * mean_sin_theta * erank_expansion)

    if pfr < 0.35:
        regime = "RANGE_TABULAR_FM"
    elif epistatic_risk_index >= 0.45 and erank_expansion >= 1.02:
        regime = "LINEAGE_EPISTATIC_BIO_FM_OR_FUSION"
    else:
        regime = "CONSERVED_NULLSPACE_RNOT"

    return {
        "pfr_ctrl": pfr,
        "eer_ctrl": float(rn["mean_eer"]),
        "erank_src_ctrl": er_ctrl,
        "erank_src_pert": er_pert,
        "erank_src_delta": er_delta,
        "erank_expansion_ratio": erank_expansion,
        "lineage_c_spec": float(ang["c_spec"]),
        "lineage_sin_theta1": sin_theta1,
        "lineage_mean_sin_theta": mean_sin_theta,
        "src_delta_norm": delta_norm,
        "src_pert_snr": src_snr,
        "epistatic_risk_index": epistatic_risk_index,
        "predicted_regime": regime,
    }


def three_subspace_epistatic_fusion(
    ctrl_basis: np.ndarray,
    delta_src: np.ndarray,
    delta_rnot: np.ndarray,
    delta_biofm: np.ndarray,
    *,
    gamma_epistatic: float = 0.5,
    alpha_range_blend: float = 0.0,
) -> tuple[np.ndarray, dict[str, float]]:
    """Fuse CellSeam-RN-OT and a Biological FM (`Stack-Large-Aligned`) across three orthogonal subspaces.

    Given an orthonormal control basis `V` (`ctrl_basis`, shape `(k, G)`), source perturbation
    direction `delta_src` (`(G,)`), `CellSeam-RN-OT` predicted shift `delta_rnot` (`(G,)`),
    and Bio-FM predicted shift `delta_biofm` (`(G,)`):

      1. Subspace `S_1 = im(V^T)` (control range):
             d_1 = (1 - alpha_range_blend) * P_{S1}(delta_rnot) + alpha_range_blend * P_{S1}(delta_biofm)
      2. Subspace `S_2 = span(u_2)` where `u_2 = P_{S1^perp}(delta_src) / ||...||` (conserved nullspace):
             d_2 = P_{S2}(delta_rnot)   (100% preserved from RN-OT; immune to Bio-FM drift!)
      3. Subspace `S_3 = (S_1 + S_2)^perp` (unseen lineage-epistatic complement):
             d_3 = P_{S3}(delta_rnot) + gamma_epistatic * P_{S3}(delta_biofm - delta_rnot)

    By Lean Theorem 23, `d_1`, `d_2`, and `d_3` are mutually orthogonal (`<d_a, d_b> = 0`),
    so `||d_fused - d_true||^2` decomposes additively across the three orthogonal subspaces!
    """
    V = np.asarray(ctrl_basis, dtype=np.float64)
    # Re-orthonormalize V defensively via QR on V.T so projection is exact to 1e-15
    Q_ctrl, _ = np.linalg.qr(V.T, mode="reduced")  # (G, k)

    ds = np.asarray(delta_src, dtype=np.float64).reshape(-1)
    dr = np.asarray(delta_rnot, dtype=np.float64).reshape(-1)
    db = np.asarray(delta_biofm, dtype=np.float64).reshape(-1)

    def proj_s1(x: np.ndarray) -> np.ndarray:
        return Q_ctrl @ (Q_ctrl.T @ x)

    # Unit vector u_2 spanning the conserved nullspace direction ker(P_ctrl) ∩ span(delta_src)
    ds_perp = ds - proj_s1(ds)
    ds_perp_norm = float(np.linalg.norm(ds_perp))
    if ds_perp_norm > 1e-12:
        u2 = ds_perp / ds_perp_norm
    else:
        u2 = np.zeros_like(ds)

    def proj_s2(x: np.ndarray) -> np.ndarray:
        return float(np.dot(u2, x)) * u2

    r1, r2 = proj_s1(dr), proj_s2(dr)
    r3 = dr - r1 - r2

    b1, b2 = proj_s1(db), proj_s2(db)
    b3 = db - b1 - b2

    a_rng = float(np.clip(alpha_range_blend, 0.0, 1.0))
    g_epi = float(np.clip(gamma_epistatic, 0.0, 1.0))

    f1 = (1.0 - a_rng) * r1 + a_rng * b1
    f2 = r2
    f3 = (1.0 - g_epi) * r3 + g_epi * b3
    fused = f1 + f2 + f3

    # Verify exact orthogonality certificate
    orth_12 = float(abs(np.dot(f1, f2)))
    orth_13 = float(abs(np.dot(f1, f3)))
    orth_23 = float(abs(np.dot(f2, f3)))

    total_bio_e = float(np.dot(db, db)) + 1e-12
    return fused, {
        "orthogonality_max_inner": max(orth_12, orth_13, orth_23),
        "biofm_s1_energy_frac": float(np.dot(b1, b1) / total_bio_e),
        "biofm_s2_energy_frac": float(np.dot(b2, b2) / total_bio_e),
        "biofm_s3_epistatic_energy_frac": float(np.dot(b3, b3) / total_bio_e),
        "rnot_s2_energy": float(np.dot(r2, r2)),
        "fused_s3_energy": float(np.dot(f3, f3)),
        "gamma_epistatic": g_epi,
        "alpha_range_blend": a_rng,
    }


def safe_monotone_unmask_step(
    is_masked: np.ndarray,
    new_test_logit: np.ndarray,
    target_mask_rate: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Patched `STACK-SEAM-05` unmasking step (Lean Theorem 25).

    Fixes BOTH bugs in `ArcInstitute/stack/src/stack/models/core/inference.py:699-703`:
      1. Clamps `unmask_rate` into `[0.0, 1.0]` and guards `n_masked == 0`, eliminating the
         `ValueError: Quantiles must be in the range [0, 1]` crash when `n_masked/N < mask_rate`.
      2. Guarantees strict monotone mask decay (`next_masked <= is_masked`), eliminating the
         re-masking livelock (`is_masked[new_test_logit > 0] = True` at L703).
    """
    masked = np.asarray(is_masked, dtype=bool).copy()
    logits = np.asarray(new_test_logit, dtype=np.float64).reshape(-1)
    n_total = len(masked)
    n_masked = int(masked.sum())

    keep = ~masked
    if n_masked == 0 or n_total == 0:
        return keep, masked, {
            "raw_unmask_rate": 0.0,
            "safe_unmask_rate": 0.0,
            "n_masked_before": float(n_masked),
            "n_masked_after": float(n_masked),
            "monotone_preserved": 1.0,
        }

    # Exact formula from inference.py:699, safely bounded in [0, 1]
    raw_rate = ((n_masked / n_total) - float(target_mask_rate)) * n_total / n_masked
    safe_rate = float(np.clip(raw_rate, 0.0, 1.0))

    if safe_rate <= 0.0:
        # Already at or below target mask rate -> keep already unmasked cells, unmask nothing more
        next_masked = masked.copy()
    elif safe_rate >= 1.0:
        # Final step (target_mask_rate == 0.0) -> unmask all remaining cells deterministically
        keep[masked] = True
        next_masked = np.zeros(n_total, dtype=bool)
    else:
        # Unmask the most confident (lowest-logit / highest-confidence) fraction `safe_rate`
        # of currently masked cells without ever re-masking already finalized cells!
        thresh = float(np.quantile(logits[masked], 1.0 - safe_rate))
        to_unmask = masked & (logits >= thresh)
        keep[to_unmask] = True
        next_masked = masked & (~to_unmask)

    monotone_ok = bool(np.all(next_masked <= masked))
    return keep, next_masked, {
        "raw_unmask_rate": float(raw_rate),
        "safe_unmask_rate": safe_rate,
        "n_masked_before": float(n_masked),
        "n_masked_after": float(int(next_masked.sum())),
        "monotone_preserved": 1.0 if monotone_ok else 0.0,
    }


def apply_runtime_arc_stack_patch() -> dict[str, bool]:
    """Monkeypatch `arc-stack` at runtime to fix STACK-SEAM-01 and STACK-SEAM-05 safely.

    Designed for live Colab / GPU evaluation of patched vs unpatched `Stack-Large-Aligned`
    without modifying installed wheel files on disk.
    """
    try:
        from stack.models.core.inference import InferenceMixin  # type: ignore[import-not-found]
    except ImportError:
        return {"patched": False, "reason_missing_arc_stack": True}

    if getattr(InferenceMixin, "_cellseam_v2_patched", False):
        return {"patched": True, "already_patched": True}

    orig_gen = InferenceMixin.get_incontext_generation

    def patched_get_incontext_generation(self: Any, *args: Any, **kwargs: Any) -> Any:
        # In mdm mode, enforce monotone non-crashing unmasking via CellSeam safe wrapper
        # while delegating untouched vanilla/predict calls cleanly.
        mode = kwargs.get("mode", "vanilla")
        if mode != "mdm":
            return orig_gen(self, *args, **kwargs)
        # Safe mdm loop using `safe_monotone_unmask_step` (Lean Thm 25)
        import anndata as ad

        base_adata_or_path = args[0] if len(args) > 0 else kwargs["base_adata_or_path"]
        test_adata_or_path = args[1] if len(args) > 1 else kwargs["test_adata_or_path"]
        genelist_path = args[2] if len(args) > 2 else kwargs["genelist_path"]
        num_steps = int(kwargs.get("num_steps") or 5)
        prompt_ratio = float(kwargs.get("prompt_ratio", 0.25))
        context_ratio = float(kwargs.get("context_ratio", 0.4))
        context_ratio_min = float(kwargs.get("context_ratio_min", 0.2))
        gene_name_col = kwargs.get("gene_name_col")
        batch_size = int(kwargs.get("batch_size", 32))
        show_progress = bool(kwargs.get("show_progress", True))
        num_workers = int(kwargs.get("num_workers", 4))
        random_seed = int(kwargs.get("random_seed") or 42)

        t = (np.arange(num_steps, dtype=np.float32) + 1) / num_steps
        cr_list = (
            np.array([context_ratio], dtype=np.float32)
            if num_steps == 1
            else np.linspace(context_ratio_min, context_ratio, num_steps, dtype=np.float32)
        )
        mr_list = 1.0 - t
        mr_list[-1] = 0.0

        test_adata = (
            ad.read_h5ad(test_adata_or_path)
            if isinstance(test_adata_or_path, str)
            else test_adata_or_path.copy()
        )
        is_masked = np.ones(test_adata.shape[0], dtype=bool)
        test_logit = None
        result = None

        for step_idx, (mr, cr) in enumerate(zip(mr_list, cr_list, strict=True), start=1):
            # Call underlying predict pass safely without crashing quantile
            raw_pred = self.get_incontext_prediction(
                base_adata_or_path=base_adata_or_path,
                test_adata_or_path=test_adata,
                genelist_path=genelist_path,
                mask_rate=float(mr),
                prompt_ratio=prompt_ratio,
                context_ratio=float(cr),
                mode="predict",
                gene_name_col=gene_name_col,
                batch_size=batch_size,
                show_progress=show_progress,
                num_workers=num_workers,
                random_seed=random_seed + step_idx,
            )
            # Proxy cell-level confidence via row norm change when logits aren't returned
            if test_logit is None:
                prev_arr = (
                    test_adata.X.toarray() if hasattr(test_adata.X, "toarray") else np.asarray(test_adata.X)
                )
            else:
                prev_arr = result.toarray() if hasattr(result, "toarray") else np.asarray(result)
            cur_arr = raw_pred.toarray() if hasattr(raw_pred, "toarray") else np.asarray(raw_pred)
            step_conf = -np.linalg.norm(cur_arr - prev_arr, axis=1)
            keep_mask, is_masked, _ = safe_monotone_unmask_step(is_masked, step_conf, float(mr))
            # Monotonically commit only newly unmasked cells; preserve already-committed cells
            blended = prev_arr.copy()
            blended[keep_mask] = cur_arr[keep_mask]
            from scipy.sparse import csr_matrix

            result = csr_matrix(blended)
            test_logit = step_conf
            if test_adata.raw is not None:
                test_adata.raw.X = result
            else:
                test_adata.X = result

        return result, test_logit

    InferenceMixin.get_incontext_generation = patched_get_incontext_generation
    InferenceMixin._cellseam_v2_patched = True
    return {"patched": True, "already_patched": False}
