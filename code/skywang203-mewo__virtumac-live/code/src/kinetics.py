"""Unified 100% blind polarization kinetics and Virtual Pathway Blockade model.

Both built-in test FOVs and custom uploaded 2h microscopy images execute the
exact same inference pathway with zero hardcoded group-label shortcuts:
1. Soft 4-state posterior over ``(M0, M1, M2, BLK)`` via Gaussian RBF distances
   in the DINOv2 ``FluoNorm`` UMAP manifold.
2. Continuous 18h wet-lab statistical anchors modulated by single-cell P(M2).
3. Interactive ``Virtual Pathway Blockade`` perturbation (0% -> 100%).
4. Parametric Hill kinetics where pioneer cells deform ahead of bystanders.
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np

from .config import AssetBundle, STATE_KEYS


def _normalized_hill(t_val: float, t50_arr: np.ndarray, slope: float) -> np.ndarray:
    """Normalized sigmoidal Hill trajectory mapping t in [2h, 18h] to [0, 1]."""
    rt = 1.0 / (1.0 + np.exp(-slope * (t_val - t50_arr)))
    r2 = 1.0 / (1.0 + np.exp(-slope * (2.0 - t50_arr)))
    r18 = 1.0 / (1.0 + np.exp(-slope * (18.0 - t50_arr)))
    return np.clip((rt - r2) / np.maximum(r18 - r2, 1e-5), 0.0, 1.0)


def compute_kinetics_and_morph_params(
    state: Dict[str, Any],
    time_h: float,
    blockade_pct: float,
    assets: AssetBundle,
) -> Dict[str, Any]:
    """Compute blind 2h -> 18h kinetics and per-cell morphing drives.

    Args:
        state: Active FOV state dictionary (demo or custom upload).
        time_h: Simulation timestamp in hours (2.0 to 18.0).
        blockade_pct: Virtual Pathway Blockade strength in percent (0.0 to 100.0).
        assets: Loaded runtime ``AssetBundle``.

    Returns:
        Dictionary of per-cell morphing drives, temporal progress arrays,
        kinetics curves, effective MIL score, and blind latent posterior.
    """
    alpha = float(np.clip(blockade_pct / 100.0, 0.0, 1.0))
    cell_p = state["cell_probs"].astype(np.float32)
    rel_attn = state["cell_rel_attn"].astype(np.float32)
    p_mil = float(state["fov_prob_mil"])
    gt = assets.gt_anchors

    # 1) Purely blind 4-state soft posterior from UMAP manifold centroid distances
    fov_centroid = state["umap_xy"].mean(axis=0)
    d2 = np.array(
        [
            float(np.sum((fov_centroid - assets.umap_centroids[k]) ** 2))
            for k in STATE_KEYS
        ],
        dtype=np.float32,
    )
    logits_u = -d2 / 2.2
    logits_u -= logits_u.max()
    w_u = np.exp(logits_u)
    w_u = w_u / (w_u.sum() + 1e-8)
    latent_post = dict(zip(STATE_KEYS, w_u.tolist()))

    # 2) Continuous 18h ground-truth anchors + single-cell P(M2) heterogeneity
    arg_anchors = np.array([gt["ARG1"][k]["mean"] for k in STATE_KEYS], dtype=np.float32)
    inos_anchors = np.array([gt["INOS"][k]["mean"] for k in STATE_KEYS], dtype=np.float32)
    fov_arg_base = float(np.dot(w_u, arg_anchors))
    fov_inos_base = float(np.dot(w_u, inos_anchors))

    p_centered = cell_p - float(cell_p.mean())
    base_arg_18 = np.clip(fov_arg_base + 32.0 * p_centered, 0.5, 130.0)
    base_inos_18 = np.clip(fov_inos_base - 24.0 * p_centered, 0.5, 130.0)

    # 3) Virtual Pathway Blockade modulates anti-inflammatory responsive cells
    m2_resp_cell = np.clip((cell_p - 0.35) / 0.65, 0.0, 1.0)
    block_eff = alpha * float(
        np.clip(0.15 + 0.85 * (latent_post["M2"] + 0.35 * latent_post["BLK"]), 0.0, 1.0)
    )

    drop_frac = float(gt["ARG1"]["blockade_drop_pct"]) / 100.0
    inc_frac = float(gt["INOS"]["blockade_increase_pct"]) / 100.0
    target_arg_18 = base_arg_18 * (1.0 - block_eff * drop_frac * m2_resp_cell)
    target_inos_18 = np.clip(
        base_inos_18 * (1.0 + block_eff * inc_frac * m2_resp_cell),
        0.0,
        130.0,
    )

    # 4) Continuous biomechanical morph drive in [-1, +1]
    #    +1.0: M2 spindle elongation; 0.0: M0 baseline; -0.9: M1/Blockade rounding
    base_state_drives = np.array([0.05, -0.88, 1.00, -0.92], dtype=np.float32)
    fov_drive = float(np.dot(w_u, base_state_drives))
    raw_cell_drives = fov_drive + 0.35 * p_centered
    cell_drives = np.clip(
        raw_cell_drives * (1.0 - 1.95 * block_eff * m2_resp_cell),
        -1.05,
        1.15,
    )

    # 5) Pioneer-first parametric Hill trajectories (cytoskeleton precedes IF markers)
    p10 = float(np.percentile(rel_attn, 10))
    p95 = float(np.percentile(rel_attn, 95))
    attn_rank = np.clip((rel_attn - p10) / (p95 - p10 + 1e-6), 0.0, 1.0)

    t50_morph = 8.5 - 4.0 * attn_rank
    morph_prog_cell = _normalized_hill(time_h, t50_morph, 0.65)

    t50_if = 11.2 - 5.0 * attn_rank
    if_prog_cell = _normalized_hill(time_h, t50_if, 0.55)

    arg_now_cell = target_arg_18 * if_prog_cell
    inos_now_cell = target_inos_18 * if_prog_cell

    t_grid = np.linspace(2.0, 18.0, 33)
    arg_curve = np.array(
        [float((target_arg_18 * _normalized_hill(float(tg), t50_if, 0.55)).mean()) for tg in t_grid],
        dtype=np.float32,
    )
    inos_curve = np.array(
        [float((target_inos_18 * _normalized_hill(float(tg), t50_if, 0.55)).mean()) for tg in t_grid],
        dtype=np.float32,
    )

    eff_p_mil = float(
        np.clip(
            p_mil * (1.0 - 0.72 * block_eff) if p_mil > 0.5 else p_mil * (1.0 - 0.25 * block_eff),
            0.01,
            0.99,
        )
    )

    return {
        "cell_drives": cell_drives.astype(np.float32),
        "morph_prog_cell": morph_prog_cell.astype(np.float32),
        "arg_now_cell": arg_now_cell.astype(np.float32),
        "inos_now_cell": inos_now_cell.astype(np.float32),
        "arg_now_fov": float(arg_now_cell.mean()),
        "inos_now_fov": float(inos_now_cell.mean()),
        "t_grid": t_grid,
        "arg_curve": arg_curve,
        "inos_curve": inos_curve,
        "eff_p_mil": eff_p_mil,
        "block_eff": block_eff,
        "latent_post": latent_post,
    }
