"""Step 2: 5-Seed Closed-Loop Active CEGIS Virtual Lab on Norman Combinatorial CRISPRa.

STRICT ZERO POOL/TEST LABEL LEAKAGE:
  Acquisition functions receive ONLY:
    - unacquired pool perturbation names,
    - frozen CellGemma predictions (delta_cg),
    - currently observed single-gene deltas + currently trained sgc_sheaf ensemble / manifold / B1 radar.
  Ground-truth labels of pool doubles are NEVER passed to select_next_batch() and are revealed
  strictly AFTER the batch of 5 is chosen.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .b1_radar import B1AbstentionRadar
from .eval_harness import parse_perturbation_genes


def greedy_diverse_select(
    pool_perts: list[str],
    raw_scores: np.ndarray,
    pool_latent_vecs: np.ndarray,
    batch_size: int = 5,
    diversity_penalty: float = 0.55,
) -> list[str]:
    """Select a diverse batch of `batch_size` pool perturbations without duplicates by combining
    acquisition utility with greedy cosine diversity in U_r so each batch splits distinct causal hypotheses."""
    n = len(pool_perts)
    if n <= batch_size:
        return list(pool_perts)

    # Shift scores strictly positive for multiplicative diversity weighting
    s = np.asarray(raw_scores, dtype=np.float64)
    s = (s - np.min(s)) / (np.max(s) - np.min(s) + 1e-8) + 0.10

    norms = np.linalg.norm(pool_latent_vecs, axis=1, keepdims=True) + 1e-8
    U_unit = pool_latent_vecs / norms

    chosen_idx: list[int] = []
    avail = np.ones(n, dtype=bool)
    max_sim = np.zeros(n, dtype=np.float64)

    for _ in range(batch_size):
        eff = np.where(avail, s * (1.0 - diversity_penalty * np.clip(max_sim, 0.0, 1.0)), -1e9)
        best = int(np.argmax(eff))
        chosen_idx.append(best)
        avail[best] = False
        sims = np.abs(U_unit @ U_unit[best])
        max_sim = np.maximum(max_sim, sims)

    return [pool_perts[i] for i in chosen_idx]


def select_next_batch(
    policy: str,
    pool_perts: list[str],
    cg_deltas: dict[str, np.ndarray],
    obs_single_deltas: dict[str, np.ndarray],
    batch_size: int = 5,
    rng: np.random.Generator | None = None,
    sgc_ensemble_outputs: list[dict[str, np.ndarray]] | None = None,
    manifold=None,
    b1_radar: B1AbstentionRadar | None = None,
) -> list[str]:
    """Select `batch_size` unacquired perturbations strictly WITHOUT access to pool/test ground-truth labels!"""
    if len(pool_perts) <= batch_size:
        return list(pool_perts)

    if policy == "random":
        assert rng is not None
        idx = rng.choice(len(pool_perts), size=batch_size, replace=False)
        return [pool_perts[int(i)] for i in idx]

    if policy == "cellgemma_magnitude":
        scores = np.array([float(np.linalg.norm(cg_deltas[p])) for p in pool_perts], dtype=np.float64)
        top = np.argsort(scores)[::-1][:batch_size]
        return [pool_perts[int(i)] for i in top]

    if policy == "additive_disagreement":
        scores = []
        for p in pool_perts:
            gs = parse_perturbation_genes(p)
            add_v = sum((obs_single_deltas[g] for g in gs if g in obs_single_deltas), np.zeros_like(cg_deltas[p]))
            scores.append(float(np.linalg.norm(cg_deltas[p] - add_v)))
        top = np.argsort(scores)[::-1][:batch_size]
        return [pool_perts[int(i)] for i in top]

    if policy == "sgc_active_cegis":
        assert sgc_ensemble_outputs is not None and len(sgc_ensemble_outputs) >= 2
        assert manifold is not None and b1_radar is not None

        # 1) Mean Sheaf Coboundary Disagreement across ensemble
        sheaf_e = np.mean([o["sheaf_energy"] for o in sgc_ensemble_outputs], axis=0)
        stalk_e = np.mean([o["stalk_energy"] for o in sgc_ensemble_outputs], axis=0)
        norm_sheaf = sheaf_e / (stalk_e + 1e-6)

        # 2) Higher-Order Hermite Ensemble Variance (k=1..K-1) + latent mean ensemble variance
        #    Measures epistemic uncertainty specifically on distributional/bimodal & non-additive modes!
        alphas_stack = np.stack([o["pred_alpha_active"][:, :, 1:] for o in sgc_ensemble_outputs], axis=0)  # (M, P, N_act, K-1)
        herm_var = np.mean(np.var(alphas_stack, axis=0), axis=(1, 2))  # (P,)
        mean_stack = np.stack([o["pred_delta_mean"] @ manifold.svd_basis for o in sgc_ensemble_outputs], axis=0)
        mean_var = np.mean(np.var(mean_stack, axis=0), axis=1)  # (P,)

        # 3) Two-Sided B1 Spectral & Apathy Defect (zero pool labels!)
        pool_cg = np.stack([cg_deltas[p] for p in pool_perts], axis=0)
        pool_add = np.stack(
            [sum((obs_single_deltas[g] for g in parse_perturbation_genes(p) if g in obs_single_deltas), np.zeros_like(cg_deltas[p])) for p in pool_perts],
            axis=0,
        )
        b1_scores, _ = b1_radar.score(pool_cg, sheaf_e, stalk_e, anchor_delta=pool_add)

        # Also include prior-additive structural leverage (non-additive residual magnitude signal)
        add_dis = np.linalg.norm(pool_cg - pool_add, axis=1)

        def _z(v: np.ndarray) -> np.ndarray:
            return (v - np.mean(v)) / (np.std(v) + 1e-6)

        acq = 0.30 * _z(norm_sheaf) + 0.30 * _z(herm_var) + 0.15 * _z(mean_var) + 0.15 * _z(b1_scores) + 0.10 * _z(add_dis)
        pool_latent = np.mean(mean_stack, axis=0)  # (P, r)
        return greedy_diverse_select(pool_perts, acq, pool_latent, batch_size=batch_size, diversity_penalty=0.55)

    raise ValueError(f"Unknown acquisition policy: {policy}")


def compute_aulc(xs: list[int], ys: list[float]) -> float:
    """Normalized trapezoidal Area Under the Learning Curve over screen count xs."""
    x = np.asarray(xs, dtype=np.float64)
    y = np.asarray(ys, dtype=np.float64)
    span = float(x[-1] - x[0])
    if span <= 0.0:
        return float(y[-1])
    return float(np.trapezoid(y, x) / span)


def screens_to_threshold(xs: list[int], ys: list[float], target: float, higher_is_better: bool = True) -> float:
    """Linearly interpolate the exact number of double screens required to reach `target`."""
    for i in range(len(xs)):
        hit = (ys[i] >= target) if higher_is_better else (ys[i] <= target)
        if hit:
            if i == 0:
                return float(xs[0])
            x0, x1 = float(xs[i - 1]), float(xs[i])
            y0, y1 = float(ys[i - 1]), float(ys[i])
            if abs(y1 - y0) < 1e-12:
                return x1
            frac = (target - y0) / (y1 - y0)
            return float(x0 + np.clip(frac, 0.0, 1.0) * (x1 - x0))
    return float(xs[-1])
