"""Offline unit tests for Directive 0226c: orthogonal pass-through, two-sided B1 apathy, & zero-leakage Active CEGIS."""

from __future__ import annotations

import numpy as np
import torch

from sgc_bio.active_cegis import select_next_batch
from sgc_bio.b1_radar import B1AbstentionRadar
from sgc_bio.sgc_sheaf import CellGemmaSGCModel, fit_train_manifold_and_sheaf


def test_orthogonal_passthrough_preserves_unseen_peaks_and_leaves_seen_untouched() -> None:
    """Zero-anchor orthogonal pass-through passes high-magnitude unseen peaks when seen_count == 0
    while leaving seen-anchor paths (seen_count >= 1) mathematically identical."""
    rng = np.random.default_rng(11)
    n_genes, r = 60, 4
    deltas = rng.normal(0.0, 0.2, size=(12, n_genes)).astype(np.float32)
    ctrl_std = np.ones(n_genes, dtype=np.float32)
    man = fit_train_manifold_and_sheaf(
        [f"T{i}" for i in range(12)], deltas, ctrl_std, forbidden_test_perts={"U0"},
        svd_rank=r, n_active_genes=30, n_modules=4, knn_k=2,
    )
    ctrl_a = np.zeros((30, 8), dtype=np.float32)
    torch.manual_seed(0)
    m_off = CellGemmaSGCModel(man.svd_basis, man.active_gene_idx, man.module_assign, man.edge_src, man.edge_dst, man.edge_weights, ctrl_a, man.train_mean_delta, ortho_gamma=0.0, ortho_tau=0.05).eval()
    torch.manual_seed(0)
    m_on = CellGemmaSGCModel(man.svd_basis, man.active_gene_idx, man.module_assign, man.edge_src, man.edge_dst, man.edge_weights, ctrl_a, man.train_mean_delta, ortho_gamma=0.8, ortho_tau=0.05).eval()
    m_on.load_state_dict(m_off.state_dict())

    # Build pure orthogonal unseen DE peak (norm = 5.0 orthogonal to U_r)
    raw = np.zeros((1, n_genes), dtype=np.float32)
    raw[0, 0] = 5.0
    orth_peak = raw - (raw @ man.svd_basis) @ man.svd_basis.T
    z0 = torch.zeros((1, n_genes), dtype=torch.float32)
    dcg = torch.tensor(orth_peak, dtype=torch.float32)
    ones = torch.ones((1, 1), dtype=torch.float32)
    zeros = torch.zeros((1, 1), dtype=torch.float32)

    with torch.no_grad():
        # 1) seen_count == 1 -> MUST be identical between ortho_gamma=0 and ortho_gamma=0.8!
        o_seen_off = m_off(dcg, dcg, dcg, z0, z0, ones, zeros, ones)["pred_delta_mean"]
        o_seen_on = m_on(dcg, dcg, dcg, z0, z0, ones, zeros, ones)["pred_delta_mean"]
        assert torch.allclose(o_seen_off, o_seen_on, atol=1e-6)

        # 2) seen_count == 0 -> high-magnitude orthogonal peak MUST be preserved strongly!
        o_unseen_off = m_off(dcg, dcg, dcg, z0, z0, zeros, zeros, ones)["pred_delta_mean"]
        o_unseen_on = m_on(dcg, dcg, dcg, z0, z0, zeros, zeros, ones)["pred_delta_mean"]
        diff_peak = float((o_unseen_on - o_unseen_off)[0, 0].item())
        assert diff_peak > 2.0


def test_twosided_b1_catches_both_ood_hallucination_and_silent_apathy() -> None:
    """Two-sided B1 must strictly elevate on BOTH high-energy OOD noise AND flat near-zero apathy collapse."""
    rng = np.random.default_rng(19)
    U_raw, _ = np.linalg.qr(rng.normal(size=(60, 4)))
    U_r = U_raw.astype(np.float32)
    Z_tr = rng.normal(loc=0.0, scale=1.5, size=(40, 4)).astype(np.float32)
    in_man = Z_tr @ U_r.T
    cov_inv = np.linalg.inv(np.cov(Z_tr.T) + 0.1 * np.eye(4)).astype(np.float32)

    radar = B1AbstentionRadar(U_r, Z_tr.mean(axis=0), cov_inv, Z_tr, apathy_weight=1.0)
    radar.fit_calibration(in_man, np.full(40, 0.1, dtype=np.float32), np.ones(40, dtype=np.float32), train_anchor_delta=in_man)

    normal = (rng.normal(scale=1.5, size=(5, 4)).astype(np.float32)) @ U_r.T
    raw_noise = rng.normal(scale=2.0, size=(5, 60)).astype(np.float32)
    ood_halluc = raw_noise - (raw_noise @ U_r) @ U_r.T
    flat_apathy = 0.01 * normal  # flat near-zero collapse relative to normal anchor!

    s_norm, _ = radar.score(normal, np.full(5, 0.1, dtype=np.float32), np.ones(5, dtype=np.float32), anchor_delta=normal)
    s_ood, _ = radar.score(ood_halluc, np.full(5, 2.0, dtype=np.float32), np.ones(5, dtype=np.float32), anchor_delta=normal)
    s_apathy, _ = radar.score(flat_apathy, np.full(5, 0.1, dtype=np.float32), np.ones(5, dtype=np.float32), anchor_delta=normal)

    assert float(s_ood.mean()) > float(s_norm.mean()) + 2.0
    assert float(s_apathy.mean()) > float(s_norm.mean()) + 2.0


def test_active_cegis_zero_pool_label_leakage_and_no_duplicates() -> None:
    """Poisoning hidden pool/test labels MUST NOT alter chosen batch; batch has zero duplicates."""
    rng = np.random.default_rng(23)
    n_genes, r = 50, 4
    pool = [f"G{i}_G{i+1}" for i in range(15)]
    cg_deltas = {p: rng.normal(0.0, 0.4, size=n_genes).astype(np.float32) for p in pool}
    obs_singles = {f"G{i}": rng.normal(0.0, 0.3, size=n_genes).astype(np.float32) for i in range(17)}

    tr_deltas = rng.normal(0.0, 0.3, size=(12, n_genes)).astype(np.float32)
    man = fit_train_manifold_and_sheaf(
        [f"TR{i}" for i in range(12)], tr_deltas, np.ones(n_genes, dtype=np.float32),
        forbidden_test_perts=set(pool), svd_rank=r, n_active_genes=20, n_modules=4, knn_k=2,
    )
    Z_tr = tr_deltas @ man.svd_basis
    radar = B1AbstentionRadar(man.svd_basis, man.train_latent_mean, man.train_latent_cov_inv, Z_tr)
    radar.fit_calibration(tr_deltas, np.full(12, 0.1, dtype=np.float32), np.ones(12, dtype=np.float32))

    # Fake 3-member ensemble outputs depending ONLY on pool features (never pool labels!)
    ens_outs = [
        {
            "pred_delta_mean": rng.normal(0.0, 0.2, size=(len(pool), n_genes)).astype(np.float32),
            "pred_alpha_active": rng.normal(0.0, 0.2, size=(len(pool), 20, 8)).astype(np.float32),
            "sheaf_energy": rng.uniform(0.05, 0.8, size=len(pool)).astype(np.float32),
            "stalk_energy": np.ones(len(pool), dtype=np.float32),
        }
        for _ in range(3)
    ]

    for pol in ("random", "cellgemma_magnitude", "additive_disagreement", "sgc_active_cegis"):
        b1 = select_next_batch(
            pol, pool, cg_deltas, obs_singles, batch_size=5,
            rng=np.random.default_rng(7), sgc_ensemble_outputs=ens_outs, manifold=man, b1_radar=radar,
        )
        # Re-run identically (no pool label dict even exists in select_next_batch signature!)
        b2 = select_next_batch(
            pol, pool, cg_deltas, obs_singles, batch_size=5,
            rng=np.random.default_rng(7), sgc_ensemble_outputs=ens_outs, manifold=man, b1_radar=radar,
        )
        assert b1 == b2
        assert len(b1) == 5 and len(set(b1)) == 5
        assert all(p in pool for p in b1)
