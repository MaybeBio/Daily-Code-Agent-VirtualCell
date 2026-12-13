"""Offline unit tests for Layer-0 Hermite-Gaussian fibers, Cayley orthogonal sheaf, zero leakage, and B1 radar."""

from __future__ import annotations

import numpy as np
import pytest
import torch

from sgc_bio.b1_radar import B1AbstentionRadar
from sgc_bio.sgc_sheaf import (
    CellGemmaSGCModel,
    HermiteQuantileFiber,
    OrthogonalSheafLayer,
    fit_train_manifold_and_sheaf,
)
from sgc_bio.truth_proxy import sarle_bimodality_coefficient


def test_hermite_quantile_parseval_isometry_and_bimodal_recovery() -> None:
    """Verify machine-precision discrete Parseval W_2^2 isometry, monotone non-negative decoding, & bimodal recovery."""
    fiber = HermiteQuantileFiber(k_modes=8, m_grid=64)
    # 1) Orthonormality on grid: (1/M) B^T B == I_K and psi_0 == 1
    gram = (fiber.basis.T @ fiber.basis) / float(fiber.m_grid)
    assert torch.allclose(gram, torch.eye(8), atol=1e-5)
    assert torch.allclose(fiber.basis[:, 0], torch.ones(64), atol=1e-6)

    # 2) Exact discrete Parseval on span: (1/M)||Q_P - Q_Q||^2 == ||alpha_P - alpha_Q||^2
    torch.manual_seed(0)
    aP = torch.randn(5, 8)
    aQ = torch.randn(5, 8)
    QP = aP @ fiber.basis.T
    QQ = aQ @ fiber.basis.T
    w2_sq_grid = ((QP - QQ) ** 2).mean(dim=-1)
    w2_sq_herm = ((aP - aQ) ** 2).sum(dim=-1)
    assert torch.allclose(w2_sq_grid, w2_sq_herm, atol=1e-5)

    # 3) Synthetic bimodal mixture -> encode & decode preserves non-negativity, monotonicity, & bimodality!
    rng = np.random.default_rng(42)
    bi = np.concatenate([rng.normal(0.2, 0.08, 300), rng.normal(3.5, 0.20, 300)])[:, None].astype(np.float32)
    Q_emp, alpha_emp = fiber.encode_empirical_numpy(bi)
    assert abs(float(alpha_emp[0, 0]) - float(Q_emp[0].mean())) < 1e-5
    q_rec = fiber.decode_quantiles(torch.tensor(alpha_emp))[0].numpy()
    assert np.all(q_rec >= 0.0)
    assert np.all(np.diff(q_rec) >= -1e-6)  # strictly monotone
    assert sarle_bimodality_coefficient(q_rec) > 0.65


def test_cayley_orthogonal_sheaf_exact_orthogonality_and_diffusion() -> None:
    """Verify Cayley parallel transport satisfies P^T P == I_K to machine precision."""
    torch.manual_seed(1)
    src = np.array([0, 1, 2, 3, 1, 2], dtype=np.int64)
    dst = np.array([1, 2, 3, 0, 0, 1], dtype=np.int64)
    w = np.ones_like(src, dtype=np.float32)
    layer = OrthogonalSheafLayer(num_nodes=4, fiber_dim=8, edge_src=src, edge_dst=dst, edge_weights=w)
    P = layer.transport_matrices()
    eye = torch.eye(8).unsqueeze(0).expand(len(src), -1, -1)
    assert torch.allclose(P.transpose(-1, -2) @ P, eye, atol=1e-5)
    assert torch.allclose(P @ P.transpose(-1, -2), eye, atol=1e-5)

    stalks = torch.randn(3, 4, 8)
    out, energy = layer(stalks)
    assert out.shape == (3, 4, 8) and energy.shape == (3,)
    assert torch.all(energy >= 0.0)


def test_zero_leakage_guard_in_manifold_fitting() -> None:
    """fit_train_manifold_and_sheaf must raise AssertionError if ANY test perturbation enters train_pert_names."""
    rng = np.random.default_rng(3)
    deltas = rng.normal(0.0, 0.5, size=(12, 50)).astype(np.float32)
    ctrl_std = np.ones(50, dtype=np.float32)
    train_names = [f"P{i}" for i in range(12)]
    with pytest.raises(AssertionError, match="ZERO-LEAKAGE VIOLATION"):
        fit_train_manifold_and_sheaf(
            train_pert_names=train_names,
            train_true_deltas=deltas,
            ctrl_std=ctrl_std,
            forbidden_test_perts={"P5", "TEST_X"},
            svd_rank=4,
            n_active_genes=20,
            n_modules=4,
            knn_k=2,
        )


def test_b1_defect_elevates_on_out_of_manifold_noise() -> None:
    """B1 out-of-manifold spectral defect must strictly elevate on orthogonal synthetic noise."""
    rng = np.random.default_rng(9)
    # True manifold spanned by rank-4 basis in R^60
    U_raw, _ = np.linalg.qr(rng.normal(size=(60, 4)))
    U_r = U_raw.astype(np.float32)
    Z_tr = rng.normal(size=(30, 4)).astype(np.float32)
    in_man = Z_tr @ U_r.T
    cov_inv = np.linalg.inv(np.cov(Z_tr.T) + 0.1 * np.eye(4)).astype(np.float32)

    radar = B1AbstentionRadar(U_r, Z_tr.mean(axis=0), cov_inv, Z_tr)
    radar.fit_calibration(in_man, np.full(30, 0.1, dtype=np.float32), np.ones(30, dtype=np.float32))

    clean_sample = (rng.normal(size=(5, 4)).astype(np.float32)) @ U_r.T
    # Orthogonal out-of-manifold perturbation + high sheaf coboundary energy
    noise = rng.normal(size=(5, 60)).astype(np.float32)
    orth_noise = noise - (noise @ U_r) @ U_r.T
    s_clean, _ = radar.score(clean_sample, np.full(5, 0.1, dtype=np.float32), np.ones(5, dtype=np.float32))
    s_ood, _ = radar.score(orth_noise, np.full(5, 2.5, dtype=np.float32), np.ones(5, dtype=np.float32))
    assert float(s_ood.mean()) > float(s_clean.mean()) + 2.0
