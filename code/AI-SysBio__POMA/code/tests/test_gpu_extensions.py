"""Unit tests for GPU extension primitives (`gpu_extensions.py`):
- LoRA injection & prior-anchored regularizer
- Joint Last-Layer + LoRA-Subspace Laplace epistemic growth under OOD shift
- SE(3) rotation & translation invariance of Equivariant3DConformerEncoder
- Global residual-envelope & adaptive-tilt certificate validity
- DPO preference loss & gradient flow
"""

from __future__ import annotations

import math

import numpy as np
import torch
import torch.nn as nn

from poma.models.gpu_extensions import (
    Equivariant3DConformerEncoder,
    LoRASubspaceLaplaceHead,
    benchmark_residual_envelope_adaptive_tilt,
    collect_lora_parameters,
    compute_lora_prior_loss,
    dpo_preference_loss,
    inject_lora_into_transformer,
    smiles_to_3d_conformer_graph,
)
from poma.models.heads import LowRankMVNDensityHead


def test_lora_injection_and_subspace_laplace_ood_behavior() -> None:
    torch.manual_seed(42)

    class TinyTrunk(nn.Module):
        def __init__(self, d: int = 24) -> None:
            super().__init__()
            self.layers = nn.ModuleList(
                [nn.ModuleDict({"q_proj": nn.Linear(d, d), "dense": nn.Linear(d, d)}) for _ in range(2)]
            )

        def forward(self, x: torch.Tensor) -> torch.Tensor:
            for lyr in self.layers:
                x = x + torch.relu(lyr["dense"](lyr["q_proj"](x)))
            return x

    trunk = TinyTrunk(24)
    n_rep = inject_lora_into_transformer(trunk, rank=4, alpha=8.0, last_n_layers_only=2)
    assert n_rep == 4
    lora_params = collect_lora_parameters(trunk)
    assert len(lora_params) == 8

    head = LowRankMVNDensityHead(hidden_dim=24, rank=2)
    joint = LoRASubspaceLaplaceHead(head, prior_precision_ll=2.0, prior_precision_lora=1.5, lora_subspace_dim=16)

    # Small synthetic training batch
    x_tr = torch.randn(10, 4, 24)
    y_tr = torch.randn(10, 4)
    m_tr = torch.ones(10, 4, dtype=torch.bool)
    x_val = torch.randn(6, 4, 24)
    y_val = torch.randn(6, 4)
    m_val = torch.ones(6, 4, dtype=torch.bool)

    # One step so LoRA B is non-zero
    opt = torch.optim.AdamW(list(lora_params) + list(head.parameters()), lr=1e-2)
    opt.zero_grad()
    h_tr = trunk(x_tr)
    loss = -head.log_prob_masked(h_tr, y_tr, m_tr).mean() + compute_lora_prior_loss(trunk, 0.5)
    loss.backward()
    opt.step()
    assert float(compute_lora_prior_loss(trunk, 1.0).item()) > 0.0

    # Compute sketched LoRA Jacobians & fit joint Laplace
    z_tr = joint.compute_sketched_lora_jacobian(lambda: head(trunk(x_tr))[0], lora_params)
    z_val = joint.compute_sketched_lora_jacobian(lambda: head(trunk(x_val))[0], lora_params)
    stats = joint.fit_joint_laplace(
        trunk(x_tr).detach(),
        y_tr,
        m_tr,
        z_tr,
        h_val=trunk(x_val).detach(),
        y_val=y_val,
        obs_val=m_val,
        z_lora_val=z_val,
    )
    assert stats["lora_trace_cov"] > 0.0

    # Far-OOD scaled inputs must produce strictly larger predictive epistemic variance
    x_ood = x_val * 5.0
    z_ood = joint.compute_sketched_lora_jacobian(lambda: head(trunk(x_ood))[0], lora_params)
    _, _, u_id = joint.predict_components(trunk(x_val).detach(), z_val)
    _, _, u_ood = joint.predict_components(trunk(x_ood).detach(), z_ood)
    var_id = float((u_id**2).sum(dim=-1).mean().item())
    var_ood = float((u_ood**2).sum(dim=-1).mean().item())
    assert var_ood > var_id

    nll_val = -joint.log_prob_masked(trunk(x_val).detach(), y_val, m_val, z_val).mean()
    assert torch.isfinite(nll_val)


def test_3d_conformer_encoder_se3_invariance() -> None:
    torch.manual_seed(7)
    at, coords, msk = smiles_to_3d_conformer_graph("CC(=O)Oc1ccccc1C(=O)O", max_atoms=32, seed=42)
    assert int(msk.sum()) == 13

    enc = Equivariant3DConformerEncoder(hidden_dim=32, out_dim=48, num_layers=2, dropout=0.0).eval()
    at_t = torch.tensor(at).unsqueeze(0)
    co_t = torch.tensor(coords).unsqueeze(0)
    mk_t = torch.tensor(msk).unsqueeze(0)

    # Random 3D rotation matrix via QR + random translation
    q_mat, _ = torch.linalg.qr(torch.randn(3, 3))
    if torch.linalg.det(q_mat) < 0:
        q_mat[:, 0] *= -1
    t_vec = torch.tensor([12.3, -4.7, 8.1], dtype=torch.float32)
    co_rot = torch.einsum("bni,ji->bnj", co_t, q_mat) + t_vec

    with torch.no_grad():
        emb1 = enc(at_t, co_t, mk_t)
        emb2 = enc(at_t, co_rot, mk_t)
    assert torch.allclose(emb1, emb2, atol=1e-4), f"Max diff={float((emb1 - emb2).abs().max()):.6f}"


def test_residual_envelope_certificate_and_dpo_loss() -> None:
    rng = np.random.default_rng(123)
    e_hat = rng.normal(0.0, 1.2, size=256)
    e_true = 0.85 * e_hat + rng.normal(0.0, 0.25, size=256)
    pilot_idx = rng.choice(256, size=64, replace=False)

    audit = benchmark_residual_envelope_adaptive_tilt(e_hat, e_true, pilot_idx)
    assert audit["best"]["global_ub_valid"] == 1.0
    assert 0.0 <= audit["best"]["exact_tv"] <= audit["best"]["global_envelope_tv_ub"] + 1e-9

    p_c = torch.tensor([-1.0, -0.5], requires_grad=True)
    p_r = torch.tensor([-2.0, -1.8], requires_grad=True)
    r_c = torch.tensor([-1.5, -1.0])
    r_r = torch.tensor([-1.6, -1.2])
    loss, stats = dpo_preference_loss(p_c, p_r, r_c, r_r, beta=0.5)
    loss.backward()
    assert math.isfinite(float(loss.item()))
    assert stats["dpo_pref_acc"] == 1.0
    assert p_c.grad is not None and float(p_c.grad.abs().sum()) > 0.0
