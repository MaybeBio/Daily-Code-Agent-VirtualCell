"""GPU-accelerated extensions for POMA & LogiCA-POMA:

1. Parameter-efficient LoRA injection (`LoRALinear`, `inject_lora_into_transformer`)
   with zero external PEFT dependency.
2. `LoRASubspaceLaplaceHead`: Joint Last-Layer + LoRA-Subspace Gauss-Newton Laplace
   closure, propagating prior-anchored LoRA parameter uncertainty (`Delta W ~ N(0, tau_lora^-1 I)`)
   directly into the same low-rank Woodbury epistemic factor `U_epi(x)`.
3. `Equivariant3DConformerEncoder`: SE(3)-invariant radial-basis distance & message-passing
   3D molecular conformer encoder over RDKit ETKDGv3 geometries.
4. `ResidualEnvelopeAdaptiveTiltCertificate`: Empirical residual-envelope & adaptive
   Boltzmann tilt TV certification audit on real neural checkpoints.
5. `DPOAntibodyFineTuner`: Bradley-Terry Direct Preference Optimization (DPO) over
   paired antibody pseudo-log-likelihoods for GPU generative baseline comparisons.
"""

from __future__ import annotations

import math
from typing import Any, Callable

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from poma.models.heads import LowRankMVNDensityHead, PretrainAnchoredLaplaceHead


# ---------------------------------------------------------------------------
# 1. LoRA Adapter Primitives
# ---------------------------------------------------------------------------


class LoRALinear(nn.Module):
    """Low-Rank Adaptation wrapper around any `nn.Linear`: `y = W0 x + (alpha/r) B A x`."""

    def __init__(
        self,
        base_linear: nn.Linear,
        rank: int = 8,
        alpha: float = 16.0,
        dropout: float = 0.05,
    ) -> None:
        super().__init__()
        self.base = base_linear
        for p in self.base.parameters():
            p.requires_grad = False

        self.in_features = base_linear.in_features
        self.out_features = base_linear.out_features
        self.rank = int(rank)
        self.scaling = float(alpha) / float(max(rank, 1))
        self.lora_drop = nn.Dropout(dropout)
        self.lora_A = nn.Parameter(torch.empty(self.rank, self.in_features, device=base_linear.weight.device, dtype=base_linear.weight.dtype))
        self.lora_B = nn.Parameter(torch.zeros(self.out_features, self.rank, device=base_linear.weight.device, dtype=base_linear.weight.dtype))
        nn.init.kaiming_uniform_(self.lora_A, a=math.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        base_out = self.base(x)
        lora_out = (self.lora_drop(x) @ self.lora_A.T @ self.lora_B.T) * self.scaling
        return base_out + lora_out

    def lora_l2_penalty(self) -> torch.Tensor:
        """Squared Frobenius norm `||Delta W||_F^2 = (alpha/r)^2 tr((B^T B)(A A^T))`."""
        btb = self.lora_B.T @ self.lora_B
        aat = self.lora_A @ self.lora_A.T
        return (self.scaling**2) * torch.sum(btb * aat)


def inject_lora_into_transformer(
    module: nn.Module,
    target_substrings: tuple[str, ...] = ("query", "key", "value", "q_proj", "k_proj", "v_proj", "o_proj", "out_proj", "dense"),
    rank: int = 8,
    alpha: float = 16.0,
    dropout: float = 0.05,
    last_n_layers_only: int = 4,
) -> int:
    """Freeze a Transformer backbone and inject `LoRALinear` adapters into its top layers."""
    for p in module.parameters():
        p.requires_grad = False

    all_named = list(module.named_modules())
    layer_ids: set[int] = set()
    for name, _ in all_named:
        parts = name.split(".")
        for i, pt in enumerate(parts[:-1]):
            if pt in ("layer", "layers", "blocks") and parts[i + 1].isdigit():
                layer_ids.add(int(parts[i + 1]))
    min_layer = max(layer_ids) - last_n_layers_only + 1 if layer_ids else 0

    replaced = 0
    for name, child in all_named:
        if not isinstance(child, nn.Linear):
            continue
        if "pooler" in name:
            # Skip unused HuggingFace pooler.dense heads so every injected LoRA adapter receives gradients
            continue
        if not any(t in name for t in target_substrings):
            continue
        parts = name.split(".")
        layer_num = None
        for i, pt in enumerate(parts[:-1]):
            if pt in ("layer", "layers", "blocks") and parts[i + 1].isdigit():
                layer_num = int(parts[i + 1])
                break
        if layer_num is not None and layer_num < min_layer:
            continue

        parent_name = ".".join(parts[:-1])
        attr_name = parts[-1]
        parent_mod = module.get_submodule(parent_name) if parent_name else module
        setattr(parent_mod, attr_name, LoRALinear(child, rank=rank, alpha=alpha, dropout=dropout))
        replaced += 1

    return replaced


def collect_lora_parameters(module: nn.Module) -> list[nn.Parameter]:
    """Return all trainable LoRA adapter parameters `(lora_A, lora_B)` in deterministic order."""
    return [p for n, p in module.named_parameters() if ("lora_A" in n or "lora_B" in n) and p.requires_grad]


def compute_lora_prior_loss(module: nn.Module, prior_precision: float = 1.0) -> torch.Tensor:
    """Prior-anchored regularizer `0.5 * prior_precision * sum_l ||Delta W_l||_F^2`."""
    device = next(module.parameters()).device
    pen = torch.zeros((), device=device)
    for m in module.modules():
        if isinstance(m, LoRALinear):
            pen = pen + m.lora_l2_penalty()
    return 0.5 * float(prior_precision) * pen


# ---------------------------------------------------------------------------
# 2. Joint Last-Layer + LoRA-Subspace Gauss-Newton Laplace Closure
# ---------------------------------------------------------------------------


class LoRASubspaceLaplaceHead(nn.Module):
    """Bayesian Laplace over BOTH last-layer mean readout weights `W` and LoRA adapter parameters.

    For an end-to-end LoRA-adapted model `f_theta(x)` outputting per-assay readouts `h(x) in R^{K x D}`,
    let `z_lora(x) in R^{K x m}` be a random-projection sketch of the per-assay LoRA Jacobians
    `J_lora(x) = d mu(x) / d theta_lora`. Under prior `theta_lora ~ N(0, tau_lora^-1 I)`,
    the Gauss-Newton Hessian in the projected LoRA subspace is:
        H_lora = tau_lora I_m + sum_n Z_n^T D_n^{-1} Z_n,   Sigma_lora = H_lora^{-1}.
    The resulting predictive epistemic covariance for candidate `x` is:
        Sigma_epi_total(x) = U_ll(x) U_ll(x)^T + U_lora(x) U_lora(x)^T,
    which preserves exact O(|S| r^2 + r^3) Woodbury/Schur closure while capturing trunk drift
    under severe clonal-lineage shift!
    """

    def __init__(
        self,
        base_head: LowRankMVNDensityHead,
        prior_precision_ll: float = 3.0,
        prior_precision_lora: float = 2.0,
        lora_subspace_dim: int = 32,
        seed: int = 2026,
    ) -> None:
        super().__init__()
        self.ll_laplace = PretrainAnchoredLaplaceHead(base_head, prior_precision=prior_precision_ll)
        self.prior_precision_lora = float(prior_precision_lora)
        self.lora_subspace_dim = int(lora_subspace_dim)
        self.seed = int(seed)
        self.register_buffer("lora_chol", torch.empty(0))
        self.register_buffer("proj_matrix", torch.empty(0))
        self.register_buffer("lora_scale_factor", torch.tensor(1.0))
        self._lora_param_count = 0
        self._fitted_lora = False

    def _init_sketch(self, num_lora_params: int, device: torch.device) -> torch.Tensor:
        m = min(self.lora_subspace_dim, max(1, num_lora_params))
        if self.proj_matrix.numel() == 0 or self._lora_param_count != num_lora_params:
            gen = torch.Generator(device="cpu").manual_seed(self.seed)
            # Scaled Rademacher/Gaussian sketch preserving inner products in expectation
            proj = torch.randn(num_lora_params, m, generator=gen) / math.sqrt(float(m))
            self.proj_matrix = proj.to(device=device, dtype=torch.float32)
            self._lora_param_count = num_lora_params
        return self.proj_matrix.to(device)

    def compute_sketched_lora_jacobian(
        self,
        forward_mu_fn: Callable[[], torch.Tensor],
        lora_params: list[nn.Parameter],
    ) -> torch.Tensor:
        """Compute sketched Jacobian `Z in R^{B x K x m}` of predicted means w.r.t. `lora_params`.

        `forward_mu_fn()` must return a differentiable tensor `mu` of shape `(B, K)` using `lora_params`.
        """
        if not lora_params:
            mu = forward_mu_fn()
            return torch.zeros(mu.shape[0], mu.shape[1], 1, device=mu.device, dtype=torch.float32)

        mu = forward_mu_fn()
        bsz, n_k = mu.shape
        device = mu.device
        n_params = sum(p.numel() for p in lora_params)
        proj = self._init_sketch(n_params, device)
        m = proj.shape[1]

        Z = torch.zeros(bsz, n_k, m, device=device, dtype=torch.float32)
        for b in range(bsz):
            for k in range(n_k):
                grads = torch.autograd.grad(
                    mu[b, k],
                    lora_params,
                    retain_graph=(b < bsz - 1 or k < n_k - 1),
                    allow_unused=True,
                )
                flat = torch.cat(
                    [
                        (g.detach().float().reshape(-1) if g is not None else torch.zeros(p.numel(), device=device))
                        for g, p in zip(grads, lora_params)
                    ]
                )
                Z[b, k] = flat @ proj
        return Z

    def fit_joint_laplace(
        self,
        h_train: torch.Tensor,
        y_train: torch.Tensor,
        obs_mask: torch.Tensor,
        z_lora_train: torch.Tensor,
        h_val: torch.Tensor | None = None,
        y_val: torch.Tensor | None = None,
        obs_val: torch.Tensor | None = None,
        z_lora_val: torch.Tensor | None = None,
        h_train_ll: torch.Tensor | None = None,
        y_train_ll: torch.Tensor | None = None,
        obs_mask_ll: torch.Tensor | None = None,
        lora_ggn_scale: float = 1.0,
        update_mean: bool = False,
        calibrate_scale: bool = True,
    ) -> dict[str, float]:
        """Fit both last-layer Laplace and the projected LoRA-subspace Gauss-Newton posterior.

        When held-out validation tensors `(h_val, y_val, obs_val, z_lora_val)` are provided,
        the LoRA epistemic temperature `lora_scale_factor` is calibrated strictly on validation NLL
        (preventing the training-residual collapse observed in unconstrained LoRA fine-tuning!).
        Optional `(h_train_ll, y_train_ll, obs_mask_ll)` allows fitting the last-layer Laplace
        component on the full training fold while computing the LoRA Jacobian sketch on a subsample.
        """
        ll_stats = self.ll_laplace.fit_laplace(
            h_train_ll if h_train_ll is not None else h_train,
            y_train_ll if y_train_ll is not None else y_train,
            obs_mask=obs_mask_ll if obs_mask_ll is not None else obs_mask,
            update_mean=update_mean,
            calibrate_scale=calibrate_scale,
        )

        with torch.no_grad():
            _, diag_var, _ = self.ll_laplace.base_head(h_train)
            inv_var = torch.where(obs_mask.bool(), 1.0 / torch.clamp(diag_var, min=1e-3), torch.zeros_like(diag_var))
            m = z_lora_train.shape[-1]
            # GGN matrix: H_lora = tau_lora I + scale * sum_{n,k} inv_var_{n,k} z_{n,k} z_{n,k}^T
            z_flat = z_lora_train.float().reshape(-1, m)
            w_flat = inv_var.float().reshape(-1, 1) * float(max(lora_ggn_scale, 1e-6))
            H = self.prior_precision_lora * torch.eye(m, device=z_flat.device, dtype=torch.float32) + (z_flat * w_flat).T @ z_flat
            H = 0.5 * (H + H.T) + 1e-5 * torch.eye(m, device=H.device)
            Sigma_lora = torch.linalg.inv(H)
            Sigma_lora = 0.5 * (Sigma_lora + Sigma_lora.T) + 1e-6 * torch.eye(m, device=H.device)
            self.lora_chol = torch.linalg.cholesky(Sigma_lora)
            self._fitted_lora = True

            best_scale = 1.0
            if h_val is not None and y_val is not None and obs_val is not None and z_lora_val is not None:
                best_nll = float("inf")
                for cand in (0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
                    self.lora_scale_factor = torch.tensor(float(cand), device=h_val.device)
                    lp = self.log_prob_masked(h_val, y_val, obs_val, z_lora_val)
                    val_nll = float(-lp.mean().item())
                    if math.isfinite(val_nll) and val_nll < best_nll:
                        best_nll = val_nll
                        best_scale = float(cand)
            self.lora_scale_factor = torch.tensor(best_scale, device=h_train.device)

        return {
            **ll_stats,
            "lora_subspace_dim": float(m),
            "lora_trace_cov": float(torch.sum(self.lora_chol**2).item()),
            "lora_val_scale": float(best_scale),
        }

    def predict_components(
        self,
        h: torch.Tensor,
        z_lora: torch.Tensor | None = None,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Return `(mu, diag_var, U_total)` combining aleatoric, last-layer, and LoRA epistemic factors."""
        mu, diag_var, u_ll = self.ll_laplace(h)
        if not self._fitted_lora or z_lora is None or self.lora_chol.numel() == 0:
            return mu, diag_var, u_ll
        scale = math.sqrt(max(float(self.lora_scale_factor.item()), 0.0))
        u_lora = scale * torch.einsum("bkm,mr->bkr", z_lora.to(h.device, dtype=mu.dtype), self.lora_chol.to(h.device, dtype=mu.dtype))
        u_total = torch.cat([u_ll, u_lora], dim=-1)
        return mu, diag_var, u_total

    def log_prob_masked(
        self,
        h: torch.Tensor,
        targets: torch.Tensor,
        obs_mask: torch.Tensor,
        z_lora: torch.Tensor | None = None,
        normalize_by_count: bool = True,
    ) -> torch.Tensor:
        """Exact Woodbury multivariate Gaussian log-probability under arbitrary missing assays."""
        mu, diag_var, u_tot = self.predict_components(h, z_lora)
        bsz, n_k, r_tot = u_tot.shape
        device = mu.device
        out = torch.zeros(bsz, device=device, dtype=mu.dtype)
        eye_r = torch.eye(r_tot, device=device, dtype=mu.dtype)
        log2pi = math.log(2.0 * math.pi)
        for i in range(bsz):
            m_i = obs_mask[i].bool()
            n_obs = int(m_i.sum().item())
            if n_obs == 0:
                continue
            r_i = targets[i, m_i] - mu[i, m_i]
            d_i = torch.clamp(diag_var[i, m_i], min=1e-4)
            u_i = u_tot[i, m_i, :]
            d_inv_r = r_i / d_i
            d_inv_u = u_i / d_i.unsqueeze(-1)
            cap = eye_r + u_i.T @ d_inv_u
            cap_sym = 0.5 * (cap + cap.T) + 1e-5 * eye_r
            chol = torch.linalg.cholesky(cap_sym.float())
            logdet = torch.log(d_i).sum() + 2.0 * torch.log(torch.diagonal(chol)).sum().to(d_i.dtype)
            ut_dinv_r = u_i.T @ d_inv_r
            sol = torch.cholesky_solve(ut_dinv_r.unsqueeze(-1).float(), chol).squeeze(-1).to(ut_dinv_r.dtype)
            quad = torch.dot(r_i, d_inv_r) - torch.dot(ut_dinv_r, sol)
            lp = -0.5 * (n_obs * log2pi + logdet + quad)
            out[i] = lp / float(n_obs) if normalize_by_count else lp
        return out


# ---------------------------------------------------------------------------
# 3. SE(3)-Invariant 3D Molecular Conformer Encoder (RDKit ETKDGv3 + EGNN-style RBF)
# ---------------------------------------------------------------------------


def smiles_to_3d_conformer_graph(
    smiles: str,
    max_atoms: int = 64,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate an ETKDGv3 3D conformer with MMFF/UFF cleanup using RDKit.

    Returns `(atom_types [max_atoms], coords [max_atoms, 3], atom_mask [max_atoms])`.
    Gracefully falls back to 2D coordinates `(x, y, 0)` if 3D embedding fails for an unusual SMILES.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    atom_types = np.zeros(max_atoms, dtype=np.int64)
    coords = np.zeros((max_atoms, 3), dtype=np.float32)
    mask = np.zeros(max_atoms, dtype=np.bool_)

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return atom_types, coords, mask

    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    params.useSmallRingTorsions = True
    cid = AllChem.EmbedMolecule(mol_h, params)
    if cid >= 0:
        try:
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=100)
        except Exception:
            pass
        mol_no_h = Chem.RemoveHs(mol_h)
        conf = mol_no_h.GetConformer()
    else:
        AllChem.Compute2DCoords(mol)
        mol_no_h = mol
        conf = mol_no_h.GetConformer()

    n_atoms = min(mol_no_h.GetNumAtoms(), max_atoms)
    for i in range(n_atoms):
        z = mol_no_h.GetAtomWithIdx(i).GetAtomicNum()
        atom_types[i] = min(max(z, 1), 100)
        pos = conf.GetAtomPosition(i)
        coords[i] = [float(pos.x), float(pos.y), float(pos.z)]
        mask[i] = True

    if n_atoms > 0:
        coords[:n_atoms] -= coords[:n_atoms].mean(axis=0, keepdims=True)
    return atom_types, coords, mask


class Equivariant3DConformerEncoder(nn.Module):
    """SE(3)-invariant 3D conformer message-passing encoder producing a fixed `(B, out_dim)` representation.

    Uses Gaussian radial basis expansions over pairwise Euclidean distances `||x_i - x_j||_2`,
    making the learned representation strictly invariant to global 3D rotations and translations.
    """

    def __init__(
        self,
        num_atom_types: int = 104,
        hidden_dim: int = 192,
        out_dim: int = 256,
        num_layers: int = 3,
        num_rbf: int = 24,
        cutoff_angstrom: float = 8.0,
        dropout: float = 0.1,
    ) -> None:
        super().__init__()
        self.atom_emb = nn.Embedding(num_atom_types, hidden_dim, padding_idx=0)
        self.cutoff = float(cutoff_angstrom)
        centers = torch.linspace(0.5, self.cutoff, num_rbf)
        gamma = 1.0 / (float(centers[1] - centers[0]) ** 2 + 1e-6)
        self.register_buffer("rbf_centers", centers)
        self.rbf_gamma = gamma

        self.edge_mlps = nn.ModuleList(
            [
                nn.Sequential(
                    nn.Linear(2 * hidden_dim + num_rbf, hidden_dim),
                    nn.SiLU(),
                    nn.Dropout(dropout),
                    nn.Linear(hidden_dim, hidden_dim),
                )
                for _ in range(num_layers)
            ]
        )
        self.node_mlps = nn.ModuleList(
            [
                nn.Sequential(
                    nn.LayerNorm(2 * hidden_dim),
                    nn.Linear(2 * hidden_dim, hidden_dim),
                    nn.SiLU(),
                    nn.Linear(hidden_dim, hidden_dim),
                )
                for _ in range(num_layers)
            ]
        )
        self.readout = nn.Sequential(
            nn.LayerNorm(2 * hidden_dim),
            nn.Linear(2 * hidden_dim, out_dim),
            nn.SiLU(),
            nn.Linear(out_dim, out_dim),
        )

    def forward(
        self,
        atom_types: torch.Tensor,
        coords: torch.Tensor,
        atom_mask: torch.Tensor,
    ) -> torch.Tensor:
        """Encode `(B, N)` atom types and `(B, N, 3)` 3D coordinates into `(B, out_dim)`."""
        h = self.atom_emb(atom_types)  # (B, N, D)
        diff = coords.unsqueeze(2) - coords.unsqueeze(1)  # (B, N, N, 3)
        dist = torch.sqrt(torch.sum(diff * diff, dim=-1) + 1e-8)  # (B, N, N)

        # Smooth cosine cutoff & RBF expansion
        pair_mask = atom_mask.unsqueeze(2) & atom_mask.unsqueeze(1)
        eye = torch.eye(atom_types.shape[1], device=coords.device, dtype=torch.bool).unsqueeze(0)
        pair_mask = pair_mask & (~eye) & (dist <= self.cutoff)
        cutoff_w = 0.5 * (torch.cos(math.pi * torch.clamp(dist / self.cutoff, max=1.0)) + 1.0)
        cutoff_w = cutoff_w * pair_mask.to(coords.dtype)

        rbf = torch.exp(-self.rbf_gamma * (dist.unsqueeze(-1) - self.rbf_centers) ** 2) * cutoff_w.unsqueeze(-1)

        for edge_mlp, node_mlp in zip(self.edge_mlps, self.node_mlps):
            hi = h.unsqueeze(2).expand(-1, -1, h.shape[1], -1)
            hj = h.unsqueeze(1).expand(-1, h.shape[1], -1, -1)
            msg = edge_mlp(torch.cat([hi, hj, rbf], dim=-1)) * cutoff_w.unsqueeze(-1)
            deg = torch.clamp(cutoff_w.sum(dim=2, keepdim=True), min=1.0)
            agg = msg.sum(dim=2) / deg
            h = h + node_mlp(torch.cat([h, agg], dim=-1))
            h = h * atom_mask.unsqueeze(-1).to(h.dtype)

        mask_f = atom_mask.unsqueeze(-1).to(h.dtype)
        mean_pool = h.sum(dim=1) / torch.clamp(mask_f.sum(dim=1), min=1.0)
        neg_inf = torch.where(atom_mask.unsqueeze(-1), h, torch.full_like(h, -1e9))
        max_pool = neg_inf.max(dim=1).values
        max_pool = torch.where(mask_f.sum(dim=1) > 0, max_pool, torch.zeros_like(max_pool))
        return self.readout(torch.cat([mean_pool, max_pool], dim=-1))


# ---------------------------------------------------------------------------
# 4. Global Residual-Envelope & Adaptive-Tilt Certificate Audit (Theorem 2.5)
# ---------------------------------------------------------------------------


def benchmark_residual_envelope_adaptive_tilt(
    surrogate_energies: np.ndarray,
    exact_energies: np.ndarray,
    pilot_indices: np.ndarray,
    tilt_grid: tuple[float, ...] = (0.5, 0.75, 1.0, 1.25),
    delta: float = 0.05,
) -> dict[str, Any]:
    """Audit residual-envelope & adaptive Boltzmann-tilt certificates on real neural energies.

    Given a quadratic/landmark surrogate `E_hat(x)` and exact neural target energies `E(x)`:
    - Evaluates residual `r(x) = E(x) - beta * E_hat(x)` on a pilot sample `pilot_indices`
      (and checks empirical global envelope `M_emp = max_x |r(x) - mean(r)|` when enumerable).
    - Selects adaptive tilt `beta*` minimizing pilot importance-weight variance / KL bound.
    - Computes the certified importance-ratio TV upper bound via Pinsker/Chi-squared and
      empirical exact TV when `exact_energies` covers the full space.
    """
    e_hat = np.asarray(surrogate_energies, dtype=np.float64)
    e_true = np.asarray(exact_energies, dtype=np.float64)
    p_idx = np.asarray(pilot_indices, dtype=np.int64)

    # True normalized target over evaluated pool
    log_pi = e_true - np.max(e_true)
    pi = np.exp(log_pi)
    pi /= pi.sum()

    best: dict[str, Any] | None = None
    sweep: list[dict[str, float]] = []
    n_p = max(1, len(p_idx))
    hoeffding_eps = math.sqrt(math.log(2.0 / max(delta, 1e-6)) / (2.0 * n_p))

    for beta in tilt_grid:
        log_q = beta * e_hat
        log_q -= np.max(log_q)
        q = np.exp(log_q)
        q /= q.sum()

        # Log importance weights on pilot & full pool
        log_w_full = e_true - beta * e_hat
        log_w_pilot = log_w_full[p_idx]
        w_p = np.exp(log_w_pilot - np.max(log_w_pilot))
        w_p_norm = w_p / np.mean(w_p)
        ess_frac = float((np.sum(w_p) ** 2) / (n_p * np.sum(w_p**2) + 1e-12))

        # Exact TV(q, pi) on full space
        exact_tv = float(0.5 * np.sum(np.abs(q - pi)))

        # Empirical residual envelope width on pilot (and global if enumerable)
        r_pilot = log_w_pilot - np.mean(log_w_pilot)
        env_pilot = float(np.max(np.abs(r_pilot)))
        r_global = log_w_full - np.mean(log_w_full)
        env_global = float(np.max(np.abs(r_global)))

        # Certified TV bound using global residual oscillation `osc = max(r) - min(r)` (Theorem 2.5):
        # For bounded log-density ratio `osc`, KL(pi || q) <= osc^2 / 8 => TV <= min(1, osc / 4),
        # and pilot-estimated chi-square bound `0.5 * sqrt(max(0, E_q[(w/E[w] - 1)^2])) + hoeffding`.
        osc_global = float(np.max(log_w_full) - np.min(log_w_full))
        global_envelope_tv_ub = float(min(1.0, 0.25 * osc_global))
        chi2_pilot = float(np.mean((w_p_norm - 1.0) ** 2))
        pilot_tv_est = float(min(1.0, 0.5 * math.sqrt(max(chi2_pilot, 0.0)) + hoeffding_eps))

        row = {
            "beta": float(beta),
            "exact_tv": exact_tv,
            "pilot_ess_frac": ess_frac,
            "pilot_env_max": env_pilot,
            "global_env_max": env_global,
            "global_osc": osc_global,
            "global_envelope_tv_ub": global_envelope_tv_ub,
            "pilot_chi2_tv_ub": pilot_tv_est,
            "global_ub_valid": float(global_envelope_tv_ub + 1e-9 >= exact_tv),
            "pilot_ub_valid": float(pilot_tv_est + 1e-9 >= exact_tv),
        }
        sweep.append(row)
        if best is None or row["pilot_ess_frac"] > best["pilot_ess_frac"]:
            best = row

    assert best is not None
    return {
        "best_beta": best["beta"],
        "best": best,
        "sweep": sweep,
    }


# ---------------------------------------------------------------------------
# 5. Direct Preference Optimization (DPO) Loss for Antibody / Sequence Baselines
# ---------------------------------------------------------------------------


def dpo_preference_loss(
    policy_chosen_logps: torch.Tensor,
    policy_rejected_logps: torch.Tensor,
    ref_chosen_logps: torch.Tensor,
    ref_rejected_logps: torch.Tensor,
    beta: float = 0.5,
) -> tuple[torch.Tensor, dict[str, float]]:
    """Exact Bradley-Terry DPO loss: `-E[log sigma(beta * ((log pi(y_w) - log pi_ref(y_w)) - (log pi(y_l) - log pi_ref(y_l))))]`."""
    pi_logratios = policy_chosen_logps - policy_rejected_logps
    ref_logratios = ref_chosen_logps - ref_rejected_logps
    logits = float(beta) * (pi_logratios - ref_logratios)
    loss = -F.logsigmoid(logits).mean()
    with torch.no_grad():
        acc = float((logits > 0).float().mean().item())
        margin = float(logits.mean().item())
    return loss, {"dpo_pref_acc": acc, "dpo_margin": margin}
