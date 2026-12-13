"""Layer-0 Domain-Agnostic PyTorch Module: Hermite-Gaussian Distributional Fibers + Cayley Orthogonal Cellular Sheaf
+ Semidirect Residual Operator (A_CellGemma ⋉ A_SGC).

Mathematical guarantees:
  1. Finite-grid discrete Parseval-Wasserstein isometry on M=64 equal-mass normal quantiles:
     (1/M) ||Q_P - Q_Q||_2^2 == ||alpha_P - alpha_Q||_2^2 to machine precision on the K-dim span,
     with psi_0 == 1 so alpha_0 == E[X] identically.
  2. Strict monotone non-negative quantile reconstruction via torch.sort(clamp(alpha @ B^T, min=0)).
  3. Exact Cayley-parameterized orthogonal parallel transport P_{j->i} = (I - A)(I + A)^{-1} in O(K)
     satisfying P^T P == I_K to machine precision.
  4. Strict zero-leakage manifold/module fitting on control + train perturbations ONLY.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import torch
import torch.nn as nn
from numpy.polynomial.hermite_e import hermeval
from scipy.stats import norm
from sklearn.cluster import MiniBatchKMeans


class HermiteQuantileFiber(nn.Module):
    """Exact discrete orthonormal probabilists' Hermite-Gaussian quantile fiber encoder/decoder."""

    def __init__(self, k_modes: int = 8, m_grid: int = 64) -> None:
        super().__init__()
        self.k_modes = int(k_modes)
        self.m_grid = int(m_grid)

        # Equal-mass quantile grid u_m = (m + 0.5) / M, z_m = Phi^{-1}(u_m)
        u = (np.arange(self.m_grid, dtype=np.float64) + 0.5) / self.m_grid
        z = norm.ppf(u)

        # Normalized probabilists' Hermite polynomials He_k(z) / sqrt(k!)
        cols = []
        fact = 1.0
        for k in range(self.k_modes):
            if k > 1:
                fact *= float(k)
            coeffs = np.zeros(k + 1, dtype=np.float64)
            coeffs[k] = 1.0
            vals = hermeval(z, coeffs) / np.sqrt(fact)
            cols.append(vals)
        raw_B = np.stack(cols, axis=1)  # (M, K)

        # Thin QR orthonormalization under uniform weight (1/M): (1/M) B^T B = I_K
        # Preserve psi_0 === +1 exactly and align sign of each column with analytical He_k(z)
        Q_mat, _ = np.linalg.qr(raw_B)
        B = Q_mat * np.sqrt(float(self.m_grid))
        for k in range(self.k_modes):
            if float(np.dot(B[:, k], raw_B[:, k])) < 0.0:
                B[:, k] *= -1.0
        B[:, 0] = 1.0  # exact constant mode -> alpha_0 === mean(Q)

        self.register_buffer("u_grid", torch.tensor(u, dtype=torch.float32))
        self.register_buffer("z_grid", torch.tensor(z, dtype=torch.float32))
        self.register_buffer("basis", torch.tensor(B, dtype=torch.float32))  # (M, K)

    def encode_empirical_numpy(self, X_cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Encode single-cell matrix X_cells (N_cells, N_genes) into:
          - Q: (N_genes, M) equal-mass empirical quantiles
          - alpha: (N_genes, K) exact discrete Hermite fiber coefficients
        """
        u_np = self.u_grid.cpu().numpy()
        # np.quantile along cell axis (axis=0) -> (M, N_genes) -> transpose to (N_genes, M)
        Q = np.quantile(X_cells, u_np, axis=0, method="linear").T.astype(np.float32)
        B_np = self.basis.cpu().numpy()
        alpha = (Q @ B_np / float(self.m_grid)).astype(np.float32)
        return Q, alpha

    def encode_quantiles(self, Q: torch.Tensor) -> torch.Tensor:
        """Project quantile tensor (..., M) -> fiber coefficients (..., K)."""
        return torch.matmul(Q, self.basis) / float(self.m_grid)

    def decode_quantiles(self, alpha: torch.Tensor) -> torch.Tensor:
        """Strict monotone, non-negative equal-mass quantile reconstruction (..., M)."""
        raw_q = torch.matmul(alpha, self.basis.T)
        clamped = torch.clamp(raw_q, min=0.0)
        return torch.sort(clamped, dim=-1).values


class OrthogonalSheafLayer(nn.Module):
    """Module-level cellular sheaf with Cayley-parameterized orthogonal parallel transport P_{j->i} in O(K)."""

    def __init__(
        self,
        num_nodes: int,
        fiber_dim: int,
        edge_src: np.ndarray,
        edge_dst: np.ndarray,
        edge_weights: np.ndarray,
        n_steps: int = 2,
    ) -> None:
        super().__init__()
        self.num_nodes = int(num_nodes)
        self.fiber_dim = int(fiber_dim)
        self.n_steps = int(n_steps)
        n_edges = len(edge_src)

        self.register_buffer("edge_src", torch.tensor(edge_src, dtype=torch.long))
        self.register_buffer("edge_dst", torch.tensor(edge_dst, dtype=torch.long))
        w = torch.tensor(edge_weights, dtype=torch.float32)
        # Row-normalize incoming weights per destination node for stable diffusion
        deg = torch.zeros(num_nodes, dtype=torch.float32)
        deg.index_add_(0, self.edge_dst, w)
        w_norm = w / deg[self.edge_dst].clamp(min=1e-6)
        self.register_buffer("edge_w", w)
        self.register_buffer("edge_w_norm", w_norm)
        self.register_buffer("eye_k", torch.eye(fiber_dim, dtype=torch.float32))

        # Skew-symmetric generator parameters per directed edge (initialized near identity P ~ I)
        self.raw_skew = nn.Parameter(0.02 * torch.randn(n_edges, fiber_dim, fiber_dim))
        self.raw_eta = nn.Parameter(torch.tensor(-1.0))  # sigmoid(-1)*0.5 ~ 0.135

    def transport_matrices(self) -> torch.Tensor:
        """Compute exact orthogonal parallel transport P_{j->i} = (I - A)(I + A)^{-1} in O(K)."""
        A = 0.5 * (self.raw_skew - self.raw_skew.transpose(-1, -2))
        I = self.eye_k.unsqueeze(0)
        return torch.linalg.solve(I + A, I - A)  # (E, K, K)

    def coboundary_energy(self, stalks: torch.Tensor, P: torch.Tensor | None = None) -> torch.Tensor:
        """Compute per-sample normalized sheaf coboundary energy E_sheaf(S) of shape (B,)."""
        if P is None:
            P = self.transport_matrices()
        # stalks: (B, V, K)
        s_src = stalks[:, self.edge_src, :]  # (B, E, K)
        s_dst = stalks[:, self.edge_dst, :]  # (B, E, K)
        transported = torch.einsum("eij,bej->bei", P, s_src)
        diff_sq = ((s_dst - transported) ** 2).sum(dim=-1)  # (B, E)
        w_sum = self.edge_w.sum().clamp(min=1e-6)
        return (diff_sq * self.edge_w.unsqueeze(0)).sum(dim=-1) / w_sum

    def forward(self, stalks: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        """Run n_steps of Cayley-orthogonal sheaf diffusion; return (refined_stalks, coboundary_energy_per_sample)."""
        P = self.transport_matrices()
        eta = 0.45 * torch.sigmoid(self.raw_eta)
        S = stalks
        B, V, K = S.shape
        for _ in range(self.n_steps):
            s_src = S[:, self.edge_src, :]
            s_dst = S[:, self.edge_dst, :]
            transported = torch.einsum("eij,bej->bei", P, s_src)
            msg = (s_dst - transported) * self.edge_w_norm.view(1, -1, 1)  # (B, E, K)
            lap = torch.zeros_like(S)
            lap.index_add_(1, self.edge_dst, msg)
            S = S - eta * lap
        energy = self.coboundary_energy(S, P=P)
        return S, energy


@dataclass
class TrainManifoldArtifacts:
    train_pert_names: list[str]
    svd_basis: np.ndarray          # (G, r)
    svd_svals: np.ndarray          # (r,)
    active_gene_idx: np.ndarray    # (N_active,)
    module_assign: np.ndarray      # (N_active, V) normalized module weights
    module_centers: np.ndarray     # (N_active,) int cluster ids
    edge_src: np.ndarray
    edge_dst: np.ndarray
    edge_weights: np.ndarray
    train_mean_delta: np.ndarray   # (G,)
    train_latent_cov_inv: np.ndarray  # (r, r) regularized inverse cov for B1 Mahalanobis
    train_latent_mean: np.ndarray  # (r,)


def fit_train_manifold_and_sheaf(
    train_pert_names: list[str],
    train_true_deltas: np.ndarray,   # (N_train, G)
    ctrl_std: np.ndarray,            # (G,)
    forbidden_test_perts: set[str],
    svd_rank: int = 40,
    n_active_genes: int = 2000,
    n_modules: int = 64,
    knn_k: int = 6,
    seed: int = 42,
) -> TrainManifoldArtifacts:
    """Strictly leakage-free fitting of SVD basis U_r, active HVG/variable gene set, and module sheaf graph
    using control + train perturbations ONLY."""
    leak = set(train_pert_names) & set(forbidden_test_perts)
    if leak:
        raise AssertionError(f"ZERO-LEAKAGE VIOLATION: test perturbations in fit_train_manifold: {sorted(leak)[:5]}")

    n_train, n_genes = train_true_deltas.shape
    train_mean_delta = train_true_deltas.mean(axis=0).astype(np.float32)

    # 1) Uncentered thin SVD on train_true_deltas (captures mean-shift + top epistasis/perturbation directions)
    r = min(int(svd_rank), n_train - 1, n_genes)
    _, svals, Vt = np.linalg.svd(train_true_deltas.astype(np.float64), full_matrices=False)
    U_r = Vt[:r].T.astype(np.float32)  # (G, r)
    svals_r = svals[:r].astype(np.float32)

    # Train latent distribution for B1 Mahalanobis distance
    Z_train = train_true_deltas @ U_r  # (N_train, r)
    z_mu = Z_train.mean(axis=0).astype(np.float32)
    z_cov = np.cov(Z_train.T) + 0.1 * np.eye(r, dtype=np.float64)
    z_cov_inv = np.linalg.inv(z_cov).astype(np.float32)

    # 2) Train-only top active/variable gene selection (never touches test DE20 lists!)
    train_var = np.var(train_true_deltas, axis=0)
    train_mag = np.mean(np.abs(train_true_deltas), axis=0)
    activity_score = (train_var / (np.max(train_var) + 1e-8)) + 0.7 * (train_mag / (np.max(train_mag) + 1e-8)) + 0.25 * (ctrl_std / (np.max(ctrl_std) + 1e-8))
    n_act = min(int(n_active_genes), n_genes)
    active_idx = np.sort(np.argsort(activity_score)[::-1][:n_act]).astype(np.int64)

    # 3) Co-expression module clustering on active genes using train_true_deltas ONLY
    gene_feats = train_true_deltas[:, active_idx].T  # (N_act, N_train)
    norms = np.linalg.norm(gene_feats, axis=1, keepdims=True) + 1e-8
    gene_feats_norm = gene_feats / norms
    v_eff = min(int(n_modules), n_act)
    km = MiniBatchKMeans(n_clusters=v_eff, random_state=seed, batch_size=256, n_init=5)
    labels = km.fit_predict(gene_feats_norm)

    # Soft assignment matrix (N_act, V) + module profiles (V, N_train)
    assign = np.zeros((n_act, v_eff), dtype=np.float32)
    assign[np.arange(n_act), labels] = 1.0
    mod_counts = np.maximum(assign.sum(axis=0, keepdims=True), 1.0)
    mod_profiles = (assign.T @ gene_feats) / mod_counts.T  # (V, N_train)
    mp_norm = mod_profiles / (np.linalg.norm(mod_profiles, axis=1, keepdims=True) + 1e-8)
    corr_mat = np.abs(mp_norm @ mp_norm.T)
    np.fill_diagonal(corr_mat, -1.0)

    # Sparse k-NN undirected sheaf graph (symmetric edges with positive weights)
    edge_dict: dict[tuple[int, int], float] = {}
    k_eff = min(int(knn_k), v_eff - 1)
    for i in range(v_eff):
        nbrs = np.argsort(corr_mat[i])[::-1][:k_eff]
        for j in nbrs:
            w = float(max(0.05, corr_mat[i, j]))
            edge_dict[(int(j), int(i))] = max(edge_dict.get((int(j), int(i)), 0.0), w)
            edge_dict[(int(i), int(j))] = max(edge_dict.get((int(i), int(j)), 0.0), w)

    edges = sorted(edge_dict.items())
    edge_src = np.array([e[0][0] for e in edges], dtype=np.int64)
    edge_dst = np.array([e[0][1] for e in edges], dtype=np.int64)
    edge_weights = np.array([e[1] for e in edges], dtype=np.float32)

    return TrainManifoldArtifacts(
        train_pert_names=list(train_pert_names),
        svd_basis=U_r,
        svd_svals=svals_r,
        active_gene_idx=active_idx,
        module_assign=assign,
        module_centers=labels.astype(np.int64),
        edge_src=edge_src,
        edge_dst=edge_dst,
        edge_weights=edge_weights,
        train_mean_delta=train_mean_delta,
        train_latent_cov_inv=z_cov_inv,
        train_latent_mean=z_mu,
    )


class CellGemmaSGCModel(nn.Module):
    """Semidirect Residual Operator (A_CellGemma ⋉ A_SGC):
      - Mean head: anchors smoothly on masked train single-gene deltas + spectrally-denoised CellGemma
        in U_r, adding a learned symmetric bilinear/Hadamard non-additive epistasis residual.
      - Distributional fiber head (K=8 Hermite-Gaussian): maps predicted mean + control fiber + latent
        epistasis state onto V co-expression module stalks, refines via Cayley-orthogonal cellular sheaf
        transport (OrthogonalSheafLayer), and decodes gene-level higher-order Hermite modes k=1..K-1.
    """

    def __init__(
        self,
        svd_basis: np.ndarray,        # (G, r)
        active_gene_idx: np.ndarray,  # (N_act,)
        module_assign: np.ndarray,    # (N_act, V)
        edge_src: np.ndarray,
        edge_dst: np.ndarray,
        edge_weights: np.ndarray,
        ctrl_alpha_active: np.ndarray,  # (N_act, K)
        train_mean_delta: np.ndarray,   # (G,)
        k_modes: int = 8,
        hidden_dim: int = 128,
        k0_only: bool = False,
        ortho_gamma: float = 0.0,
        ortho_tau: float = 0.05,
    ) -> None:
        super().__init__()
        self.n_genes, self.svd_rank = svd_basis.shape
        self.n_active = len(active_gene_idx)
        self.n_modules = module_assign.shape[1]
        self.k_modes = int(k_modes)
        self.k0_only = bool(k0_only)
        self.ortho_gamma = float(ortho_gamma)
        self.ortho_tau = float(ortho_tau)

        self.register_buffer("U_r", torch.tensor(svd_basis, dtype=torch.float32))  # (G, r)
        self.register_buffer("U_r_active", torch.tensor(svd_basis[active_gene_idx], dtype=torch.float32))  # (N_act, r)
        self.register_buffer("active_idx", torch.tensor(active_gene_idx, dtype=torch.long))
        # Module pooling/unpooling matrices
        col_sums = np.maximum(module_assign.sum(axis=0, keepdims=True), 1.0)
        self.register_buffer("pool_mat", torch.tensor((module_assign / col_sums).T, dtype=torch.float32))  # (V, N_act)
        self.register_buffer("unpool_mat", torch.tensor(module_assign, dtype=torch.float32))  # (N_act, V)
        self.register_buffer("ctrl_alpha_active", torch.tensor(ctrl_alpha_active, dtype=torch.float32))  # (N_act, K)
        self.register_buffer("train_mean_delta", torch.tensor(train_mean_delta, dtype=torch.float32))  # (G,)
        self.register_buffer("z_train_mean", torch.tensor(train_mean_delta @ svd_basis, dtype=torch.float32))  # (r,)

        # Learnable anchor blending weights (initialized to strong shrinkage toward denoised CellGemma & seen anchors)
        self.logit_beta_unseen = nn.Parameter(torch.tensor(0.3))   # weight on denoised CellGemma for 0-seen
        self.logit_beta_one = nn.Parameter(torch.tensor(0.0))      # weight on denoised CellGemma(unseen) for 1-seen
        self.cg_shrink = nn.Parameter(torch.tensor(0.55))          # spectral shrinkage scale on denoised CG
        self.raw_cg_alpha = nn.Parameter(torch.tensor(0.25))       # preserved raw CellGemma DE residual weight
        self.seen_scale = nn.Parameter(torch.tensor(1.0))          # scale on seen single-gene sum

        # Symmetric bilinear epistasis + residual MLP in latent U_r space
        # Input features: [z_anchor (r), z_cg_ab (r), z_cg_sum (r), z_had (r), z_anchor - z_cg_ab (r), flags (3)]
        in_dim = 5 * self.svd_rank + 3
        self.epistasis_net = nn.Sequential(
            nn.Linear(in_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(0.15),
            nn.Linear(hidden_dim, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, self.svd_rank),
        )
        # Initialize final epistasis layer small so model starts cleanly at anchored prior
        nn.init.zeros_(self.epistasis_net[-1].weight)
        nn.init.zeros_(self.epistasis_net[-1].bias)
        self.epi_gate = nn.Parameter(torch.tensor(0.35))

        # --- Layer-0 Hermite-Gaussian Distributional Fiber + Orthogonal Sheaf ---
        # Project latent perturbation state into module-level K-dim initial fiber shift
        self.latent_to_mod_fiber = nn.Sequential(
            nn.Linear(2 * self.svd_rank + 3, hidden_dim),
            nn.GELU(),
            nn.Linear(hidden_dim, self.n_modules * self.k_modes),
        )
        nn.init.normal_(self.latent_to_mod_fiber[-1].weight, std=0.01)
        nn.init.zeros_(self.latent_to_mod_fiber[-1].bias)

        self.sheaf = OrthogonalSheafLayer(
            num_nodes=self.n_modules,
            fiber_dim=self.k_modes,
            edge_src=edge_src,
            edge_dst=edge_dst,
            edge_weights=edge_weights,
            n_steps=2,
        )

        # Gene-level distributional residual head combining:
        # [ctrl_alpha (K), pred_mean_delta_g (1), |pred_mean_delta_g| (1), sheaf_module_fiber (K)] -> delta_alpha (K-1)
        self.gene_fiber_head = nn.Sequential(
            nn.Linear(2 * self.k_modes + 2, 32),
            nn.GELU(),
            nn.Linear(32, self.k_modes - 1),
        )
        nn.init.normal_(self.gene_fiber_head[-1].weight, std=0.01)
        nn.init.zeros_(self.gene_fiber_head[-1].bias)

    def forward(
        self,
        delta_cg_ab: torch.Tensor,          # (B, G) frozen CellGemma prediction for perturbation p
        delta_cg_a: torch.Tensor,           # (B, G) frozen CellGemma for component A (or 0)
        delta_cg_b: torch.Tensor,           # (B, G) frozen CellGemma for component B (or 0)
        seen_anchor_a: torch.Tensor,        # (B, G) train single delta A if seen, else 0
        seen_anchor_b: torch.Tensor,        # (B, G) train single delta B if seen, else 0
        has_seen_a: torch.Tensor,           # (B, 1) float in {0, 1}
        has_seen_b: torch.Tensor,           # (B, 1) float in {0, 1}
        is_double: torch.Tensor,            # (B, 1) float in {0, 1}
    ) -> dict[str, torch.Tensor]:
        B = delta_cg_ab.shape[0]
        # Project all inputs onto train-fitted U_r subspace (spectral denoising of 17k scalar-MLP noise!)
        z_cg_ab = delta_cg_ab @ self.U_r   # (B, r)
        z_cg_a = delta_cg_a @ self.U_r     # (B, r)
        z_cg_b = delta_cg_b @ self.U_r     # (B, r)
        z_s_a = seen_anchor_a @ self.U_r   # (B, r)
        z_s_b = seen_anchor_b @ self.U_r   # (B, r)

        n_seen = has_seen_a + has_seen_b   # (B, 1) in {0, 1, 2}
        beta_0 = torch.sigmoid(self.logit_beta_unseen)
        beta_1 = torch.sigmoid(self.logit_beta_one)
        cg_s = self.cg_shrink

        # Preserve full-17k CellGemma DE signal for unseen-gene components while spectrally denoising low-signal genes!
        raw_a = torch.clamp(self.raw_cg_alpha, 0.0, 0.8)
        cg_ab_den = (z_cg_ab @ self.U_r.T) * cg_s + raw_a * delta_cg_ab
        cg_a_den = (z_cg_a @ self.U_r.T) * cg_s + raw_a * delta_cg_a
        cg_b_den = (z_cg_b @ self.U_r.T) * cg_s + raw_a * delta_cg_b
        mu_tr = self.train_mean_delta.unsqueeze(0).expand(B, -1)

        # Clean semidirect anchor in full 17,169-gene space (zero leakage of unseen singles!)
        anchor_2seen = self.seen_scale * (seen_anchor_a + seen_anchor_b)
        anchor_1seen = has_seen_a * (self.seen_scale * seen_anchor_a + beta_1 * cg_b_den + (1.0 - beta_1) * mu_tr) + \
                       has_seen_b * (self.seen_scale * seen_anchor_b + beta_1 * cg_a_den + (1.0 - beta_1) * mu_tr)
        # For 0-seen doubles, combine denoised CellGemma(A+B) and 0.5*(CellGemma(A)+CellGemma(B)) + train_mean
        cg_0_comb = 0.5 * cg_ab_den + 0.5 * (0.5 * (cg_a_den + cg_b_den))
        anchor_0seen = beta_0 * cg_0_comb + (1.0 - beta_0) * mu_tr

        # For single-gene training/eval perturbations: use seen single if available else 0-seen CellGemma blend
        anchor_single = has_seen_a * (self.seen_scale * seen_anchor_a) + (1.0 - has_seen_a) * (beta_0 * cg_ab_den + (1.0 - beta_0) * mu_tr)
        anchor_double = torch.where(
            n_seen >= 1.5,
            anchor_2seen,
            torch.where(n_seen >= 0.5, anchor_1seen, anchor_0seen),
        )
        delta_anchor = torch.where(is_double >= 0.5, anchor_double, anchor_single)

        # Symmetric bilinear/Hadamard interaction features in U_r (order-invariant in A, B!)
        z_a_eff = has_seen_a * z_s_a + (1.0 - has_seen_a) * (cg_s * z_cg_a)
        z_b_eff = has_seen_b * z_s_b + (1.0 - has_seen_b) * (cg_s * z_cg_b)
        z_had = is_double * (z_a_eff * z_b_eff)
        z_anchor = delta_anchor @ self.U_r
        z_cg_sum = is_double * (z_cg_a + z_cg_b) + (1.0 - is_double) * z_cg_ab
        flags = torch.cat([n_seen / 2.0, is_double, (n_seen >= 1.5).float()], dim=-1)  # (B, 3)

        epi_in = torch.cat([z_anchor, z_cg_ab, z_cg_sum, z_had, z_anchor - z_cg_ab, flags], dim=-1)
        # Gate nonlinear epistasis magnitude smoothly by seen-anchor evidence so 0-seen doesn't overfit train doubles
        seen_conf = 0.20 + 0.80 * (n_seen / 2.0)
        z_epi = seen_conf * self.epi_gate * self.epistasis_net(epi_in)  # (B, r)

        # Full 17,169-gene predicted mean delta
        pred_delta_mean = delta_anchor + (z_epi @ self.U_r.T)  # (B, G)

        # 0226c Zero-Anchor Orthogonal Pass-Through Gate:
        # Strictly active ONLY when seen_count == 0 (leaves both_seen & one_seen 100% untouched!).
        # Soft-thresholds (I - U_r U_r^T) Delta_CG so genuine high-magnitude unseen-gene DE peaks
        # pass through cleanly while suppressing low-amplitude scalar-MLP noise.
        if self.ortho_gamma > 0.0:
            zero_anchor_mask = (n_seen < 0.5).float()  # (B, 1): 1 only when seen_count == 0
            orth_res = delta_cg_ab - (z_cg_ab @ self.U_r.T)
            soft_orth = torch.sign(orth_res) * torch.clamp(orth_res.abs() - self.ortho_tau, min=0.0)
            pred_delta_mean = pred_delta_mean + (self.ortho_gamma * zero_anchor_mask) * soft_orth

        pred_delta_active = pred_delta_mean[:, self.active_idx]  # (B, N_act)

        # --- Layer-0 Distributional Hermite Fiber + Cayley Orthogonal Sheaf ---
        # Seed module stalks with pooled (ctrl_alpha + mean_shift on k=0) + latent epistasis shift
        ctrl_a = self.ctrl_alpha_active.unsqueeze(0).expand(B, -1, -1)  # (B, N_act, K)
        mean_shift_k = torch.zeros_like(ctrl_a)
        mean_shift_k[:, :, 0] = pred_delta_active
        base_gene_fiber = ctrl_a + mean_shift_k  # (B, N_act, K)

        mod_base = torch.einsum("vn,bnk->bvk", self.pool_mat, base_gene_fiber)  # (B, V, K)
        mod_delta = self.latent_to_mod_fiber(torch.cat([z_anchor + z_epi, z_cg_ab, flags], dim=-1)).view(B, self.n_modules, self.k_modes)
        stalks_in = mod_base + mod_delta
        stalks_refined, sheaf_energy = self.sheaf(stalks_in)  # (B, V, K), (B,)

        if self.k0_only:
            # Strict K=1 ablation: keep k=1..K-1 identically equal to control fiber (zero higher-order shift!)
            pred_alpha_active = base_gene_fiber
        else:
            gene_mod_ctx = torch.einsum("nv,bvk->bnk", self.unpool_mat, stalks_refined)  # (B, N_act, K)
            g_in = torch.cat(
                [
                    ctrl_a,
                    pred_delta_active.unsqueeze(-1),
                    pred_delta_active.abs().unsqueeze(-1),
                    gene_mod_ctx,
                ],
                dim=-1,
            )  # (B, N_act, 2K + 2)
            delta_higher = self.gene_fiber_head(g_in)  # (B, N_act, K - 1)
            pred_alpha_active = torch.cat(
                [
                    (ctrl_a[:, :, 0] + pred_delta_active).clamp(min=0.0).unsqueeze(-1),
                    ctrl_a[:, :, 1:] + delta_higher,
                ],
                dim=-1,
            )

        return {
            "pred_delta_mean": pred_delta_mean,        # (B, G)
            "pred_alpha_active": pred_alpha_active,    # (B, N_act, K)
            "sheaf_energy": sheaf_energy,              # (B,)
            "stalks_refined": stalks_refined,          # (B, V, K)
            "z_epi": z_epi,                            # (B, r)
            "z_pred": z_anchor + z_epi,                # (B, r)
        }
