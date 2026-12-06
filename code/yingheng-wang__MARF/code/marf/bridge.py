"""Morphology-Anchored Conditional Bridge Flow (MARF) and ODE integrators."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Dict, Optional, Tuple
import torch
import torch.nn as nn

from .backbone import SinusoidalTimeEncoder, TissueManifoldNetwork
from .config import FlowConfig, LossConfig, ModelConfig
from .objectives import MARFObjective


@dataclass
class GenerationOutput:
    """Whole-slide generation summary returned by :meth:`MARF.generate`."""

    mean: torch.Tensor                   # [B, N, G]
    std: torch.Tensor                    # [B, N, G]
    anchor: Optional[torch.Tensor] = None  # [B, N, G] or None


class MorphologyBaseline(nn.Module):
    """Cell-intrinsic morphology baseline predictor ``mu_phi(I_i)``."""

    def __init__(
        self,
        feature_dim: int,
        num_genes: int,
        arch: str = "mlp",
        hidden_dim: int = 256,
        dropout: float = 0.25,
    ):
        super().__init__()
        if arch == "linear":
            self.net = nn.Sequential(
                nn.LayerNorm(feature_dim),
                nn.Dropout(dropout),
                nn.Linear(feature_dim, num_genes),
            )
        elif arch == "mlp":
            self.net = nn.Sequential(
                nn.LayerNorm(feature_dim),
                nn.Dropout(dropout),
                nn.Linear(feature_dim, hidden_dim),
                nn.GELU(),
                nn.Dropout(dropout),
                nn.Linear(hidden_dim, num_genes),
            )
        else:
            raise ValueError(f"Unsupported anchor_arch '{arch}'. Choose 'mlp' or 'linear'.")

    def forward(self, visual: torch.Tensor) -> torch.Tensor:
        return self.net(visual)


class ResidualScaleTracker(nn.Module):
    """Exponential moving average tracker for per-gene residual standard deviation."""

    def __init__(self, num_genes: int, init_sigma: float = 0.5, momentum: float = 0.05):
        super().__init__()
        self.momentum = momentum
        self.register_buffer("sigma", torch.full((num_genes,), init_sigma))
        self.register_buffer("num_updates", torch.tensor(0, dtype=torch.long))

    @torch.no_grad()
    def update(self, residuals: torch.Tensor, spot_mask: torch.Tensor) -> None:
        valid = residuals[spot_mask]
        if valid.size(0) < 4:
            return
        batch_std = valid.std(dim=0).clamp(0.05, 5.0)
        if int(self.num_updates.item()) == 0:
            self.sigma.copy_(batch_std)
        else:
            self.sigma.mul_(1.0 - self.momentum).add_(batch_std * self.momentum)
        self.num_updates.add_(1)


def sample_zinb_prior(
    shape: Tuple[int, ...],
    device: torch.device,
    dtype: torch.dtype,
    total_count: float = 1.0,
    logits: float = 0.1,
    zi_logits: float = 0.0,
    log_normalize: bool = True,
) -> torch.Tensor:
    """Sample from a Zero-Inflated Negative Binomial prior (used for direct-flow ablations)."""
    tc = torch.full((1,), total_count, device=device, dtype=torch.float32)
    lg = torch.full((1,), logits, device=device, dtype=torch.float32)
    nb_samples = torch.distributions.NegativeBinomial(total_count=tc, logits=lg).sample(shape).squeeze(-1)
    zi_prob = torch.sigmoid(torch.tensor(zi_logits, device=device, dtype=torch.float32))
    keep_mask = (torch.rand(shape, device=device) >= zi_prob).float()
    raw = nb_samples * keep_mask
    if log_normalize:
        raw = torch.log1p(raw)
    return raw.to(dtype=dtype)


def integrate_x1_ode(
    state: torch.Tensor,
    step_fn: Callable[[torch.Tensor, torch.Tensor], torch.Tensor],
    num_steps: int,
    solver: str = "euler",
) -> torch.Tensor:
    """Integrate an x1-parameterized linear flow from ``t=0.01`` to ``t=1.0``."""
    batch_size = state.size(0)
    device = state.device
    if num_steps <= 1:
        t0 = torch.full((batch_size,), 0.01, device=device)
        return step_fn(state, t0)

    grid = torch.linspace(0.01, 1.0, num_steps, device=device)
    pred = state
    for idx in range(num_steps - 1):
        t_cur = grid[idx].expand(batch_size)
        t_nxt = grid[idx + 1].expand(batch_size)
        dt = (t_nxt - t_cur)[:, None, None]

        pred_cur = step_fn(state, t_cur)
        if idx == num_steps - 2:
            pred = pred_cur
            break

        vel_cur = (pred_cur - state) / (1.0 - t_cur[:, None, None]).clamp(min=1e-4)
        euler_next = state + dt * vel_cur

        if solver == "heun" and float(grid[idx + 1].item()) < 0.995:
            pred_nxt = step_fn(euler_next, t_nxt)
            vel_nxt = (pred_nxt - euler_next) / (1.0 - t_nxt[:, None, None]).clamp(min=1e-4)
            state = state + dt * 0.5 * (vel_cur + vel_nxt)
        else:
            state = euler_next
    return pred


def integrate_velocity_ode(
    state: torch.Tensor,
    step_fn: Callable[[torch.Tensor, torch.Tensor], torch.Tensor],
    num_steps: int,
    solver: str = "heun",
) -> torch.Tensor:
    """Integrate a velocity-parameterized flow from ``t=0.0`` to ``t=1.0``."""
    batch_size = state.size(0)
    device = state.device
    if num_steps <= 1:
        t0 = torch.zeros((batch_size,), device=device)
        return state + step_fn(state, t0)

    grid = torch.linspace(0.0, 1.0, num_steps + 1, device=device)
    for idx in range(num_steps):
        t_cur = grid[idx].expand(batch_size)
        t_nxt = grid[idx + 1].expand(batch_size)
        dt = (t_nxt - t_cur)[:, None, None]

        vel_cur = step_fn(state, t_cur)
        euler_next = state + dt * vel_cur

        if solver == "heun":
            vel_nxt = step_fn(euler_next, t_nxt)
            state = state + dt * 0.5 * (vel_cur + vel_nxt)
        else:
            state = euler_next
    return state


class MARF(nn.Module):
    """Morphology-Anchored Anisotropic Bridge Flow for Whole-Slide Spatial Transcriptomics.

    Supports three flow parameterizations via ``flow_cfg.mode``:
      - ``"conditional_bridge"`` (default / Full MARF): anchors the prior distribution on the
        morphology baseline ``x_0 ~ N(sg(mu(I)), diag((alpha * sigma_r)^2))`` and directly
        predicts full target expression ``X_1`` without additive bias lock-in.
      - ``"direct"``: transports from a blind prior (ZINB or Gaussian) to ``X_1``.
      - ``"residual"``: transports zero-centered residuals ``r_1 = X_1 - sg(mu(I))`` and adds
        back ``mu(I)`` at readout.
    """

    def __init__(
        self,
        model_cfg: ModelConfig,
        flow_cfg: FlowConfig,
        loss_cfg: LossConfig,
    ):
        super().__init__()
        self.model_cfg = model_cfg
        self.flow_cfg = flow_cfg
        self.loss_cfg = loss_cfg

        if flow_cfg.mode not in {"conditional_bridge", "direct", "residual"}:
            raise ValueError(f"Unsupported flow mode '{flow_cfg.mode}'")

        self.uses_anchor = flow_cfg.mode in {"conditional_bridge", "residual"}
        self.time_encoder = SinusoidalTimeEncoder(model_cfg.hidden_dim)

        if self.uses_anchor:
            self.anchor = MorphologyBaseline(
                feature_dim=model_cfg.feature_dim,
                num_genes=model_cfg.num_genes,
                arch=flow_cfg.anchor_arch,
                hidden_dim=flow_cfg.anchor_hidden_dim,
                dropout=flow_cfg.anchor_dropout,
            )
            self.scale_tracker = ResidualScaleTracker(
                num_genes=model_cfg.num_genes,
                init_sigma=flow_cfg.fixed_sigma,
            )
        else:
            self.anchor = None
            self.scale_tracker = None

        self.backbone = TissueManifoldNetwork(
            cfg=model_cfg,
            zero_init_readout=(flow_cfg.mode == "residual"),
        )
        self.objective = MARFObjective(loss_cfg)

    def sample_timesteps(self, batch_size: int, device: torch.device) -> torch.Tensor:
        if self.flow_cfg.time_schedule == "logit_normal":
            return torch.sigmoid(torch.randn(batch_size, device=device)).clamp(0.005, 0.995)
        return torch.rand(batch_size, device=device).clamp(0.005, 0.995)

    def _sample_calibrated_noise(
        self,
        shape: Tuple[int, ...],
        device: torch.device,
        dtype: torch.dtype,
    ) -> torch.Tensor:
        eps = torch.randn(shape, device=device, dtype=dtype)
        if self.scale_tracker is not None and self.flow_cfg.sigma_mode == "ema":
            scale = self.scale_tracker.sigma.view(1, 1, -1).to(dtype=dtype) * self.flow_cfg.sigma_scale
            return eps * scale
        return eps * (self.flow_cfg.fixed_sigma * self.flow_cfg.sigma_scale)

    def _sample_direct_prior(
        self,
        shape: Tuple[int, ...],
        device: torch.device,
        dtype: torch.dtype,
    ) -> torch.Tensor:
        if self.flow_cfg.prior_kind == "gaussian":
            return torch.randn(shape, device=device, dtype=dtype)
        return sample_zinb_prior(
            shape=shape,
            device=device,
            dtype=dtype,
            total_count=self.flow_cfg.zinb_total_count,
            logits=self.flow_cfg.zinb_logits,
            zi_logits=self.flow_cfg.zinb_zi_logits,
            log_normalize=True,
        )

    def predict_backbone(
        self,
        noisy_state: torch.Tensor,
        visual: torch.Tensor,
        coords: torch.Tensor,
        t: torch.Tensor,
        anchor: Optional[torch.Tensor] = None,
        spot_mask: Optional[torch.Tensor] = None,
        cached_graphs=None,
    ):
        time_emb = self.time_encoder(t)
        return self.backbone(
            noisy_state=noisy_state,
            visual=visual,
            coords=coords,
            t=t,
            time_emb=time_emb,
            anchor=anchor,
            spot_mask=spot_mask,
            cached_graphs=cached_graphs,
        )

    def compute_training_loss(
        self,
        visual: torch.Tensor,
        coords: torch.Tensor,
        expression: torch.Tensor,
        spot_mask: Optional[torch.Tensor] = None,
    ) -> Tuple[torch.Tensor, torch.Tensor, Dict[str, float]]:
        if spot_mask is None:
            spot_mask = visual.abs().sum(dim=-1) > 0

        batch_size = expression.size(0)
        device = expression.device
        dtype = expression.dtype
        t = self.sample_timesteps(batch_size, device)
        t_view = t[:, None, None]

        if self.flow_cfg.mode == "conditional_bridge":
            assert self.anchor is not None and self.scale_tracker is not None
            mu = self.anchor(visual)
            anchor_loss = self.objective.compute_anchor_loss(mu, expression, spot_mask)
            mu_det = mu.detach()
            if self.training and self.flow_cfg.sigma_mode == "ema":
                self.scale_tracker.update(expression - mu_det, spot_mask)
            x0 = mu_det + self._sample_calibrated_noise(expression.shape, device, dtype)
            target_x1 = expression
            noisy_state = (1.0 - t_view) * x0 + t_view * target_x1
            anchor_cond = mu_det
            recon_offset = None
        elif self.flow_cfg.mode == "residual":
            assert self.anchor is not None and self.scale_tracker is not None
            mu = self.anchor(visual)
            anchor_loss = self.objective.compute_anchor_loss(mu, expression, spot_mask)
            mu_det = mu.detach()
            target_x1 = expression - mu_det
            if self.training and self.flow_cfg.sigma_mode == "ema":
                self.scale_tracker.update(target_x1, spot_mask)
            x0 = self._sample_calibrated_noise(expression.shape, device, dtype)
            noisy_state = (1.0 - t_view) * x0 + t_view * target_x1
            anchor_cond = mu_det
            recon_offset = mu_det if self.flow_cfg.detach_anchor else mu
        else:
            anchor_loss = expression.new_tensor(0.0)
            target_x1 = expression
            x0 = self._sample_direct_prior(expression.shape, device, dtype)
            noisy_state = (1.0 - t_view) * x0 + t_view * target_x1
            anchor_cond = None
            recon_offset = None

        net_out, graphs = self.predict_backbone(
            noisy_state=noisy_state,
            visual=visual,
            coords=coords,
            t=t,
            anchor=anchor_cond,
            spot_mask=spot_mask,
        )

        if self.flow_cfg.prediction_target == "v":
            flow_target = target_x1 - x0
            pred_x1 = noisy_state + (1.0 - t_view) * net_out
            structure_scale = float(t.mean().detach().item())
        else:
            flow_target = target_x1
            pred_x1 = net_out
            structure_scale = 1.0

        pred_full = (recon_offset + pred_x1) if recon_offset is not None else pred_x1

        total_loss, stats = self.objective(
            net_out=net_out,
            flow_target=flow_target,
            pred_full=pred_full,
            true_expression=expression,
            spot_mask=spot_mask,
            graphs=graphs,
            anchor_loss=anchor_loss,
            structure_scale=structure_scale,
        )
        return pred_full, total_loss, stats

    @torch.no_grad()
    def generate(
        self,
        visual: torch.Tensor,
        coords: torch.Tensor,
        spot_mask: Optional[torch.Tensor] = None,
        num_steps: Optional[int] = None,
        solver: Optional[str] = None,
        num_samples: int = 1,
    ) -> GenerationOutput:
        """Generate whole-slide spatial gene expression predictions and uncertainty estimates."""
        if spot_mask is None:
            spot_mask = visual.abs().sum(dim=-1) > 0

        steps = num_steps if num_steps is not None else self.flow_cfg.sample_steps
        ode_solver = solver if solver is not None else self.flow_cfg.eval_solver
        shape = (visual.size(0), visual.size(1), self.model_cfg.num_genes)
        device = visual.device
        dtype = visual.dtype

        anchor_pred = self.anchor(visual) if self.anchor is not None else None
        cached_graphs = self.backbone.precompute_graphs(coords, spot_mask)

        def step_fn(state: torch.Tensor, t_batch: torch.Tensor) -> torch.Tensor:
            out, _ = self.predict_backbone(
                noisy_state=state,
                visual=visual,
                coords=coords,
                t=t_batch,
                anchor=anchor_pred,
                spot_mask=spot_mask,
                cached_graphs=cached_graphs,
            )
            return out

        draws = []
        for _ in range(max(1, num_samples)):
            if self.flow_cfg.mode == "conditional_bridge":
                assert anchor_pred is not None
                x0 = anchor_pred + self._sample_calibrated_noise(shape, device, dtype)
            elif self.flow_cfg.mode == "residual":
                x0 = self._sample_calibrated_noise(shape, device, dtype)
            else:
                x0 = self._sample_direct_prior(shape, device, dtype)

            if self.flow_cfg.prediction_target == "v":
                pred = integrate_velocity_ode(x0, step_fn, num_steps=steps, solver=ode_solver)
            else:
                pred = integrate_x1_ode(x0, step_fn, num_steps=steps, solver=ode_solver)

            if self.flow_cfg.mode == "residual" and anchor_pred is not None:
                pred = anchor_pred + pred
            draws.append(pred)

        stacked = torch.stack(draws, dim=0)
        mean_pred = stacked.mean(dim=0)
        std_pred = stacked.std(dim=0) if stacked.size(0) > 1 else torch.zeros_like(mean_pred)
        return GenerationOutput(mean=mean_pred, std=std_pred, anchor=anchor_pred)
