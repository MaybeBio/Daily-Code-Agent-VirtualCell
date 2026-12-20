"""SAE architectures other than TopK, with the same interface (pre / encode / decode / W_dec, unit-norm decoder),
so every downstream stage (feature selection, additive steering, clamping) works unchanged.

  ReLUSAE       classic L1-penalised ReLU SAE with a fixed L1 coefficient; the coefficient is chosen by a
                full-length sweep so that the mean number of active latents per token (L0) is closest to the
                TopK SAEs' k (sparsity-matched as far as the sweep grid allows; the achieved L0 is reported).
  ThresholdSAE  BatchTopK SAE (Bussmann et al. 2024; the variant used by Pedrocchi et al.): during training the
                top (k x batch) activations across the whole batch are kept; at inference a single learned
                threshold (running mean of the smallest kept activation) is applied (JumpReLU-style).
  JumpReLUSAE   JumpReLU SAE (Rajamanoharan et al. 2024b): z = a * H(a - theta), learnable per-latent threshold
                theta = exp(log_theta); loss = MSE + lambda * L0, with straight-through estimators (rectangle
                kernel of bandwidth eps) for the gradient of both terms with respect to theta.
  GatedSAE      Gated SAE (Rajamanoharan et al. 2024a): a gate path and a magnitude path share the encoder
                directions (per-latent rescale exp(r_mag), separate biases); z = 1[pi_gate > 0] * ReLU(pi_mag);
                loss = MSE + lambda * L1(ReLU(pi_gate)) + auxiliary reconstruction from ReLU(pi_gate) through a
                frozen copy of the decoder.
All classes are constructed from (d_in, n_latents, k) and keep every learned tensor as a parameter / buffer, so
they round-trip through Dictionary.state() / Dictionary.from_state().
"""
from __future__ import annotations

import numpy as np
import torch
import torch.nn.functional as F

from scsteer.dictionaries import Dictionary, TopKSAE, _unit


class ReLUSAE(TopKSAE):
    def encode(self, x):
        return self.pre(x)


class ThresholdSAE(TopKSAE):
    def __init__(self, d_in: int, n_latents: int, k: int):
        super().__init__(d_in, n_latents, k)
        self.register_buffer("theta", torch.zeros(()))

    def encode(self, x):
        a = self.pre(x)
        return a * (a > self.theta)


class _JumpSTE(torch.autograd.Function):
    """a * H(a - theta). d/da = H(a - theta);  d/dtheta = -(theta / eps) * K((a - theta) / eps), K = rectangle."""

    @staticmethod
    def forward(ctx, a, theta, eps):
        ctx.save_for_backward(a, theta)
        ctx.eps = eps
        return a * (a > theta)

    @staticmethod
    def backward(ctx, g):
        a, theta = ctx.saved_tensors
        kern = ((a - theta).abs() < ctx.eps / 2).to(a.dtype)
        return g * (a > theta), (-(theta / ctx.eps) * kern * g).reshape(-1, theta.shape[0]).sum(0), None


class _StepSTE(torch.autograd.Function):
    """H(a - theta). No gradient to a;  d/dtheta = -(1 / eps) * K((a - theta) / eps)."""

    @staticmethod
    def forward(ctx, a, theta, eps):
        ctx.save_for_backward(a, theta)
        ctx.eps = eps
        return (a > theta).to(a.dtype)

    @staticmethod
    def backward(ctx, g):
        a, theta = ctx.saved_tensors
        kern = ((a - theta).abs() < ctx.eps / 2).to(a.dtype)
        return None, (-(1.0 / ctx.eps) * kern * g).reshape(-1, theta.shape[0]).sum(0), None


class JumpReLUSAE(TopKSAE):
    def __init__(self, d_in: int, n_latents: int, k: int):
        super().__init__(d_in, n_latents, k)
        self.log_theta = torch.nn.Parameter(torch.full((n_latents,), float(np.log(0.1))))

    @property
    def theta(self):
        return self.log_theta.exp()

    def preact(self, x):  # raw (un-rectified) pre-activation
        return (x - self.b_pre) @ self.W_enc.t() + self.b_enc

    def encode(self, x):
        a = self.preact(x)
        return a * (a > self.theta)  # theta > 0, so this equals ReLU(a) * H(a - theta)


class GatedSAE(TopKSAE):
    """b_enc is the gate bias; r_mag / b_mag are the magnitude path's per-latent log-rescale and bias."""

    def __init__(self, d_in: int, n_latents: int, k: int):
        super().__init__(d_in, n_latents, k)
        self.r_mag = torch.nn.Parameter(torch.zeros(n_latents))
        self.b_mag = torch.nn.Parameter(torch.zeros(n_latents))

    def paths(self, x):
        h = (x - self.b_pre) @ self.W_enc.t()
        return h + self.b_enc, h * self.r_mag.exp() + self.b_mag  # pi_gate, pi_mag

    def pre(self, x):  # ReLU of the gate path (the quantity the L1 penalty acts on)
        return F.relu(self.paths(x)[0])

    def encode(self, x):  # the final gated code (what clamping / feature selection must see)
        pg, pm = self.paths(x)
        return F.relu(pm) * (pg > 0)


_CLASSES = dict(l1=ReLUSAE, batchtopk=ThresholdSAE, jumprelu=JumpReLUSAE, gated=GatedSAE)


def _finish(sae, X, X_val, mean, scale, meta, log):
    sae.eval()
    d = Dictionary("sae", _unit(sae.W_dec.detach().t().cpu().numpy()), mean, sae=sae, scale=scale, meta=meta)
    Wd, bp = sae.W_dec.detach().t().cpu().numpy(), sae.b_pre.detach().cpu().numpy()
    for nm, XX in (("train", X[:50000]), ("val", X_val)):
        if XX is None:
            continue
        z = d.encode(XX)
        xc = (XX - mean) / scale
        meta[f"{nm}_fvu"] = float(((xc - (z @ Wd + bp)) ** 2).sum() / ((xc - xc.mean(0)) ** 2).sum())
        meta[f"{nm}_alive_frac"] = float((z > 0).any(0).mean())
        meta[f"{nm}_l0"] = float((z > 0).sum(1).mean())
    log(f"[{meta['arch']}] {meta}")
    return d


def fit_sae_variant(X: np.ndarray, arch: str, n_latents: int = 2048, k: int = 32, epochs: int = 8, batch: int = 4096,
                    lr: float = 4e-4, seed: int = 0, device: str | None = None, X_val: np.ndarray | None = None,
                    l1_coef: float = 1.0, log=print, bandwidth: float = 0.1, theta_init: float = 0.1,
                    coef_warmup: float = 0.0) -> Dictionary:
    """l1_coef is the sparsity coefficient lambda of every penalised architecture (L1 for l1 / gated, L0 for
    jumprelu). bandwidth / theta_init: JumpReLU STE kernel width and initial threshold, in units of the
    normalised input (E||x - mean||^2 = d_in). coef_warmup: fraction of training over which lambda ramps
    linearly from 0 (jumprelu / gated only; 0 = constant)."""
    assert arch in _CLASSES
    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(seed)
    mean = X.mean(0).astype(np.float32)
    scale = float(np.sqrt(((X - mean) ** 2).sum(1).mean() / X.shape[1]))
    Xt = torch.from_numpy(((X - mean) / scale).astype(np.float32))
    sae = _CLASSES[arch](X.shape[1], n_latents, k)
    if arch == "jumprelu":
        with torch.no_grad():
            sae.log_theta.fill_(float(np.log(theta_init)))
    sae = sae.to(device)
    opt = torch.optim.Adam(sae.parameters(), lr=lr)
    n = len(Xt)
    steps_total = epochs * (n // batch + 1)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=lr, total_steps=steps_total, pct_start=0.05)
    step = 0
    lam = l1_coef  # fixed L1 coefficient (chosen by a full-length sweep in scripts/15_fit_sae_variants.py)
    for ep in range(epochs):
        perm = torch.randperm(n)
        tot, cnt, l0s = 0.0, 0, []
        for i in range(0, n, batch):
            x = Xt[perm[i:i + batch]].to(device)
            if arch in ("jumprelu", "gated"):
                lam_t = lam * min(1.0, (step + 1) / (coef_warmup * steps_total)) if coef_warmup > 0 else lam
                if arch == "jumprelu":
                    a, theta = sae.preact(x), sae.theta
                    z = _JumpSTE.apply(a, theta, bandwidth)
                    err = x - sae.decode(z)
                    l0_ste = _StepSTE.apply(a, theta, bandwidth).sum(-1).mean()
                    loss = err.pow(2).sum(-1).mean() + lam_t * l0_ste
                    l0 = l0_ste.item()
                else:
                    pg, pm = sae.paths(x)
                    gate = F.relu(pg)
                    z = F.relu(pm) * (pg > 0)
                    err = x - sae.decode(z)
                    aux = x - (gate @ sae.W_dec.detach().t() + sae.b_pre.detach())  # frozen decoder copy
                    loss = err.pow(2).sum(-1).mean() + lam_t * gate.sum(-1).mean() + aux.pow(2).sum(-1).mean()
                    l0 = (z > 0).float().sum(-1).mean().item()
            elif arch == "l1":
                a = sae.pre(x)
                z = a
                err = x - sae.decode(z)
                loss = err.pow(2).sum(-1).mean() + lam * z.sum(-1).mean()
                l0 = (z > 0).float().sum(-1).mean().item()
            else:
                a = sae.pre(x)
                kk = k * x.shape[0]
                v, idx = a.flatten().topk(kk)
                z = torch.zeros_like(a).flatten().scatter_(0, idx, v).view_as(a)
                err = x - sae.decode(z)
                loss = err.pow(2).sum(-1).mean()
                l0 = float(k)
                with torch.no_grad():
                    sae.theta.mul_(0.99).add_(0.01 * v.min()) if step > 0 else sae.theta.copy_(v.min())
            opt.zero_grad(set_to_none=True)
            loss.backward()
            with torch.no_grad():
                g = sae.W_dec.grad
                g -= (g * sae.W_dec).sum(0, keepdim=True) * sae.W_dec
            opt.step()
            sched.step()
            with torch.no_grad():
                sae.W_dec.data = F.normalize(sae.W_dec.data, dim=0)
            tot += err.pow(2).sum().item()
            cnt += x.numel()
            l0s.append(l0)
            step += 1
        log(f"[sae {arch} n={n_latents}] epoch {ep} train_mse/var={tot / cnt:.4f} L0={np.mean(l0s):.1f}"
            + (f" theta={sae.theta.item():.3f}" if arch == "batchtopk" else f" lam={lam:.2e}")
            + (f" theta_med={sae.theta.median().item():.3f}" if arch == "jumprelu" else ""))
    meta = dict(arch=arch, n_latents=n_latents, k=k, epochs=epochs, train_fvu=tot / cnt,
                l1_coef=lam if arch == "l1" else None, theta=float(sae.theta) if arch == "batchtopk" else None)
    if arch in ("jumprelu", "gated"):
        meta.update(sparsity_coef=lam, lr=lr, coef_warmup=coef_warmup)
    if arch == "jumprelu":
        meta.update(bandwidth=bandwidth, theta_init=theta_init, theta_median=float(sae.theta.detach().median()))
    return _finish(sae, X, X_val, mean, scale, meta, log)
