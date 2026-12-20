"""Feature dictionaries over foundation-model activations.

Every method is wrapped in a `Dictionary` exposing
    encode(X)      -> [n, K] feature activations
    directions     -> [K, D] unit-norm steering directions in *raw* activation space
so that the steering / evaluation code is method-agnostic.

Methods: PCA, ICA (FastICA), TopK sparse autoencoder, difference-of-means,
logistic probe, random directions (null control).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F


def _unit(v: np.ndarray) -> np.ndarray:
    return v / (np.linalg.norm(v, axis=-1, keepdims=True) + 1e-12)


@dataclass
class Dictionary:
    name: str
    directions: np.ndarray  # [K, D], unit norm, raw activation space
    mean: np.ndarray  # [D] centring used by encode
    enc_W: np.ndarray | None = None  # [K, D] linear encoder (PCA / ICA / single directions)
    sae: "TopKSAE | None" = None
    scale: float = 1.0  # SAE input scale
    meta: dict = field(default_factory=dict)

    @property
    def n_features(self) -> int:
        return self.directions.shape[0]

    def encode(self, X: np.ndarray, batch: int = 65536) -> np.ndarray:
        X = np.asarray(X, dtype=np.float32)
        if self.sae is not None:
            dev = next(self.sae.parameters()).device
            out = []
            with torch.no_grad():
                for i in range(0, len(X), batch):
                    x = torch.from_numpy(X[i : i + batch]).to(dev)
                    x = (x - torch.from_numpy(self.mean).to(dev)) / self.scale
                    out.append(self.sae.encode(x).cpu().numpy())
            return np.concatenate(out)
        return (X - self.mean) @ self.enc_W.T

    def state(self) -> dict:
        d = dict(name=self.name, directions=self.directions, mean=self.mean, enc_W=self.enc_W,
                 scale=self.scale, meta=self.meta)
        if self.sae is not None:
            d["sae_state"] = {k: v.cpu() for k, v in self.sae.state_dict().items()}
            d["sae_cfg"] = dict(d_in=self.sae.d_in, n_latents=self.sae.n_latents, k=self.sae.k)
            d["sae_kind"] = type(self.sae).__name__  # TopKSAE (default) | ReLUSAE | ThresholdSAE
        return d

    @staticmethod
    def from_state(d: dict, device: str = "cpu") -> "Dictionary":
        sae = None
        if "sae_state" in d:
            kind = d.get("sae_kind", "TopKSAE")
            if kind == "TopKSAE":
                sae = TopKSAE(**d["sae_cfg"])
            else:  # other architectures live in scsteer.sae_variants
                from scsteer import sae_variants
                sae = getattr(sae_variants, kind)(**d["sae_cfg"])
            sae.load_state_dict(d["sae_state"])
            sae.to(device).eval()
        return Dictionary(d["name"], d["directions"], d["mean"], d.get("enc_W"), sae, d.get("scale", 1.0),
                          d.get("meta", {}))


# ----------------------------------------------------------------------------- linear methods
def fit_pca(X: np.ndarray, k: int = 64) -> Dictionary:
    from sklearn.decomposition import PCA

    p = PCA(n_components=k, svd_solver="auto", random_state=0).fit(X)
    W = p.components_.astype(np.float32)
    return Dictionary("pca", _unit(W), p.mean_.astype(np.float32), enc_W=W,
                      meta=dict(explained_variance_ratio=p.explained_variance_ratio_.tolist()))


def fit_ica(X: np.ndarray, k: int = 64, seed: int = 0, max_iter: int = 1000) -> Dictionary:
    """FastICA. Encoder = unmixing rows; steering direction = mixing column
    (the direction in activation space that a unit increase of the source produces)."""
    from sklearn.decomposition import FastICA

    ica = FastICA(n_components=k, whiten="unit-variance", random_state=seed, max_iter=max_iter, tol=1e-4)
    S = ica.fit_transform(X)
    W = ica.components_.astype(np.float32)  # [k, D] unmixing (incl. whitening)
    A = ica.mixing_.T.astype(np.float32)  # [k, D]
    # orient each component so that its source distribution is right-skewed (heavy tail positive)
    skew = ((S - S.mean(0)) ** 3).mean(0) / (S.std(0) ** 3 + 1e-12)
    sgn = np.where(skew >= 0, 1.0, -1.0).astype(np.float32)
    W, A = W * sgn[:, None], A * sgn[:, None]
    return Dictionary("ica", _unit(A), ica.mean_.astype(np.float32), enc_W=W, meta=dict(n_iter=int(ica.n_iter_)))


def fit_diffmeans(X: np.ndarray, y: np.ndarray) -> Dictionary:
    """y: 1 = target state (activated), 0 = source state (resting)."""
    d = X[y == 1].mean(0) - X[y == 0].mean(0)
    u = _unit(d[None]).astype(np.float32)
    return Dictionary("diffmeans", u, X.mean(0).astype(np.float32), enc_W=u, meta=dict(norm=float(np.linalg.norm(d))))


def fit_probe(X: np.ndarray, y: np.ndarray, C: float = 0.1) -> Dictionary:
    """Direction of an L2-regularised logistic probe (standardised inputs)."""
    from sklearn.linear_model import LogisticRegression

    mu, sd = X.mean(0), X.std(0) + 1e-6
    clf = LogisticRegression(C=C, max_iter=2000).fit((X - mu) / sd, y)
    w = (clf.coef_[0] / sd).astype(np.float32)
    u = _unit(w[None])
    return Dictionary("probe", u, mu.astype(np.float32), enc_W=u)


def random_dictionary(D: int, k: int, mean: np.ndarray, seed: int = 0, cov_sqrt: np.ndarray | None = None) -> Dictionary:
    """Random unit directions. If cov_sqrt is given, directions are drawn from the
    activation covariance (a stronger null: random *on-manifold* directions)."""
    rng = np.random.default_rng(seed)
    W = rng.standard_normal((k, D)).astype(np.float32)
    if cov_sqrt is not None:
        W = W @ cov_sqrt.T
    W = _unit(W)
    return Dictionary("random" if cov_sqrt is None else "random_cov", W, mean.astype(np.float32), enc_W=W)


# ----------------------------------------------------------------------------- sparse autoencoder
class TopKSAE(nn.Module):
    """TopK SAE (Gao et al. 2024): z = TopK(ReLU(W_enc (x - b_pre) + b_enc)), x_hat = W_dec z + b_pre.
    Decoder columns are kept unit-norm; an AuxK loss revives dead latents."""

    def __init__(self, d_in: int, n_latents: int, k: int):
        super().__init__()
        self.d_in, self.n_latents, self.k = d_in, n_latents, k
        self.b_pre = nn.Parameter(torch.zeros(d_in))
        self.W_enc = nn.Parameter(torch.empty(n_latents, d_in))
        self.b_enc = nn.Parameter(torch.zeros(n_latents))
        self.W_dec = nn.Parameter(torch.empty(d_in, n_latents))
        nn.init.kaiming_uniform_(self.W_dec, a=5 ** 0.5)
        with torch.no_grad():
            self.W_dec.data = F.normalize(self.W_dec.data, dim=0)
            self.W_enc.data = self.W_dec.data.t().clone()

    def pre(self, x):
        return F.relu((x - self.b_pre) @ self.W_enc.t() + self.b_enc)

    def encode(self, x):
        a = self.pre(x)
        v, i = a.topk(self.k, dim=-1)
        return torch.zeros_like(a).scatter_(-1, i, v)

    def decode(self, z):
        return z @ self.W_dec.t() + self.b_pre

    def forward(self, x):
        z = self.encode(x)
        return self.decode(z), z


def fit_sae(X: np.ndarray, n_latents: int = 4096, k: int = 32, epochs: int = 30, batch: int = 4096,
            lr: float = 4e-4, aux_k: int = 256, aux_coef: float = 1 / 32, dead_steps: int = 500,
            seed: int = 0, device: str | None = None, X_val: np.ndarray | None = None, log=print) -> Dictionary:
    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    torch.manual_seed(seed)
    mean = X.mean(0).astype(np.float32)
    # scale so that E||x - mean||^2 = d_in (standard SAE input normalisation)
    scale = float(np.sqrt(((X - mean) ** 2).sum(1).mean() / X.shape[1]))
    Xt = torch.from_numpy(((X - mean) / scale).astype(np.float32))
    sae = TopKSAE(X.shape[1], n_latents, k).to(device)
    opt = torch.optim.Adam(sae.parameters(), lr=lr, betas=(0.9, 0.999))
    n = len(Xt)
    steps_total = epochs * (n // batch + 1)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, max_lr=lr, total_steps=steps_total, pct_start=0.05)
    since_fired = torch.zeros(n_latents, device=device)
    step = 0
    for ep in range(epochs):
        perm = torch.randperm(n)
        tot, cnt = 0.0, 0
        for i in range(0, n, batch):
            x = Xt[perm[i : i + batch]].to(device)
            a = sae.pre(x)
            v, idx = a.topk(k, dim=-1)
            z = torch.zeros_like(a).scatter_(-1, idx, v)
            xh = sae.decode(z)
            err = x - xh
            loss = err.pow(2).sum(-1).mean()
            fired = (z > 0).any(0)
            since_fired = torch.where(fired, torch.zeros_like(since_fired), since_fired + 1)
            dead = since_fired > dead_steps
            if dead.sum() >= 1 and aux_coef > 0:
                ka = int(min(aux_k, dead.sum().item()))
                a_dead = a.masked_fill(~dead, 0.0)
                va, ia = a_dead.topk(ka, dim=-1)
                za = torch.zeros_like(a).scatter_(-1, ia, va)
                aux = (err.detach() - za @ sae.W_dec.t()).pow(2).sum(-1).mean()
                if torch.isfinite(aux):
                    loss = loss + aux_coef * aux
            opt.zero_grad(set_to_none=True)
            loss.backward()
            # remove gradient component parallel to decoder columns, then renormalise
            with torch.no_grad():
                g = sae.W_dec.grad
                g -= (g * sae.W_dec).sum(0, keepdim=True) * sae.W_dec
            opt.step()
            sched.step()
            with torch.no_grad():
                sae.W_dec.data = F.normalize(sae.W_dec.data, dim=0)
            tot += err.pow(2).sum().item()
            cnt += x.numel()
            step += 1
        if ep % 5 == 0 or ep == epochs - 1:
            log(f"[sae n={n_latents} k={k}] epoch {ep} train_mse/var={tot / cnt:.4f} dead={int(dead.sum())}")
    sae.eval()
    meta = dict(n_latents=n_latents, k=k, epochs=epochs, train_fvu=tot / cnt, dead=int((since_fired > dead_steps).sum()))
    d = Dictionary(f"sae", _unit(sae.W_dec.detach().t().cpu().numpy()), mean, sae=sae, scale=scale, meta=meta)
    for nm, XX in (("train", X[: 50000]), ("val", X_val)):
        if XX is None:
            continue
        z = d.encode(XX)
        xh = z @ sae.W_dec.detach().t().cpu().numpy() + sae.b_pre.detach().cpu().numpy()
        xc = (XX - mean) / scale
        meta[f"{nm}_fvu"] = float(((xc - xh) ** 2).sum() / ((xc - xc.mean(0)) ** 2).sum())
        meta[f"{nm}_alive_frac"] = float((z > 0).any(0).mean())
        meta[f"{nm}_l0"] = float((z > 0).sum(1).mean())
    log(f"[sae] {meta}")
    return d


def linear_fvu(d: Dictionary, X: np.ndarray) -> float:
    """Fraction of variance unexplained when reconstructing X from the span of the dictionary's directions."""
    Xc = X - X.mean(0)
    Q, _ = np.linalg.qr(d.directions.T)
    R = Xc - (Xc @ Q) @ Q.T
    return float((R ** 2).sum() / (Xc ** 2).sum())
