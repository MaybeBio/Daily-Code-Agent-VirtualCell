"""CC-VAE: Cross-Cancer Variational Autoencoder with residual decoding and ablatable objectives.

This is a custom PyTorch model, not a wrapper around scvi-tools. It uses a
shared/cancer/sample factorized posterior, sample-conditional hierarchical prior,
residual ZINB decoding, within-cancer adversarial invariance, expression-neighbor
preservation, and cross-branch orthogonality.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass

import numpy as np
import torch
from torch import nn
from torch.autograd import Function
from torch.utils.data import DataLoader, TensorDataset
from scvi.distributions import ZeroInflatedNegativeBinomial


class GradientReversal(Function):
    @staticmethod
    def forward(ctx, x, weight=1.0):
        ctx.weight = weight
        return x.view_as(x)

    @staticmethod
    def backward(ctx, grad_output):
        return -ctx.weight * grad_output, None


def mlp(sizes, dropout=0.1, batch_norm=True):
    layers = []
    for i in range(len(sizes) - 1):
        layers.append(nn.Linear(sizes[i], sizes[i + 1]))
        if i < len(sizes) - 2:
            if batch_norm:
                layers.append(nn.BatchNorm1d(sizes[i + 1]))
            layers += [nn.ReLU(), nn.Dropout(dropout)]
    return nn.Sequential(*layers)


def zinb_kl(mu, logvar, prior_mu=None, prior_logvar=None):
    if prior_mu is None:
        prior_mu = torch.zeros_like(mu)
    if prior_logvar is None:
        prior_logvar = torch.zeros_like(mu)
    var, prior_var = logvar.exp(), prior_logvar.exp()
    return 0.5 * (prior_logvar - logvar + (var + (mu - prior_mu).square()) / prior_var - 1).sum(-1)


def cross_covariance(z1, z2):
    z1 = z1 - z1.mean(0, keepdim=True)
    z2 = z2 - z2.mean(0, keepdim=True)
    cov = (z1.T @ z2) / max(z1.shape[0] - 1, 1)
    scale = z1.std(0).unsqueeze(1) * z2.std(0).unsqueeze(0) + 1e-6
    return (cov / scale).square().mean()


@dataclass
class CCVAEConfig:
    n_input: int
    n_batches: int
    n_cancers: int
    shared_dim: int = 14
    cancer_dim: int = 3
    sample_dim: int = 3
    n_hidden: int = 128
    n_layers: int = 2
    dropout_rate: float = 0.1
    use_batch_norm: bool = True
    sample_embedding_dim: int = 8
    cancer_embedding_dim: int = 8
    adv_weight: float = 5.0
    cross_adv_weight: float = 5.0
    cancer_adv_weight: float = 5.0
    retention_weight: float = 20.0
    struct_weight: float = 0.1
    orth_weight: float = 0.01
    hierarchical_prior: bool = True
    residual_scale: float = 0.2
    residual_l2_weight: float = 0.0001
    residual_warmup_epochs: int = 20
    kl_warmup_epochs: int = 400
    structure_train_only: bool = False
    adv_warmup_epochs: int = 5
    struct_warmup_epochs: int = 10


class CCVAE(nn.Module):
    def __init__(self, config: CCVAEConfig):
        super().__init__()
        self.config = config
        c = config
        encoder_layers = [c.n_hidden] * c.n_layers
        self.encoder_shared = mlp([c.n_input] + encoder_layers, c.dropout_rate, c.use_batch_norm)
        self.encoder_cancer = mlp([c.n_input] + encoder_layers, c.dropout_rate, c.use_batch_norm)
        self.encoder_sample = mlp([c.n_input] + encoder_layers, c.dropout_rate, c.use_batch_norm)
        self.z_shared = nn.Linear(c.n_hidden, c.shared_dim * 2)
        self.z_cancer = nn.Linear(c.n_hidden, c.cancer_dim * 2)
        self.z_sample = nn.Linear(c.n_hidden, c.sample_dim * 2)
        self.sample_embedding = nn.Embedding(c.n_batches, c.sample_embedding_dim)
        self.cancer_embedding = nn.Embedding(c.n_cancers, c.cancer_embedding_dim)
        if c.sample_embedding_dim != c.cancer_embedding_dim:
            raise ValueError("Sample and cancer embeddings must have equal dimensions for the hierarchical prior")
        self.sample_prior_logvar = nn.Embedding(c.n_batches, 1)
        nn.init.constant_(self.sample_prior_logvar.weight, -2.0)
        self.sample_prior = nn.Linear(c.sample_embedding_dim, c.sample_dim)
        self.decoder_shared = mlp([c.shared_dim + c.cancer_dim, c.n_hidden, c.n_input], c.dropout_rate, c.use_batch_norm)
        # The batch label enters the sample prior, but cannot bypass the sample latent in mean decoding.
        self.decoder_sample = nn.Linear(c.sample_dim, c.n_input, bias=False)
        self.decoder_zi = mlp([c.shared_dim + c.cancer_dim + c.sample_dim + c.n_batches,
                               c.n_hidden, c.n_input], c.dropout_rate, c.use_batch_norm)
        self.dispersion = nn.Parameter(torch.full((c.n_input,), -2.0))
        self.shared_classifier = mlp([c.shared_dim, c.n_hidden, c.n_batches], c.dropout_rate, c.use_batch_norm)
        self.shared_cancer_classifier = mlp([c.shared_dim, c.n_hidden, c.n_cancers], c.dropout_rate, c.use_batch_norm)
        self.sample_classifier = mlp([c.sample_dim, c.n_hidden, c.n_batches], c.dropout_rate, c.use_batch_norm)
        self.cancer_classifier = mlp([c.cancer_dim, c.n_hidden, c.n_cancers], c.dropout_rate, c.use_batch_norm)
        self.cancer_sample_classifier = mlp([c.cancer_dim, c.n_hidden, c.n_batches], c.dropout_rate, c.use_batch_norm)
        self.sample_cancer_classifier = mlp([c.sample_dim, c.n_hidden, c.n_cancers], c.dropout_rate, c.use_batch_norm)

    def encode(self, x, batch, cancer=None):
        log_x = torch.log1p(x)
        zs_mu, zs_logvar = self.z_shared(self.encoder_shared(log_x)).chunk(2, dim=-1)
        zc_mu, zc_logvar = self.z_cancer(self.encoder_cancer(log_x)).chunk(2, dim=-1)
        zb_mu, zb_logvar = self.z_sample(self.encoder_sample(log_x)).chunk(2, dim=-1)
        if cancer is None:
            cancer = batch.new_zeros(batch.shape)
        if self.config.hierarchical_prior:
            prior_mu = self.sample_prior(self.sample_embedding(batch) * self.cancer_embedding(cancer))
            prior_logvar = self.sample_prior_logvar(batch).expand_as(zb_mu)
        else:
            prior_mu = torch.zeros_like(zb_mu)
            prior_logvar = torch.zeros_like(zb_mu)
        return (zs_mu, zs_logvar), (zc_mu, zc_logvar), (zb_mu, zb_logvar), prior_mu, prior_logvar

    @staticmethod
    def reparameterize(mu, logvar):
        return mu + torch.randn_like(logvar) * (0.5 * logvar).exp()

    def decode(self, zs, zc, zb, batch, library, include_sample=True):
        shared = torch.log_softmax(self.decoder_shared(torch.cat([zs, zc], dim=-1)), dim=-1)
        residual = (self.config.residual_scale * torch.tanh(self.decoder_sample(zb))
                    if include_sample else torch.zeros_like(shared))
        log_mu = torch.log(library) + shared + residual
        log_mu = torch.clamp(log_mu, -30, 30)
        mu = log_mu.exp()
        theta = self.dispersion.exp().expand_as(mu) + 1e-4
        zi_zb = zb if include_sample else torch.zeros_like(zb)
        zi_batch = batch if include_sample else torch.zeros_like(batch)
        zi_logits = self.decoder_zi(torch.cat([zs, zc, zi_zb, zi_batch], dim=-1))
        return mu, theta, zi_logits, residual

    def forward(self, x, batch_idx, cancer_idx, edge_index=None, edge_weight=None,
                adv_weight=None, struct_weight=None, orth_weight=None, sample_active=True,
                elbo_weight=1.0, residual_l2_weight=None, cancer_adv_weight=None,
                retention_weight=None, cross_adv_weight=None, kl_weight=1.0):
        cfg = self.config
        adv_weight = cfg.adv_weight if adv_weight is None else adv_weight
        cross_adv_weight = cfg.cross_adv_weight if cross_adv_weight is None else cross_adv_weight
        cancer_adv_weight = cfg.cancer_adv_weight if cancer_adv_weight is None else cancer_adv_weight
        retention_weight = cfg.retention_weight if retention_weight is None else retention_weight
        struct_weight = cfg.struct_weight if struct_weight is None else struct_weight
        orth_weight = cfg.orth_weight if orth_weight is None else orth_weight
        residual_l2_weight = cfg.residual_l2_weight if residual_l2_weight is None else residual_l2_weight
        batch = nn.functional.one_hot(batch_idx, cfg.n_batches).float()
        library = x.sum(1, keepdim=True)
        (zs_mu, zs_logvar), (zc_mu, zc_logvar), (zb_mu, zb_logvar), prior_mu, prior_logvar = self.encode(x, batch_idx, cancer_idx)
        zs = self.reparameterize(zs_mu, zs_logvar)
        zc = self.reparameterize(zc_mu, zc_logvar)
        zb = self.reparameterize(zb_mu, zb_logvar)
        mu, theta, zi_logits, residual = self.decode(zs, zc, zb, batch, library,
                                                       include_sample=sample_active)
        likelihood = ZeroInflatedNegativeBinomial(mu=mu, theta=theta, zi_logits=zi_logits).log_prob(x).sum(-1)
        kl_shared = zinb_kl(zs_mu, zs_logvar)
        kl_cancer = zinb_kl(zc_mu, zc_logvar)
        kl_sample = zinb_kl(zb_mu, zb_logvar, prior_mu, prior_logvar)
        elbo = (-likelihood + kl_weight * (kl_shared + kl_cancer + kl_sample)).mean()

        sample_adv_loss = x.new_zeros(())
        cross_adv_loss = x.new_zeros(())
        cancer_adv_loss = x.new_zeros(())
        retention_loss = x.new_zeros(())
        if any(w != 0 for w in [adv_weight, cross_adv_weight, cancer_adv_weight, retention_weight]):
            rev = GradientReversal.apply(zs_mu, 1.0)
            if cancer_adv_weight != 0:
                cancer_adv_loss = nn.functional.cross_entropy(self.shared_cancer_classifier(rev), cancer_idx)
            if adv_weight != 0:
                for cancer in torch.unique(cancer_idx):
                    mask = cancer_idx == cancer
                    if mask.sum() > 1 and torch.unique(batch_idx[mask]).numel() > 1:
                        sample_adv_loss = sample_adv_loss + nn.functional.cross_entropy(
                            self.shared_classifier(rev[mask]), batch_idx[mask])
            if cross_adv_weight != 0:
                zc_centered = zc_mu.clone()
                for cancer in torch.unique(cancer_idx):
                    mask = cancer_idx == cancer
                    zc_centered[mask] = zc_mu[mask] - zc_mu[mask].mean(0, keepdim=True)
                rev_cancer = GradientReversal.apply(zc_centered, 1.0)
                rev_sample = GradientReversal.apply(zb_mu, 1.0)
                for cancer in torch.unique(cancer_idx):
                    mask = cancer_idx == cancer
                    if mask.sum() > 1 and torch.unique(batch_idx[mask]).numel() > 1:
                        cross_adv_loss = cross_adv_loss + nn.functional.cross_entropy(
                            self.cancer_sample_classifier(rev_cancer[mask]), batch_idx[mask])
                cross_adv_loss = cross_adv_loss + nn.functional.cross_entropy(
                    self.sample_cancer_classifier(rev_sample), cancer_idx)
            if retention_weight != 0:
                retention_loss = 0.5 * nn.functional.cross_entropy(
                    self.sample_classifier(zb_mu), batch_idx)
                if cfg.hierarchical_prior:
                    retention_loss = 0.5 * retention_loss + 0.25 * nn.functional.cross_entropy(
                        self.sample_classifier(prior_mu), batch_idx)
                retention_loss = retention_loss + 0.5 * nn.functional.cross_entropy(
                    self.cancer_classifier(zc_mu), cancer_idx)
        adv_loss = sample_adv_loss + cross_adv_loss + cancer_adv_loss + retention_loss

        struct_loss = x.new_zeros(())
        if struct_weight != 0 and edge_index is not None and edge_index.numel() > 0:
            struct_loss = (zs_mu[edge_index[:, 0]] - zs_mu[edge_index[:, 1]]).square().sum(-1)
            if edge_weight is not None:
                struct_loss = (struct_loss * edge_weight).mean()
            else:
                struct_loss = struct_loss.mean()
        orth_loss = (cross_covariance(zs_mu, zc_mu) + cross_covariance(zs_mu, zb_mu)
                     + cross_covariance(zc_mu, zb_mu)) if orth_weight != 0 else x.new_zeros(())
        residual_l2 = residual.square().mean()
        total = (elbo_weight * elbo + adv_weight * sample_adv_loss + cross_adv_weight * cross_adv_loss
                 + cancer_adv_weight * cancer_adv_loss + retention_weight * retention_loss
                 + struct_weight * struct_loss + orth_weight * orth_loss + residual_l2_weight * residual_l2)
        terms = {"kl_weight": x.new_tensor(float(kl_weight)), "elbo": elbo.detach(), "adv": adv_loss.detach(), "adv_sample": sample_adv_loss.detach(),
                 "adv_cross": cross_adv_loss.detach(), "adv_cancer": cancer_adv_loss.detach(), "retention": retention_loss.detach(), "struct": struct_loss.detach(),
                 "orth": orth_loss.detach(), "likelihood": likelihood.mean().detach(),
                 "kl_shared": kl_shared.mean().detach(), "kl_cancer": kl_cancer.mean().detach(),
                 "kl_sample": kl_sample.mean().detach(), "residual_l2": residual_l2.detach(), "total": total.detach()}
        return total, terms

    def get_latent(self, x, batch_idx, cancer_idx=None):
        self.eval()
        device = next(self.parameters()).device
        x, batch_idx = x.to(device), batch_idx.to(device)
        cancer_idx = cancer_idx.to(device) if cancer_idx is not None else None
        with torch.no_grad():
            (zs_mu, zs_logvar), (zc_mu, zc_logvar), (zb_mu, zb_logvar), _, _ = self.encode(x, batch_idx, cancer_idx)
        return {"shared": zs_mu.cpu().numpy(), "cancer": zc_mu.cpu().numpy(), "sample": zb_mu.cpu().numpy(),
                "shared_logvar": zs_logvar.cpu().numpy(), "cancer_logvar": zc_logvar.cpu().numpy(),
                "sample_logvar": zb_logvar.cpu().numpy()}

    def get_expression(self, x, batch_idx, corrected=False, cancer_idx=None):
        self.eval()
        device = next(self.parameters()).device
        x, batch_idx = x.to(device), batch_idx.to(device)
        cancer_idx = cancer_idx.to(device) if cancer_idx is not None else None
        with torch.no_grad():
            (zs_mu, _), (zc_mu, _), (zb_mu, _), _, _ = self.encode(x, batch_idx, cancer_idx)
            batch = nn.functional.one_hot(batch_idx, self.config.n_batches).float()
            library = x.sum(1, keepdim=True)
            mu, _, _, _ = self.decode(zs_mu, zc_mu, zb_mu, batch, library, include_sample=not corrected)
        return mu.cpu().numpy()


def train_model(model, x, batch, cancer, edges, config, edge_weights=None, epochs=100, batch_size=128,
                lr=1e-3, weight_decay=1e-5, patience=20, train_size=0.9,
                train_indices=None, val_indices=None, device=None, log_every=5):
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = model.to(device)
    opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=weight_decay)
    if train_indices is None:
        train_indices = np.random.default_rng(0).choice(len(x), size=int(train_size * len(x)), replace=False)
    if val_indices is None:
        val_indices = np.setdiff1d(np.arange(len(x)), train_indices)
    if config.structure_train_only and edges.shape[0] > 0:
        train_mask = np.zeros(len(x), dtype=bool)
        train_mask[train_indices] = True
        edge_array = edges.detach().cpu().numpy()
        mask_np = train_mask[edge_array[:, 0]] & train_mask[edge_array[:, 1]]
        edge_mask = torch.from_numpy(mask_np).to(edges.device)
        edges = edges[edge_mask]
        if edge_weights is not None:
            edge_weights = edge_weights[edge_mask.to(edge_weights.device)]
    train_ds = TensorDataset(torch.from_numpy(x[train_indices].astype(np.float32)),
                             torch.from_numpy(batch[train_indices].astype(np.int64)),
                             torch.from_numpy(cancer[train_indices].astype(np.int64)))
    loader = DataLoader(train_ds, batch_size=batch_size, shuffle=True, num_workers=0)
    val_ds = TensorDataset(torch.from_numpy(x[val_indices].astype(np.float32)),
                           torch.from_numpy(batch[val_indices].astype(np.int64)),
                           torch.from_numpy(cancer[val_indices].astype(np.int64)))
    val_loader = DataLoader(val_ds, batch_size=512, shuffle=False, num_workers=0)
    history = []
    best = {"loss": math.inf, "epoch": -1, "state": None}
    rng = np.random.default_rng(0)
    selection_starts = [1]
    if config.residual_scale != 0 and config.residual_warmup_epochs < epochs:
        selection_starts.append(config.residual_warmup_epochs + 1)
    if any(w != 0 for w in [config.adv_weight, config.cross_adv_weight,
                            config.cancer_adv_weight, config.retention_weight]):
        selection_starts.append(config.adv_warmup_epochs + 1)
    if config.struct_weight != 0:
        selection_starts.append(config.struct_warmup_epochs + 1)
    selection_start = max(selection_starts)
    for epoch in range(1, epochs + 1):
        model.train()
        losses = []
        for xb, bb, cb in loader:
            xb, bb, cb = xb.to(device), bb.to(device), cb.to(device)
            opt.zero_grad()
            loss, terms = model(xb, bb, cb, None, None,
                                adv_weight=config.adv_weight if epoch > config.adv_warmup_epochs else 0.0,
                                cross_adv_weight=config.cross_adv_weight if epoch > config.adv_warmup_epochs else 0.0,
                                cancer_adv_weight=config.cancer_adv_weight if epoch > config.adv_warmup_epochs else 0.0,
                                retention_weight=config.retention_weight if epoch > config.adv_warmup_epochs else 0.0,
                                struct_weight=0.0, orth_weight=config.orth_weight,
                                sample_active=epoch > config.residual_warmup_epochs,
                                kl_weight=min(1.0, (epoch - 1) / max(config.kl_warmup_epochs, 1)))
            if not torch.isfinite(loss):
                raise FloatingPointError(f"Non-finite loss at epoch {epoch}: {terms}")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 20.0)
            opt.step()
            losses.append({k: float(v) for k, v in terms.items()})
        # One fixed-seed, explicitly weighted local-structure step per epoch.
        struct_step_value = 0.0
        if epoch > config.struct_warmup_epochs and config.struct_weight != 0 and edges.shape[0] > 0:
            selected = rng.choice(edges.shape[0], size=min(2048, edges.shape[0]), replace=False)
            chosen = edges[selected]
            unique, inverse = np.unique(chosen, return_inverse=True)
            xu = torch.from_numpy(x[unique].astype(np.float32)).to(device)
            bu = torch.from_numpy(batch[unique].astype(np.int64)).to(device)
            cu = torch.from_numpy(cancer[unique].astype(np.int64)).to(device)
            local_edges = torch.from_numpy(inverse.reshape(-1, 2)).to(device)
            weights = (edge_weights[selected].to(device) if edge_weights is not None
                       else torch.ones((local_edges.shape[0],), device=device))
            opt.zero_grad()
            struct_loss, _ = model(xu, bu, cu, local_edges, weights,
                                   adv_weight=0.0, struct_weight=config.struct_weight,
                                   orth_weight=0.0, elbo_weight=0.0, residual_l2_weight=0.0,
                                   cancer_adv_weight=0.0, retention_weight=0.0, cross_adv_weight=0.0,
                                   sample_active=epoch > config.residual_warmup_epochs,
                                kl_weight=min(1.0, (epoch - 1) / max(config.kl_warmup_epochs, 1)))
            struct_loss.backward()
            struct_step_value = float(struct_loss.detach())
            torch.nn.utils.clip_grad_norm_(model.parameters(), 20.0)
            opt.step()
        record = {k: float(np.mean([v[k] for v in losses])) for k in losses[0]}
        record["struct_step"] = struct_step_value
        record["epoch"] = epoch
        # Early stopping uses held-out total loss, not training loss.
        model.eval()
        val_losses = []
        val_elbos = []
        with torch.no_grad():
            for xb, bb, cb in val_loader:
                xb, bb, cb = xb.to(device), bb.to(device), cb.to(device)
                _, terms = model(xb, bb, cb, None, None,
                                 adv_weight=config.adv_weight if epoch > config.adv_warmup_epochs else 0.0,
                                 struct_weight=0.0, orth_weight=config.orth_weight,
                                sample_active=epoch > config.residual_warmup_epochs,
                                kl_weight=min(1.0, (epoch - 1) / max(config.kl_warmup_epochs, 1)))
                val_losses.append(float(terms["total"]))
                val_elbos.append(float(terms["elbo"]))
        current_total = float(np.mean(val_losses)) if val_losses else float(record["total"])
        current = float(np.mean(val_elbos)) if val_elbos else float(record["elbo"])
        record["val_total"] = current_total
        record["val_elbo"] = current
        record["selection_active"] = epoch >= selection_start
        history.append(record)
        if epoch >= selection_start and current < best["loss"]:
            best = {"loss": current, "epoch": epoch, "state": copy.deepcopy(model.state_dict())}
        if log_every and (epoch == 1 or epoch % log_every == 0):
            print(f"epoch={epoch} train={record['total']:.4f} val={current:.4f} best={best['loss']:.4f} " +
                  " ".join(f"{k}={record[k]:.4f}" for k in ["elbo", "adv", "struct_step", "orth"]), flush=True)
        if epoch >= selection_start and epoch - best["epoch"] >= patience:
            print(f"early_stop epoch={epoch} best_epoch={best['epoch']}", flush=True)
            break
    if best["state"] is not None:
        model.load_state_dict(best["state"])
    best["selection_metric"] = "validation_elbo"
    return model, history, best


def raw_expression_neighbors(adata, batch_key="Batch", n_neighbors=10, seed=0):
    """Build within-sample raw-expression kNN edges and cosine weights."""
    import scanpy as sc
    from sklearn.neighbors import NearestNeighbors
    from scipy.special import softmax
    X = adata.X
    if hasattr(X, "toarray"):
        X = X.toarray()
    if np.max(X) > 30:
        X = np.log1p(X / X.sum(axis=1, keepdims=True) * 1e4)
    edges, weights = [], []
    batches = adata.obs[batch_key].astype(str).values
    for batch in np.unique(batches):
        idx = np.where(batches == batch)[0]
        if len(idx) < 2:
            continue
        tmp = adata[idx].copy()
        tmp.X = X[idx]
        sc.pp.pca(tmp, n_comps=min(50, len(idx) - 1), random_state=seed)
        pca = tmp.obsm["X_pca"]
        nn = NearestNeighbors(n_neighbors=min(n_neighbors + 1, len(idx)), metric="cosine").fit(pca)
        dist, ind = nn.kneighbors(pca)
        for i in range(len(idx)):
            for j in range(1, ind.shape[1]):
                edges.append((idx[i], idx[ind[i, j]]))
                weights.append(max(0.0, 1.0 - float(dist[i, j])))
        # Keep directed edges; minibatch loss averages their local weights.
    edges = np.asarray(edges, dtype=np.int64)
    weights = np.asarray(weights, dtype=np.float32)
    return torch.from_numpy(edges), torch.from_numpy(weights)
