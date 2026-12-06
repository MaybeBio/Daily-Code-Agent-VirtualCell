"""High-level AnnData API for CC-VAE."""
from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
import torch

from .model import CCVAE, CCVAEConfig, raw_expression_neighbors, train_model

__version__ = "2.0.0"


def _prepare(adata, batch_key, cancer_key, counts_layer):
    if batch_key not in adata.obs or cancer_key not in adata.obs:
        raise ValueError(f"Required obs columns are {batch_key!r} and {cancer_key!r}")
    if counts_layer not in adata.layers:
        raise ValueError(f"Raw integer counts must be present in adata.layers[{counts_layer!r}]")
    if not adata.obs_names.is_unique:
        raise ValueError("Cell names must be unique")
    if not adata.var_names.is_unique:
        raise ValueError("Gene names must be unique")
    x = adata.layers[counts_layer]
    x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
    x = np.asarray(x, dtype=np.float32)
    if not np.isfinite(x).all() or (x < 0).any() or not np.allclose(x, np.round(x)):
        raise ValueError("CC-VAE requires finite, non-negative, unrounded integer counts")
    batch_levels = sorted(adata.obs[batch_key].astype(str).unique().tolist())
    cancer_levels = sorted(adata.obs[cancer_key].astype(str).unique().tolist())
    batch_map = {value: index for index, value in enumerate(batch_levels)}
    cancer_map = {value: index for index, value in enumerate(cancer_levels)}
    batch = adata.obs[batch_key].astype(str).map(batch_map).to_numpy(dtype=np.int64)
    cancer = adata.obs[cancer_key].astype(str).map(cancer_map).to_numpy(dtype=np.int64)
    return x, batch, cancer, batch_levels, cancer_levels


def _indices(train_indices, val_indices, n_cells):
    if train_indices is None and val_indices is None:
        return None, None
    if train_indices is None or val_indices is None:
        raise ValueError("train_indices and val_indices must be supplied together")
    train = np.asarray(train_indices, dtype=np.int64)
    val = np.asarray(val_indices, dtype=np.int64)
    if len(train) == 0 or len(val) == 0:
        raise ValueError("Both training and validation indices must be non-empty")
    if np.intersect1d(train, val).size:
        raise ValueError("Training and validation indices overlap")
    if (train < 0).any() or (val < 0).any() or (train >= n_cells).any() or (val >= n_cells).any():
        raise ValueError("Indices are outside the AnnData object")
    return train, val


def fit(adata, *, batch_key="Batch", cancer_key="Cancer_Type", counts_layer="counts",
        config=None, epochs=100, batch_size=128, lr=1e-3, weight_decay=1e-5,
        patience=20, seed=0, train_indices=None, val_indices=None,
        structure_train_only=False, save_expression=False, device=None, log_every=5):
    """Train CC-VAE on an AnnData object and store latent representations.

    The default objective weights are the locked real-data settings (1, 1, 1, 5).
    Set save_expression=True to also store residual-free and full expression.
    """
    x, batch, cancer, batch_levels, cancer_levels = _prepare(adata, batch_key, cancer_key, counts_layer)
    train, val = _indices(train_indices, val_indices, adata.n_obs)
    if config is None:
        config = CCVAEConfig(n_input=adata.n_vars, n_batches=len(batch_levels),
                             n_cancers=len(cancer_levels), adv_weight=1.0,
                             cross_adv_weight=1.0, cancer_adv_weight=1.0,
                             retention_weight=5.0, struct_weight=0.1, orth_weight=0.01,
                             structure_train_only=structure_train_only)
    elif not isinstance(config, CCVAEConfig):
        raise TypeError("config must be a CCVAEConfig instance")
    config.structure_train_only = structure_train_only
    if config.n_input != adata.n_vars or config.n_batches != len(batch_levels) or config.n_cancers != len(cancer_levels):
        raise ValueError("Config dimensions do not match the AnnData object or label levels")
    np.random.seed(seed); torch.manual_seed(seed); torch.cuda.manual_seed_all(seed)
    if config.struct_weight:
        edges, edge_weights = raw_expression_neighbors(adata, batch_key=batch_key, seed=seed)
    else:
        edges = torch.empty((0, 2), dtype=torch.int64)
        edge_weights = torch.empty((0,), dtype=torch.float32)
    model = CCVAE(config)
    model, history, best = train_model(
        model, x, batch, cancer, edges, config, edge_weights=edge_weights,
        epochs=epochs, batch_size=batch_size, lr=lr, weight_decay=weight_decay,
        patience=patience, train_indices=train, val_indices=val,
        device=device or ("cuda" if torch.cuda.is_available() else "cpu"), log_every=log_every)
    model.batch_levels = batch_levels
    model.cancer_levels = cancer_levels
    model.gene_names = list(map(str, adata.var_names))
    model.seed = seed
    latent = model.get_latent(torch.from_numpy(x), torch.from_numpy(batch), torch.from_numpy(cancer))
    adata.obsm["X_ccvae_shared"] = latent["shared"]
    adata.obsm["X_ccvae_cancer"] = latent["cancer"]
    adata.obsm["X_ccvae_sample"] = latent["sample"]
    adata.obsm["X_ccvae"] = np.concatenate([latent["shared"], latent["cancer"]], axis=1)
    if save_expression:
        adata.layers["ccvae_corrected"] = model.get_expression(
            torch.from_numpy(x), torch.from_numpy(batch), corrected=True,
            cancer_idx=torch.from_numpy(cancer))
        adata.layers["ccvae_full"] = model.get_expression(
            torch.from_numpy(x), torch.from_numpy(batch), corrected=False,
            cancer_idx=torch.from_numpy(cancer))
    adata.uns["ccvae"] = {"version": __version__, "config": asdict(config),
                          "batch_levels": batch_levels, "cancer_levels": cancer_levels,
                          "seed": seed, "best": {k: v for k, v in best.items() if k != "state"},
                          "history": history}
    return model, history, best


def _prediction_inputs(model, adata, batch_key, cancer_key, counts_layer):
    if hasattr(model, "gene_names") and list(map(str, adata.var_names)) != list(model.gene_names):
        raise ValueError("Prediction requires the training genes in exactly the same order")
    if not hasattr(model, "batch_levels") or not hasattr(model, "cancer_levels"):
        raise ValueError("Model is missing training label levels")
    x, batch, cancer, _, _ = _prepare(adata, batch_key, cancer_key, counts_layer)
    return x, batch, cancer


def predict(model, adata, *, batch_key="Batch", cancer_key="Cancer_Type",
            counts_layer="counts", joint=False):
    """Return posterior-mean latents without retraining."""
    x, batch, cancer = _prediction_inputs(model, adata, batch_key, cancer_key, counts_layer)
    model.eval()
    latent = model.get_latent(torch.from_numpy(x), torch.from_numpy(batch), torch.from_numpy(cancer))
    if joint:
        return np.concatenate([latent["shared"], latent["cancer"]], axis=1)
    return latent


def get_corrected_expression(model, adata, *, batch_key="Batch", cancer_key="Cancer_Type",
                             counts_layer="counts", corrected=True):
    """Return residual-free (corrected=True) or full model-based expression."""
    x, batch, cancer = _prediction_inputs(model, adata, batch_key, cancer_key, counts_layer)
    return model.get_expression(torch.from_numpy(x), torch.from_numpy(batch),
                                corrected=corrected, cancer_idx=torch.from_numpy(cancer))


def save_model(model, path):
    """Save a model and all metadata required for exact prediction."""
    for attribute in ["batch_levels", "cancer_levels", "gene_names"]:
        if not hasattr(model, attribute):
            raise ValueError(f"Model is missing required metadata: {attribute}")
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"format": "cc-vae-2.0.0", "state_dict": model.state_dict(),
               "config": asdict(model.config), "batch_levels": model.batch_levels,
               "cancer_levels": model.cancer_levels, "gene_names": model.gene_names,
               "seed": getattr(model, "seed", None)}
    torch.save(payload, path)
    sidecar = path.with_suffix(path.suffix + ".json")
    sidecar.write_text(json.dumps({k: v for k, v in payload.items() if k != "state_dict"}, indent=2))


def load_model(path, map_location="cpu"):
    """Load a model saved by save_model."""
    payload = torch.load(Path(path), map_location=map_location, weights_only=True)
    if payload.get("format") != "cc-vae-2.0.0":
        raise ValueError("Unsupported CC-VAE checkpoint format")
    model = CCVAE(CCVAEConfig(**payload["config"]))
    model.load_state_dict(payload["state_dict"])
    model.batch_levels = payload["batch_levels"]
    model.cancer_levels = payload["cancer_levels"]
    model.gene_names = payload["gene_names"]
    model.seed = payload["seed"]
    return model
