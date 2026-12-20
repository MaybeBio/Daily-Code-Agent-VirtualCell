"""Shared helpers for the exploration notebooks.

Only plumbing lives here -- chart styling, data loading and a couple of
measurement shortcuts.  The methods under study are always called explicitly
in the notebooks themselves, so nothing interesting is hidden in this file.
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
from matplotlib.colors import LinearSegmentedColormap

# --- palette: fixed categorical order, one sequential hue -----------------
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
          "#e87ba4", "#008300", "#6250d6", "#e34948"]
BLUE, ORANGE, AQUA, YELLOW = SERIES[:4]
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3de", "#fcfcfb"
NEUTRAL = "#9a9992"
SEQ = LinearSegmentedColormap.from_list("seq_blue", ["#eaf2fc", "#2a78d6", "#0d3568"])


def set_style() -> None:
    """Thin marks, recessive axes, no chart junk."""
    logging.getLogger().setLevel(logging.WARNING)
    mpl.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE, "figure.dpi": 110,
        "axes.edgecolor": GRID, "axes.linewidth": 0.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.axisbelow": True,
        "axes.titlesize": 11, "axes.titleweight": "bold",
        "axes.titlelocation": "left", "axes.titlepad": 10,
        "axes.labelsize": 9.5, "axes.labelcolor": MUTED,
        "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "xtick.major.size": 0, "ytick.major.size": 0,
        "text.color": INK, "font.size": 10,
        "legend.frameon": False, "legend.fontsize": 9,
        "lines.linewidth": 2, "lines.markersize": 6,
        "axes.prop_cycle": mpl.cycler(color=SERIES),
    })


def load_data(path=None, obs_map=None, raw_layer=None, **synthetic_kwargs):
    """Return an AnnData of raw counts.

    ``path=None``  -> the synthetic simulator (``src/data/synthetic``).
    ``path="x.h5ad"`` -> a real dataset through the repo's own H5ADSource,
    so the same raw-count and metadata guards apply as in a training run.
    """
    if path is None:
        from src.data.synthetic import make_synthetic
        return make_synthetic(**synthetic_kwargs)
    from src.data.sources.h5ad_source import H5ADSource
    return H5ADSource(path=path, obs_map=obs_map, raw_layer=raw_layer).load()


def describe(X, label="") -> dict:
    """The handful of numbers that characterize a count matrix."""
    X = sp.csr_matrix(X)
    lib = np.asarray(X.sum(1)).ravel()
    return {
        "stage": label,
        "cells": X.shape[0],
        "genes": X.shape[1],
        "sparsity_%": round(100 * (1 - X.nnz / max(X.shape[0] * X.shape[1], 1)), 1),
        "median_depth": round(float(np.median(lib)), 1),
        "median_genes_per_cell": int(np.median(np.diff(X.indptr))),
    }


def pca(X_fit, *X_apply, k=30, seed=0):
    """Fit truncated SVD on the first matrix, apply to all."""
    from sklearn.decomposition import TruncatedSVD
    k = int(min(k, min(X_fit.shape) - 1))
    m = TruncatedSVD(n_components=k, random_state=seed).fit(X_fit)
    out = [m.transform(X_fit)] + [m.transform(x) for x in X_apply]
    return out if len(out) > 1 else out[0]


def codes(values) -> np.ndarray:
    return np.unique(np.asarray(values).astype(str), return_inverse=True)[1]


def probe_f1(Ztr, ytr, Zte, yte, seed=0) -> float:
    """Macro-F1 of a logistic-regression probe (the repo's own protocol)."""
    from src.eval.probes import linear_probe
    return linear_probe(Ztr, ytr, Zte, yte, seed=seed, n_boot=0)["macro_f1"]


def r2_by_group(Z, groups) -> np.ndarray:
    """Per-column fraction of variance explained by a categorical covariate."""
    Z = np.asarray(Z, dtype=float)
    g = codes(groups)
    tot = ((Z - Z.mean(0)) ** 2).sum(0)
    between = np.zeros(Z.shape[1])
    for c in np.unique(g):
        sel = g == c
        between += sel.sum() * (Z[sel].mean(0) - Z.mean(0)) ** 2
    return np.divide(between, tot, out=np.zeros_like(tot), where=tot > 0)


def label_bars(ax, bars, fmt="{:.2f}", dy=0.01):
    """Value labels in ink (never the series color)."""
    top = ax.get_ylim()[1]
    for b in bars:
        h = b.get_height()
        if np.isfinite(h):
            ax.text(b.get_x() + b.get_width() / 2, h + dy * top, fmt.format(h),
                    ha="center", va="bottom", fontsize=8.5, color=INK)


# --- training plumbing for notebooks 05-08 --------------------------------
# These only assemble the config dicts the CLI would build and hand them to
# the repo's own runner (src/runners/pretrain.py).  No training logic lives
# here.

def make_datamodule(tokenizer="binned", n_bins=21, max_genes=64, n_cells=2000, n_genes=1000,
                    n_hvg=300, n_donors=10, seed=0, batch_size=128, mask_ratio=0.15,
                    return_counts=False, splitter=None, **synthetic_kwargs):
    """A small, fast data module on synthetic data (donor-held-out by default)."""
    from src.core.registry import autodiscover
    from src.data.datamodule import SingleCellDataModule
    autodiscover()
    tok = {"name": tokenizer, "max_genes": max_genes}
    if tokenizer == "binned":
        tok["n_bins"] = n_bins
    return SingleCellDataModule(
        source_cfg={"name": "synthetic", "n_cells": n_cells, "n_genes": n_genes,
                    "n_donors": n_donors, "seed": seed, **synthetic_kwargs},
        splitter_cfg=splitter or {"name": "donor_held_out", "val": 0.15, "test": 0.25, "seed": seed},
        tokenizer_cfg=tok, n_hvg=n_hvg, batch_size=batch_size, mask_ratio=mask_ratio,
        return_counts=return_counts, seed=seed,
    ).setup()


def model_cfg(d_model=64, n_layers=2, n_heads=4, backbone="set_transformer", stem="expression",
              objective="classification", heads=None):
    """Model config in the same shape as configs/model/*.yaml."""
    stem_cfg = {"name": stem, "n_genes": "AUTO"}
    if stem == "expression":
        stem_cfg["n_value_bins"] = "AUTO"
    bb = {"name": backbone, "n_layers": n_layers}
    if backbone == "set_transformer":
        bb["n_heads"] = n_heads
    if heads is None:
        mv = {"name": "masked_value", "mode": objective}
        mv["n_value_bins"] = "AUTO" if objective == "classification" else 1
        heads = {"masked_value": mv}
    return {"d_model": d_model, "stem": stem_cfg, "backbone": bb, "heads": heads}


def train(dm, mcfg, epochs=15, lr=1e-3, seed=0, callbacks=None, warmup_steps=20):
    """Train with the repo's runner; returns (model, history DataFrame)."""
    import pandas as pd
    from src.runners.pretrain import pretrain
    from src.utils.seed import seed_everything
    seed_everything(seed)
    cfg = {"model": mcfg, "execution": {"device": "cpu"},
           "train": {"epochs": epochs, "lr": lr, "warmup_steps": warmup_steps,
                     "early_stop_patience": 0, "restore_best": False}}
    model, _, hist = pretrain(cfg, dm=dm, callbacks=callbacks, save=False)
    return model, pd.DataFrame(hist)


def embeddings(model, dm, split):
    """Frozen embeddings of uncorrupted cells, with labels and metadata."""
    import torch
    from src.runners.pretrain import embed_split
    return embed_split(model, dm, split, torch.device("cpu"))


def embedding_scores(model, dm, fit_split="train", score_split="val", seed=0) -> dict:
    """Probe F1 plus depth and batch leakage of a model's embedding."""
    from src.eval.metrics import library_size_leakage, pcr_batch
    tr, te = embeddings(model, dm, fit_split), embeddings(model, dm, score_split)
    return {"probe_f1": probe_f1(tr["Z"], tr["y"], te["Z"], te["y"], seed=seed),
            "depth_r2": library_size_leakage(te["Z"], te["library_size"]),
            "batch_pcr": pcr_batch(te["Z"], te["obs"]["batch_id"])}


def probe_callback(fit_split="train", score_split="val", every=1):
    """Per-epoch hook for the runner: scores the embedding on the VALIDATION
    split, so monitoring never touches test cells."""
    def cb(epoch, model, dm, device, record):
        if epoch % every:
            return None
        return embedding_scores(model, dm, fit_split, score_split)
    return cb


def pca_scores(dm, fit_split="train", score_split="val", k=30, seed=0) -> dict:
    """The same three numbers for the PCA baseline on the same split."""
    from src.eval.metrics import library_size_leakage, pcr_batch
    Xtr, otr = dm.dense_split(fit_split)
    Xte, ote = dm.dense_split(score_split)
    Ztr, Zte = pca(Xtr, Xte, k=k, seed=seed)
    cmap = dm.label_maps["cell_type"]
    ytr = np.array([cmap.get(v, -100) for v in otr["cell_type"].astype(str)])
    yte = np.array([cmap.get(v, -100) for v in ote["cell_type"].astype(str)])
    return {"probe_f1": probe_f1(Ztr, ytr, Zte, yte, seed=seed),
            "depth_r2": library_size_leakage(Zte, ote["library_size"]),
            "batch_pcr": pcr_batch(Zte, ote["batch_id"])}


def masked_value_references(dm, split="train", passes=3) -> dict:
    """No-learning reference levels for the masked-value objective.

    Collected from the training split's masked positions over a few masking
    draws.  `per_gene_*` describe a predictor that knows only which gene is
    masked -- the level a model must beat to show it learned about cells.
    """
    genes, bins = [], []
    ds = dm.datasets[split]
    for epoch in range(passes):
        ds.set_epoch(epoch)
        for b in dm.loader(split, shuffle=False):
            m = b.mask_positions
            genes.append(b.gene_ids[m].numpy()); bins.append(b.targets["value_bins"][m].numpy())
    ds.set_epoch(0)
    g, y = np.concatenate(genes), np.concatenate(bins)
    p = np.bincount(y, minlength=dm.n_value_bins) / y.size
    ent = lambda q: float(-(q[q > 0] * np.log(q[q > 0])).sum())
    h_gene, acc_gene = 0.0, 0.0
    for gene in np.unique(g):
        yy = y[g == gene]; q = np.bincount(yy) / yy.size
        h_gene += yy.size / y.size * ent(q); acc_gene += yy.size / y.size * q.max()
    return {"log_n_bins": float(np.log(dm.n_value_bins)), "marginal_entropy": ent(p),
            "per_gene_entropy": h_gene, "majority_accuracy": float(p.max()),
            "per_gene_majority_accuracy": acc_gene}
