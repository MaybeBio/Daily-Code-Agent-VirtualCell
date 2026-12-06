"""Assemble per-context predictions into one submission-shaped AnnData.

Shared by every model tier: each produces per-context predicted cells, then hands
them here to get something `vcc prep` / `cell-eval` can validate and score.
"""

from __future__ import annotations

from pathlib import Path

import anndata as ad

from .loading import CONTEXTS


def assemble_submission(predictions: dict[str, ad.AnnData]) -> ad.AnnData:
    """Concatenate per-context predicted AnnDatas (obs must carry target_gene/context)."""
    missing = set(CONTEXTS) - predictions.keys()
    if missing:
        raise ValueError(f"missing predictions for context(s): {sorted(missing)}")
    ordered = [predictions[ctx] for ctx in CONTEXTS]
    combined = ad.concat(ordered, join="outer", index_unique=None)
    if combined.obs_names.duplicated().any():
        raise ValueError("duplicate obs_names across contexts — predictors must namespace them")
    return combined


def save_submission(adata: ad.AnnData, path: Path) -> Path:
    # this data is unusually dense for scRNA-seq (~32% nonzero on this gene panel),
    # so an uncompressed h5ad runs into the tens of GB fast across many candidates
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path, compression="gzip")
    return path
