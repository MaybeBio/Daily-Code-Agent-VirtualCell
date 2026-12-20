"""Data loading, alignment checks and reproducible subsampling.

Conventions used by every function in this package
--------------------------------------------------
* The *pool* is the full set of observations (cells / spots / bins) of one
  section. Neighbours are always searched in the pool.
* The *query* set is the subset of pool observations we score ("index cells").
  It is given as integer positions into the pool.
* Every array (coordinates, labels, embeddings) is row-aligned to
  ``adata.obs_names``. Alignment is checked explicitly, never assumed.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass
class EvalData:
    obs_names: np.ndarray          # (n,) observation IDs, defines row order
    coords: np.ndarray             # (n, 2) physical coordinates
    labels: np.ndarray             # (n,) category per observation (str)
    categories: np.ndarray         # (C,) fixed global category order
    composition: np.ndarray | None = None  # (n, C) optional soft labels (e.g. deconvolution)
    section: np.ndarray | None = None      # (n,) section / sample ID if several sections

    @property
    def n(self) -> int:
        return len(self.obs_names)

    def label_matrix(self) -> np.ndarray:
        """(n, C) matrix used to build neighbourhood proportions.

        One-hot of ``labels`` unless a soft ``composition`` matrix is given
        (e.g. cell2location / RCTD / Tangram proportions for Visium spots).
        """
        if self.composition is not None:
            M = np.asarray(self.composition, dtype=float)
            if not np.allclose(M.sum(1), 1, atol=1e-6):
                raise ValueError("composition rows must sum to 1")
            return M
        idx = pd.Categorical(self.labels, categories=self.categories).codes
        if (idx < 0).any():
            raise ValueError("label not in categories")
        M = np.zeros((self.n, len(self.categories)))
        M[np.arange(self.n), idx] = 1.0
        return M


def from_anndata(adata, label_key: str, spatial_key: str = "spatial",
                 composition_key: str | None = None,
                 section_key: str | None = None,
                 drop_na: bool = True) -> EvalData:
    """Build an :class:`EvalData` from an AnnData object."""
    obs = adata.obs
    keep = np.ones(adata.n_obs, bool)
    if drop_na:
        keep &= obs[label_key].notna().to_numpy()
    labels = obs[label_key].astype(str).to_numpy()[keep]
    cats = (obs[label_key].cat.categories.astype(str).to_numpy()
            if hasattr(obs[label_key], "cat") else np.unique(labels))
    cats = np.array([c for c in cats if c in set(labels)])
    comp = None
    if composition_key is not None:
        comp_df = adata.obsm[composition_key]
        comp = np.asarray(comp_df)[keep]
        if isinstance(comp_df, pd.DataFrame):
            cats = comp_df.columns.astype(str).to_numpy()
    return EvalData(
        obs_names=adata.obs_names.to_numpy()[keep],
        coords=np.asarray(adata.obsm[spatial_key], dtype=float)[keep, :2],
        labels=labels,
        categories=cats,
        composition=comp,
        section=obs[section_key].astype(str).to_numpy()[keep] if section_key else None,
    )


def align_embedding(Z, z_obs_names, data: EvalData) -> np.ndarray:
    """Reorder embedding rows to ``data.obs_names``; fail loudly on mismatch.

    This is the guard against the most dangerous bug in the project: an
    embedding whose row i is not the same spot as coordinate row i.
    """
    Z = np.asarray(Z)
    z_obs_names = np.asarray(z_obs_names).astype(str)
    if len(set(z_obs_names)) != len(z_obs_names):
        raise ValueError("duplicate obs names in embedding")
    pos = pd.Series(np.arange(len(z_obs_names)), index=z_obs_names)
    missing = set(data.obs_names.astype(str)) - set(z_obs_names)
    if missing:
        raise ValueError(f"{len(missing)} observations missing from embedding, e.g. {list(missing)[:3]}")
    return Z[pos.loc[data.obs_names.astype(str)].to_numpy()]


def make_subset(data: EvalData, n: int | None, seed: int = 0,
                stratify: bool = True) -> np.ndarray:
    """Reproducible query subset (positions into the pool).

    Stratified by label so rare categories keep their share. ``n=None`` or
    ``n >= data.n`` returns every observation.
    """
    if n is None or n >= data.n:
        return np.arange(data.n)
    rng = np.random.default_rng(seed)
    if not stratify:
        return np.sort(rng.choice(data.n, n, replace=False))
    out = []
    labs = pd.Series(data.labels)
    for _, idx in labs.groupby(labs).groups.items():
        idx = np.asarray(idx)
        m = max(1, int(round(n * len(idx) / data.n)))
        out.append(rng.choice(idx, min(m, len(idx)), replace=False))
    return np.sort(np.concatenate(out))


def save_subset(path, data: EvalData, query: np.ndarray, **meta):
    """Save query IDs + metadata so every teammate scores the same cells."""
    Path(path).write_text(json.dumps({
        "obs_names": data.obs_names[query].astype(str).tolist(), **meta}, indent=1))


def load_subset(path, data: EvalData) -> np.ndarray:
    names = json.loads(Path(path).read_text())["obs_names"]
    pos = pd.Series(np.arange(data.n), index=data.obs_names.astype(str))
    return pos.loc[names].to_numpy()
