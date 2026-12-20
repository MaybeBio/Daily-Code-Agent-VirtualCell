"""Multimodal (RNA + surface protein) data path, built on the repo's own.

``MultimodalDataModule`` subclasses ``src.data.datamodule.SingleCellDataModule``.
Everything the parent does is kept: QC, split first, leakage audit, HVG on
train, vocabulary, RNA tokenizer fitted on train, label maps from train.
The subclass then adds the protein (ADT) modality:

* ADT counts come from ``adata.obsm['adt']``, protein names from
  ``adata.uns['adt_names']``.  Cells keep their row alignment through the
  parent's QC because ``obsm`` is subset with the cells.
* Every protein is a token in every cell (protein panels are small and fixed;
  a zero is a measurement, not an absence).
* ADT values are binned in one of two ways, fitted on TRAIN only:
  ``per_protein``  quantile bins of log1p(count) for each protein across
                   training cells (the cell's histogram is free);
  ``per_cell``     equal-frequency bins across the proteins of one cell, the
                   scGPT-style scheme that E01 found creates a histogram
                   shortcut.
* Protein token ids start after the RNA vocabulary, so the repo's stems and
  heads work unchanged; ``vocab_size`` covers both.
* ``mask_modality`` chooses which tokens are corrupted for masked-value
  training: ``rna``, ``adt``, ``both`` or ``none``.
* ``include_rna=False`` drops RNA tokens (protein-only model, an ablation).

The repo's ``pretrain()``, ``embed_split()`` and ``evaluate()`` accept this
module unchanged (duck typing on the parent's interface).
"""
from __future__ import annotations

import copy
import logging
from typing import Any, Dict, Optional

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

from src.core.base import BaseSource
from src.core.registry import SOURCES, register_source
from src.data.datamodule import CellDataset, SingleCellDataModule

log = logging.getLogger(__name__)

ADT_SEED_SALT = 7919


# ------------------------------------------------------------ sources -----
if "citeseq_synthetic" not in SOURCES:
    @register_source("citeseq_synthetic")
    class CiteSeqSyntheticSource(BaseSource):
        """RNA from the repo simulator + ADT from ``mmlib.citeseq_sim``."""

        def __init__(self, adt: Optional[Dict[str, Any]] = None, **rna_kwargs):
            self.adt_kwargs = dict(adt or {})
            self.rna_kwargs = dict(rna_kwargs)

        def load(self):
            from .citeseq_sim import ADTConfig, make_citeseq
            return make_citeseq(ADTConfig(**self.adt_kwargs), **self.rna_kwargs)

        @property
        def provenance(self) -> str:
            return f"citeseq_synthetic({self.rna_kwargs.get('seed', 0)}, n_cells={self.rna_kwargs.get('n_cells')})"


# ------------------------------------------------------------ binning -----
class ADTBinner:
    """Per-protein quantile bins (fitted on train) or per-cell bins."""

    def __init__(self, n_bins: int = 21, mode: str = "per_protein"):
        if mode not in ("per_protein", "per_cell"):
            raise ValueError("mode must be per_protein or per_cell")
        self.n_bins, self.mode = int(n_bins), mode
        self.edges = None

    def fit(self, Y_train: np.ndarray) -> "ADTBinner":
        if self.edges is not None:
            raise RuntimeError("ADTBinner.fit called twice (fit on train only)")
        L = np.log1p(Y_train)
        q = np.linspace(0, 1, self.n_bins + 1)[1:-1]
        self.edges = [np.unique(np.quantile(L[:, j], q)) for j in range(L.shape[1])]
        return self

    def __call__(self, y: np.ndarray) -> np.ndarray:
        if self.mode == "per_cell":
            r = rankdata(y, method="average") / y.size
            return np.clip(np.ceil(r * self.n_bins).astype(np.int64), 1, self.n_bins)
        L = np.log1p(y)
        b = np.array([np.searchsorted(e, v, side="right") for e, v in zip(self.edges, L)])
        return np.clip(b + 1, 1, self.n_bins).astype(np.int64)


# ------------------------------------------------------------ dataset -----
class MMCellDataset(CellDataset):
    def __init__(self, *args, adt: np.ndarray, binner: ADTBinner, adt_base: int,
                 rna_mask_ratio: float, adt_mask_ratio: float, include_rna: bool = True,
                 include_adt: bool = True, **kw):
        super().__init__(*args, **kw)
        self.adt = np.asarray(adt, dtype=np.float32)
        self.binner = binner
        self.adt_base = int(adt_base)
        self.mask_ratio = float(rna_mask_ratio)       # parent masks RNA with this
        self.adt_mask_ratio = float(adt_mask_ratio)
        self.include_rna = include_rna
        self.include_adt = include_adt
        self._adt_bins = np.stack([binner(self.adt[i]) for i in range(self.adt.shape[0])]) \
            if self.adt.shape[0] else np.zeros((0, self.adt.shape[1]), np.int64)

    def unmasked(self) -> "MMCellDataset":
        view = copy.copy(self)
        view.mask_ratio = 0.0
        view.adt_mask_ratio = 0.0
        return view

    def __getitem__(self, i: int) -> Dict[str, Any]:
        item = super().__getitem__(i)
        if not self.include_adt:
            return item
        P = self.adt.shape[1]
        ids = self.adt_base + np.arange(P, dtype=np.int64)
        bins = self._adt_bins[i].copy()
        m = np.zeros(P, dtype=bool)
        if self.adt_mask_ratio > 0:
            epoch = self.epoch if self.train else 0
            rng = np.random.default_rng((self.seed, epoch, i, ADT_SEED_SALT))
            k = max(1, int(round(self.adt_mask_ratio * P)))
            m[rng.choice(P, size=k, replace=False)] = True
        vin = bins.copy()
        vin[m] = 0
        if not self.include_rna:
            for key in ("gene_ids", "values", "value_bins", "target_values", "target_bins", "mask_positions"):
                item[key] = item[key][:0]
        item["gene_ids"] = np.concatenate([item["gene_ids"], ids])
        item["values"] = np.concatenate([item["values"], vin.astype(np.float32)])
        item["value_bins"] = np.concatenate([item["value_bins"], vin])
        item["target_values"] = np.concatenate([item["target_values"], bins.astype(np.float32)])
        item["target_bins"] = np.concatenate([item["target_bins"], bins])
        item["mask_positions"] = np.concatenate([item["mask_positions"], m])
        return item


# --------------------------------------------------------- data module -----
class MultimodalDataModule(SingleCellDataModule):
    def __init__(self, *args, adt_binning: str = "per_protein", mask_modality: str = "both",
                 adt_mask_ratio: float = 0.25, include_rna: bool = True,
                 include_adt: bool = True, **kwargs):
        super().__init__(*args, **kwargs)
        if mask_modality not in ("rna", "adt", "both", "none"):
            raise ValueError("mask_modality must be rna, adt, both or none")
        if not include_rna and mask_modality in ("rna", "both"):
            raise ValueError("cannot mask RNA when include_rna=False")
        self.adt_binning = adt_binning
        self.mask_modality = mask_modality
        self.adt_mask_ratio = adt_mask_ratio
        self.include_rna = include_rna
        self.include_adt = include_adt
        if not include_adt and mask_modality in ("adt", "both"):
            raise ValueError("cannot mask ADT when include_adt=False")

    def setup(self) -> "MultimodalDataModule":
        super().setup()
        if "adt" not in self.adata.obsm:
            raise KeyError("multimodal data needs adata.obsm['adt'] (protein counts)")
        Y = np.asarray(self.adata.obsm["adt"], dtype=np.float32)
        self.adt_names = [str(x) for x in np.asarray(self.adata.uns["adt_names"])]
        self.Y = Y
        self.obs["adt_library_size"] = Y.sum(1)
        tr = self.splits["train"]
        n_bins = int(getattr(self.tokenizer, "n_bins", 21))
        self.adt_binner = ADTBinner(n_bins=n_bins, mode=self.adt_binning).fit(Y[tr])
        self.adt_base = len(self.vocab)
        rna_ratio = self.mask_ratio if self.mask_modality in ("rna", "both") else 0.0
        adt_ratio = self.adt_mask_ratio if self.mask_modality in ("adt", "both") else 0.0
        for name, idx in self.splits.items():
            self.datasets[name] = MMCellDataset(
                counts=self.X[idx], normalized=self.Xn[idx], obs=self.obs.iloc[idx],
                tokenizer=self.tokenizer, vocab=self.vocab, label_maps=self.label_maps,
                mask_ratio=rna_ratio, seed=self.seed, train=(name == "train"),
                return_counts=False, adt=Y[idx], binner=self.adt_binner,
                adt_base=self.adt_base, rna_mask_ratio=rna_ratio, adt_mask_ratio=adt_ratio,
                include_rna=self.include_rna, include_adt=self.include_adt,
            )
        log.info("multimodal: %d proteins (%s bins), mask=%s, include_rna=%s",
                 len(self.adt_names), self.adt_binning, self.mask_modality, self.include_rna)
        return self

    @property
    def vocab_size(self) -> int:
        return len(self.vocab) + len(self.adt_names)

    @property
    def n_value_bins(self) -> int:
        return max(2, int(self.tokenizer.n_value_bins), self.adt_binner.n_bins + 1)

    def dense_split(self, split: str, modality: str = "rna"):
        """Matrices for baselines: RNA log1p CP10K, ADT CLR, or both."""
        idx = self.splits[split]
        obs = self.obs.iloc[idx]
        rna = np.asarray(self.Xn[idx].todense())
        if modality == "rna":
            return rna, obs
        adt = clr(self.Y[idx])
        if modality == "adt":
            return adt, obs
        return np.concatenate([rna, adt], 1), obs


def clr(Y: np.ndarray) -> np.ndarray:
    """Per-cell centred log-ratio, the standard ADT transform (Stoeckius 2017)."""
    L = np.log1p(Y)
    return L - L.mean(1, keepdims=True)
