"""Presence-only stem: the model sees WHICH genes are detected, not their bins.

Causal control for the histogram shortcut (notebook 02).  With per-cell
quantile bins, the visible tokens' bins reveal which bins the masked tokens
must fill.  If the stem ignores all value bins, that shortcut is closed:
the only cell information left is the set of detected genes (which still
carries depth through its size and identity through marker detection).
The target and the head are unchanged.
"""
from __future__ import annotations

import torch
import torch.nn as nn

from src.core.base import BaseStem
from src.core.registry import STEMS, register_stem
from src.core.types import CellBatch

if "presence" not in STEMS:
    @register_stem("presence")
    class PresenceStem(BaseStem):
        def __init__(self, d_model: int = 64, n_genes: int = 2003, n_value_bins: int = 52,
                     dropout: float = 0.1, padding_idx: int = 0):
            super().__init__(d_model)
            self.gene_emb = nn.Embedding(n_genes, d_model, padding_idx=padding_idx)
            self.masked_flag = nn.Embedding(2, d_model)   # tells the model which token is masked
            self.norm = nn.LayerNorm(d_model)
            self.drop = nn.Dropout(dropout)
            nn.init.normal_(self.gene_emb.weight, std=0.02)
            nn.init.normal_(self.masked_flag.weight, std=0.02)

        def forward(self, batch: CellBatch) -> torch.Tensor:
            m = (batch.mask_positions if batch.mask_positions is not None
                 else torch.zeros_like(batch.pad_mask)).long()
            x = self.gene_emb(batch.gene_ids) + self.masked_flag(m)
            return self.drop(self.norm(x))
