"""Registered model components for E02 (no change to ``src/``).

``mm_expression`` stem
    gene/protein embedding + value-bin embedding + modality embedding +
    mask flag.  ``rna_values`` / ``adt_values`` switch the value embedding
    off per modality.  ``rna_values=False`` is E01's presence-only control
    applied to RNA while proteins keep their values.

``looped_set_transformer`` backbone
    One block of ``block_layers`` pre-LN transformer layers (the repo's own
    ``_Block``) applied ``n_loops`` times with shared weights.  With input
    injection (Yang et al. 2024) the block sees ``h + x`` each iteration, so
    the original tokens are never lost.  ``n_loops`` is a plain attribute and
    can be changed after training to test extrapolation in depth.

``bind_values`` (stem flag, added mid-study; see LAB_NOTEBOOK)
    adds ``scaled_emb[gene] * bin / max_bin`` so that a mean-pooled embedding
    is a linear function of the cell's value profile.
"""
from __future__ import annotations

from typing import Optional

import torch
import torch.nn as nn

from src.core.base import BaseBackbone, BaseStem
from src.core.registry import BACKBONES, STEMS, register_backbone, register_stem
from src.core.types import CellBatch
from src.models.backbones.set_transformer import _Block

if "mm_expression" not in STEMS:
    @register_stem("mm_expression")
    class MMExpressionStem(BaseStem):
        def __init__(self, d_model: int = 64, n_genes: int = 2003, n_value_bins: int = 22,
                     adt_base: int = 10 ** 9, rna_values: bool = True, adt_values: bool = True,
                     bind_values: bool = False, dropout: float = 0.1, padding_idx: int = 0):
            super().__init__(d_model)
            self.gene_emb = nn.Embedding(n_genes, d_model, padding_idx=padding_idx)
            self.value_emb = nn.Embedding(n_value_bins, d_model, padding_idx=0)
            self.modality_emb = nn.Embedding(2, d_model)
            self.mask_emb = nn.Embedding(2, d_model)
            self.adt_base = int(adt_base)
            self.rna_values, self.adt_values = bool(rna_values), bool(adt_values)
            # binding (added after notebook 02's protein-only result): with a
            # fixed panel every cell has the same tokens, so mean-pooling
            # gene_emb + value_emb keeps only the histogram of bins, not which
            # protein is high.  A second gene embedding scaled by the value
            # makes the pooled vector a linear readout of the value profile.
            self.bind_values = bool(bind_values)
            self.n_value_bins = int(n_value_bins)
            if self.bind_values:
                self.scaled_emb = nn.Embedding(n_genes, d_model, padding_idx=padding_idx)
                nn.init.normal_(self.scaled_emb.weight, std=0.02)
            self.norm = nn.LayerNorm(d_model)
            self.drop = nn.Dropout(dropout)
            for e in (self.gene_emb, self.value_emb, self.modality_emb, self.mask_emb):
                nn.init.normal_(e.weight, std=0.02)
            with torch.no_grad():
                self.gene_emb.weight[padding_idx].zero_()
                self.value_emb.weight[0].zero_()

        def forward(self, batch: CellBatch) -> torch.Tensor:
            is_adt = (batch.gene_ids >= self.adt_base).long()
            v = self.value_emb(batch.value_bins)
            keep = torch.where(is_adt.bool(), torch.tensor(self.adt_values), torch.tensor(self.rna_values))
            v = v * keep.unsqueeze(-1).to(v.dtype)
            m = (batch.mask_positions if batch.mask_positions is not None
                 else torch.zeros_like(batch.pad_mask)).long()
            x = self.gene_emb(batch.gene_ids) + v + self.modality_emb(is_adt) + self.mask_emb(m)
            if self.bind_values:
                scale = batch.value_bins.float() / (self.n_value_bins - 1)
                scale = scale * keep.to(scale.dtype)
                x = x + self.scaled_emb(batch.gene_ids) * scale.unsqueeze(-1)
            return self.drop(self.norm(x))

if "looped_set_transformer" not in BACKBONES:
    @register_backbone("looped_set_transformer")
    class LoopedSetTransformer(BaseBackbone):
        def __init__(self, d_model: int = 64, n_heads: int = 4, block_layers: int = 1,
                     n_loops: int = 4, input_injection: bool = True, mlp_ratio: float = 4.0,
                     dropout: float = 0.1):
            super().__init__(d_model)
            self.block = nn.ModuleList([_Block(d_model, n_heads, mlp_ratio, dropout)
                                        for _ in range(block_layers)])
            self.n_loops = int(n_loops)
            self.input_injection = bool(input_injection)
            self.ln_f = nn.LayerNorm(d_model)
            self.apply(self._init)

        @staticmethod
        def _init(m: nn.Module) -> None:
            if isinstance(m, nn.Linear):
                nn.init.normal_(m.weight, std=0.02)
                if m.bias is not None:
                    nn.init.zeros_(m.bias)

        def forward(self, x: torch.Tensor, pad_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
            attn_mask = None
            if pad_mask is not None:
                attn_mask = pad_mask[:, None, None, :]
                attn_mask = attn_mask | ~attn_mask.any(dim=-1, keepdim=True)
            # with injection the state starts at zero and the input is re-added
            # before every pass: h_{t+1} = Block(h_t + x)
            h = torch.zeros_like(x) if self.input_injection else x
            for _ in range(self.n_loops):
                h = h + x if self.input_injection else h
                for blk in self.block:
                    h = blk(h, attn_mask)
            return self.ln_f(h)
