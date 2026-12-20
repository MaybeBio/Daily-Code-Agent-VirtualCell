"""Input normalization for heads that read the pooled cell embedding.

A mean-pooled cell embedding is dominated by a component every cell shares
(the average gene embedding); the differences BETWEEN cells -- which is all a
cell-level classifier can use -- are small.  ``LayerNorm`` normalizes each
cell across its own features and leaves those differences small.  Normalizing
each feature across the cells of a batch (batch normalization) removes the
shared component instead.  In Notebooks/08 this raised a cell-type head's
training accuracy from 0.26 to 0.65.
"""
from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F


class CellStandardize(nn.BatchNorm1d):
    """BatchNorm1d that also works for a one-cell training batch.

    With a single cell there is no across-cell variance to estimate, so the
    running statistics are used instead of failing.
    """

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        if self.training and x.shape[0] < 2:
            return F.batch_norm(x, self.running_mean, self.running_var, self.weight,
                                self.bias, training=False, eps=self.eps)
        return super().forward(x)
