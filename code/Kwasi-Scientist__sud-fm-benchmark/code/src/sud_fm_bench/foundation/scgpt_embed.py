"""scGPT_human & scGPT_brain PyTorch SDPA fp16 inference (fast_transformer=False) (T6b)."""

from __future__ import annotations

import anndata as ad
import pandas as pd

from sud_fm_bench.config import ScGPTCheckpointConfig


def extract_scgpt_embeddings(
    adata: ad.AnnData,
    ckpt_cfg: ScGPTCheckpointConfig,
    seed: int = 42,
) -> pd.DataFrame:
    """Extract obs_names-indexed fp16 scGPT embeddings via PyTorch SDPA (no FlashAttention-2)."""
    raise NotImplementedError("Implemented in Ticket T6b (foundation.scgpt_embed).")
