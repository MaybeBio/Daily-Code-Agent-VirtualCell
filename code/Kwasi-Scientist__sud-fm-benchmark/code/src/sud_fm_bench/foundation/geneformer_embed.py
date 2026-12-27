"""Geneformer V1-10M (i2048) & V2-104M (i4096) fp16 inference + InSilicoPerturber (T6a)."""

from __future__ import annotations

import anndata as ad
import pandas as pd

from sud_fm_bench.config import GeneformerCheckpointConfig


def extract_geneformer_embeddings(
    adata: ad.AnnData,
    ckpt_cfg: GeneformerCheckpointConfig,
    seed: int = 42,
) -> pd.DataFrame:
    """Extract obs_names-indexed fp16 Geneformer embeddings with 0 NaN/Inf guarantee."""
    raise NotImplementedError("Implemented in Ticket T6a (foundation.geneformer_embed).")
