"""SpatialFormer: universal spatial representation learning from subcellular
molecular to multicellular landscapes.

Quick start::

    import spatialformer as sp
    adata = sp.tl.embed_data(adata, tissue="Lung", condition="Disease",
                             assay="Xenium", model_ckp_path="single_5k.ckpt")
    adata.obsm["X_SpaF"]  # cell embeddings
"""
import logging
import os
import sys

__version__ = "0.2.0"

# On AMD GPUs (ROCm), FlashAttention-2 is provided by its Triton backend, which
# is selected with this variable. It must be set before flash_attn is imported.
try:
    import torch as _torch

    if getattr(_torch.version, "hip", None):
        os.environ.setdefault("FLASH_ATTENTION_TRITON_AMD_ENABLE", "TRUE")
except ImportError:  # pragma: no cover - torch is a hard dependency
    pass

logger = logging.getLogger("Spatialformer")
if not logger.handlers:
    logger.propagate = False
    logger.setLevel(logging.INFO)
    _handler = logging.StreamHandler(sys.stdout)
    _handler.setLevel(logging.INFO)
    _handler.setFormatter(logging.Formatter("%(name)s - %(levelname)s - %(message)s"))
    logger.addHandler(_handler)

from . import tools as tl  # noqa: E402
from .checkpoint import RELEASED_CHECKPOINTS, load_model, resolve_checkpoint  # noqa: E402
from .data_loader import create_dataloader_eval, create_single_data_loaders  # noqa: E402

__all__ = ["tl", "load_model", "resolve_checkpoint", "RELEASED_CHECKPOINTS",
           "create_dataloader_eval", "create_single_data_loaders", "__version__"]
