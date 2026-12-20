"""spatialbench: shared evaluation framework for CS690 Project 1
(spatial context recovery in single-cell foundation models)."""
from .data import EvalData, from_anndata, align_embedding, make_subset, save_subset, load_subset
from .neighbors import spatial_knn, embedding_knn
from .metrics import neighbor_props, js_divergence, kl_divergence, bootstrap_ci
from .sweep import run_k_sweep, summarize, DEFAULT_KS

__version__ = "0.1.0"
