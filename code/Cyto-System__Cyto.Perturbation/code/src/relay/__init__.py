"""RELAY (Cyto.Perturbation): Lightweight knowledge-kernel perturbation inference & evaluation."""

from .engine import (
    CellModel,
    RelayEngine,
    SharedHead,
    file_sha256,
    normalize_gene_symbol,
    normalize_perturbation,
    verify_manifest,
)
from .hub import DEFAULT_HF_REPO, download_checkpoint
from .metrics import (
    GenePrior,
    compute_binary_metrics,
    compute_profile_decomposition,
    compute_three_class_metrics,
    equal_cell_mean,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
    paired_bootstrap_shared_compounds,
)

__all__ = [
    "CellModel",
    "DEFAULT_HF_REPO",
    "GenePrior",
    "RelayEngine",
    "SharedHead",
    "compute_binary_metrics",
    "compute_profile_decomposition",
    "compute_three_class_metrics",
    "download_checkpoint",
    "equal_cell_mean",
    "file_sha256",
    "fit_gene_prior",
    "normalize_gene_symbol",
    "normalize_perturbation",
    "paired_bootstrap_perturbqa",
    "paired_bootstrap_shared_compounds",
    "verify_manifest",
]
__version__ = "1.0.0"
