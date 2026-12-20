"""Token-Occupancy De-Quantization and Cross-Domain Calibration for Autoregressive Set Foundation Models."""

from .occupancy import (
    DualBranchOccupancyResult,
    UnsignedOccupancyResult,
    compute_dual_branch_scores,
    compute_survival_weighted_occupancy,
    extract_dual_branch_occupancy,
    extract_importance_sampled_survival_occupancy,
    extract_unsigned_occupancy,
)
from .film_readout import (
    ControlSetFiLMReadout,
    build_occupancy_features,
    combined_readout_loss,
    compute_control_context,
    prior_scale_norm,
)
from .metrics import benjamini_hochberg, eval_perturbation_predictions, paired_wilcoxon_suite

__all__ = [
    "DualBranchOccupancyResult",
    "UnsignedOccupancyResult",
    "compute_dual_branch_scores",
    "compute_survival_weighted_occupancy",
    "extract_dual_branch_occupancy",
    "extract_importance_sampled_survival_occupancy",
    "extract_unsigned_occupancy",
    "ControlSetFiLMReadout",
    "build_occupancy_features",
    "combined_readout_loss",
    "compute_control_context",
    "prior_scale_norm",
    "benjamini_hochberg",
    "eval_perturbation_predictions",
    "paired_wilcoxon_suite",
]
