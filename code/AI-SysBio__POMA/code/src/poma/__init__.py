"""POMA: Probabilistic Output-Space Multimodal Alignment for Biological Foundation Models."""

from poma.backbones import (
    BackboneOutput,
    ContinuousBackbone,
    DiscreteBackbone,
    FoundationModelBackbone,
)
from poma.bayesian import BayesianPOMA
from poma.dependency import DependencyMapResult, DependencyMapper
from poma.generation import GenerationResult, POMAGenerator
from poma.model import (
    ConditionalResult,
    CrossModalPOMA,
    POMA,
    PredictionResult,
    bidirectional_score,
    context_matched_log_ratio,
    log_mean_exp,
)
from poma.models.biofm_alignment import LogiCAPOMACrossModalBlock, MaskedPeakMSTransformer
from poma.models.heads import (
    CoupledGMMDensityHead,
    GaussianDensityHead,
    HurdleContinuousDensityHead,
    KumaraswamyDensityHead,
    LowRankMVNDensityHead,
    LowRankMVTDensityHead,
    PretrainAnchoredLaplaceHead,
    ZINBDensityHead,
)
from poma.models.spectral_heads import BandedLowRankSpectralHead, CoupledTobitSpectralHead

__version__ = "1.0.0"

__all__ = [
    "__version__",
    # High-level modular API
    "POMA",
    "CrossModalPOMA",
    "BayesianPOMA",
    "DependencyMapper",
    "POMAGenerator",
    "FoundationModelBackbone",
    "DiscreteBackbone",
    "ContinuousBackbone",
    # Result containers & alignment utilities
    "BackboneOutput",
    "PredictionResult",
    "ConditionalResult",
    "DependencyMapResult",
    "GenerationResult",
    "context_matched_log_ratio",
    "bidirectional_score",
    "log_mean_exp",
    # Output density heads & cross-modal blocks
    "LowRankMVNDensityHead",
    "LowRankMVTDensityHead",
    "CoupledGMMDensityHead",
    "HurdleContinuousDensityHead",
    "CoupledTobitSpectralHead",
    "BandedLowRankSpectralHead",
    "GaussianDensityHead",
    "KumaraswamyDensityHead",
    "ZINBDensityHead",
    "PretrainAnchoredLaplaceHead",
    "LogiCAPOMACrossModalBlock",
    "MaskedPeakMSTransformer",
]
