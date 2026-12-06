"""
Bio-SIA: Autonomous Single-Cell RNA Imputation via Dual-Lever Self-Improving Architecture and MC-GRPO
"""

__version__ = "0.2.0"
__author__ = "Bio-SIA Team"

from bio_sia.core.data_loader import scRNADataLoader
from bio_sia.core.genomics_model import GenomicsTransformer
from bio_sia.core.lora_adapter import LoRAAdapter, LoRALayer
from bio_sia.core.imputation import ImputationEngine
from bio_sia.validator.reward_engine import RewardEngine
from bio_sia.validator.benchmark import Benchmarker
from bio_sia.optimizer.mc_grpo import MCGRPOOptimizer
from bio_sia.optimizer.harness_updater import HarnessUpdater
from bio_sia.utils.visualization import plot_umap, plot_sparsity_comparison, plot_reward_progress

__all__ = [
    "scRNADataLoader",
    "GenomicsTransformer",
    "LoRAAdapter",
    "LoRALayer",
    "ImputationEngine",
    "RewardEngine",
    "Benchmarker",
    "MCGRPOOptimizer",
    "HarnessUpdater",
    "plot_umap",
    "plot_sparsity_comparison",
    "plot_reward_progress"
]
