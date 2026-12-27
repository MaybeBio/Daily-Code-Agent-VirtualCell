"""Post-mortem snRNA-seq QC, per-donor MAD audit, doublet scoring, and subsampling (T3)."""

from __future__ import annotations

import anndata as ad
import pandas as pd

from sud_fm_bench.config import CellTypeHarmonizationConfig, QCConfig, SubsamplingConfig


def compute_qc_and_filter(
    adata: ad.AnnData,
    qc_cfg: QCConfig,
    harm_cfg: CellTypeHarmonizationConfig,
    seed: int = 42,
) -> tuple[ad.AnnData, pd.DataFrame]:
    """Run QC thresholds, per-donor 3-MAD diagnostics, cell-class mapping, and CSR normalization."""
    raise NotImplementedError("Implemented in Ticket T3 (qc_harmonize).")


def donor_balanced_subsample(
    adata: ad.AnnData,
    sub_cfg: SubsamplingConfig,
    seed: int = 42,
) -> ad.AnnData:
    """Subsample to max_total_nuclei while preserving min_per_donor_cell_class floor."""
    raise NotImplementedError("Implemented in Ticket T3 (qc_harmonize).")
