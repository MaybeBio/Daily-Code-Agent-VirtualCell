"""Sparse CSR raw count validation, HIV/DLPFC exclusion guards, and cohort ingest (T3)."""

from __future__ import annotations

import anndata as ad
import pandas as pd

from sud_fm_bench.config import QCConfig


class CohortExclusionError(ValueError):
    """Raised when forbidden donors (HIV+, non-cortical) or non-integer counts violate ADR-001."""


def assert_raw_csr_integer_counts(adata: ad.AnnData, layer: str | None = None) -> None:
    """Assert matrix is sparse CSR with strictly nonnegative integer UMI counts."""
    raise NotImplementedError("Implemented in Ticket T3 (data_ingest).")


def filter_donors_with_audit(
    adata: ad.AnnData,
    qc_cfg: QCConfig,
) -> tuple[ad.AnnData, pd.DataFrame]:
    """Exclude HIV+ and out-of-region donors, returning filtered AnnData and an audit table."""
    raise NotImplementedError("Implemented in Ticket T3 (data_ingest).")
