"""Checks for mitochondrial, ribosomal and hemoglobin QC gene detection and optional disabling of
mitochondrial outlier removal in bin/util/pp_utils.py and bin/preprocess.py.

Run with pytest, or directly in an environment with scanpy: python tests/test_qc_mt.py
"""
import logging
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import anndata
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import preprocess  # noqa: E402
from util import pp_utils  # noqa: E402


def _make_ensembl_adata_with_symbols() -> anndata.AnnData:
    """11 cells x 25 genes indexed by Ensembl IDs with categorical feature_name symbols (including
    an NA entry). Cell 10 has ~20% mitochondrial counts and the same total/top-20 distribution as
    cells 0..9 (~2% MT), so only mitochondrial QC flags cell 10."""
    rng = np.random.default_rng(0)
    n_cells = 11
    symbols = [
        "MT-ND1", "MT-CO1", "RPS12", "HBA1",
        "ACTB", "GAPDH", "B2M", "MALAT1", "PTPRC", "CD3D",
        "CD3E", "CD4", "CD8A", "MS4A1", "CD14", "FCGR3A",
        "NKG7", "GNLY", "IL7R", "CCR7", "S100A8", "S100A9",
        "HLA-DRA", "CD74", np.nan,
    ]
    ensembl_ids = [f"ENSG{100000 + i:011d}" for i in range(len(symbols))]
    counts = rng.integers(8, 15, size=(n_cells, len(symbols))).astype(np.float32)
    # Cells 0..9: 2..3 counts in each MT gene (~2% MT).
    counts[:10, 0] = rng.integers(2, 4, size=10)
    counts[:10, 1] = rng.integers(2, 4, size=10)
    # Cell 10: shift counts from two non-MT genes into MT-ND1 and MT-CO1 (~20% MT, normal total).
    counts[10] = counts[0].copy()
    counts[10, 0] = 28
    counts[10, 1] = 28
    counts[10, 4] = 2
    counts[10, 5] = 2

    adata = anndata.AnnData(X=counts)
    adata.obs_names = [f"cell_{i}" for i in range(n_cells)]
    adata.var_names = ensembl_ids
    adata.var["feature_name"] = pd.Categorical(symbols)
    return adata


class _ListHandler(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.WARNING)
        self.messages: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.messages.append(record.getMessage())


def _capture_warnings(fn):
    handler = _ListHandler()
    pp_utils.logger.addHandler(handler)
    try:
        result = fn()
    finally:
        pp_utils.logger.removeHandler(handler)
    return result, handler.messages


def test_mt_filtering_uses_gene_symbols_with_ensembl_var_names():
    adata = _make_ensembl_adata_with_symbols()
    filtered = pp_utils.pp_quality_control(adata, nmads_main=5, nmads_mt=3, pct_counts_mt_threshold=8.0)
    assert filtered.var["mt"].dtype == bool
    assert int(filtered.var["mt"].sum()) == 2
    assert int(filtered.var["ribo"].sum()) == 1
    assert int(filtered.var["hb"].sum()) == 1
    assert filtered.n_obs == 10
    assert "cell_10" not in filtered.obs_names


def test_mt_filtering_disabled_with_none_keeps_cells_and_metrics():
    adata = _make_ensembl_adata_with_symbols()
    kept, warnings = _capture_warnings(
        lambda: pp_utils.pp_quality_control(
            adata.copy(), nmads_main=5, nmads_mt=None, pct_counts_mt_threshold=None
        )
    )
    assert warnings == []
    assert kept.n_obs == 11
    assert "cell_10" in kept.obs_names
    assert not kept.obs["mt_outlier"].any()
    assert kept.obs.loc["cell_10", "pct_counts_mt"] > 15.0

    # Threshold alone without MAD filtering still removes cell_10 (> 8%).
    thresh_only = pp_utils.pp_quality_control(
        adata.copy(), nmads_main=5, nmads_mt=None, pct_counts_mt_threshold=8.0
    )
    assert thresh_only.n_obs == 10
    assert "cell_10" not in thresh_only.obs_names

    # CLI option parsers accept null/none as None.
    assert preprocess._optional_int_or_float("null") is None
    assert preprocess._optional_int_or_float("None") is None
    assert preprocess._optional_int_or_float("3") == 3
    assert preprocess._optional_float("null") is None
    assert preprocess._optional_float("8.0") == 8.0


def test_warns_when_ensembl_ids_have_no_gene_symbols():
    adata = _make_ensembl_adata_with_symbols()
    del adata.var["feature_name"]
    kept, warnings = _capture_warnings(lambda: pp_utils.pp_quality_control(adata))
    assert kept.n_obs == 11
    assert any("Ensembl IDs" in msg and "0 MT- genes" in msg for msg in warnings), warnings


def test_warns_when_gene_symbols_have_no_mt_genes():
    adata = _make_ensembl_adata_with_symbols()
    non_mt = [f"GENE{i}" for i in range(adata.n_vars - 1)] + [pd.NA]
    del adata.var["feature_name"]
    adata.var["gene_names"] = pd.Series(non_mt, index=adata.var.index, dtype=object)

    _, warnings = _capture_warnings(lambda: pp_utils.pp_quality_control(adata.copy()))
    assert any("No mitochondrial genes starting with 'MT-'" in msg for msg in warnings), warnings

    # Disabling MT filtering suppresses the warning.
    _, no_warnings = _capture_warnings(
        lambda: pp_utils.pp_quality_control(
            adata.copy(), nmads_mt=None, pct_counts_mt_threshold=None
        )
    )
    assert no_warnings == []


def test_toy_dataset_preprocesses_all_40_cells_with_mt_metrics():
    cfg = preprocess.load_config(ROOT / "datasets" / "toy.yml")
    prep_cfg = cfg["preprocessing"]
    assert prep_cfg["nmads_mt"] is None
    assert prep_cfg["pct_counts_mt_threshold"] is None

    adata = sc.read_h5ad(ROOT / "tests" / "data" / "toy_blood.h5ad")
    processed = preprocess.preprocess_adata(
        adata,
        nmads_main=prep_cfg["nmads_main"],
        nmads_mt=prep_cfg["nmads_mt"],
        pct_counts_mt_threshold=prep_cfg["pct_counts_mt_threshold"],
        percent_top=prep_cfg["percent_top"],
        min_cells=prep_cfg["min_cells"],
        min_genes=prep_cfg["min_genes"],
        summary_path=None,
        qc_plots_path=None,
    )
    assert processed.n_obs == 40
    assert int(processed.var["mt"].sum()) == 13
    assert int(processed.var["ribo"].sum()) > 0
    assert float(processed.obs["pct_counts_mt"].median()) > 0.0


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print(f"ok  {name}")
