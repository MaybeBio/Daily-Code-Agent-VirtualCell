"""Tests for utility functions: map_predictions_to_anndata."""

import numpy as np
import pytest
from types import SimpleNamespace
from eppt.utils import map_predictions_to_anndata

try:
    import scanpy as sc

    HAS_SCANPY = True
except ImportError:
    HAS_SCANPY = False


def _make_adata_bundle(n_cells=50, n_genes=30, emb_dim=16):
    """Create a minimal AnnData and matching PredictionBundle-like object."""
    rng = np.random.default_rng(0)
    X = rng.standard_normal((n_cells, n_genes)).astype(np.float32)
    adata = sc.AnnData(X)
    adata.obs_names = [f"cell_{i}" for i in range(n_cells)]
    adata.var_names = [f"gene_{i}" for i in range(n_genes)]

    bundle = SimpleNamespace(
        cell_ids=adata.obs_names.to_numpy(),
        gene_ids=adata.var_names.to_numpy(),
        cell_embeddings=rng.standard_normal((n_cells, emb_dim)).astype(np.float32),
        pred_lfc=rng.standard_normal((n_cells, n_genes)).astype(np.float32),
    )
    return adata, bundle


@pytest.mark.skipif(not HAS_SCANPY, reason="scanpy not installed")
def test_map_predictions_sets_obsm():
    adata, bundle = _make_adata_bundle()
    result = map_predictions_to_anndata(adata, bundle)
    assert "X_scGPT" in result.obsm
    assert result.obsm["X_scGPT"].shape == (50, 16)


@pytest.mark.skipif(not HAS_SCANPY, reason="scanpy not installed")
def test_map_predictions_sets_layer():
    adata, bundle = _make_adata_bundle()
    result = map_predictions_to_anndata(adata, bundle)
    assert "predicted_lfc" in result.layers
    assert result.layers["predicted_lfc"].shape == (50, 30)


@pytest.mark.skipif(not HAS_SCANPY, reason="scanpy not installed")
def test_map_predictions_custom_layer_name():
    adata, bundle = _make_adata_bundle()
    result = map_predictions_to_anndata(adata, bundle, layer_name="my_lfc")
    assert "my_lfc" in result.layers
    assert "predicted_lfc" not in result.layers


@pytest.mark.skipif(not HAS_SCANPY, reason="scanpy not installed")
def test_map_predictions_no_layer_when_pred_lfc_none():
    adata, bundle = _make_adata_bundle()
    bundle.pred_lfc = None
    result = map_predictions_to_anndata(adata, bundle)
    assert "X_scGPT" in result.obsm
    assert "predicted_lfc" not in result.layers


@pytest.mark.skipif(not HAS_SCANPY, reason="scanpy not installed")
def test_map_predictions_mismatched_ids_raises():
    adata, bundle = _make_adata_bundle()
    bundle.cell_ids = np.array([f"other_{i}" for i in range(50)])
    with pytest.raises(ValueError, match="Cell ID order mismatch"):
        map_predictions_to_anndata(adata, bundle)
