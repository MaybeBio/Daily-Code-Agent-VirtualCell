import json
import os

import numpy as np
import pytest
import torch

from spatialformer.checkpoint import DEFAULT_CONFIG_PATH, build_model, load_config

TOKEN_PATH = os.path.join(os.path.dirname(DEFAULT_CONFIG_PATH), "..", "tokenizer", "tokenv5.json")
GENE_MEDIAN_PATH = os.path.join(os.path.dirname(DEFAULT_CONFIG_PATH), "..", "data", "gene_median.pkl")


@pytest.fixture(scope="session")
def vocab():
    with open(TOKEN_PATH) as f:
        return json.load(f)


@pytest.fixture(scope="session")
def gene_names(vocab):
    """Forty real gene symbols from the vocabulary plus two unknown genes."""
    inv = {v: k for k, v in vocab.items()}
    genes = [inv[i] for i in range(27, 67)]  # gene tokens start after the metadata tokens
    return np.array(genes + ["NOT_A_GENE_1", "NOT_A_GENE_2"])


@pytest.fixture(scope="session")
def small_adata(gene_names):
    import anndata as ad
    import scipy.sparse as sp

    rng = np.random.default_rng(0)
    X = rng.poisson(0.6, size=(24, len(gene_names))).astype(np.float32)
    X[0] = 0  # a cell with no expressed gene
    X[1, :3] = [5, 5, 5]  # ties
    adata = ad.AnnData(X=sp.csr_matrix(X))
    adata.obs_names = [f"cell_{i}" for i in range(adata.n_obs)]
    adata.var_names = gene_names
    adata.var["gene_name"] = gene_names
    adata.obsm["spatial"] = rng.uniform(0, 100, size=(adata.n_obs, 2))
    return adata


@pytest.fixture(scope="session")
def tiny_config():
    """The packaged config shrunk to a 2-layer, 32-dim model (same vocabulary)."""
    config = load_config()
    config.update({"dim_model": 32, "nheads": 4, "nlayers": 2, "embedding_path": None,
                   "spatial_embedding": False, "return_position_loss": False, "total_step": 100})
    return config


@pytest.fixture(scope="session")
def tiny_model(tiny_config):
    torch.manual_seed(0)
    model = build_model(tiny_config, use_flash_attn=False)
    model.eval()
    return model
