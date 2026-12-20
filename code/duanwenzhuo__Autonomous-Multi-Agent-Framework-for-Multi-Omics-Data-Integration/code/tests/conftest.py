from pathlib import Path
import sys

import numpy as np
import pytest
import scipy.sparse as sp
from anndata import AnnData


ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _make_adata(matrix, *, obs_count: int, var_count: int) -> AnnData:
    adata = AnnData(X=matrix)
    adata.obs_names = [f"cell_{index}" for index in range(obs_count)]
    adata.var_names = [f"gene_{index}" for index in range(var_count)]
    adata.obs["batch"] = ["batch_a" if index < obs_count // 2 else "batch_b" for index in range(obs_count)]
    adata.obs["cell_type"] = ["type_1" if index % 2 == 0 else "type_2" for index in range(obs_count)]
    return adata


@pytest.fixture
def counts_adata() -> AnnData:
    rng = np.random.default_rng(42)
    matrix = rng.poisson(lam=3.0, size=(100, 50)).astype(np.float32)
    return _make_adata(sp.csr_matrix(matrix), obs_count=100, var_count=50)


@pytest.fixture
def log_adata(counts_adata: AnnData) -> AnnData:
    adata = counts_adata.copy()
    adata.X = np.log1p(adata.X.toarray()).astype(np.float32)
    return adata


@pytest.fixture
def scaled_adata(counts_adata: AnnData) -> AnnData:
    rng = np.random.default_rng(7)
    matrix = rng.normal(loc=0.0, scale=1.0, size=(counts_adata.n_obs, counts_adata.n_vars)).astype(np.float32)
    return _make_adata(matrix, obs_count=counts_adata.n_obs, var_count=counts_adata.n_vars)


@pytest.fixture
def state_factory(tmp_path):
    def _factory(**overrides):
        state = {
            "parameters": {"batch_key": "batch", "output_dir": str(tmp_path / "output")},
            "task_intent": "RNA_INTEGRATION",
            "modality": "RNA",
        }
        state.update(overrides)
        return state

    return _factory
