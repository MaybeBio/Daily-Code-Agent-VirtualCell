from pathlib import Path
import logging
from types import SimpleNamespace
import sys

import numpy as np
import pytest
import scipy.sparse as sp
from anndata import AnnData

from skills import (
    AbstractSkill,
    CountsRecoveryManager,
    SaveResultsSkill,
    SkillRegistry,
    SparseMatrixGuard,
    _run_scvi_impl,
    _run_seurat_cca_impl,
)


class DummyContractSkill(AbstractSkill):
    name = "DummyContractSkill"
    input_contract = ["adata", "required_value"]
    output_contract = ["adata", "result_value"]

    def execute(self, state):
        state["result_value"] = state["required_value"]
        return state


@pytest.mark.parametrize(
    ("matrix", "format_name", "expected_type"),
    [
        (np.eye(3, dtype=np.float32), "csr", sp.csr_matrix),
        (np.eye(3, dtype=np.float32), "csc", sp.csc_matrix),
        (sp.csc_matrix(np.eye(3, dtype=np.float32)), "csr", sp.csr_matrix),
    ],
)
def test_sparse_matrix_guard_converts_supported_inputs(matrix, format_name, expected_type):
    converted = SparseMatrixGuard.ensure_sparse(matrix, format=format_name)

    assert isinstance(converted, expected_type)
    assert converted.shape == (3, 3)


def test_sparse_matrix_guard_rejects_none():
    with pytest.raises(ValueError, match="Matrix is None"):
        SparseMatrixGuard.ensure_sparse(None)


@pytest.mark.parametrize(
    ("matrix", "expected_flag"),
    [
        (np.array([[0, 2, 4], [1, 3, 0]], dtype=np.float32), "is_counts"),
        (np.log1p(np.array([[0, 2, 4], [1, 3, 0]], dtype=np.float32)), "is_log"),
        (np.array([[-1.1, 0.1, 0.0], [0.3, 1.2, -0.7]], dtype=np.float32), "is_scaled"),
    ],
)
def test_detect_data_state_identifies_expected_matrix_type(matrix, expected_flag):
    detected = CountsRecoveryManager.detect_data_state(matrix)

    assert detected[expected_flag] is True


def test_safe_execute_returns_structured_failure_for_missing_inputs(counts_adata):
    result = DummyContractSkill().safe_execute({"adata": counts_adata})

    assert result.success is False
    assert "required_value" in result.error_message


def test_skill_registry_redirects_hallucinated_alias():
    skill = SkillRegistry().get("IntegrateDataSkill")

    assert skill is not None
    assert skill.name == "HarmonyIntegrationSkill"


def test_integration_preflight_failure_emits_degradation_signal(state_factory):
    registry = SkillRegistry()
    skill = registry.get("HarmonyIntegrationSkill")
    assert skill is not None

    broken_matrix = np.array([[1.0, np.nan], [2.0, 3.0]], dtype=np.float32)
    state = {
        "adata": AnnData(X=broken_matrix),
        "parameters": {"batch_key": "batch"},
    }
    state["adata"].obs["batch"] = ["b1", "b2"]

    result = skill.safe_execute(state)

    assert result.success is False
    assert any(
        signal.get("code") == "data_state_preflight_failed"
        for signal in result.state.get("degradation_signals", [])
        if isinstance(signal, dict)
    )


def test_save_results_skill_writes_fallback_report(counts_adata, state_factory, tmp_path):
    skill = SaveResultsSkill()
    state = state_factory(
        adata=counts_adata,
        data_path="synthetic.h5ad",
        parameters={"output_dir": str(tmp_path), "integration_method": "harmony"},
    )

    result = skill.safe_execute(state)

    assert result.success is True
    output_path = Path(result.state["output_path"])
    report_path = Path(result.state["report_path"])
    assert output_path.exists()
    assert report_path.exists()
    assert "offline fallback mode" in report_path.read_text(encoding="utf-8")


def test_run_scvi_impl_uses_cpu_accelerator_when_gpu_unavailable(monkeypatch, counts_adata):
    train_calls = []

    class FakeSCVIModel:
        @staticmethod
        def setup_anndata(adata, batch_key=None):
            return None

        def __init__(self, adata, n_latent, n_layers, gene_likelihood):
            self.adata = adata

        def train(self, **kwargs):
            train_calls.append(kwargs)

        def get_latent_representation(self):
            return np.zeros((self.adata.n_obs, 2), dtype=np.float32)

    fake_scvi = SimpleNamespace(model=SimpleNamespace(SCVI=FakeSCVIModel))
    fake_torch = SimpleNamespace(cuda=SimpleNamespace(is_available=lambda: False))

    monkeypatch.setitem(sys.modules, "scvi", fake_scvi)
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setattr(CountsRecoveryManager, "prepare_counts_adata", lambda adata, logger, method_name: adata)

    latent = _run_scvi_impl(SimpleNamespace(logger=logging.getLogger("test")), counts_adata.copy(), "batch", n_epochs=3)

    assert latent.shape == (counts_adata.n_obs, 2)
    assert train_calls
    assert train_calls[0]["accelerator"] == "cpu"
    assert "devices" not in train_calls[0]


def test_run_scvi_impl_falls_back_to_use_gpu_flag_on_type_error(monkeypatch, counts_adata):
    train_calls = []

    class FakeSCVIModel:
        @staticmethod
        def setup_anndata(adata, batch_key=None):
            return None

        def __init__(self, adata, n_latent, n_layers, gene_likelihood):
            self.adata = adata
            self._attempts = 0

        def train(self, **kwargs):
            train_calls.append(kwargs)
            self._attempts += 1
            if self._attempts == 1:
                raise TypeError("accelerator not supported")

        def get_latent_representation(self):
            return np.ones((self.adata.n_obs, 3), dtype=np.float32)

    fake_scvi = SimpleNamespace(model=SimpleNamespace(SCVI=FakeSCVIModel))
    fake_torch = SimpleNamespace(cuda=SimpleNamespace(is_available=lambda: True))

    monkeypatch.setitem(sys.modules, "scvi", fake_scvi)
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setattr(CountsRecoveryManager, "prepare_counts_adata", lambda adata, logger, method_name: adata)

    latent = _run_scvi_impl(SimpleNamespace(logger=logging.getLogger("test")), counts_adata.copy(), "batch", n_epochs=2)

    assert latent.shape == (counts_adata.n_obs, 3)
    assert len(train_calls) == 2
    assert train_calls[0]["accelerator"] == "gpu"
    assert train_calls[0]["devices"] == 1
    assert train_calls[1]["use_gpu"] is True
    assert "accelerator" not in train_calls[1]
    assert "devices" not in train_calls[1]


def test_run_seurat_cca_impl_raises_runtime_error_on_failed_r_process(monkeypatch, counts_adata):
    monkeypatch.setattr(
        "subprocess.run",
        lambda *args, **kwargs: SimpleNamespace(returncode=1, stdout="", stderr="R missing"),
    )

    with pytest.raises(RuntimeError, match="Seurat CCA failed"):
        _run_seurat_cca_impl(SimpleNamespace(), counts_adata.copy(), "batch", rscript_path="Rscript")


def test_run_seurat_cca_impl_surfaces_missing_rscript(monkeypatch, counts_adata):
    def _raise_missing_binary(*args, **kwargs):
        raise FileNotFoundError("Rscript not found")

    monkeypatch.setattr("subprocess.run", _raise_missing_binary)

    with pytest.raises(FileNotFoundError, match="Rscript not found"):
        _run_seurat_cca_impl(SimpleNamespace(), counts_adata.copy(), "batch", rscript_path="Rscript")
