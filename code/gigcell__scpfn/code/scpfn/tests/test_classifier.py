"""CellPFNClassifier and annotate on random data with a tiny CellPFN (CPU)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))  # test the source tree

from scpfn import CellPFN, CellPFNClassifier, annotate, save_release  # noqa: E402

TINY = {
    "relation_dim": 16,
    "relation_hidden_dim": 24,
    "model_dim": 32,
    "num_program_tokens": 4,
    "num_heads": 4,
    "program_layers": 1,
    "ff_multiplier": 2,
    "pair_chunk_size": 5,
    "gene_chunk_size": 7,
    "support_router_layers": 2,
}


@pytest.fixture(scope="module")
def model() -> CellPFN:
    torch.manual_seed(0)
    return CellPFN(**TINY, gene_gene_operator="pooled_whiten_v2").eval()


@pytest.fixture(scope="module")
def data() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(0)
    rates = rng.gamma(0.8, 2.0, size=(3, 23))
    support_labels = np.array(["T cell", "B cell", "NK"] * 4)
    codes = np.searchsorted(np.array(["B cell", "NK", "T cell"]), support_labels)
    support = rng.poisson(rates[codes]).astype(np.float32)
    query = rng.poisson(rates[rng.integers(0, 3, size=10)]).astype(np.float32)
    return support, support_labels, query


def _logits(
    model: CellPFN, support: np.ndarray, codes: np.ndarray, query: np.ndarray, mode: str
) -> torch.Tensor:
    with torch.inference_mode():
        state = model.fit_support(
            torch.as_tensor(support),
            torch.as_tensor(codes),
            torch.arange(int(codes.max()) + 1),
            observation_mode=mode,
        )
        logits, _ = model.score_inductive(state, torch.as_tensor(query), observation_mode=mode)
    return logits


def test_fit_predict_proba_and_labels(model: CellPFN, data) -> None:
    support, labels, query = data
    classifier = CellPFNClassifier(model, query_batch_size=4).fit(support, labels)
    assert list(classifier.classes_) == ["B cell", "NK", "T cell"]
    assert classifier.observation_mode_ == "count"
    probabilities = classifier.predict_proba(query)
    assert probabilities.dtype == np.float64 and probabilities.shape == (10, 3)
    np.testing.assert_allclose(probabilities.sum(axis=1), 1.0, rtol=0, atol=1e-12)
    assert list(classifier.predict(query)) == list(
        classifier.classes_[probabilities.argmax(axis=1)]
    )

    # Same numbers as the model called directly on contiguous labels, batch by batch.
    codes = np.searchsorted(classifier.classes_, labels)
    logits = torch.cat(
        [_logits(model, support, codes, query[s : s + 4], "count") for s in range(0, 10, 4)]
    )
    values = logits.double().numpy()
    exp_values = np.exp(values - values.max(axis=1, keepdims=True))
    assert np.array_equal(probabilities, exp_values / exp_values.sum(axis=1, keepdims=True))


def test_input_types_give_identical_probabilities(model: CellPFN, data) -> None:
    sparse = pytest.importorskip("scipy.sparse")
    support, labels, query = data
    reference = CellPFNClassifier(model).fit(support, labels).predict_proba(query)
    variants = [
        (torch.as_tensor(support), list(labels), torch.as_tensor(query)),
        (sparse.csr_matrix(support), labels, sparse.csr_matrix(query)),
        (sparse.coo_matrix(support), labels, sparse.csc_matrix(query)),
        (torch.as_tensor(support).to_sparse(), labels, torch.as_tensor(query).to_sparse_csr()),
    ]
    for x_support, y_support, x_query in variants:
        result = CellPFNClassifier(model).fit(x_support, y_support).predict_proba(x_query)
        assert np.array_equal(result, reference)


def test_observation_mode_selection(model: CellPFN, data) -> None:
    support, labels, query = data
    processed_support = np.log1p(1e4 * support / support.sum(axis=1, keepdims=True))
    processed_query = np.log1p(1e4 * query / np.maximum(query.sum(axis=1, keepdims=True), 1.0))
    auto = CellPFNClassifier(model).fit(processed_support, labels)
    assert auto.observation_mode_ == "processed"
    explicit = CellPFNClassifier(model, observation_mode="processed").fit(processed_support, labels)
    assert np.array_equal(
        auto.predict_proba(processed_query), explicit.predict_proba(processed_query)
    )
    counted = CellPFNClassifier(model).fit(support, labels)
    with pytest.raises(ValueError, match="observation_mode"):
        counted.predict_proba(processed_query)
    forced = CellPFNClassifier(model, observation_mode="processed").fit(support, labels)
    assert forced.observation_mode_ == "processed"


def test_invalid_inputs(model: CellPFN, data) -> None:
    support, labels, query = data
    classifier = CellPFNClassifier(model)
    with pytest.raises(RuntimeError, match="fit"):
        classifier.predict(query)
    with pytest.raises(ValueError, match="two classes"):
        classifier.fit(support, np.zeros(len(labels)))
    with pytest.raises(ValueError, match="nonnegative"):
        classifier.fit(-support, labels)
    classifier.fit(support, labels)
    with pytest.raises(ValueError, match="genes"):
        classifier.predict(query[:, :-1])


def test_from_pretrained(tmp_path: Path, model: CellPFN, data) -> None:
    support, labels, query = data
    path = save_release(model, tmp_path / "tiny.safetensors")
    loaded = CellPFNClassifier.from_pretrained(path, device="cpu").fit(support, labels)
    expected = CellPFNClassifier(model).fit(support, labels).predict_proba(query)
    assert np.array_equal(loaded.predict_proba(query), expected)


def test_annotate_matches_genes_by_name(model: CellPFN, data) -> None:
    anndata = pytest.importorskip("anndata")
    pd = pytest.importorskip("pandas")
    sparse = pytest.importorskip("scipy.sparse")
    support, labels, query = data
    genes = np.array([f"g{i}" for i in range(support.shape[1])])
    reference = anndata.AnnData(
        X=sparse.csr_matrix(support),
        obs=pd.DataFrame({"cell_type": labels}, index=[f"r{i}" for i in range(len(labels))]),
        var=pd.DataFrame(index=genes),
    )
    # The query has shuffled genes, two extra genes and lacks one reference gene.
    order = np.random.default_rng(1).permutation(support.shape[1] - 1)
    query_genes = np.concatenate([genes[:-1][order], ["extra1", "extra2"]])
    query_values = np.concatenate(
        [query[:, :-1][:, order], np.ones((len(query), 2), np.float32)], axis=1
    )
    target = anndata.AnnData(
        X=query_values,
        obs=pd.DataFrame(index=[f"q{i}" for i in range(len(query))]),
        var=pd.DataFrame(index=query_genes),
    )
    predicted, probabilities = annotate(reference, target, "cell_type", model=model)
    expected = CellPFNClassifier(model).fit(support[:, :-1], labels).predict_proba(query[:, :-1])
    assert np.array_equal(probabilities.to_numpy(), expected)
    assert list(probabilities.columns) == ["B cell", "NK", "T cell"]
    assert list(predicted.index) == list(target.obs_names)
    assert list(predicted) == list(probabilities.columns[expected.argmax(axis=1)])

    # ``layer`` reads .layers[layer] in both objects instead of .X.
    reference.layers["counts"], target.layers["counts"] = reference.X.copy(), target.X.copy()
    reference.X, target.X = reference.X * 0.5, target.X * 0.5
    _, from_layer = annotate(reference, target, "cell_type", layer="counts", model=model)
    assert np.array_equal(from_layer.to_numpy(), expected)
