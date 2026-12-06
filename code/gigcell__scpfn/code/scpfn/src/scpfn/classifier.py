"""Few-shot cell classification with a pretrained CellPFN (scikit-learn style)."""

from __future__ import annotations

from contextlib import nullcontext
from pathlib import Path
from typing import Any

import numpy as np
import torch

from .model import CellPFN, load_checkpoint

OBSERVATION_MODES = ("auto", "count", "processed")


def _is_sparse(values: Any) -> bool:
    try:
        from scipy import sparse
    except ImportError:  # scipy is optional
        return False
    return bool(sparse.issparse(values))


def _rows(values: Any) -> Any:
    """Make ``values`` row-sliceable without densifying it."""

    if isinstance(values, torch.Tensor):
        values = values.detach()
        if values.layout == torch.strided:
            return values
        from scipy import sparse

        csr = values.to(device="cpu", dtype=torch.float32).to_sparse_csr()
        return sparse.csr_matrix(
            (csr.values().numpy(), csr.col_indices().numpy(), csr.crow_indices().numpy()),
            shape=tuple(csr.shape),
        )
    if _is_sparse(values):
        return values.tocsr()
    if hasattr(values, "to_numpy"):  # pandas
        return values.to_numpy()
    if not hasattr(values, "shape"):
        return np.asarray(values)
    return values


def _dense_float32(values: Any) -> np.ndarray:
    """Dense, C-contiguous float32 matrix; must be finite and nonnegative."""

    if isinstance(values, torch.Tensor):
        values = values.to(device="cpu", dtype=torch.float32).numpy()
    dense = values.toarray() if _is_sparse(values) else np.asarray(values)
    result = np.ascontiguousarray(dense, dtype=np.float32)
    if result.ndim != 2 or not result.size:
        raise ValueError("expression matrix must be nonempty and two-dimensional")
    if not np.isfinite(result).all() or np.any(result < 0):
        raise ValueError("expression matrix must be finite and nonnegative")
    return result


def _is_integer_valued(values: np.ndarray) -> bool:
    return bool(np.all(values == np.floor(values)))


def probabilities_from_logits(logits: np.ndarray) -> np.ndarray:
    """Row-wise stable softmax in float64 (as in the paper's evaluation)."""

    values = np.asarray(logits, dtype=np.float64)
    shifted = values - values.max(axis=1, keepdims=True)
    exp_values = np.exp(shifted)
    return exp_values / exp_values.sum(axis=1, keepdims=True)


class CellPFNClassifier:
    """Classify query cells from a labelled support set with one CellPFN forward pass.

    ``observation_mode`` is ``"count"`` for raw UMI counts, ``"processed"`` for
    log1p-CP10K values, or ``"auto"`` (count if every support value is a nonnegative
    integer).  Queries are scored independently in batches of ``query_batch_size``; on
    CUDA the model runs under bf16 autocast, as in the paper's evaluation.
    """

    def __init__(
        self,
        model: CellPFN,
        *,
        device: str | torch.device | None = None,
        observation_mode: str = "auto",
        query_batch_size: int = 32,
    ) -> None:
        if observation_mode not in OBSERVATION_MODES:
            raise ValueError(f"observation_mode must be one of {OBSERVATION_MODES}")
        if int(query_batch_size) < 1:
            raise ValueError("query_batch_size must be positive")
        self.device = (
            torch.device(device) if device is not None else next(model.parameters()).device
        )
        self.model = model.to(self.device).eval()
        self.observation_mode = observation_mode
        self.query_batch_size = int(query_batch_size)

    @classmethod
    def from_pretrained(
        cls, path: str | Path, device: str | torch.device | None = None, **kwargs: Any
    ) -> CellPFNClassifier:
        """Load a ``.safetensors`` release or a training ``.pt`` checkpoint."""

        if device is None:
            device = "cuda" if torch.cuda.is_available() else "cpu"
        return cls(load_checkpoint(path, device=device), device=device, **kwargs)

    def _context(self) -> Any:
        if self.device.type == "cuda":
            return torch.autocast(device_type="cuda", dtype=torch.bfloat16)
        return nullcontext()

    def fit(self, X_support: Any, y_support: Any) -> CellPFNClassifier:
        """Fit the support set once; labels may be arbitrary (sorted into ``classes_``)."""

        labels = (
            y_support.detach().cpu().numpy()
            if isinstance(y_support, torch.Tensor)
            else np.asarray(y_support)
        )
        if labels.ndim != 1:
            raise ValueError("y_support must be one-dimensional")
        classes, encoded = np.unique(labels, return_inverse=True)
        if len(classes) < 2:
            raise ValueError("the support set needs at least two classes")
        support = _dense_float32(_rows(X_support))
        if support.shape[0] != len(encoded):
            raise ValueError("X_support and y_support have different numbers of rows")
        mode = self.observation_mode
        if mode == "auto":
            mode = "count" if _is_integer_valued(support) else "processed"
        targets = np.asarray(encoded, dtype=np.int64).reshape(-1)
        with torch.inference_mode(), self._context():
            self.state_ = self.model.fit_support(
                torch.as_tensor(support, device=self.device),
                torch.as_tensor(targets, device=self.device),
                torch.as_tensor(np.arange(len(classes), dtype=np.int64), device=self.device),
                observation_mode=mode,
            )
        self.classes_ = classes
        self.observation_mode_ = mode
        self.n_features_in_ = int(support.shape[1])
        return self

    def decision_function(self, X_query: Any) -> np.ndarray:
        """Direct logits ``[queries, classes]`` as float32."""

        if not hasattr(self, "state_"):
            raise RuntimeError("call fit before predicting")
        query = _rows(X_query)
        row_count = int(query.shape[0])
        if row_count < 1:
            raise ValueError("X_query has no rows")
        pieces: list[np.ndarray] = []
        for start in range(0, row_count, self.query_batch_size):
            values = _dense_float32(query[start : min(start + self.query_batch_size, row_count)])
            if values.shape[1] != self.n_features_in_:
                raise ValueError(
                    f"X_query has {values.shape[1]} genes; the support has {self.n_features_in_}"
                )
            if (
                self.observation_mode == "auto"
                and self.observation_mode_ == "count"
                and not _is_integer_valued(values)
            ):
                raise ValueError(
                    "the support looked like counts but the query does not; "
                    "pass observation_mode explicitly"
                )
            with torch.inference_mode(), self._context():
                logits, _ = self.model.score_inductive(
                    self.state_,
                    torch.as_tensor(values, device=self.device),
                    observation_mode=self.observation_mode_,
                )
            pieces.append(np.asarray(logits.detach().float().cpu(), dtype=np.float32))
        result = np.ascontiguousarray(np.concatenate(pieces, axis=0), dtype=np.float32)
        if not np.isfinite(result).all():
            raise RuntimeError("CellPFN produced non-finite logits")
        return result

    def predict_proba(self, X_query: Any) -> np.ndarray:
        """Class probabilities ``[queries, classes]`` (float64, columns follow ``classes_``)."""

        return probabilities_from_logits(self.decision_function(X_query))

    def predict(self, X_query: Any) -> np.ndarray:
        """Most probable class label per query."""

        probabilities = self.predict_proba(X_query)
        return self.classes_[probabilities.argmax(axis=1)]


def _matrix(adata: Any, layer: str | None) -> Any:
    return adata.X if layer is None else adata.layers[layer]


def annotate(
    reference: Any,
    query: Any,
    label_key: str,
    layer: str | None = None,
    *,
    model: str | Path | CellPFN | CellPFNClassifier,
    observation_mode: str = "auto",
    device: str | torch.device | None = None,
    query_batch_size: int = 32,
) -> tuple[Any, Any]:
    """Transfer ``reference.obs[label_key]`` to the cells of ``query`` (two AnnData objects).

    Genes are matched by ``var_names`` and kept in the reference's order; ``layer``
    selects ``.layers[layer]`` instead of ``.X`` in both objects.  ``model`` is a weight
    file, a ``CellPFN`` or a ``CellPFNClassifier`` (whose settings are then used).
    Returns the predicted labels (``pandas.Series``) and the class probabilities
    (``pandas.DataFrame``), both indexed by ``query.obs_names``.
    """

    import pandas as pd

    reference_genes = pd.Index(reference.var_names)
    query_genes = pd.Index(query.var_names)
    if not reference_genes.is_unique or not query_genes.is_unique:
        raise ValueError("var_names must be unique in both AnnData objects")
    shared = reference_genes.isin(query_genes)
    if not shared.any():
        raise ValueError("reference and query share no genes")
    reference_index = np.flatnonzero(shared)
    query_index = query_genes.get_indexer(reference_genes[shared])
    labels = reference.obs[label_key]
    if labels.isna().any():
        raise ValueError(f"reference.obs[{label_key!r}] has missing labels")

    if isinstance(model, CellPFNClassifier):
        classifier = model
    elif isinstance(model, CellPFN):
        classifier = CellPFNClassifier(
            model,
            device=device,
            observation_mode=observation_mode,
            query_batch_size=query_batch_size,
        )
    else:
        classifier = CellPFNClassifier.from_pretrained(
            model,
            device=device,
            observation_mode=observation_mode,
            query_batch_size=query_batch_size,
        )
    support = _rows(_matrix(reference, layer))[:, reference_index]
    queries = _rows(_matrix(query, layer))[:, query_index]
    classifier.fit(support, labels.to_numpy())
    probabilities = classifier.predict_proba(queries)
    index = pd.Index(query.obs_names)
    frame = pd.DataFrame(probabilities, index=index, columns=pd.Index(classifier.classes_))
    predicted = pd.Series(
        classifier.classes_[probabilities.argmax(axis=1)], index=index, name=label_key
    )
    return predicted, frame
