"""Shared helpers for the evaluation tasks in ``code/Tasks/``.

* which embeddings exist (``variants()``) and how they are grouped
* loading embeddings and cell metadata without touching the count matrices
* the derived foundation-model embeddings of the extended study:
  ``<fm>_pca50`` (PCA to 50 dims) and ``<fm>_pca50_harmony`` (the same PCs + Harmony)
* tidy result tables in ``code/Tasks/results/``

Every embedding variant is stored like any model output, in ``Embeddings/<variant>/<dataset>.h5``.
"""
from __future__ import annotations

import json
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .config import CODE_DIR, embeddings_dir, env
from .embeddings import EmbeddingWriter, embedding_path

FOUNDATION_MODELS = ["scimilarity", "scgpt", "geneformer", "uce", "transcriptformer", "tahoe_x1"]
BASELINES = ["hvg_pca", "hvg_pca_harmony", "scvi", "scdreamer"]
BATCH_AWARE_BASELINES = {"hvg_pca_harmony", "scvi", "scdreamer"}


@dataclass(frozen=True)
class Variant:
    name: str         # folder under Embeddings/
    model: str        # the model it comes from
    version: str      # "as-is" | "pca50" | "pca50+harmony"
    kind: str         # "foundation" | "baseline"
    uses_batch: bool  # was the batch label used to make it?

    @property
    def group(self) -> str:
        return "batch-corrected" if self.uses_batch else "no batch correction"


def variants(derived: bool = True, n_pcs: int = 50) -> list[Variant]:
    out = [Variant(b, b, "as-is", "baseline", b in BATCH_AWARE_BASELINES) for b in BASELINES]
    for fm in FOUNDATION_MODELS:
        out.append(Variant(fm, fm, "as-is", "foundation", False))
        if derived:
            out.append(Variant(f"{fm}_pca{n_pcs}", fm, f"pca{n_pcs}", "foundation", False))
            out.append(Variant(f"{fm}_pca{n_pcs}_harmony", fm, f"pca{n_pcs}+harmony", "foundation", True))
    return out


def variant(name: str) -> Variant:
    for v in variants():
        if v.name == name:
            return v
    raise KeyError(name)


def select_variants(spec: str | None, n_pcs: int = 50) -> list[Variant]:
    """``"core"`` = the 10 models as-is, ``"all"`` = core + the derived FM versions
    (``<fm>_pca50``, ``<fm>_pca50_harmony``), or a comma-separated list of variant names."""
    spec = (spec or "core").strip()
    if spec == "all":
        return variants(n_pcs=n_pcs)
    if spec == "core":
        return [v for v in variants(n_pcs=n_pcs) if v.version == "as-is"]
    return [variant(n.strip()) for n in spec.split(",") if n.strip()]


def eval_rows(obs: pd.DataFrame) -> np.ndarray:
    """All rows, or a stratified subsample of EVAL_MAX_CELLS cells for quick test runs."""
    from .config import env_int
    from .splits import subsample

    return subsample(obs, env_int("EVAL_MAX_CELLS", 0), seed=env_int("SEED", 0))


def layer_names(model: str, dataset: str) -> list[str]:
    with h5py.File(embedding_path(model, dataset), "r") as f:
        return json.loads(f["probe/layers"].attrs.get("order", "[]"))


def load_probe(model: str, dataset: str) -> np.ndarray:
    with h5py.File(embedding_path(model, dataset), "r") as f:
        return f["probe/indices"][:]


def load_layer(model: str, dataset: str, layer: str) -> np.ndarray:
    """One layer's probe-cell embeddings (rows follow ``load_probe``), as float32."""
    with h5py.File(embedding_path(model, dataset), "r") as f:
        return f["probe/layers"][layer][:].astype(np.float32)


# -- reading ------------------------------------------------------------------------
def is_complete(name: str, dataset: str) -> bool:
    """True if Embeddings/<name>/<dataset>.h5 exists, is not being written, and has every row."""
    p = embeddings_dir() / name / f"{dataset}.h5"
    if not p.exists():
        return False
    try:
        with h5py.File(p, "r") as f:
            return bool(f["done"][:].all())
    except (OSError, KeyError):  # locked by a running notebook, or half-written
        return False


def load_obs(dataset: str) -> pd.DataFrame:
    """Cell metadata (incl. cgb_batch / cgb_label) in embedding row order."""
    return pd.read_parquet(embeddings_dir() / "_meta" / dataset / "obs.parquet")


def dataset_info(dataset: str) -> dict:
    return json.loads((embeddings_dir() / "_meta" / dataset / "dataset.json").read_text())


def load_embedding(name: str, dataset: str, obs: pd.DataFrame | None = None) -> np.ndarray:
    """``/final`` as float32; checks that the rows are the same cells as the metadata."""
    with h5py.File(embedding_path(name, dataset), "r") as f:
        x = f["final"][:].astype(np.float32, copy=False)
        if obs is not None:
            names = f["obs_names"].asstr()[:]
            if len(names) != len(obs) or not np.array_equal(names, obs.index.to_numpy(dtype=str)):
                raise ValueError(f"{name}/{dataset}: cell order differs from Embeddings/_meta/{dataset}")
    if not np.isfinite(x).all():
        raise ValueError(f"{name}/{dataset}: embedding has non-finite values")
    return x


# -- derived FM embeddings (extended study) -------------------------------------------
def derive_fm_variants(fm: str, dataset: str, n_pcs: int = 50, harmony_max_iter: int = 20,
                       seed: int = 0, overwrite: bool = False) -> dict[str, str]:
    """Write ``<fm>_pca<n>`` and ``<fm>_pca<n>_harmony`` for one dataset.

    PCA: centred, unscaled, exact (covariance eigendecomposition). Harmony: harmonypy with the
    same call and settings as the ``hvg_pca_harmony`` baseline, on the dataset's batch key.
    Returns {variant: "written" | "exists" | "missing source"}.
    """
    from sklearn.decomposition import PCA

    pca_name, harm_name = f"{fm}_pca{n_pcs}", f"{fm}_pca{n_pcs}_harmony"
    status = {}
    if not is_complete(fm, dataset):
        return {pca_name: "missing source", harm_name: "missing source"}
    todo = [n for n in (pca_name, harm_name) if overwrite or not is_complete(n, dataset)]
    if not todo:
        return {pca_name: "exists", harm_name: "exists"}
    obs = load_obs(dataset)
    x = load_embedding(fm, dataset, obs)
    t0 = time.time()
    pca = PCA(n_components=min(n_pcs, x.shape[1]), svd_solver="covariance_eigh", random_state=seed)
    pcs = pca.fit_transform(x).astype(np.float32)
    base_info = {"source": fm, "n_pcs": pcs.shape[1], "source_dim": int(x.shape[1]),
                 "explained_variance": float(pca.explained_variance_ratio_.sum())}
    if pca_name in todo:
        with EmbeddingWriter(pca_name, dataset, obs.index, dim=pcs.shape[1], overwrite=True,
                             info={**base_info, "seconds": round(time.time() - t0, 1)}) as w:
            w.write_all(pcs)
        status[pca_name] = "written"
    else:
        status[pca_name] = "exists"
    if harm_name in todo:
        import logging

        import harmonypy

        logging.getLogger("harmonypy").setLevel(logging.WARNING)
        t1 = time.time()
        ho = harmonypy.run_harmony(pcs.astype(np.float64), obs[["cgb_batch"]], ["cgb_batch"],
                                   max_iter_harmony=harmony_max_iter, random_state=seed)
        z = np.asarray(ho.Z_corr)
        z = z.T if z.shape[0] != len(obs) else z
        info = {**base_info, "harmony_batch_key": dataset_info(dataset).get("batch_key"),
                "harmony_max_iter": harmony_max_iter, "seed": seed,
                "harmonypy": getattr(harmonypy, "__version__", "?"),
                "seconds": round(time.time() - t1, 1)}
        with EmbeddingWriter(harm_name, dataset, obs.index, dim=z.shape[1], overwrite=True,
                             info=info) as w:
            w.write_all(z.astype(np.float32))
        status[harm_name] = "written"
    else:
        status[harm_name] = "exists"
    return status


# -- results ---------------------------------------------------------------------------
def _dir(key: str, default: str) -> Path:
    p = Path(env(key, default))
    p = p if p.is_absolute() else CODE_DIR / p
    p.mkdir(parents=True, exist_ok=True)
    return p


def results_dir() -> Path:
    return _dir("RESULTS_DIR", "Tasks/results")


def figures_dir() -> Path:
    return _dir("FIGURES_DIR", "Tasks/figures")


def read_results(task: str) -> pd.DataFrame:
    p = results_dir() / f"{task}.csv"
    return pd.read_csv(p) if p.exists() else pd.DataFrame()


def append_results(task: str, rows: list[dict], replace_keys: tuple[str, ...] = ()) -> pd.DataFrame:
    """Append tidy rows to results/<task>.csv; rows matching on ``replace_keys`` are replaced."""
    new = pd.DataFrame(rows)
    old = read_results(task)
    if len(old) and replace_keys:
        key = lambda d: d[list(replace_keys)].astype(str).agg("|".join, axis=1)  # noqa: E731
        old = old[~key(old).isin(set(key(new)))]
    out = pd.concat([old, new], ignore_index=True)
    out.to_csv(results_dir() / f"{task}.csv", index=False)
    return out


def variant_columns(v: Variant) -> dict:
    d = asdict(v)
    d["variant"] = d.pop("name")
    d["group"] = v.group
    return d
