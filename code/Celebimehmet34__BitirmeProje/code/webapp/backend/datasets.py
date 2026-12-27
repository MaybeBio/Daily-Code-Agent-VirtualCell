"""Dataset registry: uploaded files, metadata inspection and cell representations."""

import json
import re
import shutil
import threading
import time
import uuid
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .config import BUILTIN_DATASETS, DATASETS_DIR

_lock = threading.RLock()

LABEL_CANDIDATES = ["cell_type", "celltype", "CellType", "cell_types", "cell_label", "labels", "annotation", "cell_ontology_class", "louvain", "leiden"]
BATCH_CANDIDATES = ["batch", "donor_id", "donor", "replicate", "tech", "sample", "sample_id", "patient", "individual", "dataset"]
CONDITION_CANDIDATES = ["condition", "label", "stim", "treatment", "disease", "smoking", "status", "group"]


def slugify(text: str) -> str:
    s = re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_").lower()
    return s or "rep"


# ---------------------------------------------------------------- meta storage

def dataset_dir(ds_id: str) -> Path:
    if not re.fullmatch(r"[a-z0-9_]+", ds_id):
        raise ValueError("Geçersiz veri seti kimliği")
    return DATASETS_DIR / ds_id


def load_meta(ds_id: str) -> dict:
    path = dataset_dir(ds_id) / "meta.json"
    if not path.exists():
        raise FileNotFoundError(f"Veri seti bulunamadı: {ds_id}")
    with _lock:
        return json.loads(path.read_text(encoding="utf-8"))


def save_meta(meta: dict):
    path = dataset_dir(meta["id"]) / "meta.json"
    with _lock:
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(meta, indent=2, ensure_ascii=False, default=_json_default), encoding="utf-8")
        tmp.replace(path)


def update_meta(ds_id: str, fn):
    with _lock:
        meta = load_meta(ds_id)
        fn(meta)
        save_meta(meta)
        return meta


def _json_default(obj):
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    raise TypeError(type(obj))


def list_datasets() -> list[dict]:
    out = []
    for d in sorted(DATASETS_DIR.iterdir()) if DATASETS_DIR.exists() else []:
        if (d / "meta.json").exists():
            try:
                out.append(public_meta(load_meta(d.name)))
            except Exception:  # noqa: BLE001 - skip broken folders
                continue
    return sorted(out, key=lambda m: m.get("created", 0), reverse=True)


def public_meta(meta: dict) -> dict:
    """Meta without heavy fields, for list views."""
    m = dict(meta)
    m["n_results"] = len(meta.get("results", []))
    m["n_representations"] = len(meta.get("representations", {}))
    return m


def delete_dataset(ds_id: str):
    d = dataset_dir(ds_id)
    if d.exists():
        shutil.rmtree(d)


# ---------------------------------------------------------------- inspection

def _is_integer_counts(matrix, max_values: int = 200_000) -> tuple[bool, bool]:
    """Return (non_negative, integer_valued) using a sample of stored values."""
    if matrix is None:
        return False, False
    if sparse.issparse(matrix):
        vals = matrix.data[:max_values]
    else:
        arr = np.asarray(matrix)
        vals = arr.ravel()[:max_values]
    if vals.size == 0:
        return True, True
    vals = np.asarray(vals, dtype=np.float64)
    return bool(np.min(vals) >= 0), bool(np.allclose(vals, np.round(vals)))


def detect_count_sources(adata: ad.AnnData) -> list[dict]:
    sources = []
    nn, integer = _is_integer_counts(adata.X)
    sources.append({"key": "X", "label": "adata.X", "nonneg": nn, "integer": integer})
    for layer in adata.layers.keys():
        nn, integer = _is_integer_counts(adata.layers[layer])
        sources.append({"key": f"layer:{layer}", "label": f"adata.layers['{layer}']", "nonneg": nn, "integer": integer})
    if adata.raw is not None:
        nn, integer = _is_integer_counts(adata.raw.X)
        sources.append({"key": "raw", "label": "adata.raw.X", "nonneg": nn, "integer": integer})
    return sources


def suggest_count_source(sources: list[dict]) -> str:
    for s in sources:
        if s["nonneg"] and s["integer"]:
            return s["key"]
    return "X"


def describe_obs(obs: pd.DataFrame) -> list[dict]:
    cols = []
    for name in obs.columns:
        series = obs[name]
        try:
            n_unique = int(series.nunique(dropna=True))
        except TypeError:
            continue
        top = series.astype(str).value_counts().head(12)
        cols.append({
            "name": str(name),
            "dtype": str(series.dtype),
            "n_unique": n_unique,
            "n_missing": int(series.isna().sum()),
            "top_values": [{"value": str(k), "count": int(v)} for k, v in top.items()],
            "categorical_like": 1 < n_unique <= max(200, 0),
        })
    return cols


def _pick(candidates, cols: list[dict], max_unique: int):
    by_name = {c["name"]: c for c in cols}
    lower = {c["name"].lower(): c for c in cols}
    for cand in candidates:
        c = by_name.get(cand) or lower.get(cand.lower())
        if c and 1 < c["n_unique"] <= max_unique:
            return c["name"]
    return None


def describe_var(adata: ad.AnnData) -> dict:
    names = adata.var_names.astype(str)
    ensg_frac = float(np.mean([n.startswith("ENS") for n in names[:5000]])) if len(names) else 0.0
    return {
        "n_vars": int(adata.n_vars),
        "var_columns": [str(c) for c in adata.var.columns],
        "examples": names[:8].tolist(),
        "var_names_are_ensembl": ensg_frac > 0.5,
        "var_names_unique": bool(adata.var_names.is_unique),
    }


def inspect_file(path: Path) -> dict:
    adata = ad.read_h5ad(path, backed="r")
    try:
        obs = adata.obs.copy()
        # Backed mode keeps X on disk; load a small slice for the counts check.
        n_check = min(adata.n_obs, 300)
        small = adata[:n_check].to_memory()
    finally:
        try:
            adata.file.close()
        except Exception:  # noqa: BLE001
            pass
    sources = detect_count_sources(small)
    cols = describe_obs(obs)
    return {
        "n_obs": int(small.n_obs if n_check == 0 else obs.shape[0]),
        "n_vars": int(small.n_vars),
        "obs_columns": cols,
        "var": describe_var(small),
        "count_sources": sources,
        "suggested": {
            "label_key": _pick(LABEL_CANDIDATES, cols, 300),
            "batch_key": _pick(BATCH_CANDIDATES, cols, 500),
            "condition_key": _pick(CONDITION_CANDIDATES, cols, 20),
            "count_source": suggest_count_source(sources),
        },
        "obsm_keys": [str(k) for k in small.obsm.keys()],
    }


# ---------------------------------------------------------------- creation

def _new_meta(name: str, source: str, input_path: Path, ds_id: str) -> dict:
    return {
        "id": ds_id,
        "name": name,
        "source": source,
        "created": time.time(),
        "input_path": str(input_path),
        "status": "uploaded",
        "inspect": None,
        "config": None,
        "prep": None,
        "representations": {},
        "fm_status": {},
        "results": [],
    }


def create_from_upload(name: str, src_path: Path) -> dict:
    ds_id = time.strftime("%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:4]
    d = dataset_dir(ds_id)
    d.mkdir(parents=True)
    target = d / "input.h5ad"
    shutil.move(str(src_path), target)
    meta = _new_meta(name or "Yüklenen veri", "upload", target, ds_id)
    try:
        meta["inspect"] = inspect_file(target)
    except Exception as exc:
        shutil.rmtree(d, ignore_errors=True)
        raise ValueError(f"Dosya AnnData (.h5ad) olarak okunamadı: {exc}") from exc
    save_meta(meta)
    return meta


def create_builtin(key: str) -> dict:
    spec = BUILTIN_DATASETS[key]
    if not spec["file"].exists():
        raise FileNotFoundError(f"Örnek veri dosyası yok: {spec['file']}")
    ds_id = f"builtin_{key}"
    d = dataset_dir(ds_id)
    if (d / "meta.json").exists():
        return load_meta(ds_id)
    d.mkdir(parents=True, exist_ok=True)
    meta = _new_meta(spec["name"], "builtin", spec["file"], ds_id)
    meta["builtin_key"] = key
    meta["description"] = spec["description"]
    meta["inspect"] = inspect_file(spec["file"])
    meta["inspect"]["suggested"].update({
        "label_key": spec["label_key"],
        "batch_key": spec["batch_key"],
        "condition_key": spec["condition_key"],
    })
    save_meta(meta)
    return meta


# ---------------------------------------------------------------- representations

def rep_path(ds_id: str, name: str) -> Path:
    return dataset_dir(ds_id) / "reps" / f"{slugify(name)}.npy"


def register_representation(ds_id: str, name: str, matrix: np.ndarray, kind: str, source: str, extra: dict | None = None):
    matrix = np.asarray(matrix, dtype=np.float32)
    if not np.isfinite(matrix).all():
        raise ValueError(f"{name}: sonlu olmayan (NaN/inf) değerler içeriyor")
    path = rep_path(ds_id, name)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, matrix)

    def fn(meta):
        meta["representations"][name] = {
            "kind": kind,  # baseline | harmony | foundation | user
            "file": path.name,
            "dim": int(matrix.shape[1]),
            "source": source,
            "created": time.time(),
            **(extra or {}),
        }

    update_meta(ds_id, fn)


def load_representation(ds_id: str, name: str) -> np.ndarray:
    meta = load_meta(ds_id)
    info = meta["representations"].get(name)
    if not info:
        raise KeyError(f"Temsil bulunamadı: {name}")
    return np.load(dataset_dir(ds_id) / "reps" / info["file"])


def remove_representation(ds_id: str, name: str):
    def fn(meta):
        info = meta["representations"].pop(name, None)
        if info:
            p = dataset_dir(ds_id) / "reps" / info["file"]
            if p.exists():
                p.unlink()

    update_meta(ds_id, fn)


def read_embedding_file(path: Path, cell_ids: pd.Index, obsm_key: str | None = None) -> dict[str, np.ndarray]:
    """Read user-provided embeddings and align them to the prepared cell order.

    Supports .h5ad (matched by obs_names; X or an obsm key), .csv/.tsv (first
    column = cell id) and .npy (rows already in prepared order).
    Returns {suffix: matrix}; scBERT-style files with extra obsm variants give
    several matrices.
    """
    suffix = path.suffix.lower()
    if suffix == ".h5ad":
        emb = ad.read_h5ad(path)
        names = pd.Index(emb.obs_names.astype(str))
        missing = cell_ids.difference(names)
        if len(missing):
            raise ValueError(f"Embedding dosyasında {len(missing)} hücre eksik (ör. {list(missing[:3])}). Hücre kimlikleri hazırlanan veriyle eşleşmeli.")
        pos = names.get_indexer(cell_ids)
        out = {}
        if obsm_key:
            if obsm_key not in emb.obsm:
                raise ValueError(f"obsm anahtarı yok: {obsm_key}")
            out[""] = np.asarray(emb.obsm[obsm_key], dtype=np.float32)[pos]
        else:
            x = emb.X.toarray() if sparse.issparse(emb.X) else np.asarray(emb.X)
            out[""] = x.astype(np.float32)[pos]
            for key in ("X_scbert_mean_detected", "X_scbert_max"):
                if key in emb.obsm:
                    out[key] = np.asarray(emb.obsm[key], dtype=np.float32)[pos]
        return out
    if suffix in (".csv", ".tsv", ".txt"):
        sep = "\t" if suffix in (".tsv", ".txt") else ","
        df = pd.read_csv(path, sep=sep, index_col=0)
        df.index = df.index.astype(str)
        missing = cell_ids.difference(df.index)
        if len(missing):
            raise ValueError(f"CSV dosyasında {len(missing)} hücre eksik. İlk sütun hücre kimliği olmalı.")
        return {"": df.loc[cell_ids].to_numpy(dtype=np.float32)}
    if suffix == ".npy":
        arr = np.load(path)
        if arr.ndim != 2 or arr.shape[0] != len(cell_ids):
            raise ValueError(f".npy satır sayısı ({arr.shape[0] if arr.ndim else '?'}) hazırlanan hücre sayısına ({len(cell_ids)}) eşit olmalı.")
        return {"": arr.astype(np.float32)}
    raise ValueError("Desteklenen biçimler: .h5ad, .csv, .tsv, .npy")


# ---------------------------------------------------------------- results

def add_result(ds_id: str, analysis: str, title: str, params: dict, payload: dict) -> dict:
    rid = time.strftime("%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:4]
    d = dataset_dir(ds_id) / "results"
    d.mkdir(parents=True, exist_ok=True)
    record = {
        "id": rid,
        "analysis": analysis,
        "title": title,
        "created": time.time(),
        "params": params,
    }
    (d / f"{rid}.json").write_text(
        json.dumps({**record, "data": payload}, indent=2, ensure_ascii=False, default=_json_default),
        encoding="utf-8",
    )
    update_meta(ds_id, lambda meta: meta["results"].append(record))
    return record


def load_result(ds_id: str, rid: str) -> dict:
    if not re.fullmatch(r"[0-9a-z_]+", rid):
        raise ValueError("Geçersiz sonuç kimliği")
    p = dataset_dir(ds_id) / "results" / f"{rid}.json"
    if not p.exists():
        raise FileNotFoundError(rid)
    return json.loads(p.read_text(encoding="utf-8"))


def delete_result(ds_id: str, rid: str):
    p = dataset_dir(ds_id) / "results" / f"{rid}.json"
    if p.exists():
        p.unlink()
    update_meta(ds_id, lambda meta: meta.__setitem__("results", [r for r in meta["results"] if r["id"] != rid]))
