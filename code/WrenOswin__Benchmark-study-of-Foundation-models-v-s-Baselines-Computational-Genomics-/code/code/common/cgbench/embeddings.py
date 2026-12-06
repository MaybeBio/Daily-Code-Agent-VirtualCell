"""Embedding storage: one HDF5 file per (model, dataset).

Layout of ``Embeddings/<model>/<dataset>.h5``::

    /obs_names            (n_cells,)            cell IDs, same order as the dataset
    /final                (n_cells, d)  float32 the model's standard cell embedding
    /done                 (n_cells,)    uint8   1 = row written (lets long runs resume)
    /probe/indices        (n_probe,)    int64   rows (into /final) that have layer embeddings
    /probe/layers/<name>  (n_probe, d_l) float16 per-layer cell embeddings (foundation models)
    attrs: model, dataset, created, finished, info (JSON: checkpoint, pooling, gene overlap, ...)

Read it back with ``read_embeddings(model, dataset)``.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import h5py
import numpy as np

from .config import embeddings_dir


def embedding_path(model: str, dataset: str) -> Path:
    p = embeddings_dir() / model / f"{dataset}.h5"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


class EmbeddingWriter:
    """Resumable writer. Use as a context manager.

    >>> with EmbeddingWriter("scgpt", "hao-pbmc", obs_names, dim=512,
    ...                      probe_idx=probe, layer_dims={"L01": 512}) as w:
    ...     for rows in w.pending_chunks(4096):
    ...         final, layers = embed(rows)
    ...         w.write(rows, final, layers)
    """

    def __init__(self, model: str, dataset: str, obs_names, dim: int,
                 probe_idx: np.ndarray | None = None, layer_dims: dict[str, int] | None = None,
                 info: dict | None = None, overwrite: bool = False):
        self.path = embedding_path(model, dataset)
        self.n = len(obs_names)
        self.layer_dims = dict(layer_dims or {})
        self.probe_idx = np.asarray(probe_idx if probe_idx is not None else [], dtype=np.int64)
        if not self.layer_dims:
            self.probe_idx = np.zeros(0, dtype=np.int64)
        self._probe_pos = {int(c): i for i, c in enumerate(self.probe_idx)}
        if overwrite and self.path.exists():
            self.path.unlink()
        fresh = not self.path.exists()
        self.f = h5py.File(self.path, "a")
        if not fresh and not self._compatible(dim, obs_names):
            print(f"{self.path.name}: existing file has a different shape/layers -> starting over")
            self.f.close()
            self.path.unlink()
            self.f = h5py.File(self.path, "a")
            fresh = True
        if fresh:
            self._init(model, dataset, obs_names, dim, info or {})
        elif info:
            self.f.attrs["info"] = json.dumps(info, default=str)

    # -- setup -----------------------------------------------------------------------
    def _init(self, model, dataset, obs_names, dim, info):
        f = self.f
        f.attrs.update(model=model, dataset=dataset, created=time.strftime("%Y-%m-%d %H:%M:%S"),
                       finished=False, info=json.dumps(info, default=str))
        f.create_dataset("obs_names", data=np.asarray(obs_names, dtype=object),
                         dtype=h5py.string_dtype())
        chunk = (min(self.n, 4096), dim)
        f.create_dataset("final", shape=(self.n, dim), dtype="float32", chunks=chunk,
                         fillvalue=np.nan)
        f.create_dataset("done", shape=(self.n,), dtype="uint8", fillvalue=0)
        g = f.create_group("probe")
        g.create_dataset("indices", data=self.probe_idx)
        lg = g.create_group("layers")
        npb = max(len(self.probe_idx), 1)
        for name, d in self.layer_dims.items():
            lg.create_dataset(name, shape=(len(self.probe_idx), d), dtype="float16",
                              chunks=(min(npb, 2048), d), fillvalue=np.nan)
        lg.attrs["order"] = json.dumps(list(self.layer_dims))

    def _compatible(self, dim, obs_names) -> bool:
        f = self.f
        try:
            if f["final"].shape != (self.n, dim):
                return False
            if not np.array_equal(f["probe/indices"][:], self.probe_idx):
                return False
            have = {k: f["probe/layers"][k].shape[1] for k in f["probe/layers"]}
            if have != self.layer_dims:
                return False
            names = f["obs_names"].asstr()[: min(5, self.n)]
            return list(names) == [str(x) for x in list(obs_names)[: min(5, self.n)]]
        except KeyError:
            return False

    # -- progress --------------------------------------------------------------------
    @property
    def done_mask(self) -> np.ndarray:
        return self.f["done"][:].astype(bool)

    def is_complete(self) -> bool:
        return bool(self.done_mask.all())

    def pending_chunks(self, chunk_size: int):
        """Yield arrays of row indices (in order) that still need to be computed."""
        done = self.done_mask
        for start in range(0, self.n, chunk_size):
            rows = np.arange(start, min(start + chunk_size, self.n))
            rows = rows[~done[rows]]
            if rows.size:
                yield rows

    def pending_count(self) -> int:
        return int((~self.done_mask).sum())

    # -- writing ---------------------------------------------------------------------
    def write(self, rows, final: np.ndarray, layers: dict[str, np.ndarray] | None = None):
        rows = np.asarray(rows, dtype=np.int64)
        final = np.asarray(final, dtype=np.float32)
        assert final.shape[0] == rows.size, (final.shape, rows.size)
        order = np.argsort(rows)
        rows, final = rows[order], final[order]
        if rows.size and np.all(np.diff(rows) == 1):
            self.f["final"][rows[0]: rows[-1] + 1] = final
        else:
            self.f["final"][rows] = final
        if layers and self.layer_dims:
            sel = [(i, self._probe_pos[int(r)]) for i, r in enumerate(rows) if int(r) in self._probe_pos]
            if sel:
                src = np.array([s for s, _ in sel])
                dst = np.array([d for _, d in sel])
                for name, arr in layers.items():
                    arr = np.asarray(arr)[order][src].astype(np.float16)
                    self.f["probe/layers"][name][dst] = arr
        self.f["done"][rows] = 1
        self.f.flush()

    def write_all(self, final: np.ndarray, layers: dict[str, np.ndarray] | None = None):
        self.write(np.arange(self.n), final, layers)

    def close(self):
        if self.f:
            self.f.attrs["finished"] = bool(self.is_complete())
            self.f.attrs["updated"] = time.strftime("%Y-%m-%d %H:%M:%S")
            self.f.close()
            self.f = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def read_embeddings(model: str, dataset: str, layers: bool = False):
    """Return dict(final=..., obs_names=..., probe_indices=..., layers={name: array}, info=...)."""
    with h5py.File(embedding_path(model, dataset), "r") as f:
        out = {"final": f["final"][:], "obs_names": f["obs_names"].asstr()[:],
               "probe_indices": f["probe/indices"][:], "info": json.loads(f.attrs.get("info", "{}")),
               "finished": bool(f.attrs.get("finished", False))}
        order = json.loads(f["probe/layers"].attrs.get("order", "[]"))
        out["layer_names"] = order
        if layers:
            out["layers"] = {k: f["probe/layers"][k][:] for k in order}
    return out


def report(model: str, datasets) -> None:
    for d in datasets:
        p = embedding_path(model, d)
        if not p.exists():
            print(f"{d:18s} missing")
            continue
        with h5py.File(p, "r") as f:
            done = f["done"][:].astype(bool)
            nl = len(f["probe/layers"])
            print(f"{d:18s} {done.sum():>9,}/{done.size:<9,} cells  dim={f['final'].shape[1]:<5d} "
                  f"layers={nl:<3d} probe={len(f['probe/indices']):,}  "
                  f"{'complete' if done.all() else 'INCOMPLETE'}")
