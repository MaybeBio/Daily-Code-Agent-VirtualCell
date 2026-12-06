"""Reference / query splits shared by every task, saved to ``data/splits/<dataset>/``.

Batch-held-out splits (label transfer, novelty):

* ``hao-pbmc``          the dataset's own donor split: reference = train + val donors
                        (P1, P3, P4, P5, P6, P8), query = test donors (P2, P7)
* ``heart-atlas``       held-out donors: for each seed, donors are drawn at random until the query
                        holds >= 20 % of the cells (3 seeds)
* ``immune-all-human``  leave one study out (10X, Freytag, Oetjen, Sun, Villani)

Random splits (the within-technology reference of the nuclei / cells ablation, layer probing):
stratified by cell type.

Each split is stored as two index files (``<split>_ref.npy`` / ``<split>_query.npy``, rows into the
embedding files) so every model is scored on exactly the same cells.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .config import CODE_DIR


@dataclass
class Split:
    dataset: str
    name: str            # e.g. "donor", "donors_seed0", "study=Oetjen", "random_seed0"
    kind: str            # "batch-held-out" | "random"
    ref: np.ndarray      # row indices
    query: np.ndarray
    val: np.ndarray | None = None   # optional (random 3-way splits)
    held_out: str = ""   # what the query holds out (donors / study), for reporting


def splits_dir(dataset: str):
    """``data/splits/<dataset>/``, emptied if the dataset's cells changed (fingerprint in
    ``Embeddings/_meta/<dataset>/dataset.json``)."""
    import json

    from .config import embeddings_dir

    d = CODE_DIR / "data" / "splits" / dataset
    d.mkdir(parents=True, exist_ok=True)
    fp = json.loads((embeddings_dir() / "_meta" / dataset / "dataset.json").read_text())["cells_sha1"]
    stamp = d / "cells_sha1.txt"
    if stamp.exists() and stamp.read_text().strip() != fp:
        for f in d.glob("*.npy"):
            f.unlink()
    stamp.write_text(fp)
    return d


def _cached(dataset: str, name: str, make, n_obs: int):
    """Splits are always made on the full dataset (``obs`` from Embeddings/_meta); quick test runs
    restrict them afterwards with ``restrict()``."""
    d = splits_dir(dataset)
    files = {p: d / f"{name}_{p}.npy" for p in ("ref", "query", "val")}
    if files["ref"].exists() and files["query"].exists():
        return {p: np.load(f) for p, f in files.items() if f.exists()}
    parts = make()
    for p, idx in parts.items():
        if idx is not None:
            np.save(files[p], np.sort(np.asarray(idx, dtype=np.int64)))
    return {p: np.sort(np.asarray(v, dtype=np.int64)) for p, v in parts.items() if v is not None}


def batch_held_out(dataset: str, obs: pd.DataFrame, n_seeds: int = 3,
                   query_frac: float = 0.2) -> list[Split]:
    n = len(obs)
    rows = np.arange(n)
    out = []
    if dataset == "hao-pbmc":
        def make():
            return {"ref": rows[obs["split"].isin(["train", "val"]).to_numpy()],
                    "query": rows[(obs["split"] == "test").to_numpy()]}
        p = _cached(dataset, "donor", make, n)
        q_donors = ",".join(sorted(obs["donor"].iloc[p["query"]].unique()))
        out.append(Split(dataset, "donor", "batch-held-out", p["ref"], p["query"], held_out=q_donors))
    elif dataset == "heart-atlas":
        donors = obs["DonorID"].astype(str)
        counts = donors.value_counts()
        for seed in range(n_seeds):
            def make(seed=seed):
                order = np.random.default_rng(seed).permutation(counts.index.to_numpy())
                chosen, total = [], 0
                for d in order:
                    chosen.append(d)
                    total += counts[d]
                    if total >= query_frac * n:
                        break
                q = donors.isin(chosen).to_numpy()
                return {"ref": rows[~q], "query": rows[q]}
            p = _cached(dataset, f"donors_seed{seed}", make, n)
            q_donors = ",".join(sorted(donors.iloc[p["query"]].unique()))
            out.append(Split(dataset, f"donors_seed{seed}", "batch-held-out", p["ref"], p["query"],
                             held_out=q_donors))
    elif dataset == "immune-all-human":
        for study in sorted(obs["study"].astype(str).unique()):
            def make(study=study):
                q = (obs["study"].astype(str) == study).to_numpy()
                return {"ref": rows[~q], "query": rows[q]}
            p = _cached(dataset, f"study={study}", make, n)
            out.append(Split(dataset, f"study={study}", "batch-held-out", p["ref"], p["query"],
                             held_out=study))
    else:
        raise KeyError(f"no batch-held-out split defined for {dataset}")
    return out


def random_split(dataset: str, obs: pd.DataFrame, seed: int = 0, test_frac: float = 0.2,
                 val_frac: float = 0.0, rows: np.ndarray | None = None, tag: str = "random",
                 label_col: str = "cgb_label") -> Split:
    """Stratified random split of ``rows`` (default: all cells). With ``val_frac`` > 0 the
    reference is split again into train (``ref``) and ``val``."""
    from sklearn.model_selection import train_test_split

    rows = np.arange(len(obs)) if rows is None else np.asarray(rows)
    y = obs[label_col].astype(str).to_numpy()[rows]
    name = f"{tag}_seed{seed}"

    def strat(idx, yy, frac, s):
        # classes with < 2 cells cannot be stratified -> keep them in the first part
        vc = pd.Series(yy).value_counts()
        ok = np.isin(yy, vc.index[vc >= 2])
        a, b = train_test_split(idx[ok], test_size=frac, random_state=s, stratify=yy[ok])
        return np.concatenate([a, idx[~ok]]), b

    def make():
        ref, query = strat(rows, y, test_frac, seed)
        val = None
        if val_frac > 0:
            yr = obs[label_col].astype(str).to_numpy()[ref]
            ref, val = strat(ref, yr, val_frac / (1 - test_frac), seed)
        return {"ref": ref, "query": query, "val": val}

    p = _cached(dataset, name, make, len(obs))
    return Split(dataset, name, "random", p["ref"], p["query"], p.get("val"))


def restrict(split: Split, rows: np.ndarray) -> Split:
    """Keep only the given rows (quick test runs on a subsample)."""
    keep = lambda a: None if a is None else a[np.isin(a, rows)]  # noqa: E731
    return Split(split.dataset, split.name, split.kind, keep(split.ref), keep(split.query),
                 keep(split.val), split.held_out)


def subsample(obs: pd.DataFrame, max_cells: int, seed: int = 0) -> np.ndarray:
    """Rows of a stratified (cell type x batch) random subset, for quick test runs."""
    if not max_cells or max_cells >= len(obs):
        return np.arange(len(obs))
    rng = np.random.default_rng(seed)
    strata = (obs["cgb_label"].astype(str) + "|" + obs["cgb_batch"].astype(str)).to_numpy()
    keep = []
    frac = max_cells / len(obs)
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        k = max(1, int(round(len(idx) * frac)))
        keep.append(rng.choice(idx, size=min(k, len(idx)), replace=False))
    return np.sort(np.concatenate(keep))
