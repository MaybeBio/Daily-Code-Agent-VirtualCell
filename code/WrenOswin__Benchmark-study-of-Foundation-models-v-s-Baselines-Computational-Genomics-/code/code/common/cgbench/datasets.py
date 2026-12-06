"""The three benchmark datasets: download, load, and harmonise.

All three datasets are human. The species / mouse-gene handling below also supports a
mixed-species dataset (one with a ``species_key``); the benchmark does not use one.

``load(name)`` always returns an AnnData with

* ``X``                 raw integer counts, CSR float32
* ``var_names``         human gene symbols
* ``var['ensembl_id']`` human Ensembl gene IDs ('' if unmapped)
* ``var['mouse_symbol']`` / ``var['mouse_ensembl_id']``  (mixed-species datasets only)
* ``obs['cgb_batch']``, ``obs['cgb_label']``, ``obs['cgb_species']`` standardised keys
  (all original obs columns are kept as-is)

Cell order is never changed, so row ``i`` of every embedding file is the same cell.
"""
from __future__ import annotations

import json
import shutil
import urllib.request
import zipfile
from dataclasses import asdict, dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .config import data_dir, embeddings_dir, env_int, subsets_dir
from .genes import map_symbols


@dataclass(frozen=True)
class DatasetSpec:
    name: str
    kaggle: str             # owner/slug
    filename: str
    counts: str             # "X" or a layer name holding raw counts
    batch_key: str          # used by batch-aware baselines (Harmony, scVI, scDREAMER)
    label_key: str          # cell-type label (used for stratified probe sampling / scDREAMER)
    species_key: str | None = None   # obs column with 'human'/'mouse'; None -> all human
    ensembl_col: str | None = None   # var column with human Ensembl IDs, if provided


DATASETS: dict[str, DatasetSpec] = {
    "hao-pbmc": DatasetSpec(
        name="hao-pbmc", kaggle="wreno1/hao-pbmc", filename="hao2021_pbmc_v1.h5ad",
        counts="X", batch_key="donor", label_key="celltype.l2", ensembl_col="ensembl_id"),
    "heart-atlas": DatasetSpec(
        name="heart-atlas", kaggle="wreno1/heart-atlas", filename="heart_preprocessed_hvg2000.h5ad",
        counts="counts", batch_key="Source", label_key="celltype", ensembl_col="gene_ids"),
    "immune-all-human": DatasetSpec(
        name="immune-all-human", kaggle="wreno1/immune-all-human", filename="Immune_ALL_human.h5ad",
        counts="counts", batch_key="batch", label_key="final_annotation"),
}
DATASET_NAMES = list(DATASETS)


def raw_path(name: str) -> Path:
    spec = DATASETS[name]
    return data_dir() / "raw" / name / spec.filename


def fetch(name: str) -> Path:
    """Download the dataset from Kaggle if it is not already in data/raw/<name>/."""
    spec = DATASETS[name]
    dest = raw_path(name)
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    zpath = dest.parent / f"{name}.zip"
    try:  # kagglehub uses your Kaggle credentials if configured
        import kagglehub  # type: ignore

        src = Path(kagglehub.dataset_download(spec.kaggle))
        shutil.copy2(next(src.rglob(spec.filename)), dest)
        return dest
    except Exception as e:  # noqa: BLE001
        print(f"kagglehub unavailable or failed ({e!s:.80}); using the public download endpoint")
    url = f"https://www.kaggle.com/api/v1/datasets/download/{spec.kaggle}"
    print(f"Downloading {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "cgbench/1.0"})
    with urllib.request.urlopen(req, timeout=3600) as r, open(zpath, "wb") as f:
        shutil.copyfileobj(r, f, length=1 << 22)
    with zipfile.ZipFile(zpath) as z:
        z.extract(spec.filename, dest.parent)
    zpath.unlink()
    return dest


def _to_counts_csr(m) -> sp.csr_matrix:
    m = sp.csr_matrix(m) if not sp.issparse(m) else m.tocsr()
    return m.astype(np.float32)


def load(name: str, backed: bool = False) -> ad.AnnData:
    spec = DATASETS[name]
    path = fetch(name)
    a = ad.read_h5ad(path, backed="r" if backed else None)
    if backed:
        return a
    X = a.X if spec.counts == "X" else a.layers[spec.counts]
    X = _to_counts_csr(X)
    sample = X[: min(2000, X.shape[0])].data
    if sample.size and not np.allclose(sample, np.round(sample)):
        raise ValueError(f"{name}: '{spec.counts}' does not look like raw integer counts")

    var = pd.DataFrame(index=a.var_names.astype(str))
    var["gene_symbol"] = var.index
    existing = a.var[spec.ensembl_col].values if spec.ensembl_col else None
    var["ensembl_id"] = map_symbols(var.index, "human", existing).values
    if "mouse_symbol" in a.var:
        var["mouse_symbol"] = a.var["mouse_symbol"].astype(str).values
        var["mouse_ensembl_id"] = map_symbols(var["mouse_symbol"], "mouse").values

    obs = a.obs.copy()
    obs["cgb_batch"] = obs[spec.batch_key].astype(str).astype("category")
    obs["cgb_label"] = obs[spec.label_key].astype(str).astype("category")
    if spec.species_key:
        obs["cgb_species"] = obs[spec.species_key].astype(str).str.lower().astype("category")
    else:
        obs["cgb_species"] = pd.Categorical(["human"] * a.n_obs)

    obs.index = a.obs_names.astype(str)
    sub_info = None
    cap = env_int("SUBSET_MAX_CELLS", 100_000)
    if 0 < cap < a.n_obs:
        idx, sub_info = subset_indices(name, obs, cap)
        X, obs = X[idx], obs.iloc[idx].copy()
        print(f"{name}: stratified subset of {len(idx):,}/{a.n_obs:,} cells ({sub_info['file']})")

    out = ad.AnnData(X=X, obs=obs, var=var)
    out.uns["cgbench"] = {"dataset": asdict(spec), "subset": sub_info}
    n_max = env_int("MAX_CELLS", 0)  # smoke tests only: random subset (point CGBENCH_EMBEDDINGS_DIR elsewhere!)
    if 0 < n_max < out.n_obs:
        keep = np.sort(np.random.default_rng(0).choice(out.n_obs, n_max, replace=False))
        out = out[keep].copy()
        print(f"MAX_CELLS={n_max}: using a random subset of {out.n_obs:,} cells")
    _write_meta(name, out)
    return out


# ----------------------------------------------------------------------------- 100k subsets
def _largest_remainder(weights: np.ndarray, total: int, cap: np.ndarray) -> np.ndarray:
    """Integer allocation of ``total`` proportional to ``weights``, never above ``cap``."""
    weights = np.asarray(weights, float)
    out = np.zeros(len(weights), dtype=np.int64)
    total = int(min(total, cap.sum()))
    while total > 0 and weights.sum() > 0:
        share = weights / weights.sum() * total
        add = np.minimum(np.floor(share).astype(np.int64), cap - out)
        left = total - add.sum()
        room = (cap - out - add) > 0
        order = np.argsort(-(share - np.floor(share)) * room)
        for i in order[:left]:
            if room[i]:
                add[i] += 1
        out += add
        total -= add.sum()
        weights = np.where(cap - out > 0, weights, 0)
        if add.sum() == 0:
            break
    return out


def subset_indices(name: str, obs: pd.DataFrame, cap: int, min_per_stratum: int | None = None,
                   seed: int = 0) -> tuple[np.ndarray, dict]:
    """Stratified subset (rows of the original file), created once and saved to data/subsets/.

    Strata = cell type x batch (x species). Each stratum first gets min(size, SUBSET_MIN_PER_STRATUM)
    cells so rare types survive; the rest is allocated proportionally to stratum size, so overall
    composition (incl. the human/mouse ratio) is preserved. If the dataset has a ``probe_subset``
    column, all of those cells are always included (hao-pbmc).
    """
    min_k = min_per_stratum if min_per_stratum is not None else env_int("SUBSET_MIN_PER_STRATUM", 50)
    d = subsets_dir()
    d.mkdir(parents=True, exist_ok=True)
    stem = f"{name}_cap{cap}_min{min_k}_seed{seed}"
    f_idx, f_info = d / f"{stem}.npy", d / f"{stem}.json"
    if f_idx.exists() and f_info.exists():
        idx = np.load(f_idx)
        info = json.loads(f_info.read_text())
        if info.get("n_source_cells") == len(obs):
            return idx, info

    strata = (obs["cgb_label"].astype(str) + " | " + obs["cgb_batch"].astype(str) + " | "
              + obs["cgb_species"].astype(str)).values
    keys, inv = np.unique(strata, return_inverse=True)
    sizes = np.bincount(inv, minlength=len(keys))
    forced = (obs["probe_subset"].astype(bool).values if "probe_subset" in obs
              else np.zeros(len(obs), bool))
    if forced.sum() > cap:
        raise ValueError(f"{name}: probe_subset ({forced.sum():,}) is larger than the cap ({cap:,})")

    # target per stratum for the whole subset: minimum first, then proportional
    base = np.minimum(sizes, min_k)
    quota = base + _largest_remainder(sizes - base, cap - base.sum(), sizes - base)
    # forced cells count toward their stratum's quota; fill the rest from non-forced cells
    n_forced = np.bincount(inv[forced], minlength=len(keys))
    avail = sizes - n_forced
    need = np.clip(quota - n_forced, 0, avail)
    rest = cap - forced.sum()
    take = _largest_remainder(need, min(rest, need.sum()), need)
    if take.sum() < rest:  # forced cells over-filled some strata: top up proportionally elsewhere
        take += _largest_remainder(avail - take, rest - take.sum(), avail - take)

    rng = np.random.default_rng(seed)
    picks = [np.flatnonzero(forced)]
    for s in np.flatnonzero(take):
        members = np.flatnonzero((inv == s) & ~forced)
        picks.append(rng.choice(members, size=int(take[s]), replace=False))
    idx = np.sort(np.concatenate(picks)).astype(np.int64)

    lab = obs["cgb_label"].astype(str).values
    info = {"dataset": name, "file": f"data/subsets/{stem}.npy", "n_source_cells": int(len(obs)),
            "n_cells": int(len(idx)), "cap": cap, "min_per_stratum": min_k, "seed": seed,
            "strata": "cell type x batch x species", "forced_probe_subset_cells": int(forced.sum()),
            "cells_per_label_full": pd.Series(lab).value_counts().to_dict(),
            "cells_per_label_subset": pd.Series(lab[idx]).value_counts().to_dict()}
    if "cgb_species" in obs:
        info["species_full"] = obs["cgb_species"].astype(str).value_counts().to_dict()
        info["species_subset"] = obs["cgb_species"].astype(str).iloc[idx].value_counts().to_dict()
    np.save(f_idx, idx)
    f_info.write_text(json.dumps(info, indent=2))
    pd.Series(obs.index[idx], name="obs_name").to_csv(d / f"{stem}_obs_names.csv", index=False)
    return idx, info


def summary(a: ad.AnnData) -> str:
    v = a.var
    lines = [f"{a.uns['cgbench']['dataset']['name']}: {a.n_obs:,} cells x {a.n_vars:,} genes",
             f"  human Ensembl mapped: {(v['ensembl_id'] != '').sum():,}/{a.n_vars:,}"]
    if "mouse_ensembl_id" in v:
        lines.append(f"  mouse Ensembl mapped: {(v['mouse_ensembl_id'] != '').sum():,}/{a.n_vars:,}")
    lines.append(f"  batches ({a.obs['cgb_batch'].nunique()}), labels ({a.obs['cgb_label'].nunique()}), "
                 f"species: {a.obs['cgb_species'].value_counts().to_dict()}")
    return "\n".join(lines)


# ----------------------------------------------------------------------------- probe subset
def meta_dir(name: str) -> Path:
    p = embeddings_dir() / "_meta" / name
    p.mkdir(parents=True, exist_ok=True)
    return p


def probe_indices(a: ad.AnnData) -> np.ndarray:
    """Cells for which per-layer embeddings are stored (identical across models).

    Uses the dataset's own ``probe_subset`` column if it has one; otherwise a
    label-stratified random sample (seed 0) of at most PROBE_MAX_CELLS cells.
    """
    name = a.uns["cgbench"]["dataset"]["name"]
    f = meta_dir(name) / "probe_idx.npy"
    if f.exists():  # load() resets this file whenever the dataset's cells change
        idx = np.load(f)
        if idx.size == 0 or idx.max() < a.n_obs:
            return idx
    if "probe_subset" in a.obs:
        idx = np.flatnonzero(a.obs["probe_subset"].astype(bool).values)
    else:
        n_max = env_int("PROBE_MAX_CELLS", 50_000)
        if a.n_obs <= n_max:
            idx = np.arange(a.n_obs)
        else:
            rng = np.random.default_rng(0)
            strata = (a.obs["cgb_label"].astype(str) + "|" + a.obs["cgb_species"].astype(str)).values
            frac = n_max / a.n_obs
            picks = []
            for s in np.unique(strata):
                members = np.flatnonzero(strata == s)
                k = max(1, int(round(len(members) * frac)))
                picks.append(rng.choice(members, size=min(k, len(members)), replace=False))
            idx = np.concatenate(picks)
            if idx.size > n_max:
                idx = rng.choice(idx, size=n_max, replace=False)
    idx = np.sort(idx).astype(np.int64)
    np.save(f, idx)
    return idx


def _fingerprint(a: ad.AnnData) -> str:
    import hashlib

    return hashlib.sha1("\n".join(map(str, a.obs_names)).encode()).hexdigest()[:16]


def _write_meta(name: str, a: ad.AnnData) -> None:
    """Write obs table + dataset info once; refresh both (and reset the probe subset) if the
    set of cells changed, e.g. after a MAX_CELLS smoke test in the same folder."""
    d = meta_dir(name)
    obs_file, info = d / "obs.parquet", d / "dataset.json"
    fp = _fingerprint(a)
    if info.exists() and json.loads(info.read_text()).get("cells_sha1") != fp:
        for f in (obs_file, info, d / "probe_idx.npy"):
            f.unlink(missing_ok=True)
    if not obs_file.exists():
        o = a.obs.copy()
        for c in o.columns:
            if o[c].dtype == object:
                o[c] = o[c].astype(str)
        o.index.name = "obs_name"
        o.to_parquet(obs_file)
    if not info.exists():
        info.write_text(json.dumps({**a.uns["cgbench"]["dataset"], "n_obs": int(a.n_obs),
                                    "n_vars": int(a.n_vars), "cells_sha1": fp}, indent=2))
