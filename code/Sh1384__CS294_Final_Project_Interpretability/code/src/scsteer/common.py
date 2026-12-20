"""Shared helpers: dataset registry, cell subsampling, deterministic batching."""
from __future__ import annotations

import numpy as np
import pandas as pd

from scsteer import data as D

def _soskic_primary(timepoint="5d"):
    """Soskic 2022 as a PRIMARY dataset: resting vs one stimulation timepoint, with donor-level
    train/val/test splits (60/20/20 of the 106 donors, deterministic). Used to obtain donor-level
    uncertainty that the 4-donor Cano-Gamez data cannot give."""
    def load():
        ad = D.load_tcell_soskic()
        cd = ad.obs["condition_detail"].astype(str)
        ad = ad[(ad.obs["condition"].astype(str) == "resting") | cd.str.startswith(timepoint)].copy()
        donors = np.array(sorted(ad.obs["donor"].astype(str).unique()))
        perm = np.random.default_rng(0).permutation(len(donors))
        n_tr, n_va = int(0.6 * len(donors)), int(0.2 * len(donors))
        role = {d: "train" for d in donors[perm[:n_tr]]}
        role.update({d: "val" for d in donors[perm[n_tr:n_tr + n_va]]})
        role.update({d: "test" for d in donors[perm[n_tr + n_va:]]})
        ad.obs["split"] = ad.obs["donor"].astype(str).map(role).values
        return ad
    return load


# dataset name -> (loader, source label, target label)
DATASETS = {
    "tcell": (D.load_tcell, "resting", "activated"),
    "tcell_indep": (D.load_tcell_indep, "resting", "activated"),
    "pbmc": (D.load_pbmc, "control", "stimulated"),
    "tcell_soskic": (D.load_tcell_soskic, "resting", "activated"),
    "tcell_schmidt": (D.load_tcell_schmidt_ntc, "resting", "activated"),
    "soskic5d": (_soskic_primary("5d"), "resting", "activated"),
    "soskic16h": (_soskic_primary("16h"), "resting", "activated"),
    "multiome_tcell": (lambda: D.load_multiome_tcell()[0], "resting", "activated"),
}


def load_dataset(name: str):
    loader, src, tgt = DATASETS[name]
    ad = loader()
    ad.obs["y"] = np.where(ad.obs["condition"].astype(str) == tgt, 1,
                           np.where(ad.obs["condition"].astype(str) == src, 0, -1))
    ad = ad[ad.obs["y"] >= 0].copy()
    return ad


def subsample(obs: pd.DataFrame, n_per_split: dict[str, int], seed: int = 0,
              strata=("y", "cell_type")) -> np.ndarray:
    """Row indices: for each split, up to n cells, balanced across strata (equal quota per
    stratum, redistributing unused quota)."""
    rng = np.random.default_rng(seed)
    keep = []
    for split, n in n_per_split.items():
        sub = obs[obs["split"].astype(str) == split]
        if len(sub) <= n:
            keep.append(np.where(obs["split"].astype(str) == split)[0])
            continue
        pos = pd.Series(np.where(obs["split"].astype(str) == split)[0], index=sub.index)
        groups = [pos[g.index].values for _, g in sub.groupby(list(strata), observed=True)]
        groups = sorted(groups, key=len)
        remaining, chosen = n, []
        for i, g in enumerate(groups):
            q = remaining // (len(groups) - i)
            take = min(q, len(g))
            chosen.append(rng.choice(g, take, replace=False))
            remaining -= take
        keep.append(np.concatenate(chosen))
    return np.sort(np.concatenate(keep))


def iter_batches(n: int, bs: int):
    for i in range(0, n, bs):
        yield i, min(i + bs, n)
