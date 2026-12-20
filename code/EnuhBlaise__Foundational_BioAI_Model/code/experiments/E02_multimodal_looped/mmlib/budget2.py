"""Pretext budget per modality (RQ1), reusing E01's MLP oracle.

For each modality M in {rna, adt} the target is the bin of one token of M.
The oracle ``p(bin | token id, S)`` is fitted on training tokens and scored
on held-out tokens (E01 ``lib/budget.py::mlp_ce_dense``).  Feature sets S:

* nothing (token id only)                         -> CE(gene)
* subsets of {depth, batch, type}, Shapley-split   -> biological budget
  (``depth`` = log RNA depth AND log ADT depth, both standardized on train)
* ``cross``: 10 PCs of the OTHER modality          -> cross-modal information
  (no leak: the target's own modality is not used)
* ``hist``:  histogram of the cell's VISIBLE bins of the same modality, at
  masked positions only                            -> the E01 shortcut
"""
from __future__ import annotations

import importlib.util
from itertools import combinations
from math import factorial
from pathlib import Path
from typing import Dict, Optional, Sequence

import numpy as np
import pandas as pd

_E01 = Path(__file__).resolve().parents[2] / "E01_pretext_identity_budget" / "lib" / "budget.py"
_spec = importlib.util.spec_from_file_location("e01_budget", _E01)
e01 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(e01)
_mlp = e01.mlp_ce_dense


def mlp_ce_dense(train, test, dense, cats, n_bins, n_cats, seed=0):
    """E01 oracle with optimisation scaled to the data: ~50 steps per epoch.
    (E01's fixed 8,192-token batches gave only ~2 steps per epoch on the
    small real dataset, which under-trains the oracle.)"""
    n = len(train)
    bs = int(np.clip(n // 50, 256, 8192))
    epochs = 15 if n > 200_000 else 40
    return _mlp(train, test, dense, cats, n_bins, n_cats, seed=seed, bs=bs,
                epochs=epochs, patience=3)

FACT = ("depth", "batch", "type")


def _cell_table(dm, split, ref=None, n_pc=10):
    from sklearn.decomposition import PCA
    obs = dm.obs.iloc[dm.splits[split]].reset_index(drop=True)
    lr = np.log(obs["library_size"].to_numpy(float) + 1)
    la = np.log(obs["adt_library_size"].to_numpy(float) + 1)
    Xr, _ = dm.dense_split(split, "rna")
    Xa, _ = dm.dense_split(split, "adt")
    if ref is None:
        ref = {"r": (lr.mean(), lr.std() + 1e-8), "a": (la.mean(), la.std() + 1e-8),
               "batch": {v: i for i, v in enumerate(sorted(obs["batch_id"].astype(str).unique()))},
               "type": {v: i for i, v in enumerate(sorted(obs["cell_type"].astype(str).unique()))}}
        for nm, X in (("pr", Xr), ("pa", Xa)):
            mu, sd = X.mean(0), X.std(0) + 1e-6
            k = min(n_pc, X.shape[1] - 1)
            ref[nm] = (mu, sd, PCA(k, random_state=0).fit((X - mu) / sd))
    t = pd.DataFrame({"depth_r": (lr - ref["r"][0]) / ref["r"][1],
                      "depth_a": (la - ref["a"][0]) / ref["a"][1],
                      "batch": [ref["batch"].get(v, len(ref["batch"])) for v in obs["batch_id"].astype(str)],
                      "type": [ref["type"].get(v, len(ref["type"])) for v in obs["cell_type"].astype(str)]})
    for nm, X in (("pr", Xr), ("pa", Xa)):
        mu, sd, pca = ref[nm]
        Z = pca.transform((X - mu) / sd)
        Z = Z / (Z.std(0) + 1e-6)
        for j in range(Z.shape[1]):
            t[f"{nm}{j}"] = Z[:, j]
    return t, ref


def _tokens(dm, split, masked=False, passes=1):
    """Tokens with modality, plus (masked=True) visible-bin histograms per modality."""
    ds = dm.datasets[split]
    rows = []
    nb = dm.n_value_bins
    for ep in range(passes):
        ds.set_epoch(ep)
        for b in dm.loader(split, shuffle=False, masked=masked):
            pm = b.pad_mask.numpy(); mk = b.mask_positions.numpy()
            gid = b.gene_ids.numpy(); vb = b.value_bins.numpy(); tg = b.targets["value_bins"].numpy()
            adt = gid >= dm.adt_base
            for r in range(pm.shape[0]):
                sel = (pm[r] & mk[r]) if masked else pm[r]
                hist = {}
                if masked:
                    for mod, mm in (("rna", ~adt[r]), ("adt", adt[r])):
                        vis = pm[r] & ~mk[r] & mm
                        h = np.bincount(vb[r][vis], minlength=nb).astype(np.float32)
                        hist[mod] = h / max(vis.sum(), 1)
                for j in np.flatnonzero(sel):
                    mod = "adt" if adt[r, j] else "rna"
                    rec = [gid[r, j], tg[r, j], b.meta["index"][r], mod]
                    if masked:
                        rec += list(hist[mod])
                    rows.append(rec)
    ds.set_epoch(0)
    cols = ["gene", "bin", "cell", "mod"] + ([f"h{i}" for i in range(nb)] if masked else [])
    return pd.DataFrame(rows, columns=cols)


def _attach(tok, cells):
    t = tok.reset_index(drop=True)
    return pd.concat([t, cells.iloc[t["cell"].to_numpy()].reset_index(drop=True)], axis=1)


def _shapley(ce, factors):
    v = {S: ce[()] - c for S, c in ce.items()}
    n, phi = len(factors), {}
    for f in factors:
        others = [x for x in factors if x != f]
        tot = 0.0
        for r in range(n):
            for S in combinations(others, r):
                Sf = tuple(x for x in factors if x in S or x == f)
                S_ = tuple(x for x in factors if x in S)
                tot += factorial(len(S)) * factorial(n - len(S) - 1) / factorial(n) * (v[Sf] - v[S_])
        phi[f] = tot
    return phi, v[tuple(factors)]


def modality_budget(dm, factors: Sequence[str] = FACT, seed: int = 0,
                    shortcut: bool = True, train_passes: int = 2) -> Dict[str, Dict]:
    """Budget, Shapley split, cross-modal and shortcut oracles per modality."""
    ctr, ref = _cell_table(dm, "train")
    cte, _ = _cell_table(dm, "val", ref)
    n_cats = {"batch": len(ref["batch"]), "type": len(ref["type"])}
    pr = [c for c in ctr if c.startswith("pr")]
    pa = [c for c in ctr if c.startswith("pa")]
    dense_of = {"depth": ["depth_r", "depth_a"]}
    tr_all = _attach(_tokens(dm, "train"), ctr)
    te_all = _attach(_tokens(dm, "val"), cte)
    if shortcut:
        mtr = _attach(_tokens(dm, "train", masked=True, passes=train_passes), ctr)
        mte = _attach(_tokens(dm, "val", masked=True), cte)
    H = [f"h{i}" for i in range(dm.n_value_bins)]
    out = {}
    for mod in ("rna", "adt"):
        tr, te = tr_all[tr_all["mod"] == mod], te_all[te_all["mod"] == mod]
        if not len(tr) or not len(te):
            continue
        ce = {}
        for r in range(len(factors) + 1):
            for S in combinations(factors, r):
                dense = [c for f in S for c in dense_of.get(f, [])]
                cats = [f for f in S if f in ("batch", "type")]
                ce[S] = mlp_ce_dense(tr, te, dense, cats, dm.n_value_bins, n_cats, seed=seed)
        phi, red = _shapley(ce, tuple(factors))
        other = pa if mod == "rna" else pr
        ce_cross = mlp_ce_dense(tr, te, other, [], dm.n_value_bins, n_cats, seed=seed)
        ce_cross_full = mlp_ce_dense(tr, te, other + ["depth_r", "depth_a"],
                                     [f for f in factors if f in ("batch", "type")],
                                     dm.n_value_bins, n_cats, seed=seed)
        res = {"ce_gene": ce[()], "ce_all": ce[tuple(factors)], "budget": red,
               "context_ratio": red / ce[()], "shapley": phi,
               "share": {f: phi[f] / red if red > 0 else float("nan") for f in factors},
               "ce_cross": ce_cross, "cross_gain": ce[()] - ce_cross,
               "ce_cross_plus_factors": ce_cross_full,
               "n_train_tokens": int(len(tr)), "n_eval_tokens": int(len(te))}
        if shortcut:
            a, b = mtr[mtr["mod"] == mod], mte[mte["mod"] == mod]
            if len(a) and len(b):
                res["m_ce_gene"] = mlp_ce_dense(a, b, [], [], dm.n_value_bins, n_cats, seed=seed)
                res["m_ce_hist"] = mlp_ce_dense(a, b, H, [], dm.n_value_bins, n_cats, seed=seed)
                cats = [f for f in factors if f in ("batch", "type")]
                res["m_ce_bio"] = mlp_ce_dense(a, b, ["depth_r", "depth_a"], cats, dm.n_value_bins, n_cats, seed=seed)
                res["m_ce_hist_bio"] = mlp_ce_dense(a, b, H + ["depth_r", "depth_a"], cats,
                                                     dm.n_value_bins, n_cats, seed=seed)
                res["shortcut"] = res["m_ce_gene"] - res["m_ce_hist"]
                res["m_bio_gain"] = res["m_ce_gene"] - res["m_ce_bio"]
        out[mod] = res
    return out
