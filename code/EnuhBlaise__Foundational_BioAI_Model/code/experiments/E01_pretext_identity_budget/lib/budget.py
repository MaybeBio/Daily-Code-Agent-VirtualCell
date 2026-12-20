"""Oracle decomposition of the masked-value loss ("the pretext budget").

Question this module answers
----------------------------
A masked-value model is trained to predict the bin of a hidden gene in a
cell.  Which facts about the cell would lower that loss, and by how much?

We estimate, from token counts only (no neural network), the cross-entropy
of the best predictor of the target bin that knows

* the gene id (always), plus
* any subset S of the cell-level factors {depth, batch, cell type}.

``CE(S)`` falls as S grows.  ``v(S) = CE({}) - CE(S)`` is the loss reduction
that the factors in S make available.  A Shapley decomposition over the
three factors splits ``v(all)`` into a share for each factor, with no
dependence on the order in which factors are added.

The identity share ``phi_type / v(all)`` is the fraction of the reducible
loss that requires knowing the cell type.  If it is small, a model can get
most of the available reward by learning depth and batch, and the pretext
task gives little pressure to encode identity.

Estimator
---------
Conditional categorical tables with back-off smoothing:

    p_0(b | g)    = (n(b,g)   + beta  * p(b))      / (n(g)   + beta)
    p_S(b | g, s) = (n(b,g,s) + alpha * p_0(b|g))  / (n(g,s) + alpha)

Tables are fitted on train tokens and scored on held-out tokens.  ``alpha``
is chosen per subset on the held-out tokens (one scalar each, on ~1e5
tokens; the optimism this adds is negligible and the same for every S).
Large S are estimated from fewer tokens per cell of the table, so
``v(S)`` for large S is a LOWER bound.  ``Notebook 01`` checks how far it
moves when the data grows.
"""
from __future__ import annotations

from itertools import combinations
from math import factorial
from typing import Dict, Iterable, List, Optional, Sequence

import numpy as np
import pandas as pd

FACTORS = ("depth", "batch", "type")
ALPHAS = (0.25, 0.5, 1, 2, 4, 8, 16, 32, 64)


# ---------------------------------------------------------------- tokens --
def collect_tokens(dm, split: str) -> pd.DataFrame:
    """Every token of every cell in ``split``, uncorrupted.

    Each row is one (cell, gene) token with its target bin.  Masking is a
    uniform random subset of tokens, so the average loss over all tokens is
    the expected masked loss.
    """
    genes, bins, cells = [], [], []
    for batch in dm.loader(split, shuffle=False, masked=False):
        m = batch.pad_mask.numpy()
        g = batch.gene_ids.numpy()
        b = batch.targets["value_bins"].numpy()
        idx = batch.meta["index"]
        rows = np.repeat(idx, m.sum(1))
        genes.append(g[m])
        bins.append(b[m])
        cells.append(rows)
    return pd.DataFrame({"gene": np.concatenate(genes),
                         "bin": np.concatenate(bins),
                         "cell": np.concatenate(cells)})


def cell_factors(dm, split: str, depth_edges: Optional[np.ndarray] = None,
                 n_depth: int = 5) -> tuple[pd.DataFrame, np.ndarray]:
    """Cell-level factor codes for one split.

    ``depth`` is the quantile bin of log library size.  Quantile edges come
    from the training split and are passed in for other splits.
    """
    obs = dm.obs.iloc[dm.splits[split]].reset_index(drop=True)
    logd = np.log(obs["library_size"].to_numpy().astype(float))
    if depth_edges is None:
        depth_edges = np.quantile(logd, np.linspace(0, 1, n_depth + 1)[1:-1])
    out = pd.DataFrame({
        "depth": np.searchsorted(depth_edges, logd),
        "batch": obs["batch_id"].astype(str).to_numpy(),
        "type": obs["cell_type"].astype(str).to_numpy(),
    })
    return out, depth_edges


def attach(tokens: pd.DataFrame, factors: pd.DataFrame) -> pd.DataFrame:
    t = tokens.copy()
    for f in factors.columns:
        t[f] = factors[f].to_numpy()[t["cell"].to_numpy()]
    return t


# ------------------------------------------------------------- estimator --
def _codes(train_col, test_col):
    cats = pd.Index(pd.unique(np.concatenate([np.asarray(train_col), np.asarray(test_col)])))
    return cats.get_indexer(train_col), cats.get_indexer(test_col), len(cats)


def _key(df_tr, df_te, cols: Sequence[str]):
    """Joint integer code for (gene, *cols) on train and test rows."""
    ktr = df_tr["gene"].to_numpy().astype(np.int64)
    kte = df_te["gene"].to_numpy().astype(np.int64)
    size = int(max(ktr.max(), kte.max())) + 1
    for c in cols:
        a, b, k = _codes(df_tr[c].to_numpy(), df_te[c].to_numpy())
        ktr = ktr * k + a
        kte = kte * k + b
        size *= k
    return ktr, kte, size


def conditional_ce(train: pd.DataFrame, test: pd.DataFrame, cols: Sequence[str],
                   n_bins: int, beta: float = 1.0,
                   alphas: Iterable[float] = ALPHAS) -> Dict[str, float]:
    """Held-out cross-entropy (nats/token) of p(bin | gene, cols)."""
    ytr = train["bin"].to_numpy().astype(np.int64)
    yte = test["bin"].to_numpy().astype(np.int64)
    gtr = train["gene"].to_numpy().astype(np.int64)
    gte = test["gene"].to_numpy().astype(np.int64)
    G = int(max(gtr.max(), gte.max())) + 1
    pb = np.bincount(ytr, minlength=n_bins).astype(float) + 1e-3
    pb /= pb.sum()
    n_gb = np.bincount(gtr * n_bins + ytr, minlength=G * n_bins).reshape(G, n_bins)
    p0 = (n_gb + beta * pb) / (n_gb.sum(1, keepdims=True) + beta)
    p0_te = p0[gte, yte]
    if not cols:
        return {"ce": float(-np.log(p0_te).mean()), "alpha": float("nan")}

    ktr, kte, K = _key(train, test, cols)
    # compact the joint key to the observed train keys
    uk, inv = np.unique(ktr, return_inverse=True)
    n_kb = np.bincount(inv * n_bins + ytr, minlength=uk.size * n_bins).reshape(uk.size, n_bins)
    n_k = n_kb.sum(1)
    pos = np.searchsorted(uk, kte)
    pos = np.clip(pos, 0, uk.size - 1)
    seen = uk[pos] == kte
    cnt_b = np.where(seen, n_kb[pos, yte], 0)
    cnt = np.where(seen, n_k[pos], 0)
    best = None
    for a in alphas:
        p = (cnt_b + a * p0_te) / (cnt + a)
        ce = float(-np.log(p).mean())
        if best is None or ce < best["ce"]:
            best = {"ce": ce, "alpha": float(a)}
    best["coverage"] = float(seen.mean())
    return best


def budget(train: pd.DataFrame, test: pd.DataFrame, n_bins: int,
           factors: Sequence[str] = FACTORS) -> Dict[str, object]:
    """CE for every subset of ``factors`` plus the Shapley shares."""
    factors = tuple(factors)
    ce = {}
    for r in range(len(factors) + 1):
        for S in combinations(factors, r):
            ce[S] = conditional_ce(train, test, list(S), n_bins)["ce"]
    v = {S: ce[()] - c for S, c in ce.items()}
    n = len(factors)
    phi = {}
    for f in factors:
        others = [x for x in factors if x != f]
        tot = 0.0
        for r in range(n):
            for S in combinations(others, r):
                Sf = tuple(x for x in factors if x in S or x == f)
                S_ = tuple(x for x in factors if x in S)
                w = factorial(len(S)) * factorial(n - len(S) - 1) / factorial(n)
                tot += w * (v[Sf] - v[S_])
        phi[f] = tot
    full = tuple(factors)
    marg = -(np.log(np.bincount(test["bin"].to_numpy(), minlength=n_bins) + 1e-12)
             - np.log(len(test)))
    return {
        "ce": {"+".join(S) or "gene_only": c for S, c in ce.items()},
        "uniform_ce": float(np.log(n_bins)),
        "reducible": v[full],
        "shapley": phi,
        "share": {f: (phi[f] / v[full] if v[full] > 0 else float("nan")) for f in factors},
        "unique": {f: ce[tuple(x for x in factors if x != f)] - ce[full] for f in factors},
    }


def budget_for_dm(dm, eval_split: str = "val", factors: Sequence[str] = FACTORS,
                  n_depth: int = 5) -> Dict[str, object]:
    """Convenience: tokens + factors + budget for a set-up data module."""
    tr_f, edges = cell_factors(dm, "train", n_depth=n_depth)
    te_f, _ = cell_factors(dm, eval_split, depth_edges=edges)
    tr = attach(collect_tokens(dm, "train"), tr_f)
    te = attach(collect_tokens(dm, eval_split), te_f)
    out = budget(tr, te, dm.n_value_bins, factors)
    out["n_train_tokens"] = int(len(tr))
    out["n_eval_tokens"] = int(len(te))
    return out


def shapley_table(res: Dict[str, object]) -> pd.DataFrame:
    return pd.DataFrame({"shapley_nats": res["shapley"], "share": res["share"],
                         "unique_nats": res["unique"]})


# ------------------------------------------------- parametric (MLP) oracle --
def _cell_features(dm, split: str, ref: Optional[dict] = None):
    """Continuous log depth (standardized on train) plus categorical codes."""
    obs = dm.obs.iloc[dm.splits[split]].reset_index(drop=True)
    logd = np.log(obs["library_size"].to_numpy().astype(float))
    if ref is None:
        ref = {"mu": logd.mean(), "sd": logd.std() + 1e-8,
               "batch": {v: i for i, v in enumerate(sorted(obs["batch_id"].astype(str).unique()))},
               "type": {v: i for i, v in enumerate(sorted(obs["cell_type"].astype(str).unique()))}}
    f = pd.DataFrame({
        "depth": (logd - ref["mu"]) / ref["sd"],
        "batch": [ref["batch"].get(v, len(ref["batch"])) for v in obs["batch_id"].astype(str)],
        "type": [ref["type"].get(v, len(ref["type"])) for v in obs["cell_type"].astype(str)],
    })
    return f, ref


def mlp_ce(train: pd.DataFrame, test: pd.DataFrame, cols: Sequence[str], n_bins: int,
           n_batch: int, n_type: int, epochs: int = 15, seed: int = 0,
           hidden: int = 128, lr: float = 3e-3, patience: int = 2, bs: int = 8192) -> float:
    """Held-out CE of an MLP p(bin | gene, cols).  Early stopping on a
    cell-grouped 10% slice of the TRAIN tokens; the test tokens are scored
    once, at the end."""
    import torch
    import torch.nn as nn
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    cells = train["cell"].unique()
    hold = set(rng.choice(cells, max(1, len(cells) // 10), replace=False))
    is_hold = train["cell"].isin(hold).to_numpy()

    def tens(df):
        return (torch.as_tensor(df["gene"].to_numpy(), dtype=torch.long),
                torch.as_tensor(df["depth"].to_numpy(), dtype=torch.float32)[:, None],
                torch.as_tensor(df["batch"].to_numpy(), dtype=torch.long),
                torch.as_tensor(df["type"].to_numpy(), dtype=torch.long),
                torch.as_tensor(df["bin"].to_numpy(), dtype=torch.long))

    G = int(max(train["gene"].max(), test["gene"].max())) + 1
    use = {c: (c in cols) for c in FACTORS}

    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.g = nn.Embedding(G, 32)
            self.b = nn.Embedding(n_batch + 1, 8)
            self.t = nn.Embedding(n_type + 1, 8)
            self.mlp = nn.Sequential(nn.Linear(32 + 1 + 8 + 8, hidden), nn.GELU(),
                                     nn.Linear(hidden, hidden), nn.GELU(),
                                     nn.Linear(hidden, n_bins))

        def forward(self, g, d, b, t):
            z = [self.g(g),
                 d * float(use["depth"]),
                 self.b(b) * float(use["batch"]),
                 self.t(t) * float(use["type"])]
            return self.mlp(torch.cat(z, -1))

    tr, ho, te = tens(train[~is_hold]), tens(train[is_hold]), tens(test)
    net = Net()
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    lossf = nn.CrossEntropyLoss()

    def evaluate(T):
        net.eval()
        with torch.no_grad():
            tot, n = 0.0, 0
            for i in range(0, len(T[0]), 65536):
                sl = [x[i:i + 65536] for x in T]
                tot += float(lossf(net(*sl[:4]), sl[4])) * len(sl[0]); n += len(sl[0])
        net.train()
        return tot / n

    best, best_state, bad = float("inf"), None, 0
    N = len(tr[0])
    for ep in range(epochs):
        perm = torch.randperm(N)
        for i in range(0, N, bs):
            j = perm[i:i + bs]
            loss = lossf(net(tr[0][j], tr[1][j], tr[2][j], tr[3][j]), tr[4][j])
            opt.zero_grad(); loss.backward(); opt.step()
        h = evaluate(ho)
        if h < best - 1e-4:
            best, bad = h, 0
            best_state = {k: v.clone() for k, v in net.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    net.load_state_dict(best_state)
    return evaluate(te)


def mlp_budget_for_dm(dm, eval_split: str = "val", factors: Sequence[str] = FACTORS,
                      seed: int = 0, epochs: int = 15) -> Dict[str, object]:
    """Same decomposition as :func:`budget`, with the MLP oracle."""
    ftr, ref = _cell_features(dm, "train")
    fte, _ = _cell_features(dm, eval_split, ref)
    tr = attach(collect_tokens(dm, "train"), ftr)
    te = attach(collect_tokens(dm, eval_split), fte)
    nb, nt = len(ref["batch"]), len(ref["type"])
    factors = tuple(factors)
    ce = {}
    for r in range(len(factors) + 1):
        for S in combinations(factors, r):
            ce[S] = mlp_ce(tr, te, S, dm.n_value_bins, nb, nt, seed=seed, epochs=epochs)
    return _decompose(ce, factors, dm.n_value_bins, len(tr), len(te))


def _decompose(ce: dict, factors: tuple, n_bins: int, n_tr: int, n_te: int) -> Dict[str, object]:
    v = {S: ce[()] - c for S, c in ce.items()}
    n = len(factors)
    phi = {}
    for f in factors:
        others = [x for x in factors if x != f]
        tot = 0.0
        for r in range(n):
            for S in combinations(others, r):
                Sf = tuple(x for x in factors if x in S or x == f)
                S_ = tuple(x for x in factors if x in S)
                w = factorial(len(S)) * factorial(n - len(S) - 1) / factorial(n)
                tot += w * (v[Sf] - v[S_])
        phi[f] = tot
    full = tuple(factors)
    return {
        "ce": {"+".join(S) or "gene_only": c for S, c in ce.items()},
        "uniform_ce": float(np.log(n_bins)),
        "reducible": v[full],
        "context_ratio": v[full] / ce[()],
        "shapley": phi,
        "share": {f: (phi[f] / v[full] if v[full] > 0 else float("nan")) for f in factors},
        "unique": {f: ce[tuple(x for x in factors if x != f)] - ce[full] for f in factors},
        "n_train_tokens": int(n_tr), "n_eval_tokens": int(n_te),
    }


# ------------------------------------------- the within-cell bin shortcut --
def masked_tokens(dm, split: str, passes: int = 1) -> pd.DataFrame:
    """Masked positions only, with the histogram of the cell's VISIBLE bins.

    Per-cell quantile bins make every cell's bin histogram nearly fixed by
    construction.  A model that sees which bins are under-represented among
    the visible tokens can infer the masked bins without any biology.  This
    collects exactly what the model sees at masked positions, so an oracle
    given only (gene, visible histogram) measures that shortcut.
    """
    ds = dm.datasets[split]
    rows = []
    for ep in range(passes):
        ds.set_epoch(ep)
        for b in dm.loader(split, shuffle=False):
            pm, mk = b.pad_mask.numpy(), b.mask_positions.numpy()
            vis_bins = b.value_bins.numpy()          # masked positions already 0
            tgt = b.targets["value_bins"].numpy()
            nb_ = dm.n_value_bins
            for r in range(pm.shape[0]):
                vis = pm[r] & ~mk[r]
                h = np.bincount(vis_bins[r][vis], minlength=nb_).astype(np.float32)
                n_vis, n_mask = vis.sum(), mk[r].sum()
                hist = h / max(n_vis, 1)
                for j in np.flatnonzero(mk[r]):
                    rows.append((b.gene_ids[r, j].item(), tgt[r, j], b.meta["index"][r],
                                 np.log1p(n_vis + n_mask), *hist))
    ds.set_epoch(0)
    cols = ["gene", "bin", "cell", "log_len"] + [f"h{i}" for i in range(dm.n_value_bins)]
    return pd.DataFrame(rows, columns=cols)


def mlp_ce_dense(train: pd.DataFrame, test: pd.DataFrame, dense_cols: Sequence[str],
                 cat_cols: Sequence[str], n_bins: int, n_cats: Dict[str, int],
                 epochs: int = 15, seed: int = 0, hidden: int = 128, lr: float = 3e-3,
                 patience: int = 2, bs: int = 8192) -> float:
    """Held-out CE of an MLP p(bin | gene, dense features, categorical factors)."""
    import torch
    import torch.nn as nn
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    cells = train["cell"].unique()
    hold = set(rng.choice(cells, max(1, len(cells) // 10), replace=False))
    is_hold = train["cell"].isin(hold).to_numpy()
    G = int(max(train["gene"].max(), test["gene"].max())) + 1
    dense_cols, cat_cols = list(dense_cols), list(cat_cols)

    def tens(df):
        g = torch.as_tensor(df["gene"].to_numpy(), dtype=torch.long)
        x = (torch.as_tensor(df[dense_cols].to_numpy(np.float32)) if dense_cols
             else torch.zeros(len(df), 0))
        c = (torch.as_tensor(df[cat_cols].to_numpy(np.int64)) if cat_cols
             else torch.zeros(len(df), 0, dtype=torch.long))
        return g, x, c, torch.as_tensor(df["bin"].to_numpy(), dtype=torch.long)

    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.g = nn.Embedding(G, 32)
            self.c = nn.ModuleList([nn.Embedding(n_cats[c] + 1, 8) for c in cat_cols])
            d = 32 + len(dense_cols) + 8 * len(cat_cols)
            self.mlp = nn.Sequential(nn.Linear(d, hidden), nn.GELU(), nn.Linear(hidden, hidden),
                                     nn.GELU(), nn.Linear(hidden, n_bins))

        def forward(self, g, x, c):
            z = [self.g(g), x] + [e(c[:, i]) for i, e in enumerate(self.c)]
            return self.mlp(torch.cat(z, -1))

    tr, ho, te = tens(train[~is_hold]), tens(train[is_hold]), tens(test)
    net = Net(); opt = torch.optim.Adam(net.parameters(), lr=lr); lossf = nn.CrossEntropyLoss()

    def ev(T):
        net.eval()
        with torch.no_grad():
            tot = 0.0
            for i in range(0, len(T[0]), 65536):
                s = [t[i:i + 65536] for t in T]
                tot += float(lossf(net(*s[:3]), s[3])) * len(s[0])
        net.train()
        return tot / len(T[0])

    best, state, bad = float("inf"), None, 0
    for ep in range(epochs):
        perm = torch.randperm(len(tr[0]))
        for i in range(0, len(perm), bs):
            j = perm[i:i + bs]
            loss = lossf(net(tr[0][j], tr[1][j], tr[2][j]), tr[3][j])
            opt.zero_grad(); loss.backward(); opt.step()
        h = ev(ho)
        if h < best - 1e-4:
            best, bad, state = h, 0, {k: v.clone() for k, v in net.state_dict().items()}
        else:
            bad += 1
            if bad >= patience:
                break
    net.load_state_dict(state)
    return ev(te)


SHORTCUT_SETS = {
    "gene_only": ([], []),
    "hist": (["HIST"], []),
    "len": (["log_len"], []),
    "depth+batch+type": (["depth"], ["batch", "type"]),
    "hist+len": (["HIST", "log_len"], []),
    "hist+len+depth+batch": (["HIST", "log_len", "depth"], ["batch"]),
    "hist+len+depth+batch+type": (["HIST", "log_len", "depth"], ["batch", "type"]),
}


def shortcut_budget(dm, eval_split: str = "val", train_passes: int = 3, seed: int = 0,
                    sets: Optional[Dict[str, tuple]] = None) -> Dict[str, float]:
    """CE at masked positions for oracles with and without the visible-bin
    histogram.  Returns CE per feature set (nats/token), scored on the same
    fixed validation masks the training runner uses for ``val/loss``."""
    sets = sets or SHORTCUT_SETS
    ftr, ref = _cell_features(dm, "train")
    fte, _ = _cell_features(dm, eval_split, ref)
    tr = masked_tokens(dm, "train", passes=train_passes)
    te = masked_tokens(dm, eval_split, passes=1)
    tr, te = attach(tr, ftr), attach(te, fte)
    H = [f"h{i}" for i in range(dm.n_value_bins)]
    n_cats = {"batch": len(ref["batch"]), "type": len(ref["type"])}
    out = {}
    for name, (dense, cats) in sets.items():
        dense = [c for d in dense for c in (H if d == "HIST" else [d])]
        out[name] = mlp_ce_dense(tr, te, dense, cats, dm.n_value_bins, n_cats, seed=seed)
    out["n_train_masked"] = int(len(tr)); out["n_eval_masked"] = int(len(te))
    return out
