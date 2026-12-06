"""Classifiers on frozen embeddings (label transfer, novelty, ablations, layer probing).

* ``knn_predict``     k-nearest-neighbour majority vote (exact Euclidean, faiss). Also returns the
                      mean distance to the k neighbours and the vote share, used as novelty scores.
* ``logreg_predict``  standardised features + multinomial logistic regression; the inverse
                      regularisation ``C`` is chosen on a stratified 20 % hold-out of the reference,
                      then the model is refitted on the whole reference.
* ``label_scores``    accuracy, macro-F1 and per-class F1 on the query cells whose type exists in
                      the reference (cells of unseen types are counted separately, not as errors).
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def knn_predict(ref_x, ref_y, query_x, k: int = 15):
    import faiss

    ref_x = np.ascontiguousarray(ref_x, dtype=np.float32)
    query_x = np.ascontiguousarray(query_x, dtype=np.float32)
    index = faiss.IndexFlatL2(ref_x.shape[1])
    index.add(ref_x)
    d2, idx = index.search(query_x, k)
    codes, uniq = pd.factorize(np.asarray(ref_y))
    votes = codes[idx]                                     # (n_query, k)
    counts = np.zeros((len(query_x), len(uniq)), dtype=np.int32)
    np.add.at(counts, (np.repeat(np.arange(len(query_x)), k), votes.ravel()), 1)
    pred = np.asarray(uniq)[counts.argmax(1)]
    return {"pred": pred, "vote_share": counts.max(1) / k,
            "mean_dist": np.sqrt(np.maximum(d2, 0)).mean(1)}


def _subsample_stratified(y, max_n, seed):
    if not max_n or len(y) <= max_n:
        return np.arange(len(y))
    from sklearn.model_selection import train_test_split

    vc = pd.Series(y).value_counts()
    ok = np.isin(y, vc.index[vc >= 2])
    idx = np.arange(len(y))
    keep, _ = train_test_split(idx[ok], train_size=max_n - (~ok).sum(), random_state=seed,
                               stratify=np.asarray(y)[ok])
    return np.sort(np.concatenate([keep, idx[~ok]]))


def logreg_predict(ref_x, ref_y, query_x, Cs=(0.01, 0.1, 1.0), seed: int = 0,
                   max_train: int = 50000, max_iter: int = 300, val_x=None, val_y=None):
    """Return dict(pred, proba_max, C, classes). If ``val_x`` is given it is used to pick C
    instead of an internal hold-out."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import f1_score
    from sklearn.model_selection import train_test_split
    from sklearn.preprocessing import StandardScaler

    ref_y = np.asarray(ref_y).astype(str)
    keep = _subsample_stratified(ref_y, max_train, seed)
    X, y = np.asarray(ref_x, dtype=np.float32)[keep], ref_y[keep]
    scaler = StandardScaler().fit(X)
    Xs = scaler.transform(X)

    def fit(C, xa, ya):
        return LogisticRegression(C=C, max_iter=max_iter, random_state=seed).fit(xa, ya)

    if len(Cs) > 1:
        if val_x is not None:
            tr_x, tr_y = Xs, y
            va_x, va_y = scaler.transform(np.asarray(val_x, dtype=np.float32)), np.asarray(val_y).astype(str)
        else:
            vc = pd.Series(y).value_counts()
            ok = np.isin(y, vc.index[vc >= 2])
            tr, va = train_test_split(np.flatnonzero(ok), test_size=0.2, random_state=seed,
                                      stratify=y[ok])
            tr = np.concatenate([tr, np.flatnonzero(~ok)])
            tr_x, tr_y, va_x, va_y = Xs[tr], y[tr], Xs[va], y[va]
        fitted = {C: fit(C, tr_x, tr_y) for C in Cs}
        best = max(Cs, key=lambda C: f1_score(va_y, fitted[C].predict(va_x), average="macro",
                                              zero_division=0))
        # external validation set: the reference itself was the training set -> reuse the model
        clf = fitted[best] if val_x is not None else fit(best, Xs, y)
    else:
        best = Cs[0]
        clf = fit(best, Xs, y)
    proba = clf.predict_proba(scaler.transform(np.asarray(query_x, dtype=np.float32)))
    return {"pred": clf.classes_[proba.argmax(1)], "proba_max": proba.max(1), "C": best,
            "classes": clf.classes_}


def label_scores(y_true, y_pred, ref_labels) -> dict:
    """Scores on query cells whose type is present in the reference."""
    from sklearn.metrics import accuracy_score, f1_score

    y_true, y_pred = np.asarray(y_true).astype(str), np.asarray(y_pred).astype(str)
    seen = np.isin(y_true, np.unique(np.asarray(ref_labels).astype(str)))
    yt, yp = y_true[seen], y_pred[seen]
    labels = np.unique(yt)
    per_class = f1_score(yt, yp, labels=labels, average=None, zero_division=0)
    return {"accuracy": float(accuracy_score(yt, yp)),
            "macro_f1": float(f1_score(yt, yp, labels=labels, average="macro", zero_division=0)),
            "n_scored": int(seen.sum()), "n_unseen_type": int((~seen).sum()),
            "per_class_f1": dict(zip(labels.tolist(), per_class.round(4).tolist()))}


# -- GPU linear probes (layer probing) ---------------------------------------------------------
def _device(device: str = "auto"):
    import torch

    if device == "auto":
        if torch.cuda.is_available() and torch.cuda.mem_get_info()[0] > 2 * 1024**3:
            return torch.device("cuda")
        return torch.device("cpu")
    return torch.device(device)


def torch_logreg(train_x, train_y, eval_xs, C: float, device: str = "auto", max_iter: int = 300):
    """Multinomial logistic regression with scikit-learn's objective
    (sum of cross-entropy + ||W||^2 / (2C), intercept not penalised) on standardised features,
    fitted by full-batch L-BFGS on the GPU (or CPU). Returns, for each array in ``eval_xs``,
    (predicted labels, highest probability)."""
    import torch

    dev = _device(device)
    classes, yi = np.unique(np.asarray(train_y).astype(str), return_inverse=True)
    X = torch.as_tensor(np.asarray(train_x, dtype=np.float32), device=dev)
    mu, sd = X.mean(0), X.std(0, unbiased=False)
    sd = torch.where(sd > 0, sd, torch.ones_like(sd))
    X = (X - mu) / sd
    y = torch.as_tensor(yi, device=dev)
    n, d = X.shape
    W = torch.zeros(d, len(classes), device=dev, requires_grad=True)
    b = torch.zeros(len(classes), device=dev, requires_grad=True)
    opt = torch.optim.LBFGS([W, b], lr=1, max_iter=max_iter, history_size=20,
                            tolerance_grad=1e-6, tolerance_change=1e-9, line_search_fn="strong_wolfe")
    lam = 1.0 / (2.0 * C * n)   # sklearn's objective divided by n

    def closure():
        opt.zero_grad()
        loss = torch.nn.functional.cross_entropy(X @ W + b, y) + lam * (W * W).sum()
        loss.backward()
        return loss

    opt.step(closure)
    out = []
    with torch.no_grad():
        for ex in eval_xs:
            E = (torch.as_tensor(np.asarray(ex, dtype=np.float32), device=dev) - mu) / sd
            p = torch.softmax(E @ W + b, 1)
            pm, pi = p.max(1)
            out.append((classes[pi.cpu().numpy()], pm.cpu().numpy()))
    del X, W, b
    if dev.type == "cuda":
        torch.cuda.empty_cache()
    return out


def probe_pick_C(x, y, split, Cs, device: str = "auto", max_iter: int = 300) -> tuple[float, dict]:
    """Choose C by validation macro-F1 (fit on split.ref, score on split.val)."""
    from sklearn.metrics import f1_score

    y = np.asarray(y).astype(str)
    scores = {}
    for C in Cs:
        (pred, _), = torch_logreg(x[split.ref], y[split.ref], [x[split.val]], C, device, max_iter)
        scores[C] = f1_score(y[split.val], pred, average="macro", zero_division=0)
    return max(scores, key=scores.get), scores


def probe_score(x, y, split, C, device: str = "auto", max_iter: int = 300) -> dict:
    """Fit on split.ref with a given C, score on split.query (test)."""
    y = np.asarray(y).astype(str)
    (pred, _), = torch_logreg(x[split.ref], y[split.ref], [x[split.query]], C, device, max_iter)
    sc = label_scores(y[split.query], pred, y[split.ref])
    return {"macro_f1": sc["macro_f1"], "accuracy": sc["accuracy"], "C": C}
