"""The benchmark protocol: donor-grouped CV, one held-out study, study mixing and silhouette."""
import warnings

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.manifold import TSNE
from sklearn.metrics import balanced_accuracy_score, f1_score, silhouette_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.neighbors import NearestNeighbors
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

# scikit-learn 1.10 renames C to alpha; C is kept so that older releases still work
warnings.filterwarnings("ignore", message="'C' was deprecated", category=FutureWarning)

META = ("donor", "study", "label")
IGNORED_LABELS = ("ambiguous", "NA")
FOLDS, K_MIX, MIN_MIX_CELLS, SILHOUETTE_CELLS = 5, 30, 300, 8000
MAP_CELLS = 3000


class BenchError(ValueError):
    """The input cannot be evaluated; the message says why."""


def _head():
    return make_pipeline(StandardScaler(),
                         LogisticRegression(C=0.5, max_iter=200, tol=1e-3, class_weight="balanced"))


def _score(y, p) -> dict:
    return dict(macro_f1=float(f1_score(y, p, average="macro")),
                balanced_accuracy=float(balanced_accuracy_score(y, p)), cells=int(len(y)))


def study_mixing(X: np.ndarray, labels: np.ndarray, studies: np.ndarray):
    """Per-lineage inverse Simpson index over study labels of the neighbours, scaled to 0..1."""
    scores = []
    for lab in np.unique(labels):
        idx = np.flatnonzero(labels == lab)
        codes = pd.factorize(studies[idx])[0]
        ns = codes.max() + 1 if len(idx) else 0
        if len(idx) < MIN_MIX_CELLS or ns < 2:
            continue
        nn = NearestNeighbors(n_neighbors=K_MIX, metric="cosine").fit(X[idx])
        nb = nn.kneighbors(X[idx], return_distance=False)
        simpson = sum(((codes[nb] == s).sum(1) / K_MIX) ** 2 for s in range(ns))
        scores.append(((1.0 / simpson).mean() - 1) / (ns - 1))
    return float(np.mean(scores)) if scores else None


def cell_map(X, y, studies, donors, correct, conf, seed: int = 0) -> dict:
    """t-SNE of a random subsample, for looking at; no score is computed from it."""
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(len(X), size=min(MAP_CELLS, len(X)), replace=False))
    Z = X[idx]
    if Z.shape[1] > 30:
        Z = PCA(30, random_state=seed).fit_transform(Z)
    xy = TSNE(2, perplexity=min(30, (len(idx) - 1) // 3), init="pca", max_iter=500, random_state=seed).fit_transform(Z)
    xy = xy - (xy.max(0) + xy.min(0)) / 2
    xy = np.round(xy / max(float(np.abs(xy).max()), 1e-9) * 1000).astype(int)
    labels, names, who = np.unique(y), np.unique(studies), np.unique(donors[idx])
    return dict(labels=labels.tolist(), studies=names.tolist(), donors=who.tolist(), donor=np.searchsorted(who, donors[idx]).tolist(),
                confidence=np.round(conf[idx] * 100).astype(int).tolist(), x=xy[:, 0].tolist(), y=xy[:, 1].tolist(),
                label=np.searchsorted(labels, y[idx]).tolist(), study=np.searchsorted(names, studies[idx]).tolist(),
                correct=correct[idx].tolist())


@threadpool_limits.wrap(limits=4)  # many small BLAS calls oversubscribe on many-core machines
def evaluate(embedding, meta: pd.DataFrame, external: str = "S5", progress=None,
             detail: bool = False) -> dict:
    """Evaluate a cells x dimensions embedding.

    ``meta`` needs the columns donor, study and label. ``external`` names the study that is
    never used for fitting. Cells labelled ambiguous or NA are excluded. ``detail`` adds the
    confusion matrix, per-donor accuracy and a 2D cell map.
    """
    say = progress or (lambda _: None)
    X = np.asarray(embedding, dtype=np.float32)
    missing = [c for c in META if c not in meta.columns]
    if missing:
        raise BenchError(f"Missing metadata columns: {', '.join(missing)}")
    if X.ndim != 2 or len(X) != len(meta) or X.shape[1] < 2:
        raise BenchError("The embedding must be cells x dimensions (at least 2) and match the metadata rows.")
    if not np.isfinite(X).all():
        raise BenchError("The embedding contains missing or infinite values.")
    keep = meta[list(META)].notna().all(axis=1).values & ~meta.label.isin(IGNORED_LABELS).values
    X, meta = X[keep], meta[keep]
    y = meta.label.astype(str).values
    donors = meta.donor.astype(str).values
    studies = meta.study.astype(str).values
    dev, ext = studies != external, studies == external
    if len(np.unique(y)) < 2:
        raise BenchError("At least two labels are required.")
    if len(np.unique(donors[dev])) < FOLDS:
        raise BenchError(f"At least {FOLDS} development donors are required outside the external study.")

    say("donor cross-validation")
    idx = np.flatnonzero(dev)
    folds = []
    correct = np.full(len(y), -1, dtype=np.int8)  # 1 right, 0 wrong, out-of-fold or held out
    conf = np.zeros(len(y), dtype=np.float32)  # probability of the called label
    splitter = StratifiedGroupKFold(n_splits=FOLDS, shuffle=True, random_state=0)
    for tr, te in splitter.split(idx, y[idx], donors[idx]):
        clf = _head().fit(X[idx[tr]], y[idx[tr]])
        prob = clf.predict_proba(X[idx[te]])
        conf[idx[te]] = prob.max(1)
        fold_pred = clf.classes_[prob.argmax(1)]
        correct[idx[te]] = fold_pred == y[idx[te]]
        folds.append(_score(y[idx[te]], fold_pred))

    external_result, extra = None, {}
    if ext.sum() >= 100:
        say("held-out study")
        clf = _head().fit(X[dev], y[dev])
        prob = clf.predict_proba(X[ext])
        conf[ext] = prob.max(1)
        pred = clf.classes_[prob.argmax(1)]
        external_result = _score(y[ext], pred)
        classes = np.unique(y[ext])
        per = f1_score(y[ext], pred, labels=classes, average=None)
        external_result["per_label"] = {str(c): float(v) for c, v in zip(classes, per)}
        correct[ext] = pred == y[ext]
        if detail:
            names = np.union1d(classes, np.unique(pred))
            table = pd.crosstab(y[ext], pred).reindex(index=names, columns=names, fill_value=0)
            hit = pd.DataFrame(dict(donor=donors[ext], hit=pred == y[ext])).groupby("donor").hit.agg(["size", "mean"])
            right = (pred == y[ext])[np.argsort(-conf[ext], kind="stable")]
            share = np.arange(1, 41) / 40
            kept = np.maximum(1, np.round(share * len(right)).astype(int))
            bins = np.linspace(0, 1, 21)
            extra = dict(coverage=dict(share=share.tolist(), accuracy=(np.cumsum(right)[kept - 1] / kept).round(4).tolist()),
                         histogram=dict(right=np.histogram(conf[ext][pred == y[ext]], bins)[0].tolist(),
                                        wrong=np.histogram(conf[ext][pred != y[ext]], bins)[0].tolist()),
                         confusion=dict(labels=[str(c) for c in names], counts=table.values.tolist()),
                         donor_scores=[dict(donor=str(d), cells=int(r["size"]), accuracy=float(r["mean"]))
                                 for d, r in hit.iterrows()])

    say("study mixing and silhouette")
    rng = np.random.default_rng(0)
    sub = rng.choice(len(X), size=min(SILHOUETTE_CELLS, len(X)), replace=False)
    sil = (silhouette_score(X[sub], y[sub], metric="cosine") + 1) / 2
    if detail:
        say("cell map")
        extra["map"] = cell_map(X, y, studies, donors, correct, conf)
    return dict(
        **extra,
        cells=int(len(X)), dimensions=int(X.shape[1]), donors=int(len(np.unique(donors))),
        external_study=external,
        internal=dict(macro_f1=float(np.mean([f["macro_f1"] for f in folds])),
                      macro_f1_sd=float(np.std([f["macro_f1"] for f in folds], ddof=1)),
                      folds=folds),
        external=external_result,
        study_mixing=study_mixing(X, y, studies),
        label_silhouette=float(sil),
    )
