"""Conventional expression-space baselines on the exact WP3 utricle splits."""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import Normalizer, StandardScaler


ROOT = pathlib.Path(__file__).resolve().parents[2]
WP3 = ROOT / "work" / "wp3"
OUT = ROOT / "work" / "wp6" / "baselines"
OUT.mkdir(parents=True, exist_ok=True)


def variance_select(x_train, n_top=2000):
    mean = np.asarray(x_train.mean(axis=0)).ravel()
    sq = np.asarray(x_train.multiply(x_train).mean(axis=0)).ravel()
    var = sq - mean**2
    return np.argsort(-var, kind="stable")[: min(n_top, x_train.shape[1])]


def dense_selected(x, idx):
    return x[:, idx].toarray().astype(np.float32, copy=False)


def fit_predict_pca_hvg(x_train, y_train, x_test):
    idx = variance_select(x_train, 2000)
    xtr = dense_selected(x_train, idx)
    xte = dense_selected(x_test, idx)
    model = make_pipeline(
        StandardScaler(),
        PCA(n_components=50, random_state=0),
        LogisticRegression(
            C=1.0,
            max_iter=5000,
            class_weight="balanced",
            solver="lbfgs",
        ),
    )
    model.fit(xtr, y_train)
    return model.predict(xte)


def fit_predict_hvg_logreg(x_train, y_train, x_test):
    idx = variance_select(x_train, 2000)
    xtr = dense_selected(x_train, idx)
    xte = dense_selected(x_test, idx)
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(
            C=1.0,
            max_iter=5000,
            class_weight="balanced",
            solver="lbfgs",
        ),
    )
    model.fit(xtr, y_train)
    return model.predict(xte)


def fit_predict_hvg_knn(x_train, y_train, x_test):
    idx = variance_select(x_train, 2000)
    xtr = dense_selected(x_train, idx)
    xte = dense_selected(x_test, idx)
    model = make_pipeline(
        StandardScaler(),
        Normalizer(norm="l2"),
        KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance"),
    )
    model.fit(xtr, y_train)
    return model.predict(xte)


def fit_predict_marker_scores(x_train, y_train, x_test, n_markers=30):
    """Split-specific supervised marker panels plus nearest-centroid scoring."""
    classes = sorted(np.unique(y_train))
    markers = {}
    for cls in classes:
        in_cls = y_train == cls
        mean_in = np.asarray(x_train[in_cls].mean(axis=0)).ravel()
        mean_out = np.asarray(x_train[~in_cls].mean(axis=0)).ravel()
        detect_in = np.asarray((x_train[in_cls] > 0).mean(axis=0)).ravel()
        effect = (mean_in - mean_out) * np.sqrt(np.maximum(detect_in, 1e-4))
        markers[cls] = np.argsort(-effect, kind="stable")[:n_markers]
    union = np.unique(np.concatenate(list(markers.values())))

    xtr = dense_selected(x_train, union)
    xte = dense_selected(x_test, union)
    mu = xtr.mean(axis=0)
    sd = xtr.std(axis=0)
    sd[sd < 1e-6] = 1.0
    ztr = (xtr - mu) / sd
    zte = (xte - mu) / sd
    pos = {g: i for i, g in enumerate(union)}
    tr_scores, te_scores = [], []
    for cls in classes:
        cols = [pos[g] for g in markers[cls]]
        tr_scores.append(ztr[:, cols].mean(axis=1))
        te_scores.append(zte[:, cols].mean(axis=1))
    tr_scores = np.column_stack(tr_scores)
    te_scores = np.column_stack(te_scores)
    return np.asarray(classes)[np.argmax(te_scores, axis=1)]


def metric_row(model, scheme, train_test, yt, yp):
    return {
        "model": model,
        "scheme": scheme,
        "train_test": train_test,
        "n_test": len(yt),
        "accuracy": accuracy_score(yt, yp),
        "balanced_accuracy": balanced_accuracy_score(yt, yp),
        "macro_f1": f1_score(yt, yp, average="macro"),
    }


def run_scheme(x, y, train_idx, test_idx, cells, scheme, train_test):
    x_train = x[train_idx].tocsr()
    y_train = y[train_idx]
    x_test = x[test_idx].tocsr()
    methods = {
        "pca50_hvg2000_logreg": fit_predict_pca_hvg,
        "hvg2000_logreg": fit_predict_hvg_logreg,
        "hvg2000_knn5_cosine": fit_predict_hvg_knn,
        "marker_score_nearest_centroid": fit_predict_marker_scores,
    }
    rows, preds = [], []
    for method, fn in methods.items():
        print("run", method, scheme, train_test, len(train_idx), len(test_idx), flush=True)
        yp = fn(x_train, y_train, x_test)
        rows.append(metric_row(method, scheme, train_test, y[test_idx], yp))
        preds.append(
            pd.DataFrame(
                {
                    "model": method,
                    "scheme": scheme,
                    "train_test": train_test,
                    "cell": cells[test_idx],
                    "true_label": y[test_idx],
                    "predicted_label": yp,
                    "correct": y[test_idx] == yp,
                }
            )
        )
    return rows, preds


def bootstrap_metric_ci(y_true, y_pred, n_boot=1000, seed=0):
    rng = np.random.default_rng(seed)
    classes = np.unique(y_true)
    arr = []
    ids = [np.flatnonzero(y_true == c) for c in classes]
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(ids_c, len(ids_c), replace=True) for ids_c in ids])
        arr.append(balanced_accuracy_score(y_true[idx], y_pred[idx]))
    return np.quantile(arr, [0.025, 0.975])


def paired_bootstrap(y_true, pred_a, pred_b, groups, scheme, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    delta = balanced_accuracy_score(y_true, pred_a) - balanced_accuracy_score(y_true, pred_b)
    vals = []
    if scheme in {"leave_one_sample", "cross_condition"}:
        unique_groups = np.unique(groups)
        gids = {g: np.flatnonzero(groups == g) for g in unique_groups}
        for _ in range(n_boot):
            chosen = rng.choice(unique_groups, len(unique_groups), replace=True)
            idx = np.concatenate([gids[g] for g in chosen])
            vals.append(
                balanced_accuracy_score(y_true[idx], pred_a[idx])
                - balanced_accuracy_score(y_true[idx], pred_b[idx])
            )
        unit = "sample_cluster"
    else:
        classes = np.unique(y_true)
        ids = [np.flatnonzero(y_true == c) for c in classes]
        for _ in range(n_boot):
            idx = np.concatenate(
                [rng.choice(ids_c, len(ids_c), replace=True) for ids_c in ids]
            )
            vals.append(
                balanced_accuracy_score(y_true[idx], pred_a[idx])
                - balanced_accuracy_score(y_true[idx], pred_b[idx])
            )
        unit = "cell_stratified"
    vals = np.asarray(vals)
    p = 2 * min(np.mean(vals <= 0), np.mean(vals >= 0))
    return {
        "delta_foundation_minus_baseline": delta,
        "delta_lo95": np.quantile(vals, 0.025),
        "delta_hi95": np.quantile(vals, 0.975),
        "bootstrap_p_two_sided": min(1.0, p),
        "bootstrap_unit": unit,
        "n_boot": n_boot,
    }


def bh_adjust(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = np.empty_like(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(ranked, 1)
    return q


def main():
    x = sp.load_npz(WP3 / "utricle_subset_counts.npz").tocsr()
    obs = pd.read_csv(WP3 / "utricle_subset_obs.csv", index_col=0)
    y = obs["cell_type"].astype(str).to_numpy()
    cells = obs.index.astype(str).to_numpy()
    groups = obs["Sample"].astype(str).to_numpy()
    condition = obs["condition"].astype(str).to_numpy()

    all_rows, all_preds = [], []
    splits = []
    for k, (tr, te) in enumerate(StratifiedKFold(5, shuffle=True, random_state=0).split(x, y)):
        splits.append(("stratified5", f"fold{k}", tr, te))
    for k, (tr, te) in enumerate(GroupKFold(8).split(x, y, groups=groups)):
        splits.append(("leave_one_sample", f"sample_fold{k}", tr, te))
    for train_c, test_c in [("od", "vs"), ("vs", "od")]:
        tr = np.flatnonzero(condition == train_c)
        te = np.flatnonzero(condition == test_c)
        splits.append(("cross_condition", f"{train_c}_to_{test_c}", tr, te))

    for scheme, tt, tr, te in splits:
        rows, preds = run_scheme(x, y, tr, te, cells, scheme, tt)
        all_rows.extend(rows)
        all_preds.extend(preds)

    metrics = pd.DataFrame(all_rows)
    preds = pd.concat(all_preds, ignore_index=True)
    metrics.to_csv(OUT / "conventional_baselines_metrics_raw.csv", index=False)
    preds.to_csv(OUT / "conventional_baselines_predictions.csv.gz", index=False)

    # Scheme-level metrics recomputed from concatenated out-of-fold predictions.
    rows = []
    for (model, scheme), part in preds.groupby(["model", "scheme"]):
        lo, hi = bootstrap_metric_ci(
            part.true_label.to_numpy(), part.predicted_label.to_numpy()
        )
        rows.append(
            {
                "model": model,
                "scheme": scheme,
                "train_test": (
                    "combined"
                    if scheme != "cross_condition"
                    else "both_directions"
                ),
                "n": len(part),
                "accuracy": accuracy_score(part.true_label, part.predicted_label),
                "balanced_accuracy": balanced_accuracy_score(
                    part.true_label, part.predicted_label
                ),
                "balanced_accuracy_lo95": lo,
                "balanced_accuracy_hi95": hi,
                "macro_f1": f1_score(
                    part.true_label, part.predicted_label, average="macro"
                ),
            }
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "conventional_baselines_metrics.csv", index=False)

    # Paired cell-matched comparison with existing frozen foundation predictions.
    foundation = pd.read_csv(WP3 / "wp3_utricle_predictions.csv")
    foundation = foundation[foundation.classifier == "logreg_balanced"].copy()
    comparisons = []
    for foundation_model in ["Geneformer_V2_104M", "scGPT_whole_human"]:
        for baseline in sorted(preds.model.unique()):
            for scheme in ["stratified5", "leave_one_sample", "cross_condition"]:
                fp = foundation[
                    (foundation.model == foundation_model)
                    & (foundation.scheme == scheme)
                ]
                bp = preds[(preds.model == baseline) & (preds.scheme == scheme)]
                if scheme == "cross_condition":
                    # Compare each direction separately to preserve matching.
                    directions = sorted(bp.train_test.unique())
                else:
                    directions = ["all"]
                for direction in directions:
                    fpart = fp if direction == "all" else fp[fp.train_test == direction]
                    bpart = bp if direction == "all" else bp[bp.train_test == direction]
                    merged = fpart.merge(
                        bpart,
                        on=["scheme", "train_test", "cell"],
                        suffixes=("_foundation", "_baseline"),
                    )
                    if len(merged) == 0:
                        continue
                    stat = paired_bootstrap(
                        merged.true_label_foundation.to_numpy(),
                        merged.predicted_label_foundation.to_numpy(),
                        merged.predicted_label_baseline.to_numpy(),
                        merged["Sample"].to_numpy()
                        if "Sample" in merged
                        else np.repeat(
                            direction,
                            len(merged),
                        ),
                        scheme,
                    )
                    comparisons.append(
                        {
                            "foundation_model": foundation_model,
                            "baseline": baseline,
                            "scheme": scheme,
                            "direction": direction,
                            "n_cells": len(merged),
                            **stat,
                        }
                    )
    comp = pd.DataFrame(comparisons)
    comp["q_value_bh"] = bh_adjust(comp.bootstrap_p_two_sided)
    comp.to_csv(OUT / "foundation_vs_baseline_paired_bootstrap.csv", index=False)

    meta = {
        "analysis": "Conventional expression-space baselines on exact WP3 splits",
        "n_cells": len(obs),
        "methods": [
            "pca50_hvg2000_logreg",
            "hvg2000_logreg",
            "hvg2000_knn5_cosine",
            "marker_score_nearest_centroid",
        ],
        "preprocessing": "stored log-normalized WP3 matrix; HVG by training-fold variance; no test-fold fitting",
        "marker_rule": "within each training fold, top 30 positive mean-difference markers per class; nearest centroid in standardized marker score space",
        "schemes": [
            "StratifiedKFold(5, shuffle=True, random_state=0)",
            "GroupKFold(8) by sample",
            "od-to-vs and vs-to-od supervised transfer",
        ],
        "paired_statistics": "2000 paired bootstrap resamples; cells stratified by class for random-cell folds; whole samples resampled for sample/cross-domain schemes; BH FDR across recorded foundation-vs-baseline tests",
    }
    (OUT / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
