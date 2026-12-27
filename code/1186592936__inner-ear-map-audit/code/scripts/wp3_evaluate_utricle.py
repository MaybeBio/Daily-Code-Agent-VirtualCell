import json
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_recall_fscore_support,
)
from sklearn.model_selection import GroupKFold, StratifiedKFold, cross_val_predict
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import Normalizer, StandardScaler


ROOT = pathlib.Path(__file__).resolve().parents[2]
WP3 = ROOT / "work" / "wp3"


def classifiers():
    return {
        "knn5_cosine": make_pipeline(
            Normalizer(norm="l2"),
            KNeighborsClassifier(n_neighbors=5, metric="cosine", weights="distance"),
        ),
        "logreg_balanced": make_pipeline(
            StandardScaler(),
            LogisticRegression(
                C=1.0,
                max_iter=5000,
                class_weight="balanced",
                solver="lbfgs",
            ),
        ),
    }


def boot(y_true, y_pred, n_boot=1000, seed=0):
    rng = np.random.default_rng(seed)
    classes = np.unique(y_true)
    ids = [np.flatnonzero(y_true == c) for c in classes]
    vals = []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(x, len(x), replace=True) for x in ids])
        yt, yp = y_true[idx], y_pred[idx]
        vals.append(
            [
                accuracy_score(yt, yp),
                balanced_accuracy_score(yt, yp),
                f1_score(yt, yp, average="macro"),
            ]
        )
    arr = np.asarray(vals)
    out = {}
    for j, name in enumerate(["accuracy", "balanced_accuracy", "macro_f1"]):
        out[f"{name}_lo95"] = float(np.quantile(arr[:, j], 0.025))
        out[f"{name}_hi95"] = float(np.quantile(arr[:, j], 0.975))
    return out


def metric_row(model, scheme, clf_name, train_test, yt, yp):
    d = {
        "model": model,
        "scheme": scheme,
        "classifier": clf_name,
        "train_test": train_test,
        "n_test": int(len(yt)),
        "accuracy": accuracy_score(yt, yp),
        "balanced_accuracy": balanced_accuracy_score(yt, yp),
        "macro_f1": f1_score(yt, yp, average="macro"),
    }
    d.update(boot(np.asarray(yt), np.asarray(yp)))
    return d


def main():
    obs = pd.read_csv(WP3 / "utricle_subset_obs.csv", index_col=0)
    y = obs["cell_type"].astype(str)
    groups = obs["Sample"].astype(str)
    condition = obs["condition"].astype(str)
    paths = {
        "Geneformer_V2_104M": WP3 / "utricle_geneformer_v2_104m_embeddings.npy",
        "scGPT_whole_human": WP3 / "utricle_scgpt_whole_human_embeddings.npy",
    }
    metric_rows = []
    pred_frames = []
    perclass_frames = []
    for model, path in paths.items():
        emb = np.load(path)
        if len(emb) != len(obs):
            raise ValueError(f"{model}: shape mismatch {emb.shape} vs {len(obs)}")
        for clf_name, clf in classifiers().items():
            schemes = {}
            schemes[("stratified5", "random_cell_5fold")] = cross_val_predict(
                clf, emb, y, cv=StratifiedKFold(5, shuffle=True, random_state=0)
            )
            n_groups = groups.nunique()
            schemes[("leave_one_sample", f"GroupKFold_{n_groups}_samples")] = (
                cross_val_predict(clf, emb, y, cv=GroupKFold(n_groups), groups=groups)
            )
            for train_c, test_c in [("od", "vs"), ("vs", "od")]:
                tr = condition.eq(train_c).to_numpy()
                te = condition.eq(test_c).to_numpy()
                clf.fit(emb[tr], y[tr])
                pred = np.full(len(y), "", dtype=object)
                pred[te] = clf.predict(emb[te])
                schemes[("cross_condition", f"{train_c}_to_{test_c}")] = pred
            for (scheme, train_test), pred in schemes.items():
                if scheme == "cross_condition":
                    mask = pred != ""
                else:
                    mask = np.ones(len(y), dtype=bool)
                yt = y.to_numpy()[mask]
                yp = np.asarray(pred)[mask]
                metric_rows.append(
                    metric_row(model, scheme, clf_name, train_test, yt, yp)
                )
                pf = pd.DataFrame(
                    {
                        "model": model,
                        "scheme": scheme,
                        "train_test": train_test,
                        "classifier": clf_name,
                        "cell": obs.index[mask],
                        "Sample": groups.to_numpy()[mask],
                        "condition": condition.to_numpy()[mask],
                        "true_label": yt,
                        "predicted_label": yp,
                        "correct": yt == yp,
                    }
                )
                pred_frames.append(pf)
                labels = sorted(set(yt) | set(yp))
                p, r, f, s = precision_recall_fscore_support(
                    yt, yp, labels=labels, zero_division=0
                )
                perclass_frames.append(
                    pd.DataFrame(
                        {
                            "model": model,
                            "scheme": scheme,
                            "train_test": train_test,
                            "classifier": clf_name,
                            "label": labels,
                            "precision": p,
                            "recall": r,
                            "f1": f,
                            "support": s,
                        }
                    )
                )
    metrics = pd.DataFrame(metric_rows)
    preds = pd.concat(pred_frames, ignore_index=True)
    perclass = pd.concat(perclass_frames, ignore_index=True)
    metrics.to_csv(WP3 / "wp3_utricle_metrics.csv", index=False)
    preds.to_csv(WP3 / "wp3_utricle_predictions.csv", index=False)
    perclass.to_csv(WP3 / "wp3_utricle_per_class.csv", index=False)

    # Attach per-cell visible count fraction from official-vocabulary sequence metadata.
    meta_paths = {
        "Geneformer_V2_104M": WP3 / "utricle_geneformer_sequence_metadata.csv",
        "scGPT_whole_human": WP3 / "utricle_scgpt_sequence_metadata.csv",
    }
    reps = []
    for model, path in meta_paths.items():
        m = pd.read_csv(path, index_col=0)
        m = m[["visible_count_fraction"]].reset_index()
        m = m.rename(columns={m.columns[0]: "cell"})
        m["model"] = model
        reps.append(m)
    reps = pd.concat(reps, ignore_index=True)
    preds = preds.merge(reps, on=["model", "cell"], how="left")
    preds["invisible_count_fraction"] = 1.0 - preds["visible_count_fraction"]
    assoc = []
    for (model, scheme, tt, clf), part in preds.groupby(
        ["model", "scheme", "train_test", "classifier"]
    ):
        rho, p = spearmanr(part["invisible_count_fraction"], part["correct"].astype(float))
        assoc.append(
            {
                "model": model,
                "scheme": scheme,
                "train_test": tt,
                "classifier": clf,
                "n": len(part),
                "rho_invisible_vs_correct": float(rho),
                "p_value": float(p),
                "correct_rate": float(part["correct"].mean()),
            }
        )
    assoc = pd.DataFrame(assoc)
    assoc.to_csv(WP3 / "wp3_utricle_representability_association.csv", index=False)
    summary = {
        "n_cells": int(len(obs)),
        "class_counts": y.value_counts().to_dict(),
        "condition_counts": condition.value_counts().to_dict(),
        "metrics": metrics.to_dict(orient="records"),
        "representability_association": assoc.to_dict(orient="records"),
    }
    (WP3 / "wp3_utricle_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(metrics.to_string(index=False))
    print("\nAssociation (leave-one-sample logistic):")
    print(
        assoc[
            (assoc.scheme == "leave_one_sample")
            & (assoc.classifier == "logreg_balanced")
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
