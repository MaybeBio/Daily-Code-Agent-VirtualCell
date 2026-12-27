"""Exploratory composite error-risk score with sample- and domain-held-out validation."""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = pathlib.Path(__file__).resolve().parents[2]
WP3 = ROOT / "work/wp3"
OUT = ROOT / "work/wp6/risk_score"
OUT.mkdir(parents=True, exist_ok=True)


def base_pipeline():
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"),
    )


def probabilities(model, x):
    p = model.predict_proba(x)
    return np.asarray(p)


def cell_features(emb, prob, train_idx, groups, invisible, truncation):
    classes = np.arange(prob.shape[1])
    sorted_p = np.sort(prob, axis=1)
    margin = sorted_p[:, -1] - sorted_p[:, -2]
    entropy = -(prob * np.log(np.clip(prob, 1e-12, 1))).sum(axis=1)
    pred = classes[np.argmax(prob, axis=1)]
    # Predicted-class frequency in the fitted training cell set is estimated
    # from hard predictions on that same training embedding set.
    # This is computed separately by callers and passed through via prior.
    return margin, entropy, pred


def ece(y, p, n_bins=10):
    y, p = np.asarray(y), np.asarray(p)
    bins = np.quantile(p, np.linspace(0, 1, n_bins + 1))
    bins[0], bins[-1] = -np.inf, np.inf
    out = 0.0
    rows = []
    for k in range(n_bins):
        mask = (p > bins[k]) & (p <= bins[k + 1])
        if not mask.any():
            continue
        conf, acc = p[mask].mean(), y[mask].mean()
        out += mask.mean() * abs(acc - conf)
        rows.append({"bin": k, "n": int(mask.sum()), "mean_risk": conf, "error_rate": acc})
    return float(out), rows


def calibration_metrics(y, score):
    y = np.asarray(y).astype(int)
    score = np.clip(np.asarray(score), 0, 1)
    return {
        "n": len(y),
        "n_errors": int(y.sum()),
        "auroc": roc_auc_score(y, score) if len(np.unique(y)) == 2 else np.nan,
        "brier": brier_score_loss(y, score),
        "ece_quantile10": ece(y, score)[0],
    }


def distances_to_training_centroids(emb, train_idx, groups, query_idx):
    centroids = []
    for g in np.unique(groups[train_idx]):
        centroids.append(emb[train_idx[groups[train_idx] == g]].mean(axis=0))
    centroids = np.vstack(centroids)
    q = emb[query_idx]
    # Euclidean distance in the model's native frozen embedding space, standardized
    # by training-to-centroid median distance.
    train_dist = np.sqrt(
        ((emb[train_idx, None, :] - centroids[None, :, :]) ** 2).sum(axis=2)
    )
    scale = np.median(train_dist.min(axis=1))
    qdist = np.sqrt(((q[:, None, :] - centroids[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
    return qdist / max(scale, 1e-8)


def build_utricle(model, emb_path, meta_path, trunc_limit):
    obs = pd.read_csv(WP3 / "utricle_subset_obs.csv", index_col=0)
    emb = np.load(emb_path)
    meta = pd.read_csv(meta_path, index_col=0).loc[obs.index]
    y = obs.cell_type.astype(str).to_numpy()
    groups = obs.Sample.astype(str).to_numpy()
    prob = np.zeros((len(obs), len(np.unique(y))))
    classes = np.array(sorted(np.unique(y)))
    for tr, te in GroupKFold(obs.Sample.nunique()).split(emb, y, groups=groups):
        clf = base_pipeline().fit(emb[tr], y[tr])
        p = probabilities(clf, emb[te])
        order = [list(clf.classes_).index(c) for c in classes]
        prob[te] = p[:, order]
    margin, entropy, pred_idx = cell_features(emb, prob, None, groups, None, None)
    predicted = classes[pred_idx]
    feature = pd.DataFrame(
        {
            "cell": obs.index.astype(str),
            "sample": groups,
            "domain": "utricle",
            "y_error": (predicted != y).astype(int),
            "prob_max": prob.max(axis=1),
            "margin": margin,
            "entropy": entropy,
            "invisible_count_fraction": 1 - meta.visible_count_fraction.to_numpy(),
            "sequence_truncation_fraction": np.maximum(
                meta.visible_gene_count.to_numpy() - (trunc_limit - 1), 0
            )
            / np.maximum(meta.visible_gene_count.to_numpy(), 1),
        }
    )
    # For each held sample, prior of predicted class among its training cells and
    # embedding distance from held cells to training sample centroids.
    prior, shift = np.zeros(len(obs)), np.zeros(len(obs))
    for tr, te in GroupKFold(obs.Sample.nunique()).split(emb, y, groups=groups):
        clf = base_pipeline().fit(emb[tr], y[tr])
        train_pred = clf.predict(emb[tr])
        freq = pd.Series(train_pred).value_counts(normalize=True).to_dict()
        prior[te] = [1 - freq.get(v, 0.0) for v in predicted[te]]
        shift[te] = distances_to_training_centroids(emb, tr, groups, te)
    feature["neg_predicted_class_prior"] = prior
    feature["embedding_shift_distance"] = shift
    return feature


def meta_cv_sample(feature):
    cols = [
        "margin",
        "entropy",
        "invisible_count_fraction",
        "sequence_truncation_fraction",
        "neg_predicted_class_prior",
        "embedding_shift_distance",
    ]
    x = feature[cols].to_numpy()
    y = feature.y_error.to_numpy()
    groups = feature["sample"].to_numpy()
    score = np.zeros(len(feature))
    for tr, te in GroupKFold(feature["sample"].nunique()).split(x, y, groups=groups):
        clf = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"),
        ).fit(x[tr], y[tr])
        score[te] = clf.predict_proba(x[te])[:, 1]
    feature["risk_score"] = score
    feature["simple_1_minus_maxprob"] = 1 - feature.prob_max
    return feature, cols


def tissue_domain_validation(model, emb_path):
    obs = pd.read_csv(WP3 / "wp3_human_combined_obs.csv").reset_index(drop=True)
    emb = np.load(emb_path)
    meta = pd.read_csv(WP3 / f"planned_{'geneformer' if model=='Geneformer_V2_104M' else 'scgpt'}_sequence_metadata.csv", index_col=0)
    meta = meta.loc[obs.index]
    y = obs.label.astype(str).to_numpy()
    groups = obs["sample"].astype(str).to_numpy()
    domains = obs.domain.astype(str).to_numpy()
    trunc_limit = 511 if model == "Geneformer_V2_104M" else 1200
    cols = [
        "margin",
        "entropy",
        "invisible_count_fraction",
        "sequence_truncation_fraction",
        "neg_predicted_class_prior",
        "embedding_shift_distance",
    ]
    all_scores = []
    for source, target in [("tissue", "organoid"), ("organoid", "tissue")]:
        src = np.flatnonzero(domains == source)
        tgt = np.flatnonzero(domains == target)
        src_groups = groups[src]
        classes = np.array(sorted(np.unique(y[src])))
        # Out-of-sample source predictions.
        prob_src = np.zeros((len(src), len(classes)))
        for tr_local, te_local in GroupKFold(len(np.unique(src_groups))).split(
            src, y[src], groups=src_groups
        ):
            tr, te = src[tr_local], src[te_local]
            clf = base_pipeline().fit(emb[tr], y[tr])
            p = clf.predict_proba(emb[te])
            order = [list(clf.classes_).index(c) for c in classes]
            prob_src[te_local] = p[:, order]
        pred_src = classes[np.argmax(prob_src, axis=1)]
        sorted_p = np.sort(prob_src, axis=1)
        src_feature = pd.DataFrame(
            {
                "y_error": (pred_src != y[src]).astype(int),
                "margin": sorted_p[:, -1] - sorted_p[:, -2],
                "entropy": -(prob_src * np.log(np.clip(prob_src, 1e-12, 1))).sum(axis=1),
                "invisible_count_fraction": 1 - meta.iloc[src].visible_count_fraction.to_numpy(),
                "sequence_truncation_fraction": np.maximum(
                    meta.iloc[src].visible_gene_count.to_numpy() - (trunc_limit - 1), 0
                )
                / np.maximum(meta.iloc[src].visible_gene_count.to_numpy(), 1),
            }
        )
        prior_src, shift_src = np.zeros(len(src)), np.zeros(len(src))
        for tr_local, te_local in GroupKFold(len(np.unique(src_groups))).split(
            src, y[src], groups=src_groups
        ):
            tr = src[tr_local]
            te = src[te_local]
            clf = base_pipeline().fit(emb[tr], y[tr])
            freq = pd.Series(clf.predict(emb[tr])).value_counts(normalize=True).to_dict()
            prior_src[te_local] = [1 - freq.get(v, 0.0) for v in pred_src[te_local]]
            # Query is global indices; adapt helper inline.
            centroids = np.vstack(
                [emb[tr[groups[tr] == g]].mean(axis=0) for g in np.unique(groups[tr])]
            )
            train_dist = np.sqrt(((emb[tr, None, :] - centroids[None, :, :]) ** 2).sum(axis=2))
            scale = np.median(train_dist.min(axis=1))
            shift_src[te_local] = (
                np.sqrt(((emb[te, None, :] - centroids[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
                / max(scale, 1e-8)
            )
        src_feature["neg_predicted_class_prior"] = prior_src
        src_feature["embedding_shift_distance"] = shift_src
        risk = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=1.0, max_iter=5000, class_weight="balanced"),
        ).fit(src_feature[cols].to_numpy(), src_feature.y_error.to_numpy())

        # Fit base classifier on full source and evaluate target-domain risk transport.
        clf = base_pipeline().fit(emb[src], y[src])
        p_tgt = clf.predict_proba(emb[tgt])
        pred_tgt = clf.predict(emb[tgt])
        order = [list(clf.classes_).index(c) for c in classes]
        p_tgt = p_tgt[:, order]
        sorted_t = np.sort(p_tgt, axis=1)
        train_pred_t = clf.predict(emb[src])
        freq_t = pd.Series(train_pred_t).value_counts(normalize=True).to_dict()
        centroids = np.vstack(
            [emb[src[groups[src] == g]].mean(axis=0) for g in np.unique(groups[src])]
        )
        train_dist = np.sqrt(((emb[src, None, :] - centroids[None, :, :]) ** 2).sum(axis=2))
        scale = np.median(train_dist.min(axis=1))
        target_feature = pd.DataFrame(
            {
                "margin": sorted_t[:, -1] - sorted_t[:, -2],
                "entropy": -(p_tgt * np.log(np.clip(p_tgt, 1e-12, 1))).sum(axis=1),
                "invisible_count_fraction": 1 - meta.iloc[tgt].visible_count_fraction.to_numpy(),
                "sequence_truncation_fraction": np.maximum(
                    meta.iloc[tgt].visible_gene_count.to_numpy() - (trunc_limit - 1), 0
                )
                / np.maximum(meta.iloc[tgt].visible_gene_count.to_numpy(), 1),
                "neg_predicted_class_prior": [1 - freq_t.get(v, 0.0) for v in pred_tgt],
                "embedding_shift_distance": np.sqrt(
                    ((emb[tgt, None, :] - centroids[None, :, :]) ** 2).sum(axis=2)
                ).min(axis=1)
                / max(scale, 1e-8),
            }
        )
        risk_score = risk.predict_proba(target_feature[cols].to_numpy())[:, 1]
        yerr = (pred_tgt != y[tgt]).astype(int)
        metrics = calibration_metrics(yerr, risk_score)
        simple = calibration_metrics(yerr, 1 - p_tgt.max(axis=1))
        all_scores.append(
            {
                "model": model,
                "validation": f"{source}_to_{target}",
                **{f"risk_{k}": v for k, v in metrics.items()},
                **{f"simple_{k}": v for k, v in simple.items()},
            }
        )
    return all_scores


def main():
    rows, features, interval_rows = [], [], []
    configs = [
        (
            "Geneformer_V2_104M",
            WP3 / "utricle_geneformer_v2_104m_embeddings.npy",
            WP3 / "utricle_geneformer_sequence_metadata.csv",
            511,
            WP3 / "planned_geneformer_v2_104m_embeddings.npy",
        ),
        (
            "scGPT_whole_human",
            WP3 / "utricle_scgpt_whole_human_embeddings.npy",
            WP3 / "utricle_scgpt_sequence_metadata.csv",
            1200,
            WP3 / "planned_scgpt_whole_human_embeddings.npy",
        ),
    ]
    for model, emb, meta, trunc, planned in configs:
        feature = build_utricle(model, emb, meta, trunc)
        feature, cols = meta_cv_sample(feature)
        feature["model"] = model
        features.append(feature)
        metrics = calibration_metrics(feature.y_error, feature.risk_score)
        simple = calibration_metrics(feature.y_error, feature.simple_1_minus_maxprob)
        rows.append(
            {
                "model": model,
                "validation": "utricle_leave_one_sample",
                **{f"risk_{k}": v for k, v in metrics.items()},
                **{f"simple_{k}": v for k, v in simple.items()},
            }
        )
        ece(1, [1]) if False else None
        rows.extend(tissue_domain_validation(model, planned))
    metrics = pd.DataFrame(rows)
    metrics.to_csv(OUT / "composite_risk_validation_metrics.csv", index=False)
    pd.concat(features, ignore_index=True).to_csv(
        OUT / "utricle_composite_risk_cell_features.csv.gz", index=False
    )
    meta = {
        "intended_use": "exploratory error-risk ranking, not a universal availability threshold",
        "features": [
            "prediction margin",
            "prediction entropy",
            "invisible count fraction",
            "sequence truncation fraction",
            "negative predicted-class training prior",
            "embedding distance to nearest training sample centroid",
        ],
        "meta_model": "StandardScaler + balanced logistic regression",
        "utricle_validation": "8-fold leave-one-sample meta-validation on base leave-one-sample predictions",
        "domain_validation": "risk model trained on source within-domain out-of-sample predictions and transported to the directed target domain",
        "calibration": "AUROC, Brier score and 10-bin quantile expected calibration error",
    }
    (OUT / "metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(metrics.to_string(index=False))


if __name__ == "__main__":
    main()
