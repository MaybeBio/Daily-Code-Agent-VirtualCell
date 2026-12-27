"""Classification-head label-budget curves on native-context embeddings."""

from __future__ import annotations

import json
import pathlib

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = pathlib.Path(__file__).resolve().parents[2]
WP3 = ROOT / "work" / "wp3"
OUT = ROOT / "work" / "wp4" / "native_context"


def main():
    obs = pd.read_csv(WP3 / "utricle_subset_obs.csv", index_col=0)
    y = obs["cell_type"].astype(str).to_numpy()
    models = {
        "Geneformer_V2_104M": np.load(
            OUT / "geneformer_native_frozen_embeddings.npy"
        ),
        "scGPT_whole_human": np.load(
            OUT / "scgpt_native_frozen_embeddings.npy"
        ),
    }
    budgets = [5, 10, 20, 50, 100, 200]
    seeds = list(range(20))
    rows = []
    for model, emb in models.items():
        for seed in seeds:
            splitter = StratifiedShuffleSplit(
                n_splits=1, test_size=0.30, random_state=seed
            )
            train_idx, test_idx = next(splitter.split(emb, y))
            rng = np.random.default_rng(seed)
            for budget in budgets + ["all"]:
                if budget == "all":
                    chosen = train_idx
                else:
                    parts = []
                    for cls in sorted(np.unique(y)):
                        cls_idx = train_idx[y[train_idx] == cls]
                        parts.append(
                            rng.choice(
                                cls_idx,
                                size=min(int(budget), len(cls_idx)),
                                replace=False,
                            )
                        )
                    chosen = np.concatenate(parts)
                classifier = make_pipeline(
                    StandardScaler(),
                    LogisticRegression(
                        C=1.0,
                        max_iter=5000,
                        class_weight="balanced",
                        solver="lbfgs",
                    ),
                )
                classifier.fit(emb[chosen], y[chosen])
                prediction = classifier.predict(emb[test_idx])
                truth = y[test_idx]
                rows.append(
                    {
                        "model": model,
                        "seed": seed,
                        "budget_per_class": str(budget),
                        "n_train": len(chosen),
                        "n_test": len(test_idx),
                        "accuracy": accuracy_score(truth, prediction),
                        "balanced_accuracy": balanced_accuracy_score(truth, prediction),
                        "macro_f1": f1_score(truth, prediction, average="macro"),
                    }
                )
    raw = pd.DataFrame(rows)
    raw.to_csv(OUT / "native_label_budget_runs.csv", index=False)
    summary = (
        raw.groupby(["model", "budget_per_class"])[
            ["accuracy", "balanced_accuracy", "macro_f1"]
        ]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    summary.columns = ["_".join(str(x) for x in col if x).strip("_") for col in summary.columns]
    summary.to_csv(OUT / "native_label_budget_summary.csv", index=False)
    meta = {
        "experiment_type": (
            "Frozen backbone embeddings with classification-head label budgets, "
            "fed by each model's native-context input"
        ),
        "not": "Full-parameter fine-tuning; the separate native full fine-tune provides that estimate",
        "max_context": {"Geneformer_V2_104M": 4096, "scGPT_whole_human": 1200},
        "n_cells": len(y),
        "classes": pd.Series(y).value_counts().to_dict(),
        "budgets_per_class": budgets + ["all"],
        "seeds": len(seeds),
    }
    (OUT / "native_label_budget_metadata.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(
        summary[summary["model"].notna()][
            ["model", "budget_per_class", "balanced_accuracy_mean"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
