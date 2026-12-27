"""Paired frozen-head versus full-fine-tune comparison on identical fresh splits."""

from __future__ import annotations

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
        "geneformer": (
            np.load(OUT / "geneformer_native_frozen_embeddings.npy"),
        ),
        "scgpt": (
            np.load(OUT / "scgpt_native_frozen_embeddings.npy"),
        ),
    }
    full = pd.read_csv(OUT / "native_full_finetune_fresh_runs.csv")
    rows = []
    for model, (emb,) in models.items():
        # Derive the paired seeds from the completed full-adaptation table so
        # every subsequently completed native-context run is retained.
        model_full = full[
            (full["model"] == model)
            & (full["budget_per_class"].astype(str) == "all")
        ].copy()
        seeds = sorted(model_full["seed"].astype(int).unique().tolist())
        if not seeds:
            raise ValueError(f"No completed native-context runs for {model}")
        for seed in seeds:
            splitter = StratifiedShuffleSplit(
                n_splits=1, test_size=0.30, random_state=seed
            )
            train_idx, test_idx = next(splitter.split(emb, y))
            clf = make_pipeline(
                StandardScaler(),
                LogisticRegression(
                    C=1.0,
                    max_iter=5000,
                    class_weight="balanced",
                    solver="lbfgs",
                ),
            )
            clf.fit(emb[train_idx], y[train_idx])
            pred = clf.predict(emb[test_idx])
            truth = y[test_idx]
            head_row = {
                "model": model,
                "seed": seed,
                "head_accuracy": accuracy_score(truth, pred),
                "head_balanced_accuracy": balanced_accuracy_score(truth, pred),
                "head_macro_f1": f1_score(truth, pred, average="macro"),
            }
            full_row = model_full[model_full["seed"].astype(int) == seed].iloc[0]
            rows.append(
                {
                    **head_row,
                    "full_accuracy": full_row["accuracy"],
                    "full_balanced_accuracy": full_row["balanced_accuracy"],
                    "full_macro_f1": full_row["macro_f1"],
                    "full_minus_head_accuracy": full_row["accuracy"]
                    - head_row["head_accuracy"],
                    "full_minus_head_balanced_accuracy": full_row["balanced_accuracy"]
                    - head_row["head_balanced_accuracy"],
                    "full_minus_head_macro_f1": full_row["macro_f1"]
                    - head_row["head_macro_f1"],
                }
            )
    result = pd.DataFrame(rows)
    result.to_csv(OUT / "native_head_full_paired_fresh.csv", index=False)
    summary = (
        result.groupby("model")[
            [
                "head_balanced_accuracy",
                "full_balanced_accuracy",
                "full_minus_head_balanced_accuracy",
            ]
        ]
        .agg(["mean", "min", "max"])
        .reset_index()
    )
    summary.columns = [
        "_".join(str(x) for x in col if str(x)) for col in summary.columns
    ]
    summary.to_csv(OUT / "native_head_full_paired_fresh_summary.csv", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
