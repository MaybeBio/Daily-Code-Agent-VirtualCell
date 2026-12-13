from pathlib import Path
import time

import numpy as np
import pandas as pd

from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    classification_report
)

OUT = Path("results/04_Foundation_Benchmark")
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42

print("Loading embeddings and metadata", flush=True)

obs = pd.read_csv(
    "results/01_PCA_Baseline/01_Benchmark_metadata.csv",
    index_col=0,
    dtype={"donor_id": str, "cell_type": str}
)

embeddings = np.load(
    "data/Hosted_Embeddings.npz",
    allow_pickle=False
)

assert np.array_equal(
    obs.index.astype(str).to_numpy(),
    embeddings["cell_id"]
)

donors = sorted(obs["donor_id"].unique())

metrics = []
predictions = []
reports = []

for method in ["scgpt", "geneformer", "uce"]:

    Z = embeddings[method].astype(np.float32)

    assert Z.shape[0] == len(obs)
    assert np.isfinite(Z).all()

    for dimension in ["Native", "50D"]:

        for fold, test_donor in enumerate(donors, 1):

            start = time.perf_counter()

            print(
                f"\n{method} | {dimension} | Donor {test_donor}",
                flush=True
            )

            train = obs["donor_id"].ne(
                test_donor
            ).to_numpy()

            test = ~train

            X_train = Z[train]
            X_test = Z[test]

            y_train = obs.loc[
                train, "cell_type"
            ].to_numpy()

            y_test = obs.loc[
                test, "cell_type"
            ].to_numpy()

            if dimension == "50D":

                reducer = PCA(
                    n_components=50,
                    svd_solver="randomized",
                    random_state=SEED
                )

                X_train = reducer.fit_transform(X_train)
                X_test = reducer.transform(X_test)

            classifier = make_pipeline(
                StandardScaler(),
                LogisticRegression(
                    max_iter=2000,
                    class_weight="balanced",
                    random_state=SEED
                )
            )

            classifier.fit(X_train, y_train)
            predicted = classifier.predict(X_test)

            result = {
                "Method": method,
                "Configuration": dimension,
                "Dimensions": X_train.shape[1],
                "Fold": fold,
                "Test_donor": test_donor,
                "Train_cells": int(train.sum()),
                "Test_cells": int(test.sum()),
                "Accuracy": accuracy_score(
                    y_test, predicted
                ),
                "Balanced_accuracy": balanced_accuracy_score(
                    y_test, predicted
                ),
                "Macro_F1": f1_score(
                    y_test, predicted,
                    average="macro",
                    zero_division=0
                ),
                "Weighted_F1": f1_score(
                    y_test, predicted,
                    average="weighted",
                    zero_division=0
                ),
                "Runtime_seconds":
                    time.perf_counter() - start
            }

            metrics.append(result)

            print(result, flush=True)

            predictions.append(pd.DataFrame({
                "Method": method,
                "Configuration": dimension,
                "Cell_ID": obs.index[test],
                "Donor": test_donor,
                "True_label": y_test,
                "Predicted_label": predicted
            }))

            report = pd.DataFrame(
                classification_report(
                    y_test,
                    predicted,
                    output_dict=True,
                    zero_division=0
                )
            ).T

            report["Method"] = method
            report["Configuration"] = dimension
            report["Fold"] = fold
            report["Test_donor"] = test_donor

            reports.append(report)

            pd.DataFrame(metrics).to_csv(
                OUT / "04_Fold_metrics.csv",
                index=False
            )

metrics = pd.DataFrame(metrics)

summary = metrics.groupby(
    ["Method", "Configuration", "Dimensions"]
)[
    ["Accuracy", "Balanced_accuracy",
     "Macro_F1", "Weighted_F1", "Runtime_seconds"]
].agg(["mean", "std"])

summary.to_csv(OUT / "04_Model_summary.csv")

pd.concat(
    predictions, ignore_index=True
).to_csv(
    OUT / "04_Predictions.csv.gz",
    index=False
)

pd.concat(reports).to_csv(
    OUT / "04_Per_class_metrics.csv"
)

print("\n===== MODEL BENCHMARK =====")
print(summary.round(4).to_string())
print("===== COMPLETED =====")
