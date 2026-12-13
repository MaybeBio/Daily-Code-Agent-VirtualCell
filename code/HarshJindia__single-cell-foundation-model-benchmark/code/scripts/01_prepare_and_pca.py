from pathlib import Path
import time
import resource

import anndata as ad
import scanpy as sc
import numpy as np
import pandas as pd

from scipy import sparse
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

OUT = Path("results/01_PCA_Baseline")
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
MIN_CELLS_PER_DONOR = 20
N_FEATURES = 2000
N_COMPONENTS = 50

print("===== LOADING DATA =====", flush=True)

adata = sc.read_h5ad(
    "data/Travaglini_Lung_Atlas_10x.h5ad"
)

assert adata.raw is not None

obs = adata.obs[
    ["donor_id", "cell_type", "disease"]
].copy()

obs["donor_id"] = obs["donor_id"].astype(str)
obs["cell_type"] = obs["cell_type"].astype(str)

assert obs["disease"].astype(str).eq("normal").all()

counts = sparse.csr_matrix(adata.raw.X)
var = adata.raw.var.copy()

assert counts.shape[0] == len(obs)
assert var.index.is_unique
assert np.all(counts.data >= 0)
assert np.allclose(counts.data, np.round(counts.data))

print("Original cells:", len(obs))
print("Original genes:", counts.shape[1])

# Identify cell types represented across all donors.
distribution = pd.crosstab(
    obs["cell_type"],
    obs["donor_id"]
)

distribution.to_csv(
    OUT / "01_Original_cell_distribution.csv"
)

eligible = distribution.index[
    (distribution >= MIN_CELLS_PER_DONOR).all(axis=1)
]

keep = obs["cell_type"].isin(eligible).to_numpy()
keep &= np.asarray(counts.sum(axis=1)).ravel() > 0

obs = obs.loc[keep].copy()
counts = counts[keep].copy()

var["ensembl_id"] = var.index.astype(str)
obs["n_counts"] = np.asarray(
    counts.sum(axis=1)
).ravel()

print("\n===== BENCHMARK DATASET =====")
print("Retained cells:", len(obs))
print("Retained cell types:", len(eligible))
print("Donors:", obs["donor_id"].nunique())

print(
    obs.groupby("donor_id").size().to_string()
)

# Preserve full raw transcriptome for later models.
benchmark = ad.AnnData(
    X=counts,
    obs=obs,
    var=var
)

benchmark.write_h5ad(
    "data/Lung_Atlas_Benchmark.h5ad",
    compression="gzip"
)

obs.to_csv(OUT / "01_Benchmark_metadata.csv")

pd.crosstab(
    obs["cell_type"],
    obs["donor_id"]
).to_csv(OUT / "01_Retained_cell_distribution.csv")

# Per-cell library normalization and log transformation.
X = counts.astype(np.float32)

library = np.asarray(X.sum(axis=1)).ravel()

X = X.multiply(
    (10000.0 / library)[:, None]
).tocsr()

X.data = np.log1p(X.data)

donors = sorted(obs["donor_id"].unique())
assert len(donors) == 3

metrics = []
predictions = []
reports = []

for fold, test_donor in enumerate(donors, start=1):

    start = time.perf_counter()

    print(
        f"\n===== FOLD {fold}: TEST DONOR {test_donor} =====",
        flush=True
    )

    train = obs["donor_id"].ne(test_donor).to_numpy()
    test = ~train

    y_train = obs.loc[train, "cell_type"].to_numpy()
    y_test = obs.loc[test, "cell_type"].to_numpy()

    X_train = X[train]
    X_test = X[test]

    # Select features using training donors only.
    mean = np.asarray(X_train.mean(axis=0)).ravel()
    mean_sq = np.asarray(
        X_train.power(2).mean(axis=0)
    ).ravel()

    variance = np.maximum(mean_sq - mean**2, 0)

    features = np.argsort(
        variance, kind="stable"
    )[-N_FEATURES:]

    pd.DataFrame({
        "ensembl_id": var.index[features]
    }).to_csv(
        OUT / f"01_Fold_{fold}_selected_features.csv",
        index=False
    )

    print("Training cells:", train.sum(), flush=True)
    print("Test cells:", test.sum(), flush=True)

    pca = PCA(
        n_components=N_COMPONENTS,
        svd_solver="randomized",
        random_state=SEED
    )

    Z_train = pca.fit_transform(
        X_train[:, features].toarray()
    )

    Z_test = pca.transform(
        X_test[:, features].toarray()
    )

    classifier = make_pipeline(
        StandardScaler(),
        LogisticRegression(
            max_iter=2000,
            class_weight="balanced",
            random_state=SEED
        )
    )

    classifier.fit(Z_train, y_train)
    predicted = classifier.predict(Z_test)

    result = {
        "Method": "PCA",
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
        "Runtime_seconds": time.perf_counter() - start
    }

    metrics.append(result)
    print(result, flush=True)

    pred = pd.DataFrame({
        "Cell_ID": obs.index[test],
        "Donor": test_donor,
        "True_label": y_test,
        "Predicted_label": predicted
    })

    predictions.append(pred)

    report = pd.DataFrame(
        classification_report(
            y_test,
            predicted,
            output_dict=True,
            zero_division=0
        )
    ).T

    report["Fold"] = fold
    report["Test_donor"] = test_donor
    reports.append(report)

    del X_train, X_test, Z_train, Z_test

metrics = pd.DataFrame(metrics)

metrics.to_csv(
    OUT / "01_PCA_fold_metrics.csv",
    index=False
)

pd.concat(predictions, ignore_index=True).to_csv(
    OUT / "01_PCA_predictions.csv.gz",
    index=False
)

pd.concat(reports).to_csv(
    OUT / "01_PCA_per_class_metrics.csv"
)

summary = metrics[
    ["Accuracy", "Balanced_accuracy",
     "Macro_F1", "Weighted_F1", "Runtime_seconds"]
].agg(["mean", "std"])

summary.to_csv(OUT / "01_PCA_summary.csv")

print("\n===== PCA BENCHMARK =====")
print(metrics.to_string(index=False))
print("\n===== CROSS-DONOR SUMMARY =====")
print(summary.round(4).to_string())

print("\nPeak RAM (GB):",
      resource.getrusage(
          resource.RUSAGE_SELF
      ).ru_maxrss / 1024**2)

print("===== COMPLETED =====")
