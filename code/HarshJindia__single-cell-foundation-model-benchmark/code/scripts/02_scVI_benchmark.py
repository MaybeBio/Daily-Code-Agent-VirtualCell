from pathlib import Path
import time
import gc

import anndata as ad
import numpy as np
import pandas as pd
import torch
import scvi

from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    classification_report
)

OUT = Path("results/02_scVI_Benchmark")
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
LATENT_DIM = 50
EPOCHS = 50

assert torch.cuda.is_available()

print("GPU:", torch.cuda.get_device_name(0))
print("scVI:", scvi.__version__)

adata = ad.read_h5ad(
    "data/Lung_Atlas_Benchmark.h5ad"
)

donor = adata.obs["donor_id"].astype(str)
donors = sorted(donor.unique())

metrics = []
predictions = []
reports = []

for fold, test_donor in enumerate(donors, start=1):

    start = time.perf_counter()
    scvi.settings.seed = SEED

    print(
        f"\n===== FOLD {fold}: TEST DONOR {test_donor} =====",
        flush=True
    )

    features = pd.read_csv(
        f"results/01_PCA_Baseline/"
        f"01_Fold_{fold}_selected_features.csv"
    )["ensembl_id"].tolist()

    assert len(features) == 2000
    assert set(features).issubset(adata.var_names)

    train = adata[
        donor.ne(test_donor).to_numpy(),
        features
    ].copy()

    test = adata[
        donor.eq(test_donor).to_numpy(),
        features
    ].copy()

    assert set(train.obs["donor_id"]).isdisjoint(
        set(test.obs["donor_id"])
    )

    print("Training cells:", train.n_obs)
    print("Test cells:", test.n_obs)
    print("Genes:", train.n_vars)

    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    # Register only the training data.
    scvi.model.SCVI.setup_anndata(train)

    model = scvi.model.SCVI(
        train,
        n_latent=LATENT_DIM,
        n_hidden=128,
        n_layers=2,
        gene_likelihood="nb"
    )

    print("Training scVI", flush=True)

    train_start = time.perf_counter()

    model.train(
        max_epochs=EPOCHS,
        accelerator="gpu",
        devices=1,
        batch_size=256,
        train_size=1.0,
        early_stopping=False
    )

    torch.cuda.synchronize()

    training_time = time.perf_counter() - train_start

    print("Extracting cell embeddings", flush=True)

    Z_train = model.get_latent_representation(
        batch_size=512
    )

    Z_test = model.get_latent_representation(
        adata=test,
        batch_size=512
    )

    y_train = train.obs["cell_type"].astype(str).to_numpy()
    y_test = test.obs["cell_type"].astype(str).to_numpy()

    assert Z_train.shape == (train.n_obs, LATENT_DIM)
    assert Z_test.shape == (test.n_obs, LATENT_DIM)

    # Same classifier used in the PCA benchmark.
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
        "Method": "scVI",
        "Fold": fold,
        "Test_donor": test_donor,
        "Train_cells": train.n_obs,
        "Test_cells": test.n_obs,
        "Accuracy": accuracy_score(y_test, predicted),
        "Balanced_accuracy": balanced_accuracy_score(
            y_test, predicted
        ),
        "Macro_F1": f1_score(
            y_test, predicted, average="macro",
            zero_division=0
        ),
        "Weighted_F1": f1_score(
            y_test, predicted, average="weighted",
            zero_division=0
        ),
        "Training_seconds": training_time,
        "Runtime_seconds": time.perf_counter() - start,
        "Peak_GPU_memory_GB":
            torch.cuda.max_memory_allocated() / 1024**3
    }

    metrics.append(result)
    print(result, flush=True)

    predictions.append(pd.DataFrame({
        "Cell_ID": test.obs_names,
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

    report["Fold"] = fold
    report["Test_donor"] = test_donor
    reports.append(report)

    # Save fold-level results immediately.
    pd.DataFrame(metrics).to_csv(
        OUT / "02_scVI_fold_metrics.csv",
        index=False
    )

    pd.concat(predictions, ignore_index=True).to_csv(
        OUT / "02_scVI_predictions.csv.gz",
        index=False
    )

    pd.concat(reports).to_csv(
        OUT / "02_scVI_per_class_metrics.csv"
    )

    del model, train, test, Z_train, Z_test

    gc.collect()
    torch.cuda.empty_cache()

metrics = pd.DataFrame(metrics)

summary = metrics[
    ["Accuracy", "Balanced_accuracy",
     "Macro_F1", "Weighted_F1",
     "Runtime_seconds", "Peak_GPU_memory_GB"]
].agg(["mean", "std"])

summary.to_csv(OUT / "02_scVI_summary.csv")

print("\n===== SCVI BENCHMARK =====")
print(metrics.to_string(index=False))

print("\n===== CROSS-DONOR SUMMARY =====")
print(summary.round(4).to_string())

print("===== COMPLETED =====")
