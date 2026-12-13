"""Load and validate the published aggregate donor-held-out benchmark."""
from pathlib import Path

import numpy as np
import pandas as pd

REPORTS = Path(__file__).resolve().parent / "reports"
METRICS = ["Accuracy", "Balanced_accuracy", "Macro_F1", "Weighted_F1"]
MODELS = {
    "PCA (50D)": ("PCA", "50D", 50),
    "scVI (50D)": ("scVI", "50D", 50),
    "scGPT (50D)": ("scGPT", "50D", 50),
    "scGPT (512D)": ("scGPT", "Native", 512),
    "Geneformer (50D)": ("Geneformer", "50D", 50),
    "Geneformer (512D)": ("Geneformer", "Native", 512),
    "UCE (50D)": ("UCE", "50D", 50),
    "UCE (1280D)": ("UCE", "Native", 1280),
}
DONOR_COUNTS = {1: 9554, 2: 27738, 3: 24868}


def validate(df):
    required = {
        "Model", "Method", "Configuration", "Dimensions", "Fold",
        "Test_donor", "Train_cells", "Test_cells", "Runtime_seconds",
        *METRICS,
    }
    if not required.issubset(df.columns):
        raise ValueError("Missing benchmark columns")
    if len(df) != 24 or df.duplicated(["Model", "Test_donor"]).any():
        raise ValueError("Expected one record per model and donor")
    if set(df["Model"]) != set(MODELS):
        raise ValueError("Unexpected model configuration")
    for model, (method, cfg, dims) in MODELS.items():
        part = df[df["Model"] == model]
        if set(part["Test_donor"]) != set(DONOR_COUNTS):
            raise ValueError("Incomplete donor coverage")
        if not (
            part["Method"].eq(method).all()
            and part["Configuration"].eq(cfg).all()
            and part["Dimensions"].eq(dims).all()
        ):
            raise ValueError("Model metadata mismatch")
    for donor, count in DONOR_COUNTS.items():
        part = df[df["Test_donor"] == donor]
        if not (
            part["Fold"].eq(donor).all()
            and part["Test_cells"].eq(count).all()
            and part["Train_cells"].eq(62160 - count).all()
        ):
            raise ValueError("Inconsistent donor split")
    values = df[METRICS].to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values > 1).any():
        raise ValueError("Classification scores outside [0, 1]")
    runtime = df["Runtime_seconds"].to_numpy(dtype=float)
    if not np.isfinite(runtime).all() or (runtime <= 0).any():
        raise ValueError("Invalid elapsed time")
    return df


def load_results(path=REPORTS / "fold_metrics.csv"):
    return validate(pd.read_csv(path))


def summarize(df):
    result = df.groupby("Model")[METRICS + ["Runtime_seconds"]].agg(
        ["mean", "std"]
    )
    result.columns = ["_".join(col) for col in result.columns]
    return result.sort_values("Macro_F1_mean", ascending=False).reset_index()


def hosted_runtime(df):
    hosted = df[df["Method"].isin(["scGPT", "Geneformer", "UCE"])]
    return hosted.pivot_table(
        index="Method", columns="Configuration",
        values="Runtime_seconds", aggfunc="mean"
    )
