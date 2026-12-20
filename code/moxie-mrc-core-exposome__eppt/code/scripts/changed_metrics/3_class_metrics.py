"""3-class (up / down / none) gene-level evaluation of perturbation prediction methods.

Reads the per-cell x per-gene LFC parquets dumped from the LODO training runs
(``{drug}__{method}.parquet``: one row per held-out cell, ``true_LFC_{gene}`` /
``pred_LFC_{gene}`` column pairs) and scores every (method, drug) pair as a
3-class gene-classification task.

Gene rows: per-cell values are averaged to one mean profile per gene
(``true_lfc`` / ``pred_lfc``) -- the ``compute_deg_metrics`` convention
("average predicted and true LFC over its cells").  The identical rule is
applied to labels AND predictions:

    class(x) = "up"   if x >  threshold
               "down" if x < -threshold
               "none" otherwise

Default threshold 1.0 (the LFC up/down-tail cutoff), overridable with
``--threshold``; the same threshold is never applied differently to
labels vs predictions.  ``n_true_up`` / ``n_true_down`` cross-check the
``n_true_up`` / ``n_true_down`` columns of ``lodo_per_drug_metrics.csv``.

Outputs (in ``--output-dir``)
-----------------------------
    metrics_per_drug.csv           long: method, drug, per-class F1, macro F1,
                                   MCC, predicted and true class counts
    metrics_summary.csv            wide: <metric>_mean / <metric>_std per method
    metrics_summary_merged.csv     one "0.5061 +/- 0.0289" string per metric
    confusion_matrices.csv         long: method, drug, true_class, pred_class, count
    confusion_matrix_summary.csv   (method, true_class, pred_class) count mean/std

Usage
-----
    python scripts/model_result_comparison/three_class_gene_metrics.py
    python scripts/model_result_comparison/three_class_gene_metrics.py \
        --parquet-dir model_output/baseline_comparison/per_cell_gene_lfc \
        --output-dir model_output/baseline_comparison/gene_class_metrics \
        --threshold 1.0

Deterministic: no randomness anywhere.
"""

import argparse
import glob
import os
import sys
import warnings

import numpy as np
import pandas as pd
from sklearn.metrics import confusion_matrix, f1_score, matthews_corrcoef

LABELS: list[str] = ["up", "down", "none"]

# Print order for the method column; unknown methods follow, sorted by name.
METHOD_ORDER: tuple[str, ...] = (
    "eppt",
    "no_change",
    "context_mean",
    "scgpt_knn",
    "pca_knn",
    "random_knn",
    "string_gnn",
)

DEFAULT_PARQUET_DIR = "model_output/baseline_comparison/per_cell_gene_lfc"
DEFAULT_OUTPUT_DIR = "model_output/baseline_comparison/gene_class_metrics"

PER_DRUG_METRICS: tuple[str, ...] = (
    "f1_up",
    "f1_down",
    "f1_none",
    "macro_f1",
    "mcc",
    "n_pred_up",
    "n_pred_down",
    "n_pred_none",
    "n_true_up",
    "n_true_down",
    "n_true_none",
)
PER_DRUG_COLUMNS: list[str] = ["method", "drug"] + list(PER_DRUG_METRICS)

COUNT_METRICS: tuple[str, ...] = (
    "n_pred_up",
    "n_pred_down",
    "n_pred_none",
    "n_true_up",
    "n_true_down",
    "n_true_none",
    "n_changed_up",
    "n_changed_down",
)
SCORE_METRICS: tuple[str, ...] = ("f1_up", "f1_down", "f1_none", "macro_f1", "mcc")
SUMMARY_METRICS: tuple[str, ...] = SCORE_METRICS + COUNT_METRICS

OUTPUT_FILES: tuple[str, ...] = (
    "metrics_per_drug.csv",
    "metrics_summary.csv",
    "metrics_summary_merged.csv",
    "confusion_matrices.csv",
    "confusion_matrix_summary.csv",
)


def _warn(message: str) -> None:
    """Print a warning to stderr (sanity checks never crash)."""
    print(f"WARNING: {message}", file=sys.stderr)


def classify_lfc(x: np.ndarray, threshold: float = 1.0) -> np.ndarray:
    """Map LFC values to class labels with the shared threshold rule.

    ``up`` if x > threshold, ``down`` if x < -threshold, ``none`` otherwise.
    Applied identically to true and predicted LFC.
    """
    if threshold < 0:
        raise ValueError(f"threshold must be >= 0, got {threshold}")
    x = np.asarray(x, dtype=np.float64)
    return np.where(x > threshold, "up", np.where(x < -threshold, "down", "none"))


def compute_drug_metrics(
    true_lfc: np.ndarray, pred_lfc: np.ndarray, threshold: float = 1.0
) -> dict[str, float | int]:
    """3-class gene metrics for one (method, drug) pair.

    ``true_lfc`` and ``pred_lfc`` are per-gene mean LFC profiles (one row per
    gene).  Both are classified with the IDENTICAL rule -- ``up`` above
    ``+threshold``, ``down`` below ``-threshold``, ``none`` otherwise -- and
    scored with fixed label order ``["up", "down", "none"]``.

    Parameters
    ----------
    true_lfc : np.ndarray, shape [n_genes]
        Per-gene true LFC (mean profile across the drug's cells).
    pred_lfc : np.ndarray, shape [n_genes]
        Per-gene predicted LFC (mean profile across the drug's cells).
    threshold : float, default 1.0
        Symmetric LFC threshold used for BOTH sides.

    Returns
    -------
    dict
        f1_up, f1_down, f1_none (sklearn f1_score, labels=LABELS,
        average=None, zero_division=0), macro_f1 (average="macro",
        zero_division=0), mcc (matthews_corrcoef, NaN when the true OR
        predicted labels contain only one class), and the class counts
        n_pred_up/down/none and n_true_up/down/none.

    Examples
    --------
    Four genes, threshold 1.0.  True classes are up/down/none/up;
    predicted classes are up/down/none/down (gene 4 flips up -> down):

    >>> import numpy as np
    >>> m = compute_drug_metrics(
    ...     np.array([2.0, -2.0, 0.0, 2.0]),
    ...     np.array([1.5, -1.5, 0.5, -2.0]),
    ... )
    >>> round(m["f1_up"], 4), round(m["f1_down"], 4), round(m["f1_none"], 4)
    (0.6667, 0.6667, 1.0)
    >>> round(m["macro_f1"], 4)
    0.7778
    >>> m["n_true_up"], m["n_pred_down"]
    (2, 2)

    (f1_up = 2*1*0.5/(1+0.5) = 0.6667 from TP=1/FP=0/FN=1;
    f1_down = 2*0.5*1/(0.5+1) = 0.6667 from TP=1/FP=1/FN=0;
    f1_none = 1.0; macro_f1 = (2/3 + 2/3 + 1)/3 = 0.7778.)
    """
    true = np.asarray(true_lfc, dtype=np.float64).ravel()
    pred = np.asarray(pred_lfc, dtype=np.float64).ravel()
    if true.shape != pred.shape:
        raise ValueError(f"shape mismatch: true {true.shape} vs pred {pred.shape}")

    y_true = classify_lfc(true, threshold)
    y_pred = classify_lfc(pred, threshold)

    f1 = f1_score(y_true, y_pred, labels=LABELS, average=None, zero_division=0)
    macro_f1 = f1_score(y_true, y_pred, labels=LABELS, average="macro", zero_division=0)
    if len(np.unique(y_true)) < 2 or len(np.unique(y_pred)) < 2:
        mcc = float("nan")  # spec: NaN (not 0.0) for single-class labels
    else:
        mcc = float(matthews_corrcoef(y_true, y_pred))

    out: dict[str, float | int] = {
        "f1_up": float(f1[0]),
        "f1_down": float(f1[1]),
        "f1_none": float(f1[2]),
        "macro_f1": float(macro_f1),
        "mcc": mcc,
    }
    for label in LABELS:
        out[f"n_pred_{label}"] = int((y_pred == label).sum())
        out[f"n_true_{label}"] = int((y_true == label).sum())
    return out


def confusion_counts(y_true: np.ndarray, y_pred: np.ndarray) -> np.ndarray:
    """3x3 confusion matrix with rows = true class, cols = predicted class."""
    return confusion_matrix(y_true, y_pred, labels=LABELS)


def _parquet_columns(path: str) -> list[str]:
    """Column names of a parquet file without reading its data."""
    try:
        import pyarrow.parquet as pq

        return list(pq.read_schema(path).names)
    except ImportError:  # pragma: no cover - engine without pyarrow
        return list(pd.read_parquet(path).columns)


def load_gene_rows(path: str) -> tuple[np.ndarray, np.ndarray]:
    """Reduce one per-cell x per-gene parquet to per-gene mean profiles.

    Averages ``true_LFC_{gene}`` and ``pred_LFC_{gene}`` over the file's cells
    (the ``compute_deg_metrics`` per-drug convention: "average predicted and
    true LFC over its cells").  The true and pred column blocks are read in
    two passes so peak memory holds one block at a time.

    Returns
    -------
    (true_lfc, pred_lfc) : tuple[np.ndarray, np.ndarray]
        Shape [n_genes] each; empty arrays when the file has no gene columns.
    """
    names = _parquet_columns(path)
    tcols = [c for c in names if c.startswith("true_LFC_")]
    pcols = [c for c in names if c.startswith("pred_LFC_")]
    genes_t = [c[len("true_LFC_") :] for c in tcols]
    genes_p = [c[len("pred_LFC_") :] for c in pcols]
    if genes_t != genes_p:
        raise ValueError(f"true/pred gene order mismatch in {path}")
    if not tcols:
        return np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.float64)

    true_lfc = (
        pd.read_parquet(path, columns=tcols).to_numpy().mean(axis=0, dtype=np.float64)
    )
    pred_lfc = (
        pd.read_parquet(path, columns=pcols).to_numpy().mean(axis=0, dtype=np.float64)
    )
    return true_lfc, pred_lfc


def check_sanity(method: str, drug: str, pred_lfc: np.ndarray, cm: np.ndarray) -> None:
    """Sanity checks that warn on stderr and never raise.

    ``no_change`` is expected to predict a constant score (near-zero pred
    variance per drug is fine); its confusion matrix must be degenerate --
    all mass in one predicted column -- otherwise warn.
    """
    if method == "no_change" and int(cm.sum()) > 0:
        n_pred_columns = int(np.count_nonzero(cm.sum(axis=0)))
        if n_pred_columns != 1:
            _warn(
                f"{drug}/{method}: confusion matrix is NOT degenerate -- mass in "
                f"{n_pred_columns} predicted columns (expected 1); "
                f"pred std = {float(np.std(pred_lfc)):.3g}"
            )


def evaluate_pair(
    path: str, drug: str, method: str, threshold: float
) -> tuple[dict[str, float | int], np.ndarray]:
    """Per-(method, drug) metrics row plus its 3x3 confusion matrix."""
    true_lfc, pred_lfc = load_gene_rows(path)
    if true_lfc.size == 0:
        _warn(f"{drug}/{method}: zero genes -- metrics recorded as NaN")
        row: dict[str, float | int] = {"method": method, "drug": drug}
        row.update({m: float("nan") for m in SCORE_METRICS})
        row.update({m: 0 for m in COUNT_METRICS[:6]})
        return row, np.zeros((len(LABELS), len(LABELS)), dtype=int)
    if true_lfc.size < 100:
        _warn(f"{drug}/{method}: only {true_lfc.size} gene rows (< 100)")

    y_true = classify_lfc(true_lfc, threshold)
    y_pred = classify_lfc(pred_lfc, threshold)
    row = {"method": method, "drug": drug}
    row.update(compute_drug_metrics(true_lfc, pred_lfc, threshold))
    cm = confusion_counts(y_true, y_pred)
    check_sanity(method, drug, pred_lfc, cm)
    return row, cm


def nan_mean(values: pd.Series) -> float:
    """np.nanmean over one (method, metric) column across drugs."""
    return float(np.nanmean(np.asarray(values, dtype=np.float64)))


def nan_std(values: pd.Series) -> float:
    """np.nanstd (ddof=1, sample std) across drugs."""
    return float(np.nanstd(np.asarray(values, dtype=np.float64), ddof=1))


def aggregate_summary(per_drug: pd.DataFrame) -> pd.DataFrame:
    """Wide per-method summary: <metric>_mean / <metric>_std across drugs.

    ``n_changed_up`` / ``n_changed_down`` are the true counts (n_true_up /
    n_true_down) aggregated under the changed-gene names.  NaNs are skipped
    (np.nanmean / np.nanstd), so e.g. an all-NaN mcc stays NaN.
    """
    df = per_drug.copy()
    df["n_changed_up"] = df["n_true_up"]
    df["n_changed_down"] = df["n_true_down"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns
        agg = df.groupby("method", sort=False)[list(SUMMARY_METRICS)].agg(
            [nan_mean, nan_std]
        )
    # pandas labels the agg sub-columns with the function NAMES (strings like
    # "nan_mean") in current versions, but with the callables themselves in
    # older ones -- normalise either convention to the mean/std suffix.
    stat_of = {"nan_mean": "mean", "nan_std": "std"}
    agg.columns = [
        f"{metric}_{stat_of[getattr(fn, '__name__', fn)]}" for metric, fn in agg.columns
    ]
    columns = [
        f"{metric}_{stat}" for metric in SUMMARY_METRICS for stat in ("mean", "std")
    ]
    return agg.reset_index()[["method"] + columns]


def make_merged_summary(summary: pd.DataFrame) -> pd.DataFrame:
    """One 'mean +/- std' string per metric (counts 2 dp, F1/MCC 4 dp)."""
    rows: list[dict[str, str]] = []
    for _, r in summary.iterrows():
        out: dict[str, str] = {"method": r["method"]}
        for metric in SUMMARY_METRICS:
            decimals = 2 if metric in COUNT_METRICS else 4
            out[metric] = (
                f"{r[f'{metric}_mean']:.{decimals}f} ± "
                f"{r[f'{metric}_std']:.{decimals}f}"
            )
        rows.append(out)
    return pd.DataFrame(rows, columns=["method"] + list(SUMMARY_METRICS))


def confusion_long_frame(records: list[dict]) -> pd.DataFrame:
    """Long confusion table: method, drug, true_class, pred_class, count."""
    return pd.DataFrame(
        records, columns=["method", "drug", "true_class", "pred_class", "count"]
    )


def confusion_summary_frame(conf_long: pd.DataFrame) -> pd.DataFrame:
    """One row per (method, true_class, pred_class); count mean/std across drugs."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        agg = conf_long.groupby(["method", "true_class", "pred_class"], sort=False)[
            "count"
        ].agg([nan_mean, nan_std])
    agg.columns = ["count_mean", "count_std"]
    return agg.reset_index()


def _method_rank(method: str) -> int:
    return METHOD_ORDER.index(method) if method in METHOD_ORDER else len(METHOD_ORDER)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=(
            "3-class (up/down/none) gene-level evaluation of perturbation "
            "prediction methods from the {drug}__{method}.parquet LFC tables."
        )
    )
    parser.add_argument(
        "--parquet-dir",
        default=DEFAULT_PARQUET_DIR,
        help=f"Directory of {{drug}}__{{method}}.parquet tables (default: {DEFAULT_PARQUET_DIR})",
    )
    parser.add_argument(
        "--output-dir",
        default=DEFAULT_OUTPUT_DIR,
        help=f"Directory for the five output CSVs (default: {DEFAULT_OUTPUT_DIR})",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=1.0,
        help="LFC threshold applied identically to true_lfc and pred_lfc (default: 1.0)",
    )
    args = parser.parse_args(argv)
    if args.threshold < 0:
        parser.error("--threshold must be >= 0")

    files = sorted(glob.glob(os.path.join(args.parquet_dir, "*.parquet")))
    if not files:
        raise SystemExit(f"No *.parquet files found in {args.parquet_dir}")

    rows: list[dict] = []
    cm_records: list[dict] = []
    for path in files:
        stem = os.path.basename(path)[: -len(".parquet")]
        if "__" not in stem:
            _warn(f"{stem}: cannot split into drug__method -- skipped")
            continue
        drug, method = stem.split("__", 1)
        row, cm = evaluate_pair(path, drug, method, args.threshold)
        rows.append(row)
        for i, true_class in enumerate(LABELS):
            for j, pred_class in enumerate(LABELS):
                cm_records.append(
                    {
                        "method": method,
                        "drug": drug,
                        "true_class": true_class,
                        "pred_class": pred_class,
                        "count": int(cm[i, j]),
                    }
                )
        print(f"  done {stem}", flush=True)

    # Deterministic row order: repo METHOD_ORDER, then drug name.
    per_drug = pd.DataFrame(rows, columns=PER_DRUG_COLUMNS)
    per_drug["_rank"] = per_drug["method"].map(_method_rank)
    per_drug = (
        per_drug.sort_values(["_rank", "drug"], kind="mergesort")
        .drop(columns="_rank")
        .reset_index(drop=True)
    )

    summary = aggregate_summary(per_drug)
    merged = make_merged_summary(summary)
    conf_long = confusion_long_frame(cm_records)
    conf_summary = confusion_summary_frame(conf_long)

    os.makedirs(args.output_dir, exist_ok=True)
    outputs = {
        "metrics_per_drug.csv": per_drug,
        "metrics_summary.csv": summary,
        "metrics_summary_merged.csv": merged,
        "confusion_matrices.csv": conf_long,
        "confusion_matrix_summary.csv": conf_summary,
    }
    for name, frame in outputs.items():
        frame.to_csv(
            os.path.join(args.output_dir, name), index=False, encoding="utf-8-sig"
        )

    print("\n=== 3-CLASS GENE METRICS (mean ± std across drugs) ===")
    print(merged.to_string(index=False))
    for name in OUTPUT_FILES:
        print(f"saved: {os.path.join(args.output_dir, name)}")


if __name__ == "__main__":
    main()
