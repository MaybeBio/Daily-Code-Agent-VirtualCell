"""Scoring for cell type prediction."""

from __future__ import annotations

from typing import Sequence

import pandas as pd


def confusion(truth: Sequence[str], pred: Sequence[str]) -> pd.DataFrame:
    """Rows are true classes, columns are predicted classes, values are counts."""
    return pd.crosstab(
        pd.Series(list(truth), name="true"),
        pd.Series(list(pred), name="predicted"),
    )


def per_class(truth: Sequence[str], pred: Sequence[str]) -> pd.DataFrame:
    """Precision, recall, F1 and cell count for every true class."""
    t = pd.Series(list(truth))
    p = pd.Series(list(pred))
    rows = []
    for label in sorted(t.unique()):
        tp = int(((t == label) & (p == label)).sum())
        n_true = int((t == label).sum())
        n_pred = int((p == label).sum())
        precision = tp / n_pred if n_pred else 0.0
        recall = tp / n_true if n_true else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        rows.append(
            {"class": label, "precision": precision, "recall": recall, "f1": f1, "cells": n_true}
        )
    return pd.DataFrame(rows).set_index("class")


def summary(truth: Sequence[str], pred: Sequence[str]) -> dict[str, float]:
    """Accuracy and macro F1. Macro F1 weighs every true class equally."""
    t = pd.Series(list(truth))
    p = pd.Series(list(pred))
    if len(t) == 0:
        raise ValueError("no cells to score")
    return {
        "cells": float(len(t)),
        "accuracy": float((t == p).mean()),
        "macro_f1": float(per_class(truth, pred)["f1"].mean()),
    }
