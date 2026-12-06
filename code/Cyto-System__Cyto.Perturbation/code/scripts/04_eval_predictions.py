#!/usr/bin/env python3
"""Model-agnostic multi-cell evaluator for comparing ANY perturbation predictor.

Scores one or more cell lines using the dual evaluation framework of Section 3.1
(Global Macro-F1, WG-BAcc, pgBAcc, pgAUROC) and optionally computes 2,000-replicate
paired bootstrap 95% CIs against a baseline method's prediction CSVs or the
empirical training-only Gene Prior.

Example:
  python scripts/04_eval_predictions.py \
    --task de \
    --protocol perturbqa \
    --cells k562 hepg2 jurkat rpe1 \
    --gold-pattern "data/perturbqa/official_{cell}_de_test.csv" \
    --pred-pattern "outputs/relay/{cell}_de_predictions.csv" \
    --baseline-pattern "outputs/summer/{cell}_de_predictions.csv" \
    --report-out outputs/compare_relay_vs_summer.json
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO_SRC = Path(__file__).resolve().parents[1] / "src"
if REPO_SRC.is_dir() and str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from relay import (
    compute_binary_metrics,
    equal_cell_mean,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
    paired_bootstrap_shared_compounds,
)
from relay.cli import _load_gold_csv, _load_pred_csv


def _align_predictions(
    perts: list[str],
    genes: list[str],
    pmap: dict[tuple[str, str], tuple[float, int]],
    *,
    fallback_rate: float | None = None,
) -> tuple[np.ndarray, np.ndarray, int]:
    scores = np.empty(len(perts), dtype=np.float64)
    preds = np.empty(len(perts), dtype=np.int8)
    missing = 0
    fb_label = 1 if (fallback_rate is not None and fallback_rate > 0.5) else 0
    for idx, (p, g) in enumerate(zip(perts, genes)):
        hit = pmap.get((p, g))
        if hit is not None:
            scores[idx], preds[idx] = hit
        else:
            if fallback_rate is None:
                raise KeyError(f"Prediction missing query ({p}, {g}); pass --train-pattern for pooled fallback")
            scores[idx] = fallback_rate
            preds[idx] = fb_label
            missing += 1
    return scores, preds, missing


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", choices=("de", "dir"), required=True)
    parser.add_argument("--protocol", choices=("perturbqa", "genetak"), default="perturbqa")
    parser.add_argument("--cells", nargs="+", required=True, help="Cell names interpolated into {cell}")
    parser.add_argument("--gold-pattern", required=True, help="Path template with {cell}, e.g. data/{cell}_de_test.csv")
    parser.add_argument("--pred-pattern", required=True, help="Model A prediction CSV template with {cell}")
    parser.add_argument("--baseline-pattern", default=None, help="Optional Model B prediction CSV template with {cell}")
    parser.add_argument("--train-pattern", default=None, help="Optional train CSV template (enables Gene Prior & fallback)")
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--report-out", type=Path, default=None)
    args = parser.parse_args()

    per_cell: dict[str, dict[str, object]] = {}
    base_per_cell: dict[str, dict[str, object]] = {}
    boot_cells: dict[str, dict[str, object]] = {}

    for cell in args.cells:
        gold_path = Path(args.gold_pattern.format(cell=cell))
        pred_path = Path(args.pred_pattern.format(cell=cell))
        perts, genes, y_true = _load_gold_csv(gold_path)

        prior = None
        fallback_rate = None
        if args.train_pattern is not None:
            _, tr_genes, tr_labels = _load_gold_csv(Path(args.train_pattern.format(cell=cell)))
            prior = fit_gene_prior(tr_genes, tr_labels)
            fallback_rate = prior.pooled_rate

        pmap = _load_pred_csv(pred_path, task=args.task)
        scores_a, preds_a, missing_a = _align_predictions(perts, genes, pmap, fallback_rate=fallback_rate)
        per_cell[cell] = compute_binary_metrics(y_true, scores_a, preds_a, genes)
        per_cell[cell]["fallback_rows"] = missing_a

        if args.baseline_pattern is not None:
            bmap = _load_pred_csv(Path(args.baseline_pattern.format(cell=cell)), task=args.task)
            scores_b, preds_b, missing_b = _align_predictions(perts, genes, bmap, fallback_rate=fallback_rate)
            base_per_cell[cell] = compute_binary_metrics(y_true, scores_b, preds_b, genes)
            base_per_cell[cell]["fallback_rows"] = missing_b
            boot_cells[cell] = {
                "perturbations": perts,
                "genes": genes,
                "y_true": y_true,
                "scores_a": scores_a,
                "preds_a": preds_a,
                "scores_b": scores_b,
                "preds_b": preds_b,
            }
        elif prior is not None:
            scores_b, preds_b = prior.predict(genes)
            base_per_cell[cell] = compute_binary_metrics(y_true, scores_b, preds_b, genes)
            boot_cells[cell] = {
                "perturbations": perts,
                "genes": genes,
                "y_true": y_true,
                "scores_a": scores_a,
                "preds_a": preds_a,
                "scores_b": scores_b,
                "preds_b": preds_b,
            }

    keys = ("macro_f1", "wg_bacc", "pg_bacc", "pg_auroc", "accuracy")
    report: dict[str, object] = {
        "task": args.task,
        "protocol": args.protocol,
        "cells": args.cells,
        "per_cell": per_cell,
        "equal_cell_mean": equal_cell_mean(per_cell, keys),
    }

    if base_per_cell:
        label = "baseline" if args.baseline_pattern is not None else "gene_prior"
        report[f"{label}_per_cell"] = base_per_cell
        report[f"{label}_equal_cell_mean"] = equal_cell_mean(base_per_cell, keys)
        if args.bootstrap > 0:
            boot_fn = (
                paired_bootstrap_shared_compounds
                if args.protocol == "genetak"
                else paired_bootstrap_perturbqa
            )
            report[f"paired_bootstrap_vs_{label}"] = boot_fn(
                boot_cells, n_replicates=args.bootstrap, seed=args.seed
            )

    text = json.dumps(report, indent=2, ensure_ascii=False)
    print(text)
    if args.report_out is not None:
        args.report_out.parent.mkdir(parents=True, exist_ok=True)
        args.report_out.write_text(text + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
