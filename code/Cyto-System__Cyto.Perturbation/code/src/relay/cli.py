"""Command-line interface for RELAY download, verification, inference, and evaluation."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

from .engine import RelayEngine, verify_manifest
from .hub import DEFAULT_HF_REPO, download_checkpoint
from .metrics import (
    compute_binary_metrics,
    compute_three_class_metrics,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
)


def _read_pairs(path: Path) -> list[tuple[str, str]]:
    if path.suffix.lower() == ".json":
        payload = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(payload, dict) and "pairs" in payload:
            return [(row["perturbation"], row["gene"]) for row in payload["pairs"]]
        if isinstance(payload, dict) and "perturbation" in payload and "genes" in payload:
            return [(payload["perturbation"], g) for g in payload["genes"]]
        if isinstance(payload, list):
            return [(row["perturbation"], row["gene"]) for row in payload]
        raise ValueError("Unsupported JSON input format")
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        pert_col = "perturbation" if "perturbation" in cols else ("pert" if "pert" in cols else None)
        if pert_col is None or "gene" not in cols:
            raise ValueError("CSV input must contain columns (perturbation|pert) and gene")
        return [(row[pert_col], row["gene"]) for row in reader]


def _write_output(path: Path | None, rows: list[dict[str, object]], warnings: list[str]) -> None:
    if path is None:
        print(json.dumps({"results": rows, "warnings": warnings}, ensure_ascii=False, indent=2))
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() == ".json":
        path.write_text(
            json.dumps({"results": rows, "warnings": warnings}, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        return
    fieldnames = ["perturbation", "gene", "de_score", "dir_score", "is_de", "direction", "label"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _load_gold_csv(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        pert_col = "perturbation" if "perturbation" in cols else ("pert" if "pert" in cols else None)
        if pert_col is None or "gene" not in cols or "label" not in cols:
            raise ValueError(f"{path} must contain columns (perturbation|pert), gene, and label")
        perts, genes, labels = [], [], []
        for row in reader:
            perts.append(row[pert_col].strip().upper())
            genes.append(row["gene"].strip().upper())
            labels.append(int(float(row["label"])))
    return perts, genes, np.asarray(labels, dtype=np.int8)


def _parse_bool_pred(raw: str, task: str) -> int:
    val = raw.strip().lower()
    if task == "dir" and val in ("up", "down"):
        return 1 if val == "up" else 0
    if val in ("true", "1", "yes"):
        return 1
    if val in ("false", "0", "no"):
        return 0
    return int(float(val))


def _load_pred_csv(path: Path, *, task: str) -> dict[tuple[str, str], tuple[float, int]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        pert_col = "perturbation" if "perturbation" in cols else ("pert" if "pert" in cols else None)
        if pert_col is None or "gene" not in cols:
            raise ValueError(f"{path} must contain columns (perturbation|pert) and gene")

        score_col = next(
            (
                c
                for c in (
                    f"{task}_score",
                    "score",
                    "prob",
                    "logit",
                )
                if c in cols
            ),
            None,
        )
        pred_col = next(
            (
                c
                for c in (
                    "is_de" if task == "de" else "direction",
                    f"{task}_pred",
                    f"{task}_prediction",
                    "pred",
                    "prediction",
                    "label",
                )
                if c in cols
            ),
            None,
        )
        if pred_col is None:
            raise ValueError(f"{path} missing prediction column for task={task}")

        mapping: dict[tuple[str, str], tuple[float, int]] = {}
        for row in reader:
            key = (row[pert_col].strip().upper(), row["gene"].strip().upper())
            pred = _parse_bool_pred(row[pred_col], task)
            score = float(row[score_col]) if score_col is not None else float(pred)
            mapping[key] = (score, pred)
    return mapping


def _run_evaluate(args: argparse.Namespace) -> int:
    perts, genes, y_true = _load_gold_csv(args.gold)
    if args.task == "three_class":
        label_map = {"non_de": 0, "ns": 0, "0": 0, "down": 1, "1": 1, "up": 2, "2": 2}
        with args.pred.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            cols = set(reader.fieldnames or [])
            pert_col = "perturbation" if "perturbation" in cols else "pert"
            pred_col = "label" if "label" in cols else ("prediction" if "prediction" in cols else "pred")
            pmap = {
                (r[pert_col].strip().upper(), r["gene"].strip().upper()): label_map[r[pred_col].strip().lower()]
                for r in reader
            }
        y_pred = np.asarray([pmap[(p, g)] for p, g in zip(perts, genes)], dtype=np.int8)
        report: dict[str, object] = {
            "task": "three_class",
            "metrics": compute_three_class_metrics(y_true, y_pred),
        }
    else:
        pmap = _load_pred_csv(args.pred, task=args.task)
        scores = np.empty(len(y_true), dtype=np.float64)
        preds = np.empty(len(y_true), dtype=np.int8)
        for idx, (p, g) in enumerate(zip(perts, genes)):
            if (p, g) not in pmap:
                raise KeyError(f"Prediction CSV missing query pair ({p}, {g})")
            scores[idx], preds[idx] = pmap[(p, g)]

        report = {
            "task": args.task,
            "metrics": compute_binary_metrics(y_true, scores, preds, genes),
        }
        if args.baseline is not None:
            bmap = _load_pred_csv(args.baseline, task=args.task)
            b_scores = np.asarray([bmap[(p, g)][0] for p, g in zip(perts, genes)], dtype=np.float64)
            b_preds = np.asarray([bmap[(p, g)][1] for p, g in zip(perts, genes)], dtype=np.int8)
            report["baseline_metrics"] = compute_binary_metrics(y_true, b_scores, b_preds, genes)
            if args.bootstrap > 0:
                report["paired_bootstrap_vs_baseline"] = paired_bootstrap_perturbqa(
                    {
                        "cell": {
                            "perturbations": perts,
                            "genes": genes,
                            "y_true": y_true,
                            "scores_a": scores,
                            "preds_a": preds,
                            "scores_b": b_scores,
                            "preds_b": b_preds,
                        }
                    },
                    n_replicates=args.bootstrap,
                    seed=args.seed,
                )
        elif args.train is not None:
            _, tr_genes, tr_labels = _load_gold_csv(args.train)
            prior = fit_gene_prior(tr_genes, tr_labels)
            p_scores, p_preds = prior.predict(genes)
            report["gene_prior_metrics"] = compute_binary_metrics(y_true, p_scores, p_preds, genes)
            if args.bootstrap > 0:
                report["paired_bootstrap_vs_gene_prior"] = paired_bootstrap_perturbqa(
                    {
                        "cell": {
                            "perturbations": perts,
                            "genes": genes,
                            "y_true": y_true,
                            "scores_a": scores,
                            "preds_a": preds,
                            "scores_b": p_scores,
                            "preds_b": p_preds,
                        }
                    },
                    n_replicates=args.bootstrap,
                    seed=args.seed,
                )

    text = json.dumps(report, indent=2, ensure_ascii=False)
    print(text)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text + "\n", encoding="utf-8")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="relay", description="RELAY perturbation response predictor & evaluator")
    sub = parser.add_subparsers(dest="command", required=True)

    p_dl = sub.add_parser("download", help="Download a verified RELAY checkpoint from Hugging Face Hub")
    p_dl.add_argument(
        "--checkpoint",
        default="perturbqa-samecell-v1",
        choices=("perturbqa", "perturbqa-samecell-v1", "genetak", "genetak-compounds-v1"),
    )
    p_dl.add_argument("--repo-id", default=DEFAULT_HF_REPO)
    p_dl.add_argument("--output", type=Path, default=None, help="Optional local target directory")
    p_dl.add_argument("--revision", default=None)
    p_dl.add_argument("--token", default=None, help="Optional HF token (for private repos)")

    p_info = sub.add_parser("verify-manifest", help="Verify SHA-256 manifest integrity of a checkpoint directory")
    p_info.add_argument("--model-root", type=Path, required=True)

    p_pred = sub.add_parser("predict", help="Run batch perturbation-gene prediction")
    p_pred.add_argument("--model-root", type=Path, required=True)
    p_pred.add_argument("--cell", required=True)
    p_pred.add_argument("--input", type=Path, required=True, help="CSV (perturbation/pert,gene) or JSON file")
    p_pred.add_argument("--output", type=Path, default=None, help="Output CSV/JSON path (default: stdout JSON)")
    p_pred.add_argument("--threads", type=int, default=8)

    p_eval = sub.add_parser("evaluate", help="Evaluate predictions CSV against gold labels (Macro-F1, WG-BAcc, pgAUROC)")
    p_eval.add_argument("--gold", type=Path, required=True, help="Gold CSV with (pert|perturbation), gene, label")
    p_eval.add_argument("--pred", type=Path, required=True, help="Predictions CSV from `relay predict` or any baseline")
    p_eval.add_argument("--task", choices=("de", "dir", "three_class"), default="de")
    p_eval.add_argument("--baseline", type=Path, default=None, help="Optional baseline predictions CSV for paired bootstrap")
    p_eval.add_argument("--train", type=Path, default=None, help="Optional training CSV to compute empirical gene prior")
    p_eval.add_argument("--bootstrap", type=int, default=2000, help="Bootstrap replicates (0 to disable)")
    p_eval.add_argument("--seed", type=int, default=17)
    p_eval.add_argument("--output", type=Path, default=None)

    args = parser.parse_args(argv)
    if args.command == "download":
        path = download_checkpoint(
            args.checkpoint,
            repo_id=args.repo_id,
            local_dir=args.output,
            revision=args.revision,
            token=args.token,
            verify_sha256=True,
        )
        print(json.dumps({"status": "ok", "checkpoint_dir": str(path)}, indent=2))
        return 0

    if args.command == "verify-manifest":
        manifest = verify_manifest(args.model_root)
        print(
            json.dumps(
                {
                    "status": "ok",
                    "model_version": manifest["model_version"],
                    "perturbation_kind": manifest.get("perturbation_kind", "gene"),
                    "dual_dtype": manifest.get("dual_dtype", "float64"),
                    "cells": list(manifest["cells"]),
                    "files": len(manifest["files"]),
                },
                indent=2,
            )
        )
        return 0

    if args.command == "predict":
        engine = RelayEngine(args.model_root, verify_sha256=True, threads=args.threads)
        pairs = _read_pairs(args.input)
        rows, warnings = engine.predict(args.cell, pairs)
        _write_output(args.output, rows, warnings)
        if warnings and args.output is not None:
            print(f"[relay] warnings: {', '.join(warnings)}", file=sys.stderr)
        return 0

    if args.command == "evaluate":
        return _run_evaluate(args)

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
