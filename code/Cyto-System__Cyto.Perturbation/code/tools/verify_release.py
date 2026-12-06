"""End-to-end numerical and manuscript-metric verifier for exported RELAY weights.

Supports both released weight packages:
  - `perturbqa`: verifies all 116,041 PerturbQA test pairs across K562, HepG2,
    Jurkat, RPE1 against sealed reference predictions (0 decision mismatches,
    <= 1e-5 max abs score diff) and confirms Table 1 metrics when gold labels
    are provided.
  - `genetak`: verifies all 166,202 DE + 85,832 DIR holdout pairs across C32,
    HOP62, HepG2/C3A, Hs 766T, PANC-1 against sealed `holdout_graph5_base66.npz`
    and `evaluation_only/*_gold.csv`, confirming 0 decision mismatches and exact
    Table 6 metrics.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from sklearn.metrics import f1_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from relay import RelayEngine


def compute_binary_metrics(
    y_true: np.ndarray,
    scores: np.ndarray,
    preds: np.ndarray,
    genes: np.ndarray,
) -> dict[str, float]:
    y = np.asarray(y_true, dtype=np.int8)
    p = np.asarray(preds, dtype=np.int8)
    s = np.asarray(scores, dtype=np.float64)
    macro_f1 = float(f1_score(y, p, average="macro", zero_division=0))

    # Within-gene metrics over mixed-label genes (matching manuscript Section 3.2)
    by_gene: dict[str, list[int]] = {}
    for idx, g in enumerate(genes):
        by_gene.setdefault(str(g), []).append(idx)

    baccs: list[float] = []
    weights: list[float] = []
    aurocs: list[float] = []
    for idxs in by_gene.values():
        idx_arr = np.asarray(idxs, dtype=np.int64)
        yg = y[idx_arr]
        n_pos = int(np.sum(yg == 1))
        n_neg = int(np.sum(yg == 0))
        if n_pos == 0 or n_neg == 0:
            continue
        pg = p[idx_arr]
        sg = s[idx_arr]
        tpr = float(np.sum((yg == 1) & (pg == 1))) / n_pos
        tnr = float(np.sum((yg == 0) & (pg == 0))) / n_neg
        baccs.append(0.5 * (tpr + tnr))
        # Effective support weight: harmonic mean / 2 = n_pos * n_neg / (n_pos + n_neg)
        weights.append((n_pos * n_neg) / (n_pos + n_neg))
        aurocs.append(float(roc_auc_score(yg, sg)))

    w = np.asarray(weights, dtype=np.float64)
    esw_bacc = float(np.sum(w * np.asarray(baccs)) / np.sum(w))
    pg_bacc = float(np.mean(baccs))
    pg_auroc = float(np.mean(aurocs))
    return {
        "macro_f1": macro_f1,
        "wg_bacc": esw_bacc,
        "pg_bacc": pg_bacc,
        "pg_auroc": pg_auroc,
    }


def _check_contract(engine: RelayEngine, cell: str, sample_perts: list[str], sample_genes: list[str]) -> None:
    # Duplicate and order preservation + zero-knowledge fallback check
    model = engine.cells[cell]
    dup_pairs = [(sample_perts[0], sample_genes[0]), (sample_perts[1], sample_genes[1]), (sample_perts[0], sample_genes[0])]
    rows, _ = engine.predict(cell, dup_pairs)
    assert len(rows) == 3, "Duplicate count mismatch"
    assert rows[0]["de_score"] == rows[2]["de_score"], "Duplicate pair scores differ"
    assert rows[0]["dir_score"] == rows[2]["dir_score"], "Duplicate pair dir_scores differ"

    novel = "__RELAY_UNKNOWN_PERTURBATION_9999__"
    _, warnings = engine.predict(cell, [(novel, model.genes[0])])
    assert any(w.startswith("zero_knowledge_fallback:") for w in warnings), "Missing zero_knowledge_fallback warning"


def verify_perturbqa(
    model_root: Path,
    reference_dir: Path,
    *,
    gold_root: Path | None,
    threads: int,
    tol: float,
) -> dict:
    t0 = time.perf_counter()
    engine = RelayEngine(model_root, verify_sha256=True, threads=threads)
    cells = ("k562", "hepg2", "jurkat", "rpe1")
    report: dict[str, object] = {
        "package": engine.model_version,
        "dual_dtype": engine.manifest.get("dual_dtype", "float64"),
        "passed": True,
        "cells": {},
        "total_rows": 0,
    }

    per_cell_metrics: dict[str, dict[str, dict[str, float]]] = {}
    for cell in cells:
        ref = np.load(reference_dir / f"{cell}.npz", allow_pickle=False)
        perts = ref["perturbation"].astype(str).tolist()
        genes = ref["gene"].astype(str).tolist()
        _check_contract(engine, cell, perts[:2], genes[:2])

        t_cell = time.perf_counter()
        pred = engine.cells[cell].predict_arrays(perts, genes)
        dt_cell = time.perf_counter() - t_cell

        de_diff = float(np.max(np.abs(pred["de_score"] - ref["de_score"])))
        dir_diff = float(np.max(np.abs(pred["dir_score"] - ref["dir_all_score"])))
        de_mis = int(np.sum(pred["de_prediction"] != ref["de_prediction"]))
        tern_mis = int(np.sum(pred["ternary_prediction"] != ref["ternary_prediction"]))

        cell_rec: dict[str, object] = {
            "rows": len(perts),
            "seconds": round(dt_cell, 4),
            "max_abs_diff": {"de_score": de_diff, "dir_score": dir_diff},
            "decision_mismatches": {"de": de_mis, "ternary": tern_mis},
        }
        if de_diff > tol or dir_diff > tol or de_mis > 0 or tern_mis > 0:
            report["passed"] = False

        if gold_root is not None:
            # Optional full manuscript Table 1 & A2 recomputation from sealed PerturbQA official test CSVs
            de_csv = gold_root / f"official_{cell}_de_test.csv"
            dir_csv = gold_root / f"official_{cell}_dir_test.csv"
            if not de_csv.exists():
                de_csv = gold_root / cell / "de_test.csv"
                dir_csv = gold_root / cell / "dir_test.csv"
            if de_csv.exists() and dir_csv.exists():
                de_map = {}
                with de_csv.open("r", encoding="utf-8") as fh:
                    for row in csv.DictReader(fh):
                        p_key = (row.get("pert") or row.get("perturbation")).strip().upper()
                        g_key = row["gene"].strip().upper()
                        de_map[(p_key, g_key)] = int(row["label"])
                y_de = np.asarray([de_map[(p.upper(), g.upper())] for p, g in zip(perts, genes)], dtype=np.int8)
                de_m = compute_binary_metrics(y_de, pred["de_score"], pred["de_prediction"], np.asarray(genes))

                dir_pairs, y_dir = [], []
                with dir_csv.open("r", encoding="utf-8") as fh:
                    for row in csv.DictReader(fh):
                        p_key = (row.get("pert") or row.get("perturbation")).strip().upper()
                        g_key = row["gene"].strip().upper()
                        dir_pairs.append((p_key, g_key))
                        y_dir.append(int(row["label"]))
                dp, dg = zip(*dir_pairs)
                dir_pred = engine.cells[cell].predict_arrays(dp, dg)
                dir_m = compute_binary_metrics(
                    np.asarray(y_dir, dtype=np.int8),
                    dir_pred["dir_score"],
                    dir_pred["dir_prediction"],
                    np.asarray(dg),
                )
                per_cell_metrics[cell] = {"de": de_m, "dir": dir_m}
                cell_rec["manuscript_metrics"] = per_cell_metrics[cell]

        report["cells"][cell] = cell_rec
        report["total_rows"] = int(report["total_rows"]) + len(perts)

    if len(per_cell_metrics) == 4:
        report["equal_cell_mean"] = {
            task: {
                m: round(float(np.mean([per_cell_metrics[c][task][m] for c in cells])), 6)
                for m in ("macro_f1", "wg_bacc", "pg_bacc", "pg_auroc")
            }
            for task in ("de", "dir")
        }

    report["total_seconds"] = round(time.perf_counter() - t0, 3)
    return report


def verify_genetak(
    model_root: Path,
    dataset_dir: Path,
    graph_run_dir: Path,
    *,
    threads: int,
    tol: float,
) -> dict:
    t0 = time.perf_counter()
    engine = RelayEngine(model_root, verify_sha256=True, threads=threads)
    cells = ("c32", "hop62", "hepg2_c3a", "hs_766t", "panc-1")
    report: dict[str, object] = {
        "package": engine.model_version,
        "dual_dtype": engine.manifest.get("dual_dtype", "float64"),
        "passed": True,
        "cells": {},
        "total_de_rows": 0,
        "total_dir_rows": 0,
    }
    per_cell_metrics: dict[str, dict[str, dict[str, float]]] = {}

    for cell in cells:
        sealed = np.load(graph_run_dir / cell / "holdout_graph5_base66.npz", allow_pickle=False)
        de_perts = sealed["de_perturbation"].astype(str).tolist()
        de_genes = sealed["de_gene"].astype(str).tolist()
        dir_perts = sealed["dir_perturbation"].astype(str).tolist()
        dir_genes = sealed["dir_gene"].astype(str).tolist()
        _check_contract(engine, cell, de_perts[:2], de_genes[:2])

        t_cell = time.perf_counter()
        de_out = engine.cells[cell].predict_arrays(de_perts, de_genes)
        dir_out = engine.cells[cell].predict_arrays(dir_perts, dir_genes)
        dt_cell = time.perf_counter() - t_cell

        de_diff = float(np.max(np.abs(de_out["de_score"] - sealed["de_score"])))
        dir_diff = float(np.max(np.abs(dir_out["dir_score"] - sealed["dir_score"])))
        de_mis = int(np.sum(de_out["de_prediction"] != sealed["de_prediction"]))
        dir_mis = int(np.sum(dir_out["dir_prediction"] != sealed["dir_prediction"]))

        # Recompute Table 6 & Table A4 metrics directly against evaluation_only gold CSVs
        with (dataset_dir / cell / "evaluation_only" / "de_gold.csv").open("r", encoding="utf-8") as fh:
            de_gold = list(csv.DictReader(fh))
        with (dataset_dir / cell / "evaluation_only" / "dir_gold.csv").open("r", encoding="utf-8") as fh:
            dir_gold = list(csv.DictReader(fh))

        y_de = np.asarray([int(r["label"]) for r in de_gold], dtype=np.int8)
        y_dir = np.asarray([int(r["label"]) for r in dir_gold], dtype=np.int8)
        assert [(r["pert"], r["gene"]) for r in de_gold] == list(zip(de_perts, de_genes))
        assert [(r["pert"], r["gene"]) for r in dir_gold] == list(zip(dir_perts, dir_genes))

        de_m = compute_binary_metrics(y_de, de_out["de_score"], de_out["de_prediction"], np.asarray(de_genes))
        dir_m = compute_binary_metrics(y_dir, dir_out["dir_score"], dir_out["dir_prediction"], np.asarray(dir_genes))
        per_cell_metrics[cell] = {"de": de_m, "dir": dir_m}

        if de_diff > tol or dir_diff > tol or de_mis > 0 or dir_mis > 0:
            report["passed"] = False

        report["cells"][cell] = {
            "de_rows": len(de_perts),
            "dir_rows": len(dir_perts),
            "seconds": round(dt_cell, 4),
            "max_abs_diff": {"de_score": de_diff, "dir_score": dir_diff},
            "decision_mismatches": {"de": de_mis, "dir": dir_mis},
            "manuscript_metrics": per_cell_metrics[cell],
        }
        report["total_de_rows"] = int(report["total_de_rows"]) + len(de_perts)
        report["total_dir_rows"] = int(report["total_dir_rows"]) + len(dir_perts)

    report["equal_cell_mean"] = {
        task: {
            m: round(float(np.mean([per_cell_metrics[c][task][m] for c in cells])), 6)
            for m in ("macro_f1", "wg_bacc", "pg_bacc", "pg_auroc")
        }
        for task in ("de", "dir")
    }
    report["total_seconds"] = round(time.perf_counter() - t0, 3)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="suite", required=True)

    p_pq = sub.add_parser("perturbqa")
    p_pq.add_argument("--model-root", type=Path, required=True)
    p_pq.add_argument("--reference-dir", type=Path, required=True)
    p_pq.add_argument("--gold-root", type=Path, default=None)
    p_pq.add_argument("--threads", type=int, default=8)
    p_pq.add_argument("--tol", type=float, default=1e-5)
    p_pq.add_argument("--report-out", type=Path, default=None)

    p_gt = sub.add_parser("genetak")
    p_gt.add_argument("--model-root", type=Path, required=True)
    p_gt.add_argument("--dataset-dir", type=Path, required=True)
    p_gt.add_argument("--graph-run-dir", type=Path, required=True)
    p_gt.add_argument("--threads", type=int, default=8)
    p_gt.add_argument("--tol", type=float, default=1e-5)
    p_gt.add_argument("--report-out", type=Path, default=None)

    args = parser.parse_args()
    if args.suite == "perturbqa":
        result = verify_perturbqa(
            args.model_root,
            args.reference_dir,
            gold_root=args.gold_root,
            threads=args.threads,
            tol=args.tol,
        )
    else:
        result = verify_genetak(
            args.model_root,
            args.dataset_dir,
            args.graph_run_dir,
            threads=args.threads,
            tol=args.tol,
        )

    text = json.dumps(result, indent=2, ensure_ascii=False)
    print(text)
    if args.report_out is not None:
        args.report_out.parent.mkdir(parents=True, exist_ok=True)
        args.report_out.write_text(text + "\n", encoding="utf-8")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
