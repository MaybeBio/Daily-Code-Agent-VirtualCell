#!/usr/bin/env python3
"""End-to-end PerturbQA evaluation script reproducing Table 1, Table A1, and Table A2.

Runs a verified `relay-perturbqa-samecell-v1` checkpoint (local path or auto-downloaded
from Hugging Face `KassdinZheng/Cyto.Perturbation`) on the official PerturbQA test
splits across K562, HepG2, Jurkat, and RPE1 (116,041 DE / 16,208 DIR queries).

Computes:
  - Per-cell and equal-cell-mean DE & DIR: Macro-F1, WG-BAcc, pgBAcc, pgAUROC, Accuracy
  - Joint three-class Macro-F1 (non-DE / down / up)
  - Optional training-only empirical Gene Prior baseline + 2,000-rep paired bootstrap CIs
  - Optional per-cell prediction CSV export for downstream error analysis
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

# Allow running directly from repo root without editable install
REPO_SRC = Path(__file__).resolve().parents[1] / "src"
if REPO_SRC.is_dir() and str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from relay import (
    DEFAULT_HF_REPO,
    RelayEngine,
    compute_binary_metrics,
    compute_three_class_metrics,
    equal_cell_mean,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
)

CELLS = ("k562", "hepg2", "jurkat", "rpe1")

# Manuscript Table 1 targets (equal-cell mean across the four cell lines)
TABLE1_EXPECTED = {
    "de": {"macro_f1": 0.8941, "wg_bacc": 0.6574, "pg_bacc": 0.6475, "pg_auroc": 0.7732},
    "dir": {"macro_f1": 0.8722, "wg_bacc": 0.7672, "pg_bacc": 0.7159, "pg_auroc": 0.8611},
}


def _find_split_csv(data_root: Path, cell: str, task: str, split: str) -> tuple[Path, str | None] | None:
    """Locate official PerturbQA CSVs across standard separate or combined-split layouts."""
    separate_candidates = [
        data_root / f"official_{cell}_{task}_{split}.csv",
        data_root / cell / f"{task}_{split}.csv",
        data_root / f"{cell}_{task}_{split}.csv",
        data_root / f"{cell}-{task}-{split}.csv",
        data_root / "data" / f"{cell}-{task}-{split}.csv",
        data_root / "data" / "splits" / f"{cell}_{task}_{split}.csv",
        data_root / "splits" / f"{cell}_{task}_{split}.csv",
    ]
    for path in separate_candidates:
        if path.is_file():
            return path, None

    combined_candidates = [
        data_root / f"{cell}-{task}.csv",
        data_root / f"{cell}_{task}.csv",
        data_root / "data" / f"{cell}-{task}.csv",
        data_root / "data" / f"{cell}_{task}.csv",
        data_root / "splits" / f"{cell}-{task}.csv",
        data_root / "splits" / f"{cell}_{task}.csv",
    ]
    for path in combined_candidates:
        if path.is_file():
            return path, split
    return None


def _load_split(path: Path, *, split_filter: str | None = None) -> tuple[list[str], list[str], np.ndarray]:
    perts, genes, labels = [], [], []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        pert_col = "pert" if "pert" in cols else ("perturbation" if "perturbation" in cols else None)
        if pert_col is None or "gene" not in cols or "label" not in cols:
            raise ValueError(f"{path} must contain columns (pert|perturbation), gene, and label")
        if split_filter is not None and "split" not in cols:
            raise ValueError(f"{path} must contain a 'split' column when filtering for split={split_filter!r}")
        for row in reader:
            if split_filter is not None and row["split"].strip().lower() != split_filter:
                continue
            perts.append(row[pert_col].strip().upper())
            genes.append(row["gene"].strip().upper())
            labels.append(int(float(row["label"])))
    return perts, genes, np.asarray(labels, dtype=np.int8)


def _format_markdown_table(report: dict) -> str:
    lines = [
        "| Cell Line | DE Macro-F1 | DE WG-BAcc | DE pgBAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgBAcc | DIR pgAUROC | 3-Class F1 |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cell in CELLS:
        c = report["per_cell"][cell]
        de, dr = c["de"], c["dir"]
        t3 = c.get("three_class", {}).get("macro_f1", float("nan"))
        lines.append(
            f"| {cell.upper()} | {de['macro_f1']:.4f} | {de['wg_bacc']:.4f} | {de['pg_bacc']:.4f} | {de['pg_auroc']:.4f} "
            f"| {dr['macro_f1']:.4f} | {dr['wg_bacc']:.4f} | {dr['pg_bacc']:.4f} | {dr['pg_auroc']:.4f} | {t3:.4f} |"
        )
    mean = report["equal_cell_mean"]
    de_m, dr_m = mean["de"], mean["dir"]
    t3_m = mean.get("three_class", {}).get("macro_f1", float("nan"))
    lines.append(
        f"| **Mean (RELAY)** | **{de_m['macro_f1']:.4f}** | **{de_m['wg_bacc']:.4f}** | **{de_m['pg_bacc']:.4f}** | **{de_m['pg_auroc']:.4f}** "
        f"| **{dr_m['macro_f1']:.4f}** | **{dr_m['wg_bacc']:.4f}** | **{dr_m['pg_bacc']:.4f}** | **{dr_m['pg_auroc']:.4f}** | **{t3_m:.4f}** |"
    )
    if "gene_prior_equal_cell_mean" in report:
        gp = report["gene_prior_equal_cell_mean"]
        lines.append(
            f"| Gene Prior | {gp['de']['macro_f1']:.4f} | {gp['de']['wg_bacc']:.4f} | {gp['de']['pg_bacc']:.4f} | {gp['de']['pg_auroc']:.4f} "
            f"| {gp['dir']['macro_f1']:.4f} | {gp['dir']['wg_bacc']:.4f} | {gp['dir']['pg_bacc']:.4f} | {gp['dir']['pg_auroc']:.4f} | — |"
        )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--model-root",
        default="perturbqa-samecell-v1",
        help="Local checkpoint path OR HF checkpoint name (default: perturbqa-samecell-v1)",
    )
    parser.add_argument("--repo-id", default=DEFAULT_HF_REPO, help="Hugging Face repo ID if auto-downloading")
    parser.add_argument("--data-root", type=Path, required=True, help="Directory containing official PerturbQA split CSVs")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--bootstrap", type=int, default=2000, help="Paired bootstrap replicates vs Gene Prior (0 to skip)")
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--save-preds-dir", type=Path, default=None, help="Optional directory to write per-cell prediction CSVs")
    parser.add_argument("--report-out", type=Path, default=None, help="Optional output JSON report path")
    parser.add_argument(
        "--check-manuscript-targets",
        action="store_true",
        help="Assert equal-cell mean matches Table 1 within 0.0005 tolerance",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    engine = RelayEngine.from_pretrained(
        args.model_root,
        repo_id=args.repo_id,
        verify_sha256=True,
        threads=args.threads,
    )

    per_cell: dict[str, dict[str, object]] = {}
    gp_per_cell: dict[str, dict[str, object]] = {}
    boot_de: dict[str, dict[str, object]] = {}
    boot_dir: dict[str, dict[str, object]] = {}
    total_de_rows = 0
    total_dir_rows = 0

    for cell in CELLS:
        de_test_loc = _find_split_csv(args.data_root, cell, "de", "test")
        dir_test_loc = _find_split_csv(args.data_root, cell, "dir", "test")
        if de_test_loc is None or dir_test_loc is None:
            raise FileNotFoundError(
                f"Missing PerturbQA test CSVs for {cell} under {args.data_root}. "
                f"Expected e.g. official_{cell}_{{de,dir}}_test.csv, {cell}/{{de,dir}}_test.csv, or data/{cell}-{{de,dir}}.csv"
            )

        de_perts, de_genes, y_de = _load_split(de_test_loc[0], split_filter=de_test_loc[1])
        dir_perts, dir_genes, y_dir = _load_split(dir_test_loc[0], split_filter=dir_test_loc[1])
        total_de_rows += len(y_de)
        total_dir_rows += len(y_dir)

        t_cell = time.perf_counter()
        de_out = engine.cells[cell].predict_arrays(de_perts, de_genes)
        dir_out = engine.cells[cell].predict_arrays(dir_perts, dir_genes)
        dt_cell = time.perf_counter() - t_cell

        de_metrics = compute_binary_metrics(y_de, de_out["de_score"], de_out["de_prediction"], de_genes)
        dir_metrics = compute_binary_metrics(y_dir, dir_out["dir_score"], dir_out["dir_prediction"], dir_genes)

        # Build ground-truth 3-class labels (0=non_de, 1=down, 2=up) on DE test rows
        dir_truth_map = {(p, g): int(lbl) for p, g, lbl in zip(dir_perts, dir_genes, y_dir)}
        y_tern = np.zeros(len(y_de), dtype=np.int8)
        for idx, (p, g, is_de_true) in enumerate(zip(de_perts, de_genes, y_de)):
            if int(is_de_true) == 1:
                y_tern[idx] = 2 if dir_truth_map.get((p, g), 0) == 1 else 1
        tern_metrics = compute_three_class_metrics(y_tern, de_out["ternary_prediction"])

        per_cell[cell] = {
            "seconds": round(dt_cell, 4),
            "de": de_metrics,
            "dir": dir_metrics,
            "three_class": tern_metrics,
            "fallback_perturbations": list(de_out["fallback"]),
        }

        if args.save_preds_dir is not None:
            args.save_preds_dir.mkdir(parents=True, exist_ok=True)
            labels_str = ("non_de", "down", "up")
            for task_name, p_list, g_list, out_dict in (
                ("de", de_perts, de_genes, de_out),
                ("dir", dir_perts, dir_genes, dir_out),
            ):
                out_csv = args.save_preds_dir / f"{cell}_{task_name}_predictions.csv"
                with out_csv.open("w", encoding="utf-8", newline="") as fh:
                    writer = csv.writer(fh)
                    writer.writerow(["perturbation", "gene", "de_score", "dir_score", "is_de", "direction", "label"])
                    for i, (p, g) in enumerate(zip(p_list, g_list)):
                        writer.writerow(
                            [
                                p,
                                g,
                                f"{float(out_dict['de_score'][i]):.8f}",
                                f"{float(out_dict['dir_score'][i]):.8f}",
                                int(out_dict["de_prediction"][i]),
                                "up" if int(out_dict["dir_prediction"][i]) == 1 else "down",
                                labels_str[int(out_dict["ternary_prediction"][i])],
                            ]
                        )

        # Optional training-only Gene Prior baseline
        de_train_loc = _find_split_csv(args.data_root, cell, "de", "train")
        dir_train_loc = _find_split_csv(args.data_root, cell, "dir", "train")
        if de_train_loc is not None and dir_train_loc is not None:
            _, tr_de_g, tr_de_y = _load_split(de_train_loc[0], split_filter=de_train_loc[1])
            _, tr_dir_g, tr_dir_y = _load_split(dir_train_loc[0], split_filter=dir_train_loc[1])
            gp_de_s, gp_de_p = fit_gene_prior(tr_de_g, tr_de_y).predict(de_genes)
            gp_dir_s, gp_dir_p = fit_gene_prior(tr_dir_g, tr_dir_y).predict(dir_genes)
            gp_per_cell[cell] = {
                "de": compute_binary_metrics(y_de, gp_de_s, gp_de_p, de_genes),
                "dir": compute_binary_metrics(y_dir, gp_dir_s, gp_dir_p, dir_genes),
            }
            boot_de[cell] = {
                "perturbations": de_perts,
                "genes": de_genes,
                "y_true": y_de,
                "scores_a": de_out["de_score"],
                "preds_a": de_out["de_prediction"],
                "scores_b": gp_de_s,
                "preds_b": gp_de_p,
            }
            boot_dir[cell] = {
                "perturbations": dir_perts,
                "genes": dir_genes,
                "y_true": y_dir,
                "scores_a": dir_out["dir_score"],
                "preds_a": dir_out["dir_prediction"],
                "scores_b": gp_dir_s,
                "preds_b": gp_dir_p,
            }

    metric_keys = ("macro_f1", "wg_bacc", "pg_bacc", "pg_auroc", "accuracy")
    report: dict[str, object] = {
        "benchmark": "PerturbQA-SameCell",
        "model_version": engine.model_version,
        "dual_dtype": engine.manifest.get("dual_dtype", "float64"),
        "total_de_rows": total_de_rows,
        "total_dir_rows": total_dir_rows,
        "per_cell": per_cell,
        "equal_cell_mean": {
            "de": equal_cell_mean({c: per_cell[c]["de"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
            "dir": equal_cell_mean({c: per_cell[c]["dir"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
            "three_class": equal_cell_mean(
                {c: per_cell[c]["three_class"] for c in CELLS}, ("macro_f1", "accuracy")  # type: ignore[arg-type]
            ),
        },
        "total_seconds": round(time.perf_counter() - t0, 3),
    }

    if len(gp_per_cell) == len(CELLS):
        report["gene_prior_per_cell"] = gp_per_cell
        report["gene_prior_equal_cell_mean"] = {
            "de": equal_cell_mean({c: gp_per_cell[c]["de"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
            "dir": equal_cell_mean({c: gp_per_cell[c]["dir"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
        }
        if args.bootstrap > 0:
            report["paired_bootstrap_vs_gene_prior"] = {
                "replicates": args.bootstrap,
                "seed": args.seed,
                "de": paired_bootstrap_perturbqa(boot_de, n_replicates=args.bootstrap, seed=args.seed),
                "dir": paired_bootstrap_perturbqa(boot_dir, n_replicates=args.bootstrap, seed=args.seed),
            }

    print(_format_markdown_table(report))
    if "paired_bootstrap_vs_gene_prior" in report:
        pb = report["paired_bootstrap_vs_gene_prior"]
        print("\nPaired Bootstrap 95% CIs (RELAY minus Gene Prior, percentage points):")
        for task in ("de", "dir"):
            row = pb[task]  # type: ignore[index]
            print(
                f"  {task.upper():3s} | dMacro-F1 = {row['macro_f1']['delta_pp']:+.2f} "
                f"[{row['macro_f1']['ci_low_pp']:+.2f}, {row['macro_f1']['ci_high_pp']:+.2f}] | "
                f"dWG-BAcc = {row['wg_bacc']['delta_pp']:+.2f} "
                f"[{row['wg_bacc']['ci_low_pp']:+.2f}, {row['wg_bacc']['ci_high_pp']:+.2f}] | "
                f"dpgAUROC = {row['pg_auroc']['delta_pp']:+.2f} "
                f"[{row['pg_auroc']['ci_low_pp']:+.2f}, {row['pg_auroc']['ci_high_pp']:+.2f}]"
            )

    if args.report_out is not None:
        args.report_out.parent.mkdir(parents=True, exist_ok=True)
        args.report_out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"\n[eval_perturbqa] Wrote full JSON report -> {args.report_out}")

    if args.check_manuscript_targets:
        mean = report["equal_cell_mean"]
        for task, targets in TABLE1_EXPECTED.items():
            for key, expected in targets.items():
                actual = float(mean[task][key])  # type: ignore[index]
                if abs(actual - expected) > 5e-4:
                    raise SystemExit(
                        f"Table 1 check FAILED for {task}/{key}: expected {expected:.4f}, got {actual:.4f}"
                    )
        print("[eval_perturbqa] Table 1 target check PASSED (all metrics within 0.0005).")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
