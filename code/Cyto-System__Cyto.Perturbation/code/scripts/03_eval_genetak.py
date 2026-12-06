#!/usr/bin/env python3
"""End-to-end GeneTAK evaluation script reproducing Table 6 and Table A4.

Runs a verified `relay-genetak-compounds-v1` checkpoint (local path or auto-downloaded
from Hugging Face `KassdinZheng/Cyto.Perturbation`) across the five Tahoe-100M /
GeneTAK cell lines (`c32`, `hepg2_c3a`, `hop62`, `hs_766t`, `panc-1`) over the
shared 95 held-out unseen compounds (166,202 DE / 85,832 DIR queries).

Computes per-cell and equal-cell-mean Macro-F1, WG-BAcc, pgBAcc, pgAUROC, optional
training-only Gene Prior baseline, and 2,000-replicate shared-compound cluster
paired bootstrap 95% CIs (Appendix D.1).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_SRC = Path(__file__).resolve().parents[1] / "src"
if REPO_SRC.is_dir() and str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from relay import (
    DEFAULT_HF_REPO,
    RelayEngine,
    compute_binary_metrics,
    equal_cell_mean,
    fit_gene_prior,
    paired_bootstrap_shared_compounds,
)

CELLS = ("c32", "hepg2_c3a", "hop62", "hs_766t", "panc-1")
DISPLAY_NAMES = {
    "c32": "C32",
    "hepg2_c3a": "HepG2/C3A",
    "hop62": "HOP62",
    "hs_766t": "Hs 766T",
    "panc-1": "PANC-1",
}
TABLE6_EXPECTED = {
    "de": {"macro_f1": 0.9179, "wg_bacc": 0.5463, "pg_bacc": 0.5571, "pg_auroc": 0.6138},
    "dir": {"macro_f1": 0.7828, "wg_bacc": 0.5574, "pg_bacc": 0.5637, "pg_auroc": 0.6284},
}


def _find_csv(dataset_root: Path, cell: str, kind: str) -> Path | None:
    if kind == "de_gold":
        candidates = [
            dataset_root / cell / "evaluation_only" / "de_gold.csv",
            dataset_root / cell / "de_test.csv",
            dataset_root / f"{cell}_de_test.csv",
        ]
    elif kind == "dir_gold":
        candidates = [
            dataset_root / cell / "evaluation_only" / "dir_gold.csv",
            dataset_root / cell / "dir_test.csv",
            dataset_root / f"{cell}_dir_test.csv",
        ]
    elif kind == "de_train":
        candidates = [
            dataset_root / cell / "de_train.csv",
            dataset_root / f"{cell}_de_train.csv",
        ]
    else:
        candidates = [
            dataset_root / cell / "dir_train.csv",
            dataset_root / f"{cell}_dir_train.csv",
        ]
    for path in candidates:
        if path.is_file():
            return path
    return None


def _load_csv(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    perts, genes, labels = [], [], []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        pert_col = "pert" if "pert" in cols else ("perturbation" if "perturbation" in cols else "drug")
        for row in reader:
            perts.append(row[pert_col].strip().upper())
            genes.append(row["gene"].strip())
            labels.append(int(float(row["label"])))
    return perts, genes, np.asarray(labels, dtype=np.int8)


def _format_markdown(report: dict) -> str:
    lines = [
        "| Cell Line | DE Macro-F1 | DE WG-BAcc | DE pgBAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgBAcc | DIR pgAUROC |",
        "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for cell in CELLS:
        c = report["per_cell"][cell]
        de, dr = c["de"], c["dir"]
        lines.append(
            f"| {DISPLAY_NAMES[cell]} | {de['macro_f1']:.4f} | {de['wg_bacc']:.4f} | {de['pg_bacc']:.4f} | {de['pg_auroc']:.4f} "
            f"| {dr['macro_f1']:.4f} | {dr['wg_bacc']:.4f} | {dr['pg_bacc']:.4f} | {dr['pg_auroc']:.4f} |"
        )
    m = report["equal_cell_mean"]
    lines.append(
        f"| **Mean (RELAY)** | **{m['de']['macro_f1']:.4f}** | **{m['de']['wg_bacc']:.4f}** | **{m['de']['pg_bacc']:.4f}** | **{m['de']['pg_auroc']:.4f}** "
        f"| **{m['dir']['macro_f1']:.4f}** | **{m['dir']['wg_bacc']:.4f}** | **{m['dir']['pg_bacc']:.4f}** | **{m['dir']['pg_auroc']:.4f}** |"
    )
    if "gene_prior_equal_cell_mean" in report:
        gp = report["gene_prior_equal_cell_mean"]
        lines.append(
            f"| Gene Prior | {gp['de']['macro_f1']:.4f} | {gp['de']['wg_bacc']:.4f} | {gp['de']['pg_bacc']:.4f} | {gp['de']['pg_auroc']:.4f} "
            f"| {gp['dir']['macro_f1']:.4f} | {gp['dir']['wg_bacc']:.4f} | {gp['dir']['pg_bacc']:.4f} | {gp['dir']['pg_auroc']:.4f} |"
        )
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model-root", default="genetak-compounds-v1")
    parser.add_argument("--repo-id", default=DEFAULT_HF_REPO)
    parser.add_argument("--dataset-dir", type=Path, required=True, help="Root of GeneTAK 5-cell split CSVs")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--bootstrap", type=int, default=2000, help="Shared-compound paired bootstrap replicates (0 to skip)")
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--report-out", type=Path, default=None)
    parser.add_argument("--check-manuscript-targets", action="store_true")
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
    total_de = 0
    total_dir = 0

    for cell in CELLS:
        de_path = _find_csv(args.dataset_dir, cell, "de_gold")
        dir_path = _find_csv(args.dataset_dir, cell, "dir_gold")
        if de_path is None or dir_path is None:
            raise FileNotFoundError(f"Missing GeneTAK holdout CSVs for cell={cell} under {args.dataset_dir}")

        de_perts, de_genes, y_de = _load_csv(de_path)
        dir_perts, dir_genes, y_dir = _load_csv(dir_path)
        total_de += len(y_de)
        total_dir += len(y_dir)

        t_cell = time.perf_counter()
        de_out = engine.cells[cell].predict_arrays(de_perts, de_genes)
        dir_out = engine.cells[cell].predict_arrays(dir_perts, dir_genes)
        dt_cell = time.perf_counter() - t_cell

        per_cell[cell] = {
            "seconds": round(dt_cell, 4),
            "de": compute_binary_metrics(y_de, de_out["de_score"], de_out["de_prediction"], de_genes),
            "dir": compute_binary_metrics(y_dir, dir_out["dir_score"], dir_out["dir_prediction"], dir_genes),
            "fallback_compounds": len(de_out["fallback"]),  # type: ignore[arg-type]
        }

        de_tr = _find_csv(args.dataset_dir, cell, "de_train")
        dir_tr = _find_csv(args.dataset_dir, cell, "dir_train")
        if de_tr is not None and dir_tr is not None:
            _, tr_de_g, tr_de_y = _load_csv(de_tr)
            _, tr_dir_g, tr_dir_y = _load_csv(dir_tr)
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
        "benchmark": "GeneTAK-Shared-75",
        "model_version": engine.model_version,
        "dual_dtype": engine.manifest.get("dual_dtype", "float64"),
        "total_de_rows": total_de,
        "total_dir_rows": total_dir,
        "per_cell": per_cell,
        "equal_cell_mean": {
            "de": equal_cell_mean({c: per_cell[c]["de"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
            "dir": equal_cell_mean({c: per_cell[c]["dir"] for c in CELLS}, metric_keys),  # type: ignore[arg-type]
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
                "protocol": "shared_compound_cluster",
                "replicates": args.bootstrap,
                "seed": args.seed,
                "de": paired_bootstrap_shared_compounds(boot_de, n_replicates=args.bootstrap, seed=args.seed),
                "dir": paired_bootstrap_shared_compounds(boot_dir, n_replicates=args.bootstrap, seed=args.seed),
            }

    print(_format_markdown(report))
    if "paired_bootstrap_vs_gene_prior" in report:
        pb = report["paired_bootstrap_vs_gene_prior"]
        print("\nShared-Compound Paired Bootstrap 95% CIs (RELAY minus Gene Prior, pp):")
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
        print(f"\n[eval_genetak] Wrote full JSON report -> {args.report_out}")

    if args.check_manuscript_targets:
        mean = report["equal_cell_mean"]
        for task, targets in TABLE6_EXPECTED.items():
            for key, expected in targets.items():
                actual = float(mean[task][key])  # type: ignore[index]
                if abs(actual - expected) > 5e-4:
                    raise SystemExit(
                        f"Table 6 check FAILED for {task}/{key}: expected {expected:.4f}, got {actual:.4f}"
                    )
        print("[eval_genetak] Table 6 target check PASSED (all metrics within 0.0005).")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
