#!/usr/bin/env python3
"""Aggregate every fixed mini run and verify the matched experimental design."""
from __future__ import annotations

import hashlib
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/mini/formal"), help="Completed grid directory, relative to repository root")
    args = parser.parse_args()
    destination = (ROOT / args.out).resolve() if not args.out.is_absolute() else args.out.resolve()
    design = json.loads((destination / "design_manifest.json").read_text())
    rows, detailed = [], []
    verification = {"expected_runs": len(design["runs"]), "completed_runs": 0, "failed_or_missing_runs": [], "source_hashes": {}, "paired_initial_max_abs_difference": {}, "nonfinite_metrics": [], "all_training_steps": []}
    paired_initial = {}
    for spec in design["runs"]:
        run_dir = ROOT / spec["output"]
        metric_file = run_dir / "metrics.json"
        if not metric_file.exists():
            verification["failed_or_missing_runs"].append(spec["name"])
            continue
        result = json.loads(metric_file.read_text())
        if result["status"] != "completed":
            verification["failed_or_missing_runs"].append(spec["name"])
            continue
        verification["completed_runs"] += 1
        verification["all_training_steps"].append(result["training_steps"])
        manifest = json.loads((run_dir / "manifest.json").read_text())
        if manifest["dataset_sha256"] != spec["dataset_sha256"]:
            raise RuntimeError(f"Data identity changed: {spec['name']}")
        initial = np.load(run_dir / "initial_outputs.npz", allow_pickle=False)["embedding"]
        pair_key = (spec["rare_fraction"], spec["seed"])
        if pair_key not in paired_initial:
            paired_initial[pair_key] = initial
        diff = float(np.max(np.abs(initial - paired_initial[pair_key])))
        verification["paired_initial_max_abs_difference"][spec["name"]] = diff
        base = {"run": spec["name"], "rare_fraction": spec["rare_fraction"], "seed": spec["seed"], "method": spec["method"], "rho": result["rho"], "runtime_seconds": result["runtime_seconds"], "training_seconds": result["training_seconds"], "training_steps": result["training_steps"]}
        for phase in ["initial", "final"]:
            for readout in ["kmeans_readout", "prototype_readout"]:
                record = {**base, "phase": phase, "readout": readout, **result[phase][readout], **result[phase]["diagnostics"]}
                detailed.append(record)
                for key, val in record.items():
                    if isinstance(val, (int, float)) and not np.isfinite(val):
                        verification["nonfinite_metrics"].append(f"{spec['name']}:{phase}:{readout}:{key}")
            for readout in ["kmeans_readout", "prototype_readout", "diagnostics"]:
                for key, value in result[phase][readout].items():
                    base[f"{phase}_{readout}_{key}"] = value
        rows.append(base)
    for rel, original in design["source_hashes"].items():
        current = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        verification["source_hashes"][rel] = {"declared": original, "current": current, "matches": current == original}
    verification["all_initializations_exactly_paired"] = all(v == 0 for v in verification["paired_initial_max_abs_difference"].values())
    verification["all_completed"] = verification["completed_runs"] == verification["expected_runs"]
    verification["all_source_hashes_match"] = all(v["matches"] for v in verification["source_hashes"].values())
    (destination / "verification.json").write_text(json.dumps(verification, indent=2), encoding="utf-8")
    pd.DataFrame(rows).to_csv(destination / "runs.csv", index=False)
    frame = pd.DataFrame(detailed)
    frame.to_csv(destination / "metrics_long.csv", index=False)
    groups = ["rare_fraction", "method", "phase", "readout"]
    numeric = [c for c in frame.select_dtypes(include="number") if c not in ["rare_fraction", "seed", "rho"]]
    summary = frame.groupby(groups, sort=True)[numeric].agg(["mean", "std", "min", "max", "count"])
    summary.columns = [f"{name}_{stat}" for name, stat in summary.columns]
    summary_table = summary.copy().reset_index()
    summary_table.to_csv(destination / "summary.csv", index=False)
    main_table = summary_table
    main_table = main_table[(main_table.phase == "final") & (main_table.readout == "kmeans_readout")]
    selected = ["rare_fraction", "method", "ari_mean", "ari_std", "rare_f1_oracle_mapping_mean", "rare_f1_oracle_mapping_std", "used_prototypes_mean", "largest_prototype_fraction_mean"]
    print(main_table[selected].to_string(index=False))
    # A didactic counterexample constructed from truth, kept separate from the
    # trained-model grid. It illustrates metric sensitivity; it is NOT a method.
    examples = []
    for rare in design["rare_fractions"]:
        spec = next(s for s in design["runs"] if s["rare_fraction"] == rare and s["seed"] == 0)
        data = np.load(ROOT / spec["dataset"], allow_pickle=False)
        y = data["y"]
        merged = y.copy()
        merged[merged == 3] = 2
        examples.append({"kind": "ground_truth_constructed_metric_counterexample_not_trained_method", "rare_fraction_present_slide_nominal": rare,
                         "rare_cells": int(np.sum(y == 3)), "total_cells": len(y), "rare_fraction_pooled_realized": float(np.mean(y == 3)),
                         "ari_after_merging_all_rare_into_parent_domain": float(adjusted_rand_score(y, merged)), "rare_domain_recovered": False})
    pd.DataFrame(examples).to_csv(destination / "metric_counterexample.csv", index=False)
    print(json.dumps({k: verification[k] for k in ["completed_runs", "expected_runs", "failed_or_missing_runs", "all_initializations_exactly_paired", "all_source_hashes_match", "nonfinite_metrics"]}, indent=2))
    if not verification["all_completed"] or verification["nonfinite_metrics"] or not verification["all_initializations_exactly_paired"] or not verification["all_source_hashes_match"]:
        raise SystemExit("Verification failed; inspect verification.json and retain all runs")


if __name__ == "__main__":
    main()
