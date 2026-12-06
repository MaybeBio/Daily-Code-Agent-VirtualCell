#!/usr/bin/env python3
"""Run the fixed 27-run mini-model experiment with two CPU workers.

The manifest is written before training. No outcome-dependent selection,
early stopping, parameter search or post-hoc seed replacement is performed.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from novae_lab.synthetic import SyntheticConfig, save_dataset


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/mini/formal"), help="Fresh output directory, relative to repository root; input copies stay inside it")
    parser.add_argument("--workers", type=int, choices=[1, 2], default=2, help="Each worker uses one CPU thread")
    args = parser.parse_args()
    destination = (ROOT / args.out).resolve() if not args.out.is_absolute() else args.out.resolve()
    try:
        destination.relative_to(ROOT)
    except ValueError:
        parser.error("--out must be inside the repository so saved relative paths remain portable")
    manifest_path = destination / "design_manifest.json"
    # Check BEFORE creating any directory or regenerating any data. This is
    # deliberately safe to run against the shipped, already completed output.
    if manifest_path.exists():
        parser.error("Formal manifest already exists; select a fresh --out directory")
    destination.mkdir(parents=True, exist_ok=True)
    input_dir = destination / "inputs"
    input_dir.mkdir(exist_ok=True)
    configs = [(r, seed, method) for r in [0.02, 0.05, 0.10] for seed in [0, 1, 2] for method in ["no_ot", "full_ot", "slide_ot"]]
    manifest = {
        "declared_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "fixed_design_before_training",
        "rare_fractions": [0.02, 0.05, 0.10], "seeds": [0, 1, 2],
        "methods": ["no_ot", "full_ot", "slide_ot"], "slide_ot_rho": 0.25,
        "batch_strength": 0.6, "side": 24, "n_slides": 3, "n_genes": 96,
        "cells_per_dataset": 1728, "epochs": 20, "width": 24, "layers": 2,
        "prototypes": 16, "batch_size": 128, "domain_readout_count": 4,
        "worker_processes": args.workers, "threads_per_worker": 1,
        "preprocessing": "per-slide gene z-score applied to log-normalized X",
        "statistical_unit": "one independently simulated dataset and training initialization per seed; same seed/data/init across the three methods",
        "not_claimed": "held-out generalization, significance, biological validation, official foundation-model benchmark",
        "source_hashes": {}, "runs": [],
    }
    for rel in ["src/novae_lab/mini.py", "src/novae_lab/sinkhorn.py", "src/novae_lab/synthetic.py", "src/novae_lab/metrics.py", "scripts/run_mini.py"]:
        manifest["source_hashes"][rel] = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
    for rare in [0.02, 0.05, 0.10]:
        for seed in [0, 1, 2]:
            path = input_dir / f"mini_formal_r{int(rare*100):02d}_seed{seed}.npz"
            save_dataset(path, SyntheticConfig(side=24, n_slides=3, n_genes=96, rare_fraction=rare, batch_strength=0.6, seed=seed))
    for rare, seed, method in configs:
        name = f"rare{int(rare*100):02d}_seed{seed}_{method}"
        dataset = input_dir / f"mini_formal_r{int(rare*100):02d}_seed{seed}.npz"
        out = destination / name
        command = [sys.executable, str(ROOT / "scripts/run_mini.py"), "--dataset", str(dataset), "--out", str(out),
                "--method", method, "--rho", "0.25", "--seed", str(seed), "--epochs", "20", "--width", "24",
                "--prototypes", "16", "--batch-size", "128", "--threads", "1"]
        manifest["runs"].append({"name": name, "rare_fraction": rare, "seed": seed, "method": method,
                                 "dataset": str(dataset.relative_to(ROOT)), "output": str(out.relative_to(ROOT)),
                                 "dataset_sha256": hashlib.sha256(dataset.read_bytes()).hexdigest(),
                                 "argv": command})
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    def worker(run):
        log = destination / f"{run['name']}.log"
        with log.open("w") as handle:
            result = subprocess.run(run["argv"], cwd=ROOT, stdout=handle, stderr=subprocess.STDOUT)
        if result.returncode:
            return {"name": run["name"], "status": "failed", "returncode": result.returncode, "log": str(log.relative_to(ROOT))}
        return {"name": run["name"], "status": "completed", "metrics": json.loads((ROOT / run["output"] / "metrics.json").read_text())}

    receipts = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(worker, run) for run in manifest["runs"]]
        for future in as_completed(futures):
            receipt = future.result()
            receipts.append(receipt)
            (destination / "execution_receipts.json").write_text(json.dumps(receipts, indent=2), encoding="utf-8")
            print(json.dumps({"completed": len(receipts), "total": len(configs), "name": receipt["name"], "status": receipt["status"]}), flush=True)
    if any(r["status"] != "completed" for r in receipts):
        raise SystemExit("One or more runs failed; retained logs and receipts. No failures were replaced.")


if __name__ == "__main__":
    main()
