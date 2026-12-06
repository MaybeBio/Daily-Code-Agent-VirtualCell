"""Run the sceptre DE pipeline for one or more datasets."""

import os
import sys
import subprocess

from export import write_sceptre_input, DATA_DIR
from adapters import REGISTRY

RSCRIPT = "/projects/compbio/users/thu66/envs/sceptre_r/bin/Rscript"
R_SCRIPT = os.path.join(os.path.dirname(__file__), "run_sceptre.R")


def run_one(dataset: str, export_only: bool = False) -> bool:
    if dataset not in REGISTRY:
        print(f"[{dataset}] no adapter registered; skipping")
        return False
    print(f"\n{'='*60}\n{dataset}\n{'='*60}")

    print("  [adapter] reading raw gRNA + RNA ...")
    ao = REGISTRY[dataset]()
    if not write_sceptre_input(dataset, ao):
        return False

    if export_only:
        return True

    indir = os.path.join(DATA_DIR, dataset, "sceptre_input")
    outcsv = os.path.join(DATA_DIR, dataset, "sceptre_de.csv")
    print(f"  [R] running sceptre -> {outcsv}")
    proc = subprocess.run([RSCRIPT, R_SCRIPT, indir, outcsv])
    if proc.returncode != 0:
        print(f"  [{dataset}] sceptre R step FAILED (exit {proc.returncode})")
        return False
    return True


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    export_only = "--export-only" in sys.argv
    datasets = args if args else list(REGISTRY.keys())

    results = {}
    for d in datasets:
        try:
            results[d] = run_one(d, export_only=export_only)
        except Exception as e:
            import traceback
            traceback.print_exc()
            results[d] = False

    print(f"\n{'#'*60}\nSummary")
    for d, ok in results.items():
        print(f"  {d}: {'OK' if ok else 'FAILED'}")
