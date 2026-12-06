"""Run one-seed real-data component ablations using the locked HD configuration."""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
VARIANTS = ["full", "no_adv", "no_cross_adv", "no_cancer_adv", "no_retention", "no_struct",
            "no_orth", "no_hierarchy", "no_residual", "split_only", "shuffle"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--epochs", type=int, default=100)
    args = p.parse_args()
    split_seed = 1 if args.cohort == "validation" else 0
    for variant in VARIANTS:
        cmd = [sys.executable, str(BASE / "src" / "run_locked_real.py"), "hd", args.cohort,
               "--seed", str(args.seed), "--mode", "grouped", "--epochs", str(args.epochs),
               "--variant", variant]
        subprocess.run(cmd, check=True)
    root = BASE / "real" / args.cohort / "grouped_locked" / f"seed_{args.seed}"
    cmd = [sys.executable, str(BASE / "src" / "evaluate_real_hd.py"), args.cohort, str(root),
           "--mode", "grouped", "--split-dir",
           str(BASE / "real" / args.cohort / f"donor_split_seed_{split_seed}"),
           "--seed", str(args.seed)]
    log = BASE / "logs" / f"real_ablation_evaluation_{args.cohort}_{args.seed}.log"
    with log.open("w") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    raw = pd.read_csv(root / "metrics_grouped.csv")
    raw = raw[raw["method"].str.startswith("hd")]
    raw.to_csv(BASE / "real" / args.cohort / f"real_ablation_seed_{args.seed}.csv", index=False)
    print(f"REAL ABLATION DONE {args.cohort}", flush=True)


if __name__ == "__main__":
    main()
