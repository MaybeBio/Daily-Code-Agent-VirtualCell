"""Run and evaluate five locked final seeds for one real-data family/mode."""
import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    p.add_argument("mode", choices=["grouped", "transductive"])
    p.add_argument("--seeds", default="0,1,2,3,4")
    p.add_argument("--epochs", type=int, default=100)
    args = p.parse_args()
    seeds = [int(x) for x in args.seeds.split(",")]
    for cohort in ["validation", "discovery"]:
        frames = []
        for seed in seeds:
            cmd = [sys.executable, str(BASE / "src" / "run_locked_real.py"), args.family, cohort,
                   "--seed", str(seed), "--mode", args.mode, "--epochs", str(args.epochs)]
            subprocess.run(cmd, check=True)
            root = BASE / "real" / cohort / f"{args.mode}_locked" / f"seed_{seed}"
            split_seed = 1 if cohort == "validation" else 0
            cmd = [sys.executable, str(BASE / "src" / "evaluate_real_hd.py"), cohort, str(root),
                   "--mode", args.mode, "--seed", str(seed)]
            if args.mode == "grouped":
                cmd += ["--split-dir", str(BASE / "real" / cohort / f"donor_split_seed_{split_seed}")]
            log = BASE / "logs" / f"locked_evaluation_{args.family}_{cohort}_{args.mode}_{seed}.log"
            with log.open("w") as handle:
                subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
            frame = pd.read_csv(root / f"metrics_{args.mode}.csv")
            frames.append(frame)
        raw = pd.concat(frames, ignore_index=True)
        raw.to_csv(BASE / "real" / cohort / f"final_{args.family}_{args.mode}_raw.csv", index=False)
        metric_cols = raw.select_dtypes("number").columns.difference(["seed", "n_eval_cells"])
        summary = raw.groupby("method")[metric_cols].agg(["mean", "std"])
        summary.to_csv(BASE / "real" / cohort / f"final_{args.family}_{args.mode}_summary.csv")
        print(f"FINAL FAMILY DONE {args.family} {cohort} {args.mode}", flush=True)


if __name__ == "__main__":
    main()
