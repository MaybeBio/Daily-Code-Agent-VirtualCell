"""Run prespecified confounding, regime, and independent empirical simulations."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"


def execute(confound, seed, simulator, regime, variants, run_name):
    out = BASE / "results" / run_name
    if (out / "metrics.csv").exists():
        completed = set(pd.read_csv(out / "metrics.csv")["variant"])
        expected = set(variants.split(",")) | {"matched_scVI"}
        if expected <= completed:
            print(f"SKIP {run_name}", flush=True)
            return
        print(f"RETRY incomplete {run_name}: found {sorted(completed)}", flush=True)
    cmd = [sys.executable, str(SRC / "run_identifiability.py"), "--confound", str(confound),
           "--seed", str(seed), "--epochs", "100", "--simulator", simulator,
           "--regime", regime, "--variants", variants, "--run-name", run_name]
    log = BASE / "logs" / f"{run_name}.log"
    with log.open("w") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    print(f"DONE {run_name}", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("phase", choices=["confound", "regime", "empirical"])
    p.add_argument("--seeds", default="7,11,23")
    args = p.parse_args()
    seeds = [int(x) for x in args.seeds.split(",")]
    jobs = []
    if args.phase == "confound":
        for confound in [0.0, 0.5, 0.9, 1.0]:
            for seed in seeds:
                name = f"matrix_latent_nonlinear_c{confound:.1f}_s{seed}"
                jobs.append((confound, seed, "latent", "nonlinear", "full,shuffle", name))
    elif args.phase == "regime":
        for regime in ["linear", "technical_dominant", "bio_dominant"]:
            for seed in seeds:
                name = f"matrix_latent_{regime}_c0.7_s{seed}"
                jobs.append((0.7, seed, "latent", regime, "full", name))
    else:
        for seed in seeds:
            name = f"matrix_empirical_NB_c0.7_s{seed}"
            jobs.append((0.7, seed, "empirical", "nonlinear", "full,split_only,shuffle", name))
    (BASE / "results" / f"{args.phase}_job_manifest.json").write_text(json.dumps([
        {"confound": j[0], "seed": j[1], "simulator": j[2], "regime": j[3],
         "variants": j[4], "run_name": j[5]} for j in jobs], indent=2))
    for job in jobs:
        execute(*job)


if __name__ == "__main__":
    main()
